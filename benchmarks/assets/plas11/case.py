"""Generalized plane strain of a rectangular section in bending — SI units."""

import numpy as np
from agentfem import constitutive, mesh, project, solvers
from agentfem.mechanics import generalized_section as section

run = project.current_run()
E, sy = 2.0e11, 4.83e8
metal = constitutive.J2LinearIsotropicHardening(young=E, poisson=0.0, yield_stress=sy)

# Independent in-plane supports; axial extension is zero on both controls.
# Q8 core displacement on bilinear geometry (3 x 3 Gauss points per cell).
# Each strip segment uses three Gauss points; each tip fibre has area 0.5 m².
domain = mesh.rectangle((-1.0, -1.0), (1.0, 1.0), (1, 4), cell_type="quadrilateral")
beam = section.Section(
    parts=(
        section.solid(
            domain,
            name="core",
            material=metal,
            control="PG",
            fixed={(0.0, 0.0): "xy", (0.0, 1.0): "x"},
        ),
        # Transversely restrained strips: only tangential UY remains active.
        section.strip(
            [1.0, 1.25, 1.5], name="upper", width=2.0, fixed=[0], material=metal, control="PG1"
        ),
        section.strip(
            [-1.0, -1.25, -1.5], name="lower", width=2.0, fixed=[0], material=metal, control="PG1"
        ),
        section.fibers(
            [1.625, 1.875, -1.625, -1.875], name="tips", area=0.5, material=metal, control="PG1"
        ),
    )
)

# Prescribe identical curvatures on the two independent section controls.
stations = np.r_[np.arange(4, 31, 2), 50]
bending = section.StrainPath(curvature=0.0002 * stations)
step = beam.step(
    stations=stations,
    controls={"PG": bending, "PG1": bending},
    solver_options=solvers.newton(
        relative_tolerance=1.0e-13, absolute_tolerance=0.001, maximum_iterations=50
    ),
)
restart = run.artifact("restart26.npz")
result = step.solve_result(checkpoint=(26, restart), output=run.artifact("path.csv"))

# Recompute stations 28, 30 and 50 from the saved, accepted state at 26.
replay = step.solve_result(restart_from=restart)
np.testing.assert_equal(replay.metadata["resumed_from"], 26.0)
for name, history in result.histories.items():
    np.testing.assert_array_equal(history.values, replay.histories[name].values)
np.testing.assert_equal(
    result.metadata["final_state_sha256"], replay.metadata["final_state_sha256"]
)
result.add_quantity(
    "restart_max_error",
    float(np.max(abs(result.histories["Mx"].values - replay.histories["Mx"].values))),
    unit="N*m",
)

# The official post-processing adds both imposed rotations. For clarity
# also publish the analytical moment at a single physical curvature.
controls = result.histories
M_PG = controls["control_PG_Mx"].latest
M_PG1 = controls["control_PG1_Mx"].latest
result.add_quantity("Mx_PG_final", M_PG, unit="N*m")
result.add_quantity("Mx_PG1_final", M_PG1, unit="N*m")
np.testing.assert_equal(result.quantity("Mx_final"), M_PG + M_PG1)
k = controls["curvature_PG"].latest
summed = k + controls["curvature_PG1"].latest
# The reference section spans -2 to +2 m in y and is 2 m wide.
# Its plastic modulus is width * half_depth², not the core modulus.
width, half_depth = 2.0, 2.0
limit = width * half_depth**2 * sy
curvatures = np.array([summed, k])
target, single = limit * (1.0 - ((sy / E) / (half_depth * curvatures)) ** 2 / 3.0)
result.add_quantity("single_curvature_ref", single, unit="N*m")
result.check_quantity(
    "Mx_final",
    name="sum_of_controls",
    expected=target,
    absolute_tolerance=0.005 * target,
    reference="plas11.dgibi PG+PG1 controls",
)
run.publish(result)
