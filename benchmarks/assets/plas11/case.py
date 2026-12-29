"""Generalized plane strain of a rectangular section in bending — SI units."""

import numpy as np
from agentfem import constitutive, mesh, project, solvers
from agentfem.mechanics import generalized_section as section

run = project.current_run()
# Entire rectangle, not just its core. Each half-depth is divided into
# a core (1/2), a strip (1/4) and a bank of equal-area tip fibres (1/4).
width, half_depth = 2.0, 2.0  # m
strip_elements, fibres_per_tip = 2, 2
E, sy = 2.0e11, 4.83e8  # Pa; perfect plasticity, zero Poisson coupling
stations = np.r_[np.arange(4, 31, 2), 50]  # path parameters, not seconds
curvature_per_station = 0.0002  # 1/m
if not (width > 0 and half_depth > 0 and strip_elements > 0 and fibres_per_tip > 0):
    raise ValueError("Require positive section dimensions, strip divisions and fibre count.")
if curvature_per_station * stations[-1] * half_depth <= sy / E:
    raise ValueError("The plastic moment reference requires yielded outer fibres.")
metal = constitutive.J2LinearIsotropicHardening(young=E, poisson=0.0, yield_stress=sy)

# Independent in-plane supports; axial extension is zero on both controls.
# Q8 core displacement on bilinear geometry (3 x 3 Gauss points per cell).
# Each strip segment uses three Gauss points. Place fibres at strip centroids.
core = half_depth / 2
strip_y = np.linspace(core, 0.75 * half_depth, strip_elements + 1)
dy = (half_depth - strip_y[-1]) / fibres_per_tip
tip_y = strip_y[-1] + (np.arange(fibres_per_tip) + 0.5) * dy
domain = mesh.rectangle(
    (-width / 2, -core), (width / 2, core), (1, 4), cell_type="quadrilateral"
)
beam = section.Section(
    parts=(
        section.solid(
            domain,
            name="core",
            material=metal,
            control="PG",
            fixed={(0.0, 0.0): "xy", (0.0, core): "x"},
        ),
        # Transversely restrained strips: only tangential UY remains active.
        section.strip(
            strip_y, name="upper", width=width, fixed=[0], material=metal, control="PG1"
        ),
        section.strip(
            -strip_y, name="lower", width=width, fixed=[0], material=metal, control="PG1"
        ),
        section.fibers(
            np.r_[tip_y, -tip_y], name="tips", area=width * dy, material=metal, control="PG1"
        ),
    )
)

# Prescribe identical curvatures on the two independent section controls.
bending = section.StrainPath(curvature=curvature_per_station * stations)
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

# Check both paths independently: a nearly plastic section can hide a wrong
# curvature in a comparison of the final total moment alone.
controls = result.histories
prescribed = curvature_per_station * stations
for label in ("PG", "PG1"):
    actual = controls["curvature_" + label].values
    key = "max_curvature_error_" + label
    result.add_quantity(key, float(np.max(abs(actual - prescribed))), unit="1/m")
    result.check_quantity(key, expected=0.0, reference="Same prescribed curvature at every station")

# The official post-processing adds both rotations. Also report the
# analytical moment for one physical curvature, from the prescribed path.
M_PG = controls["control_PG_Mx"].latest
M_PG1 = controls["control_PG1_Mx"].latest
result.add_quantity("Mx_PG_final", M_PG, unit="N*m")
result.add_quantity("Mx_PG1_final", M_PG1, unit="N*m")
np.testing.assert_equal(result.quantity("Mx_final"), M_PG + M_PG1)
# The full rectangle's plastic modulus is width * half_depth². At fixed
# depth and curvature, the analytical moments and PG1 strip/fibre weights
# scale with width. Changing width also changes the aspect ratio of the
# 2D PG core. Its in-plane plastic response, and hence the computed total
# moment, need not scale in exact proportion.
limit = width * half_depth**2 * sy
curvatures = prescribed[-1] * np.array([2.0, 1.0])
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
