"""Cast3M plas4 / cube: constrained uniaxial strain, ideal J2, SI."""

from itertools import pairwise

import numpy as np
from agentfem import (
    amplitudes,
    constitutive,
    fields,
    mesh,
    models,
    project,
    solvers,
    steps,
    studies,
    units,
)

run = project.current_run()
# Changing length changes the end travel, not the imposed strain or stresses.
length, width, height = 1.0, 1.0, 1.0  # m
nx, ny, nz = 2, 1, 1  # trilinear bricks
E, nu, Y = 250.0e9, 0.25, 5.0e6  # E, yield stress in Pa
eps0 = 2.5e-5  # axial strain per unit amplitude
times = (0.0, 0.25, 0.50, 0.75, 1.0)
levels = (0.0, 1.0, 2.0, 1.0, 0.0)
domain = mesh.cuboid(
    (0.0, 0.0, 0.0), (length, width, height), (nx, ny, nz), cell_type="hexahedron"
)
model = models.create(
    study=studies.static_solid(dimension=3, nonlinear=True), mesh=domain, units=units.si()
)
u = model.field(fields.displacement(domain, degree=1))
metal = model.material(
    constitutive.J2LinearIsotropicHardening(
        young=E, poisson=nu, yield_stress=Y, hardening_modulus=0.0
    )
)

# All lateral motion is restrained. Impose the affine axial motion on
# every nodal plane, including those added by refinement.
model.fix(u, location=mesh.everywhere(), components=("y", "z"))
for x in np.linspace(0.0, length, nx + 1):
    model.prescribe(u, eps0 * x, location=mesh.plane("x", x), component="x")

# "time" in path.csv is a dimensionless ramp coordinate. At the final
# station strain returns to zero; the residual stresses need not vanish.
ramp = amplitudes.tabular(times, levels)
if times[0] != 0.0 or levels[0] != 0.0 or times[-1] > 1.0:
    raise ValueError("Start from zero strain at t=0 and keep the ramp within [0, 1].")
# Solve every reversal and the four fixed comparison stations. Interpolate
# only the prescribed strain, never a stress across yielding or unloading.
deck_times = (0.25, 0.50, 0.75, 1.0)
stations = np.union1d(times[1:], deck_times)
deck_rows = np.searchsorted(stations, deck_times)
strain_levels = np.interp(stations, times, levels)
step = model.step(
    target=u,
    material=metal,
    amplitude=ramp,
    incrementation=steps.at(*stations),
    quadrature_degree=2,
    progress=False,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-9, absolute_tolerance=1.0e-5, maximum_iterations=20
    ),
)

# Continue from each converged state. Retain all Gauss points to test homogeneity.
accepted_stress = []
for t in stations:
    step.solve(until=t)
    accepted_stress.append(step.state.stress.values.copy().reshape(-1, 3, 3))
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
stress = np.asarray(accepted_stress)
normal = np.diagonal(stress, axis1=2, axis2=3)
observed = normal[deck_rows].mean(axis=1)
gauss = run.artifact("gauss_Pa.npy")
np.save(gauss, stress)

# The clipped stress difference follows the edited material and strain path.
# The two rounded legacy comparisons below stay tied to the original cycle.
G, K = E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu))
q, exact = 0.0, []
for old, new in pairwise(np.r_[0.0, strain_levels]):
    q = np.clip(q + 2 * G * eps0 * (new - old), -Y, Y)
    exact.append(K * eps0 * new + q * np.array([2.0, -1.0, -1.0]) / 3)
exact = np.array(exact)
legacy = 1.0e6 * np.array(
    [[7.5, 2.5, 2.5], [11.66, 6.66, 6.66], [4.16, 4.16, 4.16], [-3.33, 1.66, 1.66]]
)
expected = np.array([np.diag(s) for s in exact])
# The first comparison divides by the rounded legacy stresses; the second
# divides by the computed stresses, including the residual state after unloading.
checks = [
    (
        "plas4_first_9",
        np.max(abs((observed[:3] - legacy[:3]) / legacy[:3])),
        0.005,
        "plas4.dgibi RESID",
    ),
    (
        "all_gauss_max_abs_Pa",
        np.max(abs(stress - expected[:, None, :, :])),
        0.01,
        "independent J2 solution",
    ),
]
# Every legacy component is nonzero. Zero stress (e.g. elastic unloading)
# cannot pass |observed - legacy| <= 0.05 |observed|. Publish the failed
# denominator check instead of inventing a finite relative error.
zero_count = int(np.count_nonzero(observed == 0.0))
if zero_count:
    result.add_quantity("zero_normal_stresses", zero_count, unit="1")
    result.check_quantity(
        "zero_normal_stresses", name="cube_all_12", expected=0,
        reference="cube.dgibi: the 5% comparison requires all 12 measured denominators nonzero",
    )
else:
    checks.insert(1, ("cube_all_12", np.max(abs((observed - legacy) / observed)), 0.05, "cube.dgibi"))
for name, error, tol, ref in checks:
    result.add_quantity(name, float(error), unit="Pa" if name.endswith("Pa") else "1")
    result.check_quantity(
        name,
        expected=0.0,
        absolute_tolerance=tol,
        reference=ref,
    )
result.add_table(
    "stress_history",
    run.artifact("path.csv"),
    np.c_[deck_times, eps0 * strain_levels[deck_rows], observed, exact[deck_rows], legacy],
    columns="time,eps_xx,xx_Pa,yy_Pa,zz_Pa,exact_x,exact_y,exact_z,legacy_x,legacy_y,legacy_z",
)
result.add_artifact("all_gauss", gauss)
run.publish(result)
