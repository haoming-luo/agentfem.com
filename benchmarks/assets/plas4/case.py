"""Cast3M plas4 / cube: constrained uniaxial strain, ideal J2, SI."""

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
    verification,
)

run = project.current_run()
E, nu, Y, eps0 = 250.0e9, 0.25, 5.0e6, 2.5e-5
domain = mesh.cuboid((0.0, 0.0, 0.0), (1.0, 1.0, 1.0), (2, 1, 1), cell_type="hexahedron")
model = models.create(
    study=studies.static_solid(dimension=3, nonlinear=True), mesh=domain, units=units.si()
)
u = model.field(fields.displacement(domain, degree=1))
metal = model.material(
    constitutive.J2LinearIsotropicHardening(
        young=E, poisson=nu, yield_stress=Y, hardening_modulus=0.0
    )
)

# Lateral strains vanish. Prescribe ux on all three planes, including the middle one.
model.fix(u, location=lambda x: np.full(x.shape[1], True), components=(1, 2))
for x0 in (0.0, 0.5, 1.0):
    model.fix(u, location=lambda x, s=x0: np.isclose(x[0], s), component=0, value=eps0 * x0)
times = (0.0, 0.25, 0.50, 0.75, 1.0)
levels = (0.0, 1.0, 2.0, 1.0, 0.0)
step = model.step(
    target=u,
    material=metal,
    amplitude=amplitudes.tabular(times, levels),
    incrementation=steps.fixed(4),
    quadrature_degree=2,
    progress=False,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-9, absolute_tolerance=1.0e-5, maximum_iterations=20
    ),
)

# Continue from each converged state. Retain all Gauss points to test homogeneity.
stress = []
for t in times[1:]:
    step.solve(until=t)
    stress.append(step.state.stress.values.copy().reshape(-1, 3, 3))
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
stress = np.asarray(stress)
normal = np.diagonal(stress, axis1=2, axis2=3)
observed = normal.mean(axis=1)
for station, row in enumerate(observed, 1):
    for component, value in zip(("sxx", "syy", "szz"), row):
        result.add_quantity(f"{component}_{station}", float(value), unit="Pa")
np.save(run.artifact("gauss_Pa.npy"), stress)

# Independent constrained-strain solution: clip the axial/transverse stress difference.
G, K = E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu))
q, exact = 0.0, []
for old, new in zip(levels, levels[1:]):
    q = np.clip(q + 2 * G * eps0 * (new - old), -Y, Y)
    exact.append(K * eps0 * new + q * np.array([2.0, -1.0, -1.0]) / 3)
exact = np.array(exact)
legacy = 1.0e6 * np.array(
    [[7.5, 2.5, 2.5], [11.66, 6.66, 6.66], [4.16, 4.16, 4.16], [-3.33, 1.66, 1.66]]
)
expected = np.array([np.diag(s) for s in exact])
checks = [
    (
        "plas4_first_9",
        np.max(abs((observed[:3] - legacy[:3]) / legacy[:3])),
        0.005,
        "plas4.dgibi RESID",
    ),
    ("cube_all_12", np.max(abs((observed - legacy) / observed)), 0.05, "cube.dgibi"),
    (
        "all_gauss_max_abs_Pa",
        np.max(abs(stress - expected[:, None, :, :])),
        0.01,
        "independent J2 solution",
    ),
]
claims = []
for name, error, tol, ref in checks:
    result.add_quantity(name, float(error), unit="Pa" if name.endswith("Pa") else "1")
    claims.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=float(error),
            expected=0.0,
            absolute_tolerance=tol,
            reference=ref,
        )
    )
result.add_verification(verification.report(*claims))
path = run.artifact("path.csv")
np.savetxt(
    path,
    np.c_[times[1:], eps0 * np.array(levels[1:]), observed, exact, legacy],
    delimiter=",",
    header="time,eps_xx,xx_Pa,yy_Pa,zz_Pa,exact_x,exact_y,exact_z,legacy_x,legacy_y,legacy_z",
    comments="",
)
result.add_artifact("stress_history", path)
result.add_artifact("all_gauss", run.artifact("gauss_Pa.npy"))
run.publish(result)
