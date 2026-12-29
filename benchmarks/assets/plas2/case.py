"""Cast3M plas2: perfectly plastic hollow sphere, axisymmetric, SI."""

import os

import numpy as np
from agentfem import (
    constitutive,
    fields,
    mesh,
    models,
    project,
    results,
    solvers,
    steps,
    studies,
    units,
    verification,
)

run = project.current_run()
r = int(os.getenv("SPHERE_REFINE", "1"))
a, b = 1.0e-3, 2.0e-3
# Formal benchmark: transfinite interpolation of all four boundaries.
# Use the radial option only for a mesh-sensitivity comparison.
mapping = os.getenv("SPHERE_MAP", "coons")
if mapping not in {"coons", "radial"}:
    raise ValueError("Choose coons or radial.")


def meridian(x):
    xi, eta = x
    rho = np.interp(xi, [0.0, 5 / 14, 1.0], [a, 0.0011, b])
    angle = np.pi / 2 * eta
    if mapping == "radial":
        return np.array([rho * np.cos(angle), rho * np.sin(angle)])
    base = a + (b - a) * xi
    return np.array(
        [base * np.cos(angle) + (rho - base) * (1 - eta), base * np.sin(angle) + (rho - base) * eta]
    )


# Retain the original grid connectivity and ordering.
domain = mesh.rectangle((0.0, 0.0), (1.0, 1.0), (14 * r, 16 * r), cell_type="quadrilateral")
domain.geometry.x[:, :2] = meridian(domain.geometry.x[:, :2].T).T
model = models.create(
    study=studies.static_solid(dimension=2, assumption="axisymmetric", nonlinear=True),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
metal = model.material(
    constitutive.J2LinearIsotropicHardening(
        young=200.0e9, poisson=0.3, yield_stress=300.0e6, hardening_modulus=0.0
    )
)
model.fix(u, on=mesh.face(domain, axis="y", value=0.0, tag=1), component=1)
model.fix(u, on=mesh.face(domain, axis="x", value=0.0, tag=2), component=0)
inner = mesh.boundary(domain, lambda x: np.isclose(np.hypot(x[0], x[1]), a), tag=3)
if not (len(inner.facets) == 16 * r):
    raise ValueError("Unexpected inner facet count.")
pressure_mpa = np.array([100.0, 358.9])
fractions = pressure_mpa / pressure_mpa[-1]
model.pressure(pressure_mpa[-1] * 1.0e6, on=inner)
step = model.step(
    target=u,
    material=metal,
    incrementation=steps.at(*fractions),
    quadrature_degree=2,
    progress=False,
    solver_options=solvers.newton(
        maximum_iterations=50,
        relative_tolerance=1.0e-9,
        absolute_tolerance=1.0e-7,
        line_search="backtracking",
    ),
)
values = []
for fraction in fractions:
    step.solve(until=fraction)
    values.append(float(results.sample_points(u.value, np.array([[a, 0.0]]))[0, 0]) * 1.0e6)
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
result.metadata["sphere_loading"] = dict(
    mapping=mapping,
    role="benchmark" if mapping == "coons" else "sensitivity",
    pressure_MPa=pressure_mpa.tolist(),
)
checks = []
for key, val, ref in zip(("ur_A_1", "ur_A_2"), values, (0.4, 2.83)):
    result.add_quantity(key, val, unit="um")
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=val,
            expected=ref,
            absolute_tolerance=0.035 * ref,
            reference="plas2.dgibi: inner equatorial displacement",
        )
    )
result.add_verification(verification.report(*checks))
run.publish(result)
