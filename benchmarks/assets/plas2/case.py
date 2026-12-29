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
)

run = project.current_run()
r = int(os.getenv("SPHERE_REFINE", "1"))
a, b = 1.0e-3, 2.0e-3
# Five of fourteen base intervals reach 1.1 mm on the two straight edges.
transition_radius = 0.0011
if r < 1 or not a < transition_radius < b:
    raise ValueError("Require positive refinement and a transition radius inside the wall.")
# Formal benchmark: transfinite interpolation of all four boundaries.
# Use the radial option only for a mesh-sensitivity comparison.
mapping = os.getenv("SPHERE_MAP", "coons")
if mapping not in {"coons", "radial"}:
    raise ValueError("Choose coons or radial.")


def meridian(x):
    xi, eta = x
    rho = np.interp(xi, [0.0, 5 / 14, 1.0], [a, transition_radius, b])
    angle = np.pi / 2 * eta
    if mapping == "radial":
        return np.array([rho * np.cos(angle), rho * np.sin(angle)])
    base = a + (b - a) * xi
    return np.array(
        [
            base * np.cos(angle) + (rho - base) * (1 - eta),
            base * np.sin(angle) + (rho - base) * eta,
        ]
    )


# Map the existing rectangle in place to preserve the original cell and node ordering.
domain = mesh.rectangle((0.0, 0.0), (1.0, 1.0), (14 * r, 16 * r), cell_type="quadrilateral")
logical = domain.geometry.x[:, :2]
logical[:] = meridian(logical.T).T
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
# Positive cavity pressure pushes the solid outward. At the equator
# the radial displacement is the first component of the meridian field.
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
    values.append(float(results.probe(u, at=(a, 0.0))[0]) * 1.0e6)
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
result.metadata["sphere_loading"] = {
    "mapping": mapping,
    "role": "benchmark" if mapping == "coons" else "sensitivity",
    "pressure_MPa": pressure_mpa.tolist(),
}
for key, val, ref in zip(("ur_A_1", "ur_A_2"), values, (0.4, 2.83), strict=True):
    result.add_quantity(key, val, unit="um")
    result.check_quantity(
        key,
        expected=ref,
        absolute_tolerance=0.035 * ref,
        reference="plas2.dgibi: inner equatorial displacement",
    )
run.publish(result)
