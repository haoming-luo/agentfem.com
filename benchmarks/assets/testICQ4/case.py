"""Mean dilatation Q4: compare with ICQ4, in-plane dilatation projection."""

import os

import numpy as np
import ufl
from agentfem import (
    constitutive,
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
    verification,
)

run = project.current_run()
degree, n = 1, int(os.getenv("PATCH_N", "10"))
E, nu, p, b = 2.0e11, 0.499, 1.0e5, 0.001
L = 100.0
domain = mesh.rectangle((0.0, 0.0), (L, L), (n, n), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_strain"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=degree))
mat = model.material(constitutive.isotropic_elastic(young=E, poisson=nu, density=1.0))
bottom, right, top, left = [
    mesh.face(domain, axis=a, value=v, tag=i + 1)
    for i, (a, v) in enumerate([("y", 0.0), ("x", L), ("y", L), ("x", 0.0)])
]
model.fix(u, on=bottom, component=1)
model.fix(u, on=left, component=1)
model.fix(u, location=lambda x: np.isclose(x[0], 0.0) & np.isclose(x[1], 0.0), component=0)
# The original four pressure terms plus linear normal and tangential loads.
x, y = ufl.SpatialCoordinate(domain)
k = 2 * b * p
model.traction(ufl.as_vector((0.0, p - k * x)), on=bottom)
model.traction(ufl.as_vector((-p - k * L, k * y)), on=right)
model.traction(ufl.as_vector((k * L, -p + k * x)), on=top)
model.traction(ufl.as_vector((p, -k * y)), on=left)
K = operators.elastic_stiffness(u, mat, study=model.study, mean_dilatation="in_plane")
result = model.step(target=u, K=K).solve_result(
    output=run.artifact("results.xdmf"), strict_output=True
)
uy = float(results.sample_points(u.value, np.array([[L, L]]))[0, 1])
# Full 3D mean stress incl. sigma_zz; the Q4 centre gives the exact cell mean of div(u).
mean = E / (3 * (1 - 2 * nu)) * ufl.div(u.value)
lo, hi = results.quadrature_extrema(mean, domain, degree=1)
ref = L * L * p * b / (E / (2 * (1 + nu)))
checks = []
for name, value, target, unit in [("uy_corner", uy, ref, "m"), ("mean_stress_max", hi, -p, "Pa")]:
    result.add_quantity(name, value, unit=unit)
    checks.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=value,
            expected=target,
            absolute_tolerance=0.01 * abs(target),
            reference="testICQ4.dgibi / in-plane B-bar",
        )
    )
result.add_quantity("poisson_used", nu, unit="1")
result.add_quantity("mean_min", lo, unit="Pa")
result.add_quantity("degree_used", degree, unit="1")
result.add_quantity("cells_side", n, unit="1")
result.add_verification(verification.report(*checks))
run.publish(result)
