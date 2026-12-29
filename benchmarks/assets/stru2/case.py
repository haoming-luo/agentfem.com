"""Orthotropic square in plane stress, SI; same physical configuration as orth6."""

import numpy as np
from agentfem import (
    constitutive,
    fields,
    materials,
    mesh,
    models,
    project,
    results,
    studies,
    units,
    verification,
)

run = project.current_run()
domain = mesh.rectangle((-0.5, -0.5), (0.5, 0.5), (10, 10), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
lamina = constitutive.orthotropic_plane_stress_2d(
    ex=2.5737e10, ey=7.377e9, nuxy=0.31, gxy=2.319e9, density=1.0
)
model.material(lamina, orientation=materials.MaterialFrame.from_angle(30.0))
model.clamp(u, on=mesh.face(domain, axis="x", value=-0.5, tag=1))
model.traction((1.0e6, 0.0), on=mesh.face(domain, axis="x", value=0.5, tag=2))
result = model.step(target=u).solve_result(output=run.artifact("plate.xdmf"), strict_output=True)
probes = results.sample_points(u.value, np.array([[0.5, 0.5], [0.5, -0.5], [0.0, 0.0]]))
claims = []
for point, disp, ref in zip("ADE", probes, [[1.098, -1.309], [1.003, -0.7134], [0.4768, -0.4965]]):
    for axis, value, target in zip("xy", disp, ref):
        name = "u" + axis + "_" + point
        result.add_quantity(name, float(value), unit="m")
        claims.append(
            verification.VerificationClaim.compare(
                name=name,
                observable=name,
                actual=float(value),
                expected=target * 1.0e-4,
                absolute_tolerance=abs(target) * 5.0e-6,
                reference="stru2.dgibi" + (" additional check" if name == "uy_E" else ""),
            )
        )
result.add_verification(verification.report(*claims))
run.publish(result)
