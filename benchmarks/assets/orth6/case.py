"""Cast3M orth6: 30 degree lamina under uniform edge traction. SI, unit thickness."""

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
n, angle = 10, 30.0
domain = mesh.rectangle((-0.5, -0.5), (0.5, 0.5), (n, n), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
lamina = constitutive.orthotropic_plane_stress_2d(
    ex=2.5737e10, ey=7.377e9, nuxy=0.31, gxy=2.319e9, density=1.0
)
ply = model.material(lamina, orientation=materials.MaterialFrame.from_angle(angle))
model.fix(u, on=mesh.face(domain, axis="x", value=-0.5, tag=1))
# Consistent nodal forces on 10 Q1 edges: 50 kN at ends, 100 kN at interior nodes.
model.traction((1.0e6, 0.0), on=mesh.face(domain, axis="x", value=0.5, tag=2))
result = model.step(target=u).solve_result(output=run.artifact("results.xdmf"), strict_output=True)

# A, D and E are displacement probes. At E, average the four corner
# stresses in global coordinates. The constitutive law rotates the material.
A, D, E = (0.5, 0.5), (0.5, -0.5), (0.0, 0.0)
v = results.sample_points(u.value, [A, D, E])
stress = constitutive.stress(u.value, ply, study=model.study)
sxx = results.sample_cell_vertices(stress[0, 0], at=E, reduction="mean", expected_cells=4)
names = ("UA", "VA", "UD", "VD", "UE", "VE", "SMXXE")
ref = np.array([1.10e-4, -1.31e-4, 9.95e-5, -7.17e-5, 4.77e-5, -4.98e-5, 1.02e6])
actual = np.r_[v.ravel(), sxx]
error = abs(actual / ref - 1)
for name, value in zip(names, actual):
    result.add_quantity(name, float(value), unit="Pa" if name == "SMXXE" else "m")
claims = []
# The original maximum omits VE. Check it separately in the inclusive maximum.
for label, indices in [("original", [0, 1, 2, 3, 4, 6]), ("including_VE", list(range(7)))]:
    err = float(max(error[indices]))
    result.add_quantity(label, err, unit="1")
    claims.append(
        verification.VerificationClaim.compare(
            name=label,
            observable=label,
            actual=err,
            expected=0.0,
            absolute_tolerance=0.01,
            reference="orth6.dgibi",
        )
    )
result.add_verification(verification.report(*claims))
path = run.artifact("probes.csv")
np.savetxt(
    path,
    np.column_stack((names, actual, ref, error)),
    fmt="%s",
    delimiter=",",
    header="probe,AF_SI,ref_SI,relative_error",
    comments="",
)
result.add_artifact("probes", path)
run.publish(result)
