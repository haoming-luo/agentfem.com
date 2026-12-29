"""Spherical shell: 100 straight meridional elements, cubic normal field."""

import os

import numpy as np
import ufl
from agentfem import fields, mesh, models, operators, project, studies, verification
from basix.ufl import element

run = project.current_run()
m = int(os.getenv("REFINE", "1"))

n = 100 * m
theta = np.linspace(0.0, np.pi / 2, n + 1)
xy = np.column_stack((np.sin(theta), 1 - np.cos(theta)))

d = mesh.from_arrays(
    cells=np.column_stack((np.arange(n), np.arange(1, n + 1))),
    coordinates=xy,
    coordinate_element=ufl.Mesh(element("Lagrange", "interval", 1, shape=(2,))),
)

model = models.create(study=studies.static_solid(dimension=2, assumption="axisymmetric"), mesh=d)
u = model.field(fields.vector_unknown(d, dim=3, name="Section"))
rim = mesh.face(d, axis="y", value=1.0, tag=2)
model.fix(u, on=mesh.face(d, axis="x", value=0.0, tag=1), component=0)
model.fix(u, on=rim, component=1)
h, weight = 0.02, 78500.0
K = operators.line_shell_operator(
    u.trial, u.test, young=2.1e11, poisson=0.3, thickness=h, axisymmetric=True
)
x, y = ufl.SpatialCoordinate(d)
J = ufl.Jacobian(d)[:, 0]
normal = ufl.as_vector((J[1], -J[0])) / ufl.sqrt(ufl.dot(J, J))
normal = normal * ufl.sign(normal[0] * x + normal[1] * (y - 1))
pressure = operators.line_shell_load(
    u.test, traction=10000.0 * normal, axisymmetric=True, name="pressure"
)
gravity = operators.line_shell_load(
    u.test, traction=(0.0, -h * weight), axisymmetric=True, name="weight"
)
edge = operators.from_ufl(2 * np.pi * 1000 * u.test[0] * rim.measure, name="radial_rim")
result = model.step(target=u, K=K, F=pressure + gravity + edge).solve_result(
    output=run.artifact("shell.xdmf"), strict_output=True
)
tip = np.isclose(u.space.tabulate_dof_coordinates()[:, 1], 1.0)
ur = u.value.x.array.reshape(-1, 3)[tip, 0].item() * 1e6
result.add_quantity("ur_B", ur, unit="um")
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="rim_displacement",
            observable="ur_B",
            actual=ur,
            expected=4.677,
            absolute_tolerance=0.05 * 4.677,
            reference="elas1: COQ2, radial rim displacement, SI",
        )
    )
)
if not (abs(ur - 4.677) < 0.05 * 4.677):
    raise ValueError("Radial displacement exceeds the reference tolerance.")
run.publish(result)
