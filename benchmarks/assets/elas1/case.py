"""A hemispherical shell under pressure, weight and a radial rim load (SI)."""

import os

import numpy as np
from agentfem import fields, mesh, models, operators, project, results, studies

run = project.current_run()
# Straight meridian segments with cubic normal displacement.
n = 100 * int(os.getenv("REFINE", "1"))
theta = np.linspace(0.0, np.pi / 2, n + 1)
xy = np.column_stack((np.sin(theta), 1 - np.cos(theta)))

d = mesh.polyline(xy)

model = models.create(study=studies.static_solid(dimension=2, assumption="axisymmetric"), mesh=d)
u = model.field(fields.vector_unknown(d, dim=3, name="Section"))

# At the pole suppress radial motion; at B support the rim vertically.
rim = mesh.face(d, axis="y", value=1.0, tag=2)
model.fix(u, on=mesh.face(d, axis="x", value=0.0, tag=1), component=0)
model.fix(u, on=rim, component=1)
h, weight = 0.02, 78500.0
K = operators.line_shell_operator(
    u.trial, u.test, young=2.1e11, poisson=0.3, thickness=h, axisymmetric=True
)
# Pressure acts away from the centre, independent of segment ordering.
pressure = operators.line_shell_load(
    u.test, pressure=10000.0, outward_from=(0.0, 1.0), axisymmetric=True, name="pressure"
)
gravity = operators.line_shell_load(
    u.test, traction=(0.0, -h * weight), axisymmetric=True, name="weight"
)
# A radial line load of 1000 N/m acts around the full unit-radius rim.
edge = operators.from_ufl(2 * np.pi * 1000 * u.test[0] * rim.measure, name="radial_rim")
result = model.step(target=u, K=K, F=pressure + gravity + edge).solve_result(
    output=run.artifact("shell.xdmf"), strict_output=True
)

B = (1.0, 1.0)
ur = results.probe(u, at=B)[0] * 1e6
result.add_quantity("ur_B", ur, unit="um")
result.check_quantity(
    "ur_B",
    name="rim_displacement",
    expected=4.677,
    absolute_tolerance=0.05 * 4.677,
    reference="elas1: COQ2, radial rim displacement, SI",
)
if not abs(ur - 4.677) < 0.05 * 4.677:
    raise ValueError("Radial displacement exceeds the reference tolerance.")
run.publish(result)
