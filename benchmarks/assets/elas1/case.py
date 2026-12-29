"""A hemispherical shell under pressure, weight and a radial rim load (SI)."""

import os

import numpy as np
from agentfem import fields, mesh, models, operators, project, results, studies

run = project.current_run()
R, h = 1.0, 0.02  # midsurface radius and thickness, m
weight, p, rim_load = 78500.0, 10000.0, 1000.0  # N/m³, Pa, N/m
# Straight meridian segments with cubic normal displacement.
n = 100 * int(os.getenv("REFINE", "1"))
theta = np.linspace(0.0, np.pi / 2, n + 1)
xy = R * np.column_stack((np.sin(theta), 1 - np.cos(theta)))

d = mesh.polyline(xy)

model = models.create(study=studies.static_solid(dimension=2, assumption="axisymmetric"), mesh=d)
# Section DOFs: radial and axial translations, then meridional rotation.
u = model.field(fields.vector_unknown(d, dim=3, name="Section"))

# At the pole suppress radial motion; at B support the rim vertically.
rim = mesh.face(d, axis="y", value=R, tag=2)
model.fix(u, on=mesh.face(d, axis="x", value=0.0, tag=1), component=0)
model.fix(u, on=rim, component=1)
K = operators.line_shell_operator(
    u.trial, u.test, young=2.1e11, poisson=0.3, thickness=h, axisymmetric=True
)
# Pressure acts away from the centre, independent of segment ordering.
pressure = operators.line_shell_load(
    u.test, pressure=p, outward_from=(0.0, R), axisymmetric=True, name="pressure"
)
gravity = operators.line_shell_load(
    u.test, traction=(0.0, -h * weight), axisymmetric=True, name="weight"
)
# Convert the outward radial line load to a force on the complete rim.
edge = operators.from_ufl(2 * np.pi * R * rim_load * u.test[0] * rim.measure, name="radial_rim")
result = model.step(target=u, K=K, F=pressure + gravity + edge).solve_result(
    output=run.artifact("shell.xdmf"), strict_output=True
)

B = (R, R)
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
