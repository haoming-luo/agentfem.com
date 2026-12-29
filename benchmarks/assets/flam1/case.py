"""Clamped strip, unit end force, critical load from the preloaded section."""

import os

import numpy as np
from agentfem import fields, mesh, models, operators, project, results, studies

run = project.current_run()
m = int(os.getenv("REFINE", "1"))
if m < 1:
    raise ValueError("REFINE must be a positive integer.")

# Unit-width Kirchhoff strip in the original length and force scales.
# E is force/length²; the two-node sections interpolate axial motion
# linearly and transverse motion cubically, with no transverse shear.
L, h = 10.0, 1.0
E, nu = 20000.0, 0.3
compression = 1.0  # positive magnitude per unit width, acting in -y
if not (L > 0 and h > 0 and 0 < compression < np.inf):
    raise ValueError("Use positive strip dimensions and a compressive reference load.")
n = 10 * m
xy = np.column_stack((np.full(n + 1, 50.0), np.linspace(0.0, L, n + 1)))

d = mesh.polyline(xy)

bottom = mesh.face(d, axis="y", value=0.0, tag=1)
top = mesh.face(d, axis="y", value=L, tag=2)
static = models.create(study=studies.static_solid(dimension=2, assumption="plane_stress"), mesh=d)
u0 = static.field(fields.vector_unknown(d, dim=3, name="Section"))
# Clamp all section motions here and again for the buckling perturbation.
static.fix(u0, on=bottom)
K0 = operators.line_shell_operator(u0.trial, u0.test, young=E, poisson=nu, thickness=h)
F = operators.from_ufl(-compression * u0.test[1] * top.measure, name="unit_force")
preload = static.step(target=u0, K=K0, F=F).solve_result(
    output=run.artifact("preload.xdmf"), strict_output=True
)
# SF is cellwise constant: read the longitudinal force once inside each element.
midpoints = 0.5 * (xy[:-1] + xy[1:])
section = results.sample_points(preload.field("SF"), midpoints, component=0)
force = float(np.mean(section))
tip_displacement = results.probe(u0, at=xy[-1])[1]
np.testing.assert_allclose(section, E * h * tip_displacement / L, atol=1e-10, rtol=0.0)
if not (abs(force + compression) < 1.0e-10):
    raise ValueError("Section force does not balance the compressive end load.")
stability = models.create(
    study=studies.buckling_solid(dimension=2, assumption="plane_stress"), mesh=d
)
u = stability.field(fields.vector_unknown(d, dim=3, name="Section"))
stability.fix(u, on=bottom)
K = operators.line_shell_operator(u.trial, u.test, young=E, poisson=nu, thickness=h)
result = stability.step(
    target=u, K=K, reference_axial_force=force, reference_name="static section force", modes=1
).solve_result(output=run.artifact("buckling.xdmf"), strict_output=True)
value = float(result.quantity("load_factors")[0])
result.add_quantity("lambda_1", value, unit="1")
# N0 is negative in compression (force per unit width). The positive
# multiplier scales that reference load, not the strip shortening.
result.add_quantity("N0", force)
# A larger preload reduces lambda in inverse proportion. The deck value
# below is for unit preload, not the product lambda * abs(N0).
deck_factor, tolerance = 41.123, 41.123e-5
result.check_quantity(
    "lambda_1",
    name="Euler_limit",
    expected=deck_factor,
    absolute_tolerance=tolerance,
    strict=True,
    reference="flam1, 0.001 percent",
)
run.publish(result)
