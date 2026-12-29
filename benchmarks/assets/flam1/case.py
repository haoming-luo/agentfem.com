"""Clamped strip, unit end force, critical load from the preloaded section."""

import os

import numpy as np
import ufl
from agentfem import fields, mesh, models, operators, project, studies, verification
from basix.ufl import element

run = project.current_run()
m = int(os.getenv("REFINE", "1"))

L, h, E, nu = 10.0, 1.0, 20000.0, 0.3
n = 10 * m
xy = np.column_stack((np.full(n + 1, 50.0), np.linspace(0.0, L, n + 1)))

d = mesh.from_arrays(
    cells=np.column_stack((np.arange(n), np.arange(1, n + 1))),
    coordinates=xy,
    coordinate_element=ufl.Mesh(element("Lagrange", "interval", 1, shape=(2,))),
)

bottom = mesh.face(d, axis="y", value=0.0, tag=1)
top = mesh.face(d, axis="y", value=L, tag=2)
static = models.create(study=studies.static_solid(dimension=2, assumption="plane_stress"), mesh=d)
u0 = static.field(fields.vector_unknown(d, dim=3, name="Section"))
static.fix(u0, on=bottom)
K0 = operators.line_shell_operator(u0.trial, u0.test, young=E, poisson=nu, thickness=h)
F = operators.from_ufl(-u0.test[1] * top.measure, name="unit_force")
preload = static.step(target=u0, K=K0, F=F).solve_result(
    output=run.artifact("preload.xdmf"), strict_output=True
)
tip = np.isclose(u0.space.tabulate_dof_coordinates()[:, 1], L)
section = preload.fields["SF"].field.x.array.reshape(-1, 2)[:, 0]
force = float(np.mean(section))
np.testing.assert_allclose(
    section, E * h * u0.value.x.array.reshape(-1, 3)[tip, 1].item() / L, atol=1e-10, rtol=0.0
)
if not (abs(force + 1.0) < 1.0e-10):
    raise ValueError("Unexpected axial force.")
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
result.add_quantity("N0", force)
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="Euler_limit",
            observable="lambda_1",
            actual=value,
            expected=41.123,
            absolute_tolerance=41.123e-5,
            reference="flam1, 0.001 percent",
        )
    )
)
if not (abs(value - 41.123) < 41.123e-5):
    raise ValueError("Critical load differs from the reference.")
run.publish(result)
