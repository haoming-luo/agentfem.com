"""Pinned beam, nodal foundation springs, distributed and point forces, end couples. SI."""

import os

import numpy as np
import ufl
from agentfem import (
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
from basix.ufl import element

run = project.current_run()
L, E, nu, A, I, J = np.pi * np.sqrt(10.0) / 2, 2.0e11, 0.3, 1000.0, 0.0001, 1000.0
n = 8 * int(os.getenv("REFINE", "1"))
h, G = L / n, E / (2 * (1 + nu))
k, q, P, M = 840000.0, -5000.0, -10000.0, 15000.0
nodes = np.linspace(-L / 2, L / 2, n + 1)
line = mesh.from_arrays(
    cells=np.column_stack((np.arange(n), np.arange(1, n + 1))),
    coordinates=np.column_stack((nodes, nodes * 0, nodes * 0)),
    coordinate_element=ufl.Mesh(element("Lagrange", "interval", 1, shape=(3,))),
)
model = models.create(study=studies.static_solid(dimension=3), mesh=line, units=units.si())
u = model.field(fields.vector_unknown(line, name="generalized", dim=6))
model.fix(u, location=lambda x: np.isclose(abs(x[0]), L / 2), components=(0, 1))
model.fix(u, location=lambda x: np.full(x.shape[1], True), components=(2, 3, 4))
beam = operators.timoshenko_beam_operator(
    u.trial, u.test, frame=np.eye(3), rigidities=(E * A, G * A, G * A, G * J, E * I, E * I)
)
x = ufl.SpatialCoordinate(line)[0]
dv = ufl.Measure("dx", domain=line, metadata={"quadrature_rule": "vertex", "quadrature_degree": 1})
foundation = operators.from_ufl(
    k * u.trial[1] * u.test[1] * dv, name="lumped_springs", kind="elastic_support"
)
# Central force distributed over the nearest two cells by endpoint quadrature.
F = operators.from_ufl(
    (q + ufl.conditional(ufl.lt(abs(x), h / 2), P / h, 0.0)) * u.test[1] * dv
    + M * 2 * x / L * u.test[5] * ufl.ds,
    name="transverse_and_couples",
)
step = model.step(target=u, K=beam + foundation, F=F)
result = step.solve_result(output=run.artifact("beam.xdmf"), strict_output=True)
dofs = np.argsort(u.space.tabulate_dof_coordinates()[:, 0])
w, theta = u.value.x.array.reshape(-1, 6)[dofs][:, [1, 5]].T
# Strong pin reaction from the algebraic residual; check both pins independently.
p = (q - k * w) * h
p[[0, -1]] *= 0.5
p[n // 2] += P
RA = results.reaction_resultant(step, on=lambda x: np.isclose(x[0], -L / 2), component=1)
RB = results.reaction_resultant(step, on=lambda x: np.isclose(x[0], L / 2), component=1)
result.add_quantity("fy_B", RB, unit="N")
MD = M + RA * L / 2 - p[: n // 2] @ nodes[: n // 2]
csv = run.artifact("line.csv")
np.savetxt(csv, np.c_[nodes, w, theta, p], delimiter=",", header="x,uy,rz,fy", comments="")
result.add_artifact("line", csv)
checks = []
for key, value, ref, unit in zip(
    ["rz_A", "fy_A", "uy_D", "mz_D"],
    [theta[0], RA, w[n // 2], MD],
    [-0.003045, 11674.0, -0.00423326, 33840.0],
    ["rad", "N", "m", "N m"],
):
    result.add_quantity(key, float(value), unit=unit)
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(value),
            expected=ref,
            absolute_tolerance=0.05 * abs(ref),
            reference="elas13.dgibi; section moment by equilibrium",
        )
    )
for name in ("relative_force_balance_error", "relative_moment_balance_error"):
    checks.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=float(result.quantity(name)),
            expected=0.0,
            absolute_tolerance=1.0e-7,
            reference="independent force and torque equilibrium; includes nodal couples",
        )
    )
for key, ref in (
    ("external_force_resultant", q * L + P),
    ("strong_reaction_force_resultant", RA + RB),
    ("elastic_support_force_resultant", -k * np.dot(w, np.r_[0.5, np.ones(n - 1), 0.5]) * h),
):
    if not (np.isclose(result.quantity(key)[1], ref, rtol=1.0e-10)):
        raise ValueError("The measured component differs from the reference.")
result.add_verification(verification.report(*checks))
run.publish(result)
