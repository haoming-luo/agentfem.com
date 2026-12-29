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
)

run = project.current_run()
L, E, nu, A, I, J = np.pi * np.sqrt(10.0) / 2, 2.0e11, 0.3, 1000.0, 0.0001, 1000.0
n = 8 * int(os.getenv("REFINE", "1"))
h, G = L / n, E / (2 * (1 + nu))
# Foundation modulus k in N/m² gives k*h N/m per interior node.
# q and P act along −y; end couples are −M at A and +M at B about z.
k, q, P, M = 840000.0, -5000.0, -10000.0, 15000.0
nodes = np.linspace(-L / 2, L / 2, n + 1)
line = mesh.polyline(np.column_stack((nodes, np.zeros((n + 1, 2)))))
model = models.create(study=studies.static_solid(dimension=3), mesh=line, units=units.si())
u = model.field(fields.vector_unknown(line, name="generalized", dim=6))
# Planar bending: pins A and B suppress translations but allow rotation about z.
pin_A = mesh.plane("x", -L / 2)
pin_B = mesh.plane("x", L / 2)
model.fix(u, location=pin_A | pin_B, components=(0, 1))
model.fix(u, location=mesh.everywhere(), components=(2, 3, 4))
beam = operators.timoshenko_beam_operator(
    u.trial, u.test, frame=np.eye(3), rigidities=(E * A, G * A, G * A, G * J, E * I, E * I)
)

# Vertex quadrature gives half the spring weight to each end node.
x = ufl.SpatialCoordinate(line)[0]
dv = ufl.Measure("dx", domain=line, metadata={"quadrature_rule": "vertex", "quadrature_degree": 1})
foundation = operators.from_ufl(
    k * u.trial[1] * u.test[1] * dv, name="lumped_springs", kind="elastic_support"
)
# Both cells adjacent to D contribute P/2 at their common endpoint; the couples are opposite.
F = operators.from_ufl(
    (q + ufl.conditional(ufl.lt(abs(x), h / 2), P / h, 0.0)) * u.test[1] * dv
    + M * 2 * x / L * u.test[5] * ufl.ds,
    name="transverse_and_couples",
)
step = model.step(target=u, K=beam + foundation, F=F)
result = step.solve_result(output=run.artifact("beam.xdmf"), strict_output=True)

# Read the nodes in physical order A–D–B, independent of the solver numbering.
coordinates, section = results.nodal_values(u)
w, theta = section[np.argsort(coordinates[:, 0])][:, [1, 5]].T

# Independent free body of the left half: include the net nodal loads and pin force.
p = (q - k * w) * h
p[[0, -1]] *= 0.5
p[n // 2] += P
RA = results.reaction_resultant(step, on=pin_A, component=1)
RB = results.reaction_resultant(step, on=pin_B, component=1)
result.add_quantity("fy_B", RB, unit="N")
MD = M + RA * L / 2 - p[: n // 2] @ nodes[: n // 2]
result.add_table("line", run.artifact("line.csv"), np.c_[nodes, w, theta, p], columns="x,uy,rz,fy")

for key, value, ref, unit in [
    ("rz_A", theta[0], -0.003045, "rad"),
    ("fy_A", RA, 11674.0, "N"),
    ("uy_D", w[n // 2], -0.00423326, "m"),
    ("mz_D", MD, 33840.0, "N m"),
]:
    result.add_quantity(key, float(value), unit=unit)
    result.check_quantity(
        key,
        expected=ref,
        absolute_tolerance=0.05 * abs(ref),
        reference="elas13.dgibi; section moment by equilibrium",
    )
for name in ("relative_force_balance_error", "relative_moment_balance_error"):
    result.check_quantity(
        name,
        expected=0.0,
        absolute_tolerance=1.0e-7,
        reference="independent force and torque equilibrium; includes nodal couples",
    )
for key, ref in (
    ("external_force_resultant", q * L + P),
    ("strong_reaction_force_resultant", RA + RB),
    ("elastic_support_force_resultant", -k * np.dot(w, np.r_[0.5, np.ones(n - 1), 0.5]) * h),
):
    if not (np.isclose(result.quantity(key)[1], ref, rtol=1.0e-10)):
        raise ValueError(f"{key}: the y component differs from {ref:g} N.")
run.publish(result)
