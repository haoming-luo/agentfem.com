"""Pinch a clamped-end cylinder at midspan using a quarter circumference and half length."""

import os

import numpy as np
from agentfem import (
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
)

run = project.current_run()
# Original length and force scales: R, half-span L, h and uz use length,
# E uses force/length². P is the force on this reduced sector alone.
R, L, h, E, nu, P = 7.0, 70.0, 0.1, 3.0e7, 0.3, 2500.0
nt, nz = 6, 30
m = int(os.getenv("REFINE", "1"))

# Alternate triangle diagonals around the circumference, not along the axis.
diagonal = os.getenv("DIAGONAL", "alternate_i")
panel = mesh.mapped_grid(
    axes=(np.linspace(0, np.pi / 2, nt * m + 1), np.linspace(0, L, nz * m + 1)),
    mapping=lambda s: np.vstack((R * np.cos(s[0]), s[1], R * np.sin(s[0]))),
    cell_type="triangle",
    diagonal=diagonal,
)
edges = mesh.partition_boundaries(
    panel,
    base=lambda x: np.isclose(x[1], 0),
    mid=lambda x: np.isclose(x[1], L),
    side=lambda x: np.isclose(x[2], 0),
    crown=lambda x: np.isclose(x[0], 0),
)
model = models.create(study=studies.static_solid(dimension=3, assumption="shell"), mesh=panel)
s = model.field(fields.shell(panel, interpolation="DKT"))
K = operators.linear_shell_operator(s.trial, s.test, young=E, poisson=nu, thickness=h)

# Each symmetry plane blocks normal motion and both tangential rotations.
for edge, normal, tangent in [("side", 2, (0, 1)), ("crown", 0, (1, 2)), ("mid", 1, (0, 2))]:
    model.fix(s.displacement, on=edges[edge], component=normal)
    model.fix(s.rotation, on=edges[edge], components=tangent)
# Unlike elas3, the end at y=0 is clamped in all six degrees of freedom.
model.clamp(s, on=edges["base"])
load_point = (0.0, L, R)
model.nodal_force((0.0, 0.0, -P), at=load_point)
result = model.step(target=s, K=K).solve_result(
    output=run.artifact("shell.xdmf"), strict_output=True
)
result.metadata["mesh_policy"] = {
    "diagonal": diagonal,
    "angular": nt * m,
    "axial": nz * m,
    "base": "clamped",
}

# The work of the single pinching load is twice the elastic energy.
u = result.field("U")
loaded, base = results.sample_points(u, [load_point, (R, 0.0, 0.0)])
uz = float(loaded[2])
if not np.isclose(2 * result.quantity("strain_energy"), -P * uz, rtol=1.0e-6):
    raise ValueError("Work and strain energy disagree.")
result.add_quantity("uz", uz, unit="original")
result.add_quantity("ux_base", float(base[0]), unit="original")
# Fixed linear DKT target, not a large-motion prediction even though |uz| > h.
ref, tol = -1.140, 6.0e-4
result.check_quantity(
    "uz",
    name="deflection",
    expected=ref,
    absolute_tolerance=tol * abs(ref),
    reference="Original DKT target; linear faceted shell",
)
run.publish(result)
