"""Open folded Z shell in torsion. SI. MITC4+; no rotation clamp at x=0."""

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
)

run = project.current_run()
m = int(os.getenv("REFINE", "1"))
E, nu, h = 210.0e9, 0.30, 0.10
span = 10.0  # m; A is at one quarter of the span


def folded(s):
    # Walk in order along the lower flange, the web and the upper flange.
    x, w = s
    y = np.interp(w, [0, 1, 2, 3], [0, 0, 2, 2])
    z = np.interp(w, [0, 1, 2, 3], [0, 1, 1, 2])
    return np.vstack((x, y, z))


panel = mesh.mapped_grid(
    axes=(np.linspace(0.0, span, 16 * m + 1), np.linspace(0.0, 3.0, 6 * m + 1)),
    mapping=folded,
    cell_type="quadrilateral",
)
ends = mesh.partition_boundaries(
    panel, root=lambda x: np.isclose(x[0], 0), tip=lambda x: np.isclose(x[0], span)
)
model = models.create(study=studies.static_solid(dimension=3, assumption="shell"), mesh=panel)
s = model.field(fields.shell(panel))
K = operators.linear_shell_operator(s.trial, s.test, young=E, poisson=nu, thickness=h)
model.fix(s.displacement, on=ends["root"], components=(0, 1, 2))
# The three point forces on each flange give zero resultant and +1.2 MN m
# about x. FORC gives 600 kN per flange, not the header's 600 N.
# Coordinates (m) and Fz (N) stay unchanged on a refined grid.
flange_force = 600.0e3  # N per side; 1:2:1 nodal partition, lever arm 2 m
tip_points = [
    (span, 0.0, 0.0),
    (span, 0.0, 0.5),
    (span, 0.0, 1.0),
    (span, 2.0, 1.0),
    (span, 2.0, 1.5),
    (span, 2.0, 2.0),
]
forces_z = flange_force * np.array([-1, -2, -1, 1, 2, 1]) / 4
for i, (point, force) in enumerate(zip(tip_points, forces_z, strict=True), start=1):
    model.nodal_force((0.0, 0.0, force), at=point, name=f"tip_{i}")
np.testing.assert_allclose(sum(forces_z), 0.0)
np.testing.assert_allclose(
    sum(point[1] * f for point, f in zip(tip_points, forces_z, strict=True)), 2.0 * flange_force
)
result = model.step(target=s, K=K).solve_result(
    output=run.artifact("fold.xdmf"), strict_output=True, field_variables=("S_SP2",)
)

u = result.field("U")
values = results.sample_points(u, tip_points, component=2)
if not np.isclose(values @ forces_z, 2 * result.quantity("strain_energy"), rtol=1.0e-6):
    raise ValueError("Nodal work and strain energy disagree.")
# Score the lower flange membrane stress from global x,z displacement gradients.
# Average the two incident cells at A, not the separate S_SP2 visualization.
g = ufl.grad(u)
sigma = E / (1 - nu**2) * (g[0, 0] + nu * g[2, 2]) / 1.0e6
A, end = (span / 4, 0.0, 0.0), tip_points[0]
stress = float(results.sample_cell_vertices(sigma, at=A, reduction="mean", expected_cells=2))
uz_end = float(results.probe(u, at=end)[2])
result.metadata["comparison_points_m"] = {"A": list(A), "tip_supplementary_only": list(end)}
result.add_quantity("sxx_A", stress, unit="MPa")
result.add_quantity("uz_tip", uz_end, unit="m")
result.check_quantity(
    "sxx_A",
    name="axial",
    expected=-108.0,
    absolute_tolerance=5.4,
    reference="elas4: adjacent-element mean at A, MITC4+",
)
run.publish(result)
