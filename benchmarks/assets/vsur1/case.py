"""Geometry identity only: quarter-circle meridian approximated by ten SEG2 chords."""

import numpy as np
import ufl
from agentfem import mesh, project, results

run = project.current_run()
# Use one arbitrary length unit for r and z. The rotated tangent and
# chord Jacobian have length units; their squared-norm gap has length².
# The inward unit normal and its squared norm are dimensionless.
radius, segments = 10.0, 10
a = np.linspace(0, np.pi / 2, segments + 1)
curve = mesh.polyline(np.c_[radius * np.sin(a), radius * (1 - np.cos(a))])
# Evaluate at the midpoint of each chord. The normal points toward
# the centre (0, radius), opposite the clockwise-rotated tangent.
J = ufl.Jacobian(curve)
d = ufl.as_vector([J[1, 0], -J[0, 0]])
midpoint = [[0.5]]
v = results.sample_cell_points(d, reference_points=midpoint)[:, 0]
unit = results.sample_cell_points(ufl.CellNormal(curve), reference_points=midpoint)[:, 0]
length = results.sample_cell_points(ufl.JacobianDeterminant(curve), reference_points=midpoint)[
    :, 0
]
midpoints = results.sample_cell_points(ufl.SpatialCoordinate(curve), reference_points=midpoint)[
    :, 0
]
np.testing.assert_allclose(abs(length), 2 * radius * np.sin(np.pi / (4 * segments)))
if np.any(np.sum(unit * ([0.0, radius] - midpoints), axis=1) <= 0):
    raise ValueError("Inconsistent arc orientation: normal must point inward.")
norm2 = np.sum(unit**2, axis=1)
delta = np.max(abs(np.sum(v**2, axis=1) - length**2))
result = results.SimulationResult(name="Geometry only: surface normals")
path = run.artifact("arc.xdmf")
mesh.write_xdmf_mesh(path, curve)
result.add_artifact("mesh", path)
result.add_table(
    "normals",
    run.artifact("normals.csv"),
    np.c_[np.arange(segments), v, unit, length],
    columns="cell,cw_normal_r,cw_normal_z,nr,nz,J",
)
for key, value, ref in [
    ("norm_minus_jacobian", delta, 0.0),
    ("normal_min", norm2.min(), 1.0),
    ("normal_max", norm2.max(), 1.0),
    ("range", np.ptp(norm2), 0.0),
]:
    result.add_quantity(key, float(value))
    result.check_quantity(
        key,
        expected=ref,
        absolute_tolerance=1.0e-6,
        reference="vsur1: norm identities, UFL on SEG2",
    )
run.publish(result)
