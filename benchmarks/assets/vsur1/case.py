"""Geometry identity only: quarter-circle meridian approximated by ten SEG2 chords."""

import numpy as np
import ufl
from agentfem import mesh, project, results, verification
from basix.ufl import element

run = project.current_run()
radius, segments = 10.0, 10
a = np.linspace(0, np.pi / 2, segments + 1)
curve = mesh.from_arrays(
    cells=np.c_[np.arange(segments), np.arange(1, segments + 1)],
    coordinates=np.c_[radius * np.sin(a), radius * (1 - np.cos(a))],
    coordinate_element=ufl.Mesh(element("Lagrange", "interval", 1, shape=(2,))),
)
# Evaluate at the midpoint of each chord. The normal points toward
# the centre (0, radius), opposite the clockwise-rotated tangent.
J = ufl.Jacobian(curve)
d = ufl.as_vector([J[1, 0], -J[0, 0]])
X = [[0.5]]
ids = np.arange(segments)
v = results.sample_cell_points(d, reference_points=X)[:, 0]
unit = results.sample_cell_points(ufl.CellNormal(curve), reference_points=X)[:, 0]
length = results.sample_cell_points(ufl.JacobianDeterminant(curve), reference_points=X)[:, 0]
np.testing.assert_allclose(abs(length), 2 * radius * np.sin(np.pi / (4 * segments)))
midpoints = results.sample_cell_points(ufl.SpatialCoordinate(curve), reference_points=X)[:, 0]
if np.any(np.sum(unit * ([0.0, radius] - midpoints), axis=1) <= 0):
    raise ValueError("Inconsistent arc orientation: normal must point inward.")
norm2 = np.sum(unit**2, axis=1)
delta = np.max(abs(np.sum(v**2, axis=1) - length**2))
result = results.SimulationResult(name="Geometry only: surface normals")
path = run.artifact("arc.xdmf")
mesh.write_xdmf_mesh(path, curve)
result.add_artifact("mesh", path)
trace = run.artifact("normals.csv")
np.savetxt(
    trace,
    np.c_[ids, v, unit, length],
    delimiter=",",
    header="cell,cw_normal_r,cw_normal_z,nr,nz,J",
    comments="",
)
result.add_artifact("normals", trace)
checks = []
for key, value, ref in [
    ("norm_minus_jacobian", delta, 0.0),
    ("normal_min", norm2.min(), 1.0),
    ("normal_max", norm2.max(), 1.0),
    ("range", np.ptp(norm2), 0.0),
]:
    result.add_quantity(key, float(value))
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(value),
            expected=ref,
            absolute_tolerance=1.0e-6,
            reference="vsur1: norm identities, UFL on SEG2",
        )
    )
result.add_verification(verification.report(*checks))
run.publish(result)
