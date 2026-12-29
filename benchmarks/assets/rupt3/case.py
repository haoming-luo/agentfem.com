"""rupt3: quarter plate, stationary central crack. SI. K reported in original daN/mm^1.5."""

import os

import numpy as np
import ufl
from agentfem import (
    constitutive,
    fields,
    fracture,
    mesh,
    models,
    project,
    results,
    studies,
    units,
    verification,
)

run = project.current_run()
a, W, H = 0.100, 0.200, 0.600
E, nu, p = 2.0e11, 0.30, 1.0e7
da = float(os.getenv("CRACK_DELTA_MM", "0")) * 0.001
a += da
if not 0.04 < a < W - 0.04:
    raise ValueError("The 40 mm contour must clear both sides of the plate.")
n = 12 * int(os.environ.get("CRACK_REFINE", "1"))
if n < 12:
    raise ValueError("CRACK_REFINE must be a positive integer.")
# Structured Q2 mesh graded towards (a,0); a is exactly a boundary vertex.
x_stations = np.r_[
    a * (1.0 - np.linspace(1.0, 0.0, n + 1) ** 2),
    a + (W - a) * np.linspace(0.0, 1.0, 2 * n + 1)[1:] ** 2,
]
y_stations = H * np.linspace(0.0, 1.0, 3 * n + 1) ** 2
# Keep the original rectangle's y-fast station order for field comparisons.
# The physical coordinates and displacement components are always (x,y).
domain = mesh.mapped_grid(
    axes=(y_stations, x_stations), mapping=lambda yx: yx[::-1], cell_type="quadrilateral"
)
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_strain"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=2))
material = model.material(constitutive.isotropic_elastic(young=E, poisson=nu, density=1.0))
model.fix(u, on=mesh.face(domain, axis="x", value=0.0, tag=1), component=0)
ligament = mesh.boundary(domain, lambda X: np.isclose(X[1], 0.0) & (X[0] >= a - 1.0e-10), tag=2)
lip = mesh.boundary(domain, lambda X: np.isclose(X[1], 0.0) & (X[0] <= a + 1.0e-10), tag=3)
if not (len(lip.facets) == n and len(ligament.facets) == 2 * n):
    raise ValueError("Unexpected crack lip or ligament facet count.")
model.fix(u, on=ligament, component=1)
# Negative pressure gives outward tension on the top edge only.
model.pressure(-p, on=mesh.face(domain, axis="y", value=H, tag=4))
result = model.step(target=u).solve_result(output=run.artifact("plate.xdmf"), strict_output=True)
# The crack is traction-free; double the upper-half J by symmetry.
grad = ufl.grad(u.value)
sigma = constitutive.stress(u.value, material, study=model.study)
energy = 0.5 * ufl.inner(sigma, ufl.sym(grad))
dx = ufl.dx(domain=domain, metadata={"quadrature_degree": 8})
crack = fracture.crack_set(fracture.segment("edge", start=(0.0, 0.0), end=(a, 0.0)))
paths = fracture.dolfinx_j_integral_paths(
    domain,
    sigma,
    u.value,
    tip=crack.tip("edge:end"),
    integration_radii=(0.02, 0.03, 0.04),
    symmetry_factor=2,
    face_tractions=(),
)
if not (all(station.face_work == 0.0 for station in paths)):
    raise ValueError("Expected traction-free crack faces.")
rows = []
for station in paths:
    J = station.total
    if not (J > 0):
        raise ValueError("Expected positive energy release.")
    K = np.sqrt(E * J / (1 - nu**2)) * (0.001**1.5) / 10
    rows.append((station.radius, station.bulk, station.correction, station.face_work, J, K))
aK = np.array(rows)[:, -1]
path = run.artifact("J.csv")
np.savetxt(
    path,
    rows,
    delimiter=",",
    header="R_m,bulk,axis_term,lip_term,J_N_per_m,K_original",
    comments="",
)
result.add_artifact("contours", path)
target = 20.8426
result.add_quantity("K1", float(aK.mean()), unit="daN/mm^1.5")
# K1 is the summary mean. Each check points to its own physical contour.
for i, row in enumerate(rows):
    result.add_quantity(f"K1_ring{i}", float(row[-1]), unit="daN/mm^1.5")
result.add_quantity("spread", float(np.ptp(aK) / aK.mean()), unit="1")
result.add_quantity("a_m", a, unit="m")
result.add_quantity("energy_per_thickness", float(results.integral(energy, measure=dx)), unit="J/m")
result.metadata["fixed_reference_applicable"] = da == 0.0
if da == 0.0:
    result.add_verification(
        verification.report(
            *[
                verification.VerificationClaim.compare(
                    name=f"ring{i}",
                    observable=f"K1_ring{i}",
                    actual=float(k),
                    expected=target,
                    absolute_tolerance=0.05 * target,
                    reference="rupt3.dgibi: domain J on Q9 mesh",
                )
                for i, k in enumerate(aK)
            ]
        )
    )
run.publish(result)
