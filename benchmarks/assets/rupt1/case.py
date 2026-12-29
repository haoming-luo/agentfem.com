"""Axial tension on a circumferentially cracked tube, SI. Linear elasticity; fixed crack, upper meridian half."""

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
    verification,
)

run = project.current_run()
R, W, H, a = 1.0, 1.1, 4.0, 0.05
E, nu = 2.0e11, 0.3
scale, unit, energy_unit = 1.0e-6, "MPa sqrt(m)", "J"
traction = 1.0e6 / (np.pi * (W**2 - R**2))
ref = traction * np.sqrt(np.pi * a) * (1.1 + 1.948 * 0.5**1.5 + 0.3342 * 0.5**4.2) * scale
tol, reference = 0.01, "rupt1 Zahoor; R/B=10, a/B=0.5"
# DA [m] advances the stationary front; keep the bore and tensile force fixed.
da = float(os.getenv("DA", "0"))
tip = R + a + da
if not R < tip < W:
    raise ValueError("A crack must leave a positive ligament.")
crack = fracture.crack_set(fracture.segment("edge", start=(R, 0.0), end=(tip, 0.0)))
radii = np.array([0.3, 0.5, 0.7]) * min(a, tip - R, W - tip)
m = int(os.getenv("REFINE", "1"))
if m < 1:
    raise ValueError("REFINE must be a positive integer.")
n = 16 * m
# Q9 displacement, structured Q1 geometry graded to the tip.
span = W - tip
rr = np.r_[
    tip - (tip - R) * np.linspace(1.0, 0.0, n + 1) ** 2,
    tip + span * np.linspace(0.0, 1.0, 2 * n + 1)[1:] ** 2,
]
zz = np.r_[
    a * np.linspace(0.0, 1.0, n + 1) ** 2, a + (H - a) * np.linspace(0.0, 1.0, 2 * n + 1)[1:] ** 2
]
domain = mesh.mapped_grid(axes=(rr, zz), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="axisymmetric"), mesh=domain
)
u = model.field(fields.displacement(domain, degree=2))
mat = constitutive.isotropic_elastic(young=E, poisson=nu, density=1.0)
model.material(mat)
r, z = ufl.SpatialCoordinate(domain)
ligament = mesh.boundary(domain, lambda X: np.isclose(X[1], 0.0) & (X[0] >= tip - 1.0e-10), tag=1)
top = mesh.face(domain, axis="y", value=H, tag=2)
model.fix(u, on=ligament, component=1)
# Positive pressure acts inward, so a negative value pulls the tube.
model.pressure(-traction, on=top)
result = model.step(target=u).solve_result(output=run.artifact("section.xdmf"), strict_output=True)

# Axisymmetric virtual crack extension. Tensor order (r,theta,z).
U = u.value
s = constitutive.stress(U, mat, study=model.study)
W0 = 0.5 * ufl.inner(s, constitutive.elasticity.strain(U, study=model.study))
dx = ufl.dx(domain=domain, metadata={"quadrature_degree": 8})
energy = results.integral(2 * np.pi * r * W0, measure=dx)
paths = fracture.dolfinx_j_integral_paths(
    domain,
    s,
    u.value,
    tip=crack.tip("edge:end"),
    integration_radii=radii,
    symmetry_factor=2,
    axisymmetric=True,
)
rows = []
for station in paths:
    J = station.total
    if not (J > 0):
        raise ValueError("Expected positive energy release.")
    K = np.sqrt(E * J / (1 - nu**2)) * scale
    rows.append((station.radius, station.bulk, station.correction, station.face_work, J, K))
path = run.artifact("rings.csv")
np.savetxt(path, rows, delimiter=",", header="R,bulk,axis_term,lip_term,J,K", comments="")
result.add_artifact("rings", path)
result.add_quantity("K1", float(np.mean(np.array(rows)[:, -1])), unit=unit)
# K1 is the summary mean. Each check points to its own physical contour.
for i, row in enumerate(rows):
    result.add_quantity(f"K1_ring{i}", float(row[-1]), unit=unit)
result.add_quantity("half_energy", float(energy), unit=energy_unit)
result.add_quantity("front_radius", tip, unit="m")
result.add_quantity("crack_length", tip - R, unit="m")
result.metadata["fixed_reference_applicable"] = da == 0.0
if da == 0.0:
    result.add_verification(
        verification.report(
            *[
                verification.VerificationClaim.compare(
                    name=f"ring{i}",
                    observable=f"K1_ring{i}",
                    actual=float(row[-1]),
                    expected=ref,
                    absolute_tolerance=tol * ref,
                    reference=reference,
                )
                for i, row in enumerate(rows)
            ]
        )
    )
run.publish(result)
