"""Quarter cylinder with a central penny crack. 3D, symmetry, mm and daN."""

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
    studies,
    verification,
)

run = project.current_run()
E, nu, a, R, H = 20000.0, 0.3, 8.0, 100.0, 100.0
sectors = int(os.getenv("SECTORS", "6"))
n = int(os.getenv("NR", "6"))
if sectors < 2 or sectors % 2 or n < 1:
    raise ValueError("Require positive NR and a positive even SECTORS.")
reference_K = 638.47  # daN/mm^1.5, common reference for both methods
# Q2 hex geometry and displacement. The lower face is free at r < a;
# the uncracked ligament has zero axial motion. Grade the front from both sides.
r_grid = np.r_[
    a - 4 * np.linspace(1.0, 0.0, n + 1) ** 2,
    a + 4 * np.linspace(0.0, 1.0, n + 1)[1:] ** 2,
    16.0,
    24.0,
    40.0,
    65.0,
    R,
]
z_grid = np.r_[4 * np.linspace(0.0, 1.0, n + 1) ** 2, 8.0, 14.0, 24.0, 40.0, 65.0, H]
d = mesh.quarter_cylinder_grid(
    core_width=2.0, sectors=sectors, radii=r_grid, heights=z_grid, geometry_degree=2
)
m = models.create(study=studies.static_solid(dimension=3), mesh=d)
u = m.field(fields.displacement(d, degree=2))
mat = constitutive.isotropic_elastic(young=E, poisson=nu, density=1.0)
m.material(mat)
for j, name in enumerate(["x", "y"]):
    m.fix(u, on=mesh.face(d, axis=name, value=0.0, tag=j + 1), component=j)
outer = mesh.boundary(
    d, lambda x: np.isclose(x[2], 0.0) & (np.hypot(x[0], x[1]) >= a - 1e-7), tag=3
)
m.fix(u, on=outer, component=2)
m.fix(u, on=mesh.face(d, axis="z", value=H, tag=4), component=2, value=1.0)
result = m.step(target=u).solve_result(output=run.artifact("penny.xdmf"), strict_output=True)
# Local virtual crack extension: two angular quadratic hat functions
# on the first sector. Divide the work by the weighted front length.
X, Y, Z = ufl.SpatialCoordinate(d)
r = ufl.sqrt(X * X + Y * Y)
t = ufl.atan2(Y, X) / (np.pi / 2 / sectors)
sigma = constitutive.stress(u.value, mat, study=m.study)
values = []
for ring in [2.4, 3.2, 4.0]:
    rho2 = ((r - a) ** 2 + Z * Z) / ring**2
    q = ufl.conditional(ufl.lt(rho2, 1.0), (1 - rho2) ** 3, 0.0)
    row = []
    for phi, fraction in [((1 - t) * (1 - 2 * t), 1 / 6), (4 * t * (1 - t), 2 / 3)]:
        ext = ufl.conditional(ufl.lt(t, 1.0), phi, 0.0) * q * ufl.as_vector([X / r, Y / r, 0.0])
        length = a * np.pi / 2 / sectors * fraction
        J = fracture.dolfinx_front_j_integral(
            d, sigma, u.value, extension=ext, weighted_length=length, symmetry_factor=2.0
        )
        if not (J > 0):
            raise ValueError("Expected positive energy release.")
        row.append(np.sqrt(J * E / (1 - nu**2)))
    values.append([ring, *row])
path = run.artifact("front.csv")
np.savetxt(path, values, delimiter=",", header="radius,K_corner,K_mid", comments="")
result.add_artifact("front", path)
# Strict limits use computed K, not the reference, as denominator.
for i, (name, tol) in enumerate([("corner", 0.009), ("mid", 0.008)], 1):
    K = float(np.mean(np.array(values)[:, i]))
    result.add_quantity("K1_" + name, K, unit="daN/mm^1.5")
    result.add_verification(
        verification.report(
            verification.VerificationClaim.compare(
                name=name,
                observable="K1_" + name,
                actual=K,
                expected=reference_K,
                absolute_tolerance=float(np.nextafter(tol * K, 0.0)),
                reference="rupt6 G_THETA, denominator computed K; independent 3D front projection",
            )
        )
    )
# SIF: first three crack-lip nodes (including midsides), fit the squared
# opening against distance, then average the three apparent-tip estimates.
# The original signed SIF threshold remains in the independent audit.
# This local check also rejects deviations on the opposite side.
stations = []
for label, angle, tol in [("corner", 0.0, 0.055), ("mid", np.pi / 4 / sectors, 0.11)]:
    outward = np.array([np.cos(angle), np.sin(angle), 0.0])
    distance, gap = fracture.dolfinx_opening_samples(
        u.value,
        tip=a * outward,
        advance=outward,
        normal=(0.0, 0.0, 1.0),
        count=3,
        symmetry_factor=2.0,
    )
    stations.extend(zip(np.full(3, angle), distance, gap))
    value = fracture.opening_mode_intensity(distance, gap, effective_modulus=E / (1 - nu**2))
    result.add_quantity("SIF_" + label, value, unit="daN/mm^1.5")
    result.add_verification(
        verification.report(
            verification.VerificationClaim.compare(
                name="opening_" + label,
                observable="SIF_" + label,
                actual=value,
                expected=reference_K,
                absolute_tolerance=float(np.nextafter(tol * value, 0.0)),
                reference="rupt6 SIF; absolute rather than signed error",
            )
        )
    )
path = run.artifact("lip.csv")
np.savetxt(path, stations, delimiter=",", header="theta,r,opening", comments="")
result.add_artifact("lip", path)
run.publish(result)
