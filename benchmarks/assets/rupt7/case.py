"""Central inclined through crack. Split crack faces, Q2 elasticity and native AgentFEM interaction integrals."""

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
# Original input: dimensions in m, applied tension in N/m² and K in Pa sqrt(m).
# a is the distance from centre to either tip, not the tip-to-tip distance.
left, right, mouth, height, a = 0.0, 0.25, 0.125, 0.125, 0.05
E, nu, unit = 20000.0, 0.3, "original"
traction_Pa = 10.0  # equal outward tractions on the two vertical edges
# Two blocks with independent crack lips and shared endpoints in the interior.
m = int(os.getenv("REFINE", "1"))
if m < 1:
    raise ValueError("REFINE must be a positive integer.")
n = 16 * m
d = a / np.sqrt(2.0)
half = np.r_[
    d * (1.0 - np.linspace(1.0, 0.0, n + 1) ** 2),
    d + (height - d) * np.linspace(0.0, 1.0, n + 1)[1:] ** 2,
]
yy = np.r_[-half[:0:-1], half]
slit = fracture.segment("slit", start=(mouth - d, -d), end=(mouth + d, d))
cracks = fracture.crack_set(slit)
domain = mesh.split_rectangle(
    x_bounds=(left, right),
    y_stations=yy,
    start=slit.start,
    end=slit.end,
    fractions=np.linspace(0.0, 1.0, 2 * n + 1) ** 2,
)
sides = mesh.partition_boundaries(
    domain, left=lambda x: np.isclose(x[0], left), right=lambda x: np.isclose(x[0], right)
)
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_strain"), mesh=domain
)
u = model.field(fields.displacement(domain, degree=2))
mat = constitutive.isotropic_elastic(young=E, poisson=nu, density=1.0)
model.material(mat)
model.fix(u, location=lambda x: np.isclose(x[0], left) & np.isclose(x[1], 0.0), components=(0, 1))
model.fix(
    u,
    location=lambda x: np.isclose(x[0], right) & np.isclose(x[1], 0.0),
    component=1,
    name=None if os.getenv("AUTO_NAMES", "1") == "1" else "roller_y",
)
model.traction((-traction_Pa, 0.0), on=sides["left"])
model.traction((traction_Pa, 0.0), on=sides["right"])
result = model.step(target=u).solve_result(output=run.artifact("plate.xdmf"), strict_output=True)

result.metadata["unit_convention"] = {
    "length": "m",
    "stress": "Pa",
    "K1": "Pa sqrt(m)",
    "K2": "Pa sqrt(m)",
    "J": "N/m",
}
elastic = fracture.linear_elastic_fracture_material(
    young_modulus=E, poisson_ratio=nu, assumption="plane_strain"
)
s = constitutive.stress(u.value, mat, study=model.study)
g = ufl.grad(u.value)
radii = a * np.array([0.3, 0.45, 0.6])
report = fracture.dolfinx_interaction_integral_report(
    domain,
    s,
    g,
    crack=cracks,
    tip_id="slit:end",
    material=elastic,
    integration_radii=radii,
    quadrature_degree=int(os.getenv("QD", "8")),
)
# Cross-check only: compare direct J with (KI²+KII²)/E'. No extra K gate.
paths = fracture.dolfinx_j_integral_paths(
    domain, s, u.value, tip=cracks.tip("slit:end"), integration_radii=radii, quadrature_degree=8
)
rows = []
for station, ki, kii in zip(paths, report.k_i_by_radius, report.k_ii_by_radius):
    R, J = station.radius, station.total
    rows.append([R, ki, kii, J, (ki**2 + kii**2) * (1 - nu**2) / E])
path = run.artifact("rings.csv")
np.savetxt(path, rows, delimiter=",", header="R,KI,KII,J_direct,J_K", comments="")
result.add_artifact("rings", path)
result.add_quantity("path_variation", float(report.path_variation), unit="1")
result.metadata["interaction_status"] = report.status
# Compare mixed-mode interaction integrals at the right tip. No separate
# displacement-interpolation SIF calculation. The factor is for this geometry.
K0 = traction_Pa * np.sqrt(np.pi * a) * 0.5 * 1.216
refs, tols = (K0, -K0), (0.01, 0.06)
checks = []
for key, val, ref, tol in zip(["K1", "K2"], [report.k_i, report.k_ii], refs, tols):
    result.add_quantity(key, float(val), unit=unit)
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(val),
            expected=ref,
            absolute_tolerance=tol * abs(ref),
            reference="rupt7: mixed-mode targets",
        )
    )
result.add_verification(verification.report(*checks))
run.publish(result)
