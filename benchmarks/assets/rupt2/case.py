"""Thermal edge crack in a constrained plate, daN and mm. Q9 displacement; symmetry across the crack plane."""

import os

import numpy as np
import ufl
from agentfem import (
    constitutive,
    eigenstrains,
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
a, W, H = 100.0, 200.0, 400.0
E, nu, alpha = 20000.0, 0.3, 5.0e-6
Eprime, unit, eunit = E / (1 - nu**2), "daN/mm^1.5", "daN"
ref = 0.514 * E * alpha * 100.0 * np.sqrt(np.pi * a) / (1 - nu)
tol, reference = 0.05, "rupt2: shape factor F=0.514"
da = float(os.getenv("DA", "0"))
tip = a + da
n = 16 * int(os.getenv("REFINE", "1"))
xx = np.r_[
    tip * (1 - np.linspace(1.0, 0.0, n + 1) ** 2),
    tip + (W - tip) * np.linspace(0.0, 1.0, 2 * n + 1)[1:] ** 2,
]
yy = np.r_[
    a * np.linspace(0.0, 1.0, n + 1) ** 2, a + (H - a) * np.linspace(0.0, 1.0, 2 * n + 1)[1:] ** 2
]
domain = mesh.mapped_grid(axes=(xx, yy), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_strain"), mesh=domain
)
u = model.field(fields.displacement(domain, degree=2))
ligament = mesh.boundary(domain, lambda X: np.isclose(X[1], 0.0) & (X[0] >= tip - 1.0e-10), tag=1)
model.fix(u, on=ligament, component=1)
top = mesh.face(domain, axis="y", value=H, tag=2)
x, y = ufl.SpatialCoordinate(domain)
mat = constitutive.thermoelastic(
    young=E,
    poisson=nu,
    thermal_expansion=alpha,
    reference_temperature=273.15,
    density=1.0,
    specific_heat=1.0,
    conductivity=1.0,
)
model.material(mat)
model.fix(u, on=top, component=1)
model.fix(u, location=lambda X: np.isclose(X[0], W) & np.isclose(X[1], H), component=0)
T = fields.temperature(domain, degree=1)
T.value.interpolate(lambda X: 273.15 + 100.0 * (X[0] - a) / a)
model.eigenstrain(eigenstrains.thermal(T))
result = model.step(target=u).solve_result(output=run.artifact("plate.xdmf"), strict_output=True)
g = ufl.grad(u.value)
s = constitutive.thermoelastic_stress(u.value, T.value, mat, study=model.study)
# Out-of-plane mechanical strain includes -alpha*dT. Keep full trace for thermal work.
eth = alpha * (T.value - 273.15)
szz = nu * ufl.tr(s) - E * eth
trace3 = ufl.tr(s) + szz
energy = 0.5 * (ufl.inner(s, ufl.sym(g)) - eth * trace3)
dx = ufl.dx(domain=domain, metadata={"quadrature_degree": 8})
crack = fracture.crack_set(fracture.segment("slit", start=(0.0, 0.0), end=(tip, 0.0)))
paths = fracture.dolfinx_j_integral_paths(
    domain,
    s,
    u.value,
    tip=crack.tip("slit:end"),
    integration_radii=a * np.array([0.3, 0.5, 0.7]),
    symmetry_factor=2.0,
    strain_energy_density=energy,
    source_density=trace3 * alpha * (100.0 / a),
)
rows = []
for station in paths:
    J = station.total
    if not (J > 0):
        raise ValueError("Expected positive energy release.")
    rows.append((station.radius, station.bulk, station.correction, J, np.sqrt(Eprime * J)))
csv = run.artifact("rings.csv")
np.savetxt(csv, rows, delimiter=",", header="R,bulk,thermal,J,K", comments="")
result.add_artifact("rings", csv)
result.add_quantity("K1", float(np.mean(np.array(rows)[:, -1])), unit=unit)
result.add_quantity("half_energy", float(results.integral(energy, measure=dx)), unit=eunit)
result.add_quantity("front_radius", tip)
if da == 0.0:
    result.add_verification(
        verification.report(
            *[
                verification.VerificationClaim.compare(
                    name=f"ring{i}",
                    observable="K1",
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
