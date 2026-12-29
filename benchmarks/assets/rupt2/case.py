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
stress_free_K, rise_K = 273.15, 100.0  # reference and temperature rise per a mm
Eprime, unit, eunit = E / (1 - nu**2), "daN/mm^1.5", "daN"
# Fixed 100 K reference for the nominal half-width edge crack.
ref = 0.514 * E * alpha * 100.0 * np.sqrt(np.pi * a) / (1 - nu)
tol, reference = 0.05, "rupt2: shape factor F=0.514"
da = float(os.getenv("DA", "0"))
tip = a + da  # mm; DA moves the tip, not the imposed temperature profile
radii = a * np.array([0.3, 0.5, 0.7])
if not max(radii) < min(tip, W - tip, H):
    raise ValueError("The outer J contour must clear the plate sides and top.")
n = 16 * int(os.getenv("REFINE", "1"))
if n < 16:
    raise ValueError("REFINE must be a positive integer.")
xx = mesh.graded_axis([0, tip, W], [n, 2*n], bias=["end", "start"])
yy = mesh.graded_axis([0, a, H], [n, 2*n], bias=["start", "start"])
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
    reference_temperature=stress_free_K,
    density=1.0,
    specific_heat=1.0,
    conductivity=1.0,
)
model.material(mat)
model.fix(u, on=top, component=1)
model.fix(u, location=lambda X: np.isclose(X[0], W) & np.isclose(X[1], H), component=0)
T = fields.temperature(domain, degree=1)
T.value.interpolate(lambda X: stress_free_K + rise_K * (X[0] - a) / a)
model.eigenstrain(eigenstrains.thermal(T))
result = model.step(target=u).solve_result(output=run.artifact("plate.xdmf"), strict_output=True)
g = ufl.grad(u.value)
s = constitutive.thermoelastic_stress(u.value, T.value, mat, study=model.study)
# Out-of-plane mechanical strain includes -alpha*dT. Keep full trace for thermal work.
eth = alpha * (T.value - stress_free_K)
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
    integration_radii=radii,
    symmetry_factor=2.0,
    strain_energy_density=energy,
    source_density=trace3 * alpha * (rise_K / a),
)
rings = fracture.j_integral_summary(paths)
J = np.asarray(rings["J"])
if np.any(J <= 0):
    raise ValueError("Expected positive energy release.")
K = np.sqrt(Eprime * J)
# Contour radii and front position in mm; J terms in daN/mm. Energy is per unit depth.
result.add_table("rings", run.artifact("rings.csv"),
                 np.c_[rings["integration_radii"], rings["bulk"], rings["correction"], J, K],
                 columns="R,bulk,thermal,J,K")
result.add_quantity("K1", K.mean(), unit=unit)
result.add_quantity("half_energy", float(results.integral(energy, measure=dx)), unit=eunit)
result.add_quantity("front_radius", tip)
if da == 0.0:
    # K1 is the mean; the nominal comparison must pass on every ring.
    result.add_verification(
        verification.report(
            *[
                verification.VerificationClaim.compare(
                    name=f"ring{i}",
                    observable="K1",
                    actual=float(value),
                    expected=ref,
                    absolute_tolerance=tol * ref,
                    reference=reference,
                )
                for i, value in enumerate(K)
            ]
        )
    )
run.publish(result)
