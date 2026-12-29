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
# Set a single length scale to preserve the reference shape factor:
# the nominal crack spans half the width; H is the modeled half-height.
a = 100.0  # mm; scaling a at fixed thermal contrast scales K as sqrt(a)
W, H = 2 * a, 4 * a
E, nu, alpha = 20000.0, 0.3, 5.0e-6  # daN/mm², dimensionless, 1/K
stress_free_K, rise_K = 273.15, 100.0  # reference and temperature rise per a mm
if not (a > 0 and rise_K > 0 and alpha > 0):
    raise ValueError("Positive crack length and thermal opening are required; J alone cannot detect closure.")
gradient = rise_K / a  # K/mm, including the work term in the domain integral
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
# The slit lips are traction free. Prevent normal motion on the intact
# ligament and at the top. A single top-right pin removes rigid x drift.
model.fix(u, on=ligament, component="y")
top = mesh.face(domain, axis="y", value=H, tag=2)
model.fix(u, on=top, component="y")
model.pin(u, at=(W, H), components="x")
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
    source_density=trace3 * alpha * gradient,
)
rings = fracture.j_integral_summary(paths)
J = np.asarray(rings["J"])
if np.any(J <= 0):
    raise ValueError("Expected positive energy release.")
Eprime, unit, eunit = E / (1 - nu**2), "daN/mm^1.5", "daN"
K = np.sqrt(Eprime * J)
# Contour radii and front position in mm; J terms in daN/mm. Energy is per unit depth.
result.add_table("rings", run.artifact("rings.csv"),
                 np.c_[rings["integration_radii"], rings["bulk"], rings["correction"], J, K],
                 columns="R,bulk,thermal,J,K")
result.add_quantity("K1", K.mean(), unit=unit)
# The archive identifies the K1 family. Each claim checks its own CSV row, not the mean.
result.metadata["K1_contours"] = {
    f"ring{i}": {"radius_mm": float(radius), "actual": float(value), "unit": unit}
    for i, (radius, value) in enumerate(zip(rings["integration_radii"], K, strict=True))
}
result.add_quantity("half_energy", float(results.integral(energy, measure=dx)), unit=eunit)
result.add_quantity("front_radius", tip)
if da == 0.0:
    # Keep the 100 K target independent of the applied thermal gradient.
    ref = 0.514 * E * alpha * 100.0 * np.sqrt(np.pi * a) / (1 - nu)
    tol, reference = 0.05, "rupt2: shape factor F=0.514"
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
