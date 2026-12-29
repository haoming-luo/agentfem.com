"""Thermal loading of an axially restrained cylinder, from 0 to 500 Celsius."""

import numpy as np
from agentfem import (
    constitutive,
    eigenstrains,
    fields,
    mesh,
    models,
    project,
    results,
    solvers,
    steps,
    studies,
    units,
    verification,
)

run = project.current_run()
R, H = 0.01, 0.100
alpha, dT = 1.2e-5, 500.0
domain = mesh.rectangle((0.0, 0.0), (R, H), (1, 10), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="axisymmetric", nonlinear=True),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
# One linear backstress; no recovery or isotropic hardening.
metal = model.material(
    constitutive.chaboche(
        young=200.0e9, poisson=0.3, yield_stress=300.0e6, backstresses=[(2.0e9, 0.0)]
    )
)
model.fix(u, on=mesh.face(domain, axis="x", value=0.0, tag=1), component=0)
model.fix(u, on=mesh.face(domain, axis="y", value=0.0, tag=2), component=1)
T = fields.temperature(domain, value=273.15 + dT)
model.eigenstrain(eigenstrains.thermal(T, thermal_expansion=alpha, reference_temperature=273.15))
model.fix(u, on=mesh.face(domain, axis="y", value=H, tag=3), component=1, value=0.0)
step = model.step(
    target=u,
    material=metal,
    incrementation=steps.fixed(1),
    progress=False,
    quadrature_degree=2,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-10, absolute_tolerance=1.0e-7, maximum_iterations=35
    ),
)
result = step.solve_result(output=run.artifact("heated.xdmf"), strict_output=True)
checks = []
ux = results.sample_points(u, [[R, H]], component="R", study=model.study).item()
uz = results.sample_points(u, [[R, H]], component="Z", study=model.study).item()
result.add_quantity("top_axial_motion", uz, unit="m")
result.add_quantity("rim_radial_motion", ux, unit="m")
if not (abs(uz) < 1.0e-12 and ux > alpha * dT * R):
    raise ValueError("Unexpected axial or thermal expansion response.")
for name, field, scale, target, unit in [
    ("szz", result.fields["S"], 1.0e-6, -309.0, "MPa"),
    ("epzz", result.fields["PE"], 1.0, -0.004455, "1"),
]:
    # Cast3M checks corner PA. This vertex has just one adjacent cell.
    recovered = results.extrapolate_element_nodes(field)
    at_A = results.sample_points(recovered, [[0.0, 0.0]], component="ZZ").item() * scale
    data = results.component(field, "ZZ") * scale
    result.add_quantity(name, float(at_A), unit=unit)
    result.add_quantity(name + "_range", float(np.ptp(data)), unit=unit)
    checks.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=float(at_A),
            expected=target,
            absolute_tolerance=0.0003 * abs(target),
            reference="thpl1.dgibi: PA nodal recovery, 0.03 percent",
        )
    )
    if not (np.max(abs(data - target)) <= 0.0003 * abs(target)):
        raise ValueError("Thermal response exceeds the reference tolerance.")
result.add_verification(verification.report(*checks))
run.publish(result)
