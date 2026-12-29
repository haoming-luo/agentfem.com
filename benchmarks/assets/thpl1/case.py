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
# On the meridian x=r, y=z. Both ends block axial growth; the rim is free.
axis = mesh.face(domain, axis="x", value=0.0, tag=1)
bottom = mesh.face(domain, axis="y", value=0.0, tag=2)
top = mesh.face(domain, axis="y", value=H, tag=3)
model.fix(u, on=axis, component=0)
model.fix(u, on=bottom, component=1)
model.fix(u, on=top, component=1, value=0.0)

T = fields.temperature(domain, value=273.15 + dT)
model.eigenstrain(eigenstrains.thermal(T, thermal_expansion=alpha, reference_temperature=273.15))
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

# The axial restraint redirects expansion radially beyond the free thermal strain.
ur, uz = results.probe(u, at=(R, H))
result.add_quantity("top_axial_motion", uz, unit="m")
result.add_quantity("rim_radial_motion", ur, unit="m")
if not (abs(uz) < 1.0e-12 and ur > alpha * dT * R):
    raise ValueError("Unexpected axial or thermal expansion response.")

# Score PA after element-node extrapolation and guard every raw Gauss point.
PA = (0.0, 0.0)
for name, field, scale, target, unit in [
    ("szz", result.fields["S"], 1.0e-6, -309.0, "MPa"),
    ("epzz", result.fields["PE"], 1.0, -0.004455, "1"),
]:
    recovered = results.extrapolate_element_nodes(field)
    at_A = results.sample_points(recovered, [PA], component="ZZ").item() * scale
    data = results.component(field, "ZZ") * scale
    result.add_quantity(name, float(at_A), unit=unit)
    result.add_quantity(name + "_range", float(np.ptp(data)), unit=unit)
    tolerance = 0.0003 * abs(target)
    result.check_quantity(
        name,
        expected=target,
        absolute_tolerance=tolerance,
        reference="thpl1.dgibi: PA nodal recovery, 0.03 percent",
    )
    error = name + "_max_gauss_error"
    result.add_quantity(error, float(np.max(abs(data - target))), unit=unit)
    result.check_quantity(
        error,
        expected=0.0,
        absolute_tolerance=tolerance,
        reference="thpl1: largest error over all integration points at 500 °C",
    )
run.publish(result)
