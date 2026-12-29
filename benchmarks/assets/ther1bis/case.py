"""Cast3M ther1bis: source in upper 2 m of a 3 x 6 m section; SI, unit depth."""

import numpy as np
from agentfem import (
    fields,
    materials,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
)

run = project.current_run()
width, height, interface = 3.0, 6.0, 4.0
k, q, base_C = 100.0, 1000.0, 10.0  # W/(m K), W/m³, degC
ny = 150
base_K = base_C + 273.15
row = interface * ny / height
if not (0 < interface < height and np.isclose(row, round(row), rtol=0.0, atol=1.0e-10)):
    raise ValueError("The start of the heated zone must coincide with an interior mesh row.")
domain = mesh.rectangle((0.0, 0.0), (width, height), (50, ny), cell_type="quadrilateral")
model = models.create(
    study=studies.steady_heat_transfer(dimension=2), mesh=domain, units=units.si()
)
T = model.field(fields.temperature(domain, degree=1, value=base_K))
# Only conductivity participates in this stationary heat equation.
model.material(materials.ThermalConductivity(k))
base = mesh.face(domain, axis="y", value=0.0, tag=1)
model.prescribed_temperature(T, base_K, on=base)
# Other edges are insulated; interface is aligned with an element row.
upper = mesh.cells(domain, name="S2", where=mesh.layer("y", lower=interface - 1.0e-10))
model.heat_source(q, target=T, measure=upper.measure)
step = model.step(target=T)
result = step.solve_result(output=run.artifact("temperature.xdmf"), strict_output=True)

# Independent 1D solution: linear below S2, parabolic within S2.
edge = results.sample_path(T, start=(width, 0.0), end=(width, height), count=ny + 1)
y, observed = edge.distance, edge.values - 273.15
exact = base_C + q / k * ((height - interface) * y - 0.5 * np.maximum(y - interface, 0.0) ** 2)
err = abs(observed[-1] - exact[-1]) / abs(exact[-1])
result.add_quantity("C2", float(observed[-1]), unit="degC")
result.add_quantity("C2_relative_error", float(err), unit="1")
result.add_quantity("max_profile_error", float(np.max(abs(observed - exact))), unit="K")
result.add_quantity("outflow_per_depth", operators.heat_power(step), unit="W/m")
result.check_quantity(
    "C2",
    name="top_temperature",
    expected=float(exact[-1]),
    absolute_tolerance=0.01 * abs(float(exact[-1])),
    reference="ther1bis.dgibi:128-146; C2, degC",
)
result.add_table(
    "profile",
    run.artifact("profile.csv"),
    np.c_[y, observed, exact],
    columns="y_m,AF_degC,exact_degC",
)
run.publish(result)
