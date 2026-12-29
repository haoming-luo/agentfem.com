"""Cast3M ther1bis: source in upper 2 m of a 3 x 6 m section; SI, unit depth."""

import numpy as np
from agentfem import (
    fields,
    materials,
    mesh,
    models,
    project,
    results,
    studies,
    units,
    verification,
)

run = project.current_run()
width, height, interface = 3.0, 6.0, 4.0
k, q, base_C = 100.0, 1000.0, 10.0
domain = mesh.rectangle((0.0, 0.0), (width, height), (50, 150), cell_type="quadrilateral")
model = models.create(
    study=studies.steady_heat_transfer(dimension=2), mesh=domain, units=units.si()
)
T = model.field(fields.temperature(domain, value=base_C + 273.15))
# Only conductivity participates in this stationary heat equation.
model.material(materials.ThermalConductivity(k))
model.prescribed_temperature(T, base_C + 273.15, on=mesh.face(domain, axis="y", value=0.0, tag=1))
# Other edges are insulated; interface is aligned with an element row.
upper = mesh.cells(domain, name="S2", where=lambda x: x[1] >= interface - 1.0e-10)
model.heat_source(q, target=T, measure=upper.measure)
step = model.step(target=T)
result = step.solve_result(output=run.artifact("temperature.xdmf"), strict_output=True)

# Independent 1D solution: linear below S2, parabolic within S2.
y = np.linspace(0.0, height, 151)
xy = np.column_stack((np.full_like(y, width), y))
observed = results.sample_points(T.value, xy).ravel() - 273.15
exact = base_C + q / k * ((height - interface) * y - 0.5 * np.maximum(y - interface, 0.0) ** 2)
err = abs(observed[-1] - exact[-1]) / abs(exact[-1])
result.add_quantity("C2", float(observed[-1]), unit="degC")
result.add_quantity("C2_relative_error", float(err), unit="1")
result.add_quantity("max_profile_error", float(np.max(abs(observed - exact))), unit="K")
result.add_quantity("outflow_per_depth", float(-step.reaction_field().x.array.sum()), unit="W/m")
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="top_temperature",
            observable="C2",
            actual=float(observed[-1]),
            expected=float(exact[-1]),
            absolute_tolerance=0.01 * abs(float(exact[-1])),
            reference="ther1bis.dgibi:128-146; C2, degC",
        )
    )
)
profile = run.artifact("profile.csv")
np.savetxt(
    profile, np.c_[y, observed, exact], delimiter=",", header="y_m,AF_degC,exact_degC", comments=""
)
result.add_artifact("profile", profile)
run.publish(result)
