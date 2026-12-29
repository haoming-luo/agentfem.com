"""Variable conductivity in a heated wall; solve equilibrium with the consistent nonlinear heat tangent."""

import numpy as np
from agentfem import (
    fields,
    materials,
    mesh,
    models,
    project,
    results,
    solvers,
    studies,
    units,
    verification,
)

run = project.current_run()
L, k0, beta, T0, q = 0.005, 2.0, 0.025, 100.0, 1.0e7
n = 26
domain = mesh.rectangle((0.0, 0.0), (L, L / 10), (n, 1), cell_type="quadrilateral")
# Cast3M gives end densities, not exact nodes. Geometric spacing approximates that grading.
xx = np.r_[0.0, np.cumsum(np.geomspace(0.01, 0.1, n))]
xx *= L / xx[-1]
domain.geometry.x[:, 0] = xx[np.rint(domain.geometry.x[:, 0] * n / L).astype(int)]
model = models.create(
    study=studies.steady_heat_transfer(dimension=2, nonlinear=True), mesh=domain, units=units.si()
)
# Temperature stays within the measured interval. Extrapolate only for trial iterates.
k = materials.temperature_property(
    [T0 + 273.15, T0 + 373.15],
    [k0, k0 * (1 + beta * 100.0)],
    name="conductivity",
    extrapolation="constant",
)
model.material(materials.ThermalConductivity(k))
T = model.field(fields.temperature(domain, value=T0 + 273.15))
model.prescribed_temperature(T, T0 + 273.15, on=mesh.face(domain, axis="x", value=L, tag=1))
model.heat_source(q, target=T)
step = model.step(
    target=T,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-11, absolute_tolerance=1.0e-11, maximum_iterations=30
    ),
)
result = step.solve_result(output=run.artifact("temperature.xdmf"), strict_output=True)
temp = results.sample_points(T.value, np.column_stack((xx, xx * 0))).ravel() - 273.15
exact = T0 + (np.sqrt(1 + beta * q / k0 * (L**2 - xx**2)) - 1) / beta
gap = float(np.max(abs(temp - exact)) * 2 * k0 / (q * L**2))
result.add_quantity("T_hot", float(temp[0]), unit="degC")
result.add_quantity("gap_max", gap, unit="1")
result.add_quantity("iterations", step.last_solve_info.iterations, unit="1")
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="gap",
            observable="gap_max",
            actual=gap,
            expected=0.0,
            absolute_tolerance=1.0e-5,
            reference="ther-perm.dgibi: max dimensionless nodal gap",
        )
    )
)
for name, data, header in [("profile", np.c_[xx, temp, exact], "x_m,T_degC,exact_degC")]:
    path = run.artifact(name + ".csv")
    np.savetxt(path, data, delimiter=",", header=header, comments="")
    result.add_artifact(name, path)
run.publish(result)
