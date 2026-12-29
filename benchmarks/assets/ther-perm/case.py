"""A wall generates heat uniformly and loses it only at x=L; conductivity rises with T."""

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
)

run = project.current_run()
L, k0, beta = 0.005, 2.0, 0.025  # m, W/(m K), 1/K
T0, q = 100.0, 1.0e7  # fixed face (degC), volumetric source (W/m³)

n = 26
span_K = 100.0  # range of the linear conductivity fit above the fixed-face temperature
# At the insulated face, the integral of k dT from T0 to T_hot equals q L²/2.
if not (beta > 0 and q > 0 and q * L**2 <= k0 * (2 * span_K + beta * span_K**2)):
    raise ValueError("The analytic wall profile requires positive heating within the linear k(T) range.")
# Cast3M gives end densities, not exact nodes. Geometric spacing approximates that grading.
xx = np.r_[0.0, np.cumsum(np.geomspace(0.01, 0.1, n))]
xx *= L / xx[-1]
# Number the short edge first, matching the original rectangular grid.
domain = mesh.mapped_grid(
    axes=([0.0, L / 10], xx), mapping=lambda yx: yx[::-1], cell_type="quadrilateral"
)
model = models.create(
    study=studies.steady_heat_transfer(dimension=2, nonlinear=True), mesh=domain, units=units.si()
)

# Linear k(T) on the measured interval, clamped for out-of-range Newton trials.
k = materials.temperature_property(
    [T0 + 273.15, T0 + (273.15 + span_K)],
    [k0, k0 * (1 + beta * span_K)],
    name="conductivity",
    extrapolation="constant",
)
model.material(materials.ThermalConductivity(k))
T = model.field(fields.temperature(domain, degree=1, value=T0 + 273.15))
model.prescribed_temperature(T, T0 + 273.15, on=mesh.face(domain, axis="x", value=L, tag=1))
model.heat_source(q, target=T)
step = model.step(
    target=T,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-11, absolute_tolerance=1.0e-11, maximum_iterations=30
    ),
)
result = step.solve_result(output=run.artifact("temperature.xdmf"), strict_output=True)

# Compare the lower edge at the actual graded nodes, including insulated x=0.
# The error scale is the rise q L²/(2 k0) of a constant-conductivity wall.
temp = results.sample_points(T, np.c_[xx, np.zeros_like(xx)]) - 273.15
exact = T0 + (np.sqrt(1 + beta * q / k0 * (L**2 - xx**2)) - 1) / beta
gap = float(np.max(abs(temp - exact)) * 2 * k0 / (q * L**2))
result.add_quantity("T_hot", float(temp[0]), unit="degC")
result.add_quantity("gap_max", gap, unit="1")
result.add_quantity("iterations", step.last_solve_info.iterations, unit="1")
result.check_quantity(
    "gap_max",
    name="gap",
    expected=0.0,
    absolute_tolerance=1.0e-5,
    reference="ther-perm.dgibi: max dimensionless nodal gap",
)
result.add_table(
    "profile", run.artifact("profile.csv"), np.c_[xx, temp, exact], columns="x_m,T_degC,exact_degC"
)
run.publish(result)
