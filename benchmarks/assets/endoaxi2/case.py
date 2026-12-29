"""Heated cylinder, prescribed axial stroke, unconstrained radial expansion (SI)."""

import numpy as np
from agentfem import (
    amplitudes,
    fields,
    histories,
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
from agentfem import constitutive as c
from agentfem.materials import TemperaturePropertyTable

run = project.current_run()
# Quarter cylinder: two symmetry planes, quadratic geometry and displacement.
radius, length = 0.003, 0.030


def quarter(a):
    x, y, z = a
    return np.asarray(
        [radius * x * np.sqrt(1 - y * y / 2), radius * y * np.sqrt(1 - x * x / 2), length * z]
    )


domain = mesh.mapped_grid(
    axes=(np.linspace(0.0, 1.0, 3),) * 3, mapping=quarter, cell_type="hexahedron", geometry_degree=2
)
model = models.create(
    mesh=domain, study=studies.static_solid(dimension=3, nonlinear=True), units=units.si()
)
u = model.field(fields.displacement(domain, degree=2))

# The temperature-indexed tensile curves are linear between yield and eps=.3.
# The material rejects extension beyond this segment. alpha is secant wrt Talpha.
temperature_knots = [273.15, 373.15, 473.15]
law = c.ThermalLemaitreDamage(
    young=74020.0e6,
    poisson=0.3,
    yield_stress=350.0e6,
    damage_threshold=0.0,
    critical_damage=0.23,
    rupture_strain=0.25,
    hardening_strain=0.3,
    hardening_stress=TemperaturePropertyTable(
        temperature_knots, [581.1976e6, 494.9783e6, 408.7590e6], unit="Pa"
    ),
    secant_expansion=TemperaturePropertyTable(temperature_knots, [0.0, 0.001, 0.002], unit="1/K"),
    reference_temperature=273.15,
    expansion_reference_temperature=273.15,
)
model.material(law)
# Independent central-difference check including the derivative of damage.
test = c.SmallStrainMaterialPointInput(
    strain_old=np.zeros((3, 3)),
    # Add free expansion alpha(40 C) * 40 K to the mechanical test strain.
    strain_new=law.thermal_strain(313.15) * np.eye(3)
    + np.array([[-0.004, 0.001, 0], [0.001, -0.004, 0], [0, 0, 0.02]]),
    time=1.0,
    time_increment=1.0,
    parameters=law.parameters,
    parameter_schema=law.parameter_schema,
    state_old=np.zeros(law.state_schema.size),
    state_schema=law.state_schema,
    temperature=313.15,
)
tangent = c.check_small_strain_material_tangent(law, test, relative_step=1.0e-8)
if not tangent.accepted:
    raise ValueError(tangent.summary())

# Reference time stations, temperature in Celsius and stroke in millimetres.
stations = np.array(
    [0.14, 0.15, 0.2, 0.4, 0.7, 1.0, 1.3, 1.6, 1.9, 2.2, 2.5, 2.8, 3.1, 3.3, 3.5, 3.7, 3.9, 4.1]
)
path_time = [0.0, 4.1]
stroke = [0.0, 4.1]
degrees = [0.0, 41.0]
end = stations[-1]
temp = histories.temperature(degrees[0] + 273.15)
for t, T in zip(path_time, degrees):
    temp.record(t, T + 273.15)
for j, axis in enumerate("xyz"):
    model.fix(u, on=mesh.face(domain, axis=axis, value=0.0, tag=j + 1), component=j)
model.fix(
    u, on=mesh.face(domain, axis="z", value=length, tag=4), component=2, value=stroke[-1] * 1.0e-3
)

# Resolving the nonlinear evolution: four substeps between original stations.
knots = np.unique(np.r_[stations, path_time])
grid = np.concatenate([np.linspace(a, b, 5)[1:] for a, b in zip(knots, knots[1:])])
step = model.step(
    target=u,
    duration=end,
    time_unit="s",
    temperature=temp,
    amplitude=amplitudes.tabular(np.asarray(path_time) / end, np.asarray(stroke) / stroke[-1]),
    incrementation=steps.at(*(grid / end)),
    quadrature_degree=4,
    progress=False,
    material_points=(results.material_point("gp", cell=0),),
    solver_options=solvers.newton(
        relative_tolerance=1.0e-9,
        absolute_tolerance=1.0e-6,
        maximum_iterations=25,
        line_search="basic",
    ),
)
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
result.add_quantity("tangent_relative_error", float(tangent.relative_error), unit="1")
hp = result.histories
clock = np.asarray(hp["gp.S"].abscissa)
stress = np.asarray(hp["gp.S"].values)
p, r, d, T = (np.ravel(hp["gp." + k].values) for k in ("P", "R", "D", "TEMP"))
travel = np.interp(clock, path_time, stroke)
np.testing.assert_allclose(hp["gp.E"].values[:, 2, 2] * length, travel * 1.0e-3, atol=1.0e-12)
np.testing.assert_allclose(T - 273.15, np.interp(clock, path_time, degrees), atol=1.0e-9)
if np.any(np.diff(d) < -1.0e-12) or d[-1] <= 0:
    raise ValueError("Inconsistent damage history")
indices = [np.flatnonzero(np.isclose(clock, t, rtol=0.0, atol=1.0e-10)).item() for t in stations]
history = np.column_stack((clock, p, d, stress[:, 2, 2], r, travel, T - 273.15, stress[:, 0, 0]))[
    indices
]

# Stations and targets from the original dgibi; never load archive results here.
checks = []
for i, (station, reference) in enumerate(
    zip(
        [7, 9, 14, 18],
        [
            [0.03646, 0.02197, 368900000],
            [0.05443, 0.03417, 376000000],
            [0.09296, 0.06337, 386400000],
            [0.1143, 0.08131, 389200000],
        ],
    ),
    1,
):
    for key, column, unit, expected in zip(("p", "D", "s"), (1, 2, 3), ("1", "1", "Pa"), reference):
        tag = f"{key}_{i}"
        actual = float(history[station - 1][column])
        result.add_quantity(tag, actual, unit=unit)
        checks.append(
            verification.VerificationClaim.compare(
                name=tag,
                observable=tag,
                actual=actual,
                expected=float(expected),
                absolute_tolerance=0.05 * (abs(expected) or 0.001),
                reference="endoaxi2.dgibi: REF_P, REF_D and REF_S; ERR <= 0.05",
            )
        )
result.add_verification(verification.report(*checks))
path = run.artifact("history.csv")
np.savetxt(
    path,
    history,
    delimiter=",",
    header="time,p,D,stress_Pa,r,travel_mm,T_degC,lateral_Pa",
    comments="",
)
result.add_artifact("accepted_history", path, required=True)
run.publish(result)
