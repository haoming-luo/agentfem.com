"""Ther7or: orthotropic conduction, three independent loads, top temperature."""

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
    verification,
)

run = project.current_run()
thickness, width, length = 0.5, 3.0, 6.0
inlet, ambient, film, flux, source = 10.0, 200.0, 15.0, 200.0, 1000.0

# Two independent discretizations, same three tests and same top-face stations:
# 1. Surface film, h [W/(m² K)] at ambient temperature [K].
# 2. Prescribed surface flux [W/m²]. 3. Interpolated nodal source [W/m³].
# Only the 3D control uses a uniform source confined to the last 2 m.
# Compare AB1/2/4/5. AB3 is an observation. Integrated power is audited separately.
load_cases = ("convection", "flux", "source")
# The plate is rotated 20 degrees about X. Along s=A1-A7, across b=A1-B1,
# and through n the principal conductivities are 100, 1000 and 100 W/(m K).
angle = np.deg2rad(20.0)
s = np.array([0.0, -np.sin(angle), np.cos(angle)])
b = np.array([0.0, np.cos(angle), np.sin(angle)])
n = np.cross(b, s)
frame = materials.material_frame(b, s)
conductivity = (1000.0, 100.0, 100.0)  # b, s, n respectively

# Use three-dimensional quadratic bricks in place of the mixed thermal shells.
plate = mesh.cuboid((-thickness / 2, 0.0, 0.0), (thickness / 2, width, length), (2, 2, 12))
plate.geometry.x[:] = plate.geometry.x @ np.column_stack((n, b, s)).T
base = mesh.boundary(plate, lambda x: np.isclose(s @ x, 0.0), name="L_INF")
patch = mesh.boundary(
    plate,
    lambda x: np.isclose(n @ x, thickness / 2) & (s @ x >= 4.0 - 1.0e-10),
    name="S_COT",
    tag=2,
)
heated = mesh.cells(plate, name="QSOUR", where=lambda x: s @ x >= 4.0 - 1.0e-10)
# SOURCE is specified at the original coarse Q2 nodes, not per heated cell.
source_data = dict(
    direction=s,
    stations=np.arange(7.0),
    degree=2,
    values=[0.0, 0.0, 0.0, 0.0, source, source, source],
)
distance = np.array([0.0, 2.0, 3.0, 4.0, 6.0])
probes = thickness / 2 * n + width / 2 * b + distance[:, None] * s
study = studies.steady_heat_transfer(dimension=3)
temperatures = {}
for mode in (*load_cases, "volume_control"):
    model = models.create(study=study, mesh=plate, units=units.si())
    T = model.field(fields.temperature(plate, degree=2))
    K = operators.orthotropic_conduction(T, conductivity=conductivity, frame=frame)
    model.prescribed_temperature(T, inlet, on=base)
    if mode == "convection":
        model.convection(on=patch, coefficient=film, ambient_temperature=ambient)
    elif mode == "flux":
        model.heat_flux(flux, on=patch)
    elif mode == "source":
        model.heat_source(operators.nodal_heat_source(plate, **source_data), target=T)
    else:
        # Independent control: restrict a uniform density strictly to QH04.
        model.heat_source(source, target=T, measure=heated.measure)
    step = model.step(target=T, K=K)
    solved = step.solve_result()
    T.value.name = "T_" + mode
    temperatures[mode] = T.value
    if mode == "convection":
        # Keep the first solve as the archive owner; each field is an independent solution.
        result = solved
    else:
        result.add_field(T.value.name, T.value, unit="K")
    result.add_quantity(f"{mode}_power", operators.heat_power(step), unit="W")

# Official acceptance uses the computed temperature as denominator; station
# AB3 (s=3) is plotted but not included. Use the numeric test, not the plot.
references = {
    "convection": [10.0, 71.44, 132.03, 158.86],
    "flux": [10.0, 26.58, 42.878, 50.984],
    "source": [10.0, 58.38, 105.34, 123.33],
}


def top_gap(samples, reference):
    # AB3 is not scored. The original script divides by computed temperature.
    points = samples[[0, 1, 3, 4]]
    return float(np.max(np.abs((points - reference) / points)))


gaps = []
checks = []
for mode, temperature in temperatures.items():
    values = results.sample_points(temperature, probes)
    for i, value in enumerate(values, start=1):
        result.add_quantity(f"{mode}_AB{i}", float(value), unit="K")
    if mode == "volume_control":
        expected = inlet + source / 100.0 * (
            2.0 * distance - 0.5 * np.maximum(0.0, distance - 4.0) ** 2
        )
        checks.append(
            verification.VerificationClaim.compare(
                name="volume_control",
                observable="T_volume_control",
                actual=values,
                expected=expected,
                absolute_tolerance=1.0e-7,
                reference="1D heat equation, QH04 only",
            )
        )
        continue
    err = top_gap(values, references[mode])
    result.add_quantity(f"gap_{mode}", err, unit="1")
    gaps.append(err)
    checks.append(
        verification.VerificationClaim.compare(
            name=mode,
            observable=f"gap_{mode}",
            actual=err,
            expected=0.0,
            absolute_tolerance=0.05,
            reference="ther7or.dgibi:235-266 |T - Tref| / |T|",
        )
    )
result.add_quantity("gap_max", max(gaps), unit="1")
files = results.write_result_fields(result, run.artifact("thermal.xdmf"))
result.add_artifact("xdmf", files.xdmf, required=True)
result.add_artifact("hdf5", files.hdf5, required=True)
result.metadata["field_output"] = files.summary()

# Independent 2D thermal shell. No volume cells: bottom/middle/top are the
# three temperature unknowns on the same rotated midsurface.
surface = mesh.mapped_grid(
    axes=(np.linspace(0.0, width, 3), np.linspace(0.0, length, 13)),
    mapping=lambda x: frame.basis[:, :2] @ x,
    cell_type="quadrilateral",
)
edge = mesh.boundary(surface, lambda x: np.isclose(s @ x, 0.0), name="L_INF")
zone = mesh.cells(surface, name="QH04", where=lambda x: s @ x >= 4.0 - 1.0e-10)
shell_fields = results.SimulationResult(name="thermal_shell")
shell_gaps = []
for mode, reference in references.items():
    model = models.create(study=study, mesh=surface, units=units.si())
    layers = model.field(
        fields.mixed_scalar_unknown(surface, degrees={"bottom": 2, "middle": 2, "top": 2})
    )
    shell = operators.ThermalShell(
        layers, thickness=thickness, conductivity=conductivity, frame=frame
    )
    model.fix(layers, on=edge, components=(0, 1, 2), value=inlet)
    K = shell.conduction()
    if mode == "convection":
        exchange, Q = shell.convection(
            face="top", coefficient=film, ambient_temperature=ambient, measure=zone.measure
        )
        K = K + exchange
    elif mode == "flux":
        Q = shell.flux(flux, face="top", measure=zone.measure)
    else:
        Q = shell.source(operators.nodal_heat_source(surface, **source_data))
    step = model.step(target=layers, K=K, F=Q)
    resolved = step.solve_result()
    result.add_quantity(f"shell_{mode}_power", operators.heat_power(step), unit="W")
    for label, field in resolved.fields.items():
        name = f"{mode}_{label}"
        field.field.name = name
        shell_fields.add_field(name, field.field, unit="K")
    values = results.sample_points(resolved.fields["top"].field, probes - thickness / 2 * n)
    for i, value in enumerate(values, start=1):
        result.add_quantity(f"shell_{mode}_AB{i}", float(value), unit="K")
    gap = top_gap(values, reference)
    shell_gaps.append(gap)
    result.add_quantity(f"shell_gap_{mode}", gap, unit="1")
    checks.append(
        verification.VerificationClaim.compare(
            name=f"shell_{mode}",
            observable=f"shell_gap_{mode}",
            actual=gap,
            expected=0.0,
            absolute_tolerance=0.05,
            reference="ther7or.dgibi:235-266, thermal shell",
        )
    )
result.add_quantity("shell_gap_max", max(shell_gaps), unit="1")
shell_files = results.write_result_fields(shell_fields, run.artifact("thermal_shell.xdmf"))
result.add_artifact("shell_xdmf", shell_files.xdmf, required=True)
result.add_artifact("shell_hdf5", shell_files.hdf5, required=True)
result.metadata["thermal_checks"] = dict(
    solid="thermal.xdmf: 3 top temperature profiles and volume control",
    shell="thermal_shell.xdmf: independent bottom/middle/top fields per load",
    stations_m=distance.tolist(),
    scored=["AB1", "AB2", "AB4", "AB5"],
    power="Surface flux, nodal source and restricted uniform source (W): independent readback",
)
result.add_verification(verification.report(*checks))
run.publish(result)
