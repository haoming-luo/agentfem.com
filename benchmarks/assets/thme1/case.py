"""Transient heat diffusion followed by quasi-static thermoelasticity. SI, Q9."""

import os

import numpy as np
from agentfem import (
    constitutive,
    eigenstrains,
    fields,
    mesh,
    models,
    project,
    results,
    studies,
    units,
)

run = project.current_run()
sub = int(os.getenv("HEAT_SUB", "1"))
domain = mesh.rectangle((0.0, 0.0), (0.1, 0.01), (10, 1), cell_type="quadrilateral")
left = mesh.face(domain, axis="x", value=0.0, tag=1)
right = mesh.face(domain, axis="x", value=0.1, tag=2)
mat = constitutive.thermoelastic(
    young=2.0e11,
    poisson=0.00001,
    thermal_expansion=1.0e-5,
    reference_temperature=293.15,
    conductivity=14.6,
    density=7800.0,
    specific_heat=460.0,
)
heat = models.create(
    study=studies.transient_heat_transfer(dimension=2), mesh=domain, units=units.si()
)
T = heat.field(fields.temperature(domain, degree=2, value=293.15))
heat.material(mat)
heat.prescribed_temperature(T, 293.15, on=left)
heat.prescribed_temperature(T, 773.15, on=right)
diffusion = heat.step(target=T, dt=5.0 / sub, steps=30 * sub, progress=False)

# One-way coupling: at each station the solid sees the current temperature.
# Block transverse motion everywhere but allow axial expansion from the left.
solid = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_strain"),
    mesh=domain,
    units=units.si(),
)
u = solid.field(fields.displacement(domain, degree=2))
solid.material(mat)
solid.fix(u, on=left, component=0)
solid.fix(u, location=mesh.everywhere(), component=1)
solid.eigenstrain(eigenstrains.thermal(T))
mechanics = solid.step(target=u)

gauge = (0.08, 0.0)
history = []
for time_s in range(10, 151, 10):
    diffusion.run(until_step=time_s // 5 * sub)
    if time_s == 150:
        result = mechanics.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
    else:
        mechanics.solve()
    temperature = results.probe(T, at=gauge) - 273.15
    ux = results.probe(u, at=gauge)[0]
    history.append((time_s, temperature, ux))
diffusion.close()

# Original criterion: mean of eight absolute relative gaps, not a max over all times.
Tref = [227.88, 240.70, 251.85, 261.65, 270.33, 278.08, 285.03, 291.30]
uref = np.array([3.04069, 3.47909, 3.90251, 4.30987, 4.70048, 5.07398, 5.43030, 5.76962]) * 1.0e-5
times, temperatures, displacements = np.array(history).T
for time_s, temperature, displacement in history:
    result.add_quantity(f"T_{time_s}", float(temperature), unit="degC")
    result.add_quantity(f"u_{time_s}", float(displacement), unit="m")
for key, values, ref, lim in [("T", temperatures, Tref, 0.02), ("u", displacements, uref, 0.05)]:
    err = float(np.mean(abs(values[times >= 80] / ref - 1)))
    result.add_quantity(key + "_mean_gap", err, unit="1")
    result.check_quantity(
        key + "_mean_gap",
        name=key,
        expected=0.0,
        absolute_tolerance=lim,
        reference="thme1.dgibi, 80 through 150 s",
    )
result.add_table("history", run.artifact("history.csv"), np.array(history), columns="t_s,T_C,ux_m")
run.publish(result)
