"""Cast3M comp2: simply supported two-ply square under uniform pressure, N and mm."""

import numpy as np
from agentfem import (
    constitutive,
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

a, t, pressure = 127.0, 5.08, 0.6894
E1, E2, nu12, G12 = 276.0e3, 6.9e3, 0.25, 3.4e3
system = units.n_mm_mpa()
# Half-span divisions keep O a node for both the point restraints and the probe.
half_cells = 6
panel = mesh.rectangular_surface(
    (-a, -a, 0.0), (a, a, 0.0), (2 * half_cells, 2 * half_cells), diagonal="alternate_i"
)
direction = (0.0, 1.0, 0.0)  # ply angle reference, along global y
normal = (0.0, 0.0, 1.0)

# Positive zeta follows the outward normal. Layer centres lie at ±t/4.
# Density is required by the material factory; no mass or gravity enters statics.
lamina = constitutive.orthotropic_plane_stress_2d(ex=E1, ey=E2, nuxy=nu12, gxy=G12, density=1.0)
layup = materials.laminate(
    [
        materials.ply(lamina, t / 2, angle=-45.0, name="inner"),
        materials.ply(lamina, t / 2, angle=45.0, name="outer"),
    ]
)
model = models.create(
    study=studies.static_solid(dimension=3, assumption="shell"), mesh=panel, units=system
)
shell = model.field(fields.shell(panel, interpolation="DKT"))
K = operators.laminated_shell_operator(
    shell.trial, shell.test, section=layup, direction=direction, normal=normal
)
F = operators.dkt_pressure(shell.test, pressure=pressure, normal=normal)

# On all four edges block w and drilling rotation. At O constrain in-plane
# motion and the two bending rotations, leaving the transverse motion free.
edge = mesh.plane("x", -a) | mesh.plane("x", a) | mesh.plane("y", -a) | mesh.plane("y", a)
center = mesh.plane("x", 0.0) & mesh.plane("y", 0.0)
model.fix(shell.displacement, location=edge, component=2)
model.fix(shell.rotation, location=edge, component=2)
model.fix(shell.displacement, location=center, components=(0, 1))
model.fix(shell.rotation, location=center, components=(0, 1))

step = model.step(target=shell, K=K, F=F)
result = step.solve_result(output=run.artifact("shell.xdmf"), strict_output=True)
u = result.field("U")
energy = result.quantity("strain_energy")
if not (
    energy > 0.0
    and np.isclose(2 * energy, operators.dual_product(F, shell.value), rtol=1.0e-7, atol=0.0)
):
    raise ValueError("Positive strain energy must equal half the applied work.")

# Linear bending with dead pressure in +z. The target exceeds the thickness;
# it checks the linear model, not the large-deflection response.
w = float(results.probe(u, at=(0.0, 0.0, 0.0))[2])
result.add_quantity("w_O", w, unit=system.length)
result.check_quantity(
    "w_O",
    name="center_deflection",
    expected=23.25,
    absolute_tolerance=0.01 * 23.25,
    reference="comp2.dgibi:121-123; centre deflection",
)
run.publish(result)
