"""Cast3M comp1: internally pressurised two-ply cylindrical shell, SI."""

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

R, H, t, pressure = 1.05, 1.0, 0.1, 1.0
E1, E2, nu12, G12 = 7.0e6, 1.3e6, 0.28, 5.0e5
system = units.si()

# Keep each tangential support on a node when refining the circumference.
bays_per_quarter, nz = 8, 4
nt = 4 * bays_per_quarter
theta, z = np.meshgrid(
    np.linspace(0.0, 2 * np.pi, nt, endpoint=False), np.linspace(0.0, H, nz + 1), indexing="ij"
)
xyz = np.column_stack((R * np.cos(theta.ravel()), R * np.sin(theta.ravel()), z.ravel()))

# The last strip connects back to the first row by index. Coincident
# coordinates alone would leave two independent cylinder edges.
strips = mesh.triangle_grid_connectivity((nt + 1, nz + 1), diagonal="alternate_j")
cells = strips % len(xyz)
panel = mesh.from_arrays(cells=cells, coordinates=xyz, cell_type="triangle", geometry_degree=1)
direction = (0.0, 0.0, 1.0)  # measure ply angles from the cylinder axis
origin = (0.0, 0.0, 0.0)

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
    shell.trial, shell.test, section=layup, direction=direction, outward_from=origin
)
F = operators.dkt_pressure(shell.test, pressure=pressure, outward_from=origin)

# At z=H fix axial motion everywhere and circumferential motion at four
# quarter turns (Uy on the x-axis, Ux on the y-axis). Radial motion stays free.
top = mesh.face(panel, axis="z", value=H, tag=1)
model.fix(shell.displacement, on=top, component=2)
model.fix(
    shell.displacement, location=lambda x: np.isclose(x[2], H) & np.isclose(x[1], 0.0), component=1
)
model.fix(
    shell.displacement, location=lambda x: np.isclose(x[2], H) & np.isclose(x[0], 0.0), component=0
)

step = model.step(target=shell, K=K, F=F)
result = step.solve_result(output=run.artifact("shell.xdmf"), strict_output=True)
u = result.field("U")
energy = result.quantity("strain_energy")
if not (
    energy > 0.0
    and np.isclose(2 * energy, operators.dual_product(F, shell.value), rtol=1.0e-7, atol=0.0)
):
    raise ValueError("Positive strain energy must equal half the applied work.")

# On this generator the outward radial direction is +x. Only PA is scored.
PA, PB = (R, 0.0, 0.0), (R, 0.0, H)
ur_a, ur_b = results.sample_points(u, [PA, PB], component=0)
result.add_quantity("ur_PA", float(ur_a), unit=system.length)
result.add_quantity("ur_PB", float(ur_b), unit=system.length)
# The benchmark takes the mean of two published values, not the mean of PA and PB.
reference = (0.63615e-5 + 0.64702e-5) / 2
result.check_quantity(
    "ur_PA",
    name="radial_PA",
    expected=reference,
    absolute_tolerance=0.05 * reference,
    reference="comp1.dgibi:174-191; CEA DEMT 85-482 LC8",
)
run.publish(result)
