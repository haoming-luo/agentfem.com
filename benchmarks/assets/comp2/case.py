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
    verification,
)

run = project.current_run()

a, t, pressure = 127.0, 5.08, 0.6894
E1, E2, nu12, G12 = 276.0e3, 6.9e3, 0.25, 3.4e3
system = units.n_mm_mpa()
panel = mesh.rectangular_surface((-a, -a, 0.0), (a, a, 0.0), (12, 12), diagonal="alternate_i")
direction = (0.0, 1.0, 0.0)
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

# Match lines 96-97: free centre deflection and constrained in-plane location.
edge = lambda x: np.isclose(abs(x[0]), a) | np.isclose(abs(x[1]), a)
center = lambda x: np.isclose(x[0], 0.0) & np.isclose(x[1], 0.0)
model.fix(shell.displacement, location=edge, component=2)
model.fix(shell.rotation, location=edge, component=2)
model.fix(shell.displacement, location=center, components=(0, 1))
model.fix(shell.rotation, location=center, components=(0, 1))

step = model.step(target=shell, K=K, F=F)
result = step.solve_result(output=run.artifact("shell.xdmf"), strict_output=True)
u = result.fields["U"].field
energy = result.quantity("strain_energy")
if not (
    energy > 0.0
    and np.isclose(2 * energy, operators.dual_product(F, shell.value), rtol=1.0e-7, atol=0.0)
):
    raise ValueError("Positive strain energy must equal half the applied work.")

w = float(results.sample_points(u, np.array([[0.0, 0.0, 0.0]]))[0, 2])
result.add_quantity("w_O", w, unit=system.length)
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="center_deflection",
            observable="w_O",
            actual=w,
            expected=23.25,
            absolute_tolerance=0.01 * 23.25,
            reference="comp2.dgibi:121-123; centre deflection",
        )
    )
)
run.publish(result)
