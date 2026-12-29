"""fsi4 — m=1 Fourier mode of a water annulus between two spring-supported shells."""

import numpy as np
from agentfem import dynamics, fields, mesh, project, results
from agentfem.results.output import attach_result_field_output

run = project.current_run()
result = results.SimulationResult("fsi4")
# SI. Original MAS4 includes only water and interface, i.e. no steel inertia.
R1, R2, H, thickness = 0.500, 1.0, 1.0, 0.005
E, nu, rho, c = 200.0e9, 0.3, 1000.0, 1435.0
spring = 3.7458e7 / 2
a, b = R1 + thickness / 2, R2 - thickness / 2

# Closed ends (zero normal velocity). The Q1 pressure amplitude multiplies cos(theta).
water = mesh.rectangle((a, 0.0), (b, H), (1, 1), cell_type="quadrilateral")
pressure = fields.scalar_unknown(water, name="pressure")

# No axial motion or wall inertia. The fluid acts on the wetted faces.
fluid = dynamics.FourierAnnulus(
    pressure,
    density=rho,
    sound_speed=c,
    harmonic=1,
    inner=dynamics.CylindricalShell(radius=R1, thickness=thickness, young=E, poisson=nu),
    outer=dynamics.CylindricalShell(radius=R2, thickness=thickness, young=E, poisson=nu),
)
# Restrain the slopes at both ends. At z=0 each wall is grounded and
# linked to the other in both directions (N/m per harmonic coordinate).
translations = ("radial", "tangential")
for wall in ("inner", "outer"):
    for end in ("bottom", "top"):
        fluid.fix(wall, at=end, components="slope")
    fluid.spring(wall, at="bottom", components=translations, stiffness=spring)
fluid.spring("inner", to="outer", at="bottom", components=translations, stiffness=spring)

wet = fluid.solve_modes(modes=2)
modes = wet.pressure
# The same pressure peak normalizes each field and its wall displacements.
for i, (freq, ref) in enumerate(zip(modes.frequencies, [18.88, 55.278], strict=True), 1):
    key = f"f{i}"
    result.add_quantity(key, float(freq), unit="Hz")
    result.check_quantity(
        key, expected=ref, relative_tolerance=0.05, reference="fsi4.dgibi:141-142, 171-188"
    )
    mode = modes.modes[:, i - 1]
    peak = np.max(np.abs(mode))
    field = fields.scalar_unknown(water, name=f"p{i}_normalized", value=mode / peak).value
    result.add_field(
        field.name, field, unit="1", description="Fourier pressure, max absolute value 1"
    )
    # wet.wall_dofs orders the response by inner then outer wall,
    # bottom then top, radial then tangential. Fixed slopes are absent.
    # The eigenvector sign is arbitrary; only frequencies are gated.
    wall_motion = wet.displacement[:, i - 1] / peak
    result.add_quantity(f"shell_mode_{i}", wall_motion.tolist(), unit="m/Pa")
    result.add_quantity(f"fluid_residual_{i}", float(wet.residuals[i - 1]), unit="1")
attach_result_field_output(result, run.artifact("pressure.xdmf"), strict=True)
run.publish(result)
