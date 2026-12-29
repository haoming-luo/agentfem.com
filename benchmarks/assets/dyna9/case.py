"""Cantilever plate: compare four bending frequencies to Barton in the original units."""

import os

import numpy as np
from agentfem import (
    dynamics,
    fields,
    mesh,
    models,
    operators,
    problems,
    project,
    results,
    studies,
)
from mpi4py import MPI

run = project.current_run()
scale = float(os.getenv("MODAL_RHO_SCALE", "1"))
if not np.isfinite(scale) or scale <= 0:
    raise ValueError("Density must be finite and positive.")
# Keep the deck length and force scales with seconds: E in force/length²,
# density in force·s²/length⁴. Only the density is scaled for the control.
E, nu, rho, t = 30.0e6, 0.3, 7.32e-4 * scale, 0.01
panel = mesh.mapped_grid(
    axes=(np.linspace(0.0, 2.0, 17), np.linspace(0.0, 1.0, 9)),
    mapping=lambda p: np.vstack((p[0], p[1], 0 * p[1])),
    cell_type="quadrilateral",
    comm=MPI.COMM_SELF,
)
study = studies.modal_solid(dimension=3)
model = models.create(study=study, mesh=panel)
# Use MITC4 rather than COQ4. Clamp both translations and rotations at x = 0.
s = model.field(fields.shell(panel))
edge = mesh.face(panel, axis="x", value=0.0, name="L1")
model.clamp(s, on=edge)
K = operators.linear_shell_operator(s.trial, s.test, young=E, poisson=nu, thickness=t)
# Consistent translations and rotary mass. The numerical drill mode has
# the same inertial regularization as other rotations and is outside this band.
M = operators.linear_shell_mass_operator(s.trial, s.test, density=rho, thickness=t)
step = problems.modal_analysis(
    target=s, study=study, stiffness=K, mass=M, constraints=model.constraints, modes=6
)
survey = dynamics.search_modes(step, method="lanczos", frequencies_hz=0.0)
blind = survey.frequencies
print("Frequencies [Hz]", blind, flush=True)

result = results.SimulationResult("dyna9")
result.add_quantity("density", rho, unit="deck")
result.add_quantity("blind", blind.tolist(), unit="Hz")
result.add_quantity("residuals", survey.residual_norms.tolist())
# Store all six mass-normalized translation patterns, in ux1..ux6,
# uy1..uy6, uz1..uz6 order. Their overall signs are arbitrary.
xyz, displacement = survey.nodal_values(s.displacement)
_, rotation = survey.nodal_values(s.rotation)
components = ("ux", "uy", "uz")
result.add_table(
    "modes",
    run.artifact("modes.csv"),
    np.column_stack((xyz[:, :2], displacement[:, 0], displacement[:, 1], displacement[:, 2])),
    columns=["x", "y"] + [f"{axis}{j}" for axis in components for j in range(1, 7)],
    required=True,
)

# A change in density scales all search hints by the analytical mass law,
# never the fixed reference. Independently compare to the no-shift survey.
shifts = np.array([85.0, 360.0, 530.0, 1200.0]) / np.sqrt(scale)
requested = problems.modal_analysis(
    target=s, study=study, stiffness=K, mass=M, constraints=model.constraints, modes=1
)
poles = [
    dynamics.search_modes(requested, method="lanczos", frequencies_hz=hint) for hint in shifts
]
prox = np.array([pole.frequencies[0] for pole in poles])
np.testing.assert_allclose(prox, blind[:4], rtol=1e-7, atol=0.0)
result.add_quantity("shift_frequencies", shifts.tolist(), unit="Hz")
result.add_quantity("prox_residuals", [float(pole.residual_norms[0]) for pole in poles])


# Verify the four selected modes are transverse, with negligible numerical drill.
def normal_fraction(modes):
    """Fraction of the first four nodal mode amplitudes along the plate normal z."""
    checked = modes[:, :, :4]
    return np.linalg.norm(checked[:, 2, :], axis=0) / np.linalg.norm(checked, axis=(0, 1))


transverse = normal_fraction(displacement)
if np.min(transverse) < 0.99:
    raise ValueError("A checked mode is not dominated by transverse displacement.")
result.add_quantity("transverse_fraction", transverse.tolist())
drill = normal_fraction(rotation)
if np.max(drill) > 1.0e-6:
    raise ValueError("The drill mode entered the checked band.")
result.add_quantity("drill_fraction", drill.tolist())
targets = [84.6, 363.8, 526.6, 1187.0]
for j, (value, ref) in enumerate(zip(prox, targets, strict=True), 1):
    key = f"f{j}"
    result.add_quantity(key, float(value), unit="Hz")
    result.check_quantity(
        key,
        expected=ref,
        relative_tolerance=np.nextafter(0.01, 0.0).item(),
        reference="dyna9.dgibi: M.V. Barton 1951, each error < 1%.",
    )
result.add_table(
    "frequencies",
    run.artifact("frequencies.csv"),
    np.column_stack(
        (np.arange(1, 5), shifts, prox, blind[:4], targets, np.abs(prox / targets - 1))
    ),
    columns="index,shift_Hz,f_Hz,blind_Hz,ref_Hz,relative_error",
    required=True,
)
run.publish(result)
