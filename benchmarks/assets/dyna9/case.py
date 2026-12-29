"""DYNA9: cantilever plate in the original consistent units; MITC4 vs COQ4."""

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
    verification,
)
from mpi4py import MPI

run = project.current_run()
scale = float(os.getenv("MODAL_RHO_SCALE", "1"))
if not np.isfinite(scale) or scale <= 0:
    raise ValueError("Density must be finite and positive.")
E, nu, rho, t = 30.0e6, 0.3, 7.32e-4 * scale, 0.01
panel = mesh.mapped_grid(
    axes=(np.linspace(0.0, 2.0, 17), np.linspace(0.0, 1.0, 9)),
    mapping=lambda p: np.vstack((p[0], p[1], 0 * p[1])),
    cell_type="quadrilateral",
    comm=MPI.COMM_SELF,
)
study = studies.modal_solid(dimension=3)
model = models.create(study=study, mesh=panel)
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
f = survey.frequencies
print("Frequencies [Hz]", f, flush=True)

result = results.SimulationResult("dyna9")
result.add_quantity("density", rho, unit="deck")
result.add_quantity("blind", f.tolist(), unit="Hz")
result.add_quantity("residuals", survey.residual_norms.tolist())
# Save all six modes independently of selection.
space, ids = s.space.sub(0).collapse()
xy = space.tabulate_dof_coordinates()[:, :2]
shape = survey.modes[ids].reshape(len(xy), 3, 6)
path = run.artifact("modes.csv")
np.savetxt(
    path,
    np.column_stack((xy, shape.reshape(len(xy), -1))),
    delimiter=",",
    comments="",
    header="x,y," + ",".join(f"{label}{j}" for label in ("ux", "uy", "uz") for j in range(1, 7)),
)
result.add_artifact("modes", path, required=True)

# A change in density scales all search hints by the analytical mass law,
# never the fixed reference. Independently compare to the no-shift survey.
shifts = np.array([85.0, 360.0, 530.0, 1200.0]) / np.sqrt(scale)
requested = problems.modal_analysis(
    target=s, study=study, stiffness=K, mass=M, constraints=model.constraints, modes=1
)
poles = [dynamics.search_modes(requested, method="lanczos", frequencies_hz=hint) for hint in shifts]
prox = np.array([pole.frequencies[0] for pole in poles])
np.testing.assert_allclose(prox, f[:4], rtol=1e-7, atol=0.0)
result.add_quantity("shift_frequencies", shifts.tolist(), unit="Hz")
result.add_quantity("prox_residuals", [float(pole.residual_norms[0]) for pole in poles])
# Verify the four selected modes are transverse, with negligible numerical drill.
transverse = np.linalg.norm(shape[:, 2, :4], axis=0) / np.linalg.norm(shape[:, :, :4], axis=(0, 1))
if np.min(transverse) < 0.99:
    raise ValueError("A checked mode is not dominated by transverse displacement.")
result.add_quantity("transverse_fraction", transverse.tolist())
rot_space, rot_ids = s.space.sub(1).collapse()
theta = survey.modes[rot_ids].reshape(len(xy), 3, 6)
drill = np.linalg.norm(theta[:, 2, :4], axis=0) / np.linalg.norm(theta[:, :, :4], axis=(0, 1))
if np.max(drill) > 1.0e-6:
    raise ValueError("The drill mode entered the checked band.")
result.add_quantity("drill_fraction", drill.tolist())
targets = [84.6, 363.8, 526.6, 1187.0]
checks = []
for j, (value, ref) in enumerate(zip(prox, targets), 1):
    key = f"f{j}"
    result.add_quantity(key, float(value), unit="Hz")
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(value),
            expected=ref,
            relative_tolerance=np.nextafter(0.01, 0.0).item(),
            reference="dyna9.dgibi: M.V. Barton 1951, each error < 1%.",
        )
    )
path = run.artifact("frequencies.csv")
np.savetxt(
    path,
    np.column_stack((np.arange(1, 5), shifts, prox, f[:4], targets, np.abs(prox / targets - 1))),
    delimiter=",",
    comments="",
    header="index,shift_Hz,f_Hz,blind_Hz,ref_Hz,relative_error",
)
result.add_artifact("frequencies", path, required=True)
result.add_verification(verification.report(*checks))
run.publish(result)
