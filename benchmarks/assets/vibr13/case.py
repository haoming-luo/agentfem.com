"""VIBR13: tension-stiffened cantilever tube. Small strain, SI, consistent mass."""

import os

import numpy as np
from agentfem import (
    dynamics,
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
    verification,
)
from mpi4py import MPI

run = project.current_run()
scale = float(os.getenv("MODAL_RHO_SCALE", "1"))
if not np.isfinite(scale) or scale <= 0:
    raise ValueError("Density must be finite and positive.")
E, nu, rho = 9.8e10, 0.30, 6550.0 * scale
G = E / (2 * (1 + nu))
L, R, r, cells = 0.5, 0.00475, 0.00418, 50
A = np.pi * (R**2 - r**2)
I = np.pi * (R**4 - r**4) / 4
As, J = A / 2, 2 * I
tension = float(os.getenv("VIBR13_TENSION_N", "150."))
if not np.isfinite(tension) or tension < 0.0:
    raise ValueError("Supply finite, nonnegative tension.")
x = np.linspace(0, L, cells + 1)
tube = mesh.from_arrays(
    cells=np.c_[np.arange(cells), np.arange(1, cells + 1)],
    coordinates=np.c_[x, 0 * x, 0 * x],
    cell_type="interval",
    comm=MPI.COMM_SELF,
)
root = mesh.face(tube, axis="x", value=0.0, name="PA", tag=1)
tip = mesh.face(tube, axis="x", value=L, name="PB", tag=2)


# Both stages use the same lateral restrictions and elastic section.
def member(study, theory):
    model = models.create(study=study, mesh=tube, units=units.si())
    q = model.field(fields.vector_unknown(tube, dim=6, name="member"))
    model.fix(q, on=root, components=(0, 1, 4, 5))  # UX, UY, RY, RZ
    model.fix(q, location=lambda p: np.ones(p.shape[1], bool), components=(2, 3))  # UZ, RX
    if theory == "timoshenko":
        stiffness = operators.timoshenko_beam_operator(
            q.trial,
            q.test,
            frame=np.eye(3),
            rigidities=(E * A, G * As, G * As, G * J, E * I, E * I),
        )
    else:
        stiffness = operators.euler_bernoulli_beam_operator(
            q.trial, q.test, frame=np.eye(3), rigidities=(E * A, G * J, E * I, E * I)
        )
    return model, q, stiffness


result = results.SimulationResult("vibr13")
result.add_quantity("density", rho, unit="kg/m^3")
result.add_quantity("tension", tension, unit="N")
# LisFreqT contains eleven entries; NbMod=10, including the axial sixth mode.
targets = [37.24, 184.35, 489.36, 942.76, 1541.4, 1934.2, 2280.0, 3152.7, 4153.3, 5275.0]
checks = []
rows = []
for tag, theory in [("TIMO", "timoshenko"), ("POUT", "euler_bernoulli")]:
    # 1. Compute the signed static axial force from the converged end displacement.
    static, q0, K0 = member(studies.static_solid(dimension=3), theory)
    F = operators.from_ufl(tension * q0.test[0] * tip.measure, name="tip_tension")
    static.step(target=q0, K=K0, F=F).solve_result()
    tip_axial = dynamics.nodal_projection(q0, (L, 0.0, 0.0), np.eye(6)[0]) @ q0.value.x.array
    N = float(E * A * tip_axial / L)
    np.testing.assert_allclose(N, tension, rtol=1e-9, atol=1e-10)
    result.add_quantity(tag + "_axial", N, unit="N")
    result.add_quantity(tag + "_extension", float(tip_axial), unit="m")

    # 2. Free oscillations with the axial initial-stress contribution K_sigma.
    modal, q, K = member(studies.modal_solid(dimension=3), theory)
    if N:
        KG = operators.beam_geometric_stiffness(
            q.trial, q.test, frame=np.eye(3), axial_force=N, theory=theory
        )
        K = operators.combine(K, KG, name="preloaded_stiffness")
    if tag == "TIMO":
        M = operators.timoshenko_mass_operator(
            q.trial,
            q.test,
            frame=np.eye(3),
            line_density=rho * A,
            rotary_inertias=(rho * J, rho * I, rho * I),
        )
    else:
        M = operators.euler_bernoulli_mass_operator(
            q.trial,
            q.test,
            frame=np.eye(3),
            line_density=rho * A,
            polar_inertia=rho * J,
            bending_inertias=(rho * I, rho * I),
        )
    step = modal.step(target=q, K=K, M=M, modes=10)
    spec = dynamics.search_modes(step, method="lanczos", frequencies_hz=500.0)
    f = spec.frequencies
    print(tag, f, flush=True)
    blind = dynamics.search_modes(step, method="lanczos", frequencies_hz=0.0)
    np.testing.assert_allclose(f, blind.frequencies, rtol=1.0e-7, atol=0.0)
    result.add_quantity(tag + "_residuals", spec.residual_norms.tolist())
    result.add_quantity(tag + "_blind", blind.frequencies.tolist(), unit="Hz")

    # 3. Retain all modes in ascending order without skipping repeated frequencies.
    xy = q.space.tabulate_dof_coordinates()
    modes = spec.modes.reshape(len(xy), 6, 10)
    path = run.artifact(tag + "_modes.csv")
    np.savetxt(
        path,
        np.c_[xy[:, 0], modes.reshape(len(xy), -1)][xy[:, 0].argsort()],
        delimiter=",",
        comments="",
        header="x,"
        + ",".join(f"{k}{j}" for k in ("ux", "uy", "uz", "rx", "ry", "rz") for j in range(1, 11)),
    )
    result.add_artifact(tag + "_modes", path, required=True)
    for j, (value, ref) in enumerate(zip(f, targets), 1):
        key = f"{tag}_f{j}"
        result.add_quantity(key, float(value), unit="Hz")
        rows.append((tag, j, value, ref, abs(value / ref - 1)))
        checks.append(
            verification.VerificationClaim.compare(
                name=key,
                observable=key,
                actual=float(value),
                expected=ref,
                relative_tolerance=np.nextafter(0.05, 0.0).item(),
                reference="vibr13.dgibi: LisFreqT (VITAMINE except axial), first 10, each < 5%.",
            )
        )

path = run.artifact("frequencies.csv")
np.savetxt(
    path,
    np.asarray(rows, dtype=object),
    fmt="%s",
    delimiter=",",
    comments="",
    header="theory,index,f_Hz,ref_Hz,relative_error",
)
result.add_artifact("frequencies", path, required=True)
result.add_verification(verification.report(*checks))
run.publish(result)
