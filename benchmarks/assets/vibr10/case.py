"""vibr10: two degenerate transverse rotor modes under quadrature unbalance forces."""

import numpy as np
from agentfem import dynamics, project, verification

run = project.current_run()
# Point P1, physical coordinates (UY, UZ). SI.
mass, stiffness = 40.0, 4.0e5
omega, imbalance = 19.0985, 1.0e-4
M, K = mass * np.eye(2), stiffness * np.eye(2)
basis = dynamics.solve_dense_modes(K, M, modes=2)
phi = basis.modes
result = basis.to_result(name="vibr10")
result.add_quantity("P1", [1.0, 0.0, 0.0], unit="m")
result.add_quantity("omega", omega, unit="rad/s")

# Cast3M stores sine in Re, cosine in Im. Project each real load, solve both
# modal impedances, then recover physical (UY, UZ). Undamped, no phase lag.
force = imbalance * omega**2 * np.array([[1.0, 1.0], [-1.0, 1.0]])
f_hz = omega / (2 * np.pi)
response = []
for load in force.T:
    q = dynamics.modal_frequency_response(basis, [f_hz], phi.T @ load, damping_ratio=0.0)
    response.append(phi @ q[0].real)
motion = np.column_stack(response)
residual = np.linalg.norm((K - omega**2 * M) @ motion - force) / np.linalg.norm(force)
result.add_quantity("relative_residual", float(residual), unit="1")
result.add_quantity("forcing_sine_cosine", force.tolist(), unit="N")
if not (residual < 1.0e-12):
    raise ValueError("Mode residual exceeds the limit.")

# Reference used *only* for verification. Preserve the deck's strict inequality.
reference = imbalance * omega**2 / (stiffness - omega**2 * mass)
checks = []
for i, (name, sign) in enumerate([("YR1", 1.0), ("ZR1", -1.0)]):
    observed = float(motion[i, 0])
    result.add_quantity(name, observed, unit="m")
    result.add_quantity(("YI1", "ZI1")[i], float(motion[i, 1]), unit="m")
    checks.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=observed,
            expected=sign * reference,
            absolute_tolerance=float(np.nextafter(0.001 * reference, 0.0)),
            reference="vibr10.dgibi: sine response amplitude at P1",
        )
    )
result.add_verification(verification.report(*checks))

# One reconstructed period at the single point. No solid shaft mesh is present.
phase = np.linspace(0.0, 2 * np.pi, 129)
y, z = motion @ np.array([np.sin(phase), np.cos(phase)])
result.add_histories(phase / omega, {"UY": y, "UZ": z}, units={"UY": "m", "UZ": "m"})
path = run.artifact("orbit.csv")
np.savetxt(
    path,
    np.column_stack((phase / omega, y, z)),
    delimiter=",",
    header="time_s,UY_m,UZ_m",
    comments="",
)
result.add_artifact("orbit", path)
run.publish(result)
