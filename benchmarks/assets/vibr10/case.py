"""vibr10: two degenerate transverse rotor modes under quadrature unbalance forces."""

import numpy as np
from agentfem import dynamics, project

run = project.current_run()
# Point P1, physical coordinates (UY, UZ). SI.
mass, stiffness = 40.0, 4.0e5
omega, imbalance = 19.0985, 1.0e-4  # rad/s, unbalance mass × eccentricity (kg m)
# The signed sine comparison assumes a positive dynamic stiffness.
if not 0.0 < omega < np.sqrt(stiffness / mass):
    raise ValueError("The undamped orbit check requires a positive speed below resonance.")
M, K = mass * np.eye(2), stiffness * np.eye(2)
basis = dynamics.solve_dense_modes(K, M, modes=2)
phi = basis.modes
result = basis.to_result(name="vibr10")
result.add_quantity("P1", [1.0, 0.0, 0.0], unit="m")
result.add_quantity("omega", omega, unit="rad/s")

# Cast3M stores sine in Re, cosine in Im. Project each real load, solve both
# modal impedances, then recover physical (UY, UZ). Undamped, no phase lag.
sine, cosine = (1.0, -1.0), (1.0, 1.0)
force = imbalance * omega**2 * np.column_stack((sine, cosine))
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
for (real, imag, sign), (sin_value, cos_value) in zip(
    [("YR1", "YI1", 1.0), ("ZR1", "ZI1", -1.0)],
    motion,
    strict=True,
):
    result.add_quantity(real, float(sin_value), unit="m")
    result.add_quantity(imag, float(cos_value), unit="m")
    result.check_quantity(
        real,
        expected=sign * reference,
        absolute_tolerance=float(np.nextafter(0.001 * reference, 0.0)),
        reference="vibr10.dgibi: sine response amplitude at P1",
    )

# One reconstructed period at the single point. No solid shaft mesh is present.
phase = np.linspace(0.0, 2 * np.pi, 129)
y, z = motion @ np.array([np.sin(phase), np.cos(phase)])
result.add_histories(phase / omega, {"UY": y, "UZ": z}, units={"UY": "m", "UZ": "m"})
result.add_table(
    "orbit",
    run.artifact("orbit.csv"),
    np.column_stack((phase / omega, y, z)),
    columns="time_s,UY_m,UZ_m",
)
run.publish(result)
