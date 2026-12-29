"""Spring-supported beam under a triangular pulse. Compare signed tip motion at 1.45 and 1.9 s."""

import numpy as np
import ufl
from agentfem import (
    dynamics,
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    spaces,
    studies,
)
from mpi4py import MPI

run = project.current_run()
result = results.SimulationResult("dy_devo5")
# SI: length in m, E in Pa, density in kg/m³ and spring stiffness in N/m.
L, E, nu, rho, A, I, J = 50.0, 1.0e6, 0.3, 0.1, 1.0, 10.0, 1.0
# Generalized beam coordinates in global axes: only UY and RZ are active.
UX, UY, UZ, RX, RY, RZ = range(6)
k = 974.1 / 2  # Vertical spring at x=0. The opposite end can translate but not rotate.
n = 4
coords = np.linspace(0.0, L, n + 1)[:, None] * np.array([1.0, 0.0, 0.0])
domain = mesh.polyline(coords, comm=MPI.COMM_SELF)
model = models.create(mesh=domain, study=studies.modal_solid(dimension=3))
q = model.field(fields.vector_unknown(domain, dim=6, name="beam"))
K = operators.euler_bernoulli_beam_operator(
    q.trial, q.test, frame=np.eye(3), rigidities=(E * A, E * J / (2 * (1 + nu)), E * I, E * I)
)
M = operators.euler_bernoulli_mass_operator(
    q.trial,
    q.test,
    frame=np.eye(3),
    line_density=rho * A,
    polar_inertia=2 * rho * I,
    bending_inertias=(rho * I, rho * I),
)  # POUT: rotary inertia, without transverse shear
support = mesh.face(domain, axis=0, value=0.0)
spring = operators.from_ufl(
    k * q.trial[UY] * q.test[UY] * support.measure, name="support_y", kind="elastic_support"
)
model.fix(q, location=lambda X: np.ones(X.shape[1], dtype=bool), components=(UX, UZ, RX, RY))
model.fix(q, location=lambda X: np.isclose(X[0], L), components=(RZ,))

# FC4 = MASB*FC3 uses linear bar interpolation of nodal translations.
# There are two supported modes in the requested band; reject a different count.
modal = model.step(target=q, K=K + spring, M=M, modes=2)
x = ufl.SpatialCoordinate(domain)[0]
tip_intensity = -2.0  # N/m along Y at P2; zero at the spring
load = operators.from_ufl((tip_intensity * x / L) * q.test[UY] * ufl.dx, name="triangular_load")
pulse = dynamics.project_modal_load(modal, load, frequencies_hz=(0.0, 5.0))
# Probe P2: signed vertical translation at the rotation-guided end.
P2 = dynamics.nodal_projection(q, (L, 0.0, 0.0), np.eye(6)[UY])
result.add_quantity("omega", pulse.basis.angular_frequencies.tolist(), unit="rad/s")
# Printed theory, not the Cast3M solver output or a displacement gate (deck 79–84).
# The second frequency differs by about 5.13% before either time integrator runs.
theory_omega = np.array([7.155, 28.23])
result.add_quantity(
    "omega_relative_difference",
    (pulse.basis.angular_frequencies / theory_omega - 1.0).tolist(),
    unit="1",
)
result.add_quantity(
    "modal_residues", ((P2 @ pulse.basis.modes) * pulse.force).tolist(), unit="m/s^2"
)

# Start both modal coordinates at rest at zero displacement.
# Ramp to full load over 1 s, then remove it over 0.025 s.
dt, count = 0.025, 80
clock = np.arange(count + 1) * dt


def amplitude(t):
    return np.interp(t, [0.0, 1.0, 1.025, 3.0], [0.0, 1.0, 0.0, 0.0])


# Same two elastic modes, force and clock. Explicit central differences replace
# the deck’s DYNE DE_VOGELAERE algorithm; no algorithmic identity is assumed.
# Newmark uses implicit average acceleration. response() restores all physical DOFs.
explicit = pulse.response(amplitude=amplitude, dt=dt, steps=count, method="central_difference")
implicit = pulse.response(amplitude=amplitude, dt=dt, steps=count, method="newmark")
tip_explicit, tip_implicit = explicit @ P2, implicit @ P2

# Recover translations only; rotations are never written as a displacement.
U, W = (fields.vector_unknown(domain, dim=3, name=s).value for s in ("U", "U_implicit"))
with results.UnifiedXDMFTimeSeries(run.artifact("motion.xdmf")) as stream:
    for i, t in enumerate(clock):
        for field, trace in ((U, explicit), (W, implicit)):
            motion = spaces.named_function(q.space, "motion", value=trace[i])
            for j in (UX, UY, UZ):
                field.sub(j).interpolate(motion.sub(j))
        stream.write_fields(t, U, W)
stream.attach_to(result, units={"U": "m", "UMAG": "m", "U_implicit": "m"})
result.add_histories(
    clock,
    {"P2_explicit": tip_explicit, "P2_implicit": tip_implicit},
    units={"P2_explicit": "m", "P2_implicit": "m"},
)
# Compare signed displacement on opposite sides of the zero crossing.
for i, t, target in [(1, 1.45, 0.23382), (2, 1.9, -0.24283)]:
    for suffix, data in [("", tip_explicit), ("_implicit", tip_implicit)]:
        key = f"w_{i}" + suffix
        result.add_quantity(key, float(dynamics.at_station(clock, data, t)), unit="m")
        result.check_quantity(
            key,
            expected=target,
            relative_tolerance=float(np.nextafter(0.05, 0.0)),
            reference="dy_devo5.dgibi:197-233",
        )
run.publish(result)
