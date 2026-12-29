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
from agentfem.kernel import dofs
from mpi4py import MPI

run = project.current_run()
result = results.SimulationResult("dy_devo5")
# Beam along +x, vertical spring at x=0, rotation guide at P2 (x=L).
L, n = 50.0, 4  # m, elements
A, I, J = 1.0, 10.0, 1.0  # m², bending and torsion constants in m⁴
E, nu, rho = 1.0e6, 0.3, 0.1  # Pa, Poisson ratio, kg/m³
k = 974.1 / 2  # N/m
tip_intensity = -2.0  # N/m along Y at P2; zero at the spring
peak_s, release_s = 1.0, 1.025  # start from rest; ramp up then unload
dt, count = 0.025, 80  # seconds per interval, intervals
clock = np.arange(count + 1) * dt
if not 0.0 < peak_s < release_s <= clock[-1]:
    raise ValueError("The clock must include the pulse peak and end of unloading, in order.")
observations = [(1, 1.45, 0.23382), (2, 1.9, -0.24283)]
for station in [peak_s, release_s, *(t for _, t, _ in observations)]:
    dynamics.at_station(clock, clock, station)
band_hz, modes = (0.0, 5.0), 2

# Generalized beam coordinates in global axes: only UY and RZ are active.
UX, UY, UZ, RX, RY, RZ = range(6)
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
support = mesh.face(domain, axis="x", value=0.0)
spring = operators.from_ufl(
    k * q.trial[UY] * q.test[UY] * support.measure, name="support_y", kind="elastic_support"
)
model.fix(q, location=mesh.everywhere(), components=(UX, UZ, RX, RY))
model.fix(q, location=mesh.plane("x", L), components=(RZ,))

# FC4 = MASB*FC3 uses linear bar interpolation of nodal translations.
# There are two supported modes in the requested band; reject a different count.
modal = model.step(target=q, K=K + spring, M=M, modes=modes)
x = ufl.SpatialCoordinate(domain)[0]
load = operators.from_ufl((tip_intensity * x / L) * q.test[UY] * ufl.dx, name="triangular_load")
pulse = dynamics.project_modal_load(modal, load, frequencies_hz=band_hz)
# Probe P2: signed vertical translation at the rotation-guided end.
P2 = dynamics.nodal_projection(q, (L, 0.0, 0.0), np.eye(6)[UY])
result.add_quantity("omega", pulse.basis.angular_frequencies.tolist(), unit="rad/s")
# Printed theory, not the Cast3M solver output or a displacement gate (deck 79–84).
# The second frequency differs by about 5.13% before either time integrator runs.
theory_omega = np.array([7.155, 28.23])
if pulse.basis.angular_frequencies.shape != theory_omega.shape:
    raise ValueError("The frequency comparison requires both reference modes in the selected band.")
result.add_quantity(
    "omega_relative_difference",
    (pulse.basis.angular_frequencies / theory_omega - 1.0).tolist(),
    unit="1",
)
result.add_quantity(
    "modal_residues", ((P2 @ pulse.basis.modes) * pulse.force).tolist(), unit="m/s^2"
)

def amplitude(t):
    return np.interp(t, [0.0, peak_s, release_s], [0.0, 1.0, 0.0])


# Same two elastic modes, force and clock. Explicit central differences replace
# the deck’s DYNE DE_VOGELAERE algorithm; no algorithmic identity is assumed.
# Newmark uses implicit average acceleration. response() restores all physical DOFs.
explicit = pulse.response(amplitude=amplitude, dt=dt, steps=count, method="central_difference")
implicit = pulse.response(amplitude=amplitude, dt=dt, steps=count, method="newmark")
tip_explicit, tip_implicit = explicit @ P2, implicit @ P2

# Recover translations only; rotations are never written as a displacement.
U, W = (fields.vector_unknown(domain, dim=3, name=s).value for s in ("U", "U_implicit"))
motion = spaces.named_function(q.space, "motion")
with results.UnifiedXDMFTimeSeries(run.artifact("motion.xdmf")) as stream:
    for i, t in enumerate(clock):
        for field, trace in ((U, explicit), (W, implicit)):
            dofs.assign_owned(motion, trace[i])
            for j in (UX, UY, UZ):
                field.sub(j).interpolate(motion.sub(j))
        stream.write_fields(t, U, W)
stream.attach_to(result, units={"U": "m", "UMAG": "m", "U_implicit": "m"})
result.add_histories(
    clock,
    {"P2_explicit": tip_explicit, "P2_implicit": tip_implicit},
    units={"P2_explicit": "m", "P2_implicit": "m"},
)
# The signed displacement scales with load; both deck targets remain fixed.
for i, t, target in observations:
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
