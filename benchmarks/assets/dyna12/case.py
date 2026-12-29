"""dyna12: two free SEG2 truss elements in 3D. Free rocket idealization.
No named units in the deck. Keep a consistent length L, force F and time T:
E in F/L², density in FT²/L⁴, and reported displacements in original L."""

import numpy as np
import ufl
from agentfem import (
    amplitudes,
    dynamics,
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    verification,
)

run = project.current_run()
length, thrust = 140.0, 100.0
base, mid, tip = 0.0, length / 2, length
domain = mesh.from_arrays(
    cells=np.array([[0, 1], [1, 2]]),
    coordinates=np.array([[0.0, base, 0.0], [0.0, mid, 0.0], [0.0, tip, 0.0]]),
    cell_type="interval",
)
rod = models.create(study=studies.dynamic_solid(dimension=3, method="newmark"), mesh=domain)
u = rod.field(fields.vector_unknown(domain, dim=3, name="U"))
# Linear truss: E, A and rho enter; Poisson's ratio has no axial work.
E, nu, A, rho = 1.0e4, 0.3, 1.0, 0.1
axis = ufl.as_vector([0.0, 1.0, 0.0])


def extension(v):
    return ufl.dot(axis, ufl.grad(v) * axis)


K = operators.from_ufl(E * A * extension(u.trial) * extension(u.test) * ufl.dx, name="axial")
M = operators.from_ufl(rho * A * ufl.dot(u.trial, u.test) * ufl.dx, name="consistent_translations")
# Symmetric trapezoid. Impulse = thrust × (plateau + two half ramps).
rise, hold = 0.0125, 1.0
pulse = amplitudes.tabular(
    [0.0, rise, rise + hold, 2 * rise + hold, 3.0], [0.0, 1.0, 1.0, 0.0, 0.0]
)
impulse = thrust * (hold + rise)
pulse_centroid = (2 * rise + hold) / 2
rod.traction((0.0, thrust, 0.0), on=mesh.face(domain, axis="y", value=0.0, tag=1), amplitude=pulse)
F = rod.external_force(u)
# End the run at the last observation time. Reference displacements are not
# inputs to the integrator. The observed node is the thrust end (base).
stations = [(1.9125, 10.89972), (2.0625, 11.73228)]
dt = 0.25 / 20.0
step = rod.step(
    target=u,
    K=K,
    M=M,
    F=F,
    method="newmark",
    dt=dt,
    steps=round(stations[-1][0] / dt),
    save_every=3,
    progress=False,
)
history = tuple(
    results.probe_history(f"y{i}", at=(0.0, y, 0.0), component=1)
    for i, y in enumerate([base, mid, tip])
)
result = step.solve_result(output=run.artifact("rod.xdmf"), history=history)
path = run.artifact("motion.csv")
t = result.histories["y0"].abscissa[1:]  # exclude initial state as in original CSV
a = np.column_stack(
    [np.asarray(result.histories[f"y{i}"].values).ravel()[-len(t) :] for i in range(3)]
)
# Two equal, uniform bars: each assigns half its mass to each endpoint.
centroid = a @ np.array([0.25, 0.50, 0.25])
result.metadata["trapezoid"] = {
    "impulse_force_times_time": impulse,
    "centroid_time": pulse_centroid,
}
np.savetxt(
    path, np.c_[t, a, centroid], delimiter=",", header="t,base,mid,tip,centroid", comments=""
)
result.add_artifact("motion", path)
checks = []
for i, (station, ref) in enumerate(stations, 1):
    value = float(dynamics.at_station(t, a[:, 0], station))
    result.add_quantity(f"uy_{i}", value, unit="original")
    checks.append(
        verification.VerificationClaim.compare(
            name=f"time_{i}",
            observable=f"uy_{i}",
            actual=value,
            expected=ref,
            absolute_tolerance=0.05 * ref,
            reference="dyna12.dgibi",
        )
    )
    # Independent rigid-body translation after the pulse; the elastic motion cancels.
    translation = impulse * (station - pulse_centroid) / (rho * A * length)
    if not (
        np.isclose(dynamics.at_station(t, centroid, station), translation, atol=1.0e-9, rtol=0)
    ):
        raise ValueError("Rigid translation differs from the prescribed station.")
result.add_verification(verification.report(*checks))
run.publish(result)
