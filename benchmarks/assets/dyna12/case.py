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
)

run = project.current_run()
length, thrust = 140.0, 100.0
base, mid, tip = 0.0, length / 2, length
domain = mesh.polyline([(0.0, y, 0.0) for y in (base, mid, tip)])
rod = models.create(study=studies.dynamic_solid(dimension=3, method="newmark"), mesh=domain)
u = rod.field(fields.vector_unknown(domain, dim=3, name="U"))
# Linear truss: E, A and rho enter; Poisson's ratio has no axial work.
E, nu, A, rho = 1.0e4, 0.3, 1.0, 0.1
axis = ufl.as_vector([0.0, 1.0, 0.0])


def extension(v):
    return ufl.dot(axis, ufl.grad(v) * axis)


K = operators.from_ufl(E * A * extension(u.trial) * extension(u.test) * ufl.dx, name="axial")
M = operators.from_ufl(rho * A * ufl.dot(u.trial, u.test) * ufl.dx, name="consistent_translations")
# Start the unsupported rod at rest. Only the +Y base thrust changes
# its total momentum. Impulse = thrust × (plateau + two half ramps).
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
# The three probes must cover the same accepted times. Omit only the initial row.
probes = [result.histories[key] for key in ("y0", "y1", "y2")]
base_probe = probes[0]
for probe in probes[1:]:
    if (probe.abscissa_name, probe.abscissa_unit) != (
        base_probe.abscissa_name,
        base_probe.abscissa_unit,
    ):
        raise ValueError("The rod probes use different clocks.")
    np.testing.assert_array_equal(probe.abscissa, base_probe.abscissa)
t = base_probe.abscissa[1:]
motion = np.column_stack([probe.values[1:] for probe in probes])
# Two equal, uniform bars: each assigns half its mass to each endpoint.
centroid = motion @ np.array([0.25, 0.50, 0.25])
result.metadata["trapezoid"] = {
    "impulse_force_times_time": impulse,
    "centroid_time": pulse_centroid,
}
result.add_table(
    "motion",
    run.artifact("motion.csv"),
    np.c_[t, motion, centroid],
    columns="t,base,mid,tip,centroid",
)
for i, (station, ref) in enumerate(stations, 1):
    base_uy = dynamics.at_station(t, motion[:, 0], station)
    result.add_quantity(f"uy_{i}", float(base_uy), unit="original")
    result.check_quantity(
        f"uy_{i}",
        name=f"time_{i}",
        expected=ref,
        absolute_tolerance=0.05 * ref,
        reference="dyna12.dgibi",
    )
    # The full impulse applies only after the falling ramp. The centroid
    # cancels elastic motion and retains the drift from zero initial velocity.
    if station < 2 * rise + hold:
        raise ValueError("The centroid reference requires a completed thrust pulse.")
    translation = impulse * (station - pulse_centroid) / (rho * A * length)
    if not (
        np.isclose(dynamics.at_station(t, centroid, station), translation, atol=1.0e-9, rtol=0)
    ):
        raise ValueError("Rigid translation differs from the prescribed station.")
run.publish(result)
