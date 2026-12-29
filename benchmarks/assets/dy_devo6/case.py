"""Point mass against a one-sided stop: permanent set across two successive impacts."""

import numpy as np
from agentfem import dynamics, fields, mesh, project, results
from mpi4py import MPI

run = project.current_run()
result = results.SimulationResult("dy_devo6")
mass, stiffness, limit = 100000.0, 100.0, 50.0  # kg, N/m, N
amplitudes = (1.0, 1.5)  # m; displacement scales for the prescribed acceleration
dt, split, end = 0.01, 6.0, 12.0
omega = 0.125 * 2 * np.pi

# The mass starts at x=0 against a virgin stop. Positive X closes the
# contact; above the cap, additional closure becomes permanent indentation.
stop = dynamics.UnilateralStop(normal=[1.0], gap=0.0, stiffness=stiffness, yield_force=limit)


def driving_force(t):
    amplitude = amplitudes[0] if t < split else amplitudes[1]
    return -mass * omega**2 * amplitude * np.sin(omega * t)


def impact(method, blocks):
    return dynamics.generalized_response(
        mass=mass,
        stops=[stop],
        force=driving_force,
        initial_position=0.0,
        initial_velocity=omega,  # m/s as prescribed, not reset at split
        method=method,
        dt=dt,
        steps=blocks,
    )


# DYNE continues into the second block without resetting the plastic indent.
# As in the deck, the implicit reference stops after the first block.
first, second = round(split / dt), round((end - split) / dt)
main = impact("central_difference", (first, second))
control = impact("newmark", first)
for tag, track in [("impact", main), ("implicit", control)]:
    result.add_table(
        tag,
        run.artifact(tag + ".csv"),
        np.column_stack(
            (
                track.times,
                track.displacement,
                track.velocity,
                track.acceleration,
                track.normal_force,
                track.permanent_set,
            )
        ),
        columns="time,x,speed,acceleration,contact,set",
    )
position = main.displacement[:, 0]
indent = main.permanent_set[:, 0]
result.add_histories(
    main.times,
    {"UX": position, "F_stop": main.normal_force[:, 0], "plastic_set": indent},
    units={"UX": "m", "F_stop": "N", "plastic_set": "m"},
)

# Two translating marker nodes visualize the point coordinate only.
marker = mesh.polyline([[0.0, -0.04, 0.0], [0.0, 0.04, 0.0]], comm=MPI.COMM_SELF)
U = fields.vector_unknown(marker, dim=3, name="U").value
with results.UnifiedXDMFTimeSeries(run.artifact("motion.xdmf")) as stream:
    for t, u in zip(main.times[::10], position[::10], strict=True):
        dynamics.rigid_displacement(U, translation=(u, 0.0, 0.0), rotation=(0.0, 0.0, 0.0))
        stream.write_fields(t, U)
stream.attach_to(result, units={"U": "m", "UMAG": "m"})

# The deck gates only the two DYNE maxima; PASAPAS is a separate diagnostic.
# Both windows include the transition: the second impact starts with the first set.
d1 = float(indent[main.times <= split].max())
d2 = float(indent[main.times >= split].max())
gap = max(abs(d1 / 0.5 - 1), abs(d2 / 1.5 - 1))
result.add_quantity("first_set", d1, unit="m")
result.add_quantity("second_set", d2, unit="m")
result.add_quantity("implicit_set", float(control.permanent_set[:, 0].max()), unit="m")
result.add_quantity("gap_max", gap, unit="1")
result.check_quantity(
    "gap_max", expected=0.0, absolute_tolerance=0.005, reference="dy_devo6.dgibi:265-283"
)
run.publish(result)
