"""Point mass against a one-sided stop: permanent set across two successive impacts."""

import numpy as np
import ufl
from basix.ufl import element
from mpi4py import MPI

from agentfem import dynamics, fields, mesh, project, results, verification

run = project.current_run()
result = results.SimulationResult("dy_devo6")
mass, stiffness, limit = 100000.0, 100.0, 50.0
dt, split, end = 0.01, 6.0, 12.0
omega = 0.125 * 2 * np.pi

# The original rigid translation approaches a point-plane stop along +X.
stop = dynamics.UnilateralStop(normal=[1.0], stiffness=stiffness, yield_force=limit)


def driving_force(t):
    amplitude = 1.0 if t < split else 1.5
    return -mass * omega**2 * amplitude * np.sin(omega * t)


def impact(method, blocks):
    track = dynamics.generalized_response(
        mass=mass,
        stops=[stop],
        force=driving_force,
        initial_velocity=omega,
        method=method,
        dt=dt,
        steps=blocks,
    )
    return np.column_stack(
        (
            track.times,
            track.displacement,
            track.velocity,
            track.acceleration,
            track.normal_force,
            track.permanent_set,
        )
    )


# DYNE continues into the second block without resetting the plastic indent.
# As in the deck, the implicit reference stops after the first block.
first, second = round(split / dt), round((end - split) / dt)
main = impact("central_difference", (first, second))
control = impact("newmark", first)
for tag, data in [("impact", main), ("implicit", control)]:
    path = run.artifact(tag + ".csv")
    np.savetxt(
        path, data, delimiter=",", header="time,x,speed,acceleration,contact,set", comments=""
    )
    result.add_artifact(tag, path)
result.add_histories(
    main[:, 0],
    {"UX": main[:, 1], "F_stop": main[:, 4], "plastic_set": main[:, 5]},
    units={"UX": "m", "F_stop": "N", "plastic_set": "m"},
)

# Two translating marker nodes visualize the point coordinate only.
marker = mesh.from_arrays(
    cells=np.array([[0, 1]]),
    coordinates=np.array([[0.0, -0.04, 0.0], [0.0, 0.04, 0.0]]),
    coordinate_element=ufl.Mesh(element("Lagrange", "interval", 1, shape=(3,))),
    comm=MPI.COMM_SELF,
)
U = fields.vector_unknown(marker, dim=3, name="U").value
with results.UnifiedXDMFTimeSeries(run.artifact("motion.xdmf")) as stream:
    for t, u in main[::10, :2]:
        U.x.array.reshape(-1, 3)[:, 0] = u
        stream.write_fields(t, U)
stream.attach_to(result, units={"U": "m", "UMAG": "m"})

# The deck gates only the two DYNE maxima; PASAPAS is a separate diagnostic.
d1 = float(main[main[:, 0] <= split, 5].max())
d2 = float(main[main[:, 0] >= split, 5].max())
gap = max(abs(d1 / 0.5 - 1), abs(d2 / 1.5 - 1))
result.add_quantity("first_set", d1, unit="m")
result.add_quantity("second_set", d2, unit="m")
result.add_quantity("implicit_set", float(control[:, 5].max()), unit="m")
result.add_quantity("gap_max", gap, unit="1")
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="gap_max",
            observable="gap_max",
            actual=gap,
            expected=0.0,
            absolute_tolerance=0.005,
            reference="dy_devo6.dgibi:265-283",
        )
    )
)
run.publish(result)
