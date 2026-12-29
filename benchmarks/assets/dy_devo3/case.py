"""Wheel between preloaded planes. Compare rotation at 0.4 s with sliding torque balance."""

import numpy as np
from agentfem import (
    boundary_models,
    dynamics,
    fields,
    mesh,
    project,
    results,
    solvers,
)
from mpi4py import MPI

run = project.current_run()
result = results.SimulationResult("dy_devo3")
# SI: lengths in m, positive torque in N m about +z. Each compressed stop
# starts with normal force kn * |gap| (kn in N/m) and no elastic slip.
radius, gap, torque = 1.0, -0.00025, 1000.0  # RAY_SUP governs, not the diameter comment
kn, mu = 4.0e6, 0.4
kt = 10 * kn / radius**2
ct = np.sqrt(kt)
law = boundary_models.PenaltyCoulombFrictionLaw(mu, kt)
UX, UY, RZ = range(3)
mass = np.ones(3)  # kg, kg, kg m² for UX, UY and RZ
dt, blocks, stride = 4.0e-5, (5000, 5000), 20

# Rigid coordinates [UX, UY, RZ]. Both contacts have the same negative gap.
# Lower and upper contact slips are UX + R*RZ and UX - R*RZ respectively.
stops = [
    dynamics.UnilateralStop(
        normal=(0.0, side, 0.0),
        gap=gap,
        stiffness=kn,
        tangent=(1.0, 0.0, -side * radius),
        friction=law,
        tangential_damping=ct,
    )
    for side in (-1.0, 1.0)
]


def history(method, step_size, block_lengths, solver_options=None):
    return dynamics.generalized_response(
        mass=mass,
        force=(0.0, 0.0, torque),
        stops=stops,
        method=method,
        dt=step_size,
        steps=block_lengths,
        solver_options=solver_options,
    )


# Continue from the accepted state at t=0.2 s. CSVs retain every step:
# 40 µs explicit, 400 µs implicit. Compare RZ and write the wheel every 800 µs.
# The explicit comparison uses central differences in place of the original
# DYNE DE_VOGELAERE. The implicit comparison uses Newmark with a larger step.
explicit = history("central_difference", dt, blocks)
implicit = history(
    "newmark",
    10 * dt,
    tuple(n // 10 for n in blocks),
    solvers.NewtonSolverOptions(absolute_tolerance=1.0e-7, relative_tolerance=1.0e-10),
)
for tag, track in [("explicit", explicit), ("implicit", implicit)]:
    result.add_table(
        tag,
        run.artifact(tag + ".csv"),
        np.column_stack(
            (
                track.times,
                track.displacement,
                track.velocity[:, RZ],
                track.acceleration[:, RZ],
                track.shear_force,
                track.normal_force,
            )
        ),
        columns="time,x,y,rz,omega,alpha,shear_bottom,shear_top,normal_bottom,normal_top",
    )

# Compare on the same accepted stations. Do not interpolate across a contact event.
clock = explicit.times[::stride]
rotation = implicit.displacement[:, RZ]
implicit_rotations = [dynamics.at_station(implicit.times, rotation, t) for t in clock]
result.add_histories(
    clock,
    {
        "RZ_explicit": explicit.displacement[::stride, RZ],
        "RZ_implicit": np.array(implicit_rotations),
    },
    units={"RZ_explicit": "rad", "RZ_implicit": "rad"},
)

# An off-centre spoke makes rigid rotation visible. No fictitious elastic wheel.
theta = np.linspace(0.0, 2 * np.pi, 64, endpoint=False)
coords = radius * np.column_stack((np.cos(theta), np.sin(theta), np.zeros_like(theta)))
coords = np.vstack((coords, [0.0, 0.0, 0.0]))
edges = np.column_stack([np.arange(64), np.roll(np.arange(64), -1)])
rim = mesh.from_arrays(
    cells=np.vstack((edges, [64, 0])),
    coordinates=coords,
    cell_type="interval",
    comm=MPI.COMM_SELF,
)
U = fields.vector_unknown(rim, dim=3, name="U").value
with results.UnifiedXDMFTimeSeries(run.artifact("wheel.xdmf")) as writer:
    for t, (x, y, r) in zip(clock, explicit.displacement[::stride], strict=True):
        dynamics.rigid_displacement(U, translation=(x, y, 0.0), rotation=(0.0, 0.0, r))
        writer.write_fields(t, U)
writer.attach_to(result, units={"U": "m", "UMAG": "m"})

check_time = 0.4  # seconds, independently of field or CSV cadence
# Sustained sliding: both contacts oppose the torque with mu × kn × |gap| × R.
# From rest the reference rotation is 0.5 × net torque / inertia × time².
# The benchmark uses the positive sliding branch, not a general sticking law.
net_torque = torque - 2 * mu * kn * abs(gap) * radius
if net_torque <= 0.0 or gap >= 0.0:
    raise ValueError("This reference requires two preloaded contacts and positive sliding.")
reference_angle = 0.5 * net_torque / mass[RZ] * check_time**2
for key, track in [("rot_1", explicit), ("rot_2", implicit)]:
    angle = dynamics.at_station(track.times, track.displacement[:, RZ], check_time)
    result.add_quantity(key, float(angle), unit="rad")
    result.check_quantity(
        key, expected=reference_angle, relative_tolerance=0.01, reference="dy_devo3.dgibi:332-361"
    )
run.publish(result)
