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
    verification,
)
from mpi4py import MPI

run = project.current_run()
result = results.SimulationResult("dy_devo3")
radius, gap, torque = 1.0, -0.00025, 1000.0  # RAY_SUP governs, not the diameter comment
kn, mu = 4.0e6, 0.4
kt = 10 * kn / radius**2
ct = np.sqrt(kt)
law = boundary_models.PenaltyCoulombFrictionLaw(mu, kt)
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
    track = dynamics.generalized_response(
        mass=mass,
        force=(0.0, 0.0, torque),
        stops=stops,
        method=method,
        dt=step_size,
        steps=block_lengths,
        solver_options=solver_options,
    )
    return np.column_stack(
        (
            track.times,
            track.displacement,
            track.velocity[:, 2],
            track.acceleration[:, 2],
            track.shear_force,
            track.normal_force,
        )
    )


# Continue from the accepted state at t=0.2 s. Output interval 0.0008 s.
# The explicit comparison uses central differences in place of the original
# DYNE DE_VOGELAERE. The implicit comparison uses Newmark with a larger step.
explicit = history("central_difference", dt, blocks)
implicit = history(
    "newmark",
    10 * dt,
    tuple(n // 10 for n in blocks),
    solvers.NewtonSolverOptions(absolute_tolerance=1.0e-7, relative_tolerance=1.0e-10),
)
for tag, data in [("explicit", explicit), ("implicit", implicit)]:
    path = run.artifact(tag + ".csv")
    np.savetxt(
        path,
        data,
        delimiter=",",
        comments="",
        header="time,x,y,rz,omega,alpha,shear_bottom,shear_top,normal_bottom,normal_top",
    )
    result.add_artifact(tag, path)
clock = explicit[::stride, 0]
implicit_rotations = np.array(
    [dynamics.at_station(implicit[:, 0], implicit[:, 3], t) for t in clock]
)
result.add_histories(
    clock,
    {"RZ_explicit": explicit[::stride, 3], "RZ_implicit": implicit_rotations},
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
    for t, x, y, r in explicit[::stride, :4]:
        dynamics.rigid_displacement(U, translation=(x, y, 0.0), rotation=(0.0, 0.0, r))
        writer.write_fields(t, U)
writer.attach_to(result, units={"U": "m", "UMAG": "m"})

checks = []
check_time = 0.4  # seconds, independently of field or CSV cadence
# Sustained sliding: both contacts oppose the torque with mu × kn × |gap| × R.
# From rest the reference rotation is 0.5 × net torque / inertia × time².
# The benchmark uses the positive sliding branch, not a general sticking law.
net_torque = torque - 2 * mu * kn * abs(gap) * radius
if net_torque <= 0.0 or gap >= 0.0:
    raise ValueError("This reference requires two preloaded contacts and positive sliding.")
reference_angle = 0.5 * net_torque / mass[2] * check_time**2
for key, track in [("rot_1", explicit), ("rot_2", implicit)]:
    row = dynamics.at_station(track[:, 0], track, check_time)
    result.add_quantity(key, float(row[3]), unit="rad")
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(row[3]),
            expected=reference_angle,
            relative_tolerance=0.01,
            reference="dy_devo3.dgibi:332-361",
        )
    )
result.add_verification(verification.report(*checks))
run.publish(result)
