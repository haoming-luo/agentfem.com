"""Monotone column pushover (SI). Check the base moment and hinge rotation on the positive branch."""

import numpy as np
import ufl
from agentfem import (
    boundary_models,
    dynamics,
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
    verification,
)

run = project.current_run()
H, area, inertia, polar = 1.5, 0.0289, 7.137e-5, 1.178e-4
E, nu, rho, gravity = 35510.0e6, 0.2, 2516.0, 9.81
rigidities = (E * area, E / (2 * (1 + nu)) * polar, E * inertia, E * inertia)
domain = mesh.from_arrays(
    coordinates=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, H]]),
    cells=np.array([[0, 1]]),
    cell_type="interval",
)
foot = mesh.face(domain, axis="z", value=0.0, tag=1, name="A0")
head = mesh.face(domain, axis="z", value=H, tag=2, name="B0")

# Monotone positive envelope. The first slope is the elastic part already
# in the beam. A0 ground is fixed; the beam-side Rx may turn after yielding.
model = models.create(
    study=studies.static_solid(dimension=3),
    mesh=domain,
    units=units.consistent(length="m", force="N", time="s"),
)
UX, UY, UZ, RX, RY, RZ = range(6)
q = model.field(fields.vector_unknown(domain, dim=6))
model.fix(q, on=foot, components=(UX, UY, UZ, RY, RZ))
model.fix(q, on=head, components=(UX, UZ, RY, RZ))
hinge = boundary_models.TabulatedRotationalHinge(
    on=foot,
    component=RX,
    rotations=(0.0, 1.764e-4, 0.02455, 0.0308),
    moments=(0.0, 596.1, 18120.0, 21401.0),
)
beam = operators.euler_bernoulli_beam_operator(
    q.trial,
    q.test,
    frame=[[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]],
    rigidities=rigidities,
)

# The 2 t UY-only lump has no UZ gravity. Keep distributed weight during
# the lateral ramp; the two original PROG ranges meet at 1 kN.
loads = 1.0e4 * np.array([0.0, 0.05, 0.1, 0.1, 0.6, 1.1, 1.4266])
history = []
last = 0.0
# Same component order [Ux, Uy, Uz, Rx, Ry, Rz] for displacement and conjugate loads.
A0, B0 = (0.0, 0.0, 0.0), (0.0, 0.0, H)
base_rx = dynamics.nodal_projection(q, A0, np.eye(6)[RX])
head_rx = dynamics.nodal_projection(q, B0, np.eye(6)[RX])
head_uy = dynamics.nodal_projection(q, B0, np.eye(6)[UY])
for i, load in enumerate(loads):
    F = operators.from_ufl(
        -rho * area * gravity * q.test[UZ] * ufl.dx + load * q.test[UY] * head.measure,
        name="weight_and_lateral_force",
    )
    station = hinge.equilibrium(model, target=q, K=beam, F=F, previous_moment=last)
    result = station.step.solve_result(
        output=run.artifact("fields.xdmf") if i == len(loads) - 1 else None, strict_output=True
    )
    # Read the assembled reactions independently of the interpolated envelope.
    reactions = station.step.reaction_field().x.array
    motion = q.value.x.array
    last = float(base_rx @ reactions)
    np.testing.assert_allclose(last, station.moment, atol=1.0e-7)
    history.append(
        [
            load,
            station.branch,
            last,
            -base_rx @ motion,
            head_uy @ motion,
            head_rx @ motion,
            head_rx @ reactions,
        ]
    )

load, branch, moment, rotation, tip, slope, top_moment = np.asarray(history).T
np.testing.assert_allclose(moment, load * H, atol=1.0e-7, rtol=1.0e-10)
# Implementation check using the same envelope as the hinge, not independent
# material data: total tabulated rotation minus the column's elastic share.
elastic_slope = hinge.moments[1] / hinge.rotations[1]
plastic_ref = np.interp(load * H, hinge.moments, hinge.rotations) - load * H / elastic_slope
np.testing.assert_allclose(rotation, plastic_ref, atol=1.0e-12)
np.testing.assert_allclose(top_moment, 0.0, atol=1.0e-7)
# The final elastic beam energy alone is not the work of the pushover.
result = results.SimulationResult(
    "Monotone column pushover",
    fields=result.fields,
    artifacts=result.artifacts,
    metadata={
        "final_branch_solve": result.metadata,
        "scope": "Positive GLOBAL envelope with one end hinge; RX at A0 on beam side.",
    },
)
for key, values, unit in (
    ("Mx_max", moment, "N*m"),
    ("Uy_tip", tip, "m"),
    ("rotation_pl", rotation, "rad"),
):
    result.add_quantity(key, float(values[-1]), unit=unit)
path = run.artifact("history.csv")
np.savetxt(
    path,
    history,
    delimiter=",",
    header="Fy_N,branch,Mx_Nm,plastic_rad,Uy_m,Rx_rad,Mtip_Nm",
    comments="",
)
result.add_artifact("history", path)
# The original reaction measures equilibrium; rotation tests the hinge itself.
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="base_reaction",
            observable="Mx_max",
            actual=float(moment[-1]),
            expected=21401.0,
            relative_tolerance=1.0e-3,
            reference="plas13.dgibi:162-170",
        ),
        verification.VerificationClaim.compare(
            name="hinge_response",
            observable="rotation_pl",
            actual=float(rotation[-1]),
            expected=float(plastic_ref[-1]),
            absolute_tolerance=1.0e-12,
            reference="Tabulated total rotation less initial elastic rotation at Fy × H",
        ),
    )
)
run.publish(result)
