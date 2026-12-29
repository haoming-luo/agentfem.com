"""Monotone column pushover (SI). Check the base moment and hinge rotation on the positive branch."""

import numpy as np
from agentfem import (
    boundary_models,
    fields,
    loads,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
)

run = project.current_run()
H, area, inertia, polar = 1.5, 0.0289, 7.137e-5, 1.178e-4
E, nu, rho, gravity = 35510.0e6, 0.2, 2516.0, 9.81
rigidities = (E * area, E / (2 * (1 + nu)) * polar, E * inertia, E * inertia)
A0, B0 = (0.0, 0.0, 0.0), (0.0, 0.0, H)
domain = mesh.polyline([A0, B0])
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
lateral = 1.0e4 * np.array([0.0, 0.05, 0.1, 0.1, 0.6, 1.1, 1.4266])
history, vertical = [], []
last = 0.0
# The beam uses [Ux, Uy, Uz, Rx, Ry, Rz] for displacements and conjugate loads.
weight = loads.body_load((0., 0., -rho * area * gravity, 0., 0., 0.), domain=domain)
for i, load in enumerate(lateral):
    push = loads.boundary_load((0., load, 0., 0., 0., 0.), on=head)
    F = operators.load_vector(q, loads=(weight, push))
    station = hinge.equilibrium(model, target=q, K=beam, F=F, previous_moment=last)
    result = station.step.solve_result(
        output=run.artifact("fields.xdmf") if i == len(lateral) - 1 else None, strict_output=True
    )
    # Read the assembled reactions independently of the interpolated envelope.
    reactions = station.step.reaction_field()
    ends = results.sample_points({"U": q, "RF": reactions}, [A0, B0])
    base, tip = ends["U"]
    vertical.append(ends["RF"][:, UZ].sum())
    last, top_moment = ends["RF"][:, RX]
    np.testing.assert_allclose(last, station.moment, atol=1.0e-7)
    # A +Y force at height H has moment −Fy H about global x.
    # Its support reaction is positive; the beam turns toward +Y (negative Rx).
    history.append([load, station.branch, last, -base[RX], tip[UY], tip[RX], top_moment])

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
result.add_table(
    "history",
    run.artifact("history.csv"),
    history,
    columns="Fy_N,branch,Mx_Nm,plastic_rad,Uy_m,Rx_rad,Mtip_Nm",
)
# The original reaction measures equilibrium; rotation tests the hinge itself.
result.check_quantity(
    "Mx_max",
    name="base_reaction",
    expected=21401.0,
    relative_tolerance=1.0e-3,
    reference="plas13.dgibi:162-170",
)
result.check_quantity(
    "rotation_pl",
    name="hinge_response",
    expected=float(plastic_ref[-1]),
    absolute_tolerance=1.0e-12,
    reference="Tabulated total rotation less initial elastic rotation at Fy × H",
)
# Both vertical supports together carry the distributed weight at every station.
result.add_quantity("weight_balance", max(abs(np.array(vertical) - rho * area * gravity * H)), unit="N")
result.check_quantity(
    "weight_balance", expected=0.0, absolute_tolerance=1.0e-7,
    reference="Total vertical support force equals column weight at every station",
)
result.add_scientific_inputs(
    height=H, area=area, inertia=inertia, polar=polar, young=E, poisson=nu,
    density=rho, gravity=gravity, force_y=lateral.tolist(),
    hinge_moments=hinge.moments, hinge_rotations=hinge.rotations,
)
run.publish(result)
