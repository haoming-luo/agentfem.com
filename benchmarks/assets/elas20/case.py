"""Pressurized straight pipe - elbow - straight pipe; SI; piecewise tangent."""

import os

import numpy as np
from agentfem import (
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
)

run = project.current_run()
refine = int(os.environ.get("PIPE_REFINE", "1"))
if refine < 1:
    raise ValueError("PIPE_REFINE must be a positive integer.")

E, nu, p = 2.1e11, 0.3, 15.0e6  # executable MATE, not the introductory comment
ro, h, R, L = 0.2032, 0.026187, 0.61, 3.048
ri = ro - h
v = np.linspace(0.0, L, 5 * refine + 1)
a = np.linspace(0.0, np.pi / 2, 10 * refine + 1)
straight_in = np.column_stack((np.zeros_like(v), v))
bend = np.column_stack((R * (1 - np.cos(a)), L + R * np.sin(a)))
straight_out = np.column_stack((R + v, np.full_like(v, L + R)))
xy = np.vstack((straight_in[:-1], bend[:-1], straight_out))

# Timoshenko chords interpolate Ux, Uy and counterclockwise Rz linearly.
# Only the shear term uses midpoint integration.
domain = mesh.polyline(xy)
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress"),
    mesh=domain,
    units=units.consistent(length="m", time="s", force="N"),
)
q = model.field(fields.vector_unknown(domain, dim=3, name="Ux_Uy_Rz"))
A = mesh.face(domain, axis="y", value=0.0, tag=1)
model.fix(q, on=A, name="clamp")

# Radius correction is restricted to the arc. The straight cells remain unmodified.
elbow = mesh.cell_region(
    domain, tag=1, name="elbow", marker=lambda x: (x[0] >= 0.0) & (x[0] <= R) & (x[1] >= L)
)
pipe = operators.PlanarPipe(
    young=E,
    poisson=nu,
    outer_radius=ro,
    thickness=h,
    pressure=p,
    shear_factor=0.5,
    bends=((elbow, R),),
)
correct = int(os.environ.get("PIPE_LOAD_CORRECTION", "1"))
if correct not in (0, 1):
    raise ValueError("PIPE_LOAD_CORRECTION must be 0 or 1.")
# Closed ends: pπri² pulls along +x at B and −y at A. Adjacent end
# forces also act at each turn. Only the arc thrust is multiplied by
# sec(half the chord angle) when the correction is enabled.
load = pipe.pressure_load(q.test, chord_correction=bool(correct))

step = model.step(target=q, K=pipe.stiffness(q.trial, q.test), F=load)
answer = step.solve_result(
    moment_reference=xy[0], output=run.artifact("section.xdmf"), strict_output=True
)
stations = results.sample_points(q, xy)
answer.add_table(
    "section_table",
    run.artifact("section.csv"),
    np.column_stack((xy, stations)),
    columns="x_m,y_m,ux_m,uy_m,rz_rad",
)

# Keep the audit keys used in the original benchmark; all resultants are native.
for label, source in (("support", "reaction"), ("external", "external")):
    answer.add_quantity(label + "_force", answer.quantity(source + "_force_resultant"), unit="N")
    answer.add_quantity(
        label + "_moment_about_A", answer.quantity(source + "_moment_resultant"), unit="N*m"
    )
answer.add_quantity("imbalance_force", answer.quantity("force_balance_residual"), unit="N")
answer.add_quantity("imbalance_moment", answer.quantity("moment_balance_residual"), unit="N*m")
if not (answer.quantity("relative_force_balance_error") < 1.0e-7):
    raise ValueError("Unbalanced force.")
if not (answer.quantity("relative_moment_balance_error") < 1.0e-7):
    raise ValueError("Unbalanced moment.")

# Each shared junction appears only once in xy. The reference displacements
# at the elbow entry A', exit B' and free end B are given in millimetres.
entry = stations[len(straight_in) - 1]
exit_bend = stations[-len(straight_out)]
outlet = stations[-1]
for key, value, mm in [
    ("ux_B", outlet[0], 0.822),
    ("uy_B", outlet[1], 0.822),
    ("ux_Bp", exit_bend[0], 0.137),
    ("uy_Bp", exit_bend[1], 0.822),
    ("uy_Ap", entry[1], 0.685),
]:
    ref = mm * 1.0e-3
    answer.add_quantity(key, float(value), unit="m")
    answer.check_quantity(
        key,
        expected=ref,
        absolute_tolerance=0.05 * ref,
        reference="elas20.dgibi: 5%",
    )
answer.add_quantity(
    "straight_extension_theory", float(p * np.pi * ri**2 * L / (E * pipe.area)), unit="m"
)
chord_factor = 1 / np.cos((a[1] - a[0]) / 2) if correct else 1.0
answer.add_quantity("chord_factor", float(chord_factor), unit="1")
run.publish(answer)
