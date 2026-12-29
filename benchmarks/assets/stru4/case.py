"""Quarter-circle tube under an in-plane force and couple; SI."""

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
    verification,
)

run = project.current_run()
refine = int(os.environ.get("PIPE_REFINE", "1"))
if refine < 1:
    raise ValueError("PIPE_REFINE must be a positive integer.")

E, nu, ro, ri, R = 2.0e11, 0.3, 0.01, 0.008, 3.0
theta = np.linspace(0.0, np.pi / 2, 20 * refine + 1)
xy = R * np.column_stack((np.sin(theta), np.cos(theta)))

# Each station carries two translations and one counterclockwise section rotation.
i = np.arange(len(xy) - 1)
domain = mesh.from_arrays(cells=np.column_stack((i, i + 1)), coordinates=xy, cell_type="interval")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress"),
    mesh=domain,
    units=units.consistent(length="m", time="s", force="N"),
)
q = model.field(fields.vector_unknown(domain, dim=3, name="Ux_Uy_Rz"))
A = mesh.face(domain, axis="x", value=0.0, tag=1)
model.fix(q, on=A, name="clamp")

# Polygonal approximation of a curved centerline; no ovalization correction.
pipe = operators.PlanarPipe(
    young=E, poisson=nu, outer_radius=ro, thickness=ro - ri, shear_factor=0.5
)
end = mesh.face(domain, axis="y", value=0.0, tag=2)
fx, fy, mz = 10.0, 5.0, 8.0
load = operators.planar_frame_load(q.test, on=end, force=(fx, fy), moment=mz)

step = model.step(target=q, K=pipe.stiffness(q.trial, q.test), F=load)
answer = step.solve_result(
    moment_reference=xy[0], output=run.artifact("section.xdmf"), strict_output=True
)
stations = results.sample_points(q, xy)
np.savetxt(
    run.artifact("section.csv"),
    np.column_stack((xy, stations)),
    delimiter=",",
    header="x_m,y_m,ux_m,uy_m,rz_rad",
    comments="",
)
answer.add_artifact("section_table", run.artifact("section.csv"))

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

# Official ideal curved-beam solution uses a rounded inertia.
pi = np.pi
B = E * 4.637e-9
target = [
    R**2 / (4 * B) * (fx * pi * R + 2 * fy * R + 4 * mz),
    R**2 / (4 * B) * (2 * fx * R + (3 * pi - 8) * fy * R + 2 * (pi - 2) * mz),
    R / (4 * B) * (4 * R * fx + 2 * (pi - 2) * fy * R + 2 * pi * mz),
]
checks = []
for key, v, ref, unit in zip(["ux_B", "uy_B", "rz_B"], stations[-1], target, ["m", "m", "rad"]):
    answer.add_quantity(key, float(v), unit=unit)
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(v),
            expected=float(ref),
            absolute_tolerance=0.05 * abs(ref),
            reference="stru4.dgibi, analytical beam",
        )
    )
answer.add_verification(verification.report(*checks))
run.publish(answer)
