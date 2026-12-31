"""Dynamic Mode I crack growth | Needleman PSCOH: sub3 and sup2

When does the first segment ahead of the notch soften? How fast does the connected front advance?
The 45 x 30 mm sheet starts at rest. Solve the upper half in plane stress, per unit thickness.
                        ^ Upper grip: prescribe vertical motion only
       y = 15 mm  +--------------------------------------------+
                  |                Elastic sheet               |
       y =  0     +-------+====================================+  -> x
                  0       8 mm (notch tip)      Cohesive seam  45 mm
Mirror the lower half for display. Front position is measured from the left edge; advance is x - 8 mm.
Softening starts at peak traction. Record each crossing permanently, but use the current opening for traction.

Run: agentfem run --local-runtime --run-id sub3 --require-verified
Set case below and use a new run ID for each run. Results: outputs/pscoh/<run-id>/.
"""

import numpy as np
from mpi4py import MPI
from agentfem import (
    amplitudes, constitutive, constraints, elements, fields, fracture,
    mesh, models, operators, project, results, spaces, studies, units, verification,
)

# 01  Specimen, material, loading and measurement --------------------------
run = project.current_run()
case = "sub3"  # "sub3" or "sup2"
width, height, notch = 0.045, 0.015, 0.008   # m; height is the half-height
young = 1.5e6                               # Young's modulus [Pa]
nu, rho = 0.49, 1020.0                      # Poisson's ratio [-], density [kg/m^3]
speed = 0.5                                 # Speed of each grip [m/s]
rise = 0.001                                # Acceleration time [s]
window_mm = 1.0                             # Final advance used for the speed fit [mm]
display_fields = ("U", "V", "P22")          # Optional shear: "P12". Cell stresses [MPa].

# Both the mesh and the interface law change between cases. Strength alone cannot explain the difference.
if case == "sub3":
    peak, opening = 175e3, 87e-6                        # Peak traction (Pa), one-sided opening at peak (m)
    fine_end, fine_edges, outer_edges = 0.033, 160, 28
    limit, frame_stride = 10000, 100
elif case == "sup2":
    peak, opening = 76e3, 207.5e-6
    fine_end, fine_edges, outer_edges = 0.018, 110, 48
    limit, frame_stride = 5070, 50
else:
    raise ValueError("Choose sub3 or sup2.")

# Output settings
history_stride = 1      # Accepted steps between history samples
save_fields = True      # Save the deformed sheet and its fields
export_columns = False  # Optional PSCOH comparison tables

if MPI.COMM_WORLD.size != 1:
    raise ValueError("Serial analysis only. Use one rank; restart is unsupported.")
if not all(np.isfinite(v) and v > 0 for v in (young, speed, rise, window_mm)):
    raise ValueError("Modulus, speed, rise time and fit window must be finite and positive.")
if not (0 < notch < fine_end < width and 0.001 < height):
    raise ValueError("Check the ligament, mesh breakpoints and half-height.")
if min(history_stride, frame_stride) < 1:
    raise ValueError("Use positive output intervals.")
if export_columns and history_stride != 1:
    raise ValueError("External PSCOH columns require all accepted stations.")

# 02  Geometry, mesh and degrees of freedom -------------------------------
# Join each rectangle center to its corners to form four P1 triangles. Grade away from the uniform crack path.
x = mesh.graded_axis((0, notch, fine_end, width), intervals=(36, fine_edges, outer_edges),
                     arctan=(2, 0, -3), uniform="incremental")
y = mesh.graded_axis((0, 0.001, height), intervals=(14, 48),
                     arctan=(0, -3), uniform="incremental")
X, cells = mesh.mapped_grid_arrays(axes=(x, y), cell_type="triangle",
                                   diagonal="crossed", triangle_order="edge")
grid = mesh.from_arrays(coordinates=X, cells=cells, cell_type="triangle", comm=MPI.COMM_SELF)
model = models.create(mesh=grid, units=units.si(), study=studies.dynamic_solid(
    dimension=2, assumption="plane_stress", method="explicit"))
u = model.field(fields.displacement(grid, degree=1))
nodes = spaces.InputNodeMap(u.space, np.arange(len(X)))
grip = mesh.boundary(grid, lambda p: np.isclose(p[1], height), name="upper_grip")
seam = mesh.boundary(grid, lambda p: np.isclose(p[1], 0.), name="midline")

# 03  Bulk material and cohesive interface --------------------------------
# One material point per triangle. Use a Jaumann stress update with the original LMAT shear convention.
material = constitutive.isotropic_elastic(young=young, poisson=nu, density=rho)
model.material(material)
law = constitutive.JaumannPlaneStress(material, shear="legacy_mixed")
bulk = elements.PlaneStressTriangle(X, cells, law, block_dofs=nodes.blocks, backend="native")
mass = model.lumped_mass(u)

# The notch is traction-free. Beyond it, T = peak * z * exp(1 - z); z is the opening divided by its value at peak.
# Four Gauss points per segment. Unloading retraces the curve. No shear traction, irreversible damage or deletion.
normal = (0.0, 1.0)
face = fracture.P1NormalBoundary.from_region(
    seam, field=u, origin=(0., 0.), direction=(1., 0.), normal=normal,
    law=fracture.ExponentialNormalLaw(peak_traction=peak, peak_opening=opening),
    start_distance=notch, quadrature_order=4,
)
residual = operators.IncrementalResidual(u, internal=bulk, boundaries=(face,))

# 04  Grip motion and explicit time integration ---------------------------
# Ramp the upper grip speed linearly from zero, then hold it constant. Allow lateral slip and leave both sides free.
drive = model.amplitude(amplitudes.Amplitude(
    name="grip_travel",
    value=lambda t: speed * (t*t/(2*rise) if t < rise else t - rise/2),
    derivatives=(lambda t: speed * min(t/rise, 1.0),), serializable=False,
))
support = model.constraint(constraints.time_dependent_component_dirichlet(
    u, component=1, on=grip, amplitude=drive, explicit_rates="velocity_control",
))
# Use lumped mass and central differences. As in PSCOH, estimate a fixed step from nodal spacing and wave speed.
wave_speed = np.sqrt(young / (2 * (1 - nu) * rho))
dt = 0.4 * fracture.minimum_cell_nodal_spacing(grid) / wave_speed
step = model.step(target=u, mass=mass, residual=residual, dt=dt, steps=limit,
                  save_every=frame_stride, history_every=history_stride, progress=False)

# 05  Histories, probes and stopping criteria -----------------------------
# Flag a segment at its right endpoint when any Gauss point reaches peak opening. Even isolated hits can stop the run.
# For speed, use only the uninterrupted chain of flagged segments starting at the notch.
front = fracture.SegmentArrival(face.stations[face.start:], threshold=opening)
stop_x = fine_end - (fine_end - notch) / fine_edges
grip_y = results.dynamic_residual_history("grip_y", on=grip, component=1, initial=0., unit="N/m")
corner = results.probe_history("right_corner", field="U", at=(width, 0.), component=1, unit="m")
tip = results.probe_history("above_initial_tip", field="U", at=(notch, 0.001), component=1, unit="m")


def observe(step, time, *, corner_y, grip_force):
    """At each accepted step, divide the top internal force by the initial width. Tension is positive; exclude inertia."""
    if step.completed_steps:
        front.update(residual.samples_for(face), step=step.completed_steps)
    travel = drive(time)
    return dict(
        strain=np.log1p((travel - corner_y) / height),
        traction=grip_force / width,
        connected=front.connected, farthest=front.farthest, travel=travel,
    )


history = results.history_group(
    observe, sources=dict(corner_y=corner, grip_force=grip_y),
    units=dict(strain="1", traction="Pa", connected="m", farthest="m", travel="m"),
)


def stop(info):
    """Stop if traction turns negative or the farthest hit reaches stop_x. Otherwise run to the step limit."""
    return history.current["traction"] < 0 or history.current["farthest"] >= stop_x

# 06  Field output --------------------------------------------------------
# U and V are nodal fields. Cell stress Pij is first Piola-Kirchhoff: i is spatial, j refers to the reference axes.
# Reflect for display only. Coordinates already include 1x displacement. P12 and P21 change sign under reflection.
def display(info):
    return view.motion_fields(step.state, *display_fields, nodes=nodes,
                              unit_system=model.unit_system, first_piola=bulk.first_piola,
                              stress_unit="MPa")


output = None
if save_fields:
    view = results.ReflectedP1View(X, cells, axis=1)
    output = results.UnifiedXDMFTimeSeries(
        run.artifact("fields.xdmf"), deformation_scale=1., compression=1,
    ).frames(display)

# Optional midpoint samples for PSCOH export only. They do not affect display, stopping or speed.
snapshots = []


def sample_interface(info):
    if info.index:
        gap, stress = face.sample(nodes.dof_values(step.state.u))
        snapshots.append((info.index, gap / opening, stress))


# 07  Applicability of the reference results ------------------------------
# Check the actual mesh, mass, restraints and full load history. Output frequency does not change the physics.
# Keep the original fingerprints. A modified model can still run, but the original reference values no longer apply.
frozen = {
    "sub3": "sha256:755ad17cb169cfa54128846654a98a219493320e0fc1f887dd0930f1a0c1426f",
    "sup2": "sha256:5f70a2031b7c8cc4fbd094b51afa03727b1d4df06d6c33c05e1f7fac0162e9d4",
}
reference = verification.ReferenceScope.for_prescribed_motion(
    model=model, step=step, nodes=nodes, mass=mass, support=support,
    source=f"Needleman PSCOH {case}: .ld, .sav, Gauss arrivals (checks/pscoh_events.json)",
    domain="Original deck, mesh and 0.5 m/s grip.",
    expected_fingerprint=frozen[case],
    inputs=dict(geometry=[width, height, notch], normal=list(normal), threshold=front.threshold,
                stop_x=stop_x, grip=[speed, rise]),
    arrays=dict(X=X, cells=cells, seam=face.input_nodes),
)

# 08  Solve and record results --------------------------------------------
result = step.solve_result(
    output=output, history=(*history, tip), stop_when=stop,
    on_frame=sample_interface if export_columns else None,
)
reference.attach_to(result)

# Measure onset and final front speed independently at accepted steps, regardless of the output interval.
path = front.connected_history([0., *result.metadata["accepted_times"]], unit="m")
onset = int(front.first_step[0])                         # -1 means the first segment has not reached peak opening.
if onset >= 0:
    result.add_quantity("onset_step", onset, unit="1")
    result.add_quantity("onset_time", float(path.abscissa[onset]), unit="s")

# Fit the last part of the connected path. Report no speed if it is too short. The reference window stays at 1 mm.
fit = fracture.fit_front_speed(
    connected=path, start_position=front.connected - window_mm * 1.e-3, end_position=front.connected,
    sampling="events", advance_tolerance=1.e-9, position_tolerance=1.e-12,
)
result.metadata["front_speed_fit"] = fit
if fit["speed"] is not None:
    result.add_quantity("front_speed", fit["speed"], unit="m/s")

sheet_mass = mass.translational_mass()  # Upper half, per unit thickness
peak_stress = history.maximum["traction"]
for name, value, unit in (
    ("sheet_mass", sheet_mass, "kg/m"), ("top_stress", peak_stress, "Pa"),
    ("increments", step.completed_steps, "1"), ("duration", step.completed_steps * dt, "s"),
    ("connected_x", front.connected, "m"), ("farthest_x", front.farthest, "m"),
):
    result.add_quantity(name, float(value), unit=unit)

# 09  Independent reference checks ----------------------------------------
# PSCOH .ld gives peak traction and the final step. Reconstruct front positions, crossings and speed from Fortran Gauss-point records.
# Match step numbers exactly. Use absolute errors for length, traction and speed. Tolerances test code agreement, not experimental accuracy.
if case == "sub3":
    load_Pa, first_step, last_step = 89252.4781, 2490, 7004
    connected_m, farthest_m, velocity_m_s = 0.033, 0.033, 20.518952932250
    events = [6924, 6938, 6951, 6964, 6977, 6991, 7004]
else:
    load_Pa, first_step, last_step = 65670.7781, 2569, 4548
    connected_m, farthest_m, velocity_m_s = 0.01745454545454545, 0.045, 30.162141968949
    events = [4491, 4496, 4502, 4507, 4513, 4518, 4523, 4528, 4534, 4539, 4544, 4548]

# Only the speed and event checks depend on the measurement protocol. Changing the window invalidates both comparisons.
required = dict(start_position=connected_m - 0.001, end_position=connected_m,
                position_unit="m", time_unit="s", history="connected", sampling="events",
                method="least_squares_measured_position_over_time", minimum_samples=3,
                advance_tolerance=1.e-9, position_tolerance=1.e-12)
measurement = fracture.front_speed_protocol(fit, required=required)
check = reference.compare
result.add_verification(verification.report(
    verification.VerificationClaim.compare(
        name="mass_balance", observable="sheet_mass", actual=sheet_mass, expected=rho * width * height,
        relative_tolerance=1e-11, reference="Undeformed upper half mass per thickness.",
    ),
    check(name="peak_load", observable="top_stress", actual=peak_stress,
          expected=load_Pa, absolute_tolerance=0.005),
    check(name="softening_onset", observable="onset_step", actual=onset, expected=first_step),
    check(name="termination", observable="increments", actual=step.completed_steps, expected=last_step),
    check(name="connected_tip", observable="connected_x", actual=front.connected,
          expected=connected_m, absolute_tolerance=1.e-12),
    check(name="farthest_hit", observable="farthest_x", actual=front.farthest,
          expected=farthest_m, absolute_tolerance=1.e-12),
    check(name="advance_events", observable="front_speed_fit.indices", actual=fit["indices"],
          expected=events, **measurement),
    check(name="propagation_speed", observable="front_speed", actual=fit["speed"],
          expected=velocity_m_s, absolute_tolerance=1.e-6, **measurement),
))

# Optional PSCOH column export. The solve and all eight checks run independently of this conversion.
if export_columns:
    from pscoh_ref import export_reference

    export_reference(run, result, case=case, step=step, face=face, front=front,
                     snapshots=snapshots, mesh=(X, cells), nodes=nodes)
run.publish(result)
