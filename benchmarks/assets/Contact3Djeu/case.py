"""Contact3Djeu: frictionless compression of a cube against a fixed floor.

Deck scales: length L, stress P, penalty P/L, floor resultant P L².
The 5 x 5-division support is flat and rigid. Use its
analytical plane, offset by JEU, over the complete footprint. A unilateral
surface penalty approximates the hard constraint. This checks the response,
not Cast3M's strong IMPO MAIL pairing on nonmatching meshes.
"""

import os

import numpy as np
import ufl
from agentfem import (
    boundary_models,
    constitutive,
    fields,
    mesh,
    models,
    project,
    results,
    solvers,
    steps,
    studies,
)

run = project.current_run()
# Design: one roller per lateral axis; positive JEU raises the floor.
guide_x, guide_y = "left", "front"  # left/right, front/back
width, depth, height = 10.0, 10.0, 10.0  # L
n = 7
nx, ny, nz = n, n, n  # Q1 cells along each axis
young, nu = 1000.0, 0.3
bottom, floor, jeu = 0.101, 0.0, 0.001
size = np.array((width, depth, height))
lower = np.array((-width / 2, 0., bottom))
upper = lower + size
cells = (nx, ny, nz)
contact_z = floor + jeu
clearance = bottom - floor - jeu
# AF_PRESS_SCALE changes the stroke, not the nominal comparison below.
travel = 0.101 * float(os.getenv("AF_PRESS_SCALE", "1"))
if not (min(size) > 0 and min(cells) > 0 and clearance >= 0):
    raise ValueError("Use positive dimensions and resolution, with no initial penetration.")
penalty = float(os.getenv("AF_K_RATIO", "1e5")) * young / height
if not 0 < travel < 0.02 * height or not 0 < penalty < np.inf:
    raise ValueError("Require small positive travel and a finite positive penalty.")

# Trilinear bricks; the faces opposite the guides can expand freely.
study = studies.static_solid(dimension=3, nonlinear=True)
x, y, z = (np.linspace(a, b, count + 1) for a, b, count in zip(lower, upper, cells, strict=True))
domain = mesh.mapped_grid(axes=(x, y, z), cell_type="hexahedron")
model = models.create(study=study, mesh=domain, name="Contact3Djeu")
u = model.field(fields.displacement(domain, degree=1))
elastic = model.material(constitutive.isotropic_elastic(young=young, poisson=nu, density=1.0))
if guide_x not in ("left", "right") or guide_y not in ("front", "back"):
    raise ValueError("Select left/right for the x roller and front/back for the y roller.")
datum = np.array((x[0 if guide_x == "left" else -1], y[0 if guide_y == "front" else -1], bottom))
side_x = mesh.face(domain, axis="x", value=datum[0], name=guide_x, tag=1)
side_y = mesh.face(domain, axis="y", value=datum[1], name=guide_y, tag=2)
top = mesh.face(domain, axis="z", value=z[-1], name="top", tag=3)
base = mesh.face(domain, axis="z", value=z[0], name="base", tag=4)
model.fix(u, on=side_x, component="x", name="guide_x")
model.fix(u, on=side_y, component="y", name="guide_y")
model.prescribe(u, -travel, on=top, component="z", name="crosshead")

# Normal only: sliding and separation remain possible.
plane = boundary_models.rigid_plane(point=(0.0, 0.0, contact_z), normal=(0.0, 0.0, 1.0))
model.rigid_obstacle_contact(on=base, surface=plane, penalty=penalty, name="floor")
step = model.step(
    target=u,
    incrementation=steps.fixed(1),
    progress=False,
    solver_options=solvers.newton(
        line_search=None, absolute_tolerance=1.0e-7, relative_tolerance=1.0e-10
    ),
)
result = step.solve_result(output=run.artifact("compression.xdmf"), strict_output=True)

# Read corresponding nodes and raw Gauss values. No projection or smoothing.
X, U = results.nodal_values(u)
if len(X) != np.prod(np.add(cells, 1)):
    raise ValueError("Expected a complete single-rank nodal field for the declared cell counts.")
minimum = (X[:, -1] + U[:, -1]).min()
reaction = results.contact_resultant(result, name="floor")[-1]
S = constitutive.elasticity.stress(u, elastic, study=study)
# Reporting convention only: interpret S as second Piola for the push-forward.
F = constitutive.hyperelasticity.deformation_gradient(u.value)
positions, stress = results.sample_quadrature(
    {"reported": F * S * F.T / ufl.det(F), "linear": S}, degree=2, flat=True,
)
sigma, original = stress["reported"], stress["linear"]

# The hard-contact solution follows the section and material, but the deck
# stroke and free travel stay fixed: a wrong load or gap must fail.
deck_bottom, free_travel, deck_travel = 0.1, 0.1, 0.101
strain = (deck_travel - free_travel) / height
Uref = nu * strain * (X - datum)
# The deck measures the original 0.1 from the unshifted floor, before JEU.
Uref[:, 2] = -free_travel - strain * (X[:, 2] - floor - deck_bottom)
target = -young * strain * (1.0 - strain) / (1.0 + nu * strain) ** 2
ref_stress = np.zeros((3, 3))
ref_stress[-1, -1] = target
err_u = abs(U - Uref).max() / abs(Uref).max()
err_s = abs(sigma - ref_stress).max() / abs(target)
# The deck adds the signed offset from the unshifted floor (negative at closure).
deck_offset = floor - minimum
raw_err0 = deck_offset + err_u + err_s
result.add_quantity("raw_err0", raw_err0)
err0 = max(0.0, raw_err0)
limit = 1.0e-4

# A signed gap must not compensate an error in the fields or force.
target_force = young * strain * (width * depth)
guard = max(
    err_u + err_s + abs(minimum - floor - jeu) / deck_travel, abs(reaction / target_force - 1.0)
)
result.add_scientific_inputs(
    dimensions=(width, depth, height), cells_per_axis=cells, lower_corner=lower.tolist(),
    young=young, poisson=nu, guide_x=guide_x, guide_y=guide_y,
    bottom=bottom, floor=floor, offset=jeu, travel=travel, penalty=penalty,
    contact="3D frictionless plane",
)
result.add_quantities({
    "press_travel": travel, "effective_gap": clearance, "normal_reaction": reaction,
    "penetration": max(0., contact_z - minimum), "min_height": minimum, "penalty": penalty,
    "mean_normal_stress": sigma[:, -1, -1].mean(), "err_u": err_u, "err_s": err_s, "err0": err0, "guard": guard,
}, units={
    "press_travel": "L", "effective_gap": "L", "normal_reaction": "P L^2",
    "penetration": "L", "min_height": "L", "penalty": "P/L", "mean_normal_stress": "P",
    "err_u": "1", "err_s": "1", "guard": "1",
})
result.metadata["scope"] = "Q1 bulk, analytical rigid plane plus JEU, unilateral penalty; no discrete strong IMPO MAIL coupling."
result.check_quantity("err0", name="deck_error", expected=0., absolute_tolerance=limit,
                      reference="Contact3Djeu.dgibi: max(0,ERR1+ERR2+ERR3); signed ERR1 recorded in raw_err0",)
result.check_quantity("guard", name="field_and_force", expected=0., absolute_tolerance=limit,
                      reference="Non-cancelling fields, effective floor and normal reaction at nominal travel")

# Area alone cannot distinguish interchanged axes. Check both design corners.
box_error = np.maximum(abs(X.min(axis=0) - lower), abs(X.max(axis=0) - upper)) / size
result.add_quantity("box_error", box_error, unit="1")
result.check_quantity("box_error", expected=0., absolute_tolerance=1.e-10,
                      reference="Each end coordinate relative to its design span")

# Block and penalty in series, at the applied stroke and actual design datum.
# Compare signed displacements; free travel must not hide lateral strain errors.
compression = max(travel - clearance, 0.) / (height + young / penalty)
strains = compression * np.array((nu, nu, -1.))
U_penalty = (X - datum) * strains
U_penalty[:, -1] += compression * height - travel
errors = abs(U - U_penalty).max(axis=0)
tolerances = size * (1.e-12 + 1.e-7 * abs(strains))  # absolute floor even at nu = 0
for axis, error, tol in zip("xyz", errors, tolerances, strict=True):
    key = f"max_error_u{axis}"
    result.add_quantity(key, error, unit="L")
    result.check_quantity(key, expected=0., absolute_tolerance=tol,
                          reference="Uniform compression with finite normal penalty")

result.add_table("nodal_displacement", run.artifact("nodes.csv"), np.c_[X, U, Uref],
                 columns="x,y,z,ux,uy,uz,ux_ref,uy_ref,uz_ref", required=True)
values = results.stress_components(sigma, "XX", "YY", "ZZ", "XY", "XZ", "YZ", "Tresca")
result.add_table("integration_stress", run.artifact("gauss.csv"),
                 np.c_[positions, values, original[:, 2, 2]],
                 columns="x,y,z,sxx,syy,szz,sxy,sxz,syz,tresca,raw_Szz", required=True)
run.publish(result)
