"""Contact2Djeufaible: frictionless compression of a plane-stress square against a fixed floor.

Deck scales: length L, stress P, penalty P/L, floor force per depth P L.
The 5-division support is flat and rigid. Use its
analytical plane, offset by JEU, over the complete footprint. A unilateral
surface penalty approximates the hard constraint. This checks the response,
not Cast3M's weak IMPO MAIL FAIB pairing on nonmatching meshes.
"""

import os

import numpy as np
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
# Design: one roller; positive JEU raises the floor.
guide_x = "left"  # left or right
width, height = 10.0, 10.0  # L
n = 7
nx, ny = n, n  # Q1 cells along each axis
young, nu = 1000.0, 0.3
bottom, floor, jeu = 1.0, 0.9998, 1.0e-4
size = np.array((width, height))
lower = np.array((-width / 2, bottom))
upper = lower + size
cells = (nx, ny)
contact_y = floor + jeu
clearance = bottom - floor - jeu
# AF_PRESS_SCALE changes the stroke, not the nominal comparison below.
travel = 0.0002 * float(os.getenv("AF_PRESS_SCALE", "1"))
if not (min(size) > 0 and min(cells) > 0 and clearance >= 0):
    raise ValueError("Use positive dimensions and resolution, with no initial penetration.")
penalty = float(os.getenv("AF_K_RATIO", "1e5")) * young / height
if not 0 < travel < 0.02 * height or not 0 < penalty < np.inf:
    raise ValueError("Require small positive travel and a finite positive penalty.")

# Bilinear elements in plane stress with unit thickness.
study = studies.static_solid(dimension=2, assumption="plane_stress", nonlinear=True)
x, y = (np.linspace(a, b, count + 1) for a, b, count in zip(lower, upper, cells, strict=True))
domain = mesh.mapped_grid(axes=(x, y), cell_type="quadrilateral")
model = models.create(study=study, mesh=domain, name="Contact2Djeufaible")
u = model.field(fields.displacement(domain, degree=1))
elastic = model.material(constitutive.isotropic_elastic(young=young, poisson=nu, density=1.0))
if guide_x not in ("left", "right"):
    raise ValueError("Select left or right for the x roller.")
datum = np.array((x[0 if guide_x == "left" else -1], bottom))
side_x = mesh.face(domain, axis="x", value=datum[0], name=guide_x, tag=1)
top = mesh.face(domain, axis="y", value=y[-1], name="top", tag=3)
base = mesh.face(domain, axis="y", value=y[0], name="base", tag=4)
model.fix(u, on=side_x, component="x", name="guide_x")
model.prescribe(u, -travel, on=top, component="y", name="crosshead")

# Normal only: sliding and separation remain possible.
plane = boundary_models.rigid_plane(point=(0.0, contact_y), normal=(0.0, 1.0))
# Enforce the mean gap on each straight edge, not pointwise contact.
model.rigid_obstacle_contact(
    on=base, surface=plane, penalty=penalty, gap_sampling="edge_average", name="floor"
)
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
# Penetration monitors the lowest node, not the edge average used for contact.
minimum = (X[:, -1] + U[:, -1]).min()
reaction = results.contact_resultant(result, name="floor")[-1]
S = constitutive.elasticity.stress(u, elastic, study=study)
positions, sigma = results.sample_quadrature(S, degree=2, flat=True)

# The hard-contact solution follows the section and material, but the deck
# stroke and free travel stay fixed: a wrong load or gap must fail.
free_travel, deck_travel = 1.0e-4, 0.0002
deck_bottom = floor + 0.0002  # nominal base measured from the floor, before contact
strain = (deck_travel - free_travel) / height
Uref = nu * strain * (X - datum)
Uref[:, 1] = -free_travel - strain * (X[:, 1] - deck_bottom)
target = -young * strain
ref_stress = np.zeros((2, 2))
ref_stress[-1, -1] = target
err_u = abs(U - Uref).max() / abs(Uref).max()
err_s = abs(sigma - ref_stress).max() / abs(target)
err0 = max(err_u, err_s)
limit = 1.0e-3

# A signed gap must not compensate an error in the fields or force.
target_force = young * strain * width
guard = max(
    err_u + err_s + abs(minimum - floor - jeu) / deck_travel, abs(reaction / target_force - 1.0)
)
result.add_scientific_inputs(
    dimensions=(width, height), cells_per_axis=cells, lower_corner=lower.tolist(),
    young=young, poisson=nu, guide_x=guide_x,
    bottom=bottom, floor=floor, offset=jeu, travel=travel, penalty=penalty,
    contact="plane stress, unit thickness, edge-average gap",
)
result.add_quantities({
    "press_travel": travel, "effective_gap": clearance, "normal_reaction": reaction,
    "penetration": max(0., contact_y - minimum), "min_height": minimum, "penalty": penalty,
    "mean_normal_stress": sigma[:, -1, -1].mean(), "err_u": err_u, "err_s": err_s, "err0": err0, "guard": guard,
}, units={
    "press_travel": "L", "effective_gap": "L", "normal_reaction": "P L",
    "penetration": "L", "min_height": "L", "penalty": "P/L", "mean_normal_stress": "P",
    "err_u": "1", "err_s": "1", "err0": "1", "guard": "1",
})
result.metadata["scope"] = "Q1 bulk, analytical rigid plane plus JEU, unilateral penalty; no discrete weak IMPO MAIL coupling."
result.check_quantity("err0", name="deck_error", expected=0., absolute_tolerance=limit,
                      reference="Contact2Djeufaible.dgibi: max(ERR1,ERR2)",)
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
strains = compression * np.array((nu, -1.))
U_penalty = (X - datum) * strains
U_penalty[:, -1] += compression * height - travel
errors = abs(U - U_penalty).max(axis=0)
tolerances = size * (1.e-12 + 1.e-7 * abs(strains))  # absolute floor even at nu = 0
for axis, error, tol in zip("xy", errors, tolerances, strict=True):
    key = f"max_error_u{axis}"
    result.add_quantity(key, error, unit="L")
    result.check_quantity(key, expected=0., absolute_tolerance=tol,
                          reference="Uniform compression with finite normal penalty")

result.add_table("nodal_displacement", run.artifact("nodes.csv"), np.c_[X, U, Uref],
                 columns="x,y,ux,uy,ux_ref,uy_ref", required=True)
values = results.stress_components(sigma, "XX", "YY", "XY")
result.add_table("integration_stress", run.artifact("gauss.csv"),
                 np.c_[positions, values],
                 columns="x,y,sxx,syy,sxy", required=True)
run.publish(result)
