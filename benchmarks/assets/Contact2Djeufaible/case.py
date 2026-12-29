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
side, n = 10.0, 7
young, nu = 1000.0, 0.3
bottom, floor, jeu = 1.0, 0.9998, 1.0e-4
deck_travel = 0.0002
# Only travel beyond the initial clearance compresses the block.
# AF_PRESS_SCALE multiplies the prescribed travel, not the pressure.
travel = deck_travel * float(os.getenv("AF_PRESS_SCALE", "1"))
penalty = float(os.getenv("AF_K_RATIO", "1e5")) * young / side
if not 0 < travel < 0.02 * side or not 0 < penalty < np.inf:
    raise ValueError("Require small positive travel and a finite positive penalty.")

# 49 bilinear elements, unit thickness; roller at the left.
study = studies.static_solid(dimension=2, assumption="plane_stress", nonlinear=True)
x = np.linspace(-side / 2, side / 2, n + 1)
y = np.linspace(bottom, bottom + side, n + 1)
domain = mesh.mapped_grid(axes=(x, y), cell_type="quadrilateral")
model = models.create(study=study, mesh=domain, name="Contact2Djeufaible")
u = model.field(fields.displacement(domain, degree=1))
elastic = model.material(constitutive.isotropic_elastic(young=young, poisson=nu, density=1.0))
left = mesh.face(domain, axis="x", value=x[0], name="left", tag=1)
top = mesh.face(domain, axis="y", value=bottom+side, name="top", tag=3)
base = mesh.face(domain, axis="y", value=bottom, name="base", tag=4)
model.fix(u, on=left, component="x", name="guide_x")
model.prescribe(u, -travel, on=top, component="y", name="crosshead")

# Positive JEU raises the plane; separation remains possible.
contact_y = floor + jeu
clearance = bottom - floor - jeu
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
if len(X) != (n + 1)**2:
    raise ValueError("This comparison requires the complete nodal field on one rank.")
# Penetration monitors the lowest node, not the edge average used for contact.
minimum = (X[:, -1] + U[:, -1]).min()
reaction = results.contact_resultant(result, name="floor")[-1]
S = constitutive.elasticity.stress(u, elastic, study=study)
positions, sigma = results.sample_quadrature(S, degree=2, flat=True)

# Independent nominal uniaxial solution (unchanged under altered loads).
deck_bottom, free_travel = 1.0, 1.0e-4
strain = (deck_travel - free_travel) / side
Uref = nu * strain * (X - X.min(axis=0))
Uref[:, 1] = -free_travel - strain * (X[:, 1] - deck_bottom)
target = -young * strain
ref_stress = np.zeros((2, 2))
ref_stress[-1, -1] = target
err_u = abs(U - Uref).max() / abs(Uref).max()
err_s = abs(sigma - ref_stress).max() / abs(target)
err0 = max(err_u, err_s)
limit = 1.0e-3

# A signed gap must not compensate an error in the fields or force.
target_force = young * strain * side
guard = max(
    err_u + err_s + abs(minimum - floor - jeu) / deck_travel, abs(reaction / target_force - 1.0)
)
result.add_quantities({
    "press_travel": travel, "effective_gap": clearance, "normal_reaction": reaction,
    "penetration": max(0., contact_y - minimum), "min_height": minimum, "penalty": penalty,
    "mean_normal_stress": sigma[:, -1, -1].mean(), "err_u": err_u, "err_s": err_s, "err0": err0, "guard": guard,
})
result.metadata["scope"] = "Q1 bulk, analytical rigid plane plus JEU, unilateral penalty; no discrete weak IMPO MAIL coupling."
result.check_quantity("err0", name="deck_error", expected=0., absolute_tolerance=limit,
                      reference="Contact2Djeufaible.dgibi: max(ERR1,ERR2)",)
result.check_quantity("guard", name="field_and_force", expected=0., absolute_tolerance=limit,
                      reference="Non-cancelling fields, effective floor and normal reaction at nominal travel")

result.add_table("nodal_displacement", run.artifact("nodes.csv"), np.c_[X, U, Uref],
                 columns="x,y,ux,uy,ux_ref,uy_ref", required=True)
values = results.stress_components(sigma, "XX", "YY", "XY")
result.add_table("integration_stress", run.artifact("gauss.csv"),
                 np.c_[positions, values],
                 columns="x,y,sxx,syy,sxy", required=True)
run.publish(result)
