"""Contact3Djeu: frictionless compression of a cube against a fixed floor.

Consistent deck units. The 5 x 5-division support is flat and rigid. Use its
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
    verification,
)

run = project.current_run()
dim = 3
side, n = 10.0, 7
young, nu = 1000.0, 0.3
bottom, floor, jeu = 0.101, 0.0, 0.001
deck_travel = 0.101
travel = deck_travel * float(os.getenv("AF_PRESS_SCALE", "1"))
if not np.isfinite(travel) or not 0.0 < travel < 0.02 * side:
    raise ValueError("Use a finite positive travel compatible with small strain.")

# 343 CUB8 bricks, X and Y rollers on the minimum-coordinate faces.
study = studies.static_solid(dimension=dim, nonlinear=True)
axes = (
    np.linspace(-5.0, 5.0, n + 1),
    np.linspace(0.0, 10.0, n + 1),
    np.linspace(bottom, bottom + side, n + 1),
)
domain = mesh.mapped_grid(axes=axes, cell_type="hexahedron")
model = models.create(study=study, mesh=domain, name="Contact3Djeu")
u = model.field(fields.displacement(domain, degree=1))
elastic = constitutive.elasticity.isotropic_elastic(young=young, poisson=nu, density=1.0)
model.material(elastic)  # density unused in this static problem
left = mesh.face(domain, axis=0, value=-5.0, name="left", tag=1)
model.prescribe(u, 0.0, on=left, component=0, name="guide_x")
front = mesh.face(domain, axis=1, value=0.0, name="front", tag=2)
model.prescribe(u, 0.0, on=front, component=1, name="guide_y")
top = mesh.face(domain, axis=dim - 1, value=bottom + side, name="top", tag=3)
base = mesh.face(domain, axis=dim - 1, value=bottom, name="base", tag=4)
model.prescribe(u, -travel, on=top, component=dim - 1, name="crosshead")

# Only the upper face is driven. The lower face can separate from the tool.
plane = boundary_models.rigid_plane(point=(0.0, 0.0, floor + jeu), normal=(0.0, 0.0, 1.0))
# Default K/(E/H) = 10^5, estimated compliance error < 1e-5.
penalty = float(os.getenv("AF_K_RATIO", "1e5")) * young / side
if not np.isfinite(penalty) or penalty <= 0:
    raise ValueError("A finite, positive normal penalty is required.")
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
reaction = float(results.contact_resultant(result, name="floor")[-1])
X = u.space.tabulate_dof_coordinates()[:, :dim]
U = u.value.x.array.reshape(-1, dim)
if not (len(X) == len(U) == (n + 1) ** dim):
    raise ValueError("Unexpected contact grid or displacement count.")
minimum = float(np.min(X[:, -1] + U[:, -1]))

# Unsmeared stresses at all tensor-product Gauss points in the undeformed mesh.
S = constitutive.elasticity.stress(u, elastic, study=study)
# Only for output: push the nominal second Piola stress to the current configuration.
F = ufl.Identity(dim) + ufl.grad(u.value)
stress = F * S * F.T / ufl.det(F)
Xg, Sg = results.sample_quadrature(stress, degree=2)
_, reference_stress = results.sample_quadrature(S, degree=2)
positions, sigma = Xg.reshape(-1, dim), Sg.reshape(-1, dim, dim)

# Original analytical target remains fixed under off-deck perturbations.
free_travel = 0.1
strain = (deck_travel - free_travel) / side
Uref = nu * strain * (X - X.min(axis=0))
# The deck always subtracts 0.1 (also in the JEU version with z_min=0.101).
Uref[:, 2] = -free_travel - strain * (X[:, 2] - 0.1)
# Under uniaxial stress Fzz=1-strain, Fxx=Fyy=1+nu*strain.
target = -young * strain * (1.0 - strain) / (1.0 + nu * strain) ** 2
ref_stress = np.zeros((dim, dim))
ref_stress[-1, -1] = target
err_u = float(abs(U - Uref).max() / abs(Uref).max())
err_s = float(abs(sigma - ref_stress).max() / abs(target))
# Keep the signed Cast3M check; do not allow a negative gap term to mask
# a large error. Check the effective floor, fields and force independently.
signed = floor - minimum
raw_err0 = signed + err_u + err_s
result.add_quantity("raw_err0", raw_err0)
# The original gate is one-sided; expose the positive part for abs-tolerance.
err0 = max(0.0, raw_err0)
limit = 1.0e-4
penetration = max(0.0, floor + jeu - minimum)
target_force = young * strain * side ** (dim - 1)
guard = max(
    err_u + err_s + abs(minimum - floor - jeu) / deck_travel, abs(reaction / target_force - 1.0)
)
for name, value in dict(
    press_travel=travel,
    effective_gap=bottom - floor - jeu,
    normal_reaction=reaction,
    penetration=penetration,
    min_height=minimum,
    penalty=penalty,
    mean_normal_stress=sigma[:, -1, -1].mean(),
    err_u=err_u,
    err_s=err_s,
    err0=err0,
    guard=guard,
).items():
    result.add_quantity(name, float(value))
result.metadata["scope"] = (
    "Q1 bulk, analytical rigid plane plus JEU, unilateral penalty; no discrete strong IMPO MAIL coupling."
)
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="deck_error",
            observable="err0",
            actual=err0,
            expected=0.0,
            absolute_tolerance=limit,
            reference="Contact3Djeu.dgibi: max(0,ERR1+ERR2+ERR3); signed ERR1 recorded in raw_err0",
        ),
        verification.VerificationClaim.compare(
            name="field_and_force",
            observable="guard",
            actual=guard,
            expected=0.0,
            absolute_tolerance=limit,
            reference="Non-cancelling fields, effective floor and normal reaction at nominal travel",
        ),
    )
)

# The same correspondence is used for the exported fields and error norms.
path = run.artifact("nodes.csv")
np.savetxt(
    path,
    np.c_[X, U, Uref],
    delimiter=",",
    comments="",
    header="x,y,z,ux,uy,uz,ux_ref,uy_ref,uz_ref",
)
result.add_artifact("nodal_displacement", path, required=True)
path = run.artifact("gauss.csv")
principal = np.linalg.eigvalsh(sigma)
tresca = principal[:, 2] - principal[:, 0]
np.savetxt(
    path,
    np.c_[
        positions,
        sigma[:, 0, 0],
        sigma[:, 1, 1],
        sigma[:, 2, 2],
        sigma[:, 0, 1],
        sigma[:, 0, 2],
        sigma[:, 1, 2],
        tresca,
        reference_stress[..., 2, 2].ravel(),
    ],
    delimiter=",",
    comments="",
    header="x,y,z,sxx,syy,szz,sxy,sxz,syz,tresca,raw_Szz",
)
result.add_artifact("integration_stress", path, required=True)
run.publish(result)
