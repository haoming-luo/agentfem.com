"""vibr2: five curved QUA8 cells, axisymmetric sector and 39 homogeneous constraints."""

import numpy as np
import ufl
from agentfem import (
    constitutive,
    dynamics,
    elements,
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
from mpi4py import MPI

run = project.current_run()
a = np.deg2rad(5.0)
s, c = np.sin(a), np.cos(a)
radii = np.linspace(1.8, 6.0, 11)


# Rotate the actual D23 (x,-x*sin(a)), rather than the ideal polar sector.
def sector(xy):
    x, t = xy
    return np.array([x * (np.cos(t) + s * np.sin(t)), x * (np.sin(t) - s * np.cos(t))])


grid = mesh.mapped_grid(
    axes=(radii, [0.0, a, 2 * a]),
    mapping=sector,
    geometry_degree=2,
    cell_type="quadrilateral",
    comm=MPI.COMM_SELF,
)
study = studies.modal_solid(dimension=2, assumption="axisymmetric")
model = models.create(mesh=grid, study=study, units=units.si())
u = model.field(fields.displacement(grid, element=elements.quad8_displacement_element()))
mat = constitutive.isotropic_elastic(young=2.0e11, poisson=0.3, density=8000.0)
model.material(mat)
K = operators.stiffness_operator(u, mat, study=study, measure=ufl.dx(degree=4))
r = ufl.SpatialCoordinate(grid)[0]
M = operators.mass_operator(u, density=8000.0 * 2 * np.pi * r, measure=ufl.dx(degree=4))
step = model.step(target=u, K=K, M=M, modes=5)


# Homogeneous direction constraints: no normal movement on the two faces;
# match the radial displacement across faces and on the midside arc at vertices.
def radial_projection(radius, angle, direction):
    point = sector((radius, angle))
    return dynamics.nodal_projection(u, point, direction)


relations = []
for i, radius in enumerate(radii):
    lower = radial_projection(radius, 0.0, (c, -s))
    upper = radial_projection(radius, 2 * a, (c, s))
    relations.extend(
        [
            radial_projection(radius, 0.0, (-s, -c)),
            radial_projection(radius, 2 * a, (-s, c)),
            upper - lower,
        ]
    )
    if i % 2 == 0:
        relations.append(upper - radial_projection(radius, a, (1.0, 0.0)))
C = np.asarray(relations)
if not (C.shape == (39, 56)):
    raise ValueError("Unexpected constraint layout.")

# Independent check: all six modes in the full low-frequency band, no target shifts.
survey = model.step(target=u, K=K, M=M, modes=6)
blind = dynamics.search_modes(survey, method="interval", frequencies_hz=(0.0, 3000.0), relations=C)
# VIBR PROC explicitly takes these five reference frequencies as search shifts.
# Keep PROC as the reported measurement; the unshifted search above must
# reproduce the same five lowest frequencies before comparing to the deck.
refs = [369.91, 838.03, 1451.2, 2117.0, 2795.8]
basis = dynamics.search_modes(step, method="proximity", frequencies_hz=refs, relations=C)
# The sixth resonance is in the band but was not requested by the five PROC shifts.
np.testing.assert_allclose(blind.frequencies[: len(refs)], basis.frequencies, rtol=1.0e-8, atol=0.0)
violation = float(np.max(np.abs(C @ basis.modes)))
if not (violation < 1.0e-11 and max(basis.residual_norms) < 1.0e-7):
    raise ValueError("Mode constraints or eigenpair residual failed.")
result = results.SimulationResult("sphere_vibr2")
result.add_quantity("max_constraint_error", violation)
result.add_quantity("projected_residual", basis.residual_norms.tolist())
result.add_quantity("blind_frequencies", blind.frequencies.tolist(), unit="Hz")
result.add_quantity(
    "proc_minus_blind", (basis.frequencies - blind.frequencies[: len(refs)]).tolist(), unit="Hz"
)
checks = []
for i, (actual, target) in enumerate(zip(basis.frequencies, refs), 1):
    name = "f" + str(i)
    result.add_quantity(name, float(actual), unit="Hz")
    checks.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=float(actual),
            expected=target,
            absolute_tolerance=0.02 * target,
            reference="vibr2.dgibi",
        )
    )
result.add_verification(verification.report(*checks))
path = run.artifact("modes.csv")
xy = u.space.tabulate_dof_coordinates()[:, :2]
np.savetxt(
    path,
    np.column_stack((xy, basis.modes.reshape(len(xy), -1))),
    header="r,z," + ",".join([f"{v}{i}" for v in ("ur", "uz") for i in range(1, 6)]),
    delimiter=",",
    comments="",
)
result.add_artifact("modes", path)
run.publish(result)
