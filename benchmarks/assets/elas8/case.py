"""NAFEMS LE1 / elas8. Same continuum, curved Q9 instead of Cast3M QUA8. Single rank."""

import os

import numpy as np
from agentfem import (
    constitutive,
    fields,
    mesh,
    models,
    project,
    results,
    studies,
    units,
    verification,
)
from mpi4py import MPI

run = project.current_run()
refine = int(os.environ.get("LE1_REFINE", "1"))
nr, nt = 4 * refine, 6 * refine
E, nu, pressure = 210.0e9, 0.30, -10.0e6


# Elliptical boundaries and the intervening control ellipse, in metres.
def ellipse(rt):
    r, theta = rt
    a = np.interp(r, [0.0, 0.5, 1.0], [2.0, 2.417, 3.25])
    b = np.interp(r, [0.0, 0.5, 1.0], [1.0, 1.583, 2.75])
    return np.array([a * np.cos(theta), b * np.sin(theta)])


domain = mesh.mapped_grid(
    axes=(np.linspace(0.0, 1.0, 2 * nr + 1), np.linspace(0.0, np.pi / 2, 2 * nt + 1)),
    mapping=ellipse,
    geometry_degree=2,
    cell_type="quadrilateral",
    comm=MPI.COMM_SELF,
)
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=2))
elastic = model.material(constitutive.isotropic_elastic(young=E, poisson=nu, density=1.0))
model.fix(u, on=mesh.face(domain, axis="x", value=0.0, tag=1), component=0)
model.fix(u, on=mesh.face(domain, axis="y", value=0.0, tag=2), component=1)
outer = mesh.boundary(
    domain, lambda x: np.isclose((x[0] / 3.25) ** 2 + (x[1] / 2.75) ** 2, 1.0), tag=3
)
model.pressure(pressure, on=outer)
result = model.step(target=u).solve_result(output=run.artifact("membrane.xdmf"), strict_output=True)

# D is the inner corner on the x-axis. B is the outer corner on the y-axis.
D, B = (2.0, 0.0), (0.0, 2.75)
stress = constitutive.stress(u.value, elastic, study=model.study)
syy = results.sample_cell_vertices(stress[1, 1], at=D) / 1.0e6
uy = results.sample_cell_vertices(u.value[1], at=B)
for key, value, unit in [("syy_D", syy, "MPa"), ("uy_B", uy, "m"), ("elements", nr * nt, "1")]:
    result.add_quantity(key, float(value), unit=unit)
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="Q9_continuum_target",
            observable="syy_D",
            actual=float(syy),
            expected=92.7,
            absolute_tolerance=0.927,
            reference="elas8.dgibi, LE1; different element and nodal stress recovery",
        )
    )
)
run.publish(result)
