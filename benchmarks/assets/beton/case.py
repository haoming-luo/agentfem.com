"""Unit cube in monotone tension. N, mm, MPa. Fixed crack normal along z."""

import numpy as np
from agentfem import (
    fields,
    mesh,
    models,
    project,
    results,
    solvers,
    steps,
    studies,
    units,
    verification,
)
from agentfem.constitutive import FixedPlaneTension

run = project.current_run()
E, nu, ft = 40000.0, 0.2, 4.0
# BETON default: limiting crack strain = 3 ft/E (sources/beton.eso:289–293).
law = FixedPlaneTension(young=E, poisson=nu, strength=ft, normal=(0., 0., 1.),
                        failure_strain=3 * ft / E, stress_unit="MPa")
domain = mesh.cuboid(
    (0.0, 0.0, 0.0), (1.0, 1.0, 1.0), (1, 1, 1), cell_type="hexahedron"
)
model = models.create(
    mesh=domain,
    study=studies.static_solid(dimension=3, nonlinear=True),
    units=units.n_mm_mpa(),
)
u = model.field(fields.displacement(domain))
model.material(law)
for i, axis in enumerate("xyz"):
    model.fix(u, on=mesh.face(domain, axis=axis, value=0.0, tag=i + 1), component=i)
# Original displacement is 1e-4 times the load parameter, sampled at 1 and 2.
model.fix(
    u, on=mesh.face(domain, axis="z", value=1.0, tag=4), component=2, value=2.0e-4
)
step = model.step(
    target=u,
    duration=2.0,
    time_unit="1",
    incrementation=steps.fixed(2),
    material_points=(results.material_point("gp", cell=0),),
    quadrature_degree=2,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-10, absolute_tolerance=1.0e-11, line_search="basic"
    ),
    progress=False,
)
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
# Extrapolate Szz to B3 using the trilinear basis on the eight Gauss points.
nodes = results.extrapolate_element_nodes(result.fields["S"])
at_corner = np.all(np.isclose(nodes.owned_coordinates, (1., 1., 1.)), axis=-1)
corner = float(nodes.owned_values[at_corner][0, 2, 2])
result.add_quantity("szz_B3", corner, unit="MPa")
result.add_quantity(
    "szz_step1", float(result.histories["gp.S"].values[0, 2, 2]), unit="MPa"
)
result.add_quantity(
    "crack_strain", float(result.histories["gp.OPENING_STRAIN"].values[-1]), unit="1"
)
first = float(result.histories["gp.S"].values[0, 2, 2])
opening = float(result.histories["gp.OPENING_STRAIN"].values[-1])
checks = []
for key, x, expected, tol, ref in (
    ("szz_B3", corner, 2.0, 1.0e-6, "beton.dgibi:129-151, top corner B3"),
    (
        "szz_step1",
        first,
        4.0,
        1.0e-6,
        "Additional guard: first station must reach LTR1",
    ),
    (
        "crack_strain",
        opening,
        1.5e-4,
        1.0e-10,
        "Additional guard: imposed strain minus elastic part",
    ),
):
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=x,
            expected=expected,
            absolute_tolerance=tol,
            reference=ref,
        )
    )
result.add_verification(verification.report(*checks))
run.publish(result)
