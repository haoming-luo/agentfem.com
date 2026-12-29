"""Unit cube in monotone tension. N, mm, MPa. Fixed crack normal along z."""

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
)
from agentfem.constitutive import FixedPlaneTension

run = project.current_run()
E, nu, ft = 40000.0, 0.2, 4.0
# BETON default: limiting crack strain = 3 ft/E (sources/beton.eso:289–293).
law = FixedPlaneTension(
    young=E,
    poisson=nu,
    strength=ft,
    normal=(0.0, 0.0, 1.0),
    failure_strain=3 * ft / E,
    stress_unit="MPa",
)
B3 = (1.0, 1.0, 1.0)  # mm; opposite corner of the reference brick
domain = mesh.cuboid((0.0, 0.0, 0.0), B3, (1, 1, 1), cell_type="hexahedron")
model = models.create(
    mesh=domain,
    study=studies.static_solid(dimension=3, nonlinear=True),
    units=units.n_mm_mpa(),
)
u = model.field(fields.displacement(domain))
model.material(law)
for i, axis in enumerate("xyz"):
    model.fix(u, on=mesh.face(domain, axis=axis, value=0.0, tag=i + 1), component=i)
# The top moves +0.0001 then +0.0002 mm. The first station reaches
# ft/E; the second tests the descending tensile branch.
model.fix(u, on=mesh.face(domain, axis="z", value=B3[2], tag=4), component=2, value=2.0e-4)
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
corner = results.probe(nodes.field, at=B3)
result.add_quantity("szz_B3", float(corner[2, 2]), unit="MPa")
result.add_quantity("szz_step1", float(result.histories["gp.S"].values[0, 2, 2]), unit="MPa")
result.add_quantity("crack_strain", float(result.histories["gp.OPENING_STRAIN"].latest), unit="1")
for key, expected, tol, ref in (
    ("szz_B3", 2.0, 1.0e-6, "beton.dgibi:129-151, top corner B3"),
    ("szz_step1", 4.0, 1.0e-6, "Additional guard: first station must reach LTR1"),
    ("crack_strain", 1.5e-4, 1.0e-10, "Additional guard: imposed strain minus elastic part"),
):
    result.check_quantity(
        key,
        expected=expected,
        absolute_tolerance=tol,
        reference=ref,
    )
run.publish(result)
