"""JOI4 thermal tractions from model/quadrature and mesh/cell temperature data."""

import numpy as np
import ufl
from agentfem import (
    constitutive,
    fields,
    interfaces,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
)
from agentfem.results.output import attach_result_field_output

run = project.current_run()
# One bilinear facet in the xy plane. The negative side is fixed in all
# directions; the positive side can follow the free opening along +z.
length, width = 2.0, 2.0  # m
kn, kt1, kt2 = 4.2e20, 4.2e10, 3.0e5  # Pa/m
delta_T = 1000.0  # K, same change for both representations
opening_per_K = 2.5  # m/K, free relative motion along +z, not a bulk strain
quadrature_degree = 2
if not (length > 0 and width > 0):
    raise ValueError("Joint dimensions must be positive.")
face = mesh.mapped_grid(
    axes=(np.array([0.0, length]), np.array([0.0, width])),
    mapping=lambda x: np.vstack((x, 0.0 * x[0])),
    cell_type="quadrilateral",
)
n = np.array([0.0, 0.0, 1.0])
s1 = np.cross(n, [0.707, 0.707, 0.707])  # PERPENDICULAIRE
law = interfaces.elastic_cohesive(
    normal_stiffness=kn, tangential_stiffness=kt1, second_tangential_stiffness=kt2
)
temperatures = constitutive.QuadratureField.create(face, name="DT", degree=quadrature_degree)
temperatures.assign(np.full(temperatures.point_count, delta_T))
cells = results.cell_field_from_values(face, np.array([delta_T]), name="DT_cell")
# Force = kn * free opening * area. Changing the aspect ratio at constant
# area preserves all three controls. Cooling flips the force, not its peak norm.
deck_opening, deck_force = 2500.0, 4.2e24  # m, N over 4 m²
quantities, units_by_name = {}, {}
for tag, dt in [("model", temperatures.function), ("mesh", cells)]:
    model = models.create(study=studies.static_solid(dimension=3), mesh=face, units=units.si())
    pair = model.field(fields.vector_unknown(face, dim=6, name="Pair"))
    joint = operators.elastic_joint(
        pair,
        law,
        normal=n,
        tangent=s1,
        normal_expansion=opening_per_K,
        measure=ufl.dx(domain=face, metadata={"quadrature_degree": quadrature_degree}),
    )
    fixed, loaded = joint.components("negative"), joint.components("positive")
    model.fix(pair, location=mesh.everywhere(), components=fixed)
    # Cast3M THET compares the *load* before equilibrium, not the relaxed stress.
    traction = temperatures.evaluate_owned(joint.thermal_traction(dt)).reshape(-1, 3)
    peak = float(np.abs(traction).max())
    np.testing.assert_allclose(traction[:, :2], 0.0, atol=1.0e-12)
    label = "THET_" + tag
    quantities[label], units_by_name[label] = peak, "Pa"
    load = joint.thermal_load(dt)
    sides_load = results.nodal_loads(load).sum(axis=0)
    step = model.step(target=pair, K=joint.stiffness, F=load)
    result = step.solve_result()
    _, sides = results.nodal_values(pair)
    normal_opening = sides[:, loaded[2]]
    np.testing.assert_allclose(sides[:, fixed], 0.0, atol=1.0e-9)
    for key, value, unit in (
        ("face_loads", sides_load.tolist(), "N"),
        ("nodal_opening", normal_opening.tolist(), "m"),
        ("opening", normal_opening.mean(), "m"),
        ("equivalent_force", sides_load[loaded[2]], "N"),
        ("opposite_force", sides_load[fixed[2]], "N"),
        ("residual_ratio", np.max(abs(normal_opening / deck_opening - 1.0)), "1"),
    ):
        quantities[f"{key}_{tag}"], units_by_name[f"{key}_{tag}"] = value, unit

result.add_quantities(quantities, units=units_by_name)
# A reversed temperature leaves MAXI SI ABS unchanged. Keep both solutions
# and check the signed loads and every opening against the original heating.
for tag in ("model", "mesh"):
    result.check_quantity("THET_" + tag, expected=1.05e24, absolute_tolerance=1.05e20,
                          reference="joi44.dgibi: MAXI SI ABS")
    result.check_quantity(
        "face_loads_" + tag,
        expected=[0.0, 0.0, -deck_force, 0.0, 0.0, deck_force],
        relative_tolerance=1.0e-12, absolute_tolerance=1.0e-12,
        reference="Signed thermal loads on the negative and positive faces, nominal heating",
    )
    result.check_quantity(
        "nodal_opening_" + tag, expected=deck_opening, relative_tolerance=1.0e-10,
        reference="Free joint opening at every positive-face node, nominal heating",
    )
# Both routes contribute scalars. Only the last (cell-temperature) solve supplies fields.
for name, expr in [
    ("Uminus", joint.trace("negative")),
    ("Uplus", joint.trace("positive")),
    ("Jump", joint.jump),
]:
    result.add_field(
        name, results.project(expr, domain=face, degree=1, family="Lagrange", name=name), unit="m"
    )
result.add_field(
    "THET",
    results.project(joint.thermal_traction(cells), domain=face, name="THET"),
    unit="Pa",
    location="cells",
)
attach_result_field_output(
    result, run.artifact("joint.xdmf"), names=("Uminus", "Uplus", "Jump", "THET"), strict=True
)
run.publish(result)
