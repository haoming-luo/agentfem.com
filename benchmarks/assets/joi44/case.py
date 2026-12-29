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
face = mesh.mapped_grid(
    axes=(np.array([0.0, 2.0]), np.array([0.0, 2.0])),
    mapping=lambda x: np.vstack((x, 0.0 * x[0])),
    cell_type="quadrilateral",
)
n = np.array([0.0, 0.0, 1.0])
s1 = np.cross(n, [0.707, 0.707, 0.707])  # PERPENDICULAIRE
law = interfaces.elastic_cohesive(
    normal_stiffness=4.2e20, tangential_stiffness=4.2e10, second_tangential_stiffness=3.0e5
)
delta_T = 1000.0  # K, same change for both representations
opening_per_K = 2.5  # m/K, free relative motion along +z, not a bulk strain
temperatures = constitutive.QuadratureField.create(face, name="DT", degree=2)
temperatures.assign(np.full(temperatures.point_count, delta_T))
cells = results.cell_field_from_values(face, np.array([delta_T]), name="DT_cell")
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
        measure=ufl.dx(domain=face, metadata={"quadrature_degree": 2}),
    )
    fixed, loaded = joint.components("negative"), joint.components("positive")
    model.fix(pair, location=mesh.everywhere(), components=fixed)
    # Cast3M THET compares the *load* before equilibrium, not the relaxed stress.
    traction = temperatures.evaluate_owned(joint.thermal_traction(dt)).reshape(-1, 3)
    peak = float(np.abs(traction).max())
    np.testing.assert_allclose(traction[:, :2], 0.0, atol=1.0e-12)
    label = "THET_" + tag
    quantities[label], units_by_name[label] = peak, "Pa"
    # Fixed deck controls: 2500 m free opening and ±4.2e24 N over 4 m².
    load = joint.thermal_load(dt)
    sides_load = results.nodal_loads(load).sum(axis=0)
    np.testing.assert_allclose(
        sides_load, [0.0, 0.0, -4.2e24, 0.0, 0.0, 4.2e24], rtol=1.0e-12, atol=1.0e-12
    )
    step = model.step(target=pair, K=joint.stiffness, F=load)
    result = step.solve_result()
    _, sides = results.nodal_values(pair)
    normal_opening = sides[:, loaded[2]]
    np.testing.assert_allclose(sides[:, fixed], 0.0, atol=1.0e-9)
    np.testing.assert_allclose(normal_opening, 2500.0, rtol=1.0e-10)
    for key, value, unit in (
        ("opening", normal_opening.mean(), "m"),
        ("equivalent_force", sides_load[loaded[2]], "N"),
        ("opposite_force", sides_load[fixed[2]], "N"),
        ("residual_ratio", np.max(abs(normal_opening / 2500.0 - 1.0)), "1"),
    ):
        quantities[f"{key}_{tag}"], units_by_name[f"{key}_{tag}"] = value, unit

result.add_quantities(quantities, units=units_by_name)
for tag in ("model", "mesh"):
    result.check_quantity("THET_" + tag, expected=1.05e24, absolute_tolerance=1.05e20,
                          reference="joi44.dgibi: MAXI SI ABS")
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
