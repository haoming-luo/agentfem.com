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
    verification,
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
temperatures = constitutive.QuadratureField.create(face, name="DT", degree=2)
temperatures.assign(np.full(temperatures.point_count, 1000.0))
cells = results.cell_field_from_values(face, np.array([1000.0]), name="DT_cell")
checks, quantities = [], []
for tag, dt in [("model", temperatures.function), ("mesh", cells)]:
    model = models.create(study=studies.static_solid(dimension=3), mesh=face, units=units.si())
    pair = model.field(fields.vector_unknown(face, dim=6, name="Pair"))
    model.fix(pair, location=lambda x: np.ones(x.shape[1], dtype=bool), components=(0, 1, 2))
    joint = operators.elastic_joint(
        pair,
        law,
        normal=n,
        tangent=s1,
        normal_expansion=2.5,
        measure=ufl.dx(domain=face, metadata={"quadrature_degree": 2}),
    )
    # Cast3M THET compares the *load* before equilibrium, not the relaxed stress.
    traction = temperatures.evaluate_owned(joint.thermal_traction(dt)).reshape(-1, 3)
    peak = float(np.abs(traction).max())
    np.testing.assert_allclose(traction[:, :2], 0.0, atol=1.0e-12)
    label = "THET_" + tag
    quantities.append((label, peak, "Pa"))
    checks.append(
        verification.VerificationClaim.compare(
            name=label,
            observable=label,
            actual=peak,
            expected=1.05e24,
            absolute_tolerance=1.05e20,
            reference="joi44.dgibi: MAXI SI ABS",
        )
    )
    # Additional independent equilibrium check beyond the original THET test.
    load = joint.thermal_load(dt)
    sides_load = results.nodal_loads(load).sum(axis=0)
    np.testing.assert_allclose(
        sides_load, [0.0, 0.0, -4.2e24, 0.0, 0.0, 4.2e24], rtol=1.0e-12, atol=1.0e-12
    )
    step = model.step(target=pair, K=joint.stiffness, F=load)
    result = step.solve_result()
    sides = pair.value.x.array.reshape(-1, 6)
    np.testing.assert_allclose(sides[:, :3], 0.0, atol=1.0e-9)
    np.testing.assert_allclose(sides[:, 5], 2500.0, rtol=1.0e-10)
    quantities.append(("opening_" + tag, float(sides[:, 5].mean()), "m"))
    quantities.append(("equivalent_force_" + tag, float(sides_load[5]), "N"))
    quantities.append(("opposite_force_" + tag, float(sides_load[2]), "N"))
    quantities.append(
        ("residual_ratio_" + tag, float(np.max(abs(sides[:, 5] / 2500.0 - 1.0))), "1")
    )
for name, value, unit in quantities:
    result.add_quantity(name, value, unit=unit)
result.add_verification(verification.report(*checks))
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
