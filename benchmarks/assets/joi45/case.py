"""JOI4: rotated orthotropic joint with eight trace nodes."""

import numpy as np
from agentfem import (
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

d = 3
# The square and first shear direction rotate together. The force stays in global axes.
angle = np.deg2rad(10.0)
A = 1.414213562 * np.array([np.cos(angle), np.sin(angle), 0.0])
B = np.array([-A[1], A[0], 0.0])
face = mesh.mapped_grid(
    axes=([0.0, 1.0], [0.0, 1.0]),
    mapping=lambda x: A[:, None] + (B - A)[:, None] * x[0] - (B + A)[:, None] * x[1],
    cell_type="quadrilateral",
)
model = models.create(study=studies.static_solid(dimension=3), mesh=face, units=units.si())
n = [0.0, 0.0, 1.0]
t = [np.cos(angle + np.pi / 4), np.sin(angle + np.pi / 4), 0.0]
law = interfaces.elastic_cohesive(
    normal_stiffness=4.2e20, tangential_stiffness=4.2e10, second_tangential_stiffness=4.2e8
)
force = np.array([57358.0, 81915.0, 0.0])  # N; rounded components near the 55° tangent
area = 2.0 * np.linalg.norm(A) ** 2  # m²
probe = A  # IA1
targets, tol = [("ux_IA1", 3.416e-7), ("uy_IA1", 4.875e-7), ("uz_IA1", 0.0)], 1.0e-3

# Independent displacement traces; the minus side is fixed, plus side loaded.
pair = model.field(fields.vector_unknown(face, dim=2 * d, name="Pair"))
joint = operators.elastic_joint(pair, law, normal=n, tangent=t)
fixed, loaded = joint.components("negative"), joint.components("positive")
model.fix(pair, location=mesh.everywhere(), components=fixed)
# Uniform traction on this affine square gives a quarter of the force at each corner.
F = joint.traction_load(force / area, side="positive")
nodal = results.nodal_loads(F)
np.testing.assert_allclose(nodal[:, fixed], 0.0, atol=1.0e-12)
np.testing.assert_allclose(nodal[:, loaded], np.tile(force / len(nodal), (len(nodal), 1)), atol=1.0e-10)
step = model.step(target=pair, K=joint.stiffness, F=F)
result = step.solve_result()
result.add_quantity("force_per_loaded_node", nodal[0, list(loaded)], unit="N")
observed = results.sample_points(pair, [probe])[0]
np.testing.assert_allclose(observed[list(fixed)], 0.0, atol=1.0e-15)
for component, (label, ref) in zip(loaded, targets, strict=True):
    value = observed[component]
    result.add_quantity(label, value, unit="m")
    result.check_quantity(
        label, expected=ref, absolute_tolerance=tol * abs(ref) if ref else 1.0e-14,
        reference="Cast3M rounded reference displacement at the specified loaded corner",
    )

support = results.reaction_resultant(step.problem)[list(fixed)]
result.add_quantity("pair_dofs", nodal.size, unit="1")
result.add_quantity("fixed_side_reaction", support, unit="N")
np.testing.assert_allclose(support, -force, atol=1.0e-6, rtol=1.0e-10)

# Export global vectors: Jump = Uplus - Uminus, not local shear components.
for name, expr in [
    ("Uminus", joint.trace("negative")),
    ("Uplus", joint.trace("positive")),
    ("Jump", joint.jump),
]:
    result.add_field(
        name, results.project(expr, domain=face, degree=1, family="Lagrange", name=name), unit="m"
    )
attach_result_field_output(
    result, run.artifact("pair.xdmf"), names=("Uminus", "Uplus", "Jump"), strict=True
)
run.publish(result)
