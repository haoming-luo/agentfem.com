"""JOI2: two coincident linear traces, each with two nodes in 2D."""
import numpy as np
from agentfem import fields, interfaces, mesh, models, operators, project, results, studies, units, verification
from agentfem.results.output import attach_result_field_output

run = project.current_run()
from basix.ufl import element
import ufl

d = 2
face = mesh.from_arrays(cells=np.array([[0,1]]), coordinates=np.array([[0.,0.],[2.,0.]]),
                        coordinate_element=ufl.Mesh(element("Lagrange","interval",1,shape=(d,))))
model = models.create(study=studies.static_solid(dimension=2, assumption="plane_stress"),
                      mesh=face, units=units.si())
n, t = [0.,1.], [1.,0.]
law = interfaces.elastic_cohesive(normal_stiffness=4.2e10, tangential_stiffness=4.2e8)
force, area = np.array([0.,1.e5]), 2.
probe = [0.,0.]  # A1
targets, tol = [("ux_A1",0.),("uy_A1",1.190476e-6)], 1.e-4

# Independent displacement traces; the minus side is fixed, plus side loaded.
pair = model.field(fields.vector_unknown(face, dim=2*d, name="Pair"))
model.fix(pair, location=lambda x: np.ones(x.shape[1], dtype=bool), components=tuple(range(d)))
joint = operators.elastic_joint(pair, law, normal=n, tangent=t)
# On one affine segment or square the constant traction has the same
# consistent nodal vector as equal division of FORCE among the end nodes.
F = joint.traction_load(force/area, side="positive")
assembled = operators.assemble_vector(F)
try:
    nodal = assembled.array.copy().reshape(-1, 2*d)
finally:
    assembled.destroy()
np.testing.assert_allclose(nodal[:,:d], 0., atol=1.e-12)
np.testing.assert_allclose(nodal[:,d:], np.tile(force/len(nodal),(len(nodal),1)), atol=1.e-10)
step = model.step(target=pair, K=joint.stiffness, F=F)
result = step.solve_result()
result.add_quantity("force_per_loaded_node", nodal[0,d:], unit="N")
observed = results.sample_points(pair, [probe])[0]
np.testing.assert_allclose(observed[:d], 0., atol=1.e-15)
checks = []
for i, (label, ref) in enumerate(targets):
    value = float(observed[d+i])
    result.add_quantity(label, value, unit="m")
    checks.append(verification.VerificationClaim.compare(
        name=label, observable=label, actual=value, expected=ref,
        absolute_tolerance=tol*abs(ref) if ref else 1.e-14,
        reference="Cast3M rounded reference displacement at the specified loaded corner"))
result.add_quantity("pair_dofs", pair.value.x.array.size, unit="1")
rf = step.reaction_field().x.array.reshape(-1,2*d)
result.add_quantity("fixed_side_reaction", rf[:,:d].sum(axis=0), unit="N")
np.testing.assert_allclose(rf[:,:d].sum(axis=0), -force, atol=1.e-6, rtol=1.e-10)
result.add_verification(verification.report(*checks))
for name, expr in [("Uminus", joint.trace("negative")), ("Uplus", joint.trace("positive")), ("Jump",joint.jump)]:
    result.add_field(name, results.project(expr, domain=face, degree=1, family="Lagrange", name=name), unit="m")
attach_result_field_output(result, run.artifact("pair.xdmf"), names=("Uminus","Uplus","Jump"), strict=True)
run.publish(result)
