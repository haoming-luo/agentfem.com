"""plas10: isostatic compression of a single HEX8. Consistent N-mm-MPa convention."""

import numpy as np
from agentfem import constitutive as c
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

# Three planes of symmetry; the opposite three move by the same amount.
# val is the signed travel of each moving face in mm per unit load parameter.
size, end, count, val = (1.0, 1.0, 1.0), 200.0, 20, -2.664328e-5
# Reference labels sxx_200 and evp_200 are defined for this unit cube only.
if size != (1.0, 1.0, 1.0) or end != 200.0 or val >= 0.0:
    raise ValueError("Use a unit cube, compressive displacement and final load parameter 200.")
law = c.ModifiedCamClay(
    void_ratio=2.0,
    preconsolidation_pressure=5.0,
    cohesion=0.5,
    critical_state_slope=1.2,
    compression_index=0.1,
    swelling_index=0.01,
    shear_modulus=416.666667,
    stress_unit="MPa",
)
# Every nodal component is imposed on this single brick. This verifies the
# volumetric path, not free-DOF equilibrium, unloading or structural shear.
check_strain = np.array([[-0.004, 0.0003, 0.0], [0.0003, -0.004, 0.0], [0.0, 0.0, -0.004]])
# Check the local tangent independently, away from yield transitions.
point = c.SmallStrainMaterialPointInput.initial(
    law,
    strain_new=check_strain,
    time_increment=1.0,
)
tangent = c.check_small_strain_material_tangent(law, point, relative_step=1.0e-9)
if not tangent.accepted:
    raise ValueError(tangent.summary())

run = project.current_run()
domain = mesh.cuboid((0.0, 0.0, 0.0), size, (1, 1, 1), cell_type="hexahedron")
model = models.create(
    mesh=domain, study=studies.static_solid(dimension=3, nonlinear=True), units=units.n_mm_mpa()
)
u = model.field(fields.displacement(domain, degree=1))
model.material(law)
for j, axis in enumerate("xyz"):
    face = mesh.face(domain, axis=axis, value=0.0, tag=j + 1)
    model.fix(u, on=face, component=j, value=0.0)
    moving = mesh.face(domain, axis=axis, value=size[j], tag=j + 4)
    model.fix(u, on=moving, component=j, value=end * val)

# The original pseudo-time parameterizes the ramp; no rate dependence.
step = model.step(
    target=u,
    duration=end,
    time_unit="1",
    incrementation=steps.fixed(count),
    quadrature_degree=2,
    material_points=(results.material_point("gp", cell=0),),
    solver_options=solvers.newton(
        relative_tolerance=1.0e-10,
        absolute_tolerance=1.0e-11,
        maximum_iterations=25,
        line_search="basic",
    ),
    progress=False,
)
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
stress = result.histories["gp.S"]
time, s = stress.abscissa, stress.values
e = result.histories["gp.E"].values
np.testing.assert_allclose(time, np.arange(1, count + 1) * end / count, atol=1.0e-12, rtol=0.0)
result.add_quantity("tangent_relative_error", float(tangent.relative_error), unit="1")
evp = result.histories["gp.TRAP"].values.ravel()
np.testing.assert_allclose(e, val * time[:, None, None] * np.eye(3), atol=1.0e-13)
np.testing.assert_allclose(s, s[:, :1, :1] * np.eye(3), atol=1.0e-10)

# Independent analytical endpoint from plas10.dgibi:133-155.
# With tension positive, eps_v=3*t*val. The initial shifted pressure is
# c exp[-(1+e0) eps_v/kappa]; yield starts at p0+c near t=100.
e0, c0, p0 = law.void_ratio, law.cohesion, law.preconsolidation_pressure
lam, kappa = law.compression_index, law.swelling_index
yield_time = -kappa * np.log((p0 + c0) / c0) / ((1 + e0) * 3 * val)
np.testing.assert_allclose(
    yield_time,
    100.0,
    rtol=1.0e-6,
    err_msg="The original rounded reference requires yield at station 100; check val and material.",
)
# Keep the original rounded reference station: 300 = 3*(200-100),
# the post-yield volumetric increment per unit prescribed displacement.
after_yield = 3 * (end - 100.0) * val
ref_stress = c0 - (c0 + p0) * np.exp(-after_yield * (1 + e0) / lam)
ref_trace = after_yield * (lam - kappa) / lam
for key, actual, target, unit in [
    ("sxx_200", s[-1, 0, 0], ref_stress, "MPa"),
    ("evp_200", evp[-1], ref_trace, "1"),
]:
    result.add_quantity(key, float(actual), unit=unit)
    result.check_quantity(
        key,
        expected=float(target),
        relative_tolerance=1.0e-6,
        reference="plas10.dgibi:133-155",
    )
result.add_table(
    "history",
    run.artifact("history.csv"),
    np.column_stack((time, np.trace(e, axis1=1, axis2=2), s[:, 0, 0], evp)),
    columns="t,volume_strain,sxx_MPa,plastic_volume_strain",
)
run.publish(result)
