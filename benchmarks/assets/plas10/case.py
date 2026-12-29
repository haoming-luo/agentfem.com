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
# Equal travel gives hydrostatic strain only on a cube. Keep the deck's end station.
if not (size[0] == size[1] == size[2] > 0.0 and end == 200.0 and val < 0.0):
    raise ValueError("Use a cube, compressive displacement and final load parameter 200.")
strain_rate = val / size[0]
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
np.testing.assert_allclose(e, strain_rate * time[:, None, None] * np.eye(3), atol=1.0e-13)
np.testing.assert_allclose(s, s[:, :1, :1] * np.eye(3), atol=1.0e-10)

# Hydrostatic solution at each station for the material and travel actually used.
# Before yield, shifted pressure follows kappa. After yield it follows lambda.
e0, c0, p0 = law.void_ratio, law.cohesion, law.preconsolidation_pressure
lam, kappa = law.compression_index, law.swelling_index
yield_time = -kappa * np.log1p(p0 / c0) / ((1 + e0) * 3 * strain_rate)
elastic = 3 * strain_rate * np.minimum(time, yield_time)
post = 3 * strain_rate * np.maximum(time - yield_time, 0.0)
sxx = -c0 * np.expm1(-(1 + e0) * (elastic / kappa + post / lam))
plastic_volume = post * (lam - kappa) / lam
for key, actual, target, unit in [
    ("sxx_path", s[:, 0, 0], sxx, "MPa"),
    ("evp_path", evp, plastic_volume, "1"),
]:
    result.add_quantity(key, actual, unit=unit)
    result.check_quantity(
        key, expected=target, relative_tolerance=1.0e-9, absolute_tolerance=1.0e-13,
        reference="Isotropic compression, elastic and virgin compression branches",
    )

# Separately retain the original rounded station and BOTH endpoint tests.
# The reference cube travels -2.664328e-5 mm per load unit, even in a variant.
post_ref = 3 * (200.0 - 100.0) * -2.664328e-5
for key, actual, target, unit in [
    ("yield_station", yield_time, 100.0, "1"),
    ("sxx_200", s[-1, 0, 0], 0.5 - 5.5 * np.exp(-post_ref * 3.0 / 0.1), "MPa"),
    ("evp_200", evp[-1], post_ref * (0.1 - 0.01) / 0.1, "1"),
]:
    result.add_quantity(key, float(actual), unit=unit)
    result.check_quantity(
        key, expected=float(target), relative_tolerance=1.0e-6, reference="plas10.dgibi:133-155"
    )
result.add_table(
    "history",
    run.artifact("history.csv"),
    np.column_stack((time, np.trace(e, axis1=1, axis2=2), s[:, 0, 0], evp)),
    columns="t,volume_strain,sxx_MPa,plastic_volume_strain",
)
run.publish(result)
