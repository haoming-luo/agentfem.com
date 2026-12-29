"""plas9: one HEX8 with two materials in parallel, imposed tension. N-mm-MPa."""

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

size, end, count = (1.5, 1.5, 1.0), 4.0, 40
travel_per_unit = 1.5e-4  # mm along +X per unit load parameter
E, a, b, K, H, E2 = 40000.0, 0.441, 1.02, 2.0, -10000.0, 0.002
law = c.AssociatedDruckerPrager(
    young=E,
    poisson=0.21,
    pressure_slope=a,
    mises_factor=b,
    intercept=K,
    hardening=H,
    parallel_young=E2,
    parallel_poisson=0.0,
    stress_unit="MPa",
)
check_strain = np.diag([0.0001, -0.00002, -0.00002])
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
model.fix(
    u,
    on=mesh.face(domain, axis="x", value=size[0], tag=4),
    component=0,
    value=end * travel_per_unit,
)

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
# Extract constituent 1 only, as in REDU ... MO1. Compare every step to the
# independent *uniaxial* curve. The FE solver did not prescribe lateral strains.
# A curve plotted against measured strain also fits a stationary specimen.
# Check the imposed tension independently at every station before using it.
eps = e[:, 0, 0]
if not (travel_per_unit > 0.0 and end > 0.0):
    raise ValueError("The tension benchmark needs a positive travel.")
np.testing.assert_allclose(
    eps, time * travel_per_unit / size[0], rtol=0.0, atol=1.0e-12,
    err_msg="Axial strain does not follow the prescribed displacement ramp.",
)
sigma = s[:, 0, 0] - E2 * eps
mu = np.sqrt(2 * a * a + b * b) / (a + b)
exact = np.where(
    eps < K / ((a + b) * E), E * eps, np.maximum(0.0, (K + H * mu * eps) / (a + b + H * mu / E))
)
normalized = np.abs(sigma - exact) / K
gap = float(normalized.max())
result.add_quantity("curve_gap", gap, unit="1")
result.add_quantity("final_time", float(time[-1]), unit="1")
result.add_quantity("maximum_lateral_stress", float(np.max(np.abs(s[:, 1:, 1:]))), unit="MPa")
result.add_quantity("softened_sxx", float(sigma[-1]), unit="MPa")
result.check_quantity(
    "curve_gap",
    expected=0.0,
    absolute_tolerance=5.0e-5,
    reference="plas9.dgibi:115-157, all 40 increments",
)
result.add_table(
    "history",
    run.artifact("history.csv"),
    np.column_stack((time, eps, e[:, 1, 1], e[:, 2, 2], s[:, 0, 0], sigma, exact, normalized)),
    columns="t,exx,eyy,ezz,sxx_total_MPa,sxx_dp_MPa,sxx_ref_MPa,error_over_K",
)
run.publish(result)
