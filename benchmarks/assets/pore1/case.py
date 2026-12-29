"""Pore1: INTERCLAY 1.1 variant 2, undrained excavation with no plastic dilation."""

import numpy as np
from agentfem import (
    constitutive,
    constraints,
    fields,
    loads,
    mesh,
    operators,
    problems,
    project,
    results,
    solvers,
    studies,
    verification,
)

run = project.current_run()
# Lengths in m, stresses in MPa. Initial total stresses balance the initial
# tractions exactly. The incremental problem needs only the pressure release.
inner, outer, height = 2.5, 25.0, 0.5
young, nu, M, biot = 200.13, 0.25, 7500.0, 1.0
s0, p0 = -5.0, 2.5
alpha, beta, k = 0.1270509, 0.57735027, 0.0
study = studies.static_solid(dimension=2, assumption="axisymmetric", nonlinear=True)
# Q9 displacement + Q4 pore pressure on quadrilaterals; not an eight-node serendipity displacement.
# Droit DINI .25 DFIN 2.5 (sources/decoup.eso); one axial layer.
cells = 23
ratio = np.exp(2.0 * np.arcsinh((2.5 - 0.25) / (2.0 * (outer - inner))))
radii = inner + (outer - inner) * np.expm1(np.arange(cells + 1) * np.log(ratio)) / np.expm1(
    cells * np.log(ratio)
)
# Start in logical index space to retain the archived rectangle connectivity.
body = mesh.rectangle((0.0, 0.0), (float(cells), height), (cells, 1))
body.geometry.x[:, 0] = radii[np.rint(body.geometry.x[:, 0]).astype(int)]
bore = mesh.face(body, axis="x", value=inner, name="bore")
ends = mesh.boundary(
    body, lambda x: np.isclose(x[1], 0.0) | np.isclose(x[1], height), name="ends", tag=2
)
state = fields.mixed_unknown(body, degrees={"U": 2, "dP": 1}, vectors=("U",))
fixed_z = constraints.dirichlet(state.space.sub(0), component=1, on=ends)

# A pressure drop is a negative increment of inward pressure.
release = loads.pressure(0.0, on=bore)
yield_surface = constitutive.IsochoricDruckerPrager(
    pressure_slope=alpha, mises_factor=beta, intercept=k
)
medium = operators.Biot(
    state,
    study=study,
    young=young,
    poisson=nu,
    coefficient=biot,
    biot_modulus=M,
    initial_mean_stress=s0,
    initial_pressure=p0,
    plasticity=yield_surface,
)
residual = medium.undrained(loads=release)
problem = problems.nonlinear(
    residual,
    state,
    constraints=[fixed_z],
    solver_options=solvers.newton(
        maximum_iterations=50,
        relative_tolerance=1.0e-10,
        absolute_tolerance=2.0e-10,
        line_search=None,
    ),
)

# Commit plastic strains only at the converged load levels.
# Inner pressure 5 → 1.5 MPa; fixed outer pressure, no drainage.
pressure_increments = -0.25 * np.arange(1, 15)
for delta_p in pressure_increments:
    release.pressure.value = delta_p
    with medium.increment():
        result = problem.solve_result()

# From Gauss stresses to Q2 element nodes, then average at shared nodes.
pascals_per_MPa = 1.0e6
stress = results.extrapolate_element_nodes(medium.total_stress(), degree=2)
for i, name in enumerate(("Srr", "Stt")):
    field = stress.nodal_average(component=(i, i), name=name)
    field.x.array[:] *= pascals_per_MPa  # recovered copy only
    result.add_field(name, field, unit="Pa", description="Recovered total nodal stress")
result.add_field("U", result.field("U"), unit="m")
result.add_field("dP", result.field("dP"), unit="MPa")
pressure = result.field("dP").copy()
pressure.name = "P"
pressure.x.array[:] = pascals_per_MPa * (p0 + pressure.x.array)
result.add_field("P", pressure, unit="Pa")
wall = [[inner, 0.0]]
conv = float(results.sample_points(result.field("U"), wall, component=0)[0])
stt = float(results.sample_points(result.field("Stt"), wall)[0])
result.add_quantity("conv", conv, unit="m")
result.add_quantity("stt", stt, unit="Pa")
result.add_verification(
    verification.report(
        *[
            verification.VerificationClaim.compare(
                name=name,
                observable=name,
                actual=value,
                expected=ref,
                absolute_tolerance=0.02 * abs(ref),
                reference="pore1.dgibi:138-148,165-170 (comment 2%; executable 5)",
            )
            for name, value, ref in (("conv", conv, -0.266), ("stt", stt, -3.47e6))
        ]
    )
)
# The output index counts accepted load increments, not seconds.
files = results.write_result_fields(
    result, run.artifact("cavity.xdmf"), time=float(len(pressure_increments))
)
result.add_artifact("xdmf", files.xdmf, required=True)
result.add_artifact("hdf5", files.hdf5, required=True)
result.metadata["field_output"] = files.summary()
run.publish(result)
