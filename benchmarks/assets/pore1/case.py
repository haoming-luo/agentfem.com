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
)

run = project.current_run()
# Lengths in m, stresses in MPa. Initial total stresses balance the initial
# tractions exactly. The incremental problem needs only the pressure release.
inner, outer, height = 2.5, 25.0, 0.5
cells = 23
inner_spacing, outer_spacing = 0.25, 2.5  # m, nominal end spacings
young, nu, M, biot = 200.13, 0.25, 7500.0, 1.0
s0, p0 = -5.0, 2.5  # initial total mean stress, initial pore pressure [MPa]
final_support, increments = 1.5, 14  # remaining bore pressure [MPa], equal load steps
if not (0 < inner < outer and height > 0 and 0 <= final_support < -s0 and increments > 0):
    raise ValueError("Use an annulus of positive height and reduce the initial bore pressure.")
alpha, beta, k = 0.1270509, 0.57735027, 0.0
study = studies.static_solid(dimension=2, assumption="axisymmetric", nonlinear=True)
# Q9 displacement + Q4 pore pressure on quadrilaterals; not an eight-node serendipity displacement.
# Droit DINI .25 DFIN 2.5 (sources/decoup.eso); one axial layer.
body = mesh.rectangle(
    (inner, 0.0), (outer, height), (cells, 1),
    end_spacing={"x": (inner_spacing, outer_spacing)},
)
bore = mesh.face(body, axis="x", value=inner, name="bore")
ends = mesh.boundary(body, mesh.plane("y", 0.0) | mesh.plane("y", height), name="ends", tag=2)
state = fields.mixed_unknown(body, degrees={"U": 2, "dP": 1}, vectors=("U",))
displacement = state.space.sub(0)  # U, the vector block; pore pressure is unconstrained.
fixed_z = constraints.dirichlet(displacement, component=1, on=ends)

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
# Initial bore support is -s0. The outer pressure stays fixed; no drainage.
pressure_increments = (final_support + s0) * np.arange(1, increments + 1) / increments
for delta_p in pressure_increments:
    release.pressure.value = delta_p
    with medium.increment():
        result = problem.solve_result()

# Biot stores plastic state at degree-4 quadrature. Recover the total
# stress there, extrapolate to Q2 element nodes, then average shared nodes.
pascals_per_MPa = 1.0e6
stress = results.extrapolate_element_nodes(medium.total_stress(), degree=2)
for i, name in enumerate(("Srr", "Stt")):
    recovered = stress.nodal_average(component=(i, i), name=name)
    field = fields.compute(pascals_per_MPa * fields.wrap(recovered), name=name)
    result.add_field(name, field.value, unit="Pa", description="Recovered total nodal stress")
result.add_field("U", result.field("U"), unit="m")
result.add_field("dP", result.field("dP"), unit="MPa")
increment = fields.wrap(result.field("dP"))
pressure = fields.compute(pascals_per_MPa * (p0 + increment), name="P")
result.add_field("P", pressure.value, unit="Pa")

wall = (inner, 0.0)
at_wall = results.sample_points({"U": result.field("U"), "Stt": result.field("Stt")}, [wall])
result.add_quantity("conv", float(at_wall["U"][0, 0]), unit="m")
result.add_quantity("stt", float(at_wall["Stt"][0]), unit="Pa")
# The references below belong to the original excavation, not a new load case.
for name, ref in (("conv", -0.266), ("stt", -3.47e6)):
    result.check_quantity(
        name,
        expected=ref,
        absolute_tolerance=0.02 * abs(ref),
        reference="pore1.dgibi:138-148,165-170 (comment 2%; executable 5)",
    )
# The output index counts accepted load increments, not seconds.
files = results.write_result_fields(
    result, run.artifact("cavity.xdmf"), time=float(len(pressure_increments))
)
result.add_artifact("xdmf", files.xdmf, required=True)
result.add_artifact("hdf5", files.hdf5, required=True)
result.metadata["field_output"] = files.summary()
run.publish(result)
