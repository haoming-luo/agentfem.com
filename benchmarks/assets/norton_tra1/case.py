"""norton_tra1: force-controlled CUB8 with a time-hardening Norton law."""

import numpy as np
from agentfem import (
    amplitudes,
    constitutive,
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

run = project.current_run()

# One hexahedron. Use the actual 0.1 x 0.1 x 1 m specimen, not the heading.
b, L, F = 0.1, 1.0, 5.0e5
domain = mesh.cuboid((0.0, 0.0, 0.0), (b, b, L), (1, 1, 1), cell_type="hexahedron")
model = models.create(study=studies.creep_solid(dimension=3), mesh=domain, units=units.si())
u = model.field(fields.displacement(domain, degree=1))

# Cast3M AF1*sigma^AF2*t^AF3 in uniaxial creep. AgentFEM expects the rate
# in terms of a dimensionless stress ratio. Density is unused in this static test.
E, nu = 2.1e11, 0.3
A, n, m, s_ref = 1.0e-45, 5.0, 1.2, 2.1e8
metal = model.material(
    constitutive.isotropic_power_law(
        young=E,
        poisson=nu,
        density=1.0,
        coefficient=m * A * s_ref**n,
        reference_stress=s_ref,
        stress_exponent=n,
        time_exponent=m - 1.0,
        time_integration="integrated",
    )
)

for i, axis in enumerate(("x", "y", "z")):
    model.fix(u, on=mesh.face(domain, axis=axis, value=0.0, tag=i + 1), component=i)
top = mesh.face(domain, axis="z", value=L, tag=4)
sigma0 = F / b**2
model.traction((0.0, 0.0, sigma0), on=top)

# PROG ... PAS rounds the step count then spaces samples to include both limits.
times = np.r_[0.05, 0.1, 0.15, 0.2, np.linspace(0.3, 1.0, 5), np.linspace(1.2, 50.0, 50)]
# The traction reaches its plateau at 0.01 s, before the first solve at
# 0.05 s. The reference assumes full stress from t=0. Only steps.at uses
# fractions of the duration; the amplitude and solve(until=...) use seconds.
duration = 50.0
step = model.step(
    target=u,
    material=metal,
    duration=duration,
    quadrature_degree=2,
    progress=False,
    amplitude=amplitudes.tabular([0.0, 0.01, 1000.0], [0.0, 1.0, 1.0]),
    incrementation=steps.at(*(times / duration)),
    solver_options=solvers.newton(relative_tolerance=1.0e-10, absolute_tolerance=1.0e-7),
)
history = []
for t in times:
    step.solve(until=float(t))
    # Compare the first Gauss point with the law. The ranges below
    # span the whole cell; total strain comes from top corner travel.
    creep = step.state.creep_strain.owned_values[:, 2, 2]
    stress = step.state.stress.owned_values[:, 2, 2]
    total = results.probe(u, at=(0.0, 0.0, L))[2] / L

    # Original check, with the computed strain and stress in the denominators.
    ref = A * sigma0**n * t**m
    ref_stress = E * (total - ref)
    err_e = abs(1.0 - ref / creep[0]) if creep[0] > 0.1 * total else 0.0
    err_s = abs(1.0 - ref_stress / stress[0]) if stress[0] > 0.0 else 0.0
    history.append(
        (
            t,
            total,
            creep[0],
            stress[0],
            ref,
            ref_stress,
            err_e,
            err_s,
            np.ptp(creep),
            np.ptp(stress),
        )
    )

result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
time, et, ec, sz, ec_ref, sz_ref, e_err, s_err, _, _ = np.array(history).T
result.add_histories(
    time,
    {
        "ezz": et,
        "creep_ezz": ec,
        "stress_zz": sz,
        "creep_reference": ec_ref,
        "stress_reference": sz_ref,
        "creep_error_gated": e_err,
        "stress_error": s_err,
    },
    units={
        "ezz": "1",
        "creep_ezz": "1",
        "stress_zz": "Pa",
        "creep_reference": "1",
        "stress_reference": "Pa",
        "creep_error_gated": "1",
        "stress_error": "1",
    },
)
result.add_quantity("creep_ezz_end", float(ec[-1]), unit="1")
result.add_quantity("szz_end", float(sz[-1]), unit="Pa")
active = int(np.count_nonzero(ec > 0.1 * et))
result.add_quantity("creep_samples_checked", active, unit="1")
# A zero error is meaningless if the comparison was never active.
if not active or not np.all(sz > 0.0):
    raise ValueError("Expected positive axial stress and at least one active creep comparison.")
for name, values in (("max_creep_error", e_err), ("max_stress_error", s_err)):
    error = float(values.max())
    result.add_quantity(name, error, unit="1")
    result.check_quantity(
        name,
        expected=0.0,
        absolute_tolerance=0.0012,
        reference="norton_tra1.dgibi:152-188, each active comparison <= 0.12 percent",
    )
result.add_table(
    "history",
    run.artifact("history.csv"),
    history,
    columns="s,ezz,creep_ezz,szz_Pa,ec_ref,s_ref_Pa,ec_error_gated,s_error,ec_range,szz_range_Pa",
)
run.publish(result)
