"""Two-dimensional plane strain with 3D material histories. Norton-Bailey engineering shear."""

import os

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
domain = mesh.rectangle((0.0, 0.0), (1.0, 1.0), (1, 1), cell_type="quadrilateral")
model = models.create(
    study=studies.creep_solid(dimension=2, assumption="plane_strain"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
E, nu, S = 2.1e11, 0.3, 7.0e7
A, n, m = 1.0e-45, 5.0, 1.2
# d(equivalent creep strain)/dt = m*A*sigma_eq^n*t^(m-1).
metal = model.material(
    constitutive.isotropic_power_law(
        young=E,
        poisson=nu,
        density=1.0,
        coefficient=m * A * (1.0e8**n),
        reference_stress=1.0e8,
        stress_exponent=n,
        time_exponent=m - 1,
        time_integration=os.getenv("TIME_RULE", "integrated"),
    )
)
model.fix(u, location=mesh.everywhere(), component="y")
lower = mesh.face(domain, axis="y", value=0.0, tag=1)
upper = mesh.face(domain, axis="y", value=1.0, tag=2)
model.fix(u, on=lower, component=0)
# At the restrained edge the balancing traction changes the support
# reaction, not the displacement or the stress measured by this test.
if os.getenv("SPLIT_LOADS", "1") == "1":
    model.traction((-S, 0.0), on=lower)
model.traction((S, 0.0), on=upper)
# The physical clock is in seconds. The load reaches S at the first sample,
# 0.0001 s; the deck's closed form assumes full shear from t=0.
times = np.r_[
    0.0001, 0.0002, 0.0003, np.arange(1, 11) * 0.02, np.arange(2, 6) * 0.2, np.arange(2, 21)
]
if not (len(times) == 36):
    raise ValueError("Unexpected number of accepted times.")
sub = int(os.getenv("CREEP_SUB", "1"))
if sub < 1:
    raise ValueError("CREEP_SUB must be positive.")
# Only the increment grid uses fractions of the duration; solve(until=...) uses seconds.
duration = 20.0
grid = np.concatenate(
    [np.linspace(start, end, sub + 1)[1:] for start, end in zip(np.r_[0.0, times[:-1]], times)]
)
step = model.step(
    target=u,
    material=metal,
    duration=duration,
    progress=False,
    amplitude=amplitudes.tabular([0.0, 1.0e-4, 1000.0], [0.0, 1.0, 1.0]),
    incrementation=steps.at(*(grid / duration)),
    solver_options=solvers.newton(
        relative_tolerance=1.0e-9, absolute_tolerance=1.0e-5, maximum_iterations=35
    ),
)
# Q1 uses degree-2 quadrature. Average the raw tensor over the cell
# before converting XY strain to engineering shear; stress stays in Pa.
history = []
active = 0
for t in times:
    step.solve(until=float(t))
    gp = 2 * step.state.creep_strain.values[:, 0, 1].mean()
    shear = step.state.stress.values[:, 0, 1].mean()
    # Unit height: the maximum horizontal travel is total engineering shear.
    _, displacement = results.nodal_values(u)
    total = displacement[:, 0].max()
    exact = np.sqrt(3.0) * A * (np.sqrt(3.0) * S) ** n * t**m
    internal = E / (2 * (1 + nu)) * (total - exact)
    check_creep = gp > 0.1 * total
    active += int(check_creep)
    history.append(
        (
            t,
            gp,
            shear,
            total,
            exact,
            internal,
            abs(1 - exact / gp) if check_creep else 0.0,
            abs(1 - internal / shear),
        )
    )
# A zero in the gated column can also mean "not sampled".
if not active:
    raise ValueError("No sample has creep shear above 10% of total engineering shear.")
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
result.add_quantity("subdivisions", sub, unit="1")
result.add_quantity("gamma_p_end", float(gp), unit="1")
result.add_quantity("sxy_end", float(shear), unit="Pa")
err = float(np.max(np.array(history)[:, 6:]))
result.add_quantity("max_history_error", err, unit="1")
result.check_quantity(
    "max_history_error",
    name="all_times",
    expected=0.0,
    absolute_tolerance=0.0025,
    reference="norton_cis1.dgibi: strain only after creep exceeds 10% of total; stress from total shear",
)
result.add_table(
    "history",
    run.artifact("history.csv"),
    history,
    columns="t,gamma_p,tau,gamma_total,exact_p,tau_check,gap_p_gated,gap_tau",
)
run.publish(result)
