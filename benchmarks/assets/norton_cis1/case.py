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
width, height = 1.0, 1.0  # m; x along the traction, y through the layer
E, nu = 2.1e11, 0.3
S = 7.0e7  # Pa; signed upper-face shear, positive toward +x
A, n, m = 1.0e-45, 5.0, 1.2  # A in Pa^(-n) s^(-m)
reference_stress = 1.0e8  # Pa, normalization of the rate law
split_loads = os.getenv("SPLIT_LOADS", "1")
time_rule = os.getenv("TIME_RULE", "integrated")
if split_loads not in ("0", "1") or not (width > 0 and height > 0 and 0 < abs(S) < np.inf):
    raise ValueError("Use SPLIT_LOADS=0 or 1, positive dimensions and nonzero finite shear.")
domain = mesh.rectangle((0.0, 0.0), (width, height), (1, 1), cell_type="quadrilateral")
model = models.create(
    study=studies.creep_solid(dimension=2, assumption="plane_strain"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
# d(equivalent creep strain)/dt = m*A*sigma_eq^n*t^(m-1).
metal = model.material(
    constitutive.isotropic_power_law(
        young=E,
        poisson=nu,
        density=1.0,
        coefficient=m * A * (reference_stress**n),
        reference_stress=reference_stress,
        stress_exponent=n,
        time_exponent=m - 1,
        time_integration=time_rule,
    )
)
model.fix(u, location=mesh.everywhere(), component="y")
lower = mesh.face(domain, axis="y", value=0.0, tag=1)
upper = mesh.face(domain, axis="y", value=height, tag=2)
model.fix(u, on=lower, component="x")
# At the restrained edge the balancing traction changes the support
# reaction, not the displacement or the stress measured by this test.
if split_loads == "1":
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
duration = float(times[-1])
grid = np.concatenate(
    [np.linspace(start, end, sub + 1)[1:] for start, end in zip(np.r_[0.0, times[:-1]], times, strict=True)]
)
step = model.step(
    target=u,
    material=metal,
    duration=duration,
    progress=False,
    amplitude=amplitudes.tabular([0.0, times[0], duration], [0.0, 1.0, 1.0]),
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
    # Bottom Ux=0. The extreme nodal travel in the load direction is on
    # the moving edge. Restore its sign and divide by the layer height.
    _, displacement = results.nodal_values(u)
    direction = np.sign(S)
    total = direction * (direction * displacement[:, 0]).max() / height
    exact = direction * np.sqrt(3.0) * A * (np.sqrt(3.0) * abs(S)) ** n * t**m
    internal = E / (2 * (1 + nu)) * (total - exact)
    check_creep = direction * gp > 0.1 * direction * total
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
# Force per unit depth: the stress history alone cannot distinguish these
# loadings. The support supplies the missing lower traction when unsplit.
support = results.reaction_resultant(step, on=lower, component=0)
result.add_quantity("lower_reaction_x", support, unit="N/m", kind="diagnostic")
expected_support = 0.0 if split_loads == "1" else -S * width
result.add_quantity("expected_lower_reaction_x", expected_support, unit="N/m", kind="diagnostic")
result.add_scientific_inputs(
    dimensions_m=(width, height), shear_Pa=S, balanced_faces=split_loads == "1",
    time_rule=time_rule, subdivisions=sub,
)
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
# Use the applied force scale even when the exact support reaction is zero.
result.check_quantity(
    "lower_reaction_x", name="force_balance", expected=expected_support,
    absolute_tolerance=1.e-5 + 1.e-9 * abs(S * width),
    reference="Horizontal equilibrium per unit depth: support + upper + lower = 0",
)
result.add_table(
    "history",
    run.artifact("history.csv"),
    history,
    columns="t,gamma_p,tau,gamma_total,exact_p,tau_check,gap_p_gated,gap_tau",
)
run.publish(result)
