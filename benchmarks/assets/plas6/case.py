"""Rectangular strip under prescribed end rotation. SI; moments per unit width."""

import os

import numpy as np
from agentfem import (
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
    verification,
)

run = project.current_run()
L, H = 0.0125, 0.1
r = int(os.getenv("REFINE", "1"))
if r < 1:
    raise ValueError("REFINE must be positive.")
nx, ny = 4 * r, 32 * r
domain = mesh.rectangle((0.0, -H / 2), (L, H / 2), (nx, ny), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress", nonlinear=True),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
metal = model.material(
    constitutive.J2LinearIsotropicHardening(
        young=210.0e9, poisson=0.3, yield_stress=483.0e6, hardening_modulus=0.0
    )
)
# Symmetry at x=0 and one vertical pin. At x=L impose only
# ux(y,f)=f*theta_max*y (positive clockwise); the end is free in y.
left = mesh.face(domain, axis="x", value=0.0, tag=1, name="symmetry")
model.fix(u, on=left, component=0)
model.fix(u, location=lambda x: np.isclose(x[0], 0.0) & np.isclose(x[1], 0.0), component=1)
# f is the non-dimensional fraction of the final rotation, NOT time.
outer_travel = 1.0e-3  # m at y=H/2
theta_max = outer_travel / (H / 2)  # rad
factors = [0.02875, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 1.0]
y = np.linspace(-H / 2, H / 2, ny + 1)
end_points = np.column_stack((np.full_like(y, L), y))
# Q4 interpolation reproduces this linear edge profile exactly.
for i, point in enumerate(end_points):
    model.fix(
        u,
        location=lambda x, p=point: np.isclose(x[0], p[0]) & np.isclose(x[1], p[1]),
        component=0,
        value=theta_max * point[1],
        name=f"right_{i}",
    )
step = model.step(
    target=u,
    material=metal,
    incrementation=steps.at(*factors),
    progress=False,
    quadrature_degree=2,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-9,
        absolute_tolerance=1.0e-6,
        maximum_iterations=50,
        line_search="backtracking",
    ),
)
history = []
for factor in factors:
    step.solve(until=factor)
    xyz = step.state.stress.owned_physical_points.reshape(-1, 2)
    stress = step.state.stress.values.reshape(-1, 3, 3)
    X, Y = xyz.T
    # Unit virtual rotation: ux=x*y/L, uy=0. Integrate both normal and shear work.
    M = H * np.mean(stress[:, 0, 0] * Y + stress[:, 0, 1] * X) / 1000.0
    # Acceptance: CHAN CHPO station profile on the rotating end. First
    # extrapolate each Q4 separately, then average incident nodal traces.
    # The virtual-work moment M above is retained as an independent control.
    recovered = results.extrapolate_element_nodes(step.state.stress)
    sigma_xx = recovered.nodal_average(component=(0, 0))
    edge_stress = results.sample_points(sigma_xx, end_points).reshape(-1)
    edge_moment = np.trapezoid(edge_stress * y, y) / 1000.0  # kN*m/m
    history.append([factor, M, edge_moment, np.max(abs(stress[:, 2, 2])) / 1.0e6])
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
result.add_quantity(
    "clockwise_end_rotations", (theta_max * np.asarray(factors)).tolist(), unit="rad"
)
target = np.array([805.0, 1074.0, 1174.0, 1193.0, 1199.0, 1204.0, 1205.0, 1206.0, 1207.5])
checks = []
for i, (row, ref) in enumerate(zip(history, target, strict=True), 1):
    name = f"M_{i}"
    obs = float(row[2])
    result.add_quantity(name, obs, unit="kN")
    checks.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=obs,
            expected=float(ref),
            absolute_tolerance=float(ref) * 0.005,
            reference="Original strip per unit width",
        )
    )
result.add_verification(verification.report(*checks))
path = run.artifact("path.csv")
np.savetxt(
    path, history, delimiter=",", header="factor,M_work_kN,M_edge_kN,max_abs_szz_MPa", comments=""
)
result.add_artifact("path", path)
run.publish(result)
