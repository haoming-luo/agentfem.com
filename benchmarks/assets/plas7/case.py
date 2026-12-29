"""Plane-strain plastic bending via planar Q4, SI, moments per unit width."""

import os

import numpy as np
import ufl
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
nx, ny = 4, 32
domain = mesh.rectangle((0.0, -H / 2), (L, H / 2), (nx, ny), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_strain", nonlinear=True),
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
end = mesh.face(domain, axis="x", value=L, tag=2, name="rotating_edge")
model.fix(u, on=left, component=0)
model.fix(u, location=lambda x: np.isclose(x[0], 0.0) & np.isclose(x[1], 0.0), component=1)
# f is the non-dimensional fraction of the final rotation, NOT time.
outer_travel = 1.0e-3  # m at y=H/2
theta_max = outer_travel / (H / 2)  # rad
factors = [0.029435, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0]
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
sub = int(os.getenv("BEND_SUB", "1"))
if sub < 1:
    raise ValueError("BEND_SUB must be positive.")
grid = np.concatenate([np.linspace(a, b, sub + 1)[1:] for a, b in zip([0.0] + factors, factors)])
step = model.step(
    target=u,
    material=metal,
    incrementation=steps.at(*grid),
    progress=False,
    quadrature_degree=2,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-8,
        absolute_tolerance=1.0e-6,
        maximum_iterations=45,
        line_search="backtracking",
    ),
)
# Positive bending moments per unit width. A is the top corner; A2 is
# one element below A. Save both recovered nodal profiles at every station.
A, A2 = ny, ny - 1
scale = 1.0e4  # Cast3M reports M/(10^4 N)
moments = {"cell_mean": [], "extrapolated": []}
stress_MPa = {"cell_mean": [], "extrapolated": []}
history, profiles = [], []
for factor in factors:
    step.solve(until=factor)
    stress = step.state.stress

    # Original CHAN CHPO convention: extrapolate each element, average
    # adjacent traces at shared nodes, then use trapezoids along AB.
    local = results.extrapolate_element_nodes(stress)
    nodal_xx = local.nodal_average(component=(0, 0))
    ext = results.sample_points(nodal_xx, end_points).reshape(-1)

    # Control 1: use the last column of elements, assigning each its mean
    # Gauss stress before averaging the incident cells at each end node.
    xy = stress.owned_physical_points
    sxx = stress.owned_values[:, 0, 0].reshape(xy.shape[:2])
    edge_cells = np.flatnonzero(xy[:, :, 0].mean(axis=1) > L - L / nx)
    if not (len(edge_cells) == ny):
        raise ValueError("Unexpected loaded edge count.")
    by_height = edge_cells[np.argsort(xy[edge_cells, :, 1].mean(axis=1))]
    mean = sxx[by_height].mean(axis=1)
    cell = np.r_[mean[0], 0.5 * (mean[:-1] + mean[1:]), mean[-1]]
    profiles.extend(zip(np.full_like(y, factor), y, cell, ext))
    for method, trace in (("cell_mean", cell), ("extrapolated", ext)):
        moments[method].append(np.trapezoid(trace * y, y) / scale)
        stress_MPa[method].append(trace / 1.0e6)

    # Controls 2 and 3: raw Gauss layer and unsmoothed boundary traction.
    gauss_moment = H * np.mean(sxx[edge_cells] * xy[edge_cells, :, 1])
    sigma = ufl.as_matrix([[local.field[i, j] for j in range(2)] for i in range(2)])
    section = results.section_resultant(sigma, on=end, about=(L, 0.0))
    history.append(
        [
            factor,
            moments["cell_mean"][-1],
            moments["extrapolated"][-1],
            gauss_moment / scale,
            cell[A] / 1.0e6,
            cell[A2] / 1.0e6,
            ext[A] / 1.0e6,
            ext[A2] / 1.0e6,
            -float(section.moment) / scale,
        ]
    )

result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
result.add_quantity(
    "clockwise_end_rotations", (theta_max * np.asarray(factors)).tolist(), unit="rad"
)
# DGIBI CHAN CHPO extrapolates stresses before integration along AB.
# Report the unscaled moment per unit width (N*m/m); the script divides by 1e4.
official = "extrapolated"
for station, moment in enumerate(moments[official], 1):
    result.add_quantity(f"M_{station}", float(moment * scale), unit="N")
result.add_quantity("sxx_A", float(stress_MPa[official][0][A]), unit="MPa")
result.add_quantity("sxx_A2", float(stress_MPa[official][-1][A2]), unit="MPa")
ref = np.array([90.57, 135.2, 138.4, 139.0, 139.2, 139.3, 139.4, 543.4, 557.7])
checks = []
for method, traces in stress_MPa.items():
    # Seven moments, then A at station 1 and A2 at station 7. Both recovery
    # checks are retained; only the extrapolated trace supplies published M_i.
    obs = np.r_[moments[method], traces[0][A], traces[-1][A2]]
    err = float(np.max(abs(obs / ref - 1)))
    result.add_quantity(method, err, unit="1")
    checks.append(
        verification.VerificationClaim.compare(
            name=method,
            observable=method,
            actual=err,
            expected=0.0,
            absolute_tolerance=0.05,
            reference="plas7: 7 moments, A at step 1 and A2 at step 7",
        )
    )
result.add_verification(verification.report(*checks))
for name, values, header in [
    ("path", history, "t,M_cell,M_extrap,M_gauss,sA_cell,sA2_cell,sA_extrap,sA2_extrap,M_section"),
    ("profiles", profiles, "t,y_m,s_cell_Pa,s_extrap_Pa"),
]:
    path = run.artifact(name + ".csv")
    np.savetxt(path, values, delimiter=",", header=header, comments="")
    result.add_artifact(name, path)
run.publish(result)
