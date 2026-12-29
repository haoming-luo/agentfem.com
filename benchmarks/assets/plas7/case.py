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
)

run = project.current_run()
L, H = 0.0125, 0.1  # m along x, full depth along y
nx, ny = 4, 32
E, nu, yield_stress = 210.0e9, 0.3, 483.0e6  # moduli and stresses in Pa
outer_travel = 1.0e-3  # signed +x travel [m] at the top of the rotating edge
# Fractions of the final rotation, not time. Keep all seven deck observations
# even when adding stations to resolve the response near first yield.
deck_factors = [0.029435, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0]
extra_stations = []
factors = np.union1d(deck_factors, extra_stations)
sub = int(os.getenv("BEND_SUB", "1"))
if not (L > 0 and H > 0 and nx > 0 and ny > 0):
    raise ValueError("Use positive dimensions and divisions.")
if ny % 32:
    raise ValueError("The pin and A2 stress check need nodes at y=0 and H/2-H/32; use ny divisible by 32.")
if sub < 1:
    raise ValueError("BEND_SUB must be positive.")
theta_max = outer_travel / (H / 2)  # rad, positive clockwise
domain = mesh.rectangle((0.0, -H / 2), (L, H / 2), (nx, ny), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_strain", nonlinear=True),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
metal = model.material(
    constitutive.J2LinearIsotropicHardening(
        young=E, poisson=nu, yield_stress=yield_stress, hardening_modulus=0.0
    )
)
# Symmetry at x=0 and one vertical pin. At x=L impose only
# ux(y,f)=f*theta_max*y (positive clockwise); the end is free in y.
left = mesh.face(domain, axis="x", value=0.0, tag=1, name="symmetry")
end = mesh.face(domain, axis="x", value=L, tag=2, name="rotating_edge")
model.fix(u, on=left, component="x")
model.pin(u, at=(0.0, 0.0), components="y")
model.prescribe(u, on=end, component="x", profile=lambda x: theta_max * x[1])
# Subdivide each interval but retain the seven physical observation stations.
grid = np.concatenate([
    np.linspace(a, b, sub + 1)[1:] for a, b in zip(np.r_[0.0, factors[:-1]], factors, strict=True)
])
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
# The cell-mean control needs the full loaded edge on one rank. Keep A2
# one original element below A when refining through the depth.
y = np.linspace(-H / 2, H / 2, ny + 1)
end_points = np.column_stack((np.full_like(y, L), y))
A, A2 = ny, ny - ny // 32
last_column_starts = L - L / nx
scale = 1.0e4  # Cast3M reports M/(10^4 N)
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
    edge_cells = np.flatnonzero(xy[:, :, 0].mean(axis=1) > last_column_starts)
    if not (len(edge_cells) == ny):
        raise ValueError("Unexpected loaded edge count.")
    by_height = edge_cells[np.argsort(xy[edge_cells, :, 1].mean(axis=1))]
    mean = sxx[by_height].mean(axis=1)
    cell = np.r_[mean[0], 0.5 * (mean[:-1] + mean[1:]), mean[-1]]
    profiles.extend(zip(np.full_like(y, factor), y, cell, ext, strict=True))

    # Controls 2 and 3: raw Gauss layer and unsmoothed boundary traction.
    gauss_moment = H * np.mean(sxx[edge_cells] * xy[edge_cells, :, 1])
    sigma = ufl.as_matrix([[local.field[i, j] for j in range(2)] for i in range(2)])
    section = results.section_resultant(sigma, on=end, about=(L, 0.0))
    history.append(
        [
            factor,
            np.trapezoid(cell * y, y) / scale,
            np.trapezoid(ext * y, y) / scale,
            gauss_moment / scale,
            cell[A] / 1.0e6,
            cell[A2] / 1.0e6,
            ext[A] / 1.0e6,
            ext[A2] / 1.0e6,
            -float(section.moment) / scale,
        ]
    )

result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
# M_1...M_7 and their angles stay paired; path.csv includes any extra stations.
result.add_quantity(
    "clockwise_end_rotations", (theta_max * np.asarray(deck_factors)).tolist(), unit="rad"
)
# DGIBI CHAN CHPO extrapolates stresses before integration along AB.
# Report the unscaled moment per unit width (N*m/m); the script divides by 1e4.
deck_rows = np.searchsorted(factors, deck_factors)
_, M_cell, M_ext, _, A_cell, A2_cell, A_ext, A2_ext, _ = np.asarray(history)[deck_rows].T
for station, moment in enumerate(M_ext, 1):
    result.add_quantity(f"M_{station}", float(moment * scale), unit="N")
result.add_quantity("sxx_A", float(A_ext[0]), unit="MPa")
result.add_quantity("sxx_A2", float(A2_ext[-1]), unit="MPa")
# Reversing the imposed rotation reverses stresses and moments. The deck
# targets keep the original clockwise sign, material and geometry.
ref = np.array([90.57, 135.2, 138.4, 139.0, 139.2, 139.3, 139.4, 543.4, 557.7])
for method, moments, top, below in (
    ("cell_mean", M_cell, A_cell, A2_cell),
    ("extrapolated", M_ext, A_ext, A2_ext),
):
    # Seven moments, then A at station 1 and A2 at station 7. Both recovery
    # checks are retained; only the extrapolated trace supplies published M_i.
    obs = np.r_[moments, top[0], below[-1]]
    err = float(np.max(abs(obs / ref - 1)))
    result.add_quantity(method, err, unit="1")
    result.check_quantity(
        method,
        expected=0.0,
        absolute_tolerance=0.05,
        reference="plas7: 7 moments, A at step 1 and A2 at step 7",
    )
# In both CSV files t denotes the rotation fraction. In path.csv each
# moment is divided by 10⁴ N (clockwise positive), stresses are MPa;
# profiles.csv instead preserves the stress traces in Pa.
result.add_table(
    "path",
    run.artifact("path.csv"),
    history,
    columns="t,M_cell,M_extrap,M_gauss,sA_cell,sA2_cell,sA_extrap,sA2_extrap,M_section",
)
result.add_table(
    "profiles", run.artifact("profiles.csv"), profiles, columns="t,y_m,s_cell_Pa,s_extrap_Pa"
)
run.publish(result)
