"""NAFEMS LE9: outer axial fibre of the upper cylinder at junction C (SI)."""

import numpy as np
from agentfem import (
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
)

run = project.current_run()
R = np.sqrt(0.5)
E, nu, t, p = 210.0e9, 0.3, 0.01, 1.0e6

# The cylinder and cap share ur, uz and rotation at C. Each straight
# meridian segment has linear tangential and cubic normal displacement.
# The original K=1 spacing gives 8 + 8 + 9 straight meridional intervals.
z = mesh.graded_axis([0.0, 0.875, 1.125, 2.0], (4, 8, 4), bias=("uniform", "uniform", "uniform"))
# Exclude the endpoint at 45°: that station is the existing cylinder node C.
arc_degrees = mesh.graded_axis([0.0, 37.5, 45.0], (5, 4), bias=("uniform", "uniform"))
angle = np.deg2rad(arc_degrees[:-1])
A, B, C, D = (R, 0.0), (0.0, R), (R, 1.0), (R, 2.0)
cylinder = np.column_stack((np.full_like(z, R), z))
arc = np.column_stack((np.sin(angle), 1.0 + R - np.cos(angle)))
# Keep explicit branch connectivity: the arc and both cylinder segments share C.
points = np.vstack((cylinder, arc))
(junction,) = np.flatnonzero(np.all(np.isclose(cylinder, C), axis=1))
rod = np.arange(len(cylinder))
cap = np.r_[len(cylinder) + np.arange(len(arc)), junction]
cylinder_edges = np.column_stack((rod[:-1], rod[1:]))
cap_edges = np.column_stack((cap[:-1], cap[1:]))
cells = np.vstack((cylinder_edges, cap_edges))
domain = mesh.from_arrays(cells=cells, coordinates=points, cell_type="interval")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="axisymmetric"),
    mesh=domain,
    units=units.si(),
)
section = model.field(fields.vector_unknown(domain, dim=3, name="Section"))
K = operators.line_shell_operator(
    section.trial, section.test, young=E, poisson=nu, thickness=t, axisymmetric=True
)
model.fix(section, location=mesh.plane("y", A[1]), components=(0, 1, 2))

# The upper cylinder is open at D. Pressure acts on B-C and C-D only.
BC_CD = mesh.cells(domain, name="BC_CD", where=lambda x: (x[0] < R - 1.0e-10) | (x[1] >= C[1]))
F = operators.line_shell_load(
    section.test, pressure=p, outward_from=(B[0], 1.0 + R), on=BC_CD, axisymmetric=True
)
result = model.step(target=section, K=K, F=F).solve_result(
    output=run.artifact("shell.xdmf"), strict_output=True
)

# Probe the C-D side only. Outgoing tangent points up, positive normal is radial.
outer = results.line_shell_section(K, section, at=C, toward=D, layer=1.0, load=F)
# LE9 uses the linear L² fit of axial Gauss stresses evaluated at C.
# The raw endpoint and end-force recovery below are diagnostics only.
sigma = float(outer.stress[0]) / 1.0e6
result.add_quantity("szz_C", sigma, unit="MPa")
result.add_quantity("szz_direct", float(outer.direct_stress[0]) / 1.0e6, unit="MPa")
result.add_quantity("ur_C", float(outer.displacement[0]), unit="m")
result.add_quantity("curvature_C", outer.curvature, unit="1/m")
result.add_quantity("szz_equilibrated", outer.equilibrated_stress / 1.0e6, unit="MPa")
result.add_quantity("axial_end_resultant", outer.axial_force, unit="N/m")
result.check_quantity(
    "szz_C",
    name="LE9",
    expected=-319.9,
    absolute_tolerance=0.025 * 319.9,
    reference="elas7.dgibi:195-202,241; NAFEMS LE9",
)
run.publish(result)
