"""NAFEMS LE11. Axisymmetric prescribed temperature. SI."""

import os

import numpy as np
import ufl
from agentfem import (
    constitutive,
    eigenstrains,
    fields,
    mesh,
    models,
    project,
    results,
    studies,
)

run = project.current_run()
m = int(os.getenv("REFINE", "1"))
height = 1.79  # m, common axial end of the inner and outer meridians
stress_free_K = 273.15


def meridian(st):
    # s crosses the wall. The inner and outer arcs meet straight runs at different t.
    s, t = st
    a = t * np.pi / 24
    ri = np.where(t <= 6, np.cos(a), np.interp(t, [6, 10], [np.sqrt(0.5), 0.7071]))
    zi = np.where(t <= 6, np.sin(a), np.interp(t, [6, 10], [np.sqrt(0.5), height]))
    ro = np.where(
        t <= 4, 1.4 * np.cos(a), np.interp(t, [4, 8, 10], [1.4 * np.cos(np.pi / 6), 1.0, 1.0])
    )
    zo = np.where(t <= 4, 1.4 * np.sin(a), np.interp(t, [4, 8, 10], [0.7, 1.39, height]))
    return np.vstack([ri + s * (ro - ri), zi + s * (zo - zi)])


domain = mesh.mapped_grid(
    axes=(np.linspace(0, 1, 4 * m + 1), np.linspace(0, 10, 20 * m + 1)),
    mapping=meridian,
    cell_type="quadrilateral",
    geometry_degree=2,
)
model = models.create(
    study=studies.static_solid(dimension=2, assumption="axisymmetric"), mesh=domain
)
u = model.field(fields.displacement(domain, degree=2))
mat = constitutive.thermoelastic(
    young=210.0e9,
    poisson=0.3,
    thermal_expansion=0.00023,
    reference_temperature=stress_free_K,
    density=1.0,
    specific_heat=1.0,
    conductivity=1.0,
)  # prescribed T, no diffusion
model.material(mat)

# Both ends are axially restrained. Prescribe T(r,z) in kelvin, with no heat solve.
for i, z in enumerate((0.0, height)):
    model.fix(u, on=mesh.face(domain, axis="y", value=z, tag=i + 1), component=1)
temperature_order = int(os.getenv("TEMP_ORDER", "2"))
T = fields.temperature(domain, degree=temperature_order)
T.value.interpolate(lambda x: stress_free_K + x[0] + x[1])
model.eigenstrain(eigenstrains.thermal(T))
result = model.step(target=u).solve_result(output=run.artifact("solid.xdmf"), strict_output=True)
stress = constitutive.thermoelastic_stress(u.value, T.value, mat, study=model.study)
# A is on the inner meridian and B is on the outer meridian, both at z=0.
# Direct single-cell corner stress, not a projection or a nodal average.
A, B = (1.0, 0.0), (1.4, 0.0)
szz = float(
    results.sample_cell_vertices(results.component(stress, "ZZ", study=model.study), at=A) / 1.0e6
)
ur = float(results.sample_cell_vertices(u.value[0], at=B))
result.add_quantity("szz_A", szz, unit="MPa")
result.add_quantity("ur_B", ur, unit="m")
result.check_quantity(
    "szz_A",
    name="LE11",
    expected=-105.0,
    absolute_tolerance=2.1,
    reference="elas11: direct element corner stress",
)

# Unit radial motion gives hoop strain 1/r, cancelling r in the volume element.
# This hoop ratio is a diagnostic; only the axial stress at A gates LE11.
meridian_area = ufl.dx(domain=domain, metadata={"quadrature_degree": 10})
hoop = results.integral(
    2 * np.pi * results.component(stress, "θθ", study=model.study),
    measure=meridian_area,
)
elastic = constitutive.stress(u.value, mat, study=model.study)
internal = results.integral(
    2 * np.pi * results.component(elastic, "θθ", study=model.study),
    measure=meridian_area,
)
result.add_quantity("physical_hoop_integral", float(hoop), unit="N")
result.add_quantity("elastic_hoop_integral", float(internal), unit="N")
result.add_quantity("virtual_gap", abs(float(hoop / internal)), unit="1")
run.publish(result)
