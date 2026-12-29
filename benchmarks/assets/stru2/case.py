"""Plane-stress square: signed motion of a 30° orthotropic lamina in uniaxial traction."""

import numpy as np
from agentfem import (
    constitutive,
    fields,
    materials,
    mesh,
    models,
    project,
    results,
    studies,
    units,
)

run = project.current_run()
half_width = 0.5  # m; square centred on E
angle_deg, traction_pa = 30.0, 1.0e6
domain = mesh.rectangle(
    (-half_width, -half_width), (half_width, half_width), (10, 10), cell_type="quadrilateral"
)
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress"),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=1))
lamina = constitutive.orthotropic_plane_stress_2d(
    ex=2.5737e10, ey=7.377e9, nuxy=0.31, gxy=2.319e9, density=1.0
)
model.material(lamina, orientation=materials.MaterialFrame.from_angle(angle_deg))
model.clamp(u, on=mesh.face(domain, axis="x", value=-half_width, tag=1))
model.traction((traction_pa, 0.0), on=mesh.face(domain, axis="x", value=half_width, tag=2))
result = model.step(target=u).solve_result(output=run.artifact("plate.xdmf"), strict_output=True)

# Point name, position (m), reference (ux, uy) in units of 10^-4 m.
gauges = [
    ("A", (half_width, half_width), (1.098, -1.309)),
    ("D", (half_width, -half_width), (1.003, -0.7134)),
    ("E", (0.0, 0.0), (0.4768, -0.4965)),
]
probes = results.sample_points(u, np.array([point for _, point, _ in gauges]))
for (point, _, ref), disp in zip(gauges, probes, strict=True):
    for axis, value, target in zip("xy", disp, ref, strict=True):
        name = f"u{axis}_{point}"
        result.add_quantity(name, float(value), unit="m")
        result.check_quantity(
            name,
            expected=target * 1.0e-4,
            absolute_tolerance=abs(target) * 5.0e-6,  # 5% of each signed target magnitude in m
            reference="stru2.dgibi" + (" additional check" if name == "uy_E" else ""),
        )
run.publish(result)
