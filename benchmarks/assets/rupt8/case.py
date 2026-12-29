"""Flat DKT shell, 41 identical-material layers, 3 tip probes and a single mode-I K."""

import os

import numpy as np
from agentfem import (
    constitutive,
    fields,
    fracture,
    materials,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    verification,
)
from scipy.spatial import Delaunay

run = project.current_run()
W, H, a, t, E, nu = 1.0, 5.25, 0.30, 0.001, 2.0e11, 0.3
m = int(os.getenv("REFINE", "1"))
if m < 1:
    raise ValueError("REFINE must be a positive integer.")
# Quarter of a 2W by 2H plate with central slit length 2a. SI.
# Preserve the 25 sectors of the first fan and the six top spans.
pts = [(a, 0.0)]
radii = a / 33 / m * np.array([1, 1.5, 2.25, 3.25, 4.5, 6, 8, 10.5, 13, 16, 20])
theta = np.r_[
    np.linspace(0, np.arctan2(0.5, 0.7), 7)[:-1],
    np.linspace(np.arctan2(0.5, 0.7), np.pi - np.arctan2(0.5, 0.3), 14)[:-1],
    np.linspace(np.pi - np.arctan2(0.5, 0.3), np.pi, 7),
]
for r in radii:
    pts.extend(zip(a + r * np.cos(theta), r * np.sin(theta)))
for y in np.linspace(0.0, 0.5, 11 * m + 1):
    for x in np.linspace(0.0, W, 20 * m + 1):
        if np.hypot(x - a, y) > radii[-1] + 0.02 / m:
            pts.append((x, y))
for y in np.linspace(0.5, 1.5, 7 * m + 1)[1:]:
    pts.extend((x, y) for x in np.linspace(0.0, W, 13 * m + 1))
for y in np.linspace(1.75, H, 9):
    pts.extend((x, y) for x in np.linspace(0.0, W, 7))
pts = np.array(pts)
cells = Delaunay(pts).simplices
xyz = np.column_stack((pts, np.zeros(len(pts))))
d = mesh.from_arrays(cells=cells, coordinates=xyz, cell_type="triangle")

# Same material through all 41 layers. DKT integrates the full laminate;
# the 21 thin sampling plies also mark the thickness profile stations.
skin = t * 1.0e-6
gap = (t - 21 * skin) / 20
lamina = constitutive.orthotropic_plane_stress_2d(
    ex=E, ey=E, nuxy=nu, gxy=E / (2 * (1 + nu)), density=1.0
)
stack = materials.laminate(
    [
        materials.ply(
            lamina, skin if j % 2 == 0 else gap, name=f"layer_{j + 1}", integration_points=3
        )
        for j in range(41)
    ]
)
np.testing.assert_allclose(stack.thickness, t, rtol=1.0e-13)
model = models.create(study=studies.static_solid(dimension=3, assumption="shell"), mesh=d)
u = model.field(fields.shell(d, interpolation="DKT"))
K = operators.laminated_shell_operator(
    u.trial, u.test, section=stack, direction=(1.0, 0.0, 0.0), normal=(0.0, 0.0, 1.0)
)
edges = mesh.partition_boundaries(
    d,
    symmetry=lambda x: np.isclose(x[1], 0.0) & (x[0] >= a - 1e-9),
    left=lambda x: np.isclose(x[0], 0.0),
    top=lambda x: np.isclose(x[1], H),
)
for name, trans, rot in [("symmetry", 1, 0), ("left", 0, 1), ("top", 2, 2)]:
    model.fix(u.displacement, on=edges[name], component=trans, name="u_" + name)
    model.fix(u.rotation, on=edges[name], component=rot, name="r_" + name)
# Face stress times thickness gives a line load (5000 N/m at baseline).
axial_stress = 5.0e6  # Pa
model.traction((0.0, axial_stress * t, 0.0), on=edges["top"])
result = model.step(target=u, K=K).solve_result(
    output=run.artifact("shell.xdmf"), strict_output=True
)
# At the right tip, double J for the lower lip only, not for the left tip;
# the single acceptance observable is K from seven rings, in plane stress.
crack = fracture.crack_set(fracture.segment("edge", start=(0.0, 0.0), end=(a, 0.0)))
J, membrane = fracture.dolfinx_membrane_j_integrals(
    u, section=stack, tip=crack.tip("edge:end"), layers=(6, 7, 8), symmetry_factor=2
)
for ring, value in J.items():
    result.add_quantity(f"K_ring_{ring}", float(np.sqrt(E * value)), unit="Pa sqrt(m)")
K7 = result.quantity("K_ring_7")
result.add_quantity("J_ring_7", J[7], unit="J/m^2")
target = 5.01e6  # strict 5% limit; retain the solved fields on failure
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="seven_rings",
            observable="K_ring_7",
            actual=K7,
            expected=target,
            absolute_tolerance=float(np.nextafter(0.05 * target, 0.0)),
            reference="rupt8: DKT, 41 layers, global J, seven rings",
        )
    )
)

# Coordinates of the three original probe-cell centroids relative to the tip [m].
# Keep their physical offsets tied to the fan spacing, independent of mesh IDs.
offsets = {
    1: (0.00604443, 0.00031270),
    117: (-0.01324183, 0.01236742),
    118: (-0.01471959, 0.01056564),
}
probes = np.array([(a + x / m, y / m, 0.0) for x, y in offsets.values()])
result.metadata["probe_xyz_m"] = dict(zip(map(str, offsets), probes.tolist()))
result.metadata["K_anchor_aliases"] = "All alias K_ring_7. No local K reconstructed."
result.metadata["J_profiles"] = "Global J scaled by local section energy / thickness average."
data = []
for index, strain in zip(offsets, results.sample_points(membrane, probes)):
    section = stack.evaluate(strain)
    density, mean_energy = fracture.laminate_energy_profile(section)
    # J_profile is an energy-weighted redistribution of the same global J.
    # It supplies no independent local fracture measurement.
    if not (mean_energy > 0.0 and np.isfinite(mean_energy)):
        raise ValueError("The profile needs a positive mean section energy.")
    # Midpoint of every thin ply. Absolute energy varies between the probes.
    stations = [
        i
        for i, p in enumerate(section.section_points)
        if p.point.ply_index % 2 == 0 and p.point.point_index == 1
    ]
    local = density[stations]
    result.add_quantity(f"energy_density_{index}", local.tolist(), unit="J/m^3")
    result.add_quantity(f"J_profile_{index}", (J[7] * local / mean_energy).tolist(), unit="J/m^2")
    result.add_quantity(f"K_anchor_{index}", K7, unit="Pa sqrt(m)")  # historical alias only
    for i in (stations[0], stations[10], stations[-1]):
        p = section.section_points[i]
        data.append([index, p.point.ply_index + 1, p.point.z, *p.stress])
path = run.artifact("layers.csv")
np.savetxt(path, data, delimiter=",", header="anchor,ply,z,S11,S22,S12", comments="")
result.add_artifact("through_thickness", path)
run.publish(result)
