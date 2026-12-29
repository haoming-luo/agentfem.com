"""Ohno short path: check no flow before accepting the elastic homothetic path."""

import numpy as np
import ufl
from agentfem import (
    constitutive,
    elements,
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    units,
    verification,
)

run = project.current_run()
R, h, L = 0.05, 0.0005, 0.1
E, nu, K0 = 7.34e10, 0.33, 116.0e6
# The default proportional ramp stops at 200 s; no viscous or hardening
# evolution is simulated. Retain only ramps below the initial flow threshold.
time = np.arange(20.0, 201.0, 20.0)
loads = 1.0e4 * time / 10000.0
F = loads[-1]
if not np.isfinite(loads).all() or np.any(loads <= 0.0) or np.any(np.diff(loads) < 0.0):
    raise ValueError("Screening requires a positive monotone proportional ramp.")
study = studies.static_solid(dimension=2, assumption="axisymmetric")
result = results.SimulationResult("Ohno default ramp: elastic branch only")

# One radial QUA8 across thickness; total ring force at top mid-edge node.
domain = mesh.rectangle((R, 0.0), (R + h, L), (1, 200), cell_type="quadrilateral")
model = models.create(mesh=domain, study=study, units=units.si())
u = model.field(fields.displacement(domain, element=elements.quad8_displacement_element()))
mat = model.material(constitutive.isotropic_elastic(young=E, poisson=nu, density=7800.0))
model.fix(u, on=mesh.face(domain, axis="y", value=0.0, tag=1))
top = mesh.face(domain, axis="y", value=L, tag=2)
K = operators.stiffness_operator(u, mat, study=study, measure=ufl.dx(degree=4))
# L2 dual of midpoint evaluation on [-1,1]; exact against any quadratic.
x = 2 * (ufl.SpatialCoordinate(domain)[0] - R) / h - 1
force = operators.from_ufl(
    F * (9.0 - 15.0 * x**2) / (4 * h) * u.test[0] * top.measure, name="midpoint_load"
)
solid = model.step(target=u, K=K, F=force).solve_result(
    output=run.artifact("solid.xdmf"), strict_output=True
)
outer = results.sample_points(u, [(R + h, L)])[0, 0]
stress = constitutive.stress(u.value, mat, study=study)
vm = ufl.sqrt(1.5 * ufl.inner(ufl.dev(stress), ufl.dev(stress)))
g = (np.polynomial.legendre.leggauss(3)[0] + 1) / 2
points = np.array([(i, j) for i in g for j in g])
# QUA8: inspect all nine Gauss sites per cell, without nodal averaging.
sigma = results.sample_cell_points(vm, reference_points=points)
np.testing.assert_equal(sigma.shape, (200, 9))
np.testing.assert_equal(u.space.dofmap.index_map.size_global, 1003)

# Independently discretized cylindrical shell, original reference radius R.
z = np.linspace(0.0, L, 401)
domain = mesh.from_arrays(
    coordinates=np.column_stack((np.full_like(z, R), z)),
    cells=np.column_stack((np.arange(400), np.arange(1, 401))),
    cell_type="interval",
)
model = models.create(mesh=domain, study=study, units=units.si())
v = model.field(fields.vector_unknown(domain, dim=3, name="Section"))
model.fix(v, on=mesh.face(domain, axis="y", value=0.0, tag=1))
top = mesh.face(domain, axis="y", value=L, tag=2)
K = operators.line_shell_operator(
    v.trial, v.test, young=E, poisson=nu, thickness=h, axisymmetric=True
)
force = operators.from_ufl(F * v.test[0] * top.measure, name="edge_load")
shell = model.step(target=v, K=K, F=force).solve_result(
    output=run.artifact("shell.xdmf"), strict_output=True
)
tip = results.sample_points(v, [(R, L)])[0, 0]
# At each segment start, probe the outgoing section and its three Gauss sites
# separately at the inner (-1) and outer (+1) shell surfaces.
profiles = []
for a, b in zip(z[:-1], z[1:]):
    sides = []
    for layer in (-1, 1):
        s = results.line_shell_section(K, v, at=(R, a), toward=(R, b), layer=layer)
        sides.append([s.direct_stress, *s.gauss_stresses])
    profiles.append(sides)
lower, upper = np.moveaxis(np.array(profiles), 1, 0)
membrane = (lower + upper) / 2
bending = (upper - lower) / 2


def vm2(stress):
    x, y = np.moveaxis(stress, -1, 0)
    return x * x + y * y - x * y


# Cast3M cconst:257-261 and incre6:50-72 use N/t, 6M/t², CALF=2/3.
effective = np.sqrt(vm2(membrane) + (2 / 3) ** 2 * vm2(bending))
# Stress pairs vary at most cubically in these straight segments. The
# control polygon of the cubic bounds the norm at any other quadrature point.
x = np.r_[0.0, g]
basis = np.array([(1 - x) ** 3, 3 * x * (1 - x) ** 2, 3 * x**2 * (1 - x), x**3]).T
controls = np.einsum("ij,kljm->klim", np.linalg.inv(basis), profiles)
bound = np.sqrt(vm2(controls)).max()
peaks = np.array([sigma.max(), effective.max(), bound])
if not np.isfinite(peaks).all() or np.max(peaks) >= K0:
    raise ValueError("Inelastic flow cannot be excluded; full Ohno law required.")
for label, answer in (("solid", solid), ("shell", shell)):
    for key, path in answer.artifacts.items():
        result.add_artifact(label + "_" + key, path)
# Linear scaling of the two terminal FE solutions, not 10 history solves.
# The relative comparison requires nonzero displacement at every station.
if not np.isfinite(outer) or outer == 0.0:
    raise ValueError("The outer displacement must be nonzero for a relative gap.")
result.metadata["regime"] = dict(
    path="elastic_proportional",
    stress_limit_Pa=K0,
    solid_screen="3x3 Gauss sites",
    shell_screen="Bernstein bound, both faces",
)
u3 = outer * loads / F
u2 = tip * loads / F
gaps = abs(u3 - u2) / abs(u3)
for key, value, unit in (
    ("u_end", outer, "m"),
    ("shell_end", tip, "m"),
    ("gap_max", max(gaps), "1"),
    ("solid_peak", sigma.max(), "Pa"),
    ("shell_effective", effective.max(), "Pa"),
    ("shell_bound", bound, "Pa"),
):
    result.add_quantity(key, float(value), unit=unit)
path = run.artifact("history.csv")
np.savetxt(
    path,
    np.column_stack([time, loads, u3, u2, gaps]),
    delimiter=",",
    comments="",
    header="time_s,ring_N,solid_m,shell_m,relative_gap",
)
result.add_artifact("history", path)
values = run.artifact("stresses.npz")
np.savez(values, solid=sigma, shell=np.array(profiles))
result.add_artifact("stresses", values)
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="max_history_gap",
            observable="gap_max",
            actual=float(max(gaps)),
            expected=0.0,
            absolute_tolerance=0.003,
            reference="ohno2.dgibi:234-264",
        )
    )
)
run.publish(result)
