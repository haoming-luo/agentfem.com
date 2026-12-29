"""Infinite cylinder, uniform axial Ritz subspace of harmonic 2. N, mm, MPa."""

import numpy as np
import ufl
from agentfem import (
    dynamics,
    fields,
    mesh,
    operators,
    problems,
    project,
    results,
    studies,
    verification,
)
from agentfem.results.output import attach_result_field_output

run = project.current_run()
R, L, h, E, p = 1000.0, 100.0, 1.0, 20000.0, 1.0
n = 2
nodes = np.column_stack((np.full(5, R), np.linspace(0.0, L, 5)))
line = mesh.from_arrays(
    cells=np.column_stack((np.arange(4), np.arange(1, 5))),
    coordinates=nodes,
    cell_type="interval",
)
dx = ufl.Measure("dx", domain=line)
# Zero harmonic: uniform radial equilibrium, nu=0. Forces per radian.
radial = fields.scalar_unknown(line, name="Ur_base")
K0 = operators.from_ufl(E * h / R * radial.trial * radial.test * dx, name="radial_membrane")
Fp = operators.from_ufl(-p * R * radial.test * dx, name="pressure")
preload = problems.linear_static(
    K0,
    Fp,
    study=studies.static_solid(dimension=2, assumption="axisymmetric"),
    solution=radial.value,
    constraints=[],
    name="radial_compression",
)
preload.solve()
N = E * h * radial.value / R
np.testing.assert_allclose(radial.value.x.array, -p * R**2 / (E * h), rtol=1.0e-10)
result = results.from_solution(radial.value, unit="mm", name="cylinder_harmonic_buckling")

# Harmonic fields W cos(n theta), V sin(n theta). Uniform axially; U_z=0.
pair = fields.vector_unknown(line, dim=2, name="W_V")
w, v = pair.trial[0], pair.trial[1]
dw, dv = pair.test[0], pair.test[1]
e, de = (w + n * v) / R, (dw + n * dv) / R
b, db = (n * w + v) / R, (n * dw + dv) / R
D = E * h**3 / 12
# Common azimuthal factor pi cancels. -KG is positive under compression.
K = operators.from_ufl(R * (E * h * e * de + D * (n / R) ** 2 * b * db) * dx, name="elastic")
B = operators.from_ufl(-R * N * b * db * dx, name="initial_hoop_stress")
# Hessian of the area enclosed by the deformed ring, per unit axial length.
P = operators.from_ufl(
    -p * (w * dw + v * dv + n * (w * dv + v * dw)) * dx, name="following_pressure"
)

# The admissible axial field is constant, with independent radial and tangential
# amplitudes. Physical convention: K + lambda KG = 0; the above B and P are -KG.
axially_uniform = [(1.0, 0.0), (0.0, 1.0)]
result.metadata["buckling_scope"] = {
    "harmonic": n,
    "axial_field": "uniform, Uz=0",
    "branches": ["initial hoop stress", "initial hoop stress plus following pressure"],
    "residual": "projected pencil only",
}
initial = dynamics.projected_buckling(
    pair, stiffness=K, geometric=-1.0 * B, basis=axially_uniform, normalize_at=0
)
following = dynamics.projected_buckling(
    pair, stiffness=K, geometric=-1.0 * (B + P), basis=axially_uniform, normalize_at=0
)

checks = []
data = []
for i, (buckling, ref) in enumerate(((initial, 2.0e-5 / 3), (following, 5.0e-6)), 1):
    value = buckling.load_factors[0]
    vector = buckling.coefficients[:, 0]  # W = 1, V/W
    residual = buckling.residual_norms[0]
    if not (residual < 1.0e-10):
        raise ValueError("Mode residual exceeds the limit.")
    key = f"lambda_{i}"
    result.add_quantity(key, float(value), unit="1")
    result.add_quantity(f"V_over_W_{i}", float(vector[1]), unit="1")
    result.add_quantity(f"pencil_residual_{i}", float(residual), unit="1")
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(value),
            expected=ref,
            absolute_tolerance=ref * 2.0e-7,
            reference="four1: ERRMAX < 2e-5 percent",
        )
    )
    data.append(vector)
result.add_verification(verification.report(*checks))
attach_result_field_output(result, run.artifact("preload.xdmf"), strict=True)
theta = np.linspace(0.0, 2 * np.pi, 181)
path = run.artifact("mode.csv")
np.savetxt(
    path,
    np.column_stack(
        (theta, np.cos(n * theta), data[0][1] * np.sin(n * theta), data[1][1] * np.sin(n * theta))
    ),
    delimiter=",",
    header="theta_rad,W_unit_peak,V_initial,V_following",
    comments="",
)
result.add_artifact("mode", path)
np.savez(
    run.artifact("pencil.npz"),
    K=initial.stiffness,
    initial=-initial.geometric,
    following=initial.geometric - following.geometric,
)
result.add_artifact("pencil", run.artifact("pencil.npz"))
run.publish(result)
