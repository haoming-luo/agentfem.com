"""Cantilever in SI: check two bending frequencies and the second mode near its node."""

import os

import numpy as np
from agentfem import (
    dynamics,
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
E, rho, nu = 2.0e11, 7800.0, 0.3
G = E / (2 * (1 + nu))
L, A, I1, I2, J = 2.0, 0.01, 6.25e-6, 1.0e-3, 1.0e-2
# Include the original observation point in the mesh at every refinement.
r = int(os.getenv("REFINE", "1"))
station = 0.783 * L
x = np.r_[np.linspace(0.0, station, 16 * r + 1), np.linspace(station, L, 4 * r + 1)[1:]]
line = mesh.polyline(np.column_stack((x, x * 0, x * 0)))
model = models.create(study=studies.modal_solid(dimension=3), mesh=line, units=units.si())
u = model.field(fields.vector_unknown(line, name="generalized", dim=6))
model.fix(u, location=lambda x: np.isclose(x[0], 0.0), components=tuple(range(6)))
# Cubic bending, linear twist; consistent mass.
K = operators.euler_bernoulli_beam_operator(
    u.trial, u.test, frame=np.eye(3), rigidities=(E * A, G * J, E * I1, E * I2)
)
M = operators.euler_bernoulli_mass_operator(
    u.trial,
    u.test,
    frame=np.eye(3),
    line_density=rho * A,
    polar_inertia=rho * (I1 + I2),
    bending_inertias=(rho * I1, rho * I2),
)
step = model.step(target=u, K=K, M=M, modes=2)
result = step.solve_result(output=run.artifact("modes.xdmf"), strict_output=True)
freq = np.array(result.quantity("frequencies")).ravel()
targets = (17.71, 110.98)
for i, target in enumerate(targets, 1):
    key = f"f{i}"
    result.add_quantity(key, float(freq[i - 1]), unit="Hz")
    result.check_quantity(
        key,
        expected=target,
        absolute_tolerance=target * 0.01,
        reference="dyna6: frequency of bending about axis 1",
    )

# Require an exact Uz node. Its mass-normalized modal coefficient is not
# a deflection in metres. Dividing by peak |Uz| removes the shape scale.
uz = dynamics.nodal_projection(u, (station, 0.0, 0.0), np.eye(6)[2])
second_mode = step.mode_shapes[1]
_, nodal = results.nodal_values(second_mode)
node_value = uz @ nodal.ravel()  # full serial DOF order, as for the search bases
peak = np.max(abs(nodal[:, 2]))
for key, value in [("mass_node", node_value), ("relative_node", node_value / peak)]:
    result.add_quantity(key, float(value), unit="1")
    result.check_quantity(
        key, expected=0.0, absolute_tolerance=0.01, reference="second mode at x/L=0.783"
    )

# VIBR INTE/PROC/SIMU/IRAM with exactly the deck's modal searches.
for method, hz in [
    ("interval", (10.0, 120.0)),
    ("proximity", (17.0, 110.0)),
    ("lanczos", 1.0),
    ("arnoldi", 1.0),
]:
    basis = dynamics.search_modes(step, method=method, frequencies_hz=hz)
    result.add_quantity(method + "_residual", basis.residual_norms.tolist())
    for i, (f, target) in enumerate(zip(basis.frequencies, targets, strict=True), 1):
        name = f"{method}_f{i}"
        result.add_quantity(name, float(f), unit="Hz")
        result.check_quantity(
            name, expected=target, absolute_tolerance=0.01 * target, reference="dyna6.dgibi"
        )
    name = method + "_uz_q2"
    result.add_quantity(name, float(uz @ basis.modes[:, 1]))
    result.check_quantity(
        name, expected=0.0, absolute_tolerance=0.01, reference="dyna6.dgibi x/L=.783"
    )
run.publish(result)
