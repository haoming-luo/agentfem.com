"""Weak and strong bending with the declared 3D principal frame. SI."""

import os

import numpy as np
import ufl
from agentfem import (
    dynamics,
    fields,
    mesh,
    models,
    operators,
    project,
    studies,
    units,
    verification,
)
from basix.ufl import element

run = project.current_run()
E, rho, nu = 2.0e11, 7800.0, 0.3
G = E / (2 * (1 + nu))
L, A, I1, I2, J = 2.0, 0.01, 6.25e-6, 1.0e-3, 1.0e-2
# Include the original observation point in the mesh at every refinement.
r = int(os.getenv("REFINE", "1"))
x = np.r_[np.linspace(0.0, 0.783 * L, 16 * r + 1), np.linspace(0.783 * L, L, 4 * r + 1)[1:]]
n = len(x) - 1
line = mesh.from_arrays(
    cells=np.column_stack((np.arange(n), np.arange(1, n + 1))),
    coordinates=np.column_stack((x, x * 0, x * 0)),
    coordinate_element=ufl.Mesh(element("Lagrange", "interval", 1, shape=(3,))),
)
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
checks = []
for i, target in enumerate([17.71, 110.98]):
    key = f"f{i + 1}"
    result.add_quantity(key, float(freq[i]), unit="Hz")
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(freq[i]),
            expected=target,
            absolute_tolerance=target * 0.01,
            reference="dyna6: frequency of bending about axis 1",
        )
    )
# Mass-normalized convention and tip-normalized additional check.
shape = step.mode_shapes[1].x.array.reshape(-1, 6)[:, 2]
node = np.argmin(abs(u.space.tabulate_dof_coordinates()[:, 0] - 0.783 * L))
for key, value in [("mass_node", shape[node]), ("relative_node", shape[node] / np.max(abs(shape)))]:
    result.add_quantity(key, float(value), unit="1")
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(value),
            expected=0.0,
            absolute_tolerance=0.01,
            reference="second mode at x/L=0.783",
        )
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
    for key, f, target in zip(("f1", "f2"), basis.frequencies, (17.71, 110.98)):
        name = method + "_" + key
        result.add_quantity(name, float(f), unit="Hz")
        checks.append(
            verification.VerificationClaim.compare(
                name=name,
                observable=name,
                actual=float(f),
                expected=target,
                absolute_tolerance=0.01 * target,
                reference="dyna6.dgibi",
            )
        )
    x2 = float(basis.modes.reshape(-1, 6, 2)[node, 2, 1])
    name = method + "_uz_q2"
    result.add_quantity(name, x2)
    checks.append(
        verification.VerificationClaim.compare(
            name=name,
            observable=name,
            actual=x2,
            expected=0.0,
            absolute_tolerance=0.01,
            reference="dyna6.dgibi x/L=.783",
        )
    )
result.add_verification(verification.report(*checks))
run.publish(result)
