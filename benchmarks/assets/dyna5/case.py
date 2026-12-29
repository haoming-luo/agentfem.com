"""Weak and strong bending with the declared 3D principal frame. SI."""

from dataclasses import replace

import numpy as np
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

run = project.current_run()
E, rho, nu = 2.0e11, 7800.0, 0.3
G = E / (2 * (1 + nu))
L, A, I1, I2, J = 4.0, 0.1, 2.08e-7, 3.33e-8, 2.41e-7
# Every model uses the same cross-section, spacing and end supports.
mid = L / 2
half_cells = 12
sections = [
    ("whole", 0.0, L, 2 * half_cells, [0.0, L]),
    ("left", 0.0, mid, half_cells, [0.0]),
    ("right", mid, L, half_cells, [L]),
]
parts, geometry = [], []
for name, x0, x1, n, clamps in sections:
    x = np.linspace(x0, x1, n + 1)
    line = mesh.from_arrays(
        cells=np.column_stack((np.arange(n), np.arange(1, n + 1))),
        coordinates=np.column_stack((x, x * 0, x * 0)),
        cell_type="interval",
    )
    model = models.create(study=studies.modal_solid(dimension=3), mesh=line, units=units.si())
    u = model.field(fields.vector_unknown(line, name="generalized", dim=6))
    for clamp in clamps:
        model.fix(u, on=mesh.face(line, axis="x", value=clamp), components=tuple(range(6)))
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

    if name == "whole":
        # Independent full-span calculation, clamped at both ends.
        step = model.step(target=u, K=K, M=M, modes=2)
        result = step.solve_result(output=run.artifact("modes.xdmf"), strict_output=True)
        frequency = float(np.asarray(result.quantity("frequencies")).ravel()[0])
        result.add_quantity("f1", frequency, unit="Hz")
        checks = [
            verification.VerificationClaim.compare(
                name="f1",
                observable="f1",
                actual=frequency,
                expected=0.65,
                absolute_tolerance=0.65 * 0.05,
                reference="dyna5: full-span frequency only",
            )
        ]
    else:
        # All three translations and rotations at midspan must match when joined.
        local = model.step(target=u, K=K, M=M, modes=1)
        parts.append(
            dynamics.ModalComponent.from_step(
                local, interface_point=lambda X: np.isclose(X[0], mid)
            )
        )
        locations = u.space.tabulate_dof_coordinates()[:, 0]
        geometry.append(locations[~np.isclose(locations, clamps[0])])

# Official comparison: one isolated mode per half, with prescribed frequency shifts.
# The last column contains 2026 comparison values only. The official global
# PROC shift of 0.65 Hz also equals the published target (deck 153, 260, 332).
# Independently retrieve the lowest root on the identical one-mode basis.
# The 4/8-mode sensitivity calculations use no shifts and retain the 5% guard.
interface_studies = [
    ("free", "free", 0.4, 0.4, 0.6507150192079211),
    ("fixed", "fixed", 2.6, 2.6, 0.6508666969088982),
    ("fixed", "free", 2.6, 0.41, 0.6507907468707284),
]
for keep in (1, 4, 8):
    official = keep == 1
    for left, right, lf, rf, ref in interface_studies:
        components = [
            replace(
                parts[0],
                interface=left,
                retained_modes=keep,
                target_frequency=lf if official else None,
            ),
            replace(
                parts[1],
                interface=right,
                retained_modes=keep,
                target_frequency=rf if official else None,
            ),
        ]
        joined = dynamics.solve_component_modes(
            components, modes=1, target_frequency=0.65 if official else None
        )
        f = float(joined.frequencies[0])
        key = f"{left}_{right}_{keep}"
        result.add_quantity(key, f, unit="Hz")
        result.add_quantity(key + "_relative_to_2026", abs(f - ref) / ref)
        result.add_quantity(key + "_reduced_residual", float(joined.residual_norms[0]))
        ids0 = np.array(parts[0].interface_dofs)
        ids1 = len(parts[0].mass) + np.array(parts[1].interface_dofs)
        if not (np.allclose(joined.modes[ids0], joined.modes[ids1], rtol=0, atol=1.0e-13)):
            raise ValueError("Interface displacement is discontinuous.")
        if official:
            blind = dynamics.solve_component_modes(components, modes=1, target_frequency=None)
            lowest = float(blind.frequencies[0])
            result.add_quantity(key + "_lowest_unshifted", lowest, unit="Hz")
            np.testing.assert_allclose(lowest, f, rtol=1.0e-7, atol=0.0)
            path = run.artifact(key + ".csv")
            shape = np.c_[np.concatenate(geometry), joined.modes.reshape(-1, 6)]
            shape = np.vstack((shape, np.zeros(7), [L, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]))
            np.savetxt(
                path,
                shape[np.argsort(shape[:, 0])],
                delimiter=",",
                header="x,ux,uy,uz,rx,ry,rz",
                comments="",
            )
            result.add_artifact(key + "_mode", path)
        checks.append(
            verification.VerificationClaim.compare(
                name=key,
                observable=key,
                actual=f,
                expected=0.65,
                absolute_tolerance=0.65 * 0.05,
                reference="Cast3M dyna5.dgibi"
                if official
                else "Modal retention sensitivity against dyna5",
            )
        )
result.add_verification(verification.report(*checks))
run.publish(result)
