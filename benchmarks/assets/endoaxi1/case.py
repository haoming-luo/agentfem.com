"""Axisymmetric cylinder, Z tension. Short undamaged branch, not a damage evolution test."""

import numpy as np
from agentfem import (
    constitutive,
    dynamics,
    fields,
    mesh,
    models,
    project,
    solvers,
    steps,
    studies,
    units,
)

run = project.current_run()
width, length = 0.003, 0.030
# Meridian (r,z): width is radius; stress order r,theta,z.
axial = 2  # Szz is component 2 of (r,theta,z); Uz is component 1 of (r,z).
domain = mesh.rectangle((0.0, 0.0), (width, length), (1, 3), cell_type="quadrilateral")
# All integration points and the first-point gauge must be on this one rank.
if domain.comm.size != 1:
    raise ValueError("The first-point gauge and the damage-threshold check require a serial run.")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="axisymmetric", nonlinear=True),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain, degree=2))

# Original total strain vs stress (yield onward); provide plastic strain to J2.
E, nu, onset = 74020.0e6, 0.3, 0.03
# Each row pairs total tensile strain and stress in MPa.
eps, stress_MPa = np.array(
    [
        [0.0047285, 350],
        [0.0076066, 370.59],
        [0.0089226, 379.18],
        [0.010533, 387.37],
        [0.014011, 400.52],
        [0.019096, 414.22],
        [0.026081, 427.94],
        [0.034654, 440.69],
        [0.045828, 453.63],
        [0.060813, 467.26],
        [0.072835, 476.30],
        [0.083328, 483.24],
        [0.095526, 490.46],
        [0.10691, 496.56],
        [0.11808, 502.06],
        [0.12784, 506.53],
        [0.13891, 511.28],
        [0.14936, 515.51],
        [0.15700, 518.45],
        [0.16746, 522.29],
        [0.17720, 525.71],
        [0.18946, 529.81],
        [0.19860, 532.73],
        [0.20703, 535.33],
        [0.21607, 538.03],
        [0.22802, 541.47],
        [0.23685, 543.92],
        [0.24919, 547.23],
        [0.26083, 550.24],
    ]
).T
stress = 1.0e6 * stress_MPa
plastic = eps - stress / E
plastic[0] = 0.0  # exact initial yield despite rounded first coordinate
metal = model.material(
    constitutive.J2TabulatedIsotropicHardening(
        young=E,
        poisson=nu,
        isotropic_hardening=constitutive.TabulatedIsotropicHardening(plastic, stress),
    )
)

# Zero normal displacement on the symmetry edge and base; top slides freely.
travel_mm = np.array([0.13, 0.16, 0.50])
model.fix(u, on=mesh.face(domain, axis="x", value=0.0, tag=1), component=0)
model.fix(u, on=mesh.face(domain, axis="y", value=0.0, tag=2), component=1)
model.fix(
    u,
    on=mesh.face(domain, axis="y", value=length, tag=3),
    component=1,
    value=travel_mm[-1] * 1.0e-3,
)
factors = travel_mm / travel_mm[-1]
step = model.step(
    target=u,
    material=metal,
    incrementation=steps.at(*factors),
    quadrature_degree=4,
    progress=False,
    solver_options=solvers.newton(relative_tolerance=1.0e-10, absolute_tolerance=1.0e-7),
)
history = []
for travel, load in zip(travel_mm, factors):
    step.solve(until=load)
    S = step.state.stress.owned_values
    P = step.state.equivalent_plastic_strain.owned_values.ravel()
    # Only S and P are solved. D=0 is inferred from EVERY point remaining
    # below damage onset. Stop before reporting a station outside this branch.
    if not np.isfinite(P).all() or P.max() >= onset:
        raise ValueError("Outside the undamaged branch; use a coupled damage law.")
    undamaged_D = 0.0
    # The gauge uses the first point. The last columns are diagnostics:
    # range of Szz and max |Srr| over all points, not a hoop-stress test.
    axial_stress = S[:, axial, axial]
    history.append(
        [
            travel,
            P[0],
            undamaged_D,
            axial_stress[0],
            np.ptp(axial_stress),
            np.max(abs(S[:, 0, 0])),
        ]
    )
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)

result.metadata["damage_source"] = {
    "D": "inferred_zero_below_onset",
    "PEEQ_limit": onset,
    "max_final_PEEQ": float(P.max()),
    "evolution_solved": False,
}
# Read the reference stations by imposed travel (mm), not by row number.
stations = {0.16: (0.000546, 0.0, 354300000.0), 0.50: (0.0112694, 0.0, 407984000.0)}
for i, (travel, reference) in enumerate(stations.items(), 1):
    measured = dynamics.at_station(travel_mm, history, travel, atol=1.0e-12)[1:4]
    for key, value, unit, expected in zip(
        ("p", "D", "s"), measured, ("1", "1", "Pa"), reference, strict=True
    ):
        tag = f"{key}_{i}"
        result.add_quantity(tag, float(value), unit=unit)
        result.check_quantity(
            tag,
            expected=float(expected),
            absolute_tolerance=0.05 * (abs(expected) or 0.001),
            reference="endoaxi1.dgibi:110-191, complet=faux",
        )
result.add_table(
    "accepted_history",
    run.artifact("history.csv"),
    history,
    columns="travel_mm,p,D,stress_Pa,spread_Pa,transverse_Pa",
    required=True,
)
run.publish(result)
