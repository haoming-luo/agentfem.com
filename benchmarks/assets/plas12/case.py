"""plas12: restrained uniform heating, axisymmetric continuum equivalent of axial pipe response."""

import numpy as np
from agentfem import (
    constitutive,
    eigenstrains,
    fields,
    mesh,
    models,
    project,
    results,
    solvers,
    steps,
    studies,
    units,
)

run = project.current_run()

# Working input (not the inverted radius/thickness in the original comment).
L, R, h = 1.0, 0.100, 0.010
A = np.pi * (R**2 - (R - h) ** 2)
study = studies.static_solid(dimension=2, assumption="axisymmetric", nonlinear=True)
axial_cells = 10
gauge_length = L / axial_cells  # whole first axial band at the constrained end
domain = mesh.rectangle((R - h, 0.0), (R, L), (1, axial_cells), cell_type="quadrilateral")
ends = [mesh.face(domain, axis="y", value=z, tag=i) for i, z in enumerate((0.0, L), 1)]
u = fields.displacement(domain, degree=1)

# Engineering tension data in MPa vs total strain. Temperature scales the
# full curve and its initial elastic slope. Alpha is secant from 0 deg C.
knots = np.array([0.0, 200.0, 400.0, 600.0, 800.0])
scale = np.array([1.0, 0.8, 0.6, 0.4, 0.2])
alpha = 8.0e-6 * np.array([10.4, 11.9, 13.0, 13.8, 14.25])
e = np.array([0.0, 0.001785, 0.00386, 0.00701, 0.00984, 0.0132, 0.0167, 0.0259, 0.0491, 0.0994])
s = np.array([0.0, 350.23, 470.05, 553.73, 610.14, 635.94, 663.59, 717.97, 795.39, 877.42])

# Eight rate-independent equilibria, not seconds or a transient heat solve.
# Both ends have Uz=0; Ur is free. Each stage uses the total free strain
# from 0 deg C, not an increment times the current expansion coefficient.
temperatures_C = np.arange(100.0, 801.0, 100.0)
reference_K = 273.15
if not (knots[0] <= temperatures_C.min() and temperatures_C.max() <= knots[-1]):
    raise ValueError("Temperature outside the supplied material curves.")
# A new property table and thermal load are declared at each station.
# The mesh, displacement and integration rule stay fixed. Only committed
# plastic strain and its equivalent value pass through the J2 state API.
accepted = None
history = []
for T in temperatures_C:
    # Convert the temperature-scaled tensile data from total to plastic strain.
    a = np.interp(T, knots, alpha)
    stress = 1.0e6 * s[1:] * np.interp(T, knots, scale)
    E = stress[0] / e[1]
    p = e[1:] - stress / E
    p[0] = 0.0
    model = models.create(study=study, mesh=domain, units=units.si())
    model.field(u)
    metal = model.material(
        constitutive.J2TabulatedIsotropicHardening(
            young=E,
            poisson=0.3,
            isotropic_hardening=constitutive.TabulatedIsotropicHardening(p, stress),
        )
    )
    for face in ends:
        model.fix(u, on=face, component=1)
    model.eigenstrain(
        eigenstrains.thermal(
            reference_K + T, thermal_expansion=a, reference_temperature=reference_K
        )
    )
    step = model.step(
        target=u,
        material=metal,
        quadrature_degree=2,
        progress=False,
        incrementation=steps.fixed(1),
        solver_options=solvers.newton(relative_tolerance=1.0e-10, absolute_tolerance=1.0e-6),
    )
    if accepted is not None:
        step.state.restore(accepted)
    step.solve()
    accepted = step.state.snapshot()

    # Stress axes are (r,theta,z). Average Szz over the first axial band
    # with volume weights J*w*2*pi*r; multiply by the full annulus area.
    points = step.state.stress
    r, z = points.owned_physical_points.reshape(-1, 2).T
    S = points.owned_values
    Szz = S[:, 2, 2]
    section = z < gauge_length
    weights = points.owned_physical_weights(multipliers=2 * np.pi * r)
    axial = results.weighted_field_statistics(
        Szz[section],
        weights[section],
        location="first_axial_band",
        representation="integration_points",
        comm=domain.comm,
    )
    # The area comparison uses |force|. Check the sign before taking the magnitude:
    # the constrained pipe must be in compression at each positive heating station.
    force = A * axial.mean
    if T > 0.0 and not force < 0.0:
        raise ValueError(f"Expected axial compression during restrained heating at {T:g} °C.")
    # Benchmark reference: direct interpolation in total strain on the same
    # tensile data, independent of the FE integration but not a second experiment.
    reference = (1.0 - T / 1000.0) * np.interp(a * T, e, s)
    history.append(
        (
            T,
            a * T,
            force,
            abs(force) / A / 1.0e6,
            reference,
            step.state.equivalent_plastic_strain.values.mean(),
            np.max(abs(S[:, :2, :])) / 1.0e6,
            np.ptp(Szz) / 1.0e6,
        )
    )

# Cast3M compares the trapezoidal area of eight nonzero-temperature points.
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
T, eps, force, sigma, ref, peeq, lateral, spread = np.array(history).T
area = float(np.trapezoid(sigma, eps))
target = float(np.trapezoid(ref, eps))
result.add_quantity("curve_area", area, unit="MPa")
result.add_quantity("reference_curve_area", target, unit="MPa")
result.add_quantity("max_lateral_stress", float(lateral.max()), unit="MPa")
result.add_quantity("max_axial_stress_range", float(spread.max()), unit="MPa")
result.add_histories(
    T,
    {
        "free_strain": eps,
        "axial_force": force,
        "abs_stress": sigma,
        "tension_interpolation": ref,
        "equivalent_plastic_strain": peeq,
    },
    units={
        "free_strain": "1",
        "axial_force": "N",
        "abs_stress": "MPa",
        "tension_interpolation": "MPa",
        "equivalent_plastic_strain": "1",
    },
    abscissa_name="temperature",
    abscissa_unit="degC",
)
result.check_quantity(
    "curve_area",
    name="area",
    expected=target,
    absolute_tolerance=0.0055 * target,
    reference="plas12.dgibi:157-202 (axial equivalent, not TUYA)",
)
result.add_table(
    "history",
    run.artifact("history.csv"),
    history,
    columns="T_degC,free_strain,axial_force_N,abs_stress_MPa,reference_MPa,PEEQ,lateral_max_MPa,axial_range_MPa",
)
run.publish(result)
