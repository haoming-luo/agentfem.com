"""Biaxial stretching of a Q4 square, dual associated Drucker-Prager thresholds."""

from agentfem import (
    constitutive,
    fields,
    mesh,
    models,
    project,
    steps,
    studies,
    units,
    verification,
)

run = project.current_run()
L = 1.5
domain = mesh.rectangle((0.0, 0.0), (L, L), (1, 1), cell_type="quadrilateral")
model = models.create(
    study=studies.static_solid(dimension=2, assumption="plane_stress", nonlinear=True),
    mesh=domain,
    units=units.si(),
)
u = model.field(fields.displacement(domain))
# Abrupt post-yield drop, identical pressure slopes, H=0.
K = 4.1e6
eta, mu, KL = 0.441, 1.02, 3.56e6
law = model.material(
    constitutive.PlaneStressDruckerPrager(
        young=40000.0e6,
        poisson=0.21,
        pressure_slope=eta / mu,
        intercept=KL / mu,
        initial_intercept=K / mu,
    )
)
for i, axis in enumerate(("x", "y")):
    model.fix(
        u,
        on=mesh.face(domain, axis=axis, value=0.0, tag=2 * i + 1),
        component=i,
        name="fixed_" + axis,
    )
    model.fix(
        u,
        on=mesh.face(domain, axis=axis, value=L, tag=2 * i + 2),
        component=i,
        value=3.0e-4,
        name="loaded_" + axis,
    )
step = model.step(
    target=u, material=law, incrementation=steps.fixed(2), quadrature_degree=2, progress=False
)
step.solve(until=0.5)
first = step.response.cauchy_stress.values.copy()
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
ref = KL / (2.0 * eta + mu)
checks = []
for i, key in enumerate(["sxx", "syy"]):
    obs = float(step.response.cauchy_stress.values[0, i, i])
    result.add_quantity(key, obs / 1.0e6, unit="MPa")
    result.add_quantity(key + "_1", float(first[0, i, i]) / 1.0e6, unit="MPa")
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=obs / 1.0e6,
            expected=ref / 1.0e6,
            absolute_tolerance=1.0e-12 * ref / 1.0e6,
            reference="Ultimate surface; original final stress, 1e-10 percent",
        )
    )
result.add_verification(verification.report(*checks))
run.publish(result)
