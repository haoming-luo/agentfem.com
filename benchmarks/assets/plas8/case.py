"""Cast3M plas8 full run: imposed-displacement bending of an ideal J2 DKT shell."""

from agentfem import (
    amplitudes,
    constitutive,
    mesh,
    models,
    operators,
    project,
    solvers,
    steps,
    studies,
    units,
    verification,
)

run = project.current_run()

# Geometry and Cast3M DALL alternating triangular split; SI units.
length, width, thickness = 10.0, 1.0, 1.0
domain = mesh.rectangular_surface(
    (0.0, 0.0, 0.0), (length, width, 0.0), (20, 2), diagonal="alternate_j"
)
model = models.create(
    study=studies.static_solid(dimension=3, assumption="shell", nonlinear=True),
    mesh=domain,
    units=units.si(),
)
sigma_y = 100.0e6
model.material(
    constitutive.J2LinearIsotropicHardening(
        young=210.0e9, poisson=0.0, yield_stress=sigma_y, hardening_modulus=0.0
    )
)
shell = operators.plastic_shell(model, interpolation="DKT", thickness=thickness, layers=7)

# The original support leaves Rx free. The far edge reaches Uz = 0.1 m.
root = mesh.face(domain, axis="x", value=0.0, tag=1)
tip = mesh.face(domain, axis="x", value=length, tag=2)
model.fix(shell.displacement, on=root, components=("x", "y", "z"), name="support")
model.fix(shell.rotation, on=root, components=("y", "z"), name="root_rotation")
drive = model.fix(shell.displacement, on=tip, component="z", value=0.1, name="tip")

step = model.step(
    target=shell,
    amplitude=amplitudes.ramp(),
    duration=0.5,
    incrementation=steps.fixed(50),
    solver_options=solvers.newton(absolute_tolerance=1.0e-3, relative_tolerance=1.0e-10),
)
result = step.solve_result(output=run.artifact("series.xdmf"), strict_output=True)

# Original end-force check against the fully plastic asymptotic limit.
force = step.reaction(drive)
limit = sigma_y * thickness**2 * width / (4 * length)
result.add_quantity("F_end", force, unit="N")
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="limit_force",
            observable="F_end",
            actual=force,
            expected=limit,
            absolute_tolerance=0.085 * limit,
            reference="plas8.dgibi:178-202, full calculation",
        )
    )
)
run.publish(result)
