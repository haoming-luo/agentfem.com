"""Prestress the bar, impose a tip deflection and release. Check the return peak and period."""

import numpy as np
import ufl
from agentfem import (
    constraints,
    dynamics,
    fields,
    mesh,
    operators,
    problems,
    project,
    results,
    solvers,
    time,
    verification,
)

run = project.current_run()
result = results.SimulationResult("dyna_nl1")
L, E, A, mass = 1.0, 1.0e7, 1.0, 250.0
domain = mesh.from_arrays(
    cells=np.array([[0, 1]]), coordinates=np.array([[0.0], [L]]), cell_type="interval"
)
root = mesh.face(domain, axis="x", value=0.0)
tip = mesh.face(domain, axis="x", value=L)
dx = ufl.dx(domain=domain)
policy = solvers.NewtonSolverOptions(relative_tolerance=1.0e-10, absolute_tolerance=1.0e-7)

# Stage 1. Linear axial equilibrium with transverse motion fixed. Store ux and report N0.
x = fields.scalar_unknown(domain, name="Ux")
Kx = operators.from_ufl(E * A * x.trial.dx(0) * x.test.dx(0) * dx, name="axial_stiffness")
Fx = operators.from_ufl(500.0 * x.test * tip.measure, name="preload")
ux = problems.linear_system(Kx, Fx, unknown=x, constraints=[constraints.fixed(x, on=root)]).solve()
N0 = E * A * results.probe(ux, at=(L,)) / L
result.add_quantity("initial_tension", float(N0), unit="N")

# Stage 2. Both axial coordinates now fixed. All transverse DOFs prescribed; no unknowns.
# These four samples interpolate the prescribed static path; they are not
# dynamic increments and impose no velocity on the subsequent release.
t1, amplitude = 1.0e-10, 0.2
times = [0.0, 0.33 * t1, 0.66 * t1, t1]
values = [amplitude * t / t1 for t in times]
y = fields.scalar_unknown(domain, name="Uy")
y.value.interpolate(lambda X: amplitude * X[0] / L)

# Stage 3. Release the transverse tip. Freeze the prestrain ux' on the original
# 1 m reference interval; it supplies EA × ux' without remeshing to length L+ux.
# The original UX-only zero field is interpreted as zero velocity and acceleration.
internal = dynamics.transverse_bar_residual(y, axial_rigidity=E * A, initial_axial=ux)
inertia = operators.from_ufl(mass * y.trial * y.test * tip.measure, name="tip_mass")
dt, duration = 0.002, 0.27
step = time.nonlinear_newmark(
    y,
    mass=inertia,
    residual=internal,
    constraints=[constraints.fixed(y, on=root)],
    dt=dt,
    steps=round(duration / dt),
    initial_velocity=lambda X: 0.0 * X[0],
    initial_acceleration=lambda X: 0.0 * X[0],
    parameters=time.newmark(),
    solver_options=policy,
)
probe = results.probe_history("UY", at=(L,), unit="m")
step.run(history=[probe])
times.extend(t1 + frame["time"] for frame in step.history_records[1:])
values.extend(frame["UY"] for frame in step.history_records[1:])

# Same interpolation as the deck: sample at .252, .254, ..., .270 seconds.
samples = np.arange(252, 271, 2) / 1000.0  # observation clock independent of integration dt
if samples[0] < t1 or samples[-1] > times[-1]:
    raise ValueError("The release history must span the specified observation window.")
observed = np.interp(samples, times, values)
peak = int(np.argmax(observed))
result.add_quantity("fixed_axial_extension", float(results.probe(ux, at=(L,))), unit="m")
result.add_histories(times, {"UY": values}, units={"UY": "m"})
checks = []
for key, value, unit, target, tol in [
    ("amplitude", observed[peak], "m", 0.2, 0.001),
    ("period", samples[peak], "s", 0.2648, 0.005),
]:
    result.add_quantity(key, float(value), unit=unit)
    checks.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(value),
            expected=target,
            relative_tolerance=tol,
            reference="dyna_nl1.dgibi:113-144, complet = vrai",
        )
    )
result.add_verification(verification.report(*checks))
motion = fields.vector_unknown(domain, dim=3, name="U").value
# U is the transverse increment from the prestretched state. The total
# displacement adds the fixed axial field ux. Both interpolate linearly here.
with results.UnifiedXDMFTimeSeries(run.artifact("motion.xdmf")) as writer:
    for t, value in zip(times, values):
        motion.interpolate(lambda X, uy=value: np.vstack((0.0 * X[0], uy * X[0] / L, 0.0 * X[0])))
        writer.write_fields(t, motion)
writer.attach_to(result, units={"U": "m", "UMAG": "m"})
run.publish(result)
