"""CUB8 tension, BCC Zerilli–Armstrong at zero constitutive rate (SI)."""

import numpy as np
from agentfem import constitutive as c
from agentfem import (
    fields,
    mesh,
    models,
    project,
    solvers,
    steps,
    studies,
    units,
    verification,
)
from scipy.optimize import brentq

run = project.current_run()
L, w = 0.5, 0.01
end, dt = 0.0005, 0.00005
travel = 0.1 * end / 0.01
E, nu = 210.0e9, 0.3
dyg, k, grain, C5, n = 46.5e6, 695700.0, 0.001, 266.0e6, 0.289
# The reference explicitly sets dt0=0. Rate and temperature terms drop out.
yield0 = dyg + k / np.sqrt(grain)
plastic = np.r_[0.0, np.geomspace(1.0e-11, 0.025, 1024)]
flow = yield0 + C5 * plastic**n
law = c.J2TabulatedIsotropicHardening(
    young=E,
    poisson=nu,
    isotropic_hardening=c.TabulatedIsotropicHardening(plastic, flow),
)

# Original supports: both axial faces, a pin at P1 and a Y guide at P5.
domain = mesh.cuboid((0.0, 0.0, 0.0), (L, w, w), (50, 1, 1), cell_type="hexahedron")
model = models.create(
    mesh=domain,
    study=studies.static_solid(dimension=3, nonlinear=True),
    units=units.si(),
)
u = model.field(fields.displacement(domain))
model.material(law)
model.fix(u, on=mesh.face(domain, axis="x", value=0.0, tag=1), component=0)
model.fix(u, on=mesh.face(domain, axis="x", value=L, tag=2), component=0, value=travel)
model.fix(u, location=lambda x: np.all(np.isclose(x, 0.0), axis=0), components=(1, 2))
model.fix(
    u,
    location=lambda x: (
        np.isclose(x[0], 0.0) & np.isclose(x[1], 0.0) & np.isclose(x[2], w)
    ),
    component=1,
)
times = np.arange(1, 11) * dt
step = model.step(
    target=u,
    incrementation=steps.at(*(times / end)),
    quadrature_degree=2,
    progress=False,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-10,
        absolute_tolerance=1.0e-7,
        maximum_iterations=30,
        line_search="backtracking",
    ),
)
history = []
for fraction in times / end:
    step.solve(until=fraction)
    S = step.state.stress.values.reshape(-1, 3, 3)
    ep = step.state.equivalent_plastic_strain.values.ravel()
    # Validate the uniaxial identification of PEEQ with PE_xx.
    if (
        np.max(abs(S[:, 1:, :])) > 1.0
        or np.ptp(S[:, 0, 0]) > 1.0
        or np.ptp(ep) > 1.0e-10
    ):
        raise ValueError("Nonuniform response; uniaxial reference not admissible")
    history.append((S[:, 0, 0].max(), ep.max()))
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
s, p = np.array(history).T
eps = travel / L * times / end
ref_p = np.array(
    [
        brentq(lambda a, e=e: E * (e - a) - yield0 - C5 * a**n, 0.0, e, xtol=1.0e-16)
        for e in eps
    ]
)
ref_s = E * (eps - ref_p)
source = "zeril1.dgibi:126-289; static BCC, all ten stations"
limit = 1.0


# Percent differences at every time. Relative plastic error uses FE strain.
def maximum_errors(s, p, ref_s, ref_p):
    return 100 * np.max(abs(s - ref_s) / abs(ref_s)), 100 * np.max(abs(p - ref_p) / p)


ds, dp = maximum_errors(s, p, ref_s, ref_p)
claims = []
for key, val in (("stress_gap_max", ds), ("strain_gap_max", dp)):
    result.add_quantity(key, float(val), unit="%")
    claims.append(
        verification.VerificationClaim.compare(
            name=key,
            observable=key,
            actual=float(val),
            expected=0.0,
            absolute_tolerance=limit,
            reference=source,
        )
    )
result.add_verification(verification.report(*claims))
result.add_quantity("sigma_end", float(s[-1]), unit="Pa")
result.add_quantity("epsp_end", float(p[-1]), unit="1")
path = run.artifact("history.csv")
np.savetxt(
    path,
    np.column_stack((times, eps, s, p, ref_s, ref_p)),
    delimiter=",",
    header="s,strain,stress_Pa,plastic,reference_Pa,reference_plastic",
    comments="",
)
result.add_artifact("accepted_history", path, required=True)
run.publish(result)
