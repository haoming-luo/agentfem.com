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
)
from scipy.optimize import brentq

run = project.current_run()
L, w = 0.5, 0.01
end, dt, count = 0.0005, 0.00005, 10
if not isinstance(count, int) or count < 1 or not 0 < dt < np.inf or not np.isclose(
    count * dt, end, rtol=1.0e-12, atol=0.0
):
    raise ValueError("Positive time intervals must span the full loading path.")
travel = 0.1 * end / 0.01
E, nu = 210.0e9, 0.3
dyg, k, grain, C5, n = 46.5e6, 695700.0, 0.001, 266.0e6, 0.289
# The reference explicitly sets dt0=0. Rate and temperature terms drop out.
yield0 = dyg + k / np.sqrt(grain)
# The relative error divides by plastic strain. An elastic station has no
# positive plastic root, even when it belongs to a valid tensile load path.
times = np.arange(1, count + 1) * dt
eps = travel / L * times / end
if not E * eps[0] > yield0:
    raise ValueError("The BCC percentage check requires yielding before the first sample.")
plastic = np.r_[0.0, np.geomspace(1.0e-11, 0.025, 1024)]
flow = yield0 + C5 * plastic**n
if E * (eps[-1] - plastic[-1]) > flow[-1]:
    raise ValueError("The final strain would exceed the tabulated BCC hardening range.")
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
model.pin(u, at=(0.0, 0.0, 0.0), components=("y", "z"), name="P1")
model.pin(u, at=(0.0, 0.0, w), components="y", name="P5")
# The CSV clock is in seconds. Only the fraction t/end drives the
# static solve; dt is not a constitutive rate parameter.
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
    S = step.state.stress.owned_values
    ep = step.state.equivalent_plastic_strain.owned_values.ravel()
    # Validate the uniaxial identification of PEEQ with PE_xx.
    if np.max(abs(S[:, 1:, :])) > 1.0 or np.ptp(S[:, 0, 0]) > 1.0 or np.ptp(ep) > 1.0e-10:
        raise ValueError("Nonuniform response; uniaxial reference not admissible")
    history.append((S[:, 0, 0].max(), ep.max()))
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
s, p = np.array(history).T
if not np.all(np.isfinite(p) & (p > 0.0)):
    raise ValueError("Relative BCC plastic-strain error requires positive finite PEEQ at every sample.")
ref_p = np.array(
    [brentq(lambda a, e=e: E * (e - a) - yield0 - C5 * a**n, 0.0, e, xtol=1.0e-16) for e in eps]
)
ref_s = E * (eps - ref_p)
source = "zeril1.dgibi:126-289; static BCC, all ten stations" if count == 10 else (
    f"Static BCC analytical solution, all {count} stations"
)
limit = 1.0


# Stress uses its reference as denominator; plastic strain uses the FE value.
ds = 100 * np.max(abs(s - ref_s) / abs(ref_s))
dp = 100 * np.max(abs(p - ref_p) / p)
for key, val in (("stress_gap_max", ds), ("strain_gap_max", dp)):
    result.add_quantity(key, float(val), unit="%")
    result.check_quantity(
        key,
        expected=0.0,
        absolute_tolerance=limit,
        reference=source,
    )
result.add_quantity("sigma_end", float(s[-1]), unit="Pa")
result.add_quantity("epsp_end", float(p[-1]), unit="1")
result.add_table(
    "accepted_history",
    run.artifact("history.csv"),
    np.column_stack((times, eps, s, p, ref_s, ref_p)),
    columns="s,strain,stress_Pa,plastic,reference_Pa,reference_plastic",
    required=True,
)
run.publish(result)
