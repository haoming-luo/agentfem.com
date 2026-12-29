"""Preston–Tonks–Wallace, default short static test (SI, fixed temperature)."""

import numpy as np
from agentfem import (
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
from agentfem.constitutive import PressureScaledVoceJ2
from scipy.optimize import brentq

run = project.current_run()
L, w = 0.5, 0.001
# Four prescribed stations. Time sets the stroke; the short PTW limit has
# no rate or temperature scan. P=0 denotes the PTW shape parameter, not
# hydrostatic pressure: the pressure correction below remains active.
count, dt = 4, 1.0e-5
end = count * dt
travel = 0.1 * end / 5.0e-4
E, nu = 210.0e9, 0.3
sat, initial, tau, gp = 0.00055, 0.0001, 0.025, 3.0
law = PressureScaledVoceJ2(
    young=E,
    poisson=nu,
    initial_ratio=initial,
    saturation_ratio=sat,
    hardening_ratio=tau,
    pressure_slope=gp,
)

# The published percentage error divides by the FE plastic strain.
# On this ramp every sampled state must be plastic, including the first one.
G = E / (2 * (1 + nu))
if E * travel / (L * count) <= G * initial:
    raise ValueError("PTW plastic-strain comparison requires yielding before the first station.")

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
step = model.step(
    target=u,
    duration=end,
    time_unit="s",
    incrementation=steps.fixed(count),
    quadrature_degree=2,
    material_points=(results.material_point("gp", cell=0),),
    progress=False,
    solver_options=solvers.newton(
        relative_tolerance=1.0e-13,
        absolute_tolerance=1.0e-10,
        maximum_iterations=30,
        line_search="basic",
    ),
)
result = step.solve_result(output=run.artifact("final.xdmf"), strict_output=True)
times = result.histories["gp.S"].abscissa
np.testing.assert_allclose(times, np.arange(1, count + 1) * dt)
eps = times / end * travel / L
s = result.histories["gp.S"].values[:, 0, 0]
# PE[0] is signed axial plastic strain at cell 0, point 0, not PEEQ.
p = result.histories["gp.PE"].values[:, 0]
# Independent 1D equilibrium under zero transverse stress: tr(e)=(1-2nu)*(eps-p).
if np.any(p <= 0.0):
    raise ValueError("PTW relative plastic-strain error is undefined for an elastic station.")
ref_p = np.array(
    [
        brentq(
            lambda a, e=e: (
                E * (e - a) - G * (sat - (sat - initial) * np.exp(-tau * a / (sat - initial)))
            ),
            0.0,
            e,
            xtol=1.0e-18,
        )
        for e in eps
    ]
)
elastic = eps - ref_p
ref_s = E * elastic / (1 + 2 * (1 + nu) * gp * elastic * np.cbrt(1 + (1 - 2 * nu) * elastic) / 3)
source = "preston1.dgibi:193-439, complet=faux, zero-rate limit; all four stations"
limit = 0.05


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
