"""vibr6 — simply supported rod in external axial flow; divergence of complex modes."""

import numpy as np
import ufl
from agentfem import (
    dynamics,
    fields,
    mesh,
    models,
    operators,
    project,
    results,
    studies,
    verification,
)
from agentfem.results.output import attach_result_field_output
from basix.ufl import element
from mpi4py import MPI

run = project.current_run()
result = results.SimulationResult("vibr6")
L, R, E, nu, rho, fluid = 2.0, 0.010, 1.0e10, 0.0, 4000.0, 1000.0
A, I = np.pi * R**2, np.pi * R**4 / 4
added = fluid * A
n = 100
x = np.linspace(-L / 2, L / 2, n + 1)
domain = mesh.from_arrays(
    cells=np.column_stack([np.arange(n), np.arange(1, n + 1)]),
    coordinates=x[:, None] * np.array([1.0, 0.0, 0.0]),
    coordinate_element=ufl.Mesh(element("Lagrange", "interval", 1, shape=(3,))),
    comm=MPI.COMM_SELF,
)
model = models.create(study=studies.modal_solid(dimension=3), mesh=domain)
q = model.field(fields.vector_unknown(domain, dim=6, name="beam"))
axes = np.eye(3)
K = operators.euler_bernoulli_beam_operator(
    q.trial, q.test, frame=axes, rigidities=(E * A, E * I / (1 + nu), E * I, E * I)
)
M = operators.euler_bernoulli_mass_operator(
    q.trial, q.test, frame=axes, line_density=rho * A + added, polar_inertia=2 * (rho + fluid) * I
)

# Plane bending: leave Uz and Ry on the line, fix Uz only at both pins.
model.fix(q, location=lambda X: np.ones(X.shape[1], dtype=bool), components=(0, 1, 3, 5))
model.fix(q, location=lambda X: np.isclose(abs(X[0]), L / 2), components=(2,))
rest = model.step(target=q, K=K, M=M, modes=5)
speeds = np.arange(0.0, 121.0, 1.0)
scan = dynamics.axial_flow_spectrum(rest, speeds=speeds, added_mass=added)
bracket = scan.divergence_bracket(growth_floor=1.0e-10, frequency_tolerance=1.0e-5)
vcrit = float(bracket.mean())
result.add_quantity("at_rest", scan.rest.frequencies.tolist(), unit="Hz")
for i, mode in enumerate(scan.displacement.transpose(2, 0, 1), 1):
    shape = fields.vector_unknown(domain, dim=3, name=f"shape_{i}").value
    shape.x.array[:] = (mode / np.max(np.abs(mode))).ravel()
    result.add_field(shape.name, shape, unit="1", description="Normalized transverse mode at rest")

result.add_quantity("v_crit", vcrit, unit="m/s")
result.add_quantity("v_theory", np.pi / L * np.sqrt(E * I / added), unit="m/s")
result.add_quantity("bracket", bracket.tolist(), unit="m/s")
z = scan.frequencies
path = run.artifact("complex_modes.csv")
np.savetxt(
    path,
    np.column_stack((speeds, z.real, z.imag)),
    delimiter=",",
    comments="",
    header="speed_m_s,"
    + ",".join(f"{part}{j}_Hz" for part in ("Re", "Im") for j in range(1, z.shape[1] + 1)),
)
result.add_artifact("complex_modes", path)
result.add_verification(
    verification.report(
        verification.VerificationClaim.compare(
            name="v_crit",
            observable="v_crit",
            actual=vcrit,
            expected=25.0,
            relative_tolerance=float(np.nextafter(0.05, 0.0)),
            reference="vibr6.dgibi:337",
        )
    )
)
attach_result_field_output(result, run.artifact("at_rest.xdmf"), strict=True)
run.publish(result)
