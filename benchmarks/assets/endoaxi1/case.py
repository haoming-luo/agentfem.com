"""Axisymmetric cylinder, Z tension. Short undamaged branch, not a damage evolution test."""
import numpy as np
from agentfem import constitutive, fields, mesh, models, project, solvers, steps, studies, units, verification

run = project.current_run()
width, length = .003, .030
# Meridian (r,z): width is radius; stress order r,theta,z.
axial = 2  # axial stress index; vertical displacement component is 1 in both studies
domain = mesh.rectangle((0.,0.), (width,length), (1,3), cell_type="quadrilateral")
# All integration points and the first-point gauge must be on this one rank.
if domain.comm.size != 1:
    raise ValueError("The first-point gauge and the damage-threshold check require a serial run.")
model = models.create(study=studies.static_solid(dimension=2, assumption="axisymmetric", nonlinear=True),
                      mesh=domain, units=units.si())
u = model.field(fields.displacement(domain,degree=2))

# Original total strain vs stress (yield onward); provide plastic strain to J2.
E, nu, onset = 74020.e6, .3, .03
eps = np.array([.0047285,.0076066,.0089226,.010533,.014011,.019096,.026081,.034654,
                .045828,.060813,.072835,.083328,.095526,.10691,.11808,.12784,.13891,
                .14936,.15700,.16746,.17720,.18946,.19860,.20703,.21607,.22802,.23685,.24919,.26083])
stress = 1.e6*np.array([350,370.59,379.18,387.37,400.52,414.22,427.94,440.69,
    453.63,467.26,476.30,483.24,490.46,496.56,502.06,506.53,511.28,515.51,518.45,
    522.29,525.71,529.81,532.73,535.33,538.03,541.47,543.92,547.23,550.24])
plastic = eps - stress/E
plastic[0] = 0.  # exact initial yield despite rounded first coordinate
metal = model.material(constitutive.J2TabulatedIsotropicHardening(
    young=E, poisson=nu, isotropic_hardening=constitutive.TabulatedIsotropicHardening(plastic,stress)))

# Zero normal displacement on the symmetry edge and base; top slides freely.
travel_mm = np.array([.13,.16,.50])
model.fix(u,on=mesh.face(domain,axis="x",value=0.,tag=1),component=0)
model.fix(u,on=mesh.face(domain,axis="y",value=0.,tag=2),component=1)
model.fix(u,on=mesh.face(domain,axis="y",value=length,tag=3),component=1,value=travel_mm[-1]*1.e-3)
factors = travel_mm/travel_mm[-1]
step = model.step(target=u,material=metal,incrementation=steps.at(*factors),quadrature_degree=4,
    progress=False,solver_options=solvers.newton(relative_tolerance=1.e-10,absolute_tolerance=1.e-7))
history = []
for travel, load in zip(travel_mm,factors):
    step.solve(until=load)
    S = step.state.stress.values.reshape(-1,3,3)
    P = step.state.equivalent_plastic_strain.values.ravel()
    # Only S and P are solved. D=0 is inferred from EVERY point remaining
    # below damage onset. Stop before reporting a station outside this branch.
    if not np.isfinite(P).all() or P.max() >= onset:
        raise ValueError("Outside the undamaged branch; use a coupled damage law.")
    undamaged_D = 0.
    axial_stress = S[:, axial, axial]  # first integration point + uniformity checks
    history.append([travel,P[0],undamaged_D,axial_stress[0],np.ptp(axial_stress),
                    np.max(abs(S[:,0,0]))])
result = step.solve_result(output=run.artifact("final.xdmf"),strict_output=True)

result.metadata["damage_source"] = {
    "D": "inferred_zero_below_onset", "PEEQ_limit": onset,
    "max_final_PEEQ": float(P.max()), "evolution_solved": False,
}
# Read the reference stations by imposed travel (mm), not by row number.
checks = []
stations = {0.16: (0.000546,0.,354300000.), 0.50: (0.0112694,0.,407984000.)}
for i,(travel,reference) in enumerate(stations.items(),1):
    row = np.flatnonzero(np.isclose(travel_mm, travel, atol=1.e-12, rtol=0.)).item()
    for key,column,unit,expected in zip(("p","D","s"),(1,2,3),("1","1","Pa"),reference):
        tag = f"{key}_{i}"
        actual = float(history[row][column])
        result.add_quantity(tag,actual,unit=unit)
        checks.append(verification.VerificationClaim.compare(name=tag, observable=tag, actual=actual,
            expected=float(expected),absolute_tolerance=.05*(abs(expected) or .001),reference="endoaxi1.dgibi:110-191, complet=faux"))
result.add_verification(verification.report(*checks))
path = run.artifact("history.csv")
np.savetxt(path,history,delimiter=",",header="travel_mm,p,D,stress_Pa,spread_Pa,transverse_Pa",comments="")
result.add_artifact("accepted_history",path,required=True)
run.publish(result)
