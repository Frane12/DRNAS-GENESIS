import itertools as it, math, json, csv
from collections import defaultdict,Counter
import sympy as s
# M,L,T,I,Theta; temperature is independent, angle dimensionless.
raw='''hbar 1 2 -1 0 0
c 0 1 -1 0 0
G -1 3 -2 0 0
a 0 1 0 0 0
Lbox 0 1 0 0 0
t0 0 2 0 0 0
gap 1 2 -2 0 0
sigma 1 0 -2 0 0
rho 1 -1 -2 0 0
mass 1 0 0 0 0
momentum 1 1 -1 0 0
frequency 0 0 -1 0 0
time 0 0 1 0 0
wavelength 0 1 0 0 0
force 1 1 -2 0 0
power 1 2 -3 0 0
pressure 1 -1 -2 0 0
area 0 2 0 0 0
volume 0 3 0 0 0
velocity 0 1 -1 0 0
acceleration 0 1 -2 0 0
charge 0 0 1 1 0
current 0 0 0 1 0
voltage 1 2 -3 -1 0
Efield 1 1 -3 -1 0
Bfield 1 0 -2 -1 0
flux 1 2 -2 -1 0
permittivity -1 -3 4 2 0
permeability 1 1 -2 -2 0
resistance 1 2 -3 -2 0
capacitance -1 -2 4 2 0
inductance 1 2 -2 -2 0
kB 1 2 -2 0 -1
temperature 0 0 0 0 1
entropy 1 2 -2 0 -1
thermal_conductivity 1 1 -3 0 -1
diffusivity 0 2 -1 0 0
viscosity 1 -1 -1 0 0
mass_density 1 -3 0 0 0
cross_section 0 2 0 0 0
energy 1 2 -2 0 0
torque 1 2 -2 0 0
photoelectric_work 1 2 -2 0 0
potential 1 2 -2 0 0
angular_momentum 1 2 -1 0 0
action 1 2 -1 0 0
angular_frequency 0 0 -1 0 0
vorticity 0 0 -1 0 0
hubble_rate 0 0 -1 0 0
scattering_rate 0 0 -1 0 0
wave_number 0 -1 0 0 0
curvature 0 -1 0 0 0
rydberg_wavenumber 0 -1 0 0 0
moment_of_inertia 1 2 0 0 0
spring_constant 1 0 -2 0 0
surface_energy 1 0 -2 0 0
jerk 0 1 -3 0 0
snap 0 1 -4 0 0
specific_energy 0 2 -2 0 0
gravitational_potential 0 2 -2 0 0
specific_power 0 2 -3 0 0
surface_mass_density 1 -2 0 0 0
linear_mass_density 1 -1 0 0 0
number_density 0 -3 0 0 0
quantum_probability_density 0 -3 0 0 0
surface_number_density 0 -2 0 0 0
cosmological_constant 0 -2 0 0 0
spacetime_curvature 0 -2 0 0 0
mass_flow 1 0 -1 0 0
volume_flow 0 3 -1 0 0
compressibility -1 1 2 0 0
bulk_modulus 1 -1 -2 0 0
shear_modulus 1 -1 -2 0 0
energy_density 1 -1 -2 0 0
kinematic_viscosity 0 2 -1 0 0
circulation 0 2 -1 0 0
energy_flux 1 0 -3 0 0
radiance 1 0 -3 0 0
heat_capacity 1 2 -2 0 -1
specific_heat 0 2 -2 0 -1
thermal_expansion 0 0 0 0 -1
thermal_resistance -1 -2 3 0 1
thermal_conductance 1 2 -3 0 -1
stefan_boltzmann 1 0 -3 0 -4
resistivity 1 3 -3 -2 0
conductivity -1 -3 3 2 0
conductance -1 -2 3 2 0
charge_density 0 -3 1 1 0
surface_charge_density 0 -2 1 1 0
electric_displacement 0 -2 1 1 0
electric_dipole 0 1 1 1 0
magnetic_dipole 0 2 0 1 0
magnetization 0 -1 0 1 0
magnetic_field_strength 0 -1 0 1 0
current_density 0 -2 0 1 0
polarizability -1 0 4 2 0
coulomb_constant 1 3 -4 -2 0
magnetic_flux_quantum 1 2 -2 -1 0
mobility -1 0 2 1 0
vector_potential 1 1 -2 -1 0
scattering_length 0 1 0 0 0
reduced_compton_length 0 1 0 0 0
bohr_radius 0 1 0 0 0
mean_free_path 0 1 0 0 0
scattering_amplitude 0 1 0 0 0
probability_current 0 -2 -1 0 0
relaxation_time 0 0 1 0 0
surface_gravity 0 1 -2 0 0
lattice_cutoff_momentum 1 1 -1 0 0
spectral_energy_density 1 -1 -1 0 0'''
D={x[0]:tuple(map(int,x[1:])) for x in map(str.split,raw.splitlines())}; names=list(D); n=len(names); A=s.Matrix([D[k] for k in names]).T
# meet in middle: signed monomials of at most 2 distinct factors, powers 1,2
b=defaultdict(list)
for k in (1,2):
 for ids in it.combinations(range(n),k):
  for es in it.product((-2,-1,1,2),repeat=k):
   d=tuple(sum(D[names[i]][j]*e for i,e in zip(ids,es)) for j in range(5)); b[d].append(tuple(zip(ids,es)))
R=set()
for d,ls in b.items():
 if d>tuple(-x for x in d):continue
 for a in ls:
  for z in b.get(tuple(-x for x in d),[]):
   if set(i for i,e in a)&set(i for i,e in z):continue
   q=tuple(sorted(a+z)); g=math.gcd(*(e for i,e in q)); q=tuple((i,e//g*(1 if q[0][1]>0 else -1)) for i,e in q); R.add(q)
R=sorted(R,key=lambda q:(len(q),sum(abs(e) for i,e in q),q)); assert all(all(sum(D[names[i]][j]*e for i,e in q)==0 for j in range(5)) for q in R)
def fmt(q):return ' * '.join(names[i]+('^'+str(e) if e!=1 else '') for i,e in q)
# mark decomposable into two shorter relations (disjoint supports only)
S=set(R)
def reducible(q):
 for k in range(2,len(q)-1):
  for ix in it.combinations(range(len(q)),k):
   a=tuple(q[i] for i in ix); z=tuple(q[i] for i in range(len(q)) if i not in ix)
   if all(sum(D[names[i]][j]*e for i,e in a)==0 for j in range(5)):return True
 return False
with open('relations.csv','w') as f:
 w=csv.writer(f);w.writerow(['id','relation_equals_dimensionless','factors','disjoint_decomposable','exponents_json']);
 for i,q in enumerate(R):w.writerow([i+1,fmt(q),len(q),reducible(q),json.dumps({names[j]:e for j,e in q})])
# exact nullspace, not claim all candidates independent
basis=[{k:str(v[i]) for i,k in enumerate(names) if v[i]} for v in A.nullspace()]
# test known relations from independently specified expected exponent vectors
controls=[{'hbar':1,'frequency':1,'gap':-1},{'mass':1,'c':2,'gap':-1},{'permittivity':1,'permeability':1,'c':2},{'kB':1,'temperature':1,'gap':-1},{'G':1,'hbar':1,'c':-3,'a':-2}]
assert all(A*s.Matrix([q.get(k,0) for k in names])==s.zeros(5,1) for q in controls)
summary=dict(variables=n,rank=A.rank(),nullity=n-A.rank(),relations=len(R),by_support=dict(Counter(len(q) for q in R)),decomposable=sum(map(reducible,R)),basis=basis,controls=controls,dimensions=D)
json.dump(summary,open('summary.json','w'),indent=2); print({k:v for k,v in summary.items() if k not in ('basis','dimensions','controls')},flush=True)
