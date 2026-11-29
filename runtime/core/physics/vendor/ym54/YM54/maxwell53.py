"""Finite library discovery of SI Maxwell equations, not inference from units alone."""
import sympy as s, itertools as it, numpy as np, json, random
from pathlib import Path
P=Path(__file__).resolve().parent
D=json.loads((P/'catalog.json').read_text())
D={k:s.Matrix(v) for k,v in D.items()}; L=s.Matrix([0,1,0,0,0]); T=s.Matrix([0,0,1,0,0]); I=s.Matrix([0,0,0,1,0]); rho=I+T-3*L; J=I-2*L
E=D['Efield']; B=D['Bfield']; constants=['c','permittivity','permeability']; M=s.Matrix.hstack(*(D[k] for k in constants))
# Each term is classified by tensor and parity under spatial inversion.
ops={'divE':(E-L,'scalar_even'),'divB':(B-L,'scalar_odd'),'curlE':(E-L,'axial'),'curlB':(B-L,'polar'),'dtE':(E-T,'polar'),'dtB':(B-T,'axial'),'rho':(rho,'scalar_even'),'J':(J,'polar')}
terms=[]
for lhs in ['divE','divB','curlE','curlB']:
 for rhs in ops:
  if lhs==rhs or ops[lhs][1]!=ops[rhs][1]:continue
  candidates=[e for e in it.product(range(-3,4),repeat=3) if M*s.Matrix(e)==ops[lhs][0]-ops[rhs][0]]
  if candidates:
   e=min(candidates,key=lambda q:(sum(map(abs,q)),sum(x!=0 for x in q),q)); terms.append({'lhs':lhs,'rhs':rhs,'exponents':dict(zip(constants,e)),'equivalent_monomials_in_search':len(candidates)})
# No sources of odd scalar/axial current in this library. Choose conventional SI normalizations using supplied static laws.
a,b,d,f=s.symbols('a b d f'); eps,mu,c=s.symbols('epsilon_0 mu_0 c',positive=True)
# divE=a rho/eps; curlB=b mu J+d mu eps dtE; curlE=f dtB.
# continuity => -b+d*a=0; transverse wave speed c and eps*mu*c**2=1 => f*d=-1.
eqs=[a-1,b-1,d*a-b,f*d+1]; sol=s.solve(eqs,[a,b,d,f],dict=True); assert sol==[{a:1,b:1,d:1,f:-1}]
# With static laws but no continuity/wave constraints, coefficients not fixed.
assert s.solve(eqs[:2],[a,b,d,f],dict=True)==[{a:1,b:1}]
# Exact symbolic plane-wave checks for arbitrary integer directions (rational unit vectors).
rng=random.Random(53001); wave_count=0
for j in range(64):
 u,v=s.Rational(rng.randint(-9,9),10),s.Rational(rng.randint(-9,9),10); den=1+u*u+v*v
 n=s.Matrix([2*u/den,2*v/den,(1-u*u-v*v)/den]); k=s.Rational(rng.randint(1,10),rng.randint(1,8)); cv=s.Rational(rng.randint(1,9),rng.randint(1,5)); ep=s.Rational(rng.randint(1,9),rng.randint(1,5)); muv=1/(ep*cv**2)
 r=s.Matrix([rng.randint(-9,9) for _ in range(3)]); e=r-n*n.dot(r); h=n.cross(e)/cv; K=k*n; w=k*cv
 assert K.dot(e)==0 and K.dot(h)==0 and K.cross(e)==w*h and K.cross(h)==-muv*ep*w*e
 wave_count+=1
# Manufactured sourced fields: choose smooth potentials, differentiate with independently written operators.
x,y,z,t=s.symbols('x y z t'); coords=(x,y,z)
def grad(f):return s.Matrix([s.diff(f,q) for q in coords])
def div(v):return s.expand(sum(s.diff(v[i],coords[i]) for i in range(3)))
def curl(v):return s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
phi=x*y*t+z*z*t*t; A=s.Matrix([y*z*t*t,x*z*z*t,x*y*t**3]); e=-grad(phi)-A.diff(t); h=curl(A); r=eps*div(e); j=curl(h)/mu-eps*e.diff(t)
assert div(h)==0 and all(s.expand(q)==0 for q in curl(e)+h.diff(t)); assert s.expand(r.diff(t)+div(j))==0
# Independent numerical spectral differentiation on periodic superposition of transverse waves, c=eps=mu=1.
N=32; grid=np.arange(N)*2*np.pi/N; X=np.meshgrid(grid,grid,grid,indexing='ij'); nr=np.random.default_rng(53); modes=[]
for _ in range(12):
 k=nr.integers(-4,5,3); k[0]=k[0] or 1; w=np.linalg.norm(k); p=nr.normal(size=3); p-=k*np.dot(k,p)/w**2; b=np.cross(k,p)/w; phase=sum(k[i]*X[i] for i in range(3))+nr.uniform(0,2*np.pi); modes.append((w,p,b,phase))
freq=np.fft.fftfreq(N,1/N); ks=np.meshgrid(freq,freq,freq,indexing='ij')
def diff(a,axis):return np.fft.ifftn(1j*ks[axis]*np.fft.fftn(a)).real
def nd(v):return sum(diff(v[i],i) for i in range(3))
def nc(v):return np.stack([diff(v[2],1)-diff(v[1],2),diff(v[0],2)-diff(v[2],0),diff(v[1],0)-diff(v[0],1)])
res=[]; energies=[]
for time in np.linspace(0,4,21):
 E0=np.zeros((3,N,N,N));B0=E0.copy();Et=E0.copy();Bt=E0.copy()
 for w,p,b,phase in modes:
  ph=phase-w*time; co=np.cos(ph);si=w*np.sin(ph); E0+=p[:,None,None,None]*co;B0+=b[:,None,None,None]*co;Et+=p[:,None,None,None]*si;Bt+=b[:,None,None,None]*si
 res.append([float(np.max(np.abs(q))) for q in [nd(E0),nd(B0),nc(E0)+Bt,nc(B0)-Et]])
 energies.append(float(np.mean(np.sum(E0**2+B0**2,axis=0))/2))
summary={'status':'reconstructed_conditionally','candidate_terms':terms,'coefficients':{'gauss_E':1,'ampere_current':1,'displacement':1,'faraday':-1},'assumptions':['linear local first-order equations','homogeneous isotropic vacuum; parity symmetry; E,J polar, B axial; rho scalar','no magnetic charge/current','static electric Gauss and Ampere normalization in SI','local charge continuity','transverse wave speed c and epsilon0*mu0*c^2=1'],'constraints':[str(q) for q in eqs],'equations':['div(E)=rho/epsilon0','div(B)=0','curl(E)=-dt(B)','curl(B)=mu0*J+mu0*epsilon0*dt(E)'],'exact_plane_wave_controls':wave_count,'manufactured_sourced_control':True,'grid':N**3,'times':21,'spectral_max_residuals':np.max(res,axis=0).tolist(),'energy_relative_drift':float(np.max(np.abs(np.array(energies)/energies[0]-1))),'limits':['No unique derivation from units alone','No inference of physical constants or empirical laws','Manufactured source is a consistency test','ATLAS and CORE not executed']}
assert max(summary['spectral_max_residuals'])<1e-10 and summary['energy_relative_drift']<1e-12
(P/'maxwell_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
