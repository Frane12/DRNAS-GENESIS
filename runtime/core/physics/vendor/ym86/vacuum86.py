"""YM86: restricted symbolic constraint engine, exact rank/boost checks and numerical scales."""
import json, csv, itertools
from pathlib import Path
import sympy as s
import mpmath as mp
mp.mp.dps=60
root=Path(__file__).resolve().parent

def dump(o): return str(o)
# Symmetric covariant stress tensor in orthonormal Minkowski frame, metric -+++.
eta=s.diag(-1,1,1,1)
idx=list(itertools.combinations_with_replacement(range(4),2))
x=s.symbols('t0:10'); T=s.zeros(4)
for (i,j),v in zip(idx,x): T[i,j]=T[j,i]=v
J=[]
for i in range(1,4):
 b=s.zeros(4);b[0,i]=b[i,0]=1;J.append(b)
for i,j in itertools.combinations(range(1,4),2):
 b=s.zeros(4);b[i,j]=1;b[j,i]=-1;J.append(b)
assert all(b.T*eta+eta*b==s.zeros(4) for b in J)
A=s.linear_eq_to_matrix([q for b in J for q in b.T*T+T*b],x)[0]
trace=s.trace(eta*T);tr=s.linear_eq_to_matrix([trace],x)[0]
assert A.rank()==9 and A.col_join(tr).rank()==10
basis=A.nullspace()[0]; invariant=T.subs(dict(zip(x,basis)))
assert invariant in [eta,-eta]
# Compare four stress templates (unit positive energy except Casimir u=-1).
models={'Lorentz vacuum':s.diag(1,-1,-1,-1),'thermal radiation':s.diag(1,s.Rational(1,3),s.Rational(1,3),s.Rational(1,3)), '3-momentum cutoff EM':s.diag(1,s.Rational(1,3),s.Rational(1,3),s.Rational(1,3)), 'ideal Casimir plates':s.diag(-1,1,1,-3)}
stress={}
for name,M in models.items():
 stress[name]={'diagonal':[str(M[i,i]) for i in range(4)],'trace':str(s.trace(eta*M)),'lorentz_invariant':all(b.T*M+M*b==s.zeros(4) for b in J)}
# Separate bare Lambda and constant vacuum energy in normalized Friedmann equation.
# Last column is independent unknown Casimir amplitude, measured at multiple distances.
scales=[s.Rational(1,4),s.Rational(1,2),s.Rational(3,4),s.Integer(1),s.Integer(2)]
cosmo=s.Matrix([[a**-3,a**-4,1,1,0] for a in scales]);cas=s.Matrix([[0,0,0,0,-s.Rational(1,d**4)] for d in [1,2,3,4]])
B=cosmo.col_join(cas); null=B.nullspace(); assert B.rank()==4 and null==[s.Matrix([0,0,-1,1,0])]
params=s.Matrix([s.Rational(3153,10000),s.Rational(921,10**7),s.Rational(6847,10000),0,1]); trials=[]
for d in [0,1,-1,10**12,-10**12,10**60,-10**60,10**120,-10**120]:
 shifted=params+d*null[0]; assert B*params==B*shifted
 trials.append({'shift':str(d),'exact_equal':True})
# Which measurements break the degeneracy? Candidate hypothetical rows are supplied; no experiment claims.
options={'more expansion data':s.Matrix([[s.Rational(5,4)**-3,s.Rational(5,4)**-4,1,1,0]]),'more ideal Casimir force':s.Matrix([[0,0,0,0,-s.Rational(1,5**4)]]),'known change in vacuum density (difference only)':s.Matrix([[0,0,0,0,0]]),'hypothetical independent bare term':s.Matrix([[0,0,1,0,0]]),'hypothetical independent absolute vacuum term':s.Matrix([[0,0,0,1,0]])}
options={name:{'rank':B.col_join(M).rank(),'nullity':5-B.col_join(M).rank()} for name,M in options.items()}
# Dimensions M,L,T,Theta, exponent search on prescribed grammar.
D={'hbar':(1,2,-1,0),'c':(0,1,-1,0),'G':(-1,3,-2,0),'Lambda':(0,-2,0,0),'kB':(1,2,-2,-1)}
grammars=[('Planck_density',['hbar','c','G'],(1,-1,-2,0)),('cosmological_density',['c','G','Lambda'],(1,-1,-2,0)),('Planck_length',['hbar','c','G'],(0,1,0,0)),('cosmological_length',['Lambda'],(0,1,0,0)),('quantum_curvature_ratio',['hbar','c','G','Lambda'],(0,0,0,0))]
# Solve the dimension constraints exactly; for dimensionless use a primitive integer null vector.
unit_results={}
for name,keys,target in grammars:
 mat=s.Matrix.hstack(*[s.Matrix(D[k]) for k in keys]); nvec=mat.nullspace(); solution=mat.gauss_jordan_solve(s.Matrix(target))[0]
 if name=='quantum_curvature_ratio':
  b=nvec[0]; b=b* s.ilcm(*[v.q for v in b]); b=b/s.igcd(*list(b)); b=b if next(v for v in b if v)!=0 and next(v for v in b if v)>0 else -b
  solution=b
 assert mat*solution==s.Matrix(target)
 unit_results[name]={k:str(v) for k,v in zip(keys,solution) if v}
# numerical scale using Planck 2018 baseline, not a new fit
c=mp.mpf('299792458');h=mp.mpf('6.62607015e-34');hb=h/(2*mp.pi);kb=mp.mpf('1.380649e-23');G=mp.mpf('6.67430e-11');Mpc=mp.mpf('3.0856775814913673e22')
H=mp.mpf('67.36')*1000/Mpc;Om=mp.mpf('0.6847'); lam=3*Om*H**2/c**2; u=lam*c**4/(8*mp.pi*G); ell=mp.sqrt(hb*G/c**3); up=c**7/(hb*G**2); ac=(mp.pi**2*hb*c/(240*u))**mp.mpf('.25'); temp=hb*c/(2*ac*kb)
# EM zero point cutoff: 2 polarizations * hbar*c*k/2 integrated over d^3k/(2pi)^3.
reg=[]
for p in [1,2,4,8]:
 integral=mp.quad(lambda q:q**3*mp.exp(-q**p),[0,1,mp.inf]); analytic=mp.gamma(mp.mpf(4)/p)/p
 assert abs(integral-analytic)<mp.mpf('1e-45')
 density=hb*c/(2*mp.pi**2*ell**4)*integral
 reg.append({'p':p,'moment':float(integral),'u_at_planck_length_J_m3':float(density),'ratio_to_u_lambda':float(density/u),'w_mode_stress':1/3})
# Exact ambiguity in the cutoff calculation: changing regulator and length can make same regulated density.
# Casimir pressure for selected gaps, including a matching magnitude. Not physical identification.
rows=[]
for a in [mp.mpf('1e-7'),mp.mpf('1e-6'),mp.mpf('1e-5'),mp.mpf('1e-4'),ac,mp.mpf('1e-3')]:
 P=-mp.pi**2*hb*c/(240*a**4); U=P/3
 rows.append({'a_m':float(a),'P_normal_Pa':float(P),'u_casimir_J_m3':float(U),'abs_P_over_u_lambda':float(abs(P)/u)})
# Numeric contrast: Lorentz-invariant zero-point stress does not follow from a spatial momentum cutoff.
assert all(r['w_mode_stress']==1/3 for r in reg)
result={'stress_constraints':{'unknowns':10,'rank':A.rank(),'nullity':len(A.nullspace()),'basis':str(invariant),'rank_with_tracelessness':A.col_join(tr).rank(),'models':stress},'identifiability':{'rows':B.rows,'unknowns':['matter','radiation','bare_Lambda_normalized','vacuum_normalized','Casimir_amplitude'],'rank':B.rank(),'nullspace':[str(v) for v in null[0]],'exact_shift_tests':trials,'candidate_measurements':options},'dimensional_grammar':unit_results,'reference':{'H0_km_s_Mpc':67.36,'Omega_Lambda':0.6847,'Lambda_m_minus2':float(lam),'u_Lambda_J_m3':float(u),'Planck_length_m':float(ell),'Planck_density_J_m3':float(up),'ratio_Planck_density':float(up/u),'log10_ratio':float(mp.log10(up/u)),'matching_pressure_gap_m':float(ac),'formal_T_K':float(temp),'Lambda_lP_squared':float(lam*ell**2),'energy_scale_eV':float((u*(hb*c)**3)**mp.mpf('.25')/mp.mpf('1.602176634e-19'))},'regulators':reg,'casimir_scales':rows}
(root/'results86.json').write_text(json.dumps(result,indent=2)+'\n')
with (root/'casimir_scales86.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(json.dumps(result,indent=2))
