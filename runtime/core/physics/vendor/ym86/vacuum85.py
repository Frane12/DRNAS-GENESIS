"""YM85: canonical oscillator, cutoff mode sums, blind extrapolation, shared integrals."""
import csv, json, itertools, math
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.integrate import quad
mp.mp.dps=65
root=Path(__file__).resolve().parent
h=mp.mpf('6.62607015e-34'); kb=mp.mpf('1.380649e-23'); c=mp.mpf('299792458'); hb=h/(2*mp.pi)
# Test a constant energy shift: finite sums, energy in units of hbar omega.
osc=[]
for x in [.03,.1,.3,1.,2.,5.,10.,30.,100.]:
    n=np.arange(5000,dtype=float); w=np.exp(-x*n); p=w/w.sum(); mean=float(n@p)
    for s in [0.,.5,1.25,3.]:
        v=np.exp(-x*(n+s)); p2=v/v.sum(); e=float((n+s)@p2)
        osc.append(dict(x=x,shift=s,mean=e,excitation=e-s,thermal_target=float(1/mp.expm1(x)),occupation_difference=float(np.max(abs(p-p2))),shift_residual=e-mean-s))
assert max(abs(a['shift_residual']) for a in osc)<1e-12
assert max(a['occupation_difference'] for a in osc)<1e-12
# Perfectly conducting plates. Raw zero point sums and bulk are computed separately.
# Dimensionless t=pi*s/a; q is wave-number in units pi/a.
# E a^3/(hbar*c) = pi^2/2 (sum' integral_n^infty q^2 R(t*q)dq - integral_0^infty q^3 R(t*q)dq).
# P a^4/(hbar*c) = -pi^2/2 (sum n^3 R(t*n) - integral q^3 R(t*q)dq), fixed physical s.
# Prime includes half-weight n=0. Smooth cutoff chosen externally.
def sums(t,p,tail=100):
    t=mp.mpf(str(t)); p=int(p)
    N=int(mp.ceil(mp.mpf(tail)**(mp.mpf(1)/p)/t))
    bulk=mp.gamma(mp.mpf(4)/p)/(p*t**4)
    S=mp.mpf('0'); E=mp.gamma(mp.mpf(3)/p)/(2*p*t**3)
    for n in range(1,N+1):
        x=t*n; r=mp.exp(-x**p); S+=n**3*r
        if p==1: F=r*(n*n/t+2*n/t**2+2/t**3)
        elif p==2: F=mp.sqrt(mp.pi)*mp.erfc(x)/(4*t**3)+n*r/(2*t**2)
        else: F=mp.gammainc(mp.mpf(3)/p,x**p,mp.inf)/(p*t**3)
        E+=F
    a=mp.pi**2/2
    return dict(t=float(t),p=p,N=N,raw_energy=float(a*E),bulk_energy=float(a*bulk),energy=float(a*(E-bulk)),raw_pressure_sum=float(a*S),bulk_pressure_sum=float(a*bulk),pressure=float(-a*(S-bulk)))
train=[.36,.30,.24,.19,.15,.12,.10]; hold=[.08,.06,.04,.025,.015]
rows=[dict(sums(t,p),split=split) for p in [1,2] for split,ts in [('train',train),('holdout',hold)] for t in ts]
# Confirm stability against truncation cutoff change, most cancellation-sensitive points.
cut_audit=[]
for p in [1,2]:
    x=sums(.015,p,100); y=sums(.015,p,130)
    cut_audit.append(dict(p=p,energy_diff=abs(x['energy']-y['energy']),pressure_diff=abs(x['pressure']-y['pressure'])))
# Autonomous finite grammar: choose zero/intercept plus up to 3 powers from 1..6,
# on both regulators independently. Compare leave-one-out error on TRAIN only.
fits=[]
for kind in ['energy','pressure']:
 for p in [1,2]:
    tr=[r for r in rows if r['p']==p and r['split']=='train']; te=[r for r in rows if r['p']==p and r['split']=='holdout']
    X=np.array([r['t'] for r in tr]); Y=np.array([r[kind] for r in tr]); T=np.array([r['t'] for r in te]); V=np.array([r[kind] for r in te]); candidates=[]
    for k in range(4):
      for powers in itertools.combinations(range(1,7),k):
        ex=(0,)+powers; A=X[:,None]**np.array(ex); B=T[:,None]**np.array(ex)
        co=np.linalg.lstsq(A,Y,rcond=None)[0]; errs=[]
        for i in range(len(X)):
            mask=np.arange(len(X))!=i; pred=A[i]@np.linalg.lstsq(A[mask],Y[mask],rcond=None)[0];errs.append(pred-Y[i])
        candidates.append(dict(powers=ex,coefficients=co.tolist(),loo_rmse=float(np.sqrt(np.mean(np.square(errs)))),holdout_rmse=float(np.sqrt(np.mean((B@co-V)**2))),limit=float(co[0])))
    candidates.sort(key=lambda x:(x['loo_rmse'],len(x['powers']),x['powers']))
    fits.append(dict(quantity=kind,p=p,best=candidates[0],all_candidates=candidates))
# Independent reference after model selection. Geometric series identity evaluated symbolically.
t=sp.symbols('t',positive=True);q=sp.symbols('q');r=q/(1-q)
for _ in range(3):r=sp.factor(q*sp.diff(r,q))
ser=sp.series(r.subs(q,sp.exp(-t))-6/t**4,t,0,6)
co=sp.limit(r.subs(q,sp.exp(-t))-6/t**4,t,0)
assert co==sp.Rational(1,120)
# The energy regulator series is related by integration or fixed-cutoff derivative; independent exact coefficient.
P=-mp.pi**2/240; E=-mp.pi**2/720
for f in fits:
 ref=float(E if f['quantity']=='energy' else P);f['reference']=ref;f['relative_limit_error']=abs(f['best']['limit']/ref-1)
assert max(f['relative_limit_error'] for f in fits)<1e-3
# Numerical pressure derivative at fixed dimensional s: compare energies a+/a- with cutoff varied accordingly.
# Dimensionless a=1, s=t/pi. Two-sided derivative, NOT new experimental data.
diff=[]
for p in [1,2]:
 t0=.1; d=1e-4; ep=sums(t0/(1+d),p)['energy']/(1+d)**3; em=sums(t0/(1-d),p)['energy']/(1-d)**3; numerical=-(ep-em)/(2*d); direct=sums(t0,p)['pressure'];diff.append(dict(p=p,derivative=numerical,direct=direct,abs_error=abs(numerical-direct)))
assert max(x['abs_error'] for x in diff)<1e-7
# Transfer from the YM84 blackbody integral. Independently evaluate ideal Lifshitz kernel.
prior=json.loads((root/'bb_results.json').read_text());I=mp.quad(lambda x:x**3/mp.expm1(x) if x else 0,[0,1,10,mp.inf]);
I84=prior['integral']; L=-I/(16*mp.pi**2)
assert abs(L-P)<mp.mpf('1e-55')
phys=[]
for a_nm in [50,100,200,500,1000,2000,5000]:
 a=mp.mpf(a_nm)*mp.mpf('1e-9'); Te=hb*c/(2*a*kb); pres=P*hb*c/a**4; u=mp.pi**2/15*(kb*Te)**4/(hb**3*c**3);phys.append(dict(a_nm=a_nm,pressure_Pa=float(pres),T_equivalent_K=float(Te),blackbody_u_J_m3=float(u),ratio=float(-pres/u)))
# Divergent free-space vacuum u (two polarizations) with same smooth regulators, at s = 1/kcut.
raw=[]
for s_nm in [100,50,20,10,5]:
 for p in [1,2]:
    s=mp.mpf(s_nm)*mp.mpf('1e-9');u0=hb*c/(2*mp.pi**2)*mp.gamma(mp.mpf(4)/p)/(p*s**4);raw.append(dict(s_nm=s_nm,p=p,regulated_vacuum_density_J_m3=float(u0)))
# Actual YM84 numerical integral and symbolic identity, not numerical proof of physics.
res=dict(oscillator=osc,mode_sums=rows,truncation_audit=cut_audit,extrapolation=fits,exact_exponential_pressure_series=str(ser),exact_difference_limit=str(co),reference_energy=float(E),reference_pressure=float(P),pressure_derivative_check=diff,shared_integral=dict(YM84=I84,YM85=float(I),difference=abs(I84-float(I)),Lifshitz_dimensionless_pressure=float(L)),physical_examples=phys,raw_vacuum_density=raw,limitations='Ideal parallel perfectly conducting infinite plates, zero T; hand-defined regulator and model grammar; theoretical numerical inputs, no experimental force data, no native CORE integration. Finite cavity pressure is not a measure of absolute vacuum density.')
(root/'results85.json').write_text(json.dumps(res,indent=2)+'\n');
with open(root/'mode_sums85.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('osc max shift error',max(abs(a['shift_residual']) for a in osc));print('cutoff tail',cut_audit); print('best fits',[(f['quantity'],f['p'],f['best'],f['relative_limit_error']) for f in fits]);print('series',ser,'pressure',P); print('derivative',diff);print('shared integral',I84,I);print('physical',phys)
