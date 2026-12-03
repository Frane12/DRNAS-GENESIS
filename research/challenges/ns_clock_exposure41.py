#!/usr/bin/env python3
"""CLOCK38 x EXPOSURE40: analytic threshold arithmetic and finite bridge controls.
No external evidence is accepted as a PDE certificate; strong-data status UNKNOWN.
"""
import argparse, json, math
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

SIG=Q(27,20); NU=Q(1,4)
WE={0:Q(1441733,583200),2:Q(1,5),4:Q(-400,729),6:Q(-3,40),8:Q(445,1458)}
WZ={0:Q(1628860057,212576400),2:Q(4987,7290),4:Q(-400000,531441),6:Q(-3529,19440),8:Q(222500,531441)}
SCOPE='CLOCK_EXPOSURE41_ARITHMETIC_AND_FINITE_CONTROLS_ONLY'
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,x): p.write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n')
def atan_bounds(x):
    def p(n): return sum(((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n+1)),Q(0))
    return p(41),p(40)
def pi_bounds():
    a,b=atan_bounds(Q(1,5)),atan_bounds(Q(1,239))
    return 16*a[0]-4*b[1],16*a[1]-4*b[0]
def exp_bounds(x):
    req(x>=0,'nonnegative exponent magnitude')
    def p(n): return sum(((-x)**k/math.factorial(k) for k in range(n+1)),Q(0))
    return p(41),p(40)
def weights():
    # Each entry: coordinate, wave vector, real or imaginary phase, coefficient.
    modes=[]
    for i,k,kind,amp in [(0,(0,1,0),'sin',Q(-1)),(0,(1,0,-1),'cos',Q(1,4)),(1,(1,1,0),'cos',Q(-1)),(1,(0,1,1),'sin',Q(1,5)),(2,(1,0,0),'sin',Q(-1)),(2,(1,0,1),'cos',Q(3,10))]:
        for s in (-1,1): modes.append((i,tuple(s*z for z in k),kind,amp/2 if kind=='cos' else -s*amp/2))
    E={}; Z={}; v=1/(2*SIG**2)
    for (i,k,phase,c),(j,l,other,d) in product(modes,repeat=2):
        if phase!=other: continue
        m=[Q(x+y,2) for x,y in zip(k,l)]; dist=sum((x-y)**2 for x,y in zip(k,l))
        moments=[[Q(1),x,x*x+v,x**3+3*x*v,x**4+6*x*x*v+3*v*v] for x in m]
        def M(*idx): return math.prod(moments[r][idx.count(r)] for r in range(3))
        e=(sum(M(r,r) for r in range(3)) if i==j else 0)-M(i,j)
        z=(sum(M(r,r,s,s) for r in range(3) for s in range(3)) if i==j else 0)-sum(M(r,r,i,j) for r in range(3))
        E[dist]=E.get(dist,Q(0))+c*d*e; Z[dist]=Z.get(dist,Q(0))+c*d*z
    return {k:x for k,x in E.items() if x},{k:x for k,x in Z.items() if x}
def sum_bounds(w):
    lo=hi=Q(0)
    for d,c in w.items():
        a,b=exp_bounds(SIG**2*d/4)
        lo+=min(c*a,c*b);hi+=max(c*a,c*b)
    req(0<lo<=hi,'positive moment sum'); return lo,hi
def ratio_bounds(a,nu=NU):
    req(nu>0,'positive viscosity')
    e,z,p=sum_bounds(WE),sum_bounds(WZ),pi_bounds()
    factor=27*SIG**6*a**4/(2**24*nu**4)
    return factor*p[0]*e[0]*z[0],factor*p[1]*e[1]*z[1]
def gate(lo,hi):
    req(0<=lo<=hi,'ordered nonnegative interval')
    return 'STRICT_ENTRY' if hi<1 else 'OUTSIDE_SUFFICIENT_GATE' if lo>=1 else 'UNKNOWN_INTERVAL'
def endpoint_upper(u,w,eps0,eps1,nu=NU):
    # Conditional arithmetic only: all four numbers must be independently proved upper bounds.
    req(nu>0 and min(u,w,eps0,eps1)>=0,'invalid bound')
    Klo=Q(2**22,27)*pi_bounds()[0]**2*nu**4
    return (u+eps0)**2*(w+eps1)**2/(4*Klo)
def local_check(w2,P,D,nu,vraw,vdir,vfull):
    # Do not divide by zero. The signed loss at w2=0 is retained.
    req(w2>=0 and D>=0 and nu>0 and (w2>0 or P==0),'invalid local data')
    C=2*(P-nu*D)
    req(0<=vfull<=vdir<=vraw and C<=w2*vfull,'local exposure bridge')
    if w2==0: req(vraw==vdir==vfull==0 and C==-2*nu*D,'zero-set loss')
    else: req(vraw==max(Q(0),2*P/w2) and vfull==max(Q(0),C/w2),'potential formula')
    return C

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--arithmetic-only',action='store_true');a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    req(weights()==(WE,WZ),'independent Fourier Gaussian moments disagree with PDF')
    amps=list(map(Q,['0','1','1.30578','1.6','1.60405','1.60406','8','-8','16','-16']))
    rows=[]
    for amp in amps:
        lo,hi=ratio_bounds(amp);g=gate(lo,hi)
        req(g==('STRICT_ENTRY' if abs(amp)<=Q('1.60405') else 'OUTSIDE_SUFFICIENT_GATE'),'gate arithmetic')
        rows.append(dict(kind='initial_gate',a=str(amp),lo=str(lo),hi=str(hi),ratio_approx=float((lo+hi)/2),gate=g))
    req(gate(Q(1),Q(1))=='OUTSIDE_SUFFICIENT_GATE' and gate(Q(9,10),Q(11,10))=='UNKNOWN_INTERVAL','strict boundary')
    for u,w,e0,e1 in [(4,4,Q(1,10),Q(1,10)),(20,20,Q(0),Q(0)),(10,10,Q(0),Q(0))]:
        r=endpoint_upper(Q(u),Q(w),e0,e1);rows.append(dict(kind='synthetic_endpoint',u=u,w=w,eps0=str(e0),eps1=str(e1),ratio_upper=str(r),gate='CONDITIONAL_ENTRY' if r<1 else 'UNKNOWN'))
    req(local_check(Q(0),Q(0),Q(3),NU,Q(0),Q(0),Q(0))==-Q(3,2),'zero loss fixture')
    req(local_check(Q(1),Q(2),Q(4),NU,Q(4),Q(3),Q(2))==2,'positive fixture')
    req(local_check(Q(1),Q(1),Q(8),NU,Q(2),Q(1),Q(0))==-2,'depletion fixture')
    local_count=0;decisions={}
    if not a.arithmetic_only:
        import ns_sat_vortex_exposure40 as ex
        import ns_sat_r3_cover07 as core
        for i,j,k,l in product(range(len(ex.WS)),range(len(ex.SS)),range(len(ex.GS)),range(len(ex.NUS))):
            x=ex.row(i,j,k,l);ex.audit(x)
            w2,P,D,raw,dr,full=map(lambda k:Q(x[k]),('w2','P','D','Vraw','Vdir','Vfull'))
            C=local_check(w2,P,D,ex.NUS[l],raw,dr,full)
            # Algebraic clock-drift replay (synthetic E=1, Z=w2/2; not PDE data).
            if w2>0:
                E=Q(1); Z=w2/2; nu=ex.NUS[l]
                rho=E*D/(2*Z*Z)
                req(rho+1-E*P/(2*nu*Z*Z)==1-E*C/(4*nu*Z*Z),'CLOCK38 drift identity')
            rows.append(dict(kind='finite_local',index=[i,j,k,l],w2=str(w2),C=str(C),weighted_upper=str(w2*full),zero_loss=w2==0 and D>0));local_count+=1
        req(local_count==400,'local catalog size')
    dump(a.out/'candidates.json',dict(scope=SCOPE,rows=rows))
    if not a.arithmetic_only:
        rows=json.loads((a.out/'candidates.json').read_text())['rows']
        tests=[('initial_strict_gate',lambda r:r['kind']=='initial_gate' and r['gate']=='STRICT_ENTRY','SAT'),('strong_initial_outside_gate',lambda r:r['kind']=='initial_gate' and abs(Q(r['a']))>=8 and r['gate']=='OUTSIDE_SUFFICIENT_GATE','SAT'),('local_upper_violation',lambda r:r['kind']=='finite_local' and Q(r['C'])>Q(r['weighted_upper']),'UNSAT'),('zero_set_loss',lambda r:r['kind']=='finite_local' and r['zero_loss'],'SAT'),('synthetic_endpoint_entry',lambda r:r['kind']=='synthetic_endpoint' and r['gate']=='CONDITIONAL_ENTRY','SAT')]
        for name,pred,want in tests: decisions[name]=core.native(a.out,name,rows,{i+1 for i,r in enumerate(rows) if pred(r)},want)
    result=dict(scope=SCOPE,gaussian_moment_weights_replayed=True,initial_gate_cases=10,local_cases=local_count,synthetic_endpoint_cases=3,native_decisions=decisions,actual_R3_strong_prefix='UNKNOWN',actual_R3_strong_gate_entry='UNKNOWN',universal_regularity='UNKNOWN',registered_nhc_certificate=False)
    dump(a.out/'summary.json',result);print('NS_CLOCK_EXPOSURE41_SUMMARY',json.dumps(result),flush=True)
if __name__=='__main__':main()
