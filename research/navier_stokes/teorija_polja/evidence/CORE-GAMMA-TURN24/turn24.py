"""Exact rational certification of a unique local maximum of q in full finite Galerkin NSE."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent / "CORE-GAMMA-INTERVAL23"))
from interval23 import *
from fractions import Fraction as Q
import json
HERE=Path(__file__).parent
p=json.loads((HERE/'candidate.json').read_text()); u={}
for k,v in p['pairs']:
    k=tuple(k);v=tuple(Q(x,8) for x in v);assert dot(k,v)==0
    u[k]=v;u[tuple(-x for x in k)]=tuple(-x for x in v)
q0,B,f=jet(u,Q(0)); qv,_,_=jet(u,Q(1)); d=q0[1]-qv[1]; assert d>0 and q0[1]>0
nu0=q0[1]/d; qc,B,fc=jet(u,nu0);assert qc[1]==0 and qc[2]<0
print('critical viscosity',nu0,float(nu0),'curvature',qc[2],float(qc[2]),flush=True)
# Select largest tested h with strict monotonic slope and opposite endpoint signs.
# q'(0) chosen from critical curvature and fixed half-window target, not fitted to a trajectory.
records=[]
for h in [Q(1,10**j) for j in range(3,8)]:
    nu=nu0+qc[2]*h/(2*d)
    if nu<=0:continue
    q,B,f=jet(u,nu); cert=certificate(u,nu,q,B,f,h)
    if cert is None:continue
    Q4=cert['Q4']; upper_curv=q[2]+max(Q(0),q[3])*h+Q4*h*h/2
    lower_curv=q[2]+min(Q(0),q[3])*h-Q4*h*h/2
    def enclosure(t):
        p=q[1]+q[2]*t+q[3]*t*t/2; e=Q4*t**3/6
        return p-e,p+e
    end=enclosure(h); ok=q[1]>0 and end[1]<0 and upper_curv<0
    result=dict(h=h,nu=nu,jet=q,curvature_lower=lower_curv,curvature_upper=upper_curv,end_rate=list(end),Bmin=cert['Bmin'],Q4=Q4,certified=ok)
    if ok:
        lo=Q(0);hi=h
        for _ in range(30):
            mid=(lo+hi)/2; a,b=enclosure(mid)
            if a>0:lo=mid
            elif b<0:hi=mid
            else:break
        # sharpen separately by scanning bisection predicates; certified endpoint signs only
        a,b=lo,hi
        for _ in range(30):
            mid=(a+b)/2
            if enclosure(mid)[0]>0:a=mid
            else:b=mid
        lo=a;a,b=lo,hi
        for _ in range(30):
            mid=(a+b)/2
            if enclosure(mid)[1]<0:b=mid
            else:a=mid
        hi=b
        assert enclosure(lo)[0]>0 and enclosure(hi)[1]<0 and lo<hi
        result.update(bracket=[lo,hi],bracket_width=hi-lo,rate_left=list(enclosure(lo)),rate_right=list(enclosure(hi)))
    records.append(result)
    print('h',float(h),'q1',float(q[1]),'q2',float(q[2]),'curv up',float(upper_curv),'end up',float(end[1]),'ok',ok, 'bracket',list(map(float,result.get('bracket',[]))),flush=True)
    if ok:break
assert records[-1]['certified']
# Exact scalar check of the coefficient at the critical viscosity, no PDE extrapolation.
result=dict(scope='finite symmetric Fourier cube, normalized torus L2; exact rational; no continuum certificate',pairs=p['pairs'],initial_energy=inner(u,u)/2,critical_viscosity=nu0,critical_jet=qc,records=records)
(HERE/'turn24_results.json').write_text(json.dumps(encode(result),indent=2))
