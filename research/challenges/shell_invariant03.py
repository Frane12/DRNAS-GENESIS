from fractions import Fraction as Q
from copy import deepcopy
from collections import defaultdict
import json,sys
import irs22_continuous_bridge as b
h=b.h;ns=b.ns
scale=Q(sys.argv[1])
tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
task=deepcopy(tasks[0])
for mode in task["modes"]:
    mode["amplitude"]=[str(Q(v)*scale) for v in mode["amplitude"]]
_,_,w=ns.parse(task)
state=ns.initial(w)
def budget(state):
    field={(k,ns.dot(k,k),0,p):v for (k,p),v in state.items()}
    rhs=ns.initial(ns.nonlinear(field,field))
    shells=defaultdict(lambda:[Q(0)]*5)
    for (k,p),v in state.items():
        k2=ns.dot(k,k)
        j=max(abs(x) for x in k).bit_length()-1
        e=ns.dot(v,v)/2
        tr=ns.dot(v,rhs.get((k,p),ns.ZERO))
        d=2*k2*e
        for i,x in enumerate((e,tr,d,k2*tr,k2*d)):
            shells[j][i]+=x
    assert sum(v[1] for v in shells.values())==0
    flux=Q(0);rows=[]
    for j,v in sorted(shells.items()):
        flux-=v[1]
        rows.append(dict(shell=j,E=str(v[0]),T=str(v[1]),D=str(v[2]),Z_rate=str(v[3]-v[4]),flux_out=str(flux)))
    assert flux==0
    P=sum(v[3] for v in shells.values());D=sum(v[4] for v in shells.values())
    return dict(shells=rows,P=str(P),D=str(D),Z_rate=str(P-D),instantaneous_viscous_dominance=P<=D)
# Exact directional derivatives of P and D under the full projected PDE.
def derivative(state):
    def lift(s):
        return {(k,ns.dot(k,k),0,p):v for (k,p),v in s.items()}
    u=lift(state)
    n=ns.nonlinear(u,u)
    f=ns.combine((1,n),(-1,{key:tuple(ns.dot(key[0],key[0])*x for x in v) for key,v in u.items()}))
    fd=ns.initial(f); nd=ns.initial(n)
    # Collapse rate labels before differentiating the quadratic map.
    v=lift(fd)
    dn=ns.initial(ns.combine((1,ns.nonlinear(v,u)),(1,ns.nonlinear(u,v))))
    P=sum(ns.dot(k,k)*ns.dot(a,nd.get((k,p),ns.ZERO)) for (k,p),a in state.items())
    D=sum(ns.dot(k,k)**2*ns.dot(a,a) for (k,p),a in state.items())
    Pp=sum(ns.dot(k,k)*ns.dot(a,nd.get((k,p),ns.ZERO)) for (k,p),a in fd.items())+sum(ns.dot(k,k)*ns.dot(a,dn.get((k,p),ns.ZERO)) for (k,p),a in state.items())
    Dp=2*sum(ns.dot(k,k)**2*ns.dot(a,fd.get((k,p),ns.ZERO)) for (k,p),a in state.items())
    return dict(P=str(P),D=str(D),Pprime=str(Pp),Dprime=str(Dp),R=float(P/D),Rprime=float((Pp*D-P*Dp)/D**2),boundary_margin=float(Dp-Pp))
rows=[]
for i in range(129):
    rows.append(dict(t=str(Q(i,256)),**derivative(state)))
    if i<128:
        ref,defect=h.renewal_recipe(state,4,32)
        state,jump=h.renewal_endpoint(ref,Q(1,256),32)
print(json.dumps(dict(status="EXACT_DIRECTIONAL_DERIVATIVES",scale=str(scale),rows=rows,scope="Full PDE directional derivatives at rounded reference states; no invariant set or validated trajectory established")),flush=True)
