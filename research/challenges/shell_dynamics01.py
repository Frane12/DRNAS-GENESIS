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
rows=[]
for i in range(17):
    rows.append(dict(t=str(Q(i,256)),**budget(state)))
    if i<16:
        ref,defect=h.renewal_recipe(state,4,32)
        state,jump=h.renewal_endpoint(ref,Q(1,256),32)
print(json.dumps(dict(status="EXACT_SNAPSHOT_BUDGETS",scale=str(scale),rows=rows,scope="Exact instantaneous full projected RHS on rounded finite reference states; trajectory not validated; no cumulative or permanent capture certificate")),flush=True)
