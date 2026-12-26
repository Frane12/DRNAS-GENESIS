from fractions import Fraction as Q
from copy import deepcopy
import json,sys
import irs22_continuous_bridge as b
h=b.h
original=h.triad_constants
scale=Q(sys.argv[1])
tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
task=deepcopy(tasks[0])
for mode in task["modes"]:
    mode["amplitude"]=[str(Q(v)*scale) for v in mode["amplitude"]]
_,_,w=b.ns.parse(task)
def candidate(N):
    B,C=original(N)
    n=(2*N+1)**3-1
    return B,min(C,h.ns60.sqrt_upper(Q(n,3))*Q(1778713,1000000))
def run(use_candidate):
    h.triad_constants=candidate if use_candidate else original
    h.triad_parameters.cache_clear()
    state=b.ns.initial(w);x=t=Q(0);rows=[]
    for stage in range(16):
        ref,defect=h.renewal_recipe(state,4,32)
        coeff=h.energy_matrix_coefficients(ref,defect,2)
        for j in range(6):
            dt=Q(1,128*2**j);end=t+dt
            interval=h.energy_matrix_interval(coeff,dt,2)
            tri=h.triad_choose(x,t,end,interval,2)
            if tri is None:continue
            nxt,jump=h.renewal_endpoint(ref,dt,32)
            carried=h.t61.up(Q(tri["endpoint"])+jump)
            if carried>=max(h.ADAPTIVE_CAPS):continue
            rows.append(dict(end=str(end),row=tri,jump=str(jump),carried=str(carried)))
            t,state,x=end,nxt,carried
            break
        else:break
    return dict(reached=str(t),rows=rows)
try:
    baseline=run(False)
    trial=run(True)
finally:
    h.triad_constants=original
    h.triad_parameters.cache_clear()
print(json.dumps(dict(status="CONDITIONAL_COMPARISON_ONLY",scale=str(scale),baseline=baseline,trial=trial,scope="candidate mixed inequality and normalization not independently verified; trial is not a certificate; no main core changes")),flush=True)
