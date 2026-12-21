from fractions import Fraction as Q
from copy import deepcopy
import json,sys,time
import irs22_continuous_bridge as b

def main():
    h=b.h;scale=Q(sys.argv[1])
    tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    task=deepcopy(tasks[0])
    for mode in task["modes"]:
        mode["amplitude"]=[str(Q(v)*scale) for v in mode["amplitude"]]
    _,_,w=b.ns.parse(task)
    state=b.ns.initial(w);x=Q(0);t=Q(0);rows=[]
    for stage in range(16):
        ref,defect=h.renewal_recipe(state,4,32)
        coeff=h.energy_matrix_coefficients(ref,defect,2)
        chosen=None
        for j in range(6):
            dt=Q(1,128*2**j);end=t+dt
            interval=h.energy_matrix_interval(coeff,dt,2)
            old=h.energy_matrix_choose(x,t,end,interval,2)
            tri=h.triad_choose(x,t,end,interval,2)
            if tri is None:continue
            nxt,jump=h.renewal_endpoint(ref,dt,32)
            carried=h.t61.up(Q(tri["endpoint"])+jump)
            if carried>=max(h.ADAPTIVE_CAPS):continue
            chosen=(end,nxt,carried)
            rows.append(dict(stage=stage,t=str(t),end=str(end),old=old,triad=tri,jump=str(jump),carried=str(carried)))
            break
        if chosen is None:
            audit=[]
            for q in h.ADAPTIVE_CAPS:
                if q<=x+interval[-1]:continue
                for N in h.TRIAD_SPLITS:
                    p=h.triad_parameters(q,N)
                    if p is None:continue
                    d,extra=p
                    L,H,C,mu=h.energy_matrix_rate(interval,2,d)
                    audit.append(dict(cap=str(q),split=N,reserve=str(d),mixed=str(extra),linear=str(mu),total=str(mu+extra)))
            print(json.dumps(dict(status="UNKNOWN",scale=str(scale),reached=str(t),rows=rows,failed_cap_audit=audit)),flush=True);return
        t,state,x=chosen
    print(json.dumps(dict(status="FINITE_CHAIN",scale=str(scale),reached=str(t),rows=rows)),flush=True)
if __name__=="__main__":main()
