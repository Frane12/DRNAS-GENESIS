"""Finite periodic NS continuation from IRS22, without resetting error."""
from fractions import Fraction as Q
import json
import irs22_continuous_bridge as b

def main():
    h=b.h
    tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    task=tasks[2]
    cert=b.run(task,120)["certificate"]
    if cert is None:
        print(json.dumps({"status":"UNKNOWN","reason":"no IRS22 certificate"}));return
    assert b.replay(task,cert)
    _,_,w=b.ns.parse(task)
    P,D,R=b.a.recipe(w,cert["degree"],cert["limit"],cert["c"],cert["reference"])
    g,f=b.mm.envelopes(P,R,cert["mode"],b.mm.ELEVATION)
    terms=b.setup(g,f,D);Au=b.endpoint_A(P,D)
    base=list(map(Q,cert["bridge"]["coeff"]))
    N=cert["bridge"]["split"]
    proof=cert["bridge"]["proof"]
    for scale in (256,128,64,32,16,8,4,2):
        candidate=b.verify(terms,Au,[v/scale for v in base],N)
        if candidate is not None:
            proof=candidate;break
    den=h.poly_eval(D,b.ZT)
    exact=b.ns.vector_map()
    for (k,r,j,p),v in P.items():
        assert r==0
        b.ns.accumulate(exact,(k,p),v,b.ZT**j/den)
    exact=b.ns.clean(exact)
    state=h.renewal_round(exact,24)
    jump=h.renewal_h1(b.ns.combine((1,exact),(-1,state)))
    e=Q(proof["endpoint_H1_error_upper"])
    x=h.t61.up(e+jump)
    initial=dict(endpoint=str(e),jump=str(jump),carried=str(x))
    rows=[];t=Q(0) # local elapsed time after IRS22 endpoint
    for stage in range(8):
        ref,defect=h.renewal_recipe(state,3,24)
        chosen=None
        for j in range(6):
            dt=Q(1,128*2**j)
            m,g=h.renewal_integrals(ref,defect,dt)
            # Use local clock for each autonomous renewal interval.
            row=h.renewal_choose(x,Q(0),dt,m,g)
            if row is None:continue
            nxt,jump=h.renewal_endpoint(ref,dt,24)
            carried=h.t61.up(Q(row["endpoint"])+jump)
            if carried>=max(h.ADAPTIVE_CAPS):continue
            chosen=(row,nxt,jump,carried,dt,m,g);break
        if chosen is None:break
        row,nxt,jump,carried,dt,m,g=chosen
        assert carried>=Q(row["endpoint"])+jump
        rows.append(dict(stage=stage,start=str(t),dt=str(dt),incoming=str(x),endpoint=row["endpoint"],jump=str(jump),carried=str(carried),residual_mass=str(m),growth_mass=str(g),certificate=row))
        state,x,t=nxt,carried,t+dt
    print(json.dumps(dict(status="FINITE_CHAIN" if rows else "UNKNOWN",initial=initial,rows=rows,completed=len(rows),scope="periodic reference case; existing renewal comparison; no infinite-chain or R3 claim")))
if __name__=="__main__":main()
