"""Exact conditional invariant error interval, and actual reference tail audit."""
from fractions import Fraction as Q
import json
import irs22_continuous_bridge as b

def main():
    h=b.h
    tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    task=tasks[2]
    cert=b.run(task,120)["certificate"]
    if cert is None:
        print(json.dumps({"status":"UNKNOWN","reason":"no baseline"}));return
    assert b.replay(task,cert)
    _,_,w=b.ns.parse(task)
    P,D,R=b.a.recipe(w,cert["degree"],cert["limit"],cert["c"],cert["reference"])
    den=h.poly_eval(D,b.ZT)
    exact=b.ns.vector_map()
    for (k,r,j,p),v in P.items():
        assert r==0
        b.ns.accumulate(exact,(k,p),v,b.ZT**j/den)
    exact=b.ns.clean(exact)
    state=h.renewal_round(exact,24)
    jump=h.renewal_h1(b.ns.combine((1,exact),(-1,state)))
    g,f=b.mm.envelopes(P,R,cert["mode"],b.mm.ELEVATION)
    terms=b.setup(g,f,D);Au=b.endpoint_A(P,D)
    base=list(map(Q,cert["bridge"]["coeff"]))
    proof=cert["bridge"]["proof"]
    for scale in (256,128,64,32,16,8,4,2):
        candidate=b.verify(terms,Au,[v/scale for v in base],cert["bridge"]["split"])
        if candidate is not None:
            proof=candidate;break
    x=h.t61.up(Q(proof["endpoint_H1_error_upper"])+jump)
    dt=Q(1,128)
    rows=[]
    for n in range(8):
        ref,defect=h.renewal_recipe(state,3,24)
        m,g=h.renewal_integrals(ref,defect,dt)
        nxt,jump=h.renewal_endpoint(ref,dt,24)
        row=h.renewal_choose(x,Q(0),dt,m,g)
        if row is None:break
        rows.append((m,g,jump))
        x=h.t61.up(Q(row["endpoint"])+jump);state=nxt
    if not rows:
        print(json.dumps({"status":"UNKNOWN","reason":"no finite stages"}));return
    m=max(r[0] for r in rows);g=max(r[1] for r in rows);j=max(r[2] for r in rows)
    # Monotonicity of adaptive_step in x,m,g gives a uniform conditional box.
    boxes=[]
    for E in (Q(1,10000),Q(1,5000),Q(1,1000),Q(1,100),Q(1,20)):
        row=h.renewal_choose(E,Q(0),dt,m,g)
        if row is None:continue
        d=Q(row["reserve"]);extra=Q(row["extra_rate"])
        exp=h.exp_upper(h.t61.up(g+extra*dt))
        q=exp*h.t61.expneg(d*dt)[1]
        # up() rounding is charged conservatively via a measured upper bound
        # on the grid increment; use exact endpoint test for invariance.
        endpoint=h.t61.up(Q(row["endpoint"])+j)
        boxes.append(dict(E=str(E),q=str(q),endpoint=str(endpoint),invariant=endpoint<=E,certificate=row))
    tm,tg=h.renewal_tail(state)
    tail=h.renewal_choose(x,Q(0),None,tm,tg)
    print(json.dumps(dict(status="CONDITIONAL_BOX_AUDIT",stages=len(rows),max_mass=str(m),max_growth=str(g),max_jump=str(j),boxes=boxes,tail=tail,tail_initial=str(x),scope="Box conditional on future reference envelopes; sampled maxima are not universal. Heat tail is specific periodic reference only. Residual summability and arbitrary-data entry remain OPEN.")))
if __name__=="__main__":main()
