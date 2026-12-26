"""Exact IRS22 barrier tightening; conditional chain arithmetic only."""
from fractions import Fraction as Q
import json
from copy import deepcopy
import irs22_continuous_bridge as b

def main():
    tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    task=tasks[2]
    result=b.run(task,120)
    cert=result["certificate"]
    if cert is None:
        print(json.dumps({"status":"UNKNOWN","reason":"no baseline certificate"}))
        return
    assert b.replay(task,cert)
    _,_,w=b.ns.parse(task)
    P,D,R=b.a.recipe(w,cert["degree"],cert["limit"],cert["c"],cert["reference"])
    g,f=b.mm.envelopes(P,R,cert["mode"],b.mm.ELEVATION)
    terms=b.setup(g,f,D)
    Au=b.endpoint_A(P,D)
    coeff=list(map(Q,cert["bridge"]["coeff"]))
    N=cert["bridge"]["split"]
    best=deepcopy(cert)
    # Search a finite rational grid; no monotonicity assumption.
    for i in range(1,257):
        trial=[v*Q(i,256) for v in coeff]
        proof=b.verify(terms,Au,trial,N)
        if proof is not None and Q(proof["endpoint_A_upper"])<Q(best["bridge"]["proof"]["endpoint_A_upper"]):
            best["bridge"]={"coeff":list(map(str,trial)),"split":N,"proof":proof}
    assert b.replay(task,best)
    e=Q(best["bridge"]["proof"]["endpoint_H1_error_upper"])
    # Arithmetic control, not a PDE handoff certificate.
    rows=[]
    for q in (Q(1,2),Q(3,4),Q(7,8),Q(1)):
        for n in (4,8,16,32):
            total=sum((e*q**j for j in range(n)),Q(0))
            bound=e/(1-q) if q<1 else None
            if bound is not None: assert total<=bound
            rows.append({"q_assumed":str(q),"levels":n,"sum":str(total),"conditional_infinite_bound":str(bound) if bound is not None else None})
    print(json.dumps({"status":"EXACT_REFERENCE_REPLAY","baseline":cert,"refined":best,"chain":"UNKNOWN: verifier requires zero initial error; no validated nonzero-error handoff","summability":"CONDITIONAL_ONLY: contraction not established","arithmetic_controls":rows}))
if __name__=="__main__": main()
