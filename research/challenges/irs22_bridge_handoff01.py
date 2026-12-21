"""IRS22 nonzero-initial-error extension, scoped to normalized periodic NS.
Incoming error must be independently certified in the same H1 norm.
No actual multi-reference handoff is claimed by this single-reference test.
"""
from fractions import Fraction as Q
import json
import irs22_continuous_bridge as b

def verify(terms,Au,coeff,N,incoming):
    if incoming<0 or not 2<=len(coeff)<=15 or min(coeff)<0 or coeff[0]<incoming:
        return None
    d,d2,gg,ff=terms
    if min(b.h.bernstein(d,len(d)-1))<=0:return None
    B,C=b.h.triad_constants(N)
    if B*max(coeff)>=1:return None
    lattice,_=b.h.triad_constants(0)
    tail=Au+lattice*coeff[-1]
    if tail>=Q(1,3):return None
    m=b.margin(terms,b.h.bernstein_power(coeff),B,C)
    n=max(64,len(m)-1)
    lower=min(b.h.bernstein(m,n))
    if lower<0:return None
    return dict(incoming=str(incoming),endpoint=str(coeff[-1]),margin=str(lower),
                peak=str(max(coeff)),endpoint_A=str(tail),degree=n)

def main():
    tasks=json.loads((b.ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    task=tasks[2]
    cert=b.run(task,120)["certificate"]
    if cert is None:
        print(json.dumps({"status":"UNKNOWN","reason":"no baseline"}));return
    assert b.replay(task,cert)
    _,_,w=b.ns.parse(task)
    P,D,R=b.a.recipe(w,cert["degree"],cert["limit"],cert["c"],cert["reference"])
    g,f=b.mm.envelopes(P,R,cert["mode"],b.mm.ELEVATION)
    terms=b.setup(g,f,D);Au=b.endpoint_A(P,D)
    N=cert["bridge"]["split"]
    base=list(map(Q,cert["bridge"]["coeff"]))
    rows=[]
    for incoming in (Q(0),Q(1,10**6),Q(1,10**5),Q(1,10**4),Q(1,1000)):
        best=None
        for scale in (256,128,64,32,16,8,4,2,1):
            for power in (0,1,2,3,4):
                # degree-four Bernstein coefficients of z^power.
                p=b.h.poly_pow(b.Z,power)
                shape=b.h.bernstein(p,len(base)-1)
                coeff=[v/scale+incoming*s for v,s in zip(base,shape)]
                proof=verify(terms,Au,coeff,N,incoming)
                if proof is not None and (best is None or Q(proof["endpoint"])<Q(best["proof"]["endpoint"])):
                    best=dict(proof=proof,coeff=list(map(str,coeff)),scale=scale,power=power)
        if best:
            coeff=list(map(Q,best["coeff"]))
            assert verify(terms,Au,coeff,N,incoming)==best["proof"]
            assert verify(terms,Au,coeff,N,coeff[0]+1) is None
        rows.append(dict(incoming=str(incoming),certificate=best))
    print(json.dumps(dict(status="SCOPED_NONZERO_INITIAL_ERROR_TEST",rows=rows,
      handoff="UNKNOWN: requires certified previous endpoint, reference jump and identical norm/normalization",
      law="e_next_initial <= e_previous_endpoint + H1(reference jump); e_next_endpoint <= verified barrier endpoint",
      contraction="UNKNOWN: no universal q established")))
if __name__=="__main__":main()
