#!/usr/bin/env python3
"""Exact signed Fourier commutator catalog, not a time-continuation certificate."""
import argparse,copy,json
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_realizability03 as ex
import ns_sat_r3_cover07 as core
SCOPE="T3_EXACT_INITIAL_SIGNED_TRIAD_LEDGER"
def req(ok,msg):
    if not ok: raise ValueError(msg)
def conj(a): return (a[0],-a[1])
def zsum(xs):
    a=ex.ZERO
    for b in xs:a=ex.add(a,b)
    return a
def triad_field(p,q,a):
    k=tuple(x+y for x,y in zip(p,q));u=({},{},{})
    for mode,vec,imag in ((p,a,False),(q,(0,0,1),False),(k,(0,0,1),True)):
        for j,c in enumerate(vec):
            if c:
                v=(Q(0),Q(c)) if imag else (Q(c),Q(0))
                u[j][mode]=v;u[j][tuple(-x for x in mode)]=conj(v)
    return u
def fields():
    f={n:u for n,u,_,_ in ex.witness_fields()}
    f["cross_shell"]=triad_field((1,0,0),(0,1,0),(0,1,0))
    f["equal_shell"]=triad_field((1,-1,0),(0,1,0),(1,1,0))
    return f
def measure(name,u,sign,R):
    u=ex.vmul(u,sign);req(not ex.divergence(u),"source solenoidality")
    modes=sorted(set().union(*(set(p) for p in u)))
    v={k:tuple(p.get(k,ex.ZERO) for p in u) for k in modes}
    req(all(tuple(-x for x in k) in v and v[tuple(-x for x in k)]==tuple(map(conj,v[k])) for k in modes),"Hermitian")
    def w(k):
        n=sum(x*x for x in k);return n if n>R*R else 0
    transfers={}
    for p in modes:
        for q in modes:
            k=tuple(x+y for x,y in zip(p,q))
            if k not in v:continue
            adv=zsum(ex.scale(a,b) for a,b in zip(v[p],q))
            dot=zsum(ex.mul(conj(a),b) for a,b in zip(v[k],v[q]))
            # Real part of -i adv*dot is its imaginary part.
            transfers[p,q,k]=ex.mul(adv,dot)[1]
    direct=sum((w(k)*t for (p,q,k),t in transfers.items()),Q(0))
    base=sum((abs(w(k)*t) for (p,q,k),t in transfers.items()),Q(0))
    pairs=[];seen=set()
    for (p,q,k),t in sorted(transfers.items()):
        key=(p,q,k)
        if key in seen:continue
        other=(tuple(-x for x in p),k,q)
        req(other!=key and other in transfers and transfers[other]==-t,"skew pairing")
        seen.update((key,other))
        d=(w(k)-w(q))*t
        pairs.append(dict(p=p,q=q,k=k,T=str(t),opposite=str(transfers[other]),weight_delta=w(k)-w(q),signed=str(d)))
    req(len(seen)==len(transfers),"lost interaction")
    grouped=sum((Q(a["signed"]) for a in pairs),Q(0))
    bound=sum((abs(Q(a["signed"])) for a in pairs),Q(0))
    req(grouped==direct and abs(direct)<=bound<=base,"group inequality")
    # Independent convolution with existing exact advection and pressure projection.
    C=ex.adv(u,u);_,gp=ex.pressure(C);N=ex.vmul(ex.vadd(C,gp),-1)
    def weighted(f):return tuple({k:ex.scale(a,w(k)) for k,a in p.items() if w(k)} for p in f)
    req(ex.inner(weighted(u),N)==direct,"projected convolution mismatch")
    req(ex.inner(weighted(u),gp)==0,"pressure orthogonality")
    req(sum(transfers.values(),Q(0))==0,"energy identity")
    same=sum(1 for a in pairs if a["weight_delta"]==0 and Q(a["T"])!=0)
    return dict(scope=SCOPE,name=name,sign=sign,R=R,source=ex.serial(u),N=str(direct),raw_bound=str(base),
        paired_bound=str(bound),pair_count=len(pairs),same_weight_cancellations=same,pairs=pairs)
def audit(row,f):
    req(row["scope"]==SCOPE and row["name"] in f and row["sign"] in (-1,1) and row["R"] in (0,1,2),"scope/catalog")
    # Exact replay of archived pair ledger and independent projected convolution.
    expected=measure(row["name"],f[row["name"]],row["sign"],row["R"])
    req(json.loads(json.dumps(expected))==row,"ledger tamper")
    req(sum((Q(p["T"])*p["weight_delta"] for p in row["pairs"]),Q(0))==Q(row["N"]),"signed sum")
    req(sum((abs(Q(p["T"])*p["weight_delta"]) for p in row["pairs"]),Q(0))==Q(row["paired_bound"]),"bound sum")
def main():
    a=argparse.ArgumentParser();a.add_argument("--out",type=Path,required=True);a.add_argument("--arithmetic-only",action="store_true");a=a.parse_args()
    a.out.mkdir(parents=True,exist_ok=False);f=fields()
    rows=[measure(n,u,s,r) for n,u in f.items() for s in (-1,1) for r in (0,1,2)]
    path=a.out/"candidates.json";core.dump(path,rows);rows=json.loads(path.read_text())
    for row in rows:audit(row,f)
    index={(r["name"],r["sign"],r["R"]):r for r in rows}
    for r in rows:
        other=index[r["name"],-r["sign"],r["R"]]
        req(Q(r["N"])==-Q(other["N"]) and r["paired_bound"]==other["paired_bound"],"sign reversal")
    src=next(r for r in rows if r["pairs"] and Q(r["raw_bound"])>0)
    bads=[]
    for field,val in (("scope","R3"),("N","999"),("raw_bound","999"),("paired_bound","999"),("R",4),("same_weight_cancellations",999)):
        b=copy.deepcopy(src);b[field]=val;bads.append(b)
    for field,val in (("T","999"),("weight_delta",999),("opposite","999")):
        b=copy.deepcopy(src);b["pairs"][0][field]=val;bads.append(b)
    b=copy.deepcopy(src);b["pairs"].pop();bads.append(b)
    for b in bads:
        try:audit(b,f)
        except (ValueError,TypeError,KeyError):pass
        else:raise ValueError("tamper accepted")
    tests={}
    predicates=(("bound_violation",lambda r:abs(Q(r["N"]))>Q(r["paired_bound"]) or Q(r["paired_bound"])>Q(r["raw_bound"]),"UNSAT"),
                ("strict_gain",lambda r:Q(r["paired_bound"])<Q(r["raw_bound"]),"SAT"),
                ("same_weight_nonzero_cancellation",lambda r:r["same_weight_cancellations"]>0,"SAT"),
                ("positive_signed_transfer",lambda r:Q(r["N"])>0,"SAT"))
    for name,pred,want in predicates:
        pool={i+1 for i,r in enumerate(rows) if pred(r)}
        req(("SAT" if pool else "UNSAT")==want,"catalog "+name)
        if not a.arithmetic_only:tests[name]=core.native(a.out,name,rows,pool,want)
    summary=dict(scope=SCOPE,catalog=len(rows),tamper_rejected=len(bads),strict_gains=sum(Q(r["paired_bound"])<Q(r["raw_bound"]) for r in rows),
        equal_weight_cancellations=sum(r["same_weight_cancellations"] for r in rows),decisions=tests,catalog_sha256=core.sha(path),
        actual_PDE_flux_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    core.dump(a.out/"summary.json",summary);print("NS_SIGNED_TRIAD31_SUMMARY",json.dumps(summary),flush=True)
if __name__=="__main__":main()
