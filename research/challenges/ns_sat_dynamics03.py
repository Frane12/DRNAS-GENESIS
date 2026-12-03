#!/usr/bin/env python3
"""DYNAMICS03: finite exact Taylor-jet discovery and native CORE counterexample search."""
import argparse, itertools, json, random, hashlib, subprocess, sys
from pathlib import Path
from fractions import Fraction as F
from ns_sat_dynamics02 import ZERO,add,scale,plus,times,product,deriv,lap,trig,vadd,vmul,divergence,inner
ROOT=Path(__file__).resolve().parents[2]

def curl(u):
    return tuple(plus(deriv(u[(i+2)%3],(i+1)%3),times(deriv(u[(i+1)%3],(i+2)%3),-1)) for i in range(3))
def adv(u,v):
    return tuple(plus(*(product(u[j],deriv(v[i],j)) for j in range(3))) for i in range(3))
def vlap(u):return tuple(lap(p) for p in u)
def at0(p):
    re=sum((v[0] for v in p.values()),F(0));im=sum((v[1] for v in p.values()),F(0))
    assert im==0
    return re
def pressure(c):
    # grad p = - grad Delta^{-1} div c.
    div=divergence(c);p={}
    for k,v in div.items():
        n=sum(x*x for x in k);assert n
        p[k]=scale(v,F(1,n))
    return p,tuple(deriv(p,j) for j in range(3))
def suminner(U,V,n):
    return sum((inner(U[j],V[n-j]) for j in range(n+1)),F(0))
def filtered(u,k2min):
    return tuple({k:v for k,v in q.items() if sum(x*x for x in k)>=k2min} for q in u)
def initial(v):
    a,b,c,d,e,f=v
    x,y,z=[times(trig(i,True),F(1,2)) for i in range(3)]
    return (plus(times(z,a),times(y,d)),plus(times(x,b),times(z,e)),plus(times(y,c),times(x,f)))
def evaluate(v,nu):
    # Coefficients U_n of t^n, not derivatives. No Fourier truncation.
    U=[initial(v)];P=[];W=[curl(U[0])]
    for n in range(3):
        C=vadd(*(adv(U[j],U[n-j]) for j in range(n+1)))
        p,g=pressure(C);P.append(p)
        nxt=vmul(vadd(vmul(vlap(U[n]),nu),vmul(C,-1),vmul(g,-1)),F(1,n+1))
        assert not divergence(nxt)
        # Independent pressure Poisson identity via the velocity gradients.
        source=plus(*(product(deriv(U[j][a],b),deriv(U[n-j][b],a))
             for j in range(n+1) for a in range(3) for b in range(3)))
        assert lap(p)==times(source,-1)
        # Independent curl equation and energy coefficient audit.
        wnext=curl(nxt)
        wrhs=vadd(vmul(vlap(W[n]),nu),*(vadd(adv(W[j],U[n-j]),vmul(adv(U[j],W[n-j]),-1)) for j in range(n+1)))
        assert vmul(wnext,n+1)==wrhs
        U.append(nxt);W.append(wnext)
        assert F(n+1,2)*suminner(U,U,n+1)==-nu*sum(
          (suminner([tuple(deriv(q,j) for q in u) for u in U],[tuple(deriv(q,j) for q in u) for u in U],n) for j in range(3)),F(0))
    w=[tuple(at0(q) for q in u) for u in W]
    local=[sum(w[j][i]*w[n-j][i] for j in range(n+1) for i in range(3)) for n in range(4)]
    z=[suminner(W,W,n)/2 for n in range(4)]
    e=[suminner(U,U,n)/2 for n in range(4)]
    h=[[at0(deriv(deriv(P[0],i),j)) for j in range(3)] for i in range(3)]
    pr=-sum(w[0][i]*h[i][j]*w[0][j] for i in range(3) for j in range(3))
    h1=[[at0(deriv(deriv(P[1],i),j)) for j in range(3)] for i in range(3)]
    pr1=-sum(w[0][i]*h1[i][j]*w[0][j]+2*w[1][i]*h[i][j]*w[0][j] for i in range(3) for j in range(3))
    # Energy in new harmonics: its leading t^2 coefficient; initially all modes |k|=1.
    high=inner(filtered(U[1],2),filtered(U[1],2))/2
    # Compare nonlinear modal production to viscous enstrophy loss at t=0.
    production=z[1]+nu*suminner(W,W,0) # initial modes all |k|=1
    features=dict(pressure_positive=pr>0,pressure_negative=pr<0,pressure_rate_negative=pr1<0,
       global_Z_acceleration_positive=z[2]>0,global_Z_rate_positive=z[1]>0,
       new_harmonic_energy_large=high>e[0]/2,nonlinear_Z_production_positive=production>0,
       local_omega_large=local[0]>2*e[0],initial_local_growth=local[1]>0,
       energy_decay=e[1]<0)
    targets=dict(local_growth=local[1]>0,local_acceleration=local[2]>0,local_third_derivative_positive=local[3]>0)
    data=dict(v=list(v),nu=str(nu),local_squared_omega_coeff=[str(x) for x in local],
       energy_coeff=[str(x) for x in e],enstrophy_coeff=[str(x) for x in z],
       pressure_contraction=str(pr),pressure_contraction_time_derivative=str(pr1),
       new_harmonic_energy_coefficient=str(high),nonlinear_Z_production=str(production),
       velocity_modes=[sum(len(q) for q in u) for u in U],features=features,targets=targets)
    return data

def samples(ntrain,nhold):
    # Independent deterministic seeds; unique inputs. Holdout is not used for mining.
    seen=set();rows=[]
    for label,n,seed in (("train",ntrain,3701),("holdout",nhold,9109)):
        rng=random.Random(seed);count=0
        while count<n:
            v=tuple(rng.choice((-2,-1,0,1,2)) for _ in range(6))
            nu=rng.choice((F(1,2),F(1),F(2)))
            if not any(v) or (v,nu) in seen:continue
            seen.add((v,nu));d=evaluate(v,nu);d.update(id=len(rows),split=label);rows.append(d);count+=1
            if count%8==0:print("NS03_JETS",json.dumps(dict(split=label,completed=count)),flush=True)
    return rows

def matches(d,terms):return all(d["features"][k]==v for k,v in terms)
def mine(train):
    # Search bounded conjunctions; target itself excluded. For growth, no local acceleration
    # or third derivative is supplied; for acceleration/third, initial growth is a valid feature.
    results=[]
    for target in ("local_growth","local_acceleration","local_third_derivative_positive"):
        keys=[k for k in train[0]["features"] if k!="energy_decay" and not(target=="local_growth" and k=="initial_local_growth")]
        for desired in (False,True):
            candidates=[]
            for size in (1,2,3):
                for ks in itertools.combinations(keys,size):
                    for vals in itertools.product((False,True),repeat=size):
                        terms=list(zip(ks,vals))
                        if any(set(old[1]).issubset(terms) for old in candidates):continue
                        hit=[d for d in train if matches(d,terms)]
                        if len(hit)>=4 and all(d["targets"][target]==desired for d in hit):
                            candidates.append((len(hit),terms))
            candidates.sort(key=lambda c:(-c[0],len(c[1]),str(c[1])))
            for support,terms in candidates[:3]:
                results.append(dict(target=target,desired=desired,terms=terms,train_support=support))
    return results

def run_query(out,name,rows,query,seconds,compile_only):
    # Selector + shared physical predicates. No decision is delegated to an external solver.
    keys=list(rows[0]["features"])+list(rows[0]["targets"])
    def value(r,k):return (r["features"] if k in r["features"] else r["targets"])[k]
    n=len(rows);ids={k:n+i+1 for i,k in enumerate(keys)}
    cs=[list(range(1,n+1))]
    cs.extend([-a,-b] for a,b in itertools.combinations(range(1,n+1),2))
    for i,r in enumerate(rows,1):
        cs.extend([-i,ids[k] if value(r,k) else -ids[k]] for k in keys)
    cs.extend([ids[k] if val else -ids[k]] for k,val in query)
    valid=[r for r in rows if all(value(r,k)==val for k,val in query)]
    source=out/(name+".cnf");cert=out/(name+".cert")
    source.write_text("p cnf %d %d\n"%(n+len(keys),len(cs))+"".join(" ".join(map(str,c))+" 0\n" for c in cs))
    result=dict(name=name,query=query,reference_count=len(valid),clauses=len(cs),scope="enumerated finite initial Taylor jets",
       source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),status="UNKNOWN")
    if not compile_only:
        p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(source),str(cert),
          "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
        try:a=json.loads(p.stdout)
        except ValueError:a={}
        st=a.get("status","UNKNOWN")
        result["core"]={k:a.get(k) for k in ("status","solve_s","audit_s","certificate")}
        if p.returncode==0 and st=="SAT":
            tokens=cert.read_text().split();assert tokens[0]=="v"
            sel=[int(s) for s in tokens[1:] if 0<int(s)<=n];assert len(sel)==1
            w=rows[sel[0]-1];again=evaluate(tuple(w["v"]),F(w["nu"]))
            assert all(value(again,k)==val for k,val in query) and valid
            result.update(status="SAT",witness=w)
        elif p.returncode==0 and st=="UNSAT":
            assert not valid;result.update(status="UNSAT")
        elif st not in ("UNKNOWN","TIMEOUT","AUDIT_LIMIT"):raise RuntimeError((name,st,p.stderr))
        if cert.exists():result["certificate_sha256"]=hashlib.sha256(cert.read_bytes()).hexdigest()
    print("NS03_QUERY",json.dumps(result),flush=True);return result

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True)
    p.add_argument("--train",type=int,default=48);p.add_argument("--holdout",type=int,default=24)
    p.add_argument("--seconds",type=float,default=10);p.add_argument("--compile-only",action="store_true");a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    assert a.train>=8 and a.holdout>=4
    rows=samples(a.train,a.holdout);train=[r for r in rows if r["split"]=="train"];hold=[r for r in rows if r["split"]=="holdout"]
    (out/"jets.json").write_text(json.dumps(rows,indent=2))
    rules=mine(train);queries=[]
    controls=[("pressure_can_amplify",[("pressure_positive",True)]),
      ("growth_despite_energy_loss",[("local_growth",True),("energy_decay",True)]),
      ("pressure_negative_despite_growth",[("pressure_negative",True),("local_growth",True)]),
      ("pressure_positive_and_negative",[("pressure_positive",True),("pressure_negative",True)]),
      ("energy_growth_in_unforced_nonzero_family",[("energy_decay",False)])]
    for name,q in controls:queries.append(run_query(out,name,rows,q,a.seconds,a.compile_only))
    for i,r in enumerate(rules):
        hits=[d for d in hold if matches(d,r["terms"])]
        r["holdout_support"]=len(hits)
        r["holdout_counterexamples"]=sum(d["targets"][r["target"]]!=r["desired"] for d in hits)
        q=r["terms"]+[(r["target"],not r["desired"])]
        result=run_query(out,"rule_%02d_counterexample"%i,rows,q,a.seconds,a.compile_only)
        r["counterexample_query"]=result
        r["classification"]="REFUTED" if result["status"]=="SAT" else (
            "FINITE_SAMPLE_ONLY" if result["status"]=="UNSAT" and hits else "UNKNOWN")
        queries.append(result)
    summary=dict(train=len(train),holdout=len(hold),jet_order=3,rules=rules,queries=queries,
      verified_jet_states=len(rows),status="RESEARCH_ONLY",universal_regularity="UNKNOWN",
      registered_nhc_certificate=False,scope="Exact untruncated Fourier Taylor coefficients at t=0; no finite-time or continuum universal inference.")
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print("NS03_SUMMARY",json.dumps(dict(train=len(train),holdout=len(hold),rules=len(rules),
      refuted=sum(r["classification"]=="REFUTED" for r in rules),finite_only=sum(r["classification"]=="FINITE_SAMPLE_ONLY" for r in rules),
      sat=sum(r["status"]=="SAT" for r in queries),unsat=sum(r["status"]=="UNSAT" for r in queries),unknown=sum(r["status"]=="UNKNOWN" for r in queries))),flush=True)
if __name__=="__main__":main()
