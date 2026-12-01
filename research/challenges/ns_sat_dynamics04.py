#!/usr/bin/env python3
"""DYNAMICS04: frozen-rule falsification on new exact Fourier initial jets."""
import argparse, hashlib, itertools, json, math, random, subprocess, sys
from fractions import Fraction as F
from pathlib import Path
from ns_sat_dynamics02 import ZERO, add, mul, scale, plus, times, product, deriv, lap, trig, vadd, vmul, divergence
from ns_sat_dynamics03 import curl, adv, vlap, at0, pressure, filtered
ROOT=Path(__file__).resolve().parents[2]

# Frozen from the verified DYNAMICS03 counterexample log. The query asks
# for a counterexample, not for the implication itself.
RULES=[
 ("rule_00",[("pressure_rate_negative",False)],"local_growth",True),
 ("rule_01",[("new_harmonic_energy_large",False)],"local_growth",True),
 ("rule_02",[("local_omega_large",False)],"local_growth",True),
 ("rule_03",[("pressure_positive",False),("pressure_rate_negative",True)],"local_acceleration",True),
 ("rule_04",[("pressure_positive",False),("initial_local_growth",True)],"local_acceleration",True),
 ("rule_05",[("pressure_positive",True),("local_omega_large",False)],"local_acceleration",False),
 ("rule_06",[("pressure_rate_negative",True),("local_omega_large",False)],"local_acceleration",False),
 ("rule_07",[("new_harmonic_energy_large",True),("local_omega_large",False)],"local_acceleration",False),
 ("rule_08",[("pressure_negative",False),("new_harmonic_energy_large",True)],"local_third_derivative_positive",True),
 ("rule_09",[("pressure_positive",True),("new_harmonic_energy_large",True)],"local_third_derivative_positive",True),
]
OLD_REFUTED=("rule_10",[("pressure_rate_negative",True),("new_harmonic_energy_large",True),("initial_local_growth",False)],"local_third_derivative_positive",True)

def inner(u,v):
    # Direct exact Parseval bilinear contraction, no full convolution for k=0.
    ans=ZERO
    for p,q in zip(u,v):
        for k,a in p.items():
            b=q.get(tuple(-x for x in k))
            if b is not None:ans=add(ans,mul(a,b))
    assert ans[1]==0
    return ans[0]
def suminner(U,V,n):
    return sum((inner(U[j],V[n-j]) for j in range(n+1)),F(0))
def start(v,ph):
    # Each coefficient is a sine (0) or cosine (1) at unit wavenumber.
    axes=(2,0,1,1,2,0)
    a=[times(trig(j,not flag),F(x,2)) for j,flag,x in zip(axes,ph,v)]
    u=(plus(a[0],a[3]),plus(a[1],a[4]),plus(a[2],a[5]))
    assert not divergence(u)
    return u

def evaluate(v,ph,nu,order):
    U=[start(v,ph)];P=[];W=[curl(U[0])]
    for n in range(order):
        C=vadd(*(adv(U[j],U[n-j]) for j in range(n+1)))
        p,g=pressure(C);P.append(p)
        nxt=vmul(vadd(vmul(vlap(U[n]),nu),vmul(C,-1),vmul(g,-1)),F(1,n+1))
        assert not divergence(nxt)
        # Exact independent pressure, curl and integrated energy identities.
        source=plus(*(product(deriv(U[j][a],b),deriv(U[n-j][b],a))
             for j in range(n+1) for a in range(3) for b in range(3)))
        assert lap(p)==times(source,-1)
        wnext=curl(nxt)
        wrhs=vadd(vmul(vlap(W[n]),nu),*(vadd(adv(W[j],U[n-j]),vmul(adv(U[j],W[n-j]),-1)) for j in range(n+1)))
        assert vmul(wnext,n+1)==wrhs
        U.append(nxt);W.append(wnext)
        assert F(n+1,2)*suminner(U,U,n+1)==-nu*sum(
          (suminner([tuple(deriv(q,j) for q in u) for u in U],[tuple(deriv(q,j) for q in u) for u in U],n) for j in range(3)),F(0))
    w=[tuple(at0(q) for q in u) for u in W]
    local=[sum(w[j][i]*w[n-j][i] for j in range(n+1) for i in range(3)) for n in range(order+1)]
    z=[suminner(W,W,n)/2 for n in range(order+1)]
    e=[suminner(U,U,n)/2 for n in range(order+1)]
    h=[[at0(deriv(deriv(P[0],i),j)) for j in range(3)] for i in range(3)]
    pr=-sum(w[0][i]*h[i][j]*w[0][j] for i in range(3) for j in range(3))
    h1=[[at0(deriv(deriv(P[1],i),j)) for j in range(3)] for i in range(3)]
    pr1=-sum(w[0][i]*h1[i][j]*w[0][j]+2*w[1][i]*h[i][j]*w[0][j] for i in range(3) for j in range(3))
    high=inner(filtered(U[1],2),filtered(U[1],2))/2
    production=z[1]+nu*suminner(W,W,0)
    features=dict(pressure_positive=pr>0,pressure_negative=pr<0,pressure_rate_negative=pr1<0,
       global_Z_acceleration_positive=z[2]>0,global_Z_rate_positive=z[1]>0,
       new_harmonic_energy_large=high>e[0]/2,nonlinear_Z_production_positive=production>0,
       local_omega_large=local[0]>2*e[0],initial_local_growth=local[1]>0,energy_decay=e[1]<0)
    targets=dict(local_growth=local[1]>0,local_acceleration=local[2]>0,local_third_derivative_positive=local[3]>0)
    return dict(v=[str(x) for x in v],phase=list(ph),nu=str(nu),order=order,
       local_squared_omega_coeff=[str(x) for x in local],energy_coeff=[str(x) for x in e],enstrophy_coeff=[str(x) for x in z],
       pressure_contraction=str(pr),pressure_contraction_time_derivative=str(pr1),
       new_harmonic_energy_coefficient=str(high),nonlinear_Z_production=str(production),
       velocity_modes=[sum(len(q) for q in u) for u in U],features=features,targets=targets)

def old_inputs():
    seen=set()
    for n,seed in ((48,3701),(24,9109)):
        rng=random.Random(seed);count=0
        while count<n:
            v=tuple(rng.choice((-2,-1,0,1,2)) for _ in range(6))
            nu=rng.choice((F(1,2),F(1),F(2)))
            key=(tuple(map(F,v)),(0,)*6,nu)
            if not any(v) or key in seen:continue
            seen.add(key);count+=1
    return seen

def cases():
    seen=old_inputs();rng=random.Random(430421);rows=[]
    # Interleave two input domains in every shard, with no repeats.
    for i in range(256):
        phased=((i//4)%2==1)
        while True:
            vals=(-3,-2,-1,0,1,2,3) if not phased else tuple(F(j,2) for j in range(-5,6))
            v=tuple(F(rng.choice(vals)) for _ in range(6))
            ph=tuple(rng.randrange(2) if x else 0 for x in v) if phased else (0,)*6
            nu=rng.choice((F(1,4),F(1,2),F(3,4),F(1),F(3,2),F(2),F(3)))
            key=(v,ph,nu)
            if not any(v) or key in seen or (phased and not any(ph)):continue
            seen.add(key);rows.append((i,v,ph,nu));break
    return rows

def audit_query(out,name,rows,antecedent,target,bad,seconds,compile_only):
    def val(r,k):return (r["features"] if k in r["features"] else r["targets"])[k]
    def match(r,terms):return all(val(r,k)==x for k,x in terms)
    q=antecedent+[(target,bad)];n=len(rows)
    bits=(n-1).bit_length();keys=sorted({k for k,_ in q});ids={k:bits+i+1 for i,k in enumerate(keys)}
    # Binary selector and predicate equivalences, not one-hot quadratic clauses.
    def forbid(i):return [-(j+1) if i>>j&1 else j+1 for j in range(bits)]
    cs=[forbid(i) for i in range(n,1<<bits)]
    for i,r in enumerate(rows):
        cs.extend(forbid(i)+[ids[k] if val(r,k) else -ids[k]] for k in keys)
    cs.extend([ids[k] if x else -ids[k]] for k,x in q)
    # Exhaustively audit encoding on every index, both possible truth values of each queried predicate.
    for i in range(1<<bits):
        for pvals in itertools.product((False,True),repeat=len(keys)):
            assign={j+1:bool(i>>j&1) for j in range(bits)}
            assign.update({ids[k]:x for k,x in zip(keys,pvals)})
            actual=all(any(assign[abs(x)]==(x>0) for x in c) for c in cs)
            expected=i<n and all(val(rows[i],k)==x for k,x in zip(keys,pvals)) and match(rows[i],q)
            assert actual==expected
    valid=[r for r in rows if match(r,q)]
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf %d %d\n"%(bits+len(keys),len(cs))+"".join(" ".join(map(str,c))+" 0\n" for c in cs))
    row=dict(rule=name,antecedent=antecedent,target=target,counterexample_target=bad,
        support=sum(match(r,antecedent) for r in rows),counterexamples=len(valid),status="UNKNOWN",
        source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),clauses=len(cs))
    if not compile_only:
        p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
          "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
        try:a=json.loads(p.stdout)
        except ValueError:a={}
        st=a.get("status","UNKNOWN")
        row["core"]={k:a.get(k) for k in ("status","solve_s","audit_s","certificate")}
        if p.returncode==0 and st=="SAT":
            tokens=cert.read_text().split();assert tokens[0]=="v"
            pos={int(s) for s in tokens[1:] if int(s)>0}
            i=sum(1<<j for j in range(bits) if j+1 in pos)
            assert i<n and valid
            w=rows[i];again=evaluate(tuple(map(F,w["v"])),tuple(w["phase"]),F(w["nu"]),3)
            assert match(again,q) and w["targets"]==again["targets"] and w["features"]==again["features"]
            row.update(status="SAT",witness=w)
        elif p.returncode==0 and st=="UNSAT":
            assert not valid;row.update(status="UNSAT")
        elif st not in ("UNKNOWN","TIMEOUT","AUDIT_LIMIT"):raise RuntimeError((name,st,p.stderr))
        if cert.exists():row["certificate_sha256"]=hashlib.sha256(cert.read_bytes()).hexdigest()
    print("NS04_RULE",json.dumps(row),flush=True);return row

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True)
    p.add_argument("--shard",type=int,choices=range(4),required=True);p.add_argument("--seconds",type=float,default=10)
    p.add_argument("--compile-only",action="store_true");a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    rows=[];high=[]
    for i,v,ph,nu in cases()[a.shard::4]:
        r=evaluate(v,ph,nu,3);r["id"]=i;rows.append(r)
        if len(rows)%8==0:print("NS04_JETS",json.dumps(dict(shard=a.shard,completed=len(rows))),flush=True)
    (out/"jets3.json").write_text(json.dumps(rows,indent=2))
    # Explicit calls avoid argument-order ambiguity; freeze the list before inspecting holdout.
    results=[audit_query(out,name,rows,ante,target,bad,a.seconds,a.compile_only)
        for name,ante,target,bad in RULES+[OLD_REFUTED]]
    (out/"rules.json").write_text(json.dumps(results,indent=2))
    # Predetermined first eight of each shard, independent of rule outcomes.
    for r in rows[:8]:
        d=evaluate(tuple(map(F,r["v"])),tuple(r["phase"]),F(r["nu"]),5);d["id"]=r["id"]
        for k in ("local_squared_omega_coeff","energy_coeff","enstrophy_coeff","velocity_modes"):
            assert d[k][:4]==r[k]
        assert d["features"]==r["features"] and d["targets"]==r["targets"]
        high.append(d);print("NS04_ORDER5",json.dumps(d),flush=True)
        (out/"jets5.json").write_text(json.dumps(high,indent=2))
    summary=dict(shard=a.shard,fields=len(rows),fifth_order=len(high),rules=results,
         universal_regularity="UNKNOWN",registered_nhc_certificate=False,
         scope="Finite exact Eulerian initial Taylor coefficients, not time-interval enclosure.")
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print("NS04_SUMMARY",json.dumps(dict(shard=a.shard,fields=len(rows),fifth_order=len(high),
      sat=sum(r["status"]=="SAT" for r in results),unsat=sum(r["status"]=="UNSAT" for r in results),
      unknown=sum(r["status"]=="UNKNOWN" for r in results))),flush=True)
if __name__=="__main__":main()
