#!/usr/bin/env python3
"""GRAND10: direct certified Newton potential pairing, exact compact initial jets."""
import argparse,hashlib,itertools,json,sys
from fractions import Fraction as Q
from functools import lru_cache
from math import comb,lcm
from pathlib import Path
import ns_sat_grand09 as v9

v8,v7,p,geo,core,lg,require,dump,nl=v9.v8,v9.v7,v9.p,v9.geo,v9.core,v9.lg,v9.require,v9.dump,v9.nl
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_DIRECT_NEWTON_PRESSURE_INITIAL_NU1"
SOURCE="871c9b180dfb06c7364f2697088e1a022b9f203c"
IJ=p.IJ
L=lcm(*range(1,129))
ORDERS=(12,24,40)

def diff(f,j):
    terms={}
    for key,c in f.items():
        for i,(m,d) in enumerate(key[j]):
            factors=list(key[j]);factors[i]=(m,d+1)
            k=key[:j]+(tuple(sorted(factors)),)+key[j+1:]
            terms[k]=terms.get(k,Q(0))+c
    return {k:v for k,v in terms.items() if v}

def fields(spec):
    u=geo.field(spec);w=list(map(p.lift,geo.curl(u)))
    A=[[p.lift(geo.deriv(u[i],j)) for j in range(3)] for i in range(3)]
    W=[[diff(w[i],j) for j in range(3)] for i in range(3)]
    require(not p.add(*[(A[i][i],1) for i in range(3)]) and
            not p.add(*[(W[i][i],1) for i in range(3)]),"solenoidal fields")
    R=p.traceprod(A,A);G=p.traceprod(W,W)
    require(G==p.add(*[(diff(diff(p.mul(w[i],w[j]),i),j),1) for i,j in IJ]),"double divergence replay")
    require(p.integ(R)==p.integ(G)==0,"mean zero sources")
    return R,G

@lru_cache(None)
def power(keys):
    a=(1,)
    for m,d in keys:a=geo.mul(a,geo.poly(m,d))
    return a

@lru_cache(None)
def shifted(keys):
    a=power(keys)
    return tuple(sum(a[i]*comb(i,j)*2**j*(-1)**(i-j) for i in range(j,len(a))) for j in range(len(a)))

def eval_poly(a,t):
    v=Q(0)
    for c in reversed(a):v=v*t+c
    return v

@lru_cache(None)
def corr(a,b):
    # L*c(t), c(t)=2 int_t^1 f(2v-1) g(2(v-t)-1) dv; 0<=t<=1.
    # Only equal reflection parity contributes to even cube average.
    require(sum(m-d for m,d in a+b)%2==0,"odd correlation pair")
    f=shifted(a);g=shifted(b);out=[0]*(len(f)+len(g))
    for j,y in enumerate(g):
        if not y:continue
        for k in range(j+1):
            z=2*y*comb(j,k)*(-1)**(j-k)
            for i,x in enumerate(f):
                if not x:continue
                den=i+k+1;require(L%den==0,"correlation denominator")
                q=z*x*(L//den)
                out[j-k]+=q;out[i+j+1]-=q
    require(Q(out[0],L)==geo.moment(tuple(sorted(a+b))) and sum(out)==0,"correlation endpoint replay")
    # Independent integration at t=1/2, in the original x variable.
    fa=power(a);gb=power(b)
    gs=tuple(sum(gb[i]*comb(i,j)*(-1)**(i-j) for i in range(j,len(gb))) for j in range(len(gb)))
    val=sum((Q(c,i+1) for i,c in enumerate(geo.mul(fa,gs))),Q(0))
    require(eval_poly(out,Q(1,2))/L==val,"correlation midpoint replay")
    return tuple(out)

def correlation(R,G):
    # Csym(t)=average over sign flips of int G(x) R(x-2t) dx.
    # A common denominator permits exact integer tensor accumulation.
    triples={}
    for a,v in G.items():
        for b,w in R.items():
            if any(sum(m-d for m,d in x+y)%2 for x,y in zip(a,b)):continue
            k=tuple(tuple(sorted((x,y))) for x,y in zip(a,b))
            triples[k]=triples.get(k,Q(0))+v*w
    triples={k:v for k,v in triples.items() if v}
    require(bool(triples),"empty correlation")
    terms=[]
    for k,v in triples.items():
        require(v.denominator==1,"noninteger source coefficient")
        terms.append((v.numerator,*(corr(*axis) for axis in k)))
    D=max(len(a)-1 for _,*axes in terms for a in axes)
    n=D+1
    C=[[0]*n for _ in range(n*n)]
    for coef,a,b,c in terms:
        aa=[(i,x*coef) for i,x in enumerate(a) if x]
        bb=[(j,y) for j,y in enumerate(b) if y]
        cc=[(k,z) for k,z in enumerate(c) if z]
        for i,x in aa:
            for j,y in bb:
                row=C[i*n+j];xy=x*y
                for k,z in cc:row[k]+=xy*z
    require(Q(C[0][0],L**3)==p.inner(G,R),"correlation origin replay")
    M=lcm(*range(1,n+1));weights=[M//(i+1) for i in range(n)]
    mass=sum(weights[i]*weights[j]*sum(x*w for x,w in zip(C[i*n+j],weights))
             for i in range(n) for j in range(n))
    require(Q(mass,M**3*L**3)==p.integ(G)*p.integ(R)/64,"correlation integral replay")
    # Replay evaluation at (1/2,1/2,1/2) from factorized terms.
    mid=[2**(D-i) for i in range(n)]
    a0=sum(mid[i]*mid[j]*sum(x*w for x,w in zip(C[i*n+j],mid))
           for i in range(n) for j in range(n))
    a1=sum(coef*eval_poly(a,Q(1,2))*eval_poly(b,Q(1,2))*eval_poly(c,Q(1,2))
           for coef,a,b,c in terms)
    require(Q(a0,2**(3*D))==a1,"tensor correlation replay")
    digest=hashlib.sha256(json.dumps(C,separators=(",",":")).encode()).hexdigest()
    return D,C,digest

@lru_cache(None)
def angular(D,N):
    # H_N(a,b)=sum_{m<=N} binom(2m,m)/8^m * (1-a^2-b^2)^m.
    # Integral monomial moments with denominator 8^N M^2.
    A=[[0]*(N+1) for _ in range(N+1)]
    for m in range(N+1):
        f=comb(2*m,m)*8**(N-m)
        for i in range(m+1):
            for j in range(m-i+1):
                A[i][j]+=f*comb(m,i)*comb(m-i,j)*(-1)**(i+j)
    require(all(A[i][j]==A[j][i] for i in range(N+1) for j in range(N+1)),"kernel symmetry")
    require(A[0][0]==sum(comb(2*m,m)*8**(N-m) for m in range(N+1)) and
            sum(A[0])==8**N,"kernel axis replay")
    M=lcm(*range(1,D+2*N+2))
    B=[[M//(j+2*a+1) for a in range(N+1)] for j in range(D+1)]
    V=[[sum(x*A[a][b] for a,x in enumerate(row)) for b in range(N+1)] for row in B]
    J=[[sum(x*y for x,y in zip(v,row)) for row in B] for v in V]
    require(all(J[i][j]==J[j][i] and J[i][j]>0 for i in range(D+1) for j in range(D+1)),"angular moment replay")
    return J,8**N*M*M

def integrate(D,C,N):
    # Each positive cube sector uses (r,ra,rb). Sum radial monomial integrals.
    J,den=angular(D,N);n=D+1;M=lcm(*range(1,3*D+3))
    W=[0,0]+[M//i for i in range(2,3*D+3)]
    totals=[0,0,0]
    for i in range(n):
        for j in range(n):
            row=C[i*n+j]
            for k,x in enumerate(row):
                if x:
                    z=x*W[i+j+k+2]
                    totals[0]+=z*J[j][k]
                    totals[1]+=z*J[i][k]
                    totals[2]+=z*J[i][j]
    return Q(sum(totals),den*M*L**3)

def atan_interval(x,n):
    s=sum(((-1)**i*x**(2*i+1)/Q(2*i+1) for i in range(n)),Q(0))
    t=s+(-1)**n*x**(2*n+1)/Q(2*n+1)
    return min(s,t),max(s,t)

@lru_cache(None)
def prefactor():
    a,b=atan_interval(Q(1,5),32);c,d=atan_interval(Q(1,239),32)
    pi0,pi1=16*a-4*d,16*b-4*c
    s0=Q(1414213562373095048801688,10**24);s1=s0+Q(1,10**24)
    require(3<pi0<pi1<4 and s0*s0<2<s1*s1,"constant interval")
    return Q(8)/(pi1*s1),Q(8)/(pi0*s0)

def bound(S,M,N):
    # |t|<=1/2 in the binomial series; angular error <=2^-N.
    # Three sector integrals of r have total mass 3/2.
    err=Q(3,2)*M/Q(2)**N
    a,b=prefactor()
    v=[-x*y for x in (a,b) for y in (S-err,S+err)]
    return dict(order=N,integral=str(S),error=str(err),lower=str(min(v)),upper=str(max(v)))

def direct(spec,prev):
    R,G=fields(spec);D,C,digest=correlation(R,G)
    r2=p.inner(R,R);g2=p.inner(G,G)
    require(r2==Q(prev["base"]["source_norm2"]) and r2>0 and g2>=0,"source norm")
    M,e=nl.root_cap(r2*g2);nl.check_root(r2*g2,M,e)
    stages=[bound(integrate(D,C,N),M,N) for N in ORDERS]
    oldlo,oldhi=v9.audit(prev)
    lo=max([oldlo]+[Q(s["lower"]) for s in stages])
    hi=min([oldhi]+[Q(s["upper"]) for s in stages])
    require(lo<=hi,"independent pressure methods disagree")
    return dict(D=D,correlation_sha256=digest,source_norm2=str(r2),test_norm2=str(g2),
        norm_cap=str(M),root_exponent=e,stages=stages,old_lower=str(oldlo),old_upper=str(oldhi),
        lower=str(lo),upper=str(hi)),C

def audit(z,prev,C):
    oldlo,oldhi=v9.audit(prev)
    require((Q(z["old_lower"]),Q(z["old_upper"]))==(oldlo,oldhi),"parent pressure interval")
    r2,g2,M=map(Q,(z["source_norm2"],z["test_norm2"],z["norm_cap"]))
    require(r2==Q(prev["base"]["source_norm2"]) and g2>=0,"source norm")
    nl.check_root(r2*g2,M,z["root_exponent"])
    require(hashlib.sha256(json.dumps(C,separators=(",",":")).encode()).hexdigest()==z["correlation_sha256"],"correlation digest")
    require([s["order"] for s in z["stages"]]==list(ORDERS),"quadrature orders")
    for s in z["stages"]:
        require(s==bound(integrate(z["D"],C,s["order"]),M,s["order"]),"direct kernel replay")
    lo=max([oldlo]+[Q(s["lower"]) for s in z["stages"]]);hi=min([oldhi]+[Q(s["upper"]) for s in z["stages"]])
    require(lo<=hi and Q(z["lower"])==lo and Q(z["upper"])==hi,"intersection replay")
    return lo,hi

def refined(z,prev):
    lo,hi=Q(z["lower"]),Q(z["upper"]);b=dict(prev["base"])
    b["pressure_dev_pair"]=str(Q(b["pressure_iso"])-(lo+hi)/2)
    b["pressure_radius"]=str((hi-lo)/2)
    return b

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    _,_,_,cases,_=p.prev.panel();profiles=p.parent.SPECS+p.FRESH
    for i,spec in enumerate(p.FRESH,len(p.parent.SPECS)):
        stats=p.parent.moments(spec)
        for q,s in itertools.product((1,4,16,128,512),(-1,1)):
            cases.append(p.fresh_jet(i,stats,q,s,"FRESH_STRESS" if q>=128 else "FRESH"))
    require(len(cases)==112,"frozen GRAND09 panel")
    prev=[];evidence=[];correlations=[]
    for i,spec in enumerate(profiles):
        a=v9.profile(spec);z,C=direct(spec,a)
        audit(z,a,C);prev.append(a);evidence.append(z);correlations.append(C)
        print("NS_GRAND10_PROFILE",i,"sign",v8.classify(Q(z["lower"]),Q(z["upper"])),flush=True)
    oldbases=[v9.refined(a) for a in prev];bases=[refined(z,a) for z,a in zip(evidence,prev)]
    before=[v8.row(c,oldbases[c["profile"]]) for c in cases]
    rows=[v8.row(c,bases[c["profile"]]) for c in cases]
    require(sum(r["growth_sign"]=="POSITIVE" for r in before)==44 and
            all(r["pressure_sign"]=="UNKNOWN" for r in before),"GRAND09 regression")
    for o,r in zip(before,rows):
        require(o["growth_sign"]==r["growth_sign"] and all(
            Q(o[k+"_lower"])<=Q(r[k+"_lower"])<=Q(r[k+"_upper"])<=Q(o[k+"_upper"])
            for k in ("pressure","Z_ddot")),"physical nesting")
    dump(out/"candidates.json",dict(scope=SCOPE,source_parent=SOURCE,source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)),grand09_sha256=lg.sha(Path(v9.__file__)),
        profiles=profiles,cases=cases,projection_evidence=prev,direct_evidence=evidence,old_rows=before,rows=rows))
    data=json.loads((out/"candidates.json").read_text())
    require(data["projection_evidence"]==prev and data["direct_evidence"]==evidence and
            data["cases"]==cases and data["old_rows"]==before and data["rows"]==rows,"archive replay")
    for z,a,C in zip(data["direct_evidence"],prev,correlations):audit(z,a,C)
    for c,r in zip(data["cases"],data["rows"]):v8.replay(c,bases[c["profile"]],r)
    tests={
        "pressure_positive":lambda r:r["pressure_sign"]=="POSITIVE",
        "pressure_negative":lambda r:r["pressure_sign"]=="NEGATIVE",
        "pressure_unknown":lambda r:r["pressure_sign"]=="UNKNOWN",
        "growth_acceleration":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="POSITIVE",
        "growth_deceleration":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="NEGATIVE",
        "growth_curvature_unknown":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="UNKNOWN",
        "negative_control":lambda r:False}
    pools={k:{i+1 for i,r in enumerate(rows) if f(r)} for k,f in tests.items()}
    receipts={k:core.native(out,k,rows,v,"SAT" if v else "UNSAT") for k,v in pools.items()}
    tamper=0;z=evidence[0];a=prev[0];C=correlations[0]
    for key in ("integral","error","lower","upper"):
        bad=json.loads(json.dumps(z));s=bad["stages"][-1];s[key]=str(Q(s[key])+1)
        try:audit(bad,a,C)
        except ValueError:tamper+=1
        else:raise ValueError("altered kernel receipt accepted")
    ratios=[(Q(r["pressure_upper"])-Q(r["pressure_lower"]))/
            (Q(o["pressure_upper"])-Q(o["pressure_lower"])) for o,r in zip(before,rows)
            if Q(o["pressure_upper"])>Q(o["pressure_lower"])]
    summary=dict(scope=SCOPE,cases=len(rows),profiles=len(profiles),kernel_orders=list(ORDERS),
        counts={k:len(v) for k,v in pools.items()},growth_cases=44,narrowed_pressure=sum(x<1 for x in ratios),
        width_ratio_mean=str(sum(ratios)/len(ratios)) if ratios else "0",
        profile_pressure=[dict(lower=z["lower"],upper=z["upper"],sign=v8.classify(Q(z["lower"]),Q(z["upper"]))) for z in evidence],
        tamper_controls=tamper,native_sat=sum(v["status"]=="SAT" for v in receipts.values()),
        native_unsat=sum(v["status"]=="UNSAT" for v in receipts.values()),decisions=receipts,
        scope_limit="Exact compact initial jets, direct whole-space Newton pressure pairing; no time enclosure",
        open_obligation="Bound signed integrated enstrophy growth on actual arbitrary-data smooth R3 prefixes",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary);print("NS_GRAND10_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
