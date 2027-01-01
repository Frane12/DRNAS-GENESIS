"""R3 multiband helical heat-reference certificates through unmodified CORE audit.
Full continuous Fourier bounds; exact rational time/source envelopes and
first-touch certificate search. No PDE proof is delegated to the scalar checker.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import argparse,hashlib,json,sys
# CORE audit can format exact large accumulated rational Lyapunov budgets.
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(100000)
from integration.ns_residual import upward,exponential_upper,attempt as old_attempt
from integration.ns_residual_audit import audit
from integration.ns_residual_contract import validate,integral,MAX_STEPS,VERSION
from integration.runtime import Budget,digest,INTEGRATION_VERSION
GRID=10**30
def ceil(x):return Q(-(-x.numerator*GRID//x.denominator),GRID)
def floor_sqrt(x):
    assert x>0
    return Q(isqrt(x.numerator*GRID*GRID//x.denominator),GRID)
def sqrtup(x):
    assert x>=0
    return Q(0) if x==0 else floor_sqrt(x)+Q(1,GRID)
def down_exp(q):
    term=total=Q(1)
    for k in range(1,41):
        term*=q/k;total+=term
    return ceil(1/total)
def angular_opposite(K):
    assert K>=1
    x=1-1/K
    # Uniform spherical measure t=sin²(theta/2); cap K, strongest t nearest 1.
    low=Q(0) if x==0 else x*floor_sqrt(x)
    return min(Q(1),ceil(2*K*(1-low)/3))
def parse(b):
    n=dict(A=Q(b["A"]),lo=Q(b["lo"]),hi=Q(b["hi"]),K=Q(b.get("K","2")),sign=int(b["sign"]),conditional=bool(b.get("conditional",False)))
    assert n["A"]>=0 and 0<n["lo"]<=n["hi"] and n["K"]>=1 and n["sign"] in (-1,1)
    return n
def coefficient(x,y=None):
    if y is None:
        # self coefficient; conditional radial cap improves E|r-s|<=diameter/2
        val=sqrtup(x["K"])*(x["hi"]-x["lo"])/(2*x["lo"])
        if x["conditional"]:val/=2
        return min(Q(1,2),ceil(val))
    K=min(x["K"],y["K"])
    if x["sign"]==y["sign"]:
        rad=max(abs(x["lo"]-y["hi"]),abs(x["hi"]-y["lo"]))
        return min(Q(1),ceil(sqrtup(K)*rad/floor_sqrt(x["lo"]*y["lo"])))
    rat=max(Q(1),x["hi"]/y["lo"],y["hi"]/x["lo"])
    radial=(rat+1)/(2*floor_sqrt(rat))
    return min(Q(1),ceil(radial*angular_opposite(K)))
def time_mesh(T,bands,n=48):
    tt={T*i/n for i in range(n+1)}
    # Resolve each band until its exponential has become truly tiny, rather
    # than carrying exp(-4) across the next long slab.
    thermal=[Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(1),Q(3,2),Q(2),Q(3),Q(4),Q(6),Q(8),Q(12),Q(16),Q(24),Q(32),Q(40),Q(48)]
    for b in bands:
        for z in thermal:
            t=z/b["lo"]**2
            if t<T:tt.add(t)
    return sorted(tt)
def task(case):
    bands=[parse(b) for b in case["bands"]]
    U=Q(case.get("units_nu","1"));T=Q(case.get("T","5"));eta=Q(case["radius"])
    assert 0<eta<2 and 0<U<=10**6
    terms=[]
    for i,b in enumerate(bands):
        terms.append((i,i,coefficient(b)))
        for j in range(i):
            terms.append((j,i,coefficient(bands[j],b)))
    ts=time_mesh(T,bands)
    assert len(ts)-1<=128
    segments=[]
    for a,b in zip(ts,ts[1:]):
        ew=[down_exp(x["lo"]**2*a) for x in bands]
        # CORE x=E/2; reference mixed coefficient M/2 and full residual F/2.
        m=U*sum(x["A"]*e for x,e in zip(bands,ew))/2
        f=U*U*sum(c*bands[i]["A"]*bands[j]["A"]*ew[i]*ew[j] for i,j,c in terms)/2
        g=U*sum(x["hi"]*x["A"]*e for x,e in zip(bands,ew))/2
        segments.append(dict(duration=str((b-a)/U),m2=[str(ceil(m*m))],f=[str(ceil(f))],g1=[str(ceil(g))],jump="0"))
    end=ceil(U*sum(x["A"]/x["lo"]*down_exp(x["lo"]**2*T) for x in bands)/2)
    src=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    t=dict(kind="ns_residual",viscosity=str(U),initial_error=str(U*eta/2),segments=segments,
           source=dict(id="R3_MULTIBAND_HELICAL_PROJECTED_KERNEL",sha256=src,domain="R3",norms="full_chi_euclidean"),max_halvings=12)
    return t,end,[(i,j,str(c)) for i,j,c in terms]
FRACS=tuple(sorted({Q(1,10**x) for x in range(1,13)}|{Q(1,2**x) for x in range(1,15)}|{Q(3,4),Q(7,8),Q(9,10),Q(99,100)}))
def improved_attempt(nu,x,seg,lo,hi,budget):
    # A small but strictly positive original scalar chi^1 reserve; independent
    # CORE audit checks every proposed rational row. It is not a D3 allocation.
    delta=Q(1,1000);ceilbar=(1-delta)*nu
    if x>=ceilbar:return None
    m2=integral(seg,"m2",lo,hi);force=integral(seg,"f",lo,hi)
    # Choose the smallest candidate barrier that works: both a and exp bound
    # monotone in barrier, so later barriers cannot yield a lower propagated x.
    for frac in FRACS:
        budget.left();b=x+frac*(ceilbar-x);arg=m2/(ceilbar-b)
        if arg>1:break
        expo=exponential_upper(arg);upper=upward(expo*(x+force))
        if upper<b:
            return dict(lo=str(lo),hi=str(hi),delta=str(delta),barrier=str(b),exp_upper=str(expo),error_upper=str(upper))
    return None
def certify(case,mode="improved"):
    t,end,pairs=task(case);nu,x=validate(t);budget=Budget(120)
    cert=dict(version=VERSION,task_sha256=digest(t),rows=[])
    fn=improved_attempt if mode=="improved" else old_attempt
    stop=False
    for i,seg in enumerate(t["segments"]):
        lo=Q(0)
        while lo<1:
            w=Q(1)
            while w>1-lo:w/=2
            found=None
            for _ in range(t["max_halvings"]+1):
                found=fn(nu,x,seg,lo,lo+w,budget)
                if found:break
                w/=2
                if w<Q(1,2**t["max_halvings"]):break
            if found is None or len(cert["rows"])>=MAX_STEPS:
                stop=True;break
            found["segment"]=i;cert["rows"].append(found)
            x=Q(found["error_upper"]);lo=Q(found["hi"])
        if stop:break
    check=audit(t,cert,budget)
    E=Q(check["error_upper"]);complete=check["outcome"]=="CONDITIONAL_ENVELOPE"
    final=dict(case=case,mode=mode,core_version=INTEGRATION_VERSION,coefficient_matrix=pairs,
               source_segments=len(t["segments"]),steps=len(cert["rows"]),core_outcome=check["outcome"],
               status="PASS" if complete and E+end<nu else "UNKNOWN",
               physical_chi_minus1_over_nu_upper=str(2*(end+E)/nu) if complete else None,
               reference_chi_minus1_over_nu_upper=str(2*end/nu) if complete else None,
               physical_error_over_nu_upper=str(2*E/nu),covered_time=str(Q(check["time_covered"])*nu),
               independent_core_audit=check)
    return final,t,cert
def common(A,d,minor="0",cond=False,K="2",eta=None,units="1",id=None):
    A=Q(A);d=Q(d);minor=Q(minor)
    assert 0<=minor<A
    bs=[dict(A=str(A-minor),sign=1,lo=str(1-d),hi=str(1+d),K=K,conditional=cond)]
    if minor:bs.append(dict(A=str(minor),sign=-1,lo=str(1-d),hi=str(1+d),K=K,conditional=cond))
    return dict(id=id or f"A{A}-d{d}-minus{minor}",bands=bs,radius=str(d if eta is None else Q(eta)),units_nu=units)
def printrow(v):
    ent=v["physical_chi_minus1_over_nu_upper"]
    print(v["case"]["id"],v["status"],v["steps"],float(Q(ent)) if ent else None,flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--cases",type=Path,default=Path("cases.json"));p.add_argument("--out",type=Path,default=Path("runs"));a=p.parse_args()
    cases=json.loads(a.cases.read_text());a.out.mkdir(parents=True,exist_ok=True)
    summ=[]
    for case in cases:
        v,t,c=certify(case);printrow(v)
        folder=a.out/case["id"];folder.mkdir(exist_ok=True)
        compact=dict(v)
        details=compact.pop("independent_core_audit")
        # The exact certificate is the authoritative replay input. Keep all
        # scalar acceptance fields and hash the full native audit including
        # optional very long rational Lyapunov budgets.
        compact["native_audit_sha256"]=hashlib.sha256(json.dumps(details,sort_keys=True,separators=(",",":"),ensure_ascii=False).encode()).hexdigest()
        compact["native_audit"]={k:x for k,x in details.items() if k!="lyapunov_energy_budget"}
        for n,o in [("task.json",t),("residual_certificate.json",c),("verdict.json",compact)]:
            (folder/n).write_text(json.dumps(o,indent=2)+"\n")
        summ.append({k:x for k,x in compact.items() if k!="native_audit"})
    (a.out/"summary.json").write_text(json.dumps(summ,indent=2)+"\n")
if __name__=="__main__":main()
