"""R3 helical shell outer envelopes driven through unmodified CORE 0.41.25."""
from fractions import Fraction as Q
from pathlib import Path
import argparse,hashlib,json,sys
# On repository checkout, call with PYTHONPATH as printed in the report.
from integration.ns_residual import attempt, run
from integration.ns_residual_audit import audit
from integration.ns_residual_contract import validate,MAX_STEPS,VERSION
from integration.runtime import Budget,digest,INTEGRATION_VERSION
GRID=10**30
def ceil(x):
    return Q(-(-x.numerator*GRID//x.denominator),GRID)
def down_exp(q):
    # Positive Taylor lower bound on exp(q), reciprocal upper bound on exp(-q).
    term=total=Q(1)
    for k in range(1,33):
        term*=q/k;total+=term
    return ceil(1/total)
def task(A,delta,radius,T=Q(5),K=Q(2),source_hash=None,units_nu=Q(1),sym_half=True):
    if source_hash is None:
        source_hash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    a=(1-delta)**2
    c=Q(1,2) if sym_half else Q(1)
    cross=Q(1,2) if sym_half else Q(1)
    N=64
    dt=T/N
    seg=[]
    for i in range(N):
        q=down_exp(a*i*dt)
        m2=ceil(cross*cross*units_nu*units_nu*A*A*q*q)
        f=ceil(c*units_nu*units_nu*K*delta/(1-delta)*A*A*q*q)
        g1=ceil(c*units_nu*(1+delta)*A*q)
        seg.append(dict(duration=str(dt/units_nu),m2=[str(m2)],f=[str(f)],g1=[str(g1)],jump="0"))
    v_end=ceil(c*units_nu*A/(1-delta)*down_exp(a*T))
    return dict(kind="ns_residual",viscosity=str(units_nu),initial_error=str(c*radius*units_nu),segments=seg,
        source=dict(id="R3_HELICAL_SHELL_HEAT_REFERENCE_FULL_CONTINUUM",sha256=source_hash,domain="R3",norms="full_chi_euclidean"),max_halvings=12),v_end
def quick(t):
    nu,x=validate(t);budget=Budget(120)
    cert=dict(version=VERSION,task_sha256=digest(t),rows=[])
    for i,seg in enumerate(t["segments"]):
        lo=Q(0)
        while lo<1:
            w=Q(1)
            while w>1-lo:w/=2
            found=None
            for _ in range(t["max_halvings"]+1):
                found=attempt(nu,x,seg,lo,lo+w,budget)
                if found:break
                w/=2
                if w<Q(1,2**t["max_halvings"]):break
            if not found or len(cert["rows"])>=MAX_STEPS:return cert,audit(t,cert,budget)
            found["segment"]=i;cert["rows"].append(found)
            x=Q(found["error_upper"]);lo=Q(found["hi"])
    return cert,audit(t,cert,budget)
def status(A,d,r,units_nu=1,sym_half=True):
    t,end=task(Q(A),Q(d),Q(r),units_nu=Q(units_nu),sym_half=sym_half);c,a=quick(t);E=Q(a["error_upper"]);pass_=a["outcome"]=="CONDITIONAL_ENVELOPE" and E+end<Q(units_nu)
    print(A,d,r,"PASS" if pass_ else "UNKNOWN",len(c["rows"]),float(E/Q(units_nu)),float((end+E)/Q(units_nu)) if a["outcome"]=="CONDITIONAL_ENVELOPE" else None,a["time_covered"],flush=True)
    return pass_,t,end,c,a
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,default=Path("runs"));p.add_argument("--search",action="store_true");a=p.parse_args()
    if a.search:
        for A,ds in [(2,[3,4,5,6]),(3,[5,6,7,8]),(4,[8,9,10,11]),(5,[11,12,13,14]),(6,[15,16,17]),(7,[17,18,19])]:
            for n in ds:
                d=Q(1,10**n); r=d
                ok,*_=status(A,d,r)
                if ok:break
        return
    cases=json.loads(Path("cases.json").read_text())
    root=a.out;root.mkdir(exist_ok=True,parents=True)
    class Controller:
        def __init__(self,out):self.out=out
    result=[]
    for v in cases:
        A=Q(v["A"]);delta=Q(v["delta"]);r=Q(v["radius"]);T=Q(v.get("T","5"));K=Q(v.get("K","2"))
        U=Q(v.get("units_nu","1"));t,end=task(A,delta,r,T,K,units_nu=U,sym_half=v.get("sym_half",True))
        folder=root/v["id"];folder.mkdir(exist_ok=True)
        (folder/"task.json").write_text(json.dumps(t,indent=2)+"\n")
        outcome=run(Controller(folder/"checkpoints"),t,folder,Budget(120))
        cr=json.loads((folder/"residual_certificate.json").read_text());ind=audit(t,cr,Budget(120));E=Q(ind["error_upper"])
        complete=ind["outcome"]=="CONDITIONAL_ENVELOPE"
        final=dict(v,core_version=INTEGRATION_VERSION,reference_chi_minus1_upper=str(end) if complete else None,error_upper=str(E),entry_upper=str(end+E) if complete else None,dimensionless_entry=str((end+E)/U) if complete else None,physical_chi_minus1_over_nu_upper=str((end+E)/U/(Q(1,2) if v.get("sym_half",True) else Q(1))) if complete else None,core_outcome=ind["outcome"],time_covered=ind["time_covered"],steps=len(cr["rows"]),status="PASS" if complete and end+E<U else "UNKNOWN",independent_audit=ind)
        (folder/"verdict.json").write_text(json.dumps(final,indent=2)+"\n");result.append(final)
        print(v["id"],final["status"],len(cr["rows"]),float((end+E)/U) if complete else None,flush=True)
    (root/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main()
