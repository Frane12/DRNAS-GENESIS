"""Temporal overlap, geometric reserve and alternating-growth obstruction.
Exact algebra and scalar fixtures are not a global regularity theorem.
"""
import csv,io,json,zipfile,hashlib,math,itertools,subprocess,sys
from fractions import Fraction as F
from pathlib import Path
out=Path("desync-reserve-output");out.mkdir(exist_ok=True)
sources=[
 ("A96_nu008","fine96.zip","aed3e71959987b98ecd5552b8778c380b302fc1f9180a1884c93ca37778da9bb"),
 ("A48_nu008","a48.zip","fcb89b635eec6bf0fede4b5602681978067a33902e1e8b78fdd8afbc395f51ba"),
 ("B48_nu008","b48.zip","4f98175ce51fb6bb0fc2a995b002ac6a3b926713a0ddbd9befd76806b4990b4e"),
 ("A48_nu002","a02.zip","09637fe0608dad20472bc820257f77fd69ba70e73cbb7b8dac467fdeae2eb4c8"),
 ("B48_nu002","b02.zip","9dd7f3f4b3c7f32217bbd0ae7a3088d8bbb4687327655556eb247c79c6a06e24"),
 ("A48_early","early.zip","9f66cf69fa8f8b26474b684036e130e3339323a56def8509db39facaafefac2b")]
def read(path,digest):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
    with zipfile.ZipFile(path) as a:
        n=[n for n in a.namelist() if n=="trace.csv" or n.endswith("/trace.csv")]
        assert len(n)==1,n
        return [{k:float(v) for k,v in x.items()} for x in csv.DictReader(io.StringIO(a.read(n[0]).decode()))]
def write(name,data):
    if data:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def pos(x):return max(0,x)
def contributions(f,q):
    overlap=min(pos(f),pos(q))
    mismatch=pos(pos(f)-pos(q))
    discharge=pos(f-q)
    recharge=pos(q-f)
    return dict(Z_signed=f,Q_half_signed=q,Z_positive=pos(f),Z_negative=pos(-f),
      overlap=overlap,mismatch=mismatch,discharge=discharge,recharge=recharge,
      Q_positive=pos(q),Q_negative=pos(-q))
def summarize(label,g):
    E0=g[0]["E"];rows=[];terms=[];rates=[]
    for r in g:
        z,q=r["Z"],r["Q"]
        h=.5*math.log(E0*q/(2*z*z))
        assert h>=-1e-10
        f=r["F"]/z;v=r["Qdot"]/(2*q)
        rates.append((f,v))
        rq=r["RQ"];W=r["Y"]*((rq-1)/rq**4 if rq>1 else 0)
        rows.append(dict(t=r["t"],E=r["E"],Z=z,Q=q,h=h,f=f,q=v,Y=r["Y"],W=W,
          **contributions(f,v),tailQ=r["tailQ"],tailL=r["tailL"]))
    # Exact endpoint accounting for piecewise affine interpolation of log Z, half log Q.
    total={k:0. for k in contributions(0,0)};clock=weighted=0.;joint_time=0.;mis_time=0.
    for a,b in zip(rows,rows[1:]):
        dt=b["t"]-a["t"];assert dt>0
        f=math.log(b["Z"]/a["Z"]);q=.5*math.log(b["Q"]/a["Q"])
        d=contributions(f,q)
        assert abs(d["Z_positive"]-d["overlap"]-d["mismatch"])<1e-12
        assert d["mismatch"]<=d["discharge"]+1e-12
        assert abs((b["h"]-a["h"])-(q-f))<1e-12
        for k,v in d.items():total[k]+=v
        joint_time+=dt if f>0 and q>0 else 0
        mis_time+=dt if f>0 and q<=0 else 0
        clock+=dt*(a["Z"]+b["Z"])/2
        weighted+=dt*(a["W"]*a["Z"]+b["W"]*b["Z"])/2
        terms.append(dict(t0=a["t"],t1=b["t"],**d))
    loggain=math.log(rows[-1]["Z"]/rows[0]["Z"])
    assert abs(loggain-total["Z_signed"])<1e-10
    assert abs(rows[-1]["h"]-rows[0]["h"]-total["recharge"]+total["discharge"])<1e-10
    assert total["Z_positive"]<=total["overlap"]+total["discharge"]+1e-10
    # Integrated rates independently by piecewise-linear rate interpolants.
    # Split at zeros of f, q, and f-q so every max/min is affine.
    rate_total={k:0. for k in total}
    for i,((f0,q0),(f1,q1)) in enumerate(zip(rates,rates[1:])):
        dt=rows[i+1]["t"]-rows[i]["t"];cuts=[0.,1.]
        for a,b in ((f0,f1),(q0,q1),(f0-q0,f1-q1)):
            if a*b<0:cuts.append(-a/(b-a))
        cuts=sorted(set(cuts))
        for l,h in zip(cuts,cuts[1:]):
            mid=(l+h)/2
            d=contributions(f0+mid*(f1-f0),q0+mid*(q1-q0))
            for k,v in d.items():rate_total[k]+=dt*(h-l)*v
    ypeak=max(rows,key=lambda x:x["Y"]);wpeak=max(rows,key=lambda x:x["W"])
    r=dict(label=label,N=None,T=rows[-1]["t"],samples=len(rows),h_initial=rows[0]["h"],h_final=rows[-1]["h"],
      h_max=max(x["h"] for x in rows),h_min=min(x["h"] for x in rows),
      log_Z_gain=loggain,log_Q_half_gain=.5*math.log(rows[-1]["Q"]/rows[0]["Q"]),
      exact_log_interpolation_budget=total,rate_quadrature_budget=rate_total,
      rate_logZ_defect=rate_total["Z_signed"]-loggain,joint_growth_time=joint_time,
      Z_growth_Q_nonpositive_time=mis_time,energy_clock=clock,weighted_geometry_integral=weighted,
      Y_peak=dict(t=ypeak["t"],v=ypeak["Y"]),W_peak=dict(t=wpeak["t"],v=wpeak["W"]),
      max_tailQ=max(x["tailQ"] for x in rows),max_tailL=max(x["tailL"] for x in rows))
    write(label+"-samples.csv",rows);write(label+"-intervals.csv",terms)
    print("DESYNC_RESERVE",json.dumps(r),flush=True);return r
results=[summarize(label,read(path,digest)) for label,path,digest in sources]

# Exact alternating scalar construction, NOT a velocity field. Time intervals:
# t_n=1-8^-n, half-length d_n=(7/16)8^-n.
# Z=4^n ->4^(n+1), Q=64^n fixed; then Z fixed, Q->64^(n+1).
# h(s)=3s²-2s³, derivative 6s(1-s). C1 junctions; C-infinity flat
# replacement described in PR. E(t)=32+2 int_t^1 Z(s)ds, nu=1.
# Use E>=32, upper bound finite (sum Z dt<=7), exact P,J defined by scalar budgets.
def fixture(n,phase,r):
    r=F(r);smooth=3*r*r-2*r**3;der=6*r*(1-r)
    d=F(7,16*8**n)
    z=4**n*(1+3*smooth) if phase==0 else F(4**(n+1))
    q=F(64**n) if phase==0 else 64**n*(1+63*smooth)
    zd=3*4**n*der/d if phase==0 else F(0)
    qd=63*64**n*der/d if phase==1 else F(0)
    L=q*q/z;P=q+zd;J=L+qd/2
    return dict(Z=z,Q=q,F=zd,Qdot=qd,L=L,P=P,J=J,
      f=zd/z,q=qd/(2*q))
domain=list(itertools.product(range(8),range(2),range(16)))
def get(n,p,r):return fixture(n,p,F(r,15))
Cz=(F(64)+F(72,7))**4
Cq=F(64*433**4)
for n,p,r in domain:
    v=get(n,p,r)
    assert v["F"]>=0 and v["Qdot"]>=0 and v["F"]*v["Qdot"]==0
    assert 32*v["Q"]>=2*v["Z"]**2 and 2*v["Z"]*v["L"]>=v["Q"]**2
    assert v["P"]**4<=Cz*v["Z"]**3*v["Q"]**3
    assert v["J"]**4<=Cq*v["Z"]**2*v["Q"]*v["L"]**3
    assert v["P"]-v["Q"]==v["F"] and 2*(v["J"]-v["L"])==v["Qdot"]
    d=contributions(v["f"],v["q"])
    assert d["Z_positive"]==d["overlap"]+d["mismatch"] and d["mismatch"]<=d["discharge"]
queries=[
 ("reserve_split_failure",lambda n,p,r:(lambda d:d["Z_positive"]!=d["overlap"]+d["mismatch"])(contributions(get(n,p,r)["f"],get(n,p,r)["q"])),"UNSAT"),
 ("reserve_discharge_bound_failure",lambda n,p,r:(lambda d:d["mismatch"]>d["discharge"])(contributions(get(n,p,r)["f"],get(n,p,r)["q"])),"UNSAT"),
 ("alternating_scalar_has_joint_growth",lambda n,p,r:get(n,p,r)["F"]>0 and get(n,p,r)["Qdot"]>0,"UNSAT"),
 ("Z_grows_with_zero_Q_growth",lambda n,p,r:get(n,p,r)["F"]>0 and get(n,p,r)["Qdot"]==0,"SAT"),
 ("Q_grows_with_zero_Z_growth",lambda n,p,r:get(n,p,r)["Qdot"]>0 and get(n,p,r)["F"]==0,"SAT"),
 ("scalar_interpolation_failure",lambda n,p,r:(lambda v:v["P"]**4>Cz*v["Z"]**3*v["Q"]**3 or v["J"]**4>Cq*v["Z"]**2*v["Q"]*v["L"]**3)(get(n,p,r)),"UNSAT"),
 ("scalar_cauchy_failure",lambda n,p,r:(lambda v:32*v["Q"]<2*v["Z"]**2 or 2*v["Z"]*v["L"]<v["Q"]**2)(get(n,p,r)),"UNSAT"),
 ("no_overlap_but_positive_reserve_discharge",lambda n,p,r:(lambda d:d["overlap"]==0 and d["discharge"]>0)(contributions(get(n,p,r)["f"],get(n,p,r)["q"])),"SAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);r=json.loads(raw)
    assert r["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="sampled periodic diagnostics, exact scalar obstruction not NS, conditional reserve criterion; global UNKNOWN",
    traces=results,native=native),indent=2))
print("DESYNC_RESERVE44_VERIFIED",len(results),len(native),flush=True)
