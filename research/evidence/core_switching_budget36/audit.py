"""Switching potential for Z and Q, signed time budget and repeated-cycle scalar obstruction.
Periodic sampled diagnostics and finite exact arithmetic; no continuum regularity claim."""
import csv,io,json,zipfile,hashlib,math,itertools,subprocess,sys
from pathlib import Path
from fractions import Fraction as F
out=Path("switching-budget-output");out.mkdir(exist_ok=True)
sources=[
 ("reference256","reference.zip","bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f","mechanism256-output/trace.csv",.08,256,851),
 ("six96-nu001","six001.zip","a9d29a3ae10d5a03555386e0ef6a2865f60be1f44960ab394976094b9111114f","result/losses.csv",.01,96,76),
 ("six96-nu004","six004.zip","8c207bc48ac248887806a788c7f90fc83fc4d6beb4f0919117829aa17d50c62d","result/losses.csv",.04,96,41),
 ("six128-nu001","fine001.zip","8613886af83702315bf3c0e6ad07fb761bc4a1c1feab55efa8910a43d99298f4","result/losses.csv",.01,128,76)]
def read(path,digest,name):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
    with zipfile.ZipFile(path) as a:
        matches=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
        assert len(matches)==1,matches
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(matches[0]).decode()))]
def write(name,data):
    if data:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def segments(x0,x1,y0,y1):
    # Piecewise-linear interpolation of the two log potentials, exact for rational fixtures.
    a=x0-y0;b=x1-y1
    cuts=[0,1]
    if a*b<0:cuts.insert(1,-a/(b-a))
    for l,r in zip(cuts,cuts[1:]):
        mid=(l+r)/2
        low=(1-mid)*a+mid*b>=0
        yield l,r,"Z" if low else "Q",(r-l)*((x1-x0) if low else (y1-y0))
def report(g,c):
    E0=g[0]["E"];Z0=g[0]["Z"]
    logs=[(math.log(r["Z"]/Z0),.5*math.log(E0*r["Q"]/(2*c*Z0**2))) for r in g]
    signed={"Z":0.,"Q":0.};positive={"Z":0.,"Q":0.};negative={"Z":0.,"Q":0.}
    times={"Z":0.,"Q":0.};switches=0;last=None;edges=[];worst=0.;peak=-math.inf;total=0.
    for j,((x0,y0),(x1,y1)) in enumerate(zip(logs,logs[1:])):
        a,b=g[j:j+2];dt=b["t"]-a["t"];vals=list(segments(x0,x1,y0,y1))
        local=0.
        for l,r,branch,v in vals:
            if last is not None and last!=branch:switches+=1
            last=branch
            signed[branch]+=v;positive[branch]+=max(0.,v);negative[branch]+=max(0.,-v)
            times[branch]+=(r-l)*dt;local+=v;total+=v;peak=max(peak,total)
            edges.append(dict(c=c,t0=a["t"]+l*dt,t1=a["t"]+r*dt,branch=branch,signed_log_increment=v,
                              positive=max(0.,v),negative=max(0.,-v),cumulative=total))
        worst=max(worst,abs(local-(max(x1,y1)-max(x0,y0))))
    endpoint=max(logs[-1])-max(logs[0])
    assert abs(sum(signed.values())-endpoint)<1e-10
    assert worst<1e-10 and abs(sum(times.values())-(g[-1]["t"]-g[0]["t"]))<1e-10
    return dict(c=c,switches=switches,branch_time=times,signed=signed,positive=positive,negative=negative,
        positive_budget=sum(positive.values()),signed_budget=endpoint,peak_signed_budget=max(0.,peak),
        initial_log_V=max(logs[0]),final_log_V=max(logs[-1]),actual_log_Z=logs[-1][0],
        max_switching_closure=worst),edges
summaries=[]
for label,path,digest,name,nu,N,expected in sources:
    g=[dict(r) for r in read(path,digest,name) if r.get("region",0)==0]
    assert len(g)==expected
    E0=g[0]["E"]
    for r in g:
        r["Q"]=r["Q"] if "Q" in r else r["nuQ"]/nu
        r["R"]=r["P"]/(nu*r["Q"])
        r["chi"]=E0*r["Q"]/(2*r["Z"]**2)
        assert r["chi"]>=1-1e-9
    assert all(b["t"]>a["t"] for a,b in zip(g,g[1:]))
    opts=[];all_edges=[]
    for c in (1,2,4,8,16,32):
        r,edges=report(g,c);opts.append(r);all_edges.extend(edges)
    info=dict(label=label,N=N,nu=nu,samples=len(g),T=g[-1]["t"],
        chi_initial=g[0]["chi"],chi_max=max(r["chi"] for r in g),
        E0=E0,final_E=g[-1]["E"],energy_clock=(E0-g[-1]["E"])/(2*nu),
        global_positive_log_Z=sum(max(0.,math.log(b["Z"]/a["Z"])) for a,b in zip(g,g[1:])),
        global_positive_half_log_Q=sum(max(0.,.5*math.log(b["Q"]/a["Q"])) for a,b in zip(g,g[1:])),
        Z_grows_Q_falls_samples=sum(b["Z"]>a["Z"] and b["Q"]<a["Q"] for a,b in zip(g,g[1:])),
        options=opts,max_tail=max(r.get("tailQ",r.get("tail_fraction",0)) for r in g))
    write(label+"-trace.csv",g);write(label+"-switches.csv",all_edges)
    summaries.append(info);print("SWITCH_BUDGET",json.dumps(info),flush=True)

# Exact piecewise-linear log-level fixtures: x=log Z, y=half log Q minus constant.
# The levels are abstract and do not claim a realizable NS trajectory.
domain=list(itertools.product(range(4),repeat=4))
def switch(a,b,c,d):
    x0,x1,y0,y1=map(F,(a,b,c,d))
    vals=list(segments(x0,x1,y0,y1))
    # force rational midpoint even for endpoints 0,1: segments arithmetic is exact for nonzero crossing.
    total=sum(v for _,_,_,v in vals);pos=sum(max(0,v) for _,_,_,v in vals)
    endpoint=max(x1,y1)-max(x0,y0)
    return x0,x1,y0,y1,total,pos,endpoint
for a,b,c,d in domain:
    x0,x1,y0,y1,total,pos,end=switch(a,b,c,d)
    assert total==end and pos>=end

# Smooth scalar countermodel, not NS: nu=1, T=1, Z=(1-t)^(-3/4),
# E=2+8(1-t)^(1/4), Q=Z^3(2+sin(12 log Z)), P=Q+Z'.
# Qdot=Z^2*Z'*(3*(2+sin)+12*cos); both signs occur in every log-period.
# E'=-2Z, Q>=2Z^2/E, P^4<=256 Z^3 Q^3 and R->1.
# At x=log Z and period h=pi/6, clock increment=4 exp(-x/3)(1-exp(-h/3)).
# Complete cycle log Q increment=3h=pi/2; infinitely many cycles fit finite clock 4.
# Rational fixtures use normalized phase quadrants; n and phase are independent algebra controls.
def scalar(a,b,c,d):
    n=F(1+a+4*b);s,co=[(0,1),(1,0),(0,-1),(-1,0)][c]
    z=n**3;f=F(3,4)*n**7;q=z**3*(2+s);p=q+f
    qd=z*z*f*(3*(2+s)+12*co)
    e=2+8/n;clock=4*(1-1/n)
    return z,f,q,p,qd,e,clock
for a,b,c,d in domain:
    z,f,q,p,qd,e,clock=scalar(a,b,c,d)
    assert f>0 and q>=2*z*z/e and p**4<=256*z**3*q**3 and clock<4
    if c==0:assert qd>0
    if c==2:assert qd<0
queries=[
 ("switching_identity_failure",lambda a,b,c,d:switch(a,b,c,d)[4]!=switch(a,b,c,d)[6],"UNSAT"),
 ("positive_budget_below_net_growth",lambda a,b,c,d:switch(a,b,c,d)[5]<switch(a,b,c,d)[6],"UNSAT"),
 ("both_levels_decline_potential_grows",lambda a,b,c,d:b<=a and d<=c and switch(a,b,c,d)[6]>0,"UNSAT"),
 ("Z_rises_Q_falls_but_potential_does_not_rise",lambda a,b,c,d:b>a and d<c and switch(a,b,c,d)[6]<=0,"SAT"),
 ("Q_rises_Z_falls_but_potential_grows",lambda a,b,c,d:d>c and b<a and switch(a,b,c,d)[6]>0,"SAT"),
 ("scalar_growth_during_Q_decline",lambda a,b,c,d:scalar(a,b,c,d)[1]>0 and scalar(a,b,c,d)[4]<0,"SAT"),
 ("scalar_energy_interpolation_or_clock_failure",lambda a,b,c,d:(lambda z,f,q,p,qd,e,clock:q<2*z*z/e or p**4>256*z**3*q**3 or clock>=4)(*scalar(a,b,c,d)),"UNSAT"),
 ("scalar_phase_sign_failure",lambda a,b,c,d:(c==0 and scalar(a,b,c,d)[4]<=0) or (c==2 and scalar(a,b,c,d)[4]>=0),"UNSAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,len(allowed))
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file()
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
      allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
      cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="conditional R3 switching criterion; sampled periodic log interpolation; scalar countermodel not NS; global UNKNOWN",runs=summaries,native=native),indent=2))
print("SWITCHING_BUDGET36_VERIFIED",len(native),flush=True)
