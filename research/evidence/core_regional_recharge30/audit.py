"""Moving-region production/transport ledger; numerical evidence and exact finite scalar controls, not a continuum proof."""
import csv, io, json, zipfile, hashlib, itertools, subprocess, sys
from pathlib import Path
from fractions import Fraction as F
out=Path("regional-recharge-output");out.mkdir(exist_ok=True)
sources=[
 ("six96-nu001","six001.zip","a9d29a3ae10d5a03555386e0ef6a2865f60be1f44960ab394976094b9111114f",.01),
 ("six96-nu004","six004.zip","8c207bc48ac248887806a788c7f90fc83fc4d6beb4f0919117829aa17d50c62d",.04)]
def rows(path,digest,name):
    with open(path,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==digest
    with zipfile.ZipFile(path) as a:
        matches=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
        assert len(matches)==1,matches
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(matches[0]).decode()))]
def write(name,data):
    if data:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def lerp(a,b,x,key):return (1-x)*a[key]+x*b[key]
def parts(a,b):
    v=[0.,1.]
    if a*b<0:v.append(-a/(b-a))
    return v
summaries=[]
for label,path,digest,nu in sources:
    data=rows(path,digest,"result/losses.csv")
    glob=[r for r in data if r["region"]==0]
    reg=[[r for r in data if r["region"]==i] for i in range(1,8)]
    assert all(len(rr)==len(glob) for rr in reg)
    err={k:0. for k in ("Z","E","F","P","nuQ","transport","share_rate")}
    share_variation=0.;share_by_region=[0.]*7
    inst=[]
    for j,g in enumerate(glob):
        rr=[r[j] for r in reg]
        assert all(abs(r["t"]-g["t"])<1e-10 for r in rr)
        for k in ("Z","E","F","P","nuQ"):
            err[k]=max(err[k],abs(sum(r[k] for r in rr)-g[k]))
        transport=sum(r["advection"]+r["diffusion"]+r["mask_motion"] for r in rr)
        err["transport"]=max(err["transport"],abs(transport))
        rates=[(r["F"]-r["Z"]/g["Z"]*g["F"])/g["Z"] for r in rr]
        err["share_rate"]=max(err["share_rate"],abs(sum(rates)))
        for i,r in enumerate(rr):
            if j:
                p0=reg[i][j-1]["Z"]/glob[j-1]["Z"];p1=r["Z"]/g["Z"]
                share_by_region[i]+=max(0,p1-p0)
            inst.append(dict(t=g["t"],region=i+1,share=r["Z"]/g["Z"],share_rate=rates[i],
                local_F=r["F"],global_F=g["F"],physical=r["P"]-r["nuQ"],
                transport=r["advection"]+r["diffusion"]+r["mask_motion"],projection_residual=r["balance_defect"]))
    share_variation=sum(share_by_region)
    # Integrate local growth episodes while global F<0, splitting linear sample brackets at sign changes.
    episodes=[]
    for i,rr in enumerate(reg):
        active=None
        def close():
            global active
            if active is not None:
                active["closure"]=active["local_gain"]-active["physical"]-active["transport"]-active["projection_residual"]
                episodes.append(active);active=None
        for j,(a,b) in enumerate(zip(rr,rr[1:])):
            g0,g1=glob[j:j+2]
            ts=sorted(set(parts(a["F"],b["F"])+parts(g0["F"],g1["F"])))
            dt=b["t"]-a["t"]
            for x,y in zip(ts,ts[1:]):
                m=(x+y)/2
                t0=a["t"]+dt*x;t1=a["t"]+dt*y;h=t1-t0
                fg=lerp(g0,g1,m,"F");fl=lerp(a,b,m,"F")
                if fg>=0 or fl<=0:
                    close();continue
                if active is None:
                    active=dict(region=i+1,t0=t0,t1=t1,local_gain=0.,physical=0.,transport=0.,
                        advection=0.,diffusion=0.,mask_motion=0.,projection_residual=0.,energy_spent=0.,
                        clock=0.,share_gain=0.,max_tailQ=0.)
                active["t1"]=t1
                for k,rate in [("local_gain",fl),("physical",lerp(a,b,m,"P")-lerp(a,b,m,"nuQ")),
                    ("advection",lerp(a,b,m,"advection")),("diffusion",lerp(a,b,m,"diffusion")),
                    ("mask_motion",lerp(a,b,m,"mask_motion")),("projection_residual",lerp(a,b,m,"balance_defect"))]:
                    active[k]+=h*rate
                active["transport"]=active["advection"]+active["diffusion"]+active["mask_motion"]
                active["energy_spent"]+=lerp(g0,g1,x,"E")-lerp(g0,g1,y,"E")
                active["clock"]+=h*lerp(g0,g1,m,"Z")
                active["share_gain"]+=lerp(a,b,y,"Z")/lerp(g0,g1,y,"Z")-lerp(a,b,x,"Z")/lerp(g0,g1,x,"Z")
                active["max_tailQ"]=max(active["max_tailQ"],lerp(g0,g1,m,"tailQ"))
        close()
    info=dict(label=label,nu=nu,N=96,samples=len(glob),partition_max_absolute_error=err,
        total_positive_sampled_share_variation=share_variation,positive_share_variation_by_region=share_by_region,
        episodes=episodes,max_tailQ=max(g["tailQ"] for g in glob))
    summaries.append(info);write(label+"-instant.csv",inst);write(label+"-episodes.csv",episodes)
    print("REGIONAL_LEDGER",json.dumps(info),flush=True)

# Finer independent moving-mask and material-marker diagnostics, not a flux decomposition.
fine_digest="127265e086fa8aac9ccb145b36c8f2c75a19ccf3c18d453fe2b6989b15107f63"
fine=rows("material128.zip",fine_digest,"result/regional.csv")
assert len(fine)==41
idx=next(i for i,r in enumerate(fine) if i and fine[i-1]["F"]>0>=r["F"])
a,b=fine[idx-1:idx+1]
cross=a["t"]+(b["t"]-a["t"])*a["F"]/(a["F"]-b["F"])
peak=max(fine[idx:],key=lambda r:r["Z6_moving"])
window=[r for r in fine[idx:] if r["t"]<=peak["t"]]
markers=rows("material128.zip",fine_digest,"result/material.csv")
chosen=[r for r in markers if b["t"]-1e-10<=r["t"]<=peak["t"]+1e-10 and r["id"]<27]
fine_info=dict(N=128,nu=.01,source_digest=fine_digest,samples=len(fine),global_cross=cross,
    start=b,local_peak=peak,local_moving_gain=peak["Z6_moving"]-b["Z6_moving"],
    fixed_gain=peak["Z6_fixed"]-b["Z6_fixed"],global_gain=peak["Z"]-b["Z"],
    energy_spent=b["E"]-peak["E"],clock_from_energy=(b["E"]-peak["E"])/.02,
    relative_share_gain=peak["Z6_moving"]/peak["Z"]-b["Z6_moving"]/b["Z"],
    marker_samples=len(chosen),positive_projected_material=sum(r["material_rate"]>0 for r in chosen),
    positive_stretch_diffusion=sum(r["stretch"]+r["diffusion"]>0 for r in chosen),
    sign_disagreement=sum((r["material_rate"]>0)!=(r["stretch"]+r["diffusion"]>0) for r in chosen),
    relative_l1_material_defect=sum(abs(r["defect"]) for r in chosen)/max(1e-300,sum(abs(r["material_rate"]) for r in chosen)),
    max_tailQ=max(r["tailQ"] for r in fine))
print("FINE_MATERIAL",json.dumps(fine_info),flush=True)

# Exact two-region scalar abstraction: G physical net, J conservative transfer.
# p=Z1/Z; p'=(F1-pF)/Z. Normalize Z=1 for finite fixtures.
domain=list(itertools.product(range(4),repeat=4))
def v(a,b,c,d):
    p=F(a+1,5); f=F(c-2); g=F(b-2); j=F(d-2)
    f1=g+j;f2=f-g-j;r1=f1-p*f;r2=f2-(1-p)*f
    return p,f,g,j,f1,f2,r1,r2
def q(fn):return lambda *x:fn(*v(*x))
queries=[
 ("partition_balance_failure",q(lambda p,f,g,j,f1,f2,r1,r2:f1+f2!=f),"UNSAT"),
 ("local_gain_during_global_decay",q(lambda p,f,g,j,f1,f2,r1,r2:f<0 and f1>0),"SAT"),
 ("transport_only_local_gain",q(lambda p,f,g,j,f1,f2,r1,r2:f<0 and f1>0 and g<=0),"SAT"),
 ("gain_without_physical_or_transfer",q(lambda p,f,g,j,f1,f2,r1,r2:f1>0 and g<=0 and j<=0),"UNSAT"),
 ("all_regions_gain_during_global_decay",q(lambda p,f,g,j,f1,f2,r1,r2:f<0 and f1>0 and f2>0),"UNSAT"),
 ("share_increase_while_local_declines",q(lambda p,f,g,j,f1,f2,r1,r2:f1<0 and r1>0),"SAT"),
 ("share_derivative_cancellation_failure",q(lambda p,f,g,j,f1,f2,r1,r2:r1+r2!=0),"UNSAT"),
 ("positive_variation_identity_failure",q(lambda p,f,g,j,f1,f2,r1,r2:max(f1,0)+max(f2,0)!=max(f,0)+(abs(f1)+abs(f2)-abs(f))/2),"UNSAT")]
# Countercontrol: Z=1, cycles of fixed share amplitude 1/2 in disjoint dyadic windows,
# F=0 and transfer alone oscillates, finite clock and energy despite infinite cycle count.
for n in range(1,65):
    dt=F(1,2**n);rate=1/dt
    assert rate*dt/2==F(1,2)
    assert sum(F(1,2**j) for j in range(1,n+1))<1
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected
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
(out/"summary.json").write_text(json.dumps(dict(scope="periodic sampled moving regions; no persistent vortex identity or causal PDE proof; finite scalar controls not actual NS; global UNKNOWN",runs=summaries,fine=fine_info,native=native),indent=2))
print("REGIONAL_RECHARGE30_VERIFIED",len(native),flush=True)
