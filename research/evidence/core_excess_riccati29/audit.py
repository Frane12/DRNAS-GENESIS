"""Riccati excess in energy time. Archived numerical diagnostics and exact scalar controls only."""
import csv, io, itertools, json, math, hashlib, subprocess, sys, zipfile
from pathlib import Path
from fractions import Fraction as F
out=Path("excess-riccati-output");out.mkdir(exist_ok=True)
sources=[
 ("reference256", "reference.zip", "bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f", "mechanism256-output/trace.csv", .08, 256),
 ("six96-nu001","six001.zip","a9d29a3ae10d5a03555386e0ef6a2865f60be1f44960ab394976094b9111114f","result/losses.csv",.01,96),
 ("six96-nu004","six004.zip","8c207bc48ac248887806a788c7f90fc83fc4d6beb4f0919117829aa17d50c62d","result/losses.csv",.04,96)]
def fetch_rows(path,digest,name):
    with open(path,"rb") as f: assert hashlib.file_digest(f,"sha256").hexdigest()==digest
    with zipfile.ZipFile(path) as a:
        matches=[n for n in a.namelist() if n==name or n.endswith("/"+name)]
        assert len(matches)==1,matches
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(a.read(matches[0]).decode()))]
def h(z,f):return max(f,0)/z**2
def report(rows,nu):
    assert len(rows)>2 and all(r["Z"]>0 for r in rows)
    assert all(b["t"]>a["t"] for a,b in zip(rows,rows[1:]))
    clock=0.;source=0.;source_pos=0.;damping=0.;residual=0.;residual_pos=0.;closure=0.;loggrowth=0.
    records=[];turns=[];peaks=[]
    for a,b in zip(rows,rows[1:]):
        dt=b["t"]-a["t"];za,zb=a["Z"],b["Z"];fa,fb=a["F"],b["F"]
        clock+=dt*(za+zb)/2
        if fa*fb<0:
            t=a["t"]+dt*fa/(fa-fb)
            turns.append(dict(t=t,kind="turnover" if fa>0 else "renewal"))
            mid=dict(t=t,Z=za+(zb-za)*(t-a["t"])/dt,F=0.)
            cells=[(a,mid),(mid,b)]
        else:cells=[(a,b)]
        for c,d in cells:
            dz=d["Z"]-c["Z"];step=d["t"]-c["t"];z=(c["Z"]+d["Z"])/2;f=(c["F"]+d["F"])/2
            ds=z*step
            if f<=0:continue
            H=f/z**2
            B=(d["F"]-c["F"])/step/z**3
            loss=2*H*H;net=B-loss
            actual=(h(d["Z"],d["F"])-h(c["Z"],c["F"]))/ds
            source+=B*ds;source_pos+=max(B,0)*ds;damping+=loss*ds
            residual+=net*ds;residual_pos+=max(net,0)*ds;closure+=abs(actual-net)*ds
            loggrowth+=H*ds
            records.append(dict(t=(c["t"]+d["t"])/2,H=H,B=B,damping=loss,net=net,dH_ds_secant=actual,ds=ds))
    hs=[h(r["Z"],r["F"]) for r in rows];i=max(range(len(hs)),key=hs.__getitem__)
    energy_clock=(rows[0]["E"]-rows[-1]["E"])/(2*nu)
    return dict(samples=len(rows),T=rows[-1]["t"],H_max=hs[i],H_max_t=rows[i]["t"],
        H_initial=hs[0],H_final=hs[-1],clock=clock,clock_from_energy=energy_clock,
        source_signed_midpoint=source,source_positive_midpoint=source_pos,damping_midpoint=damping,
        net_signed_midpoint=residual,net_positive_midpoint=residual_pos,
        chain_rule_integrated_absolute_defect=closure,positive_log_growth_midpoint=loggrowth,
        H_change=hs[-1]-hs[0],events=turns,
        max_tail=float(max(r.get("tailQ",r.get("tail_fraction",0)) for r in rows))),records
def write_csv(name,rows):
    if rows:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
summaries=[]
for label,path,digest,name,nu,N in sources:
    all_rows=fetch_rows(path,digest,name)
    rows=[r for r in all_rows if r.get("region",0)==0]
    info,records=report(rows,nu)
    info.update(label=label,N=N,nu=nu,source_digest=digest)
    if "region" in all_rows[0]:
        info["max_global_balance_defect"]=max(abs(r["balance_defect"]) for r in rows)
        info["regional_events"]=[]
        for i in range(1,8):
            seq=[r for r in all_rows if r["region"]==i]
            events=[]
            for a,b in zip(seq,seq[1:]):
                if a["F"]*b["F"]<0:
                    t=a["t"]+(b["t"]-a["t"])*a["F"]/(a["F"]-b["F"])
                    events.append(dict(t=t,kind="turnover" if a["F"]>0 else "renewal"))
            info["regional_events"].append(dict(region=i,events=events))
        # Moving regions are not closed energy systems; do not apply the global criterion to them.
        cross=[r for r in rows if r["F"]<=0]
        if cross:
            r=cross[0]
            info["first_nonpositive_sample"]={k:r[k] for k in ("t","F","P","nuQ","Dmag","Ddir","Dax","Dtrans","Dcurvature","geometry_deficit","capacity","tailQ")}
    else:
        assert len(rows)==851
    summaries.append(info);write_csv(label+".csv",records)
    print("ENERGY_RICCATI",json.dumps(info),flush=True)

# Exact scalar controls, NOT Navier-Stokes trajectories. For alpha=k/(k+1),
# Z=(1-t)^(-alpha), t=1-m^(-(k+1)), H=alpha*m, B=(2+1/k)H^2.
# All have finite total energy-clock k+1, and divergent Z and H.
def vals(m,k):
    alpha=F(k,k+1);z=F(m**k);h=alpha*m
    B=(2+F(1,k))*h*h
    return z,h,B,alpha
domain=list(itertools.product(range(1,17),repeat=2))
for m,k in domain:
    z,h,B,a=vals(m,k)
    assert B-2*h*h==h*h/k
    assert (B/h**2)==2+F(1,k)
    assert F(k+1)*(1-F(1,m))<k+1
def step(m,k,eps=0):
    h,a=F(m,4),F(k,4);ds=F(1,16);B=2*h*h+a+eps
    return h,a,ds,max(0,h+ds*(B-2*h*h))
queries=[
 ("scalar_subcritical",lambda m,k:vals(m,k)[2]<=2*vals(m,k)[1]**2,"UNSAT"),
 ("arbitrarily_small_tested_supercritical_excess",lambda m,k:k>=8 and vals(m,k)[2]/vals(m,k)[1]**2<=F(17,8),"SAT"),
 ("scalar_h_growth_without_positive_riccati_remainder",lambda m,k:m>1 and vals(m,k)[1]>vals(m-1,k)[1] and vals(m,k)[2]-2*vals(m,k)[1]**2<=0,"UNSAT"),
 ("scalar_high_H_near_critical_coefficient",lambda m,k:vals(m,k)[1]>8 and vals(m,k)[2]/vals(m,k)[1]**2<F(9,4),"SAT"),
 ("bounded_forcing_step_violates_barrier",lambda m,k:step(m,k)[3]>step(m,k)[0]+step(m,k)[1]*step(m,k)[2],"UNSAT"),
 ("omitted_source_breaks_barrier",lambda m,k:step(m,k,F(1))[3]>step(m,k,F(1))[0]+step(m,k,F(1))[1]*step(m,k,F(1))[2],"SAT"),
 ("strict_damping_step_increases_H",lambda m,k:step(m,k,-F(k,4)-F(m,4))[3]>step(m,k)[0],"UNSAT"),
 ("finite_clock_scalar_bound_implied",lambda m,k:F(k+1)*(1-F(1,m))>=k+1,"UNSAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,(m,k) in enumerate(domain) if pred(m,k)]
    assert ("SAT" if allowed else "UNSAT")==expected
    clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
    cnf=out/(name+".cnf");cert=out/(name+".cert")
    cnf.write_text(f"p cnf 8 {len(clauses)}\n"+"\n".join(clauses)+"\n")
    raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(cnf),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
    (out/(name+".json")).write_text(raw);result=json.loads(raw)
    assert result["status"]==expected and cert.is_file(),result
    native.append(dict(name=name,status=expected,witness=domain[allowed[0]] if allowed else None,
       allowed=len(allowed),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),
       cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest()))
    print("NATIVE",json.dumps(native[-1]),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="archived periodic samples; midpoint secants, not rigorous time or PDE bounds; finite controls only; global UNKNOWN",runs=summaries,native=native),indent=2))
print("RICCATI29_VERIFIED",len(native),flush=True)
