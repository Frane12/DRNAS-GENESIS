"""Exact spectral variance reserve ledger and shear-flow obstruction.
Sampled periodic diagnostics, exact rational identities, no global regularity claim."""
import csv,io,json,zipfile,hashlib,math,itertools,subprocess,sys
from fractions import Fraction as F
from pathlib import Path
out=Path("spectral-reserve-output");out.mkdir(exist_ok=True)
sources=[
 ("A96_nu008","a96.zip","aed3e71959987b98ecd5552b8778c380b302fc1f9180a1884c93ca37778da9bb",.08),
 ("A96_nu002","a96low.zip","adba5247078963c1e5f58374b81fa66d1b8b8b42e57fcb99140cb8be273ad195",.02),
 ("A48_nu008","a48.zip","fcb89b635eec6bf0fede4b5602681978067a33902e1e8b78fdd8afbc395f51ba",.08),
 ("A48_nu002","a48low.zip","09637fe0608dad20472bc820257f77fd69ba70e73cbb7b8dac467fdeae2eb4c8",.02),
 ("A48_early","early.zip","9f66cf69fa8f8b26474b684036e130e3339323a56def8509db39facaafefac2b",.08)]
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
def summarize(label,g,nu):
    E0=g[0]["E"];rows=[]
    for r in g:
        z,Q,L,P,J=r["Z"],r["Q"],r["L"],r["P"],r["J"]
        assert min(z,Q,L)>0
        k=Q/(2*z);v=2*z*L/Q**2-1
        assert v>=-1e-10
        R=P/(nu*Q);RQ=J/(nu*L)
        f=r["F"]/z;q=r["Qdot"]/(2*Q)
        source=J/Q-P/z;visc=nu*k*(1-v)
        hdot=q-f;gap=abs(hdot-source-visc)/max(1,abs(q),abs(f))
        m=pos(pos(f)-pos(q))
        factor=pos(2*pos(R-1)-(1+v)*pos(RQ-1))
        assert gap<1e-7
        assert abs(m-nu*k*factor)/max(1,abs(f),abs(q))<1e-7
        assert m<=pos(-hdot)+1e-8
        h=.5*math.log(E0*Q/(2*z*z))
        assert h>=-1e-10
        # active mismatch is the only reserve discharge that can pay enstrophy growth.
        rows.append(dict(t=r["t"],E=r["E"],Z=z,Q=Q,L=L,P=P,J=J,kappa=k,v=v,h=h,
          R=R,RQ=RQ,f=f,q=q,source=source,viscous_reserve_rate=visc,hdot=hdot,
          active_mismatch=m,reserve_discharge=pos(-hdot),overlap=min(pos(f),pos(q)),
          energy_clock_weight=nu/E0*math.exp(2*h)*factor,identity_error=gap,
          tailQ=r["tailQ"],tailL=r["tailL"]))
    def integ(fn):
        return sum((b["t"]-a["t"])*(fn(a)+fn(b))/2 for a,b in zip(rows,rows[1:]))
    # Exact endpoint accounting for piecewise linear logs; separate actual-rate quadrature.
    exact_mismatch=exact_overlap=exact_down=0.
    for a,b in zip(rows,rows[1:]):
        f=math.log(b["Z"]/a["Z"]);q=.5*math.log(b["Q"]/a["Q"])
        exact_mismatch+=pos(pos(f)-pos(q));exact_overlap+=min(pos(f),pos(q));exact_down+=pos(f-q)
    cross=[]
    for a,b in zip(rows,rows[1:]):
        x=a["v"]-1;y=b["v"]-1
        if x*y<0:cross.append(dict(t=a["t"]+(b["t"]-a["t"])*x/(x-y),direction="up" if x<0 else "down"))
    peaks=lambda k:max(rows,key=lambda x:x[k])
    r=dict(label=label,nu=nu,T=rows[-1]["t"],samples=len(rows),
        v_initial=rows[0]["v"],v_final=rows[-1]["v"],v_max=peaks("v")["v"],v_min=min(x["v"] for x in rows),variance_crossings=cross,
        h_initial=rows[0]["h"],h_final=rows[-1]["h"],
        nonlinear_signed=integ(lambda x:x["source"]),viscous_signed=integ(lambda x:x["viscous_reserve_rate"]),
        viscous_positive=integ(lambda x:pos(x["viscous_reserve_rate"])),viscous_negative=integ(lambda x:pos(-x["viscous_reserve_rate"])),
        total_discharge=integ(lambda x:x["reserve_discharge"]),active_mismatch=integ(lambda x:x["active_mismatch"]),
        active_mismatch_energy_clock=integ(lambda x:x["energy_clock_weight"]*x["Z"]),
        overlap=integ(lambda x:x["overlap"]),
        endpoint_log_interpolation_mismatch=exact_mismatch,endpoint_log_interpolation_overlap=exact_overlap,
        endpoint_log_interpolation_discharge=exact_down,
        peak_active_mismatch=dict(t=peaks("active_mismatch")["t"],value=peaks("active_mismatch")["active_mismatch"],v=peaks("active_mismatch")["v"]),
        max_balance_error=peaks("identity_error")["identity_error"],max_tailQ=peaks("tailQ")["tailQ"],max_tailL=peaks("tailL")["tailL"])
    assert abs(r["active_mismatch"]-r["active_mismatch_energy_clock"])<1e-8*max(1,r["active_mismatch"])
    write(label+"-trace.csv",rows);print("SPECTRAL_RESERVE",json.dumps(r),flush=True);return r
results=[summarize(label,read(path,digest),nu) for label,path,digest,nu in sources]
# Exact periodic shear solution u=(0,a sin x + a/n sin(nx),0), viscosity nu=1,
# normalized E0=1 with a²=4/(1+n^-2). P=J=0, no enstrophy growth.
# t_n=ln(n)/(n²-1), high/low enstrophy ratio drops from 1 to n^-2.
# h0=1/2 ln((1+n^-2)(1+n²)/4), h(t_n)=1/2 ln(2 exp(2t_n)/(1+n^-2)).
# Downward variation >= h0-h(t_n) -> infinity, E loss ->0.
shear=[]
for n in (4,8,16,32,64,128,256,1024):
    t=math.log(n)/(n*n-1);s=math.exp(-2*t)
    E=s*(1+n**-4)/(1+n**-2)
    h0=.5*math.log((1+n**-2)*(1+n*n)/4)
    h1=.5*math.log(2/(s*(1+n**-2)))
    row=dict(n=n,t=t,energy_loss=1-E,h_initial=h0,h_final=h1,net_reserve_drop=h0-h1,active_mismatch=0.)
    assert row["net_reserve_drop"]>0 and row["energy_loss"]>0
    shear.append(row);print("EXACT_SHEAR_FORMULA",json.dumps(row),flush=True)
write("shear.csv",shear)
# 256 abstract admissible moment/rate fixtures, not velocity fields.
domain=list(itertools.product(range(4),repeat=4))
def rates(a,b,c,d):
    k=F(a+1);v=[F(0),F(1,2),F(1),F(3)][b]
    R=[F(1,2),F(1),F(3,2),F(3)][c]
    RQ=[F(1,2),F(1),F(3,2),F(3)][d]
    f=2*k*(R-1);q=k*(1+v)*(RQ-1)
    source=k*(1+v)*RQ-2*k*R;visc=k*(1-v)
    mismatch=pos(pos(f)-pos(q));factor=k*pos(2*pos(R-1)-(1+v)*pos(RQ-1))
    return dict(k=k,v=v,R=R,RQ=RQ,f=f,q=q,source=source,visc=visc,hdot=q-f,m=mismatch,factor=factor)
for x in domain:
    r=rates(*x)
    assert r["hdot"]==r["source"]+r["visc"] and r["m"]==r["factor"]
    assert r["m"]<=pos(-r["hdot"])
def shear_moments(a,b,c,d):
    n=2+4*a+b;r=F(c*4+d+1,n*n)
    k=(1+n*n*r)/(1+r)
    v=(1+n**4*r)*(1+r)/(1+n*n*r)**2-1
    return n,r,k,v
for x in domain:
    n,r,k,v=shear_moments(*x)
    assert v>=0 and k>0
queries=[
 ("reserve_identity_failure",lambda *x:(lambda r:r["hdot"]!=r["source"]+r["visc"])(rates(*x)),"UNSAT"),
 ("active_mismatch_identity_failure",lambda *x:(lambda r:r["m"]!=r["factor"])(rates(*x)),"UNSAT"),
 ("active_mismatch_exceeds_discharge",lambda *x:(lambda r:r["m"]>pos(-r["hdot"]))(rates(*x)),"UNSAT"),
 ("viscosity_positive_when_v_above_one",lambda *x:(lambda r:r["v"]>1 and r["visc"]>0)(rates(*x)),"UNSAT"),
 ("both_growth_with_active_mismatch",lambda *x:(lambda r:r["f"]>0 and r["q"]>0 and r["m"]>0)(rates(*x)),"SAT"),
 ("large_spectral_variance_with_zero_active_mismatch",lambda *x:(lambda n,r,k,v:v>1)(*shear_moments(*x)),"SAT"),
 ("negative_variance_in_shear",lambda *x:shear_moments(*x)[3]<0,"UNSAT"),
 ("shear_viscous_reserve_recharge",lambda *x:shear_moments(*x)[3]<1,"SAT")]
native=[]
for name,pred,expected in queries:
    allowed=[i for i,x in enumerate(domain) if pred(*x)]
    assert ("SAT" if allowed else "UNSAT")==expected,(name,len(allowed))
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
(out/"summary.json").write_text(json.dumps(dict(scope="analytic reserve identities; exact periodic shear obstruction; sampled periodic traces and finite fixtures only; global UNKNOWN",results=results,shear=shear,native=native),indent=2))
print("SPECTRAL_RESERVE45_VERIFIED",len(results),len(native),flush=True)
