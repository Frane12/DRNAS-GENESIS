#!/usr/bin/env python3
"""CLOSURE29: exact scalar ledgers + periodic diagnostics; no R3 trajectory proof."""
import argparse
import copy
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

SCOPE = "R3_CONDITIONAL_SPECTRAL_LEDGER_SCALAR_FIXTURES"
# (cutoff, start H, end H, duration); scalar relaxations, NOT PDE histories.
SPECS = (
    ((1,4,1,Q(1,4)), (2,1,0,Q(1,2)), (1,3,2,Q(1,2)), (4,0,0,Q(1))),
    ((1,4,3,Q(1,2)), (2,2,1,Q(1,2)), (4,1,0,Q(1)), (4,0,1,Q(1,2))),
    ((4,1,1,Q(1,4)), (1,8,0,Q(1,4)), (2,0,0,Q(1,2))),
)
NUS = (Q(1), Q(1,4))
QS = (1,2,4,8,16,32)
KAPPAS = (1,2,4)

def require(condition, msg):
    if not condition:
        raise ValueError(msg)

def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)+"\n")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def ledger(i, nu, scale):
    rows = []
    old = None
    for R, a, b, dt in SPECS[i]:
        a, b = Q(a*scale), Q(b*scale)
        f0, f1 = a*a/(2*R*R), b*b/(2*R*R)
        integral = dt*(a*a+a*b+b*b)/3
        jump = Q(0) if old is None else f0-old
        flux = f1-f0+2*nu*integral
        rows.append(dict(R=R, a=str(a), b=str(b), dt=str(dt), F0=str(f0),
                         F1=str(f1), H2=str(integral), J=str(jump), flux=str(flux)))
        old = f1
    total = sum(Q(x["H2"]) for x in rows)
    jumps = sum(Q(x["J"]) for x in rows)
    transfer = sum(Q(x["flux"]) for x in rows)
    fdrop = Q(rows[0]["F0"])-Q(rows[-1]["F1"])
    return dict(scope=SCOPE, kind="ledger", spec=i, nu=str(nu), scale=scale,
                rows=rows, lhs=str(2*nu*total), rhs=str(fdrop+jumps+transfer),
                omit_jump_rhs=str(fdrop+transfer), signed_flux=str(transfer))

def replay_ledger(r):
    i, nu, scale = r["spec"], Q(r["nu"]), r["scale"]
    require(type(i) is int and 0<=i<len(SPECS) and nu in NUS and scale in (1,4),
            "foreign ledger parameters")
    require(len(r["rows"])==len(SPECS[i]), "missing interval")
    I=J=W=Q(0)
    old_R=old_b=old_F=None
    for row,(R,a,b,dt) in zip(r["rows"],SPECS[i]):
        a,b=Q(a*scale),Q(b*scale)
        require((row["R"],Q(row["a"]),Q(row["b"]),Q(row["dt"]))==(R,a,b,dt),"source drift")
        if old_R is not None:
            require((R>old_R and a<=old_b) or (R<old_R and a>=old_b)
                    or (R==old_R and a==old_b),"impossible nested spectral switch")
        # Independent polynomial integration of H(t)=a+s*t and N=s+2nu R^2 H.
        s=(b-a)/dt
        h2=a*a*dt+a*s*dt**2+s*s*dt**3/3
        flux=s*(a*dt+s*dt**2/2)/(R*R)+2*nu*h2
        f0,f1=a*a/Q(2*R*R),b*b/Q(2*R*R)
        jump=Q(0) if old_F is None else f0-old_F
        want=dict(R=R,a=str(a),b=str(b),dt=str(dt),F0=str(f0),F1=str(f1),
                  H2=str(h2),J=str(jump),flux=str(flux))
        require(row==want,"interval or signed transfer drift")
        I+=h2;J+=jump;W+=flux
        old_R,old_b,old_F=R,b,f1
    F0=Q(r["rows"][0]["F0"])
    require(Q(r["lhs"])==2*nu*I==Q(r["rhs"])==F0-old_F+J+W,"ledger identity")
    require(Q(r["omit_jump_rhs"])==F0-old_F+W and Q(r["signed_flux"])==W,"summary drift")

def scale_row(q,kappa,nu):
    z=Q(2*q**4)
    full=q**6>kappa*kappa*(1+z)
    h=z  # exact H if full, otherwise just safe upper envelope
    a=192*h*h/nu**3
    return dict(scope=SCOPE,kind="scale",q=q,kappa=kappa,nu=str(nu),E="1",Z=str(z),
                full_high=full,H_upper=str(h),threshold=str(a),K_upper=str(a/(1+z)),
                A_cube_upper=str(Q(27,256)*h*h/a))

def replay_scale(r):
    q,k,nu=r["q"],r["kappa"],Q(r["nu"])
    require(q in QS and k in KAPPAS and nu in NUS,"foreign scale")
    z=Q(2)*Q(q)**4
    a=Q(r["threshold"])
    require(Q(r["E"])==1 and Q(r["Z"])==z==Q(r["H_upper"]),"scaling drift")
    require(r["full_high"] is (Q(q)**6>k*k*(1+z)),"cutoff classification drift")
    require(a*nu**3==192*z*z and Q(r["K_upper"])*(1+z)==a,"threshold drift")
    require(Q(r["A_cube_upper"])*256*a==27*z*z,"tail estimate drift")
    require(Q(r["A_cube_upper"])<=(nu/12)**3,"tail gate violation")

def replay(r):
    require(r["scope"]==SCOPE,"foreign scope")
    if r["kind"]=="ledger": replay_ledger(r)
    elif r["kind"]=="scale": replay_scale(r)
    else: raise ValueError("foreign kind")

def exact(out, arithmetic_only):
    rows=[ledger(i,nu,a) for i in range(len(SPECS)) for nu in NUS for a in (1,4)]
    rows += [scale_row(q,k,nu) for q in QS for k in KAPPAS for nu in NUS]
    path=out/"candidates.json";dump(path,dict(scope=SCOPE,rows=rows))
    rows=json.loads(path.read_text())["rows"]
    for row in rows: replay(row)
    bads=[]
    for field,val in (("scope","T3"),("lhs","999"),("signed_flux","999"),("omit_jump_rhs","999")):
        bad=copy.deepcopy(rows[0]);bad[field]=val;bads.append(bad)
    for field,val in (("R",7),("J","999"),("flux","999")):
        bad=copy.deepcopy(rows[0]);bad["rows"][1][field]=val;bads.append(bad)
    bad=copy.deepcopy(rows[0]);bad["rows"].pop();bads.append(bad)
    for field,val in (("full_high",not rows[-1]["full_high"]),("Z","999"),("threshold","999"),("A_cube_upper","999")):
        bad=copy.deepcopy(rows[-1]);bad[field]=val;bads.append(bad)
    for bad in bads:
        try: replay(bad)
        except (ValueError,TypeError,KeyError): pass
        else: raise ValueError("tamper accepted")
    predicates=(
        ("ledger_violation",lambda r:r["kind"]=="ledger" and Q(r["lhs"])>Q(r["rhs"]),"UNSAT"),
        ("omitted_jump_violation",lambda r:r["kind"]=="ledger" and Q(r["lhs"])>Q(r["omit_jump_rhs"]),"SAT"),
        ("negative_signed_interval",lambda r:r["kind"]=="ledger" and any(Q(x["flux"])<0 for x in r["rows"]),"SAT"),
        ("full_high_concentration",lambda r:r["kind"]=="scale" and r["full_high"] and r["q"]>=8,"SAT"),
        ("tail_gate_violation",lambda r:r["kind"]=="scale" and Q(r["A_cube_upper"])>(Q(r["nu"])/12)**3,"UNSAT"),
    )
    decisions={}
    for name,pred,want in predicates:
        pool={i+1 for i,r in enumerate(rows) if pred(r)}
        require(("SAT" if pool else "UNSAT")==want,"catalog expectation "+name)
        if not arithmetic_only:
            import ns_sat_r3_cover07 as core
            decisions[name]=core.native(out,name,rows,pool,want)
    summary=dict(scope=SCOPE,catalog=len(rows),scalar_ledgers=12,scale_rows=36,
                 tamper_rejected=len(bads),catalog_sha256=sha(path),decisions=decisions,
                 actual_PDE_flux_bound="UNKNOWN",actual_PDE_jump_bound="UNKNOWN",
                 universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",summary)
    print("NS_CLOSURE29_EXACT",json.dumps(summary),flush=True)

def numeric_run(n,steps,profile):
    import numpy as np
    # Volume-normalized periodic proxy on [0,2pi]^3. Never import into R3 proof.
    nu=0.05 if profile=="mix" else 0.01
    T=0.5; dt=T/steps
    k1=np.fft.fftfreq(n,1/n)
    k=np.stack(np.meshgrid(k1,k1,k1,indexing="ij"))
    k2=np.sum(k*k,axis=0)
    safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<n/3,axis=0)
    mask &= k2>0
    axes=(-3,-2,-1)
    def fft(a): return np.fft.fftn(a,axes=axes)/n**3
    def ifft(a): return np.fft.ifftn(a*n**3,axes=axes).real
    def project(a):
        return (a-k*np.sum(k*a,axis=0)/safe)*mask
    x,y,z=np.meshgrid(*(3*[2*np.pi*np.arange(n)/n]),indexing="ij")
    tg=np.stack((np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)))
    abc=np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)))
    high=np.stack((np.sin(3*z),np.sin(3*x),np.sin(3*y)))
    weights=(1.5,.4,.2) if profile=="mix" else (2.5,.7,.5)
    u=project(fft(weights[0]*tg+weights[1]*abc+weights[2]*high))
    def terms(a):
        v=ifft(a)
        grad=np.stack([ifft(1j*k[j]*a) for j in range(3)],axis=1)
        adv=fft(np.einsum("jxyz,ijxyz->ixyz",v,grad))*mask
        g=k*np.sum(k*adv,axis=0)/safe
        nonlinear=-adv+g
        return nonlinear,g,grad
    def rhs(a):
        nonlinear,_,_=terms(a)
        return nonlinear-nu*k2*a
    def diag(a):
        nl,g,grad=terms(a)
        amp=np.sum(np.abs(a)**2,axis=0)
        transfer=np.sum((np.conj(a)*nl).real,axis=0)
        pressure=np.sum((np.conj(a)*g).real,axis=0)
        # omega_i = epsilon_ijk partial_j u_k.
        w=np.stack((grad[2,1]-grad[1,2],grad[0,2]-grad[2,0],grad[1,0]-grad[0,1]))
        production=float(np.mean(np.einsum("ixyz,ijxyz,jxyz->xyz",w,grad,w)))
        net=float(np.sum(k2*transfer))
        Z=float(.5*np.sum(k2*amp))
        E=float(.5*np.sum(amp))
        d=dict(E=E,Z=Z,production=net,
               vortex_relative_error=abs(production-net)/max(1,abs(net),abs(production)),
               nonlinear_energy_error=abs(float(np.sum(transfer)))/max(1,E),
               div_error=float(np.max(np.abs(np.sum(k*a,axis=0)))),
               bands={})
        for R in (1,2,4):
            sel=k2>R*R
            H=float(.5*np.sum(k2[sel]*amp[sel]))
            G=float(.5*np.sum(k2[sel]**2*amp[sel]))
            N=float(np.sum(k2[sel]*transfer[sel]))
            pres=float(np.sum(k2[sel]*pressure[sel]))
            d["bands"][R]=dict(H=H,G=G,N=N,F=H*H/(2*R*R),
                              pressure_error=abs(pres)/max(1,abs(N)),
                              spectral_reserve=G-R*R*H)
        return d
    series=[diag(u)]
    for _ in range(steps):
        a=rhs(u); b=rhs(u+.5*dt*a); c=rhs(u+.5*dt*b); d=rhs(u+dt*c)
        u=project(u+dt*(a+2*b+2*c+d)/6)
        require(bool(np.all(np.isfinite(u))),"nonfinite periodic trajectory")
        series.append(diag(u))
    def trap(a,b):return dt*(a+b)/2
    flux=diss=h2=jumps=positive_jumps=loss=0.0
    seq=(1,2,1,4)
    old=seq[0]
    f0=series[0]["bands"][old]["F"]
    prefix_defect=0.0
    max_prefix_flux=0.0
    for i,(l,r) in enumerate(zip(series,series[1:])):
        R=seq[min(3,4*i//steps)]
        if R!=old:
            j=l["bands"][R]["F"]-l["bands"][old]["F"]
            jumps+=j; positive_jumps+=max(j,0.0)
        a,b=l["bands"][R],r["bands"][R]
        flux+=trap(a["H"]*a["N"]/R**2,b["H"]*b["N"]/R**2)
        diss+=trap(2*nu*a["H"]*a["G"]/R**2,2*nu*b["H"]*b["G"]/R**2)
        h2+=trap(a["H"]**2,b["H"]**2)
        loss+=trap(2*nu*l["Z"],2*nu*r["Z"])
        prefix_defect=max(prefix_defect,abs(b["F"]-f0-jumps-flux+diss))
        max_prefix_flux=max(max_prefix_flux,flux)
        old=R
    f1=series[-1]["bands"][old]["F"]
    e_error=abs(series[-1]["E"]-series[0]["E"]+loss)
    err=dict(vortex=max(s["vortex_relative_error"] for s in series),
             pressure=max(b["pressure_error"] for s in series for b in s["bands"].values()),
             divergence=max(s["div_error"] for s in series),
             nonlinear_energy=max(s["nonlinear_energy_error"] for s in series),
             energy_quadrature=e_error,
             storage_quadrature=abs(f1-f0-jumps-flux+diss),
             max_prefix_storage_quadrature=prefix_defect,
             min_spectral_reserve=min(b["spectral_reserve"] for s in series for b in s["bands"].values()))
    # These are finite-grid algebraic gates, not continuation criteria.
    require(max(err[k] for k in ("vortex","pressure","divergence","nonlinear_energy"))<1e-8,
            "projection/production identity failed")
    require(err["min_spectral_reserve"]>=-1e-8,"spectral reserve failed")
    require(diss+1e-8>=2*nu*h2,"integrated spectral reserve failed")
    return dict(n=n,steps=steps,nu=nu,T=T,initial_E=series[0]["E"],final_E=series[-1]["E"],
                initial_Z=series[0]["Z"],final_Z=series[-1]["Z"],peak_Z=max(s["Z"] for s in series),
                signed_flux=flux,positive_jumps=positive_jumps,signed_jumps=jumps,H2_integral=h2,
                max_signed_prefix_flux=max_prefix_flux,storage_endpoint=f1,errors=err,
                tail_R4_max=max(s["bands"][4]["H"]/max(s["Z"],1e-300) for s in series))

def numeric(out,profile):
    rows=[numeric_run(n,s,profile) for n,s in ((16,32),(16,64),(24,64),(32,64))]
    def delta(a,b):
        return {k:abs(a[k]-b[k])/max(1e-14,abs(b[k]))
                for k in ("final_E","final_Z","H2_integral","signed_flux")}
    summary=dict(scope="PERIODIC_GALERKIN_DIAGNOSTIC_ONLY",profile=profile,rows=rows,
                 time_refinement=delta(rows[0],rows[1]),space_refinement=delta(rows[2],rows[3]),
                 actual_R3_cutoff_condition="UNKNOWN",actual_PDE_flux_bound="UNKNOWN",
                 universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",summary)
    print("NS_CLOSURE29_NUMERIC",json.dumps(summary),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=("exact","numeric"),required=True)
    p.add_argument("--profile",choices=("mix","concentrated"),default="mix")
    p.add_argument("--arithmetic-only",action="store_true")
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.mode=="exact":exact(a.out,a.arithmetic_only)
    else:numeric(a.out,a.profile)
if __name__=="__main__":main()
