#!/usr/bin/env python3
"""ADAPTIVE53: nested norm-allocation refinement of verified ADAPTIVE52.
Conditional R3 a posteriori experiment. Preserve the same compact reference,
signed trace-free joint strain, entire continuum error Fourier tail, and
orthogonal transfer estimate. ADAPTIVE52 gives c^2 >= 1/(3*pi).
Use the rational outward c=163/500 < 1/3 and the same Young formula
27*c^4/(128*alpha^3). No new PDE cancellation is assumed.

Refine the q=X1^2/y partition from 4 to 8, and include every previous
viscosity split in the 1/16,...,15/16 grid. On each child bin all upper
coefficients (x0, cross, linear maxima, and q^3) are bounded by those
of its parent; taking minima over a superset of delta and maxima over
children cannot worsen the bound. Cap by the previously valid geometry
route, as in ADAPTIVE52. Nondecreasing rates give exact right-sum lower
crossing times. Inherit all conditional analytic premises; no claim of
global regularity or actual R3 gate entry. Target 1/10 is a search goal.
"""
import argparse,json,sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_adaptive49 as old
import ns_adaptive50 as prev
import ns_adaptive51 as geom
import ns_adaptive52 as spec
import ns_stability45 as stab
import ns_clock_certificate43 as cert
import ns_handoff46 as hand

SCOPE="ADAPTIVE53_CONDITIONAL_NESTED_ALLOCATION_LEDGER"
NU=stab.NU
req=old.req
C=Q(163,500)
CUBIC=27*C**4/128
BINS=8
DELTAS=tuple(Q(i,16) for i in range(1,16))
SOURCE_SHA="a39db864aed194f2cb5f383bf9e512b62c603600662e70685503cd6795cef3da"
BASE_REPLAY=spec.replay
BASE_RATE=spec.upper_rate
BASE_TEST=spec.selftest

def spectral_certificate(c=C,band_count=2,divfree=True):
    req(divfree,"Leray angular reduction requires divergence-free error")
    req(band_count==2,"both continuum bands, including infinite tail, required")
    req(c>0 and c*c>=1/(3*cert.PI_LO),"Fourier constant not enclosed")
    return dict(domain="R3",fourier="unitary",low_radial="pi/(4 sqrt(a*b))",
        high_radial="pi/(4 sqrt(a*b))",angular="8*pi/3",
        band_count=band_count,c=str(c),cubic=str(27*c**4/128),
        q_bins=BINS,deltas=[str(d) for d in DELTAS],
        transfer="all input products; orthogonal output projections; Cauchy",
        conditional_on_independent_analytic_review=True)

def upper_rate(b,R,k,y):
    # Same signed strain and q allocation as ADAPTIVE51; only nonlinear
    # coefficient changed by the continuum estimate. Keep old route as
    # a no-regression cap. Each rounded expression is nondecreasing.
    mu,G,H=(b[x] for x in ("mu","G","H"))
    J=min(2*mu,b.get("J",2*mu))
    req(min(mu,G,H,J,y)>=0 and R>0 and k>=1 and NU>0,"rate domain")
    sy=prev.sqrt_up(y);rates=[]
    for i in range(BINS):
        lo,hi=Q(i,BINS),Q(i+1,BINS)
        x0=prev.sqrt_up(1-lo)*sy/k
        cross=prev.sqrt_up(Q(1,4) if lo<=Q(1,2)<=hi else max(lo*(1-lo),hi*(1-hi)))
        hlin=max(Q(0),max(2*(mu*(1-q)+(J-k*k*NU)*q) for q in (lo,hi))+2*H*cross/k)
        glin=max(Q(0),2*(mu-k*k*NU*lo))
        common=2*k*k*R*x0
        z=G*x0+R
        rates.append(common+min(
            min(hlin*y+R*R/(2*d*NU),glin*y+z*z/(2*d*NU))
            +CUBIC*(hi*y)**3/((1-d)*NU)**3 for d in DELTAS))
    return min(geom.upper_rate(b,R,k,y),max(rates))

def lower_time(b,R,k,y,Y,n):
    req(0<=y<Y and n>0,"crossing domain")
    step=(Y-y)/n;D=2**80
    vals=(step*D/upper_rate(b,R,k,y+i*step) for i in range(1,n+1))
    return Q(sum(v.numerator//v.denominator for v in vals),D)

def step_trial(b,R,k,y,h,parts=24):
    if y>=old.LIMIT:return None
    cap=min(old.LIMIT,max(y+1,2*y))
    if lower_time(b,R,k,y,cap,parts)<=h:return None
    l,r=y,cap
    for _ in range(14):
        m=(l+r)/2
        if lower_time(b,R,k,y,m,parts)>h:r=m
        else:l=m
    Y=hand.ceilq(r);t=lower_time(b,R,k,y,Y,parts)
    req(t>h and Y>=y,"strict outward endpoint")
    return dict(y_start=str(y),y_before_reanchor=str(Y),time_lower=str(t),
                scheme="NESTED_CONTINUUM_ALLOCATION",parts=parts)

def replay(ledger,initial):
    live=dict(initial);t=Q(0)
    for row in ledger:
        req(Q(row["t0"])==t and Q(row["t1"])>t,"contiguous time")
        h=Q(row["t1"])-t
        req(h==Q(row["macro_h"])*Q(row["fraction"]),"accepted time fraction")
        b={k:Q(v) for k,v in row["bounds"].items()};R=Q(row["R_exact"])
        j0,j1=Q(row["jump_L2_squared"]),Q(row["jump_curl_squared"])
        nxt={}
        for sk,z in row["chains"].items():
            k=int(sk)
            req(k in live and Q(z["y_start"])==live[k],"error reset or revived chain")
            req(z["scheme"]=="NESTED_CONTINUUM_ALLOCATION","scheme")
            Y=Q(z["y_before_reanchor"])
            L=lower_time(b,R,k,live[k],Y,int(z["parts"]))
            req(L==Q(z["time_lower"]) and L>h,"strict crossing replay")
            end=old.add_jump(Y,k,j0,j1)
            req(end==Q(z["y_after_reanchor"]) and end>=Y,"reanchor replay")
            nxt[k]=end
        req(bool(nxt),"empty accepted chain")
        live=nxt;t=Q(row["t1"])
    return t,live

def selftest():
    proof=spectral_certificate()
    req(CUBIC==27*C**4/128 and CUBIC<Q(1,384),"nonlinear coefficient")
    req(BINS==2*spec.BINS and set(prev.DELTAS)<=set(DELTAS),"nested allocations")
    for i in range(BINS):
        lo,hi=Q(i,BINS),Q(i+1,BINS)
        plo,phi=Q(i//2,spec.BINS),Q(i//2+1,spec.BINS)
        req(plo<=lo<hi<=phi,"parent containment")
    req(Q(13,40)**2<1/(3*cert.PI_HI),"invalid tighter constant fixture")
    for args in ((Q(13,40),2,True),(C,1,True),(C,2,False)):
        try:spectral_certificate(*args)
        except ValueError:pass
        else:raise ValueError("invalid spectral certificate accepted")
    # Both band energies positive: dropping high produces a strictly
    # smaller bound than the full Cauchy enclosure. Exact fixture.
    req(Q(1,6)/cert.PI_LO<Q(1,3)/cert.PI_HI,"missing-band negative control")
    # Orthogonal output energy split: scalar two-band Cauchy identity.
    for a,b,c,d in ((1,2,3,4),(2,0,1,5),(0,3,0,4)):
        req((a*c+b*d)**2<=(a*a+b*b)*(c*c+d*d),"output band transfer")
    for k in (1,2,4):
        for b in (dict(mu=Q(2),G=Q(5),H=Q(4),J=Q(3)),
                  dict(mu=Q(13),G=Q(125),H=Q(182),J=Q(18))):
            R=Q(6);ys=[Q(i,16) for i in range(65)]
            fs=[upper_rate(b,R,k,y) for y in ys]
            req(all(x<=z for x,z in zip(fs,fs[1:])),"rate monotonic")
            req(all(f<=BASE_RATE(b,R,k,y) for f,y in zip(fs,ys)),"no scalar regression")
    BASE_TEST()
    print("NS_ADAPTIVE53_SELFTEST",json.dumps(dict(status="PASS",proof=proof,
        invalid_constant_rejected=True,discarded_high_tail_rejected=True,
        nondivfree_rejected=True,orthogonal_transfer=True,nested_partition=True,old_deltas_retained=True)),flush=True)

def archive(args):
    p=args.archive;src=json.loads((p/"summary.json").read_text())
    req(src["scope"]==spec.SCOPE,"source scope")
    req(cert.sha(p/"summary.json")==SOURCE_SHA,"pinned source summary hash")
    initial={int(k):Q(v) for k,v in src["initial_y"].items()}
    T,final=BASE_REPLAY(src["ledger"],initial)
    req(T==Q(src["last_conditional_time"]) and final=={int(k):Q(v) for k,v in src["final_y"].items()},"old replay")
    req(src["p"]==6 and T==Q(69,2560),"pinned campaign")
    live=dict(initial);ledger=[];rows=[];last=None
    for i,row in enumerate(src["ledger"]):
        macro=p/("macro_%02d"%i);ep=macro/"accepted_endpoint.npz"
        req(cert.sha(ep)==row["endpoint_sha256"],"endpoint source hash")
        a=json.loads((macro/"audit.json").read_text())
        fb0=[{k:Q(v) for k,v in z.items()} for z in a["field_bounds"]]
        b0,R=geom.prefix(fb0,a["residual"],Q(row["fraction"]))
        req(b0=={k:Q(v) for k,v in row["bounds"].items()} and R==Q(row["R_exact"]),"old residual replay")
        with np.load(macro/"potential_controls.npz",allow_pickle=False) as f:
            req(int(f["p"])==6 and Q(str(f["interval"]))==Q(row["macro_h"]),"control metadata")
            controls=list(zip(f["ar"],f["ai"]))
        if last is not None:req(all(np.array_equal(x,y) for x,y in zip(last,controls[0])),"reference continuity")
        last,j0,j1=old.endpoint(controls,Q(row["fraction"]),6)
        with np.load(ep,allow_pickle=False) as f:
            req(all(np.array_equal(x,f[k]) for x,k in zip(last,("ar","ai"))),"endpoint coefficients")
        req(j0==Q(row["jump_L2_squared"]) and j1==Q(row["jump_curl_squared"]),"reanchor source replay")
        fb=[]
        for c in controls:
            u,d=old.compact_one(c,6)
            fb.append(geom.geometry_bounds(*u,d,old.L,40))
        for x,z in zip(fb,fb0):
            req(all(x[k]==z[k] for k in ("mu","G","H","J")),"original geometry replay")
        b,R=geom.prefix(fb,a["residual"],Q(row["fraction"]))
        h=Q(row["t1"])-Q(row["t0"]);nxt={};chains={}
        for k,y in live.items():
            z=step_trial(b,R,k,y,h)
            if z is None:continue
            end=old.add_jump(Q(z["y_before_reanchor"]),k,j0,j1)
            z["y_after_reanchor"]=str(end);nxt[k]=end;chains[str(k)]=z
        if not nxt:break
        for k,z in row["chains"].items():
            req(int(k) in nxt and nxt[int(k)]<=Q(z["y_after_reanchor"]),"same-path regression")
        ledger.append(dict(row,bounds={k:str(v) for k,v in b.items()},chains=chains));live=nxt
        v=dict(t=row["t1"],J=float(b["J"]),two_mu=float(2*b["mu"]),new={str(k):float(v) for k,v in live.items()},old={k:float(Q(v["y_after_reanchor"])) for k,v in row["chains"].items()})
        rows.append(v);print("NS_ADAPTIVE53_ARCHIVE_STEP",json.dumps(v),flush=True)
    t,final=replay(ledger,initial)
    req(t==T and len(ledger)==len(src["ledger"]),"complete same-path archive")
    req(4 in final and final[4]<Q(src["final_y"]["4"]),"strict same-time k=4 improvement")
    result=dict(scope="ADAPTIVE53_ARCHIVED_CONDITIONAL_COMPARISON",source_sha256=cert.sha(p/"summary.json"),spectral_certificate=spectral_certificate(),old_time=str(T),new_time=str(t),rows=rows,ledger=ledger,actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN")
    args.out.mkdir(parents=True,exist_ok=False);old.dump(args.out/"summary.json",result)
    print("NS_ADAPTIVE53_ARCHIVE",json.dumps({k:v for k,v in result.items() if k!="ledger"}),flush=True)

def main():
    old.step_trial=step_trial;old.replay=replay;old.SCOPE=SCOPE
    old.rates_for_prefix=geom.prefix;stab.field_bounds=geom.geometry_bounds
    if len(sys.argv)>1 and sys.argv[1]=="archive":
        a=argparse.ArgumentParser();a.add_argument("mode");a.add_argument("--archive",type=Path,required=True);a.add_argument("--out",type=Path,required=True)
        args=a.parse_args();selftest();archive(args)
    else:
        old.selftest=selftest;old.main()

if __name__=="__main__":main()
