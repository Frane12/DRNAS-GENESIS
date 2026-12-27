#!/usr/bin/env python3
"""Exact finite support phase-resolved fixed donor |k|<=4 mediator exchange.
Native snapshot & sidecar only; all potentially contributing modes used.
No assumption of donor monotonicity or triadic locality.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import compact_evolve as C
DONOR2=16;SUPPORT2=64
def sq(k):return sum(i*i for i in k)
def close(a,b,scale=0.):
    assert abs(a-b)<=1e-8*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def run(args):
    src=Path(args.state);meta=json.loads(src.with_suffix(".json").read_text());row=meta["row"]
    assert C.sha(src)==meta["checkpoint_sha256"]==args.sha
    side=json.loads(Path(args.sidecar).read_text());assert side["reason"]=="target"
    rr=next(x for x in side["rows"] if x["step"]==meta["step"] and abs(x["t"]-row["t"])<1e-13)
    assert rr["E"]==row["E"] and rr["Z"]==row["Z"]
    g=C.Compact(meta["n"],args.work,1);u=g.vector("u");g.load(src,u)
    assert g.cut>=8
    modes={}
    for sl in g.chunks():
        for j in np.nonzero(g.q[sl]<=SUPPORT2)[0]:
            k=tuple(int(x) for x in g.k[:,sl][:,j]);v=np.array(u[:,sl][:,j])
            modes[k]=v
            if k[2]>0:modes[tuple(-x for x in k)]=v.conj()
    # Full support of both low inputs, or k low and p low in the reverse term.
    assert len(modes)==sum(sq((i,j,l))<=64 for i in range(-8,9) for j in range(-8,9) for l in range(-8,9))
    D={k:v for k,v in modes.items() if sq(k)<=DONOR2};H={k:v for k,v in modes.items() if sq(k)>DONOR2}
    for k,v in modes.items():
        close(abs(np.dot(k,v)),0.,np.linalg.norm(v)*8)
        close(np.linalg.norm(v-modes[tuple(-x for x in k)].conj()),0.,np.linalg.norm(v))
    result=dict(H_from_D_low_mediator_ordered=[],D_from_H_low_mediator_ordered=[],D_from_D_low_mediator_ordered=[])
    # Physical energy half norm derivative. Each ordered p mediator, q donor,
    # k receiver contribution evaluated with actual complex phase.
    for p,vp in D.items():
        for q,vq in D.items():
            k=tuple(x+y for x,y in zip(p,q));vk=modes[k]
            z=-float(np.vdot(vk,1j*np.dot(q,vp)*vq).real)
            if k in H:result["H_from_D_low_mediator_ordered"].append(z)
            else:result["D_from_D_low_mediator_ordered"].append(z)
        for k,vk in D.items():
            q=tuple(x-y for x,y in zip(k,p))
            if q in H:
                vq=H[q];z=-float(np.vdot(vk,1j*np.dot(q,vp)*vq).real)
                result["D_from_H_low_mediator_ordered"].append(z)
    stats={}
    for key,v in result.items():
        stats[key]=dict(sum=math.fsum(v),positive=math.fsum(x for x in v if x>0),negative=math.fsum(x for x in v if x<0),count=len(v))
    a=stats["H_from_D_low_mediator_ordered"];b=stats["D_from_H_low_mediator_ordered"];d=stats["D_from_D_low_mediator_ordered"]
    close(a["sum"]+b["sum"],0.,a["positive"]+b["positive"]);close(d["sum"],0.,d["positive"])
    bins=np.asarray(rr["bins"]);close(bins[0].sum(),2*rr["E"]);close(bins[1].sum(),rr["Z"]);close(bins[2].sum(),0.,abs(row["P"]))
    checkDonor=math.fsum(float(np.vdot(v,v).real) for v in D.values());close(checkDonor,float(bins[0,:17].sum()))
    donor_total=float(bins[2,:17].sum());receiver_total=-donor_total
    out=dict(sha=args.sha,n=meta["n"],time=row["t"],donor_cut_q=DONOR2,
      fixed_donor_U=checkDonor,low_mode_count=len(D),all_extract_count=len(modes),power_E_internal=stats,
      receiver_total_nonlinear_power_E=receiver_total,receiver_from_donor_low_mediator_E=a["sum"],
      receiver_from_donor_complementary_high_mediator_E=receiver_total-a["sum"],
      donor_total_nonlinear_power_E=donor_total,low_mediator_skew_residual=a["sum"]+b["sum"],
      scope="Fixed orthogonal donor D=|k|<=4, H=D complement. Advective donor→H exchange mediated by u_D: all p,q in donor, output ≤8; reverse by skew transport. Complementary u_H mediator obtained from full signed receiver aggregate (not individual high triads). Ordered positive/negative contributions are symmetry-dependent and not additional irreversible flux. Pressure drops under solenoidal test. E=U/2; multiply by 2 to compare sidecar U ledger. Numerical spatial snapshot, no cumulative or continuum claim.")
    Path(args.out).write_text(json.dumps(out,indent=2));print("FULL_LOW_DONOR_MEDIATOR",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--state",required=True);p.add_argument("--sidecar",required=True);p.add_argument("--sha",required=True);p.add_argument("--work",required=True);p.add_argument("--out",required=True);run(p.parse_args())
