#!/usr/bin/env python3
"""Read-only adaptive spectral receiver boundary ledger from actual native sidecar.
No FFT, no field restart, no imposed triad donor labels.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
NU=1e-8
# Deterministic adaptive squared-frequency cutoff lambda=Msampled/U.
# Smooth high-frequency receiver transition lambda/2<|k|²<2lambda.
def mult(q,lam):
    x=(q/lam-.5)/1.5;z=np.clip(x,0.,1.)
    w=z*z*(3-2*z);dwlog=-6*z*(1-z)*q/(1.5*lam)
    return w,dwlog
def close(a,b,scale=0.):
    assert abs(a-b)<2e-8*max(1.,abs(a),abs(b),abs(scale)),(a,b,scale)
def rows_from(root):
    term=json.loads(next(root.rglob("terminal.json")).read_text())
    side=json.loads(next(root.rglob("native_band_sidecar.json")).read_text())
    assert term["reason"]==side["reason"]=="target" and term["anchor_sha256"]==side["anchor_sha"]
    assert term["accepted_steps"]==side["accepted_steps"] and side["overflow_bin"]==1025
    rows=[]
    for a,b in zip(term["rows"],side["rows"]):
        assert a["step"]==b["step"] and abs(a["t"]-b["t"])<1e-13
        bins=np.array(b["bins"],np.float64);assert bins.shape==(5,1026) and np.isfinite(bins).all()
        U=2*a["E"];Z=a["Z"];M=a["M_history_sampled_lower"];Zp=a["Z_prime"]
        close(b["M_history_sampled_lower"],M);close(bins[0].sum(),U);close(bins[1].sum(),Z);close(bins[2].sum(),0.,abs(a["P"]));close(bins[2].sum(),bins[3].sum()-bins[4].sum(),bins[3].sum())
        assert M>=Z*(1-1e-12);lam=M/U;assert lam>0 and 2*lam<=1024,("overflow intersects adaptive transition",lam)
        active=M==Z and Zp>0
        Mp=Zp if active else (0. if Z<M*(1-1e-12) else None)
        rate=None if Mp is None else Mp/M+2*NU*Z/U
        # Overflow contains all q>1024, entirely high pass and derivative zero.
        q=np.arange(1026,dtype=float);w,dwlog=mult(q,lam);w[-1]=1.;dwlog[-1]=0.
        s= float(w@bins[0]);f=2*float(w@bins[2]);vis=-2*NU*float(w@bins[1])
        pos=2*float(w@bins[3]);neg=2*float(w@bins[4]);close(f,pos-neg,pos)
        move=None if rate is None else rate*float(dwlog@bins[0])
        low_f=2*float((1-w)@bins[2]);close(f+low_f,0.,pos)
        rows.append(dict(t=a["t"],step=a["step"],M_sampled=M,Z=Z,U=U,
                         Zprime=Zp,sampled_growing_record=active,Mprime_sampled=Mp,
                         lambda_q=lam,lambda_log_rate_sampled=rate,
                         U_high=s,U_low=U-s,N_high=f,N_low=low_f,
                         positive_receiver_modes=pos,negative_receiver_modes_magnitude=neg,
                         viscosity_high=vis,viscosity_low=-2*NU*Z-vis,
                         moving_boundary_high=move,moving_boundary_low=None if move is None else -move,
                         rhs_high=None if move is None else f+vis+move,
                         rhs_low=None if move is None else low_f-2*NU*Z-vis-move,
                         U_transition=float(((q>=.5*lam)&(q<=2*lam))@bins[0]),
                         actual_mode_assignment="bins of squared frequencies; smooth weights evaluated on bin labels; overflow all high"))
    assert len(rows)==len(term["rows"])==len(side["rows"])==side["accepted_steps"]+1
    return rows
def trap(rows,k):
    if any(x[k] is None for x in rows):return None
    return math.fsum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rows,rows[1:]))
def totals(rows):
    a=rows[0];b=rows[-1];ks=("N_high","N_low","positive_receiver_modes","negative_receiver_modes_magnitude","viscosity_high","viscosity_low","moving_boundary_high","moving_boundary_low","rhs_high","rhs_low")
    out={k:trap(rows,k) for k in ks};d=b["U_high"]-a["U_high"];out.update(delta_U_high=d,delta_U_low=b["U_low"]-a["U_low"],high_quadrature_residual=None if out["rhs_high"] is None else d-out["rhs_high"],t0=a["t"],t1=b["t"],all_sampled_growing_records=all(x["sampled_growing_record"] for x in rows))
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--out",required=True);args=p.parse_args()
    roots=Path(args.root);lanes={}
    for tag in ("N384-primary","N384-half","N448-spatial"):
        r=rows_from(roots/tag);lanes[tag]=dict(rows=r,integrals=totals(r))
    a=lanes["N384-primary"]["rows"];b=lanes["N384-half"]["rows"];c=lanes["N448-spatial"]["rows"]
    assert len(a)==len(b[::2])==len(c)
    assert all(abs(x["t"]-y["t"])<1e-13 and abs(x["t"]-z["t"])<1e-13 for x,y,z in zip(a,b[::2],c))
    report=dict(scope="Exact native integer-shell unions with floating contractions; sampled record M and time quadrature numerical. 2N_u modal receiver net is full Leray nonlinearity but not donor/triad-resolved direction. Positive and negative receiver sums distinct from cross-band gross transfer; do not infer triad pair directions. Smooth high/low partition cancels moving and signed nonlinear boundary sums. No material trajectory or continuum proof.",lanes=lanes)
    Path(args.out).write_text(json.dumps(report,indent=2));print("ADAPTIVE_BOUNDARY_LEDGER",json.dumps({k:v["integrals"] for k,v in lanes.items()}),flush=True)
if __name__=="__main__":main()
