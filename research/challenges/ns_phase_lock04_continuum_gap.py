#!/usr/bin/env python3
"""Research-only successor to phase-lock03. No global proof or continuum trajectory.
Fixed center, full space, nu=1 (or rescale time/velocity consistently).
For tau=T-t, phi1=erf(|x-a|/(2 sqrt(tau)))/|x-a|.
On B_r(a) x (T-r^2,T), phi1>=erf(1/2)/r>3/(8r):
erf(z)/z is decreasing, erf is increasing, pi<4, exp(-1/4)>3/4.
If uncut balance H_s+J+D=F holds on all smooth prefixes,
s=-log(tau), J=sqrt(tau)*int W |grad u|^2, D>=0, H>=0,
and int F_+ <= C+(1-eta)*int(J+D) with C finite independent
of prefix endpoint and eta>0, then int J ds <= (H0+C)/eta.
Since J ds=int phi |grad u|^2 dx dt, absolute continuity gives
r^-1 int_{Q_r}|grad u|^2 <= (8/3)*int_{Q_r}phi |grad u|^2 -> 0.
The suitable-weak-solution local dissipation epsilon criterion then gives
regularity at this fixed (a,T), subject to its hypotheses.
Universal gap, cutoff removal on limiting prefixes, suitable extension,
and uniform control against escape to infinity are NOT established.
"""
import argparse,json,math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_phase_lock03_adversarial as p

# Independent near-horizon finite periodic controls, NOT R3 trajectories.
# Keep fixed and advected centers separate; only fixed center enters above lemma.
p.T=.02
p.END=.0198
p.WINDOWS=(0.,.00495,.0099,.01485,.0187,.0198)
p.CASES["compressed"]=[(-2200,.65,(-.2,0,0),(0,0,1),"strain"),
                       (3200,.48,(.15,.1,0),(1,1,0),"swirl"),
                       (-1800,.5,(0,-.2,.15),(1,0,1),"strain")]
p.CASES["reverse"]=[(-amp,r,c,a,k) for amp,r,c,a,k in p.CASES["nested"]]
SCOPE="T3_NEAR_HORIZON_EMPIRICAL_ONLY"

def audit():
    # Exact rational lower bound and finite-prefix budget implication.
    assert Q(2,1)/2 * Q(1,2)*Q(3,4)==Q(3,8)
    count=0
    for H0 in (Q(0),Q(1),Q(7,3)):
        for S in (Q(0),Q(1),Q(10),Q(1000)):
            for eta in (Q(1,100),Q(1,4),Q(1,2),Q(1)):
                for C in (Q(0),Q(1),Q(9)):
                    for F in (Q(0),(1-eta)*S+C,(1-eta)*S+C+1):
                        H=H0+F-S
                        if H>=0:
                            assert (F<=(1-eta)*S+C)==(H+eta*S<=H0+C)
                            if F<=(1-eta)*S+C: assert S<=(H0+C)/eta
                            count+=1
    # Finite prefixes can never exclude a late cycle with weighted ratio 1.
    # This is scalar balance, not an NS solution.
    for n in (1,10,100,10000):
        H=Q(2); S=Q(3)*n; F=Q(3)*n
        assert H+F-S==H and F-Q(3,4)*S==Q(3,4)*n
    # Exact abstract dyadic tail example: finite mass => vanishing cylinder mass.
    for k in range(1,50):
        assert sum((Q(1,2**j) for j in range(k,k+10)),Q(0)) < Q(1,2**(k-1))
    return dict(scope="CONDITIONAL_FIXED_CENTER_R3_LEMMA_AND_EXACT_ARITHMETIC",
        fixtures=count,scalar_late_cycle="REFUTES_FINITE_PREFIX_INFERENCE",
        weight_lower="3/(8*r)",dissipation_implication="conditional CKN local criterion",
        universal_gap="UNKNOWN",cutoff_removal="PENDING",suitable_extension="PENDING",
        uniform_all_space_control="PENDING",independent_review="PENDING",
        universal_regularity="UNKNOWN")

def window_budget(rows):
    s=np.array([r["s"] for r in rows])
    F=np.array([r["feed_pos"] for r in rows]); S=np.array([r["S"] for r in rows])
    assert np.all(np.diff(s)>0) and np.all(S>=0) and np.all(F>=0)
    def cumulative(y): return np.r_[0,np.cumsum((y[1:]+y[:-1])*np.diff(s)/2)]
    loss=cumulative(S); feed=cumulative(F)
    trials={}
    for eta in (.01,.05,.1,.25,.5,.75,.9,.95,.99):
        g=feed-(1-eta)*loss
        # Max prefix debt and max debt on any sampled subinterval. No reset in prefix.
        trials[str(eta)]=dict(C_prefix_sampled=max(0.,float(np.max(g))),
                              C_any_window_sampled=float(np.max(g-np.minimum.accumulate(g))),
                              end_deficit=float(-g[-1]))
    return dict(weighted_ratio=float(feed[-1]/loss[-1]) if loss[-1]>0 else None,
                min_loss=float(np.min(S)),loss=float(loss[-1]),feed=float(feed[-1]),
                max_prefix_debt=trials)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("--audit",action="store_true")
    a.add_argument("--case",choices=p.CASES,default="strong")
    a.add_argument("--grid",choices=p.GRIDS,default="base")
    a.add_argument("--out",type=Path,required=True)
    args=a.parse_args()
    if args.audit:
        report=audit()
    else:
        raw=p.Adversary(args.case,args.grid).run()
        series=raw.pop("full_series")
        modes={}
        for m in ("fixed","moving"):
            rows=[dict(s=r["s"],**r[m]) for r in series]
            modes[m]=dict(full=window_budget(rows),coarse=window_budget(rows[::2]),
                          late=window_budget(rows[-19:]),
                          max_sampled_ratio=raw["reports"][m]["max_ratio"],
                          balance_relative=raw["reports"][m]["balance_relative"])
        report=dict(scope=SCOPE,case=args.case,grid=args.grid,T=p.T,end=p.END,
            modes=modes,metadata=raw,series=series,
            certificate=False,universal_gap="UNKNOWN",universal_regularity="UNKNOWN")
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("NS_PHASE_LOCK04",json.dumps({k:v for k,v in report.items() if k not in ("series","metadata")},allow_nan=False))
if __name__=="__main__":main()
