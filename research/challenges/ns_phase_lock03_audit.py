#!/usr/bin/env python3
"""Independent exact algebra audit; scalar controls are not NS trajectories."""
import argparse,json
from pathlib import Path
from fractions import Fraction as Q
import sympy as s

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    checks={}
    def eq(expr,name):
        residual=s.simplify(expr)
        if residual!=0: raise AssertionError((name,str(residual)))
        checks[name]="EXACT_ZERO"
    x,t,T,b=s.symbols("x t T b",real=True)
    c=s.Function("c")(t)
    W,z=s.Function("W"),s.Function("z")
    tau=T-t
    fixed=z(x-b)*W((x-b)/s.sqrt(tau))/s.sqrt(tau)
    moving=fixed.subs(b,c)
    eq(s.diff(moving,t)-s.diff(fixed,t).subs(b,c)+s.diff(c,t)*s.diff(moving,x),
       "moving_center_chain_rule")
    eq(tau*s.diff(moving,x)-
       (z(x-c)*s.diff(W(b),b).subs(b,(x-c)/s.sqrt(tau))+
        s.sqrt(tau)*W((x-c)/s.sqrt(tau))*s.diff(z(b),b).subs(b,x-c)),
       "moving_center_flux_factor")
    # Full space, or a spatial cutoff rescaled consistently:
    # dx scales lambda^-3, tau scales lambda^-2, u scales lambda, grad u lambda^2,
    # physical B scales lambda^2, center velocity lambda, similarity y invariant.
    L=s.symbols("lambda",positive=True)
    for name,power in (
        ("H_scale",1+2-3),("J_scale",-1+4-3),
        ("D_scale",1+2-3),("F_scale",2+1-3),
        ("motion_scale",2+1-3),("cutoff_transport_scale",-1+1+2+1-3),
        ("cutoff_diffusion_scale_1",2+1-3),
        ("cutoff_diffusion_scale_2",2-1+2-3)):
        eq(L**power-1,name)
    v=s.symbols("y",positive=True)
    W1=s.erf(v/2)/v; W2=1/(2+v*v)
    op=lambda f:s.diff(f,v,2)+(2/v+v/2)*s.diff(f,v)+f/2
    eq(op(W1),"W1_adjoint")
    eq(op(W2)+W2*(s.Rational(1,4)+(v*v-6)**2/(4*(v*v+2)**2)),"W2_damping")
    H0,Hend,loss,eta,C=s.symbols("H0 Hend loss eta C",nonnegative=True)
    # From H_end+loss=H0+feed, feed<=(1-eta)*loss+C:
    # H_end+eta*loss <= H0+C. No estimate of eta or C is claimed.
    feed=Hend+loss-H0
    eq((1-eta)*loss+C-feed-(H0+C-Hend-eta*loss),"weighted_gap_equivalence")
    eq((feed-loss)-(Hend-H0),"cumulative_deficit_identity")
    # Equal-duration blocks, repeated: H decreases 2->1 then increases 1->2.
    # S=J+D is 1 then 2, F is 0 then 3. D=H/8, H2=H/2, J=S-D>=3/4.
    # R=F/S is 0 then 3/2; ordinary mean 3/4, dissipation-weighted mean 1.
    rates=[Q(1),Q(2)]; ratios=[Q(0),Q(3,2)]
    feeds=[r*l for r,l in zip(ratios,rates)]
    H=[Q(2)]
    for f,l in zip(feeds,rates): H.append(H[-1]+f-l)
    if H!=[Q(2),Q(1),Q(2)]:raise AssertionError("cycle storage")
    if sum(ratios)/2!=Q(3,4) or sum(feeds)/sum(rates)!=1:
        raise AssertionError("weighted countercontrol")
    if min(rates)-max(H)/8<=0:raise AssertionError("positive J")
    checks["ordinary_average_countercontrol"]="EXACT_FRACTIONS"
    # Tail control with exactly zero net energy change after each cycle; unbounded accumulated J.
    for n in (1,2,16,128,1024):
        if n*sum(feeds)!=n*sum(rates):raise AssertionError("repeated scalar cycle")
    checks["periodic_scalar_tail"]="EXACT_FRACTIONS"
    # A finite-time measurement of loss cannot decide the required margin for the infinite tail.
    result=dict(scope="EXACT_ALGEBRA_ONLY",identities=checks,
        average_countercontrol=dict(time_mean="3/4",loss_weighted_mean="1",storage=["2","1","2"],
                                     cycle_loss="3",cycle_feed="3",cycle_J_lower="5/2",
                                     is_PDE_trajectory=False),
        sufficient_condition="uncut balance; integrated positive feed <= C+(1-eta)*integrated loss, eta>0",
        moving_center_term="-tau integral (|u|^2/2) a'(t).grad(phi)",
        limitations="scale invariance and scalar balance identities do not prove a weighted gap; suitable-solution and cutoff limits require analytic review",
        independent_review="PENDING",universal_regularity="UNKNOWN")
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"audit.json").write_text(json.dumps(result,indent=2)+"\n")
    print("NS_PHASE_LOCK03_AUDIT",json.dumps(result,sort_keys=True))
if __name__=="__main__":main()
