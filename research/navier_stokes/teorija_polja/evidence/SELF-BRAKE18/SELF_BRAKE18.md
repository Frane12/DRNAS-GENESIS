# SELF-BRAKE18 — signed efficiency budget and its obstruction

For smooth unforced decaying 3D NS, take Z=||ω||²/2,
P=∫ω·Sω (signed stretching), D=||∇ω||², L=||Δω||²,
H=P−νD=Z', G=P_+⁴/(Z²D³) and dτ=Zdt. Nontrivial finite-energy
solenoidal data have Z,D>0 before any zero-state continuation.
The pressure Hessian and full convection must retain their signs:

    P'=Q_S−Q_H+νQ_ν,
    Q_S=||Sω||², Q_H=∫ω·H_pω,
    Q_ν=2∫Δω·Sω+∫ω·ΔSω,
    D'=N_D−2νL,
    N_D=2Σ_k∫∂kω·[(∂kS)ω+S∂kω−(∂ku)·∇ω].

These are continuum balances. Projected archive versions require
their projection/reconstruction defect, not replacement of that defect
with an artificial pressure term.

## Exact split, Gronwall and accumulated signed excess

    Bbud=4ZD P'−2PD Z'−3PZ D'
        =B_NL+B_ν,
    B_NL=4ZD(Q_S−Q_H)−2P²D−3PZN_D,
    B_ν=ν(4ZD Q_ν+2PD²+6PZL),
    G'=P_+³ Bbud/(Z³D⁴).

The last equality extends across P=0 with derivative 0 and
holds also for P<0. No division by P is needed there. The proposed
estimate G'≤Z(aG+b) is exactly G_τ≤aG+b. If established for
finite nonnegative a,b depending only on the fixed datum and viscosity,
then, since τ≤E0/(2ν),

    G(τ)≤e^(aτ)G(0)+b(e^(aτ)−1)/a  (a>0),
    G(τ)≤G(0)+bτ                    (a=0).

For b=0 this reduces to pure exponential control, or constant
control if both vanish. More weakly, for
e(τ)=[G_τ−aG−b]_+, a uniform bound on ∫e dτ suffices, adding
∫e^(a(τ−s))e(s)ds to the above. Preserve signed cancellation:
an upper bound for the weighted signed remainder primitive also
suffices; bounding each absolute component individually is stronger
and can be misleading. These restatements identify quantitative
PDE targets, not independent proofs. One can instead control actual
first-hit record growth: on advancing r=log(Z/Z0), Q_*(r)>0,
∫dr/Q_*≤E0/(2ν). On P>0, Q_+=G y³(1−y)_+/ν³ with y=νD/P.
A sufficient independent geometric target is
G_* y_*³(1−y_*)_+≤C(u0,ν,T)(1+r) on these levels (or a fixed
positive-density subset of infinitely many disjoint dyadic r blocks).
It allows large G near viscous balance and needs no global J bound.
None of these bounds for a fixed arbitrary datum is proved here.

## Two precise instantaneous obstructions

1. **Even the viscous part of G′ has both signs during active growth.**
For the periodic, pressure-free-at-the-instant seed
u=(a cos y,0,b cos x+c sin(x+y)), spatial means from the ENERGY16
analytic audit give Z=(A+2x)/4, D=(A+4x)/2, L=(A+8x)/2,
P=abc/4 with A=a²+b²,x=c² and Q_ν=−4P. Hence

    (G'/G)_ν = ν[−16+2D/Z+6L/D]
             = ν(2x−A)(16x+6A)/[(A+2x)(A+4x)].

At the same ν=1/32, take a=b=1 and c=1/2 or c=2. Then
H=5/64 or 7/32, respectively, and the viscous efficiency derivatives
are negative and positive, respectively. All expressions for B_ν
are local. Curl-localizing a bounded periodic vector potential with
a fixed-width smooth cutoff about a large full-period cube adds
only O(side²) errors to each extensive local integral, so both
strict signs and H>0 transfer to genuine smooth compact R³ data.
This is no contradiction to kinetic energy dissipation. It excludes
using a universally nonpositive viscous G budget during H>0.

2. **No energy-only constants in G'≤Z(aG+b).** The compact R³
active witness from ENERGY16 (a=b=c=1,ν=1/16 at the periodic seed)
has full G'>0 and H>0 after large-cube localization. At fixed ν
scale uλ(x,t)=λu(λx,λ²t). Then Z→λZ, P,D→λ³, G→λG,
G'→λ³, while energy→E/λ. Thus fixed a,b from only an energy
ceiling and ν give RHS O(λ²+λ), too small.
For exact prescribed E*, superpose an amplitude-adjusted compact
background at a fixed positive support separation d. Energy,
Z,P,D,D' and the local terms of P' are additive at t=0. Cross pressure
source is identically zero because velocity supports are disjoint.
The remaining Hessian cross contractions are bounded with the
fourth-derivative Newton kernel on disjoint supports: H_bg at the
core is O(d^-5) and H_core at the background O(d^-5/λ), from their
kinetic masses. Pairing with ω² costs at most O(λ) and O(λ^-1),
respectively, both o(λ⁵) relative to P'. Therefore the leading
G'∼λ³G'_seed>0 and H∼λ³H_seed persist at exact fixed initial energy.
This does not refute datum-dependent a,b or any bound along one fixed
trajectory. Varying initial spatial concentration is not recurrent
amplification of a single flow.

The checks are finite rational identities; no NS simulation or
new SAT result asserted.

## Focused orchestra verification

`check_self_brake18.py` checks the algebra using exact rational
arithmetic. `engine_check.py ENGINE_DIR OUTPUT_DIR` then invokes
the existing GENESIS algebraic eliminator and independent replay;
NEMESIS identifies opposite polynomial sign witnesses at x=1/4
and x=4, both accepted by independent NHC. The native CORE and
NS-SAT certificates for two active-sign selections are SAT,
SAT; the incompatible-sign control is UNSAT. The solver checks
the finite exact catalogue only, not a continuum theorem. No DNS
was run.
