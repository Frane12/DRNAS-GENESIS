# MUTUAL-BRAKE21 — co-driving and the occupation budget

Use SELF18 conventions: stretching P, D=||∇ω||², L=||Δω||²,
Z=||ω||²/2, H=P−νD=Z', G=P_+⁴/(Z²D³), dτ=Zdt.
Write G_τ=U+V with signed nonlinear and viscous contributions from
the verified budget. No new DNS or fitted memory is used here.

## Both physical terms can drive G at once while enstrophy grows

Consider the exact periodic initial velocity u=(cos y,0,cos x+2sin(x+y))
at ν=1/32. Its pressure source tr((∇u)²) is zero at this instant.
Using the exact 2.5D Fourier moments,

    Z=5/2, P=1/2, D=9, L=17, H=7/32,
    (P')_NL=5/4, (D')_NL=3, (P')_ν=−4νP,
    ((log G)')_NL=4(P')_NL/P−2P/Z−3(D')_NL/D=43/5>0,
    ((log G)')_ν=ν(−16+2D/Z+6L/D)=19/240>0.

Since G,Z are positive, both U and V are positive too. For a genuine
smooth compact solenoidal R³ witness, use curl(χA), with bounded
smooth periodic vector potential A and cutoff χ equal to one on a
large cube of complete periods and varying only in a fixed-width
boundary shell. Local extensive integrals differ by O(side²)
from the bulk. The full pressure source is supported only in the
shell and has L² norm O(side). The whole-space Hessian has L² norm
O(side) by the Fourier multiplier/L² estimate. Contracting with
ω⊗ω costs O(side^(5/2)) by Cauchy, smaller than the O(side³)
bulk. All displayed strict signs survive with sufficiently large
support. Whole-space G is not the periodic mean G, but the
logarithmic contributions and their signs converge.

Smooth local existence and strict signs yield a genuinely
positive-duration initial interval of simultaneous driving in one
flow. Under fixed-ν NS scaling u_λ=λu(λx,λ²t), the same interval
has physical duration λ^-2 and energy-clock duration λ^-1,
G scales λ, U and V scale λ². Consequently ∫(U+V)dτ during
the corresponding joint-positive interval scales λ while kinetic
energy scales λ^-1. No uniform energy-only upper bound on this
raw integrated co-driving can hold. The corresponding *log gain*
∫(U+V)/G dτ is invariant; the example does not disprove a log-gain
bound for each fixed datum or establish long-time same-flow escape.

## A sufficient capture criterion that permits joint-positive episodes

Let A be a high dyadic level reached for the first time on one
fixed trajectory. Let I_A be the interval since its **last** hit
of A/2; then G∈[A/2,A] throughout. For arbitrarily many completed
levels these I_A are pairwise disjoint, even with recharge. Put
J_A={τ in I_A:U>0 and V>0}. Bounding separately how high the shared
drive can get and how long it lasts is a checkable alternative to
requiring cancellation at every instant. Suppose one can derive
from the actual dynamics, with constants for that fixed datum,

* on I_A outside J_A, U+V≤aG+b, with a,b finite nonnegative;
* on J_A, U+V≤M(A), and its energy-clock duration is at most ℓ(A);
* limsup_(A→∞) 2 M(A)ℓ(A)/A < log 2.

These are sufficient, not proved by the split. On each I_A
integrate d(log G)/dτ retaining both signs; the net log gain
is log 2 exactly. Then

    log 2 ≤ (a+2b/A)|I_A| + 2 M(A)ℓ(A)/A.

As the elapsed energy clock is finite, all sufficiently high
completed disjoint intervals cannot each spend a fixed amount
of it. Thus sup G is finite. The same proof allows an additional
C G² term outside J_A if ∫G dτ is independently finite: sum
C∫_I_A G over the disjoint intervals only. This condition
covers *partial* actual peaks and real joint-positive intervals,
not just decayed endpoints or monotone trajectories. It needs no
extra memory. The criterion remains nontrivial especially when
co-driving is arbitrarily large but short, and can fail if it
spends enough log gain; the refuted guess “J_A is empty” is not
used. Neither energy alone nor signed endpoint cancellation gives
the stated occupancy/amplitude bounds.

A physical target for deriving the occupancy estimate is an
independent bound on the time before pressure-resolved
stretch input falls relative to **surviving** gradient stock, or
before the sign of one driving term switches. Retarded D' response
does not by itself provide that lower stock guarantee
(CANCELLATION19, TRANSIENT20). In particular full velocity-gradient
transport, orientation, pressure Hessian and viscous gradient
destruction must remain separate until combined in the correct
signed budgets. Defining M or ℓ post hoc from bounded terminal G
or integrating G' as its endpoint difference would not be a proof.
The sufficient estimate for arbitrary fixed data remains open.

The exact finite audit checks the joint-positive initial jet using
existing NEMESIS/NHC and CORE/NS-SAT when invoked with an installed
engine. These checks do not certify evolved trajectories.
