# DRNAS YOYO — delayed cumulative feedback: overlap, normalized lag clock and regular tail

23 Dec 2026. Work on one actual unforced incompressible R³ trajectory on an arbitrary smooth existence prefix; no assumption of global continuation on that branch. Keep the existing actual B=Sω record-coercive stock and disjoint paid masks. These are exact time bookkeeping and late-tail estimates, not a proof of signed generic HH compensation on the whole pre-entry history.

## 1. Actual completed-cycle identity; overlap counted once

On a smooth compact interval use the already derived B equation
(D_t−νΔ) B=−H_pω−2ν C, C=Σ_j(∂jω·∇)∂j u.
Write W=∫|B|³, q=1/2, γ=3/2, K_B=c0 M^-3/2 W^(1/3), Kδ=max(K_B,δ), χ=1_{K_B>δ}, C_B=c0 M^-3/2 W^-2/3, and dρ=d log M where M is running maximum of Z. Define actual weighted terms:
N=γ χK_B ρ′≥0,
Q=ν χ C_B ∫[|B||∇B|²+Σ_j(B·∂jB)²/|B|]≥0,
S=χ C_B∫|B|B·(−H_pω−2νC).
Use zero convention at B=0 and the stated clip. Exact chain rule a.e.:
Kδ′+N+Q=S_paid+S_HH,
with S_paid + S_HH disjoint from the actual full source S. Existing ledger gives S_paid≤Q_used+g, g≥0 integrable, Q_used≤Q (actual earlier allocations), leaving Q_rem=Q−Q_used.

For arbitrary [a,b], exact integral and paid inequality imply
Kδ(b)−Kδ(a)+∫_a^b N ≤∫_a^b(S_HH−Q_rem)+∫_a^b g.
In particular for a completed stock cycle Kδ(b)=Kδ(a), its signed HH-minus-remaining-heat excess is bounded below by the still-retained normalizer minus the paid debit. Returning to the previous stock value does not imply the signed source integral vanishes: the actual full source also paid its heat and record normalization. Summing this equality over disjoint closed cycles costs each paid term once. For overlapping candidate windows I_j, unweighted summation multiplies actual instantaneous terms by the overlap count m(t). If using χ_j(t)=1_{I_j}(t)/m(t) where m>0, ∑χ_j=1_union. Integration by parts on each labeled window necessarily produces interface terms ∫Kδ dχ_j, including interfaces from other windows. These telescope after summing because ∑dχ_j=d1_union, leaving one endpoint pair per connected component, never one independent heat or normalizer per label. This is bookkeeping, not a proof that S_HH cancels.

## 2. Exact normalized overlapping-history average (stronger Fubini transfer)

Let h(t)>0 be continuous nonincreasing, h(t)≤h0, e.g. h0(M(t)/Z0)^−4/7 as in the actual adaptive reference. Let s(t)=max(0,t−h(t)) and
A_h f(t)=h(t)^−1 ∫_{s(t)}^t f(σ)dσ
for nonnegative measurable f. Denominator is the chosen lag h, not the shorter initial-window elapsed time. For fixed source σ∈[0,T], the endpoints t which count it are exactly an initial interval within [σ,T]: t−σ≤h(t). Write its upper endpoint t*. Monotone h yields h(t)≥h(t*)≥t*−σ throughout that interval (endpoint limits are enough). Consequently
∫_{t=σ}^T [1_{t−σ≤h(t)}/h(t)]dt ≤ (t*−σ)/h(t*) ≤1.
Tonelli gives the exact, horizon-independent estimate
**∫₀ᵀ A_h f(t)dt ≤ ∫₀ᵀ f(t)dt.**
For any nonnegative nonincreasing weight w(t), w(t)≤w(σ) when t≥σ, so also ∫w(t)A_h f(t)dt≤∫w(s)f(s)ds. No multiplier loss regardless of overlapping windows or scale count. This is stronger than merely counting each σ for at most h0 physical time. It does NOT hold by this reasoning for arbitrary increasing or oscillatory weights.

For the other endpoint operator φ(t)=t−h(t)≥0, φ(t₂)−φ(t₁)≥t₂−t₁, so its inverse is 1-Lipschitz. Change of variable/pushforward domination gives ∫_{φ≥0} f(φ(t))dt≤∫ f(s)ds and the same with a nonincreasing weight. For early t<h(t), s=0 and the length is ≤h0. Hence for Z(s(t)), add at most h0 Z0 to its ordinary energy clock.

Apply to already proved nonnegative budgets, e.g.
g_PD=(|P′|+|D′|)/(D+d0)^(4/3), g_R=1_rec |R′|/Z,
and g_L=L/(D+d0)^(4/3). Their delayed normalized averages have uniformly finite time integral, individually or as a finite sum. For the normalized primitive of the P′ signed rate, the same inequality bounds the absolute lag difference divided by h by applying to the positive absolute rate. This transfers existing clocks to a precise delayed window operator without repeated debit. It does not show that the unpaid joint HH residual has such an average representation.

## 3. Stronger integrated bound for the actual affine historical reference

Use the endpoint homogeneous derivative estimates in archived overnight-drnas/YOYO-LOW-TRANSPORT-RESPONSE.md and YOYO-HH-SOURCE-WEDGES.md with added relative operators as in YOYO-ANGULAR-NULL-RESPONSE.md; these are actual linear-reference estimates. In particular late endpoint t≥h(t):
Z_v(t) ≤ C[ Z(s(t))+A_h Z(t)],
D_v(t)=||∇curl v||₂² ≤ C/(ν h(t)) [Z(s(t))+A_h Z(t)].
On early s=0: Z_v≤C[Z0+A_h Z], D_v≤C[D0+(νh)^−1(Z0+A_h Z)]. Constants uniform before the smooth endpoint, with dependencies already specified in prior notes (data, parameters).

By Section 2 and ∫Z≤E0/(2ν),
**∫₀ᵀ Z_v dt + ν∫₀ᵀ h(t) D_v dt ≤ C(E0,ν,h0,Z0,D0, prior parameters)**,
independent of T, records or window overlap; early additional contribution bounded by Cν h0²D0+h0 Z0. D_v convention here is unmultiplied by ν. In particular h(t)∼M^-4/7 gives a stronger integrated weight than M^-2 on the historical D_v, and Z_v is integrable without M weight. If expected endpoint estimates were not available, this would only be a conditional transfer; they are explicitly in the archived reference derivations above. This applies to v, not the full actual D or the recent high-high forcing. Previous all-paid sectors not counted again, no extra B heat.

## 4. Proven regular-tail integrability; not a bridge through possible singular time

The independent NEMESIS exact regular-tail derivation is appended as a source record. A useful non-circular distinction: if a smooth original branch reaches a sufficiently small H¹ regime then the full equations guarantee a monotonically dissipative tail, no further advancing records, and integrability of the late signed recent-source. Global weak eventual regularity, however, cannot be used to connect a possibly singular initial smooth prefix to that tail. In particular W_B→0 only fixes the total integrated derivative, not a necessary negative sign for the recent source. This limitation survives even if later regularity is known.

No new signed generic HH compensation, proof of whole-lifecycle decay on the original smooth branch, or global regularity claim. The proof-bearing additions are the normalized history-kernel transfer, stronger integrated historical reference bound, and conditional late-tail full source integrability. Existing record normalizer and paid heat accounted exactly once.

---

Independent NEMESIS regular-tail source record SHA256:
faf68b34bba14a9603166a75c4c6c8a241dc45f76a57bac7f82f31b02930125f  morning-drnas/YOYO-DELAYED-REGULAR-TAIL.md

# Delayed feedback: exact regular-tail source budget and non-circularity

This note gives a genuine integrability statement for the late regular
tail of an unforced finite-energy R³ trajectory. It does NOT prove that
an initial smooth branch reaches that tail, or that a transient positive
recent source is retroactively cancelled. This is the exact limitation
of invoking eventual small-data decay in the delayed feedback problem.

## Eventual entry independently of pre-tail smoothness

For a Leray-Hopf solution, energy gives ∫₀∞ Z dt≤E0/(2ν).
Here E=||u||²₂/2, Z=||ω||²₂/2, d=||∇ω||²₂; the interpolation
d≥2 Z²/E0 and classical stretching P≤C_S Z^(3/4)d^(3/4)
give P/(νd)≤C_S (E0/2)^(1/4) Z^(1/4)/ν.
Choose z_s sufficiently small so this is ≤1/2 for Z≤z_s.
The energy budget supplies an a.e. strong restart time t_s
with Z(t_s)<z_s before any fixed bound slightly larger than
E0/(2ν z_s). At such a time the H¹ local strong solution
has Z′≤−νd/2 while below threshold, hence the threshold
is invariant; the usual H¹ continuation criterion gives a
global smooth forward tail. Weak-strong uniqueness identifies
it with the weak solution after this restart. If E0=0 the
solution is trivially zero.

This is eventual regularity of the weak trajectory; it does not
assert smoothness on [0,t_s]. If a maximal initial smooth
branch ends at T*<t_s, the envelope M=sup Z may diverge there,
and classical stock identities/record accounting across that
gap are not justified. Later regularity of the weak branch
cannot serve as a bound for every earlier smooth prefix.
If the initial branch already survives to t_s, the above
smallness barrier indeed yields global regularity, but assuming
that survival for arbitrary data would leave the original
obligation unresolved. In particular J_+=0 on the regular tail
because H=P−νd≤0; no statement about pre-tail J_+ follows.

## Strong tail derivative clock

Shrink z_s further, if needed, so ||u||₃≤C(E0 Z)^(1/4)
absorbs the finite set of constants below for integer
1≤j≤m, e.g. m=6. Take a smooth tail time t1>t_s at
which the chosen H^m norm is finite. For any multi-index
product of total derivative j, interpolate D^k u between
u∈L³ and D^j u∈L⁶. The exponents
1/p_k=1/3−k/(6j) satisfy 1/p_k+1/p_(j-k)=1/2.
Gagliardo-Nirenberg thus gives
||D^j(u⊗u)||₂≤C_j||u||₃||D^j u||₆
≤C_j||u||₃||D^(j+1)u||₂.
This includes the endpoint k=0,j terms. The energy of
D^j u, using divergence stress and the orthogonal Leray
projector, therefore satisfies
d/dt ||D^j u||₂² + ν||D^(j+1)u||₂²≤0
for the chosen smallness (absorb half the original dissipation).
Together with j=0 kinetic energy this proves

    sup_{t≥t1} ||u(t)||_{H^m}<∞,
    ∫_{t1}∞ ||∇u||_{H^m}² dt<∞.

For j=1..m, the derivative norm is nonincreasing and its
square has finite integral by the preceding energy order;
hence it tends to zero. This uses full smooth NS only on
the already established regular tail.

### Uniform smoothing from the H¹ entry, not initial high norms

The H¹ strong solution is continuous at t_s in H¹ and smooth
for positive elapsed times. Let E_j=||D^j u||₂²; the same
nonincreasing derivative energies E_j′+ν E_{j+1}≤0 hold for
j≥1 on (t_s,∞) up to chosen m. Integrating E_1 from t_s and
using monotonicity of E_2 for t>t_s gives
E_2(t_s+δ_s)≤E_1(t_s)/(ν δ_s). Inductively, integrate
E_(j−1) over the last half of the interval and use monotonicity
of E_j:
E_j(t_s+δ_s)≤2 E_(j−1)(t_s+δ_s/2)/(ν δ_s)
≤C_j (ν δ_s)^−(j−1) E_1(t_s).
Take t1=t_s+δ_s with fixed δ_s>0. All preceding tail H^m
sup and derivative integral bounds are now uniform in
E0,z_s,ν,δ_s,m, independent of any pre-entry maximum
enstrophy and without assuming H^m(t_s) finite.
The differentiated estimates are only integrated from a
positive elapsed time if their initial order is not present.

## Fixed-lag historical and recent derivative tail clock

Take the same mathematical affine low-linear-dissipative reference
with fixed physical lag h0, low cutoff, relative source masks, and
far affine forcing, as in the previously proved operator estimates
(YOYO-HH-SOURCE-WEDGES / YOYO-ANGULAR-NULL-RESPONSE).
The joint relative operators satisfy
||L v||_{dot H^(j-1)}≤(ν/2)||v||_{dot H^(j+1)}, j=0..5,
and the actual low transport field is uniformly smooth by the
tail H^m bound. Use the fixed-lag version, with endpoint t and
start s=t-h0≥t1, initial reference v(s)=u(s). No moving cutoff
time derivative is used.

For homogeneous energy orders j=1..5, leading low U·∇D^j v
cancels by div U=0. Its commutators involve derivatives of
v of orders 1..j times bounded low derivatives. For v·∇U,
the only term with undifferentiated v is controlled in L² by
||v||₆||D^(j+1)U||₃≤C||∇v||₂, and all other terms by
the same j≤5 derivative sum. Low coefficients have uniform
needed L∞ and L³ bounds (fixed smooth spectral cutoff,
uniform actual Sobolev norms). The Leray projection causes
no energy loss. Affine low nonlinear forcing and masked far
forcing are bounded in dot H^(j-1) by
C||u||_{H^m}||D^j u||₂: their divergence multiplier contributes
one derivative, |output|^j≤C(|p|^j+|q|^j), and the absolutely
bounded Fourier masks allow Young convolution using uniform
unweighted Fourier L¹ of the actual u. Thus this forcing
bound uses actual tail derivative norms, not ∫||u||₂²
(which need not be finite).

After retaining coercivity of at least half the diffusion
from the relative operator bound, Young on the affine force
uses another fixed fraction. Gronwall on a window of length h0
gives, with constants uniform in endpoint t,

 ∑_{j=1}^5 ||D^j v(t)||₂² ≤ C[
 ∑_{j=1}^5 ||D^j u(t-h0)||₂²
 +∫_{t-h0}^t ∑_{j=1}^5||D^j u(σ)||₂² dσ ].

All constants depend on ν, physical lag/cutoffs, chosen relative
operator constants, and the just-derived uniform tail H^m bound
from E0,z_s,ν,δ_s,m.
This inequality follows for the reference constructed by its
coercive Galerkin solution; no extra temporal regularity of
mask switches is assumed. Integrate over t≥t1+h0.
First term is a pure shift with integral equal to the tail
derivative integral. Second term contributes at most h0
times the same integral by Tonelli. Hence the endpoint
reference has finite integrated derivative norms of orders
1..5, despite its different frozen initial-value problem
at each endpoint.

For history b=P_low u+P_high v and recent c=u-b,
sharp L² Fourier projections do not increase homogeneous
integer-order norms. Thus ∫_{t1+h0}∞||∇c||H⁴² finite;
same for high-input projection c_H. Endpoint-specific
reference need not be differentiated in time here.

## Exact late source integrability

On the vector-stock clip use B=Sω, W_B=∫|B|³,
K_B=c0 M^-3/2 W_B^(1/3), and C_B=c0 M^-3/2 W_B^-2/3.
Restart the record normalizer M on the smooth tail, so
M≥Z(t1)>0 (if Z(t1)=0, tail is zero). If the original
smooth branch actually reached t1, its original finite M
can also be retained; because M≥Z0, the active coefficient
is then at most (2r0)^−1 δ^−2 Z0^−4 at q=1/2, using
c0³=Z0^(1/2)/(2r0). Thus it is independent of pre-entry M_max. No reset across a singularity is
claimed to be an identity for the earlier history.
On active clip K_B>δ>0, C_B≤c0³ δ^-2 M^-9/2,
hence bounded on this tail.

The remaining masked pressure Hessian built from recent
high inputs has
||Hp_mask(c_H,c_H)||∞≤C||∇c_H||_{H²}²:
Poisson Hess multiplier is bounded, and the Fourier-L1
absolute convolution of source derivatives is bounded by
the indicated Sobolev norms (H² gives Fourier-L1).
The remaining C_mask similarly satisfies
||C_mask(c_H,c_H)||₂≤C||∇²c_H||_{H¹}²
by bounded masks and the Fourier-absolute inverse
derivative fields in H¹⊂L⁴. These norms are integrable
on the tail by the reference derivative clock. The
actual weights |B|²r in L¹ and |B|B in L² are uniformly
bounded by tail H^m. Therefore the absolute integral of
each weighted pure recent pressure and viscous term in
K_B′ is finite on [t1+h0,∞), independent of the endpoint
T of this tail. No old reserve is spent for this conclusion.

This is a genuine late-life source budget with data dependencies:
ν,E0,z_s,δ_s,m,δ,r0, fixed lag/cutoffs and established small
relative-operator choices, plus original Z0>0 if retaining
the original smooth normalizer (or positive restart enstrophy
if analyzing a restarted weak tail). In particular for the
original smooth branch that has entered the tail, these late
absolute source integrals are uniform regardless of earlier
record count or pre-entry M_max.
It is not a uniform bound in initial energy alone, and not a
bound before t1 if the initial smooth branch fails.

## Why this is not delayed signed cancellation of the pulse

The tail derivative clock gives W_B→0 (||B||₃≤C||∇ω||₂²)
and K_B→0. For the unnormalized vector stock the exact
integrated identity on the regular tail is
∫(S_pressure+S_viscosity)dt = ∫D_B,full dt − W_B(tail_start),
with D_B,full≥0 the full convex vector heat; all terms are
absolutely integrable by the same smooth-tail estimates.
The right hand side is not necessarily negative. Thus even
known eventual decay of a globally regular solution only
forces decrease of the *total derivative*, potentially via
heat and normalization. It does not force the pure recent
signed source to become negative in precisely the amount
needed to compensate its earlier positive pulse. Other
source pieces also share the balance. No retroactive
cancellation of a pre-singular prefix has been established.
No DNS, independently specified pressure, or regularity
claim is made.
