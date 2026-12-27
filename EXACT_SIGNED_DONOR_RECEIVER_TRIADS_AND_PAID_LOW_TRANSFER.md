# Signed donor/receiver energy transfers, actual backflow and same-history phase overlap

Status PROVED exact whole-history signed triad ledger and genuine cumulative bounds on aggregate low donor nonlinear energy transfer (both directions), separated direct transfer, and low-mediated high-frequency advection coefficient. OPEN high-high oriented curvature source, moving donor storage term on general adaptive trajectories, gross transfer of uncontrolled donors, and original critical I_b. No new J_E/A or D3 allocation.

Raw U=||u||²,Z=||∇u||²=||ω||². All formulas for smooth finite-prefix unforced incompressible R³ NS; unitary Fourier convention, no artificial low wave number gap. Distinguish Leray projection ℙ from Fourier spectral cutoffs.

## 1. Complete signed triads and actual moving spectral ownership

Let χ_i(k,t) be real even Fourier multipliers with 0≤χ_i≤1 and finite partition Σ_iχ_i=1 (or justified convergent infinite partition). Set u_i=χ_i(D)u, all divergence-free. Define E_i=½<u,χ_i(D)u>, NOT ½||u_i||² in the smooth-overlap case, so ΣE_i=U/2 exactly. For pressure-free energy pairing (pressure is gradient and each u_i solenoidal), exact
 E_i'+ν<χ_i(D)u,Lu>=Σ_{j,m}T_{i←j}^{(m)}+M_i,
 T_{i←j}^{(m)}=−<u_i,(u_m·∇)u_j>,
 M_i=½<u,(∂tχ_i)(D)u>.
Here each ν dissipation term nonnegative, their sum νZ, and ΣM_i=0. For every fixed mediator m, integration by parts in divergence-free u_m gives T_{i←j}^{(m)}=−T_{j←i}^{(m)}, T_{i←i}^{(m)}=0. All transfers cancel in sum before any absolute estimate.

Fourier form retains actual phases/polarizations:
 T_{i←j}^{(m)}=−(2π)^(-3/2) Re∫_{k=p+q} overline(û_i(k))·[i(û_m(p)·q)û_j(q)] dpdq.
For real fields this has k0+p+q=0 with k0=−k. The antisymmetry is equivalent to p·û_m(p)=0 and swapping recipient/donor under conjugate pairing. Do not separately count both directions as fresh positive energy. The mediator is not an independent extra energy source.

For aggregate donor D and its entire complement receivers H, all mediator modes retained, exact
 ∫₀ᵗ T_{H←D} ds=E_D(0)−E_D(t)−ν∫₀ᵗ<χ_Du,Lu>ds+∫₀ᵗ M_D ds.
For fixed donor M_D=0, signed net export bounded above by E_D(0) and below by −U0/2−ν∫Z. No monotone donor assumption: back-transfer can refill it. The signed bound alone is NOT a bound on positive export variation (or sum of absolute transfers across distinct modes before cancellation). If receiver is only a subset of complement, intermediate-band transfers also appear in donor equation; cannot identify its cumulative export with entire donor energy difference.

## 2. Actual finite gross low donor transfer, including backflow

For low donor support |q|≤K_D (fixed or actual time-dependent), and any one aggregate receiver H with ||u_H||₂≤√U, use the already antisymmetric full mediator pairing before estimating:
 |T_{H←D}|=|<u_H,(u·∇)u_D>|≤||∇u_D||∞ ||u||₂ ||u_H||₂≤C K_D^(5/2) U.
Fourier Bernstein derivative 1 in 3D supplies K_D^(5/2). Thus both positive and negative variation of this actual aggregate transfer are bounded on finite time for fixed K_D. More generally if K_D(t)^(5/2)≤C(1+Z(t)/Z0), the full time integral is finite by U≤U0 and ∫Z≤U0/(2ν). This includes previously paid slowly adaptive near-Z^1/4 cutoff. No K monotonicity or episode independence. This is stronger than net bound for these donor sectors and accounts actual recycling. It is not a bound for sum of absolute values over arbitrarily many individual receivers/mediators before summing their phases.

When receiver support |k|≥K_H≥2K_D, exact triad closure k=p+q rules out mediator |p|<K_H−K_D. Thus the same aggregate transfer uses only the actual high mediator u_{≥K_H−K_D}. Consequently
 |T_{H←D}|≤C K_D^(5/2)√U Z/[K_H(K_H−K_D)]
           ≤C K_D^(5/2)√U0 Z/K_H².
For fixed donor, direct transfer into arbitrarily high receiver goes to zero at least as K_H^-2 in cumulative absolute value on every prefix, uniform up to finite maximal time. Both directions covered by antisymmetry. Adaptive separated thresholds with K_D^(5/2)/K_H² bounded also paid; reference frequency units included in constants. This is a true nonlocal triad energy suppression, not assuming all cascades local or monotone. Intermediate/high-high transfers remain.

Moving cutoff energy belongs to actual time change of ownership, not nonlinear donor export. For smooth radial χ_D(|k|/K), supported transition annulus comparable K,
 |M_D|≤C |K'/K| min(U,Z/K²),
from exact derivative χ̇_D=−χ_D'(|k|/K)|k|K'/K². Thus if its actual weighted variation finite, moving signed export upper E_D0+∫M_D^+ finite; not otherwise assumed. A record cutoff K(M)~M^a has this simple motion upper cost ∫ C M K'/K³ dt ≲∫ M^-2a dM, finite only a>1/2 by this estimate. Slowly adaptive K~M^1/4 does not inherit that motion bound. Oscillating K(Z) similarly requires actual weighted |Z'| variation. The nonlinear gross bounds above exclude motion and remain valid regardless of it; complete partition cancels all motion in total.

## 3. Distinct low MEDIATOR high-high curvature transport

For high u_H supported ≥2K_D and low divergence-free mediator u_D support ≤K_D, isolate its advective contribution to unweighted high homogeneous Sobolev energy with derivative exponent s≥0. Exact antisymmetry before estimate:
 <Λ^s u_H, Λ^s (u_D·∇u_H)>
 = (2π)^(-3/2)/2 Re∫_{k=p+q} (|k|^(2s)−|q|^(2s)) overline(û_H(k))·[i(û_D(p)·q)û_H(q)]dpdq.
(The sign reverses for nonlinear NS source −ℙ(u_D·∇u_H); pressure projection irrelevant to this solenoidal pairing.) Since |p|≤K_D and both |k|,|q|≥2K_D, their lengths comparable and mean-value bound | |k|^(2s)−|q|^(2s)|≤C_s |p| |q|^(2s−1). Contract actual Fourier pair by Cauchy after this antisymmetric difference:
 |pairing|≤C_s |||p| û_D(p)||₁ ||Λ^s u_H||₂²
 ≤C_s K_D^(5/2)√U ||Λ^s u_H||₂².
For s=3, ||Λ³u_H||₂²=||∇²ω_H||₂² by solenoidality. Thus this LOW-mediator transport is an integrable Gronwall-rate contribution to high curvature under the same slowly adaptive cutoff; it is not an unbounded high-frequency derivative loss by itself. This is a distinct interaction type from low donor/receiver, and should not be double counted as the same energy export. It does NOT control high-mediated strain/coupling, projection-motion terms, or the centered nonconstant W-weighted curvature: multiplication by W adds actual nonlocal commutator/weight-gradient terms. No independent bound for those follows from this unweighted Sobolev estimate.

## 4. Same-history signed Duhamel and why net/gross energy is not curvature

For actual moving receiver Q(t),
 Q(t)u(t)=e^(−νL(t−t0))Q(t0)u(t0)+∫t0^t e^(−νL(t−s))[Q(s)N(s)+Q'(s)u(s)]ds.
N=−ℙ(u·∇u). Denote inherited first term A_h and regenerated integral B_h. Any quadratic observable, e.g. curvature/centered weight, contains exact cross A_h:B_h. Moreover B_h itself squared is a double time integral with actual phase overlaps between all forcing times s,σ, not a sum of independent squares. For example H_Q=∇²curl Q u, at terminal t with W(t)=actual centered log density,
 ∫W(t)|H_Q(t)|²=∫W|H_inh|²+2∫W H_inh:H_reg+∫_{t0}^t∫_{t0}^t ∫W H_src(s;t):H_src(σ;t) dx ds dσ,
 H_src(s;t)=∇²curl e^(−νL(t−s))[Q(s)N(s)+Q'(s)u(s)].
All products signed and phases from same NS evolution; W(t) itself depends on that evolution. No assumed incoherence, renewal independence, mandatory growth of K, or discard of back-transfer.

Even the genuine finite low donor gross energy estimates above have no direct transfer to centered orientation curvature because curvature weights energy by |k|^6 and also density-normalized signed W. The direct separated-scale energy suppression K_H^-2 does not pay that factor. Orthogonal packet with actual J'~K for t~K^-2 and impulse ~1/K has tiny lower stores, exemplifying the gap. A family of such initial data does not justify summing 1/K_j across one fluid, since K_j may repeat, grow slowly, and the same modes/mediators may be inherited or regenerated with opposite phases. The original higher-curvature low/cross sector bound already pays its own chosen slow-band piece using existing log-Hessian fraction; the energy estimates here are a separate actual transfer statement, not an additional dissipation debit.

The still-open exact requirement is a cumulative bound on the signed high-high centered curvature source or its proved matching original critical I_b transfer, with all actual regenerated modal interactions and W/pressure responses across the same history. Bounded low donor export and low-mediated high advection do not establish it. GLOBAL REGULARITY — OPEN.

## Additional actual high Sobolev rate: low DONOR, high mediator

The low-mediator HH advection sector above is not the only triad type touching the low band. For high receiver R support |k|≥2K_D, low donor D support |q|≤K_D, exact k=p+q forces mediator M support |p|≥K_D and comparability |k|/|p|≤2. In the actual weighted receiver energy pairing at derivative exponent s≥0,
 |∫_{k=p+q}|k|^(2s) overline(û_R(k))·i(û_M(p)·q)û_D(q) dpdq|
 ≤C_s |||q|û_D(q)||₁ ||Λ^s u_R||₂ ||Λ^s u_M||₂
 ≤C_s K_D^(5/2)√U ||Λ^s u_{≥K_D}||₂²,
up to the fixed Fourier normalization. The first step splits |k|^(2s)=|k|^s |p|^s (|k|/|p|)^s, uses the exact support, then applies Cauchy in the comparable high pair for each low q before integrating actual low donor. The second uses low Fourier L¹ Bernstein and bounded receiver/mediator projections of the same high field. This is a true finite-coefficient rate under the slowly adaptive donor cutoff already described. For smooth cutoff supported ≤2K_D, use receiver ≥4K_D or other fixed enlarged separation; transition strip remains part of actual ledger.

Low+low→receiver strictly above 2K_D vanishes exactly by wavevector closure. Thus the well-separated high RECEIVER triads touching the low band consist of these actual low donor/high mediator rate terms and prior low mediator/high-high antisymmetric transport; neither introduces an independent forcing from low modes alone far beyond the low cutoff or an uncontrolled high-wave-number derivative loss in unweighted high Sobolev energy. The transition strip, moving cutoff terms and genuinely high-high-high nonlinear interactions remain. Nonconstant W=log-density centered weight couples modes and has its actual material derivative and pressure correlation; these unweighted rates do not automatically control it. No universal curvature damping or critical source closure is claimed.
