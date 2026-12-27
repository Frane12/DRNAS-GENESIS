# CORE — real local signed-alpha regeneration and scalar cumulative obstructions

27 Dec 2026. **DOKAZANO**: actual compact smooth solenoidal R³ fields and their local classical NS histories admit negative→positive signed-alpha regeneration while χ>1; exact scalar histories obeying energy and alpha identities, and instantaneous scalar Bessel inequality, can exhibit infinitely many regenerations and unbounded I with either positive terminal U or U→0. **OTVORENO**: such infinite regeneration along one actual full NS history. No extra J_E/A, no new ¾D₃ debit. Global regularity is not asserted.

## 1. Exact signed law and masks

Let U=||u||₂²,Z=||∇u||₂²,Y=Z'/2=P−νA,c=Z/U,χ= UY/(νZ²), α=ZY'/(2Y²) on Y>0. Then on χ>0,

    χ' = 2ν c χ[(α−2)χ−1],
    (log Z)' = 2ν c χ,
    (log U)' = −2ν c.

Thus χ>1 implies Y>0 and the expression is nonsingular; I(t)=∫₀ᵗ1_{χ>1}(α−2)(log Z)'ds satisfies the exact chain rule

    I(t)=log max(1,χ(t))−log max(1,χ(0)) + 2ν∫₀ᵗ1_{χ>1}c ds.

This holds on all smooth nonzero finite prefixes: log max(1,x) is globally Lipschitz and differentiable away from x=1; derivative of an absolutely continuous χ is zero a.e. on each level set χ=1. No boundary or event-count term appears. An upper bound for I is therefore strong; however its actual integrand need not be nonnegative and I itself need not be monotone.

## 2. True full R³ local negative-to-positive α−2 regeneration with χ>1

Use exact pressure-bearing periodic seeds and the finite-jet compact localization and separated-packet argument from CORE_EFFECTIVE_ALPHA_POSITIVE_Y_REACTIVATION.md (commit 8c0a997, complete full Leray jets). The only new threshold is 2 instead of 3/2. Define F₂=ZY'−4Y², so α−2=F₂/(2Y²) and

    F₂'=ZY''−6YY'.

Seed A is the Euler shear snapshot A=(sin y,0,sin(x−3 sin y)), used only as initial data for viscous NS. At ν=0 its normalized moments are U=1,Z=13/4,Y=3/4,Y'=1/4. Hence F₂=−23/16<0. For sufficiently small fixed positive ν, the actual viscous instantaneous jets still have Y>0,F₂<0 and χ=UY/(νZ²)>1 (χ→∞ as ν↓0). Seed B is the actual full 3D pressure-bearing field (3 sin z,sin x,sin y+sin x cos y−cos 2x sin y). The exact full Leray recurrence archived there has Z=29/4,Y=1/8,Y'=111/16,Y''=3/4 at ν=0; choose the same small positive ν so Y',Y''>0. No repeated Euler trajectories assumed. 

For completeness the localization used for strict signs is as follows. Approximate the analytic periodic A in sufficiently high Sobolev norm by mean-zero solenoidal trigonometric polynomials; B is already finite Fourier. For each polynomial v, take a periodic vector potential V and a real smooth compact envelope f with core and arbitrarily small relative transition. Set u_L=curl(f(x/L)V(x))=f v+O(L⁻¹) in normalized high Sobolev norms. Each finite NS jet involves only derivative/Leray bilinear convolutions. On Fourier packets centered at nonzero frequencies the multipliers converge to the periodic ones; at zero interaction output the divergence factor vanishes, and smooth packet tails give dominated convergence. Thus local contractions of degrees 2–5 normalized by L³ converge to periodic values with factors ∫f^d; these factors can approach the common core volume as the relative transition tends to zero. F₂ and χ are homogeneous in the common volume in the required ratio/sign, and all strict inequalities persist. Select fixed compact smooth real solenoidal A,B with these strict properties. This is exactly the same localization argument and assumptions as in the previous archived CORE witness; the pressure is full Leray pressure.

For each large finite N superpose N distant translates of A and one spatially rescaled B_λ=λB(λ(x−x₀)), fixed viscosity, λ=(Ns)^(1/5), where s varies over a compact positive interval. At initial time and for finite jets, contractions approach sums as the mutual separation→∞; cross products of distinct translated profiles or jets tend to zero in high Sobolev norm by compact approximation and continuity of Leray convolution. This is uniform in s on the compact interval. Choose sufficiently large finite separation after N. The full NS jets U₁,U₂,U₃ are used with no projection removed. The fixed-ν scaling gives U_Bλ=U_B/λ,Z_Bλ=λZ_B,Y_Bλ=λ³Y_B,Y'_Bλ=λ⁵Y'_B,Y''_Bλ=λ⁷Y''_B. Let N grow only as part of this existence construction. Then

    U/N→U_A, Z/N→Z_A, Y/N→Y_A, χ→χ_A>1,
    Y'/N→Y'_A+sY'_B,
    F₂/N²→F₂_A+s Z_A Y'_B,
    F₂'/N² = Z_A s λ² Y''_B+O(1)+o(λ²)>0.

The errors are made small uniformly by the separation choice. More explicitly the F₂' leading term is Z_A·sλ²Y''_B; terms from Z_Bλ/N=O(N⁻⁴/⁵) multiply O(λ²) and vanish. Choosing s across s₀=−F₂_A/(Z_A Y'_B)>0, intermediate value gives an exact true compact solenoidal field at F₂=0 with F₂'>0 and χ>1. Full pressure is nontrivial because the B packet has nonzero Poisson source and is disjoint from the A packets at initial time; its scaling does not remove that source. Smooth local existence and continuous dependence in sufficiently high Sobolev norms allow a nearby field with F₂(0)<0 arbitrarily small, with F₂'>positive constant and χ>1 on a common short interval. Thus an actual single unchanged fluid has an upcrossing of F₂ from negative to positive, entirely inside χ>1, with Y>0. Equivalently I' changes from negative to positive. No denominator crosses zero; no prescribed sign after this interval. This refutes a universal instantaneous nonincrease of the signed alpha source even inside the product-growing sector. It does NOT exhibit infinitely many regenerations or prove divergence of I for a single physical fluid.

## 3. Exact scalar energy histories: arbitrary regeneration without terminal U→0

Use a positive energy clock r=log(U₀/U). Choose a smooth nonnegative function χ(r) on 0≤r<1; q(r)=∫₀ʳχ(s)ds, and define

    U(r)=U₀e^(−r), Z(r)=Z₀e^q,
    t(r)=∫₀ʳ U(s)/(2νZ(s))ds.

Because t_r>0 on each finite prefix, t is a smooth change of variable there. All scalar identities U'=-2νZ, Y=Z'/2, χ=UY/(νZ²) are exact. Where χ>0, the resulting α computed from ZY'/(2Y²) satisfies

    α−2=χ_r/χ² + 1/χ,
    I(t(r))=log max(1,χ(r))−log max(1,χ(0))+∫₀ʳ1_{χ>1}ds.

For an explicit sequence choose a fixed nonnegative smooth bump b compactly supported in (0,1), max b=1, integral B_b>0. For each n≥1 set r_n=1−2⁻ⁿ and w_n=2⁻ⁿ⁻²; the intervals (r_n,r_n+w_n) are disjoint and accumulate only at 1. Set χ(r)=Σ_n 2^(2n)b((r−r_n)/w_n), locally finite. Then χ(0)=0, every bump rises above 1 and returns to 0; each contributes to q precisely 2^(n−2)B_b. Hence q(r)→∞, Z→∞ and U→U₀/e>0 as r↑1. The terminal t*=lim t(r) is finite since t_r≤U₀/(2νZ₀). The original total dissipation is finite, ∫Zdt=(U₀−U(t*))/(2ν). Actual scalar positive variation of log(UZ) is ∫(χ−1)_+dr=∞, and I is unbounded (at each peak ≥2n log2). Yet in every inter-bump gap I=∫₀ʳ1_{χ>1}ds≤1, so I does NOT tend to +∞. The correct general necessary assertion under singularity is limsup I=∞ (unless further hypotheses justify a limit). 

On each bump, α−2<0 somewhere during descent inside χ>1: if χ_r≥−χ throughout the descent from maximum to level 1, integration of (logχ)_r≥−1 would require a descending interval of length at least log(2^(2n)), whereas the available length is ≤w_n. On ascending portions χ_r>0, α−2>0. Thus there are infinitely many signs and reentrances, without violating either exact scalar law. It is not a dynamically realizable NS trajectory, since no velocity or pressure has been constructed.

## 4. Scalar histories with U→0, bounded χ and divergent cumulative cost

On 0≤r<∞ choose χ(r)=2+2cos r≥0, q(r)=2r+2sin r. Use same U,Z,t. Then t*<∞ (t_r proportional to e^(−3r−2sin r)), U→0,Z→∞, UZ=U₀Z₀e^(r+2sin r)→∞. Infinitely many χ>1 episodes alternate with χ<1. The energy identity remains exactly satisfied and total ∫Zdt=U₀/(2ν). This time χ≤4 uniformly but ∫₀^∞1_{χ>1}dr=∞ (per period length 4π/3), and hence I→∞. α−2 has both signs on χ>1: at r=2πn, χ_r=0, α−2=1/4>0; just below r=2πn+2π/3, χ>1 and χ_r+χ<0 (at the endpoint 1−√3<0). Thus neither bounded χ, local periods of negative α−2 nor repeated reversals alone gives the required cumulative estimate. No actual NS extinction is claimed.

## 5. Optional scalar compatibility with the actual Bessel gate

These histories can obey also the original instantaneous Bessel inequality in scalar variables; this does not make them Fourier-realizable. Set B=UZ, m=A/Z, K_inst=m/c, δ=1−1/K_inst. Choose K_inst=3(χ+1)≥3, A=mZ and P=νA+Y. Then K_inst≥1 is precisely quadratic Gram compatibility, δ≥2/3, P/Z=νc(K_inst+χ), and the previous Bessel cap B_d=C_B √Z m^(3/4)√δ satisfies

    B_d/(ν c) = (C_B/ν) B^(1/4) K_inst^(3/4)√δ
                 ≥ (C_B/ν)3^(3/4)√(2/3) B^(1/4)(χ+1)^(3/4),
    (P/Z)/(νc)=K_inst+χ≤4(χ+1).

It suffices that (χ+1)/B ≤ [(C_B/ν)3^(3/4)√(2/3)/4]^4. For model 3, q before the nth bump is B_b Σ_{j<n}2^(j−2), growing exponentially in n, whereas χ peaks grow only as 2^(2n); U≥U₀/e. The ratio (χ+1)/(B/(U₀Z₀)) is bounded on the entire scalar history. For model 4, χ≤4 and B/(U₀Z₀)=e^(r+2sin r)≥e^(−2), so again bounded. Choose the fixed initial product U₀Z₀ sufficiently large, thereafter unchanged initial data parameters, and the scalar inequality holds throughout. No independent physical field is selected at each time. This does not certify the existence of actual compatible moments, Fourier amplitudes, rank-one Reynolds tensor, full NS pressure, or moment evolution beyond the encoded identities. In particular it cannot be used as a singular counterexample.

## 6. Verdict

True compact R³ local adverse regeneration and scalar cumulative obstructions are rigorously distinguished. The exact clipped-log alpha identity is a valid order-independent sufficient regularity criterion if its cumulative upper bound is proved. The scalar identities, with or without the pointwise Bessel cap, do not imply that bound. The required missing implication is full time-compatible evolution of an actual solenoidal u(t), including the coupled pressure, deformation and viscosity in Y'. Neither a new hypothesis nor a finite witness is a proof of universal failure or universal regularity.

**GLOBAL REGULARITY — OPEN.**