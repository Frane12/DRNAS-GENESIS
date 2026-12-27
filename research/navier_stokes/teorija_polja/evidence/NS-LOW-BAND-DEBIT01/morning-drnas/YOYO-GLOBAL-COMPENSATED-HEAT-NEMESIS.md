# NEMESIS: globally positive complete compensated heat and normalized stock derivative

There exist smooth compact solenoidal R³ initial fields at genuine forward advancing enstrophy records H=Z'>0 where the complete compensated heat, full cubic derivative W_c', and normalized K*' are all positive. Here c=(α+ξ·T_hξ/ν)_+, W_c=∫r²c³, K*=(W_c/2)^(1/3)M^-4/3, T_h=fixed high-output ∇²(-Δ)^-1p, and r,ξ,α and M have their usual meanings. This rejects automatic sign assumptions, not a per-data cumulative bound.

## Actual pressure source and shear gap
Take a 2.5D periodic cell, x-period 2π, y-period L large, independent z:
u_h=(f'(y)cos x,f(y)sin x). The actual pressure Poisson source is
q=(f'^2+ff'')+(ff''−f'^2)cos2x.
The vertical velocity w(x,y) does not enter q. T_h,11=g(y)cos2x with
g=−4(−∂y²+4)^−2(ff''−f'^2); all components with index3 vanish.
Use smooth high-pass multiplier zero near 0 and identity for |k|≥1.
This preserves all nonzero x harmonics. Define f=e^(-y) F_s, F_s nonzero compact smooth on the real y line before periodization. Green kernel e^(-2|y|)(1+2|y|)/32 implies beyond support g=(a+by)e^-2y, b>0 because
Q=∫e^(2y)(ff''−f'^2) = −2∫(F_s')²<0.
Integrate derivative of f² twice and use ∫e^(2y)(f'+f)²=∫e^(2y)(f'^2−f²). Thus g>0 far right, ℓ=g'/g→-2, ℓ'→0. Choose broad F_s to make ||F_s''||₂²/||F_s'||₂² arbitrarily small.

Place vertical shear w=w_g(y) in far gap. Set signed d=w_g', ω=(d,0,0), α=0, c=(g cos2x)_+/ν. In source ω vertical, c=0. The complete heat (not just positive remainder of square) is
Qheat=∫[-2ν c³|∇ω|²−12νr c² ∇r·∇c−6νr²c|∇c|²].
Integrating x, with positive common factor C_ν and k=2, gives
Qheat=−2νC_ν∫[g³(d')²+6g²g'dd'+3g(g'^2+(k²/2)g²)d²]dy,
W_c=C_ν∫g³d²dy.
Angular integrals ratio ∫cos_+ sin²/∫cos_+³=1/2.
Substitute d=g^-3/2 h, integrate cross term:
-Qheat/(2νC_ν)=∫[h'^2+(-15ℓ²/4+3k²/2−3ℓ'/2)h²]dy.
Coefficient→-9. Choose two wide disjoint smooth bumps h_j far in gap each with arbitrarily small derivative Rayleigh quotient; opposite signs and relative coefficient so ∫d=0. Both heat contributions positive, Qheat/W_c arbitrarily close to 18ν from below. Integrate d to obtain w_g compact up to its constant. Fix the profiles, then periodize y at sufficiently large L; exponentially decaying Green images give uniform convergence of g and first two derivatives on fixed gap, preserving strict margins.

## Actual material source and full gap W_c'
In the gap horizontal u=0, α=0, Sξ=0, and vorticity has only viscous derivative. Actual α_t=−p_11, ΔT_h,11=−p_11. Thus b_t−νΔb=T_h,11,t/ν there and W_c'=Qheat+3∫r²c² T_h,11,t/ν.
For a direct cross-check, the r-diffusion part after substituting d=g^-3/2 h is 2ν C_ν∫[-h'^2+(9/4)ℓ²h²]; the α_t=ΔT_h,11 part contributes 3ν C_ν∫(g''/g−4)h². Their sum is precisely Qheat above, because g''/g=ℓ'+ℓ². Thus the material pressure source 3 C_ν∫(g_t/g)h² is additional, not a second counting of the α_t term.
The actual inviscid horizontal derivative has x harmonics 0,±2; original u_h has ±1. The inviscid horizontal stress derivative has only odd x harmonics, its T_h image likewise, so its pairing with π-periodic r²c² vanishes exactly. This is unaffected by any vertical scalar (2.5D invariance).
Viscous f_t=ν(f''−f), hence F_s,t=ν(F_s''−2F_s'). Since b∝−Q=2||F_s'||², b_t/b=−2ν||F_s''||²/||F_s'||², arbitrarily close to zero by broad F_s. g_t/g approaches b_t/b in far gap. Periodic Green images preserve this. The remaining signed material contribution is bounded in absolute value by 3 sup|g_t/g| W_c, arbitrarily smaller than positive Qheat/W_c. Hence actual full gap W_c'/W_c has uniform positive margin.

## Genuine positive H and small normalization cost
Add ε w_p(x,y) supported strictly inside a source subregion with |ω_z|≥c0>0 and nonzero horizontal strain; such region exists for nontrivial suitably chosen f (f−f'' gives ω_z; if f'=f''+f=0 on an interval, f=0 there). Choose smooth carrier with gradient pointing along negative strain eigenvector, sufficiently high frequency: Ppert=−∫∇w_p·S_h∇w_p>0 by dominant carrier term. Cross terms ω_z cancel identically; shear gap disjoint. Total P=ε² Ppert. Actual pressure unchanged. Subtract vertical mean for zero-mean periodic velocity without changing any calculations.
Scale entire velocity by amplitude A. H=A³ε²Ppert−νA²D_ε. In the gap c scales exactly A², positive Qheat and signed full W_c' scale A^8 (odd inviscid pairing still zero). Inside perturbation support ξ_h=O(ε), α=O(Aε²), T_hξ·ξ=O(A²ε²), all spatial derivatives correspondingly; ξ_h,t=O((A+ν)ε), as vertical scalar evolves by horizontal advection/heat. Hence α_t=O((A²+ν A)ε²), projected T_t and direction derivative O((A³+νA²)ε²), because T has no index3 and vertical cross strain is O(Aε). Source W_c' bound C ε⁶∑_{j=5}^9 A^j, complete heat bound without highest j; unperturbed source c=0. Source W_c=O(ε⁶(A⁵+A⁸)). Choose A proportional to ε^-2 with factor just above actual growth threshold. Dividing by A^8, source rate error→0. Gap ratio W_c'/W_c remains positive.

## Compact full-space localization including pressure time derivative
Take zero-mean periodic vector potential V=curl(-Δ)^-1u, slow nonnegative compact smooth envelope η, and u_R=A curl(η(x/R)V). Uniform derivatives and Fourier L¹ error vs Aη_R u are O_A(R^-1), via rapidly summable periodic coefficients and rescaled smooth envelopes. Actual pressure gradient stress multiplier is degree one, vanishes at zero; nonzero harmonic localization converges by dominated convergence at k=m+q/R against rapidly decaying envelope Fourier transforms, also after spatial derivatives. Mean mode has O(R^-1) contribution. Thus actual u_t≈νAη_R Δu0+A²η_R²N0 (N0 true periodic inviscid momentum derivative) in Fourier L¹ and needed uniform derivatives. T_h and T_h,t use bounded fixed high-pass stress multiplier on u⊗u and u_t⊗u+u⊗u_t; low mean removed, same dominated convergence gives T_h≈A²η_R²T_h,0 and T_h,t≈νA²η_R²T_visc+A³η_R³T_inv. No independently prescribed pressure.
For direct W_c' density f(ω,J)=|ω|²[(ω·Jω)/|ω|²]_+³, J=S+T_h/ν, extend by zero at ω=0. It is C¹ at zero, with derivative in ω O(|ω|) and J O(|ω|²) on bounded J, so direct chain f_ω·ω_t+f_J:J_t continuous and bounded. Complete heat density bounded by C(|∇ω|²+|ω|²), continuous away from ω=0; ∇ω=0 a.e. on zero set, hence cutoff of small |ω| then dominated convergence suffices. Similarly small η. Periodic averaging gives R^-3 limits as integral of periodic counterparts with local amplitude Aη(X). Gap positive rates exactly A^8∫η⁸; source errors Cε⁶∑A^j∫η^j. Write Ij=∫η^j; lower-case ppert,z_ε,d_ε are cell averages. Choose
A=(ν d_ε I2)/(ε² ppert I3)·(1+δ)
with δ>0 small fixed, then ε small, then R large. Thus H>0 and H/Z→δνd_ε/z_ε. Meanwhile W_c'/W_c has a fixed strictly positive limiting gap margin. For sufficiently small δ, K*'/K*=W_c'/(3W_c)−(4/3)H/Z>0, and all strict margins persist at large finite R. At t=0 H>0 implies actual forward enstrophy records for a short interval by smooth local NS existence. The high-pass cutoff is physically fixed (no differentiated moving cutoff).

## Scope
All fields and their initial rates come from actual smooth solenoidal velocity and its Poisson pressure/time derivative. This rules out universal instantaneous negative sign for the complete corrected heat, full cubic derivative, or normalized corrected stock on advancing records. It does not show failure of a quantitative bound with full-initial-data constants, repeated growth along a single flow, or singularity. No DNS, negative time, or finite SAT extrapolation.
