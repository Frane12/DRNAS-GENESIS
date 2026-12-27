# Independent audit of compact R³ Fisher cusp with full signed compensation

Audited CORE commit a362e868b09d0516cae4dd05f10358a8c5b60fe0 (research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/CORE_FISHER_CUSP_FULL_SIGNED_COMPENSATION_R3.md). Status: the explicit ordered construction and local signs check, conditional only on the already constructed nonzero compact P_v>0 packet and explicitly smooth flat correction profiles cited there. No global or fixed-datum recurrence theorem. Separate exact zero-set divergence note e84311bcd960efae4e3f3b4143260174a8bf4f84 is not needed for this existence proof.

## 1. Ordered parameters and actual growing three-dimensional solution

For fixed small δ>0 choose η=δ³, wδ=x^(3/2) on [2δ,1] with δ-scale flat onset and flat fixed end. Two disjoint signed correction bumps enforce zero zeroth/first moments so fδ''=wδ gives compact fδ. The moments of the original cusp are bounded, so correction amplitudes bounded uniformly; flat disjoint zeros preserve their w'^4/w² integrability (no sign crossing inside a bump). Z_s and A_s uniformly bounded, Z_s bounded below.

Take ψ=fδ(x)φ(y/L,z/L), u_L=(ψ_y,−ψ_x,0). Compact smooth solenoidal. In scaled transverse coordinates physical y,z derivatives have factors L^-1. Actual ω includes dominant z-component −wδφ up to sign, plus corrections: ω_x=fδ'φ_z/L, ω_y=fδφ_yz/L², ω_z=−wδφ−fδφ_yy/L². Squared leading density R_s=wδ²φ². Only leading A_mat,21=−wδφ, so leading q=0 and shear stretching P/L²→0. Introduce separated v_B=B v_0((x−x_B)/B), B³=K L². Its gradient and vorticity are scale invariant, Z_B=B³Z_v,P_B=B³P_v,A_B=B A_v,U_B=B⁵U_v. Choose fixed K with KP_v>ν supδ A_s. Then
 Z/L²→Z_s+K Z_v=:Z_*,
 Y/L²→KP_v−νA_s>0,
 k=Y/Z bounded positive, and χ=UY/(ν Z²)∼const L^(4/3)→∞.
Thus actual full initial data can have Z′>0 and χ>1. Positive growth is not attributed to the shear itself. For each finite datum ε=η/Z(0)>0 held fixed for all derivatives. This is critical: fixed normalized ε independent of L would remove the intended logarithmic cusp scaling. CORE uses the correct choice.

The parameter order is fixed δ,η then L,B and separation as large as required, followed by selecting sufficiently small δ based on the limiting asymptotic. This establishes some finite choices, not a simultaneous limit at fixed L or uniform future estimates. Different data across choices are not an infinite history of one fluid.

## 2. Fisher ratio and actual shear local time derivative

At limiting R_s=x³φ² on cubic band, t=R_s/(R_s+η), v_x=3t/x, t'=3t(1−t)/x, v_xx=3t(2−3t)/x². Hence the exact unnormalized densities
 N_density=81φ²t³/x,
 D_density=φ²(36t−108t²+81t³)/x.
The errors replacing t by1 integrate against 1/x with bound C(1+|logφ|) for each φ>0, because ∫(1−t)dx/x is a logarithm of endpoint ratios. Multiplied by φ² this is integrable. Hence log coefficients 81∫φ² versus 9∫φ². Rounded δ transition O(1), fixed flat corrections O(1). The remote N,D scale B^-1 at fixed η and disappear against L². Common 1/Z in normalized Fisher N,D cancels in ratio. Therefore ordered ratio→9, giving strict >8 at finite choices.

Independent check of CORE actual planar heat derivative at η=0 on positive local cusp: w=x^(3/2), r=w²=x³, r_t=2νw w''=(3/2)ν x, v=logr, v_t=(3/2)ν/x². Thus n_t=−405ν/(2x³), d_t=−81ν/(2x³), (n/d)'=18ν/x². Both densities decrease and relative ratio increases at that point. This does not imply the integrated ratio derivative sign; actual initial rounded interface and regularization matter. CORE correctly keeps η'=εZ' in finite-ε temporal diagnostics.

## 3. Pressure and all mixed terms at fixed δ,η

For compact shear exact tr(A_mat²)=2L^-2[(fδ')² φ_y²−fδ fδ'' φ φ_yy], support volume O(L²). Thus ||tr(A²)||₂=Oδ(L^-1), ||H_p||₂≤C||tr(A²)||₂ by Fourier multipliers. With ||ω²||₂=Oδ(L), bounded centered log weight at fixed η, and Z=O(L²), actual weighted shear pressure pairing vanishes. No uniformity δ↘0 needed because L chosen afterward. In leading mixed F, the only nonzero component from x differentiation of u and ω is row y,column z, so row divergence is transverse and subleading. ∇ω A_mat leading vanishes (∇ω row z,column x; A row y,column x), q and ∇q have zero leading. Fisher strain term vanishes since gradient v is x-only and S_xx=0. Thus shear leading 𝒯=2ν²(wδ'')²φ²/Z, exactly.

The remote self pressure scales p_B=B² p_v, Hessian scale 1, bounded on support of smooth compact seed. Remote all viscosity gradients carry B^-1 derivatives and vanish in normalized initial derivative at fixed η after L→∞. Remote inviscid 𝒯 numerator |q_v|²−ω_v·H_pvω_v is bounded by C|ω_v|². Likewise remote net g numerator bounded by C|ω_v|². Thus centered log integral and g² denominator uniformly O(1) as η→0 after that ordered limit, even with simple remote vorticity zeros. This does NOT assume gradient-fourth-moment integrability across those zeros.

Supports disjoint, hence tr(A_total²) is exactly the sum of two source functions and pressure the sum of self pressures. For each finite choice their cross Hessian fields on the other support are bounded in magnitude by C ||trace source||₁/dist³ using actual decaying Poisson kernel. Choose finite separation sufficiently large after each finite L,B to preserve strict signs. No pressure-free full 3D approximation. Other pointwise terms at original initial time are exactly additive over disjoint supports.

## 4. Centered viscous compensation, signs and leading order

CORE uses b=v+1; this differs from log(1+ρ/ε) by additive constant 1+log ε, irrelevant to b−B and C since ∫ρ=1 and ∫g=0. At ε=η/Z, exact centered b−B=log(R+η)−μ with R=|ω|² and μ=Z^-1∫R log(R+η). After scaled limits μ_* bounded uniformly δ (amplitudes and scaled support measures bounded; x log x integrable). Both shear and remote contributions to C bounded, hence mean drift −4kC=O(1). For shear near cusp, w'^2~x, so its log-weighted integral bounded (on transition O(δ²|logδ|)); flat remote corrections bounded too.

On shear cubic band w''=(3/4)x^-1/2, centered viscous T exactly
 (9ν²/(8 Z_*))∫φ² ∫_{2δ}^1 [3log x+log(φ²+η/x³)−μ_*] dx/x.
The second and third terms O(log δ^-1); first term gives −(27ν²/(16 Z_*))(∫φ²) log²(δ^-1)+O(log δ^-1). Rounded onset w''² integral O(1) and bounded log weight O(log δ^-1), fixed correction/end O(log). Positive g² shear term is only O(log) via w'^4φ⁴/(w²φ²+η)≤φ² w'^4/w² and actual flat scalar zero structure. Neither arbitrary simple-zero gradients in finite-L 3D nor their limit are silently assumed integrable: first take all finite-L errors small at fixed η. Negative Hess term retained; its scalar limiting magnitude O(log). Thus actual limiting full J′ has strictly negative log² leading order and smaller O(log) remainder, coefficient bounded away from zero. Choose finite small δ then finite large L,B,separation to keep strict J′<0 and ratio>8 alongside positive global enstrophy growth.

Smooth compact data give local smooth R³ NS solutions, and finite regularizer ε>0 ensures these observables and derivatives continuous on sufficiently regular prefix. Thus strict signs persist for some data-dependent short interval. They do not predict later reversal, uniform time, universal sign, or same-fluid arbitrarily many repetitions. The separate periodic heat numerical series has ratio below 8 at its moderate parameters; it illustrates relative change and full signed J′, not evidence for the strict >8 compact construction. That distinction is explicit and correct.

Plain physical summary: near the very sharp vorticity interface, the isolated quartic/Hessian mismatch grows only logarithmically. The actual higher viscous term acts where the local density is much BELOW the density-weighted mean; its centered transfer is negative and grows as log squared, larger. The separated real stretching region can keep TOTAL enstrophy increasing throughout this short interval. This explains physical coexistence without declaring either local coefficient dominance or universal self-braking. The pressure and nonlinear terms for subsequent arbitrary regeneration are still open. No new J_E/A, no D3 allocation.
