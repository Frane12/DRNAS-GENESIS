# Unconditional relative adaptive variation and actual smooth scalar receiver boundary
A physical energy-paid moving-cutoff control; no assumed χ crossing, monotonicity of d or recovery. It controls the new receiver boundary even through arbitrary changes of direction. It does NOT bound the full scalar stock endpoint or transport/pressure middle.

## 1. Exact d transport and unconditional critical weighted variation
Under full smooth unforced NS in R³, use E,Z,A=A2=||Δu||₂², A3=||∇Δu||₂², M=running max Z, Q=M/Z0, a=A/M² and d²=(Z+a)/(ZA)=1/A+1/(ZM²). Fixed reference units throughout. On nonzero smooth trajectory Z,A>0; zero field trivial. If reaching zero on a smooth interval, energy identity gives zero subsequently; clipped quantities below extend by their limits. Define σ=−d'/d where derivative exists. Exact differentiation (M locally AC, derivatives a.e.) yields
σ=(1/2)[a/(Z+a)(Z'/Z+2 M'/M)+ Z/(Z+a) A'/A].
No division by σ. Where d is twice differentiable and σ≠0, χ_rel=(d''/d)/σ²=1−σ'/σ², but no use of its sign or value in proof.

Full enstrophy inequality gives (Z'/Z)_+≤Cν Z²; on records M'/M≤Cν Z², elsewhere M'=0. Full A²-gradient energy evolution at level A=||Δu||₂² is exact A'+2ν A3=N_A. Expanding Δ(u·∇u), the transport u·∇Δu pairs to zero. Remaining two terms are (Δu·∇)u and 2Σ_i(∂_i u·∇)∂_i u, each paired with Δu. Thus |N_A|≤C||∇u||∞ A, and also |N_A|≤C||∇u||₂||∇²u||₄². Parseval and Sobolev/Agmon applied to ∇u (Fourier split with first and second derivatives) give ||∇u||∞≤C A^(1/4) A3^(1/4); interpolation gives ||∇²u||₄²≤C A^(1/4) A3^(3/4). Consequently the two Young optimizations against νA3 separately imply
(A'/A)_+≤Cν min(A^(2/3),Z²)
(with constants allowed to depend on ν). This is an upper differential estimate from the genuine A3 dissipative term in the A evolution, not a second subtraction of physical D3 or an extra spare budget. No assumed finite A3 integral.

Now multiply σ_+ by d^(2/3). The Z,M contribution is bounded by
Cν d^(2/3) a/(Z+a) Z² = Cν d^(-4/3) Z/M²
≤ Cν (ZM²)^(2/3) Z/M² = Cν Z^(5/3) M^(-2/3) ≤ Cν Z,
using d²≥1/(ZM²), Z≤M. The A contribution is bounded by
Cν d^(2/3) Z/(Z+a) min(A^(2/3),Z²)
= Cν (Z/(Z+a))^(2/3) min(A^(1/3),Z² A^(-1/3))
≤ Cν Z.
Thus **(σ d^(2/3))_+≤Cν Z** globally on a nonzero smooth prefix. No χ assumption.

Use bounded locally AC functions f1(d)=min(d^(2/3),1), f2(d)=min(1,d^(-1/4)). The negative variation of f1 is ≤(2/3)∫σ_+ d^(2/3)≤Cν∫Z; its full variation is bounded by twice that plus 1. The positive variation of f2 uses (1/4)σ_+ d^(-1/4) at d>1, also ≤Cν∫Z; its full variation similarly bounded. Consequently
∫ |σ|[1_{d≤1} d^(2/3)+1_{d>1} d^(-1/4)] dt≤Cν(1+E0/ν).
At threshold equality any persistent plateau has d'=0 a.e. Fixed reference threshold may be any positive constant with corresponding constants. The d^(4/3) variation on d≤D follows immediately as a weaker clipped version. No unweighted total variation of log d is asserted.

## 2. Actual smooth adaptive scalar receiver cutoff derivative
The previously defined unified receiving threshold is K(t)=max(Λ_j,K_*s_j^-δ/d_eff), d_eff=max(d,Q^-3/2), fixed Λ_j (original low receiver threshold, now critical half-power), fixed constants and same adaptive geometry. For a smooth exact receiver split use a fixed real even radial profile ψ_rec(k/K), equal one on |k|≤K and zero on |k|≥2K, with bounded scaled derivative; its complementary receiver has the opposite derivative. The cutoff may be multiplied by original bounded receiving masks without changing the present derivative estimate (derivatives of other masks are NOT credited here). The derivative with respect to K is supported |k| comparable K and bounded by C|K'/K|. For original bounded scalar increment multiplier M_j (or scalar constant receiver as a component), call the derivative part dot T_j^(K). Since the scalar multiplier is real even, restrict both h and u to the actual derivative annulus in the pairing. Two estimates by Parseval high tails:
|⟨h,dot T_j^(K)u⟩|≤C |K'/K| min(K^-2 G0 Z, K^-3 Z^(3/4) A^(3/4)).
First uses ||∇h||₂≤C G0√Z and ||∇u||₂≤√Z. Second uses ||∇h||₂≤C Z^(3/4)A^(1/4) and ||∇²u||₂≤√A. A third estimate using h L² and u H¹ tail is C|K'/K|K^-1 E^(1/4) Z^(5/4). These are bounds after actual receiving cutoffs, no sharp Lp assertion.

When active K=K_*s^-δ/d and d_eff=d (d>Q^-3/2), K'/K=σ. For d≤1:
* a≥Z implies d²≤2/(ZM²). Using established trajectory estimate G0≤CQ with constants independent of hypothetical T* (as in FULL-ENERGY-CHAIN-CRITICAL-ANGULAR-BRIDGE), first weight ≤Cs^(2δ)/M≤Cs^(2δ)d^(2/3), since d²≥1/(ZM²) and Z≤M.
* a≤Z implies d²≤2/A. Second weight ≤Cs^(3δ)d^(3/2) Z^(3/4). Since Z²≤2E A≤4E0/d², this is ≤C_E s^(3δ)d^(3/4)≤C_E s^(3δ)d^(2/3) for d≤1.
For d≥1, use d²Z²≤2E+Z/Z0² from exact d formula and Z²≤2E A. This implies Z≤C_{E0,Z0}/d: for Z≤1 directly, for Z>1 divide by Z and use d≥1. The third weight is then ≤C s^δ d Z^(5/4)≤C s^δ d^(-1/4).
Sum all shell coefficients geometrically and use section 1 variation. This is uniform even if adaptive pair radius would have already capped R0; no derivative of nonmonotone pair-radius selector is needed.

When active K=K_*s^-δ Q^(3/2) (floor d_eff=Q^-3/2), log derivative is (3/2)Q'/Q. First weight ≤Cs^(2δ) Q^-3 Q Z≤Cs^(2δ) Q^-1. Its time integral is bounded by Stieltjes ∫Q^-1 d log Q≤1 since Q monotone. When lower cap K=Λ_j active, log derivative is zero. Max/min switches are locally AC; any equality plateau has same derivative a.e. No jump terms. Thus the sum of absolute NEW smooth receiver moving-boundary terms is uniformly bounded in time using the existing finite energy. For a sharp cutoff one cannot simply differentiate the projection and invoke this estimate; the statement is for an exact complementary SMOOTH partition with fixed profile.

## 3. Original monotone exterior selector boundary
If forming the corresponding receiver stock with original ζ_j=1−θ(R_j/(r0 Q^-2)), there is separately a term ζ_j' F_j. For full scalar increment receiver with any additional contractive receiver projection, its exact increment pairing and ||δh||₂≤C r_j^(1/2)Z, ||δu_rec||₂≤C r_j√Z give |F_j|≤C r_j^(3/2)Z^(3/2). For high constant receiver supported |k|≥1/r_j use ||P_hi h||₂≤C r_j^(1/2) Z from the earlier dyadic Besov argument (sum squared disjoint dyadic tails), ||P_hi u||₂≤r_j√Z, same result. On ζ_j transition, r_j∼Q^-2 within fixed annular margins, so Z≤Z0Q gives |F_j|≤C r_j^(3/4). TV ζ_j≤1, sum geometric. This bounds the exact old exterior boundary contribution independently of the adaptive new cutoff. Original other time-dependent masks, if differentiated, require their own terms; the full receiver can instead be reconstructed before differentiation and old separately bounded pieces subtracted afterwards.

## 4. Scope
This proves the actual new moving receiver boundary has finite absolute action through arbitrary d, Q, cap switches and recovery episodes, without using σ monotonicity or χ_rel or assuming D3 finite. The full receiver identity can be used before adaptive pair-radius allocation and old bounded pressure overlaps subtracted algebraically afterwards; this avoids differentiating any nonmonotone pair-radius selector. A signed scalar storage endpoint and its transport/diffusion with the full adaptive receiver have NOT been shown uniformly bounded here. No new closure of remaining comparable input/receiver pressure or full R_rem from this boundary result alone. The reserved ¾D3 whole.