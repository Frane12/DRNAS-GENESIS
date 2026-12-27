# Exact nonlinear covariance–Fisher cancellation, all-history record mass terms, and amplitude-only obstruction

Status: PROVED exact signed joint identity and scalar functional obstruction to paying amplitude square from Hessian alone. OPEN uniform cumulative pressure/redistribution estimate and original I_b transfer. No new J_E/A, no D3 allocation.

Notation from EXACT_NORMALIZED_ENSTROPHY_REDISTRIBUTION_COVARIANCE_AND_PAID_RECORD_ENTROPY.md: true normalized enstrophy density ρ=|ω|²/Z, j=(ω·q)/Z, d=|∇ω|²/Z, f=j−νd, k=∫f=Y/Z, g=f−kρ. In Eulerian notation D_tρ=νΔρ+2g; pull back exactly to material labels (diffusion div_a(m∇_a)); f evolution D_tf=νΔf+𝒯−2kf with actual signed 𝒯 defined in prior note. On smooth prefixes only, no assumption of uniform higher regularity through hypothetical maximal time.

## Exact cancellation

For fixed ε>0 in density units define
 h_ε(ρ)=(ρ+ε)log(1+ρ/ε)−ρ,
 b=h_ε'=log(1+ρ/ε), b'=1/(ρ+ε), b''=−1/(ρ+ε)²,
 B=∫ρ b, C=∫b g,
 r=ρ+ε, v=log(r), I=∫r|∇v|².
Although r contains constant background on R³, only derivatives of v and finite density functionals are integrated. In particular v−log ε=log(1+ρ/ε)≤ρ/ε is L¹∩L² on each smooth prefix, as ρ∈L¹∩L∞. h_ε≥0 and ≤ρ log(1+ρ/ε), integrable. All derivations may first use smooth spatial cutoffs and then justified limits by prefix norms; no expression ∫ε is used.

Since D_t v=ν(Δv+|∇v|²)+2g/r, the exact pointwise Bochner/Fisher law is
 (D_t−νΔ)(r|∇v|²)
 =−2ν r|∇²v|²−2r∇v·S∇v+4∇v·∇g−2g|∇v|².
This uses physical Hessian (or its covariant material pullback, not raw label Hessian). Incompressibility and integration imply
 I'=−2ν∫r|∇²v|²−2∫r∇v·S∇v+4∫∇v·∇g−2∫g|∇v|².
For moving material masks, include actual mask derivative and diffusion flux of Fisher density; no resets or independent boundary cancellation if densities differ.

The earlier exact covariance law specialized to b is
 C'=∫(b−B)𝒯−4k C+2∫g²/r+ν∫g|∇v|²−2ν∫∇v·∇g.
Hence for J=C+ν I/2 the two mixed source-gradient terms cancel exactly:
 J'=∫(b−B)𝒯−4k C+2∫g²/r
       −ν∫r∇v·S∇v−ν²∫r|∇²v|².
This is a genuine nonlinear redistribution/Fisher cancellation, not an absolute estimate. It retains positive net-source variance, signed strain-direction contraction, actual centered pressure/mixed forcing (through 𝒯), and negative Hessian of density log. Entropy E=∫h_ε(ρ) obeys E'=−ν I+2C=2J−2ν I. Thus J itself is signed (C may negative), and cannot be treated as an extra nonnegative storage. No independent Hessian budget is inferred merely from its negative sign in this equation.

## Record scaling through all material history, including non-record mass changes

Use M=max past Z, μ=Z/M, R=μρ=|ω|²/M, k_M=M'/(2M), j_m=k−k_M. Then μ'=2j_m μ. Set G=μg (zero mean), 𝒯_M=μ𝒯. Exact without differentiating M' at record activation:
 D_t R=νΔR+2G+2j_m R,
 D_t G=νΔG+𝒯_M−(∫𝒯_M/μ)R−2(k+k_M)G.
For b=b(R), B_M=μ^(-1)∫R b, C_M=∫bG, r=R+ε, v=log r, I_M=∫r|∇v|²:
 C_M'=∫(b−B_M)𝒯_M−2(k+k_M)C_M+2∫G²/r+2j_m∫RG/r+ν∫G|∇v|²−2ν∫∇v·∇G.
Fisher source uses G+j_m R in place of g, so
 I_M'=−2ν∫r|∇²v|²−2∫r∇v·S∇v+4∫∇v·∇G−2∫G|∇v|²+2j_m∫(R+2ε)|∇v|².
Therefore J_M=C_M+νI_M/2 satisfies
 J_M'=∫(b−B_M)𝒯_M−2(k+k_M)C_M+2∫G²/r+2j_m∫RG/r
       −ν∫r∇v·S∇v−ν²∫r|∇²v|²+ν j_m∫(R+2ε)|∇v|².
These retain all true off-record mass/redistribution terms. At true active records μ=1,k_M=k,j_m=0, recover previous formula. Multiplying by 1/M adds exact −M'J_M/M², not a priori favorable for signed J_M. Alternatively factor ZM cancels −2(k+k_M)J_M drift but amplifies source and leaves +2νk I_M+ν j_m ε∫|∇v|² after combining mass correction with C_M=J_M−νI_M/2. Neither operation supplies a uniform upper bound.

For E_M=∫h_ε(R), exact E_M'=−νI_M+2C_M+2j_m∫Rb. Prior paid entropy proof applies to h_ε as well because 0≤h_ε≤R log(1+R/ε), Rh_ε''≤1 and Rh_ε'≤R log(1+R/ε). It gives ν I_M/M≤4νA/M² with the SAME existing weighted energy budget, not an extra expenditure. Furthermore for B_h=2/M²∫b(p_st−νgrad²),
 (J_M+k∫Rb)/M=B_h/2+ν I_M/(2M).
The whole signed combination is cumulatively bounded at growing record endpoints by the previously paid entropy/gradient ledger. It cannot be split into a bound for J_M separately: k∫Rb is the physical mean stretching/diffusive contribution and k has either sign off records. Likewise j_m∫Rb=(μ'/2)∂_μ E_M at fixed ρ, but ρ changes by actual redistribution, so it does not globally telescope by itself. This is exact bookkeeping of one prior budget, not new damping.

## Can log-amplitude Hessian alone pay positive g²? Exact obstruction

At ω≠0 and ε=0, let n=ω/|ω| and L_loc=ℓ−k−ν|∇n|² with ℓ=nᵀSn. Using
 |∇ω|²/|ω|²=|∇logρ|²/4+|∇n|²,
 2g²/ρ=2ρ L_loc²−νρ L_loc|∇logρ|²+(ν²/8)ρ|∇logρ|⁴.
The mixed term is signed, not discardable as uniformly favorable. At finite ε the true amplitude-only part g_a=−ν|∇ρ|²/(4ρ) on ρ>0 gives 2g_a²/(ρ+ε)=ν²(ρ+ε)³|∇v|⁴/(8ρ²), not simply ν²r|∇v|⁴/8. Keep polynomial g with regular denominator in the actual identity rather than divide near zeros.

Exact weighted divergence identity for r=ρ+ε:
 I4:=∫r|∇v|⁴=−∫r[(Δv)|∇v|²+2∇²v[∇v,∇v]].
Cauchy with matrix I+2nnᵀ (n=∇v/|∇v| where nonzero) whose squared Frobenius norm is 11 in 3D gives I4≤11∫r|∇²v|². Coefficient 11/8 already fails to absorb the amplitude square alone. In fact no universally smaller constant ≤8 is available even for arbitrary positive regularized scalar densities: the following smooth scalar family has limiting ratio 9.

One-dimensional construction: take δ↓0, ε=δ³; smooth nonnegative ρ_δ(x) equal to x³ on 2δ≤x≤1, zero on x≤δ, transition δ³χ(x/δ)^3 where χ smooth nonnegative, zero up to1 and equal to argument from2, and use a fixed smooth flat cutoff beyond x=1 with support x<2. Choose cutoff with finite ∫ρ[(logρ)'⁴+(logρ)''²] on that fixed transition (e.g. flat exponential cutoff). On cubic interval r=x³+δ³, t=(δ/x)³,
 r(v')⁴=81/[x(1+t)^3],
 r(v'')²=9(1−2t)²/[x(1+t)^3].
Their integrals are 81log(1/δ)+O(1) and 9log(1/δ)+O(1). Lower transition x~δ contributes O(1) by scaling, upper fixed cutoff O(1) uniformly by the stated flat cutoff integrability. To embed in R³, multiply ρ_δ by a fixed nonnegative smooth transverse compact bump with flat cutoff and finite corresponding log-gradient/Hessian integrals; normalize total mass to one (normalizing constants tend finite positive). At fixed transverse positive bump, longitudinal leading coefficients are its value times the same 81 and 9 times log(1/δ); dominated convergence after dividing by log applies because longitudinal densities are bounded by a constant times the bump times 1/x on cubic interval, with uniform O(1) transition integrals. Pure transverse derivative integrals are O(1); longitudinal/transverse gradient cross product is O(sqrt(log)) by Cauchy, and mixed Hessian terms bounded by ∫ρ (∂x logρ_δ)² |∇perp log bump|²=O(1). More explicitly Hessian log of ρ+ε equals (ρ/r) Hess logρ+(ρ/r)(1−ρ/r)∇logρ⊗∇logρ, furnishing these bounds without singularity in regularized v. Thus ratio ∫r|∇v|⁴/∫r|∇²v|² tends to 9 also for smooth normalized compact-supported scalar densities regularized by ε. This is a scalar functional obstruction, not a counterexample to full NS dynamics or to a coupled cancellation involving stretching/orientation/pressure.

The actual J equation's centered 𝒯 includes +2ν²|∇²ω|²/Z multiplied by b−B (either sign), pressure with exact centered tensor weight, and other mixed terms. Neither this scalar obstruction nor the Fisher cancellation resolves their joint physical time evolution. A proof must bound the actual common signed source or exploit full vector-field compatibility, not pay the amplitude term by the negative log Hessian alone or spend the prior weighted A budget again. GLOBAL REGULARITY — OPEN.
