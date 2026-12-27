# Full nonlinear redistribution of normalized enstrophy: signed covariance evolution and paid record entropy

Status: PROVED exact material density, local stretching and net-source covariance laws; PROVED uniform cumulative signed weighted concentration production at actual growing record endpoints. OPEN unweighted source transfer and global regularity. Existing A/M² ownership retained; no new J_E/A or D3 expenditure.

Raw U=||u||²,Z=||ω||²,A=||∇ω||²,P=∫ω·q, q=Sω, Y=P−νA. Velocity gradient matrix A_mat=∇u, S symmetric, Ω_rot antisymmetric. In actual material labels a, X,F,m=F^(-1)F^(-T), det F=1. Pullback diffusion 𝓛=div_a(m∇_a); all scalar gradient contractions in labels use m. Use notation with Eulerian vector fields pulled back where convenient. Smooth finite-energy prefixes with sufficient norms for indicated differentiation/integration by parts, never assuming uniform higher norms up to a potential singular time.

## Normalized density and actual stretching efficiency

Set ρ(a,t)=|ω(X,t)|²/Z, ∫ρ da=1. Define j=(ω·q)/Z, d=|∇ω|²/Z, f=j−νd, k̄=∫f=Y/Z, and g=f−k̄ρ. Full NS gives
 ρ_t=ν𝓛ρ+2g.
At ω≠0, local k=f/ρ=ℓ−ν|∇ω|²/|ω|², ℓ=nᵀSn,n=ω/|ω|. Thus g=ρ(k−k̄) a.e.; on ω=0 use f directly, with ∇ω=0 a.e. on the zero set for Sobolev/smooth fields. No division at zeros is required. The source has exact zero integral ∫g=0, representing signed redistribution among actual labels, not an external forcing or an independent scalar model.

At nonzero ω, Ω_rot n=0 and D_t n=(I−nnᵀ)(Sn+νΔω/|ω|). Using D_tS=−S²−Ω_rot²−H_p+νΔS,
 D_tℓ=|Sn−ℓ n|²−ℓ²−nᵀH_p n+ν nᵀΔS n+2ν(Sn−ℓ n)·Δω/|ω|.
Explicit rotation square vanishes on n; actual pressure and full S still contain rotation couplings. The shear-direction term is nonnegative, −ℓ² is negative, pressure/viscosity signed. Neither fading favorable alignment nor monotone local response follows. Use polynomial j,f equations below near zeros.

## Convex concentration law without undefined relative entropy

Let h be smooth convex with h(0)=0, h'(0) finite, needed derivatives bounded on the smooth-prefix density range. For example h(ρ)=ρ log(1+ρ/ρ*) with fixed ρ*>0 having density units (not a probability reference on infinite-volume R³). It is nonnegative and finite on each smooth prefix since ρ∈L¹∩L∞. h' =log(1+ρ/ρ*)+ρ/(ρ+ρ*); h''=(ρ+2ρ*)/(ρ+ρ*)²>0; ρ h''≤1. This avoids undefined log ρ at zeros and integrability of negative entropy tails. Other truncated convex choices are valid when limits justified.

Exact entropy law
 (∫h(ρ))'=−ν∫ h''(ρ)|∇_aρ|_m²+2∫ h'(ρ)g
 =−ν∫h''|∇ρ|_m²+2 Cov_{ρ da}(h'(ρ),k).
Here the covariance is exactly the polynomial integral ∫h' g (safe at zero). Diffusion is nonpositive but the nonlinear source is signed and can reinforce concentration. On smooth prefixes its magnitude is finite; global uniform control is not assumed. The Fisher term is at most 4ν A/Z since |∇ρ|_m²/ρ≤4|∇ω|²/Z, but A/Z has no known finite integral in the present energy ledger.

## Exact joint evolution of signed source and its covariance

Define F_tensor=∇p⊗ω+2νΣ_j∂j u⊗∂jω, with exact D_tq=νΔq−divF_tensor. Then
 D_t(ω·q)=|q|²+νΔ(ω·q)−2ν∇ω:∇q−ω·divF_tensor.
Also D_t∇ω=∇q+νΔ∇ω−∇ω A_mat (rows convention), yielding
 D_t|∇ω|²=νΔ|∇ω|²+2∇ω:∇q−2∇ω:(∇ω A_mat)−2ν|∇²ω|².
Thus in actual labels
 f_t=ν𝓛 f+𝒯−2k̄ f,
 𝒯=[|q|²−4ν∇ω:∇q+2ν∇ω:(∇ω A_mat)+2ν²|∇²ω|²−ω·div F_tensor]/Z,
 k̄'=∫𝒯−2k̄².
All terms carry the physical sign, including positive higher diffusion term in evolution of a signed source; this is not new usable dissipation.

Put b=h', B=∫ρ b(ρ), C=∫b(ρ)g. Differentiate and integrate actual diffusion terms before estimates:
 (∫b f)'=∫b𝒯−2k̄∫bf+2∫b' f g−ν∫b'' f|∇ρ|_m²−2ν∫b'∇ρ·m∇f,
 B'=−ν∫(2b'+ρb'')|∇ρ|_m²+2∫(b+ρb')g.
Subtract derivative of k̄B and use ∇f=∇g+k̄∇ρ. Exact centered result:
 C'=∫(b−B)𝒯−4k̄ C+2∫b' g²−ν∫b'' g|∇ρ|_m²−2ν∫b'∇ρ·m∇g.
The term 2∫b' g² is nonnegative for convex h. Thus nonlinear redistribution itself can regenerate positive concentration/source covariance; it cannot be replaced by an assumed weakening. On growing records k̄≥0, drift −4k̄ C damps only positive C. At C=0 the centered physical source and signed diffusion must compete with the nonnegative regeneration term. Actual pressure/mixed contribution to ∫(b−B)𝒯 is exactly
 (1/Z)∫[(b−B)∇ω+b'ω⊗∇ρ]:F_tensor dx,
 with Eulerian gradients on the pulled-back scalar. Pressure is jointly centered and retains gradient-of-density transfer; no pointwise sign or finite cumulative upper estimate follows. This is the actual temporal obstruction, not a free quadratic cost. Signed cross diffusion also cannot be discarded.

## Record-normalized convex concentration: genuinely paid signed weighted integral

Let M=max_{τ≤t} Z(τ)>0, s_M=|ω|²/M=(Z/M)ρ (notation s_M is a density, not time), ∫s_M=Z/M≤1. Unlike ρ its normalization remains on the original running record through all history; no reset at dips. Exact
 (s_M)_t=ν𝓛s_M+2(p_st−ν|∇ω|²)/M−(M'/M)s_M,
 p_st=ω·Sω.
With h above define nonnegative storage S_h=M^-1∫h(s_M). Then
 S_h' + D_h + R_h = B_h,
 D_h=(ν/M)∫h''(s_M)|∇s_M|_m²,
 R_h=(M'/M²)∫[h(s_M)+s_M h'(s_M)],
 B_h=(2/M²)∫h'(s_M)(p_st−ν|∇ω|²).
All terms integrated over actual labels/history; S_h is continuous on prefixes and no activation mask reset. D_h,R_h≥0. Since s_M h''≤1, D_h≤4ν A/M², whose cumulative finite bound was already proved from full enstrophy-energy law:
 ν∫₀^t A/M²≤(27 C_P⁴/16)U0/(2ν⁴)+1/M0
with |P|≤C_P Z^(3/4)A^(3/4). Use this existing estimate once, not as fresh D3 or J_E.

The record-moving contribution R_h also has a uniform finite time integral, not assumed. At a.e. time M'>0, Z=M and Z'=M'>0, hence A≤C_P⁴ν^-4 Z³. More generally the same holds at growing record endpoints Z=M,Z'≥0. GN gives
 ∫s_M^(4/3) da≤C Z^(5/6) A^(1/2)/M^(4/3)≤C ν^-2 M.
Since s_M has mass one on records and log(1+x)≤3log(1+x^(1/3)), Jensen yields
 ∫h(s_M)≤3log(1+ρ*^-1/3∫s_M^(4/3))≤3log(1+B_* M),
 B_*>0 fixed by ν,ρ*,Sobolev constants. Also ∫s_M h'≤∫h+1. Therefore
 S_h≤3log(1+B_* M)/M
 at every actual growing record endpoint, uniformly bounded and tending to zero as M→∞. And globally
 ∫₀^t R_h≤∫_{M0}^∞ [6log(1+B_* M)+1]/M² dM <∞.
The substitution in this monotone AC record integral is exact; it does not depend on the number, order or lengths of record episodes. The logarithm integral equals log(1+B_* M0)/M0+B_* log[(1+B_* M0)/(B_* M0)].

Consequently, integrating the exact ledger from t=0,
 ∫₀^t B_h = S_h(t)−S_h(0)+∫₀^t D_h+∫₀^t R_h.
This entire-history signed concentration production is uniformly bounded above at all growing record endpoints by the proven bounded storage and finite D_h,R_h. It is also bounded below by −S_h(0), since S_h,D_h,R_h≥0. Arbitrarily many intervening non-record dips, transfers and reactivations are included. This is a genuine cumulative weighted result rather than another mere pointwise favorable selector.

However B_h has the true factor M^-2 and h'(s_M) weight. At active records s_M=ρ, but one cannot remove M^-1 from this normalized entropy or infer uniform control of the unweighted alpha source, P_high/M, covariance C, or L−I_rem. No proof of S_h uniform at all off-record times from A-independent bounds is claimed; the rigorous endpoint bound is on growing records. The actual centered covariance forcing in the previous section remains open for its critical weighting. The new bounded source must be transferred only through an exact matching ownership identity if such an identity is later established. GLOBAL REGULARITY — OPEN.

## Absolute summability of signed record-layer increments (not within-layer variation)

For any actual growing-record endpoints t_j with M_j=M(t_j)≥2^j M0 and ordered in time, S_h(t_j)≤3log(1+B_* M_j)/M_j, so Σ_j S_h(t_j)<∞. In particular use first hitting times of the dyadic enstrophy records on a hypothetical unbounded smooth prefix history; at each finite first hit differentiability and the left-side strict record condition imply Z'≥0. An initial t0 need only have finite S_h(0), as provided by smooth initial data. No assumption of later regularity or fixed interval lengths.

Let b_j=∫_{t_j}^{t_{j+1}} B_h dt, d_j=∫ D_h dt, r_j=∫ R_h dt. Exact b_j=S_h(t_{j+1})−S_h(t_j)+d_j+r_j; hence
 Σ_j |b_j| ≤ 2Σ_j S_h(t_j)+∫₀^{T*}(D_h+R_h)dt <∞.
Thus actual signed layer production increments for this one specific record-logarithmic weighted source are absolutely summable on the same history, stronger than a mere upper bound or sublinear growth in layer count. It does NOT bound Σ_j∫|B_h|dt (positive and negative variations within layers may cancel), and it does not identify this source with a differently weighted HHHH renewal or I_b. Any use to exclude singularity would require proving such a transfer or a necessary divergent lower bound for these exact b_j, not replacing the original open remainder with this already-controlled one.

The pointwise Fisher comparison used here has a structural limitation: if a fixed convex density test is to satisfy sup_{z>0} z h''(z)≤C, then integrating h''≤C/z gives h'(z)≤h'(z_*)+C log(z/z_*) for z≥z_*>0. Thus this sufficient ownership condition allows at most logarithmic amplification of the weighted source by such fixed tests. It cannot itself provide the missing factor M. A state-dependent or moving test requires its actual additional time/threshold terms; this observation does not exclude other genuine dynamic cancellations.
