# CORE: exact normalized enstrophy covariance zero crossings, both orientations, in full NS on R³

**DOKAZANO, local:** actual smooth finite-energy solenoidal R³ data, at any fixed ν>0, can have C=0, χ>1, Z′>0 and either strict sign of C′. Thus neither orientation of a universal covariance barrier is valid. These are separate data and local genuine solutions, not a singular trajectory or counterexample to a data-dependent cumulative estimate.

## 1. Independent material identity

Notation A_mat=∇u, S=sym(A_mat), q=Sω=A_matω, L=−Δ, p=L^-1 tr(A_mat²), operator D=D_t−νΔ. Let U=||u||²,Z=||ω||²,A=||∇ω||²,P=<ω,q>,Y=P−νA=Z′/2, χ=UY/(ν Z²). Define
`ρ=|ω|²/Z, f=(ω·q−ν|∇ω|²)/Z, k̄=∫f=Y/Z, g=f−k̄ρ, C=∫ρg.`
Let F_ij=∂i p ω_j+2νΣℓ ∂ℓu_i∂ℓω_j. The full NS vorticity and differentiated velocity equations give Dω=q, D A_mat=−A_mat²−∇²p, and Dq=−div F: the A_mat²ω terms cancel exactly, pressure uses div ω=0, and the diffusion product cross is the stated mixed term. Also D∇ω=∇q−∇ω A_mat. Thus
`T=(|q|²−4ν∇ω:∇q+2ν∇ω:(∇ω A_mat)+2ν²|∇²ω|²−ω·div F)/Z.`
By product rule and Z′/Z=2k̄:
`Dρ=2g, Df=T−2k̄f, k̄′=∫T−2k̄², Dg=T−ρ∫T−4k̄g.`
Since the transport is incompressible and diffusion integrates to zero,
`C′=∫(ρ−∫ρ²)T−4k̄C+2∫g²−2ν∫∇ρ·∇g.`
This is an exact signed law; 2∫g² cannot be separated as universal regenerative forcing without retaining the other terms.

## 2. Exact finite Fourier tests

On (2π)^3 normalized mean use six conjugate Fourier pairs with û(k)=ia, û(−k)=−ia. Each a perpendicular to k, actual full 3D sine fields. Companion BigInt script core_enstrophy_covariance_zero_crossing_exact.js implements rational coefficients, all generated modes, exact full Leray nonlinearity u_t=−P_Leray(u·∇u)−νLu, and Fourier differentiation of C. It independently evaluates the T identity above (pressure solved from full tr(A_mat²) in every mode), and asserts equality with direct differentiation. No spectral truncation of generated modes.

| k | positive C′ witness a | negative C′ witness a |
|---|---|---|
| (1,0,0) | (0,0,3) | (0,−2,−1) |
| (0,1,0) | (−1,0,1) | (3,0,3) |
| (0,0,1) | (−2,2,0) | (−3,−3,0) |
| (1,1,0) | (1,−1,−2) | (−2,2,−3) |
| (1,0,1) | (−3,2,3) | (0,0,0) |
| (0,1,1) | (−1,−1,1) | (−2,0,0) |

Write a5=∫|ω|²(ω·q), b4=∫|ω|²|∇ω|², V4=∫|ω|⁴, n=Z a5−P V4, d=Z b4−A V4. Then exactly
`C=(n−νd)/Z³.`
The rational ν=n/d makes C=0; d nonzero. All values below are exact.

| quantity | positive derivative | negative derivative |
|---|---:|---:|
| U | 100 | 124 |
| Z | 162 | 166 |
| A | 286 | 250 |
| P | 44 | 126 |
| n | −41488 | −163800 |
| d | −6841040 | −6467664 |
| ν root | 2593/427565 | 975/38498 |
| χ | 5577550/210033 | 573562/26975 |
| Z′ | 36142524/427565 | 4606998/19249 |
| C′ direct | **2609751948690364012/291461104005489675** | **−75129541346147113/3177912104396805** |
| C′ T identity | same | same |

At C=0 each contribution of the covariance derivative separately is:
- positive witness: weighted T = −1253089945766796902/291461104005489675; 2∫g²=15897899114558866/1199428411545225; diffusion=−1430413089068/1199428411545225.
- negative witness: weighted T = −107647713073970848/3177912104396805; 2∫g²=26113347687603/2552539842889; diffusion=5665748400/2552539842889.
Diffusion in this covariance is *not* sign definite either. These are exact independent checks, not numerical curvature extrapolations.

## 3. Rigorous compact localization retaining the exact zero and both derivative signs

For one periodic witness v use a smooth periodic zero-mean potential b_per with curl b_per=v. Fix real smooth compact envelope φ, 0≤φ≤1, equal 1 on unit ball and zero outside ball of radius 1+δ, δ>0 small. Let v_R=curl(φ(x/R)b_per(x)). This is smooth compact solenoidal on R³. For any fixed finite derivative order, v_R equals leading φ_R v plus O(R^{3/p−1}) error in finite Lp; differentiations preserve leading envelope. Each spatial product has leading envelope power matching polynomial degree. Its integral divided by R³ tends to corresponding ∫φ^d times periodic mean. All I_j=∫φ^j for finitely many relevant powers tend to the unit ball volume V as δ→0.

Full projected time derivative is also controlled: v and its spatial convective source are odd (∇v even), so (v·∇)v has zero mean. For each nonzero Fourier mode k and smooth envelope, bounded homogeneous order-zero Leray multiplier m continuous away from 0 satisfies
`||m(D)(φ_R^j e^{ikx})−m(k)φ_R^j e^{ikx}||_2=o(R^{3/2})`
by Fourier rescaling and dominated convergence. Uniform finite Lp Riesz estimates plus interpolation give o(R^{3/p}) for all 1<p<∞. Derivatives commute with the multiplier and are controlled by the same expansion. Convective products have leading φ_R², diffusion leading φ_R; no zero-frequency projector issue because the convective periodic input has zero mean. Pressure is never externally imposed: the projection gives precisely the full Poisson pressure gradient, and the pressure Hessian also has the same localization estimates via `−Δp=tr((∇v_R)²)` (periodic leading trace has zero mean). No reliance on positive minimum frequency on R³ or L∞ projection.

For unamplified v_R, the leading U_R,Z_R,A_R terms carry R³ I2, P_R carries R³ I3, a5_R carries R³ I5, b4_R,V4_R carry R³ I4. Consequently
`R^-6 n_R→I2 I5 Za5−I3 I4 PV4,quad R^-6 d_R→I2 I4(Zb4−AV4).`
As δ→0 these limits tend to V² n and V² d, both nonzero, of same sign. Choose δ sufficiently small, then R sufficiently large, to preserve these signs and proximity of effective root ν_R=n_R/d_R to exact periodic root. This is a true positive root at finite R, not an asymptotic replacement.

For any prescribed fixed viscosity ν*>0, scale the compact datum amplitude B_R=ν*/ν_R=ν*d_R/n_R>0. Under amplitude B, numerator n scales B^7, d scales B^6 and Z³ scales B^6; hence C[Bv_R;ν*]=(B n_R−ν*d_R)/Z_R³, exactly zero at B_R. Its amplitude derivative n_R/Z_R³ is nonzero (negative here), so the tuning is transverse. No continuity guess is needed for exact zero.

The NS time-amplitude relation u_*(x,t)=B_R u_eff(x,B_R t) maps effective-viscosity ν_R solutions to viscosity ν*=B_Rν_R, preserving sign of C′ since C transforms by B_R and time by B_R. It preserves χ exactly under this combined amplitude/viscosity scaling. Thus enough to verify signs at ν_R→periodic root. Direct full PDE time derivative of n_R,d_R,Z_R is a finite sum of integrated products of v_R derivatives and their time derivatives, whose leading envelopes are controlled above. All R-normalized products tend to the corresponding periodic numbers with finite I_j coefficients, some involving φ_R² for convection and φ_R for viscosity. As δ→0 they converge to the same factors V as the ideal indicator. At exact C=0, C′=(n_R′−ν_R d_R′)/Z_R³: multiply by R³, then take R→∞ and δ→0, obtaining C′_per/V. Likewise χ_R converges to χ_per (the common volume cancels), while R^-3 Z′ tends to V Z′_per>0. Ordered limits mean there exists one finite δ and sufficiently large finite R with exact root, desired derivative sign and strict χ>1, Z′>0. No claims about uniform higher norms in R. If desired normalize energy to common U* via exact full NS scaling at fixed ν*, which preserves C=0, χ, and the sign of C′ (C scales λ^5? see explicit normalization below). Under uλ=λu(λx,λ²t), ρλ=λ³ρ, fλ=λ⁵ f, gλ=λ⁵g, Cλ=λ⁵ C, C′λ=λ⁷ C′; hence sign and zero retained.

For smooth compact solenoidal data the local classical unforced NS solution exists, has all these exact t=0 derivatives, and by continuity has strict positive Z′ and χ>1 for a positive interval. Thus C′>0 at C=0 yields C>0 immediately, and C′<0 yields C<0 immediately; a small transverse amplitude perturbation or backward sign at initial time plus forward continuity can also furnish a nonzero-time crossing in the local solution: fix compact root datum, choose a small positive time where strict sign is attained; continuous dependence and transverse initial sign tuning preserve opposite initial sign in a sufficiently small perturbation and final sign, and the derivative sign on the whole sufficiently short interval by continuity. This proves true local crossing both ways at fixed ν, not just independent initial snapshots.

## 4. Verdict and scope

The exact signed covariance dynamics does **not** impose a one-sided sign barrier at C=0 on the active high-excess growing sector. The weighted T term, positive variance, and mixed diffusion jointly admit both signs. Strict local signs and crossings are genuine full R³ NS data and dynamics. They do not prove infinitely many activations of one same datum, do not refute data-dependent cumulative bounds, and do not resolve global regularity. Neither J_E/A nor protected ¾D3 is spent.
