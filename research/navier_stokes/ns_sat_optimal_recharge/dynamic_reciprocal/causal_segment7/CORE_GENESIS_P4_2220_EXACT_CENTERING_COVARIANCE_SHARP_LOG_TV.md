# CORE + GENESIS: exact centering covariance and sharp logarithmic coefficient in P4 unweighted TV

**DOKAZANO, same actual verified periodic 0≤t≤.2220 only.** Improves prior conservative upper envelope, not measured physical TV. No new dissipation, no altered projected storage or physical history, not a regularity proof. This follows the dominant two estimate contributions identified by exact audit 740d635a21d622d3304fd8c6fcf5acec811fb517.

## 1. Exact signed scalar normalization

On normalized periodic measure, Z=||ω||²>0 (the original P4 convention), ρ=|ω|²/Z, b=log(1+ρ), h=ρb, B=∫h, W=b−B, and A=A_a=I−ω⊗ω/(|ω|²+a), fixed a=137/256. Write d=2ω·ω_t/Z and g=Z'/Z=∫d. Actual ρ_t=d−gρ, ∫ρ=1. Smooth certified prefix, no boundary terms except periodic zero, no threshold is differentiated. Then
```
f=h'(ρ)=log(1+ρ)+ρ/(1+ρ), μ=∫ρ f
B'=∫ f(d−gρ)=∫(f−μ)d.
D_t=(W/Z) A_t + (A/Z)(b_t−B') − g(W/Z)A,
b_t=d/(1+ρ)−gρ/(1+ρ).
```
This is Eulerian ∂t and retains every physical normalization and coefficient change. The standalone centering internal Z term from the coarse upper estimate is canceled with the appropriate centered direct ω_t contribution *before estimation*. B' itself is not zero, nor does the physical flow lose any term. No moving-domain/threshold assumption, no modification of existing physical signed C_d or transverse dynamics, no application of an extra Fisher/Hessian dissipation credit.

Let ℓ≥sup b. Since f∈[0,ℓ+1] and μ=E_ρ f, range variance obeys E_ρ(f−μ)²≤(ℓ+1)²/4 (proof: E(f²)≤(ℓ+1)E f; optimize μ(ℓ+1−μ)). By Cauchy in the exact signed covariance:
```
|B'|≤(2/√Z)||ω_t||₂ sqrt(E_ρ(f−μ)²)≤(ℓ+1)||ω_t||₂/√Z.
```
Also |g|≤2||ω_t||₂/√Z. This explains why the apparent separately huge Z-centering coefficient is not a new physical channel.

## 2. Sharp spatial derivative of the actual logarithm

For ω∈R³, b(ω)=log(1+|ω|²/Z) at fixed spatial Z. Its gradient 2ω/(Z+|ω|²) has norm≤1/√Z, and Hessian operator norm≤2/Z by radial and tangential eigenvalues. All spatial chain-rule terms kept:
```
||W||∞≤ℓ
||∇b||4≤||∇ω||4/√Z
||∇²b||2≤2||∇ω||4²/Z+||∇²ω||₂/√Z.
```
With actual verified m=sup H3, I=∫H4², z=8≤Z, Ω=νm+16m²≥||ω_t||₂, ||∇ω||4≤3m, let b1=3m/√z,b2=18m²/z+m/√z. Choose exact rational ℓ as smallest integer with 2^ℓ≥1+64m²/z, since log2<1. Use upward rational sqrt(1/z). Existing A_t,A1,A2=3Ω,9m,3m+144m². Then d0,d1,d2 for WA/Z:
```
d0=ℓ/z
d1=(ℓ A1+2 b1)/z
d2=(ℓ A2+2 b1 A1+2 b2)/z.
```
The factors 2 on scalar derivative × A keep Frobenius ||A||≤2, not confuse operator norm≤1. This sharply reduces far-band Schur coefficient (same 288, no tuning of the inequality). For b_t direct, pointwise 2|ω|/(Z+|ω|²)≤1/√Z gives L² upper Ω/√z; for normalization φ=ρ/(1+ρ), φ²≤ρ, so ||φ||₂≤1 and |g|≤2Ω/√z. The external normalization derivative retains 2ℓ|g|/z in Frobenius L². The nonconstant residual coefficient-time bound therefore is
```
dt_nonB = (ℓ*3Ω + 2Ω/√z +4Ω/√z +4ℓΩ/√z)/z.
```
B'/Z is spatially constant and its pair term is exactly −B' C_nm^A/Z, preserving signs. For absolute variation bound use the prior static Schur lemma with f=g=(T_n), T_n=∇²P_n ω:
```
Σ |C_nm^A| ≤ (5+288 A2) ||u||H3².
```
No need to treat B' as an arbitrary L² coefficient and charge it to higher H4. Keep scalar covariance and actual normalization:
```
TV ≤ 134(5d0+288d2)m² sqrt(TI)
 +2ν[(5d0+288d2)+(30d1+288d2)]I
 +126 dt_nonB I
 +T(ℓ+1)Ω(5+288 A2)m²/(z√z).
```
This is the original exact pair derivative law plus sharper absolute estimates; all ordered pairs, offdiagonal factor 2, same pressure projection, no sign inferred from bound. All static and temporal sums are justified by prior compact-prefix Schur and nonnegative Tonelli. No future regularity. Existing independent row-local weighted H4 route can additionally improve time supremum use; not required for this calculation.

## 3. Exact rational same-history audit

Source actual tight artifact17986036137 SHA256 fae68220a835f042dee8c40d9fe91ff02ae44604f2f1ca2aa3759c3ab9693aeb, all 2220 exact original row history. Code 7be17053a3c0d780baca1d55e6c63bcb7ca21935 corrected d0c9ef5a1a75be05d1cd628401af2492e2049df3 retains Frobenius factors. **Only corrected workflow** f392f405d638317b9b894345a8ed34b84a803caf and [run52135495233](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52135495233) accepted. Initial v1 before factor audit is superseded, not a valid new certificate. Exact source payload asserted, all six improved exact rational upper bounds strictly below corresponding prior bound. New artifact17986107382 SHA256 718302e7fbf8c5ce3614d3d57b0139d1b4dabd714f32853a51d69ecf19088beb.

|t|old upper (rounded)|new upper (outward rounded display)|factor old/new, approximate|
|---:|---:|---:|---:|
|.01|7.56205e10|2.652322e9|28.51|
|.05|1.20673e12|3.558189e10|33.91|
|.10|5.39933e12|1.298813e11|41.57|
|.15|1.93177e13|4.033496e11|47.89|
|.20|8.48676e13|1.217250e12|69.72|
|.2220|2.14915e14|2.341491e12|91.7856|

The earlier >21-order improvement came from actual reconstructed historical moments replacing a crude Fourier support-only fallback (high-power sensitivity of envelope), not from fluid damping. Here additional ~91.8x final-prefix improvement comes from exact centering cancellation and true log derivatives, not a change of PDE or physical production. Actual physical mixed C_nm sign or measured total variation remains not available from moment-only archive. No inference that absolute TV needed for regularity, or that actual source or positive/negative reaction decreased.

## 4. Remaining sharp obstruction

The scalar B' centered covariance is now structurally correct and does not manufacture an independent high Z-normalization term. However the true signed high-receiver curvature/refill, all mixed pressure/orientation terms and the far Schur nonlinear absolute estimate still depend on genuinely uncontrolled future norms, not merely poor constants. Main goal remains direct signed cumulative bound for one fixed R³ data through all reactivations; replacing it by assumed future H3/H4 or ∫A or reading this finite-prefix result as a general theorem would be invalid. No new J_E/A, no new 3/4 D3, no new use of existing entropy. GLOBAL REGULARITY — OPEN.
