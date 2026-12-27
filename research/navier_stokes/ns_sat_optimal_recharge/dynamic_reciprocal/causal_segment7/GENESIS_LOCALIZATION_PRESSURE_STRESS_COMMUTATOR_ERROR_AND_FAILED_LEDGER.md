# Failed localization causal audit: exact source ownership and direct stress multiplier error

**Scope:** exact initial-field comparison in R³, and numerical arithmetic on the already frozen failed packet. Does not certify the sampled box computations or a finite localization radius. Does not transfer a periodic solution in time. No dissipation reserve spent; global regularity OPEN.

## 1. Preserve the negative sample

Pinned original data 6bc3075373d52b193e0b8469e9018585912ceff6, L=4π, taper √L, b=1, epsilon=[16(2L)^3]^-1. All three are periodic-box sampling approximations to the SAME compact curl packet, not exact R³ pressure. At Euler time zero P′/Z equals q²/Z + pressure_mean, with q=Sω. The exact periodic rational precursor α=133/125 has q²/Z=5.0525216809527755 and pressure_mean=−5.052360734924249, net +0.0001609460285267872.

| N | box half | q²/Z | pressure | net P′/Z |
|---:|---:|---:|---:|---:|
|128|8π|5.764025693141099|−5.776083292419286|−0.01205759927818674|
|160|10π|5.764211500209414|−5.774651530614247|−0.010440030404833066|
|192|8π|5.770901523425298|−5.776683982688657|−0.005782459263358757|

Both positive production and opposing pressure changed. For N192 their differences from the periodic reference are +0.7183798424725225 and −0.7243232477644082. Thus in the computed balance the stronger negative pressure correction causes the sign loss. There is NO physical viscous term in this Euler audit. This does not distinguish true envelope correction from numerical aliasing/domain images, which require separate converged control.

## 2. Actual initial PDE: no invented localization force

With P=∫ω·Sω, q=Sω, H=∇²p, A=∇u, Ω antisymmetric part, the material laws give Lω=q and LS=−S²−Ω²−H, L=∂t+u·∇−νΔ. Since Ωω=0, product integration yields
```
P′=∫|q|²−∫ω·Hω
    −2ν Σ_j ∫[∂_jω·S∂_jω+2∂_jω·(∂_jS)ω].
```
Thus localization commutators are differences of the two actual initial field evaluations, not a fourth unphysical forcing in the NS dynamics.

## 3. Exact compact localization and signed component separation

Let v be the fixed smooth finite-mode periodic solenoidal zero-mean precursor, with periodic vector potential a=curl(-Δ)^−1v. Let θ=θ_L smooth cutoff equal 1 on [-L,L]^3, support in [-L-d,L+d]^3, d=√L, 0≤θ≤1, and for j≤m fixed ||∇^jθ||∞≤C_j d^-j. Then u_L=curl(θ a)=θ v+e, e=∇θ×a, exactly divergence-free finite energy. For ω_L=θω_v+f and S_L=θS_v+g,
```
f=∇θ×v+curl e,
g=sym(v⊗∇θ+∇e),
q_L=θ²q_v+δq,
δq=θ S_v f+θ g ω_v+g f.
```
The exact q production correction is 2∫θ²q_v·δq +∫|δq|²; all f,g localize in the taper shell. Signed pressure correction separately includes ω changes and H changes.

Let R_v=v⊗v, R_L=u_L⊗u_L=θ² R_v+r, r=θ(v⊗e+e⊗v)+e⊗e. Define the full direct stress Hessian multiplier
M(k)_{abij}=k_a k_b k_i k_j/|k|², M(0)=0.
The R³ H_L=M(D)R_L, periodic H_v=M(D)R_v as finite Fourier polynomial, and
```
H_L=θ² H_v+E_H,
E_H=[M(D),θ²]R_v+M(D)r.
```
No omitted mean mode: even at k=0 the direct-stress symbol vanishes quadratically. The exact pressure correction is
```
−∫ω_L H_L ω_L +∫θ⁴ ω_v H_v ω_v
=−∫[2θ³ f·H_v ω_v+θ² f·H_v f]−∫ω_L E_H ω_L .
```
This is an exact signed split of boundary-curl corrections and nonlocal pressure action, without assigning a sign to any of them.

## 4. Explicit norm powers, including all low beat modes

Use Frobenius tensor norm. Since M(k)=|k|² (n⊗n)⊗(n⊗n), its derivative is bounded by C|k| away from 0, extends continuously with derivative0 at 0. For a finite reference mode ℓ,
|M(k)−M(ℓ)|≤C(|ℓ||k−ℓ|+|k−ℓ|²).
In particular ℓ=0 needs only the second term. Plancherel for each modulated coefficient R̂_v(ℓ) gives
```
||[M,θ²]R_v||₂
 ≤ C Σ_ℓ |R̂_v(ℓ)| (|ℓ| ||∇θ²||₂+||∇²θ²||₂).
```
This is an R³ estimate; no spatial periodicity of the resulting H_L assumed. It includes the pressure far field automatically through the exact global Fourier norm. The direct-stress symbol is used precisely to avoid an unjustified continuity assertion for the order-zero Hessian-of-inverse-Laplace multiplier at zero frequency. The shell volume is ≤C L²d for d≤L, so
||∇^j θ²||₂≤C L d^{1/2-j}. Similarly, by finite periodic derivatives and product rule, ||r||_{H²}≤C_v L d^-1/2 (for d≥1); ||M r||₂≤C||r||_{H²}. Thus
||E_H||₂≤C_v L d^-1/2,
||E_H||₂/L^{3/2}≤C_v (Ld)^-1/2 = C_v L^-3/4.
We keep the same pressure sign; this is only an error estimate.

The direct shell corrections in q production, ω-pressure contractions with θ²H_v, and Z=∫|ω_L|² are O_v(L²), since f,g=O_v(d^-1) on shell O(L²d). The remaining pressure contribution is bounded by ||ω_L||₄² ||E_H||₂ ≤ C_v L^{5/2}d^-1/2; after division by volume this is O_v(L^-3/4). For every finite Fourier polynomial F, integrating each nonconstant coefficient by parts gives
|∫ θ^j F−⟨F⟩ ∫θ^j| ≤ C_F ||∇ θ^j||₁ ≤ C_F L²,
with j=2,4. The constants depend only on finitely many reference coefficients and cutoff derivatives, not L. In particular compact reference Z_L>0 for large L and
```
P′_Euler,L / Z_L
 = (∫θ⁴/∫θ²) (P′_Euler,periodic/Z_periodic)
   + O_v(L^-3/4+L^-1).
```
The common taper factor is retained, not counted as an independent signed error. It tends to 1 and is bounded below for L large. Therefore every strict P′ sign of this fixed precursor survives for sufficiently large L. A sufficient condition is C_v(L^-3/4+L^-1)<(1/2)(∫θ⁴/∫θ²)|periodic margin|; no finite numerical L claimed because the actual constants have not been evaluated. Near α=133/125 the periodic margin is only 0.000160946; the finite negative preflight is entirely consistent with this theorem.

Other pressure regenerated jets require their own true smooth-time and Biot–Savart modulation analysis; this document proves only the actual origin q/pressure signed margin and its explicit power-rate error. It does NOT certify every finite pressure jet or a numerical box. In a rigorous whole-space initial calculation there is no separate periodic-image pressure term; those images arise only in the numerical box approximation. A convergence study must hold exact physical θ,a fixed and separately send mesh size→0 and domain→R³. The original L=4π packet must remain unchanged.
