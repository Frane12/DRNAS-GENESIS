# Mixed viscosity: one retained 3/4 joint gradient quadratic form
24 Dec 2026. **Exact whole-domain identities and one rigorously positive sub-sector**. Smooth decaying R³ or smooth periodic full fields. The ν/4 already allocated to the full nonviscous source estimate is not reused. Global cumulative closure is not claimed.

Use B⁰=K⁰+A⁰, A⁰=(S²)⁰, ℒ q=K⁰, b=ℒ*B⁰, H=P−D, F₀=||B⁰||²/2, d=ν||∇B⁰||² and mixed m=⟨B⁰,M_B⟩. The actual combined heat balance is F₀′+d=N+m. After one Young allocation d/4 for all nonviscous N, the **remaining actual debit** is
```
r=(3/4)d−m.
```
It is not evaluated simultaneously with the original full-d coercive lower bound as another reserve. All retained gradient lower costs have constant adjusted to the 3/4 fraction where applicable; any further subdivision uses the same r once.

## 1. Complete signed mixed derivative form
For each coordinate l let T_l=∂_l S, v_l=∂_l ω, h_l=tr[(∂_l G)²]=|T_l|²−|v_l|²/2. Then
```
m = −2ν Σ_l∫ [ b h_l+B⁰:T_l² ]
  = −2ν Σ_l∫ [ (B⁰+bI):T_l²−(b/2)|v_l|² ].
```
Since ∂_l q=2S:T_l−ω·v_l, the **exact single retained quadratic form** is
```
r/ν = Σ_l { (3/4)||ℒ(2S:T_l−ω·v_l)+{S,T_l}⁰||₂²
           +2∫ [ (B⁰+bI):T_l²−b|v_l|²/2 ] }.
```
This includes the actual nonlocal pressure–strain gradient cross term, every mixed term, and no fabricated coefficients. Neither b nor B⁰+bI has an assumed favorable sign. A pointwise sign conclusion from treating these tensors as independent would not be a valid NS counterexample.

Split with b=(2/3)q+ℒ*A⁰ and h=Σ h_l:
```
r/ν = R_strain + R_pressure + R_cross,
R_strain=Σ[(3/4)||∂_l A⁰||²+2∫ A⁰:T_l²],
R_pressure=(3/4)||∇K⁰||²+(4/3)∫q h,
R_cross=(3/2)⟨∇K⁰,∇A⁰⟩+2∫(ℒ*A⁰)h+2Σ∫K⁰:T_l².
```
All three are exact pieces of the *same* remaining debit; cross and pressure sign are unresolved.

## 2. Closed pure-deformation sector even after spending the quarter
For real tracefree symmetric 3×3 matrices S,T, polarizing tr S⁴=(|S|²)²/2 yields
```
4tr(S²T²)+2tr(STST)=|S|²|T|²+2(tr ST)².
```
Therefore exactly
```
||{S,T}⁰||²+2 (S²)⁰:T² = (1/3)|S|²|T|²+(2/3)(tr ST)².
```
Furthermore ||{S,T}⁰||²≤(2/3)|S|²|T|². Proof: diagonalize S. For diagonal tracefree T this is equality by the polarized identity above (commuting S,T); for the offdiagonal entries (s_i+s_j)²=s_k²≤(2/3)|S|² and orthogonal summation. Thus the already-allocated 1/4 still leaves
```
(3/4)||{S,T}⁰||²+2(S²)⁰:T² ≥ (1/6)|S|²|T|²+(2/3)(tr ST)² ≥0.
```
This is an actual closed continuum **pure strain** contribution within R_strain, independently algebraically checked. It constrains a portion of residual mixed viscosity without spending additional energy. It does NOT prove r≥0 because R_cross and R_pressure may have either sign and can compensate this positivity. When using the lower bound insert it only in this exact split, do not add it to 3/4 d altogether.

## 3. Exact whole Fourier square plus signed rate-spread mismatch
Write B⁰ as the actual quadratic Fourier convolution (including the full pressure projection); for receiving k use F_p(k)=the matrix pair contribution at p,r=k−p from the real solenoidal u, Bhat(k)=∫F_p(k)dp (sums on torus). The full mixed heat forcing has
```
M_Bhat(k)=2ν∫ p·r F_p(k)dp
```
because applying νΔ to a quadratic product instead of its two factors creates the actual cross-derivative term; the pressure multiplier commutes with Δ. Thus with λ_p=|p|²+|r|²−|k|²/4 ≥ (|p|²+|r|²)/2,
```
r=ν∫_k Re⟨Σ_p F_p, Σ_p λ_p F_p⟩
 =ν∫_k |Σ_p √λ_p F_p|²
  +(ν/2)∫_k Σ_{p,p′}(√λ_p−√λ_p′)² Re⟨F_p,F_p′⟩.
```
Notation Σ means integration on R³. The first is a true nonnegative square, the second is exact signed **parent-rate mismatch**. It vanishes for equal rate contributions at a receiving mode. It is not generically positive from algebra alone: for two distinct positive rates the scalar matrix [(λ_i+λ_j)/2] has negative determinant −(λ₁−λ₂)²/4, so arbitrary pair amplitudes are not a positive-semidefinite form. This is a structural obstruction, NOT an actual full NS counterexample; physical Fourier pairs and all output modes remain constrained by the same u. No separate absolute-value bound is substituted for the actual mismatch.

The same actual causal W_t from previous ledger integrates the square plus mismatch over whole trajectories/complete record blocks, preserving all signs. It is exactly the same r once. Proving summable cumulative compensation of the genuinely broad signed rate mismatch and physical pressure/cross part is the remaining obligation; the spectral reformulation is not an asserted new bound or assumed sign.

## 4. Finite exact CORE attack, independently checked
Initial three noncoplanar periodic palettes, amplitudes −1,0,1, positive ν=.001: 2187 exact rows (three 729 panels) and 18 actually run DRNAS CORE native no-CDCL queries, 6 SAT MODEL and 12 finite UNSAT DRUP, verifiers pass. In 336 rank3 H>0 rows, m>0, so interpreting m as negative by default is false. No row in this finite panel has H>0,m>d/4; observed max m/d=859/1875 divided by 1149/200 ≈0.07974470554, seed0 model a=(-1,-1,-1,-1,0,0), H=491/50. Unrestricted maximum about .10214. These finite exact classifications are evidence only, not universal continuum UNSAT. Direct Fraction Fourier model audit keeps all generated modes. Package DRNAS-MIXED-VISCOSITY-SAT-EXACT.zip contains exact code, rows, CNFs, certs and independent verifier; broad radial extension separately labelled if performed.

No universal sign of r or cumulative O(1+L²) bound claimed. Existing coercivity, record energy cost and prior closed sectors preserved.

### Exact causal rate-mismatch history (not resetting episodes)
For each parent pair i=(p,r) at fixed output k, let Λ_i=|p|²+|r|². The full actual NS Fourier tangent gives F_i′=n_i−νΛ_i F_i, with n_i the two actual nonlinear replacements of a leg (Leray retained; B0 multiplier at fixed k independent of time). Thus c_ij=Re⟨F_i,F_j⟩ satisfies
```
c_ij′ = s_ij−ν(Λ_i+Λ_j)c_ij,
s_ij=Re⟨n_i,F_j⟩+Re⟨F_i,n_j⟩.
```
Let δ_ij=(√λ_i−√λ_j)²≤Λ_i+Λ_j=Σ. In the retained mixed ledger the **entire** signed mismatch (not the positive part) has exact causal integral
```
(ν/2)∫₀ᵗ W_t(s) Σ_{k,i,j} δ_ij c_ij(s) ds
=(ν/2)Σ_{k,i,j}δ_ij [K_t(0,Σ)c_ij(0)+∫₀ᵗ K_t(r,Σ)s_ij(r)dr],
K_t(r,Σ)=∫_r^t W_t(s)e^(−νΣ(s−r)) ds.
```
All overlapping episodes use the original W_t (no restart). For Σ>0, 0≤νδ K_t ≤ W_t(r) δ/Σ ≤ W_t(r). At Σ=0 the derivative-based pair is zero. Since W_t(0)≤t/(4Z₀²), the absolute initial mismatch contribution is finite uniformly through any number of record episodes on a fixed finite horizon for the stated smooth decaying high-Sobolev data: ∫_k(∫|F_i(k)|di)² is finite by Fourier L¹–L² convolution of |k||û| (initial fixed norms only). Thus the initial signed mismatch history is a closed sector. Nonlinear new pair births remain with their actual signed s_ij and the attenuating rate-difference factor; no claim that their sum is bounded by the initial kinetic energy alone. The broader generic signed remainder has not been replaced by an assumed estimate.

### Broad radial exact adversarial extension
The narrower panel above is insufficient. 72 broader connected nonlocal palettes (K=3,8,16,32, six support types, three polarization/phase seeds), 360,000 screening rows, 72 maxima exact-rational replays, 28 palettes exhibit exact m/d>1/4. Maximum exact observed ratio .3331017350 (K32, very large amplitudes due common scaling to H>0). Around a moderate K3 witness the exact 729-row panel has 182 H>0,m>d/4; actual DRNAS CORE SAT model a=(-18,-18,0,-6,-1,-384), H=1692273408/25, m=57347004628975429103234133/17984841875, d=2414770655753781867/250; m/d=.33011726153. Actual four CORE queries: SAT on m>d/4, three finite UNSAT DRUP (including m>d/3 and larger thresholds on that precise panel); direct rational Fourier verification. Thus m≤d/4 is FALSE even in an actual smooth finite Fourier 3D periodic field with H>0. Remaining 3d/4−m stays positive in all tested fields, not proved for continuum. No new DNS or R³ extrapolation. Archive DRNAS-MIXED-NONLOCAL-SAT-EXACT.zip records bounded exploration and exact models/certs. None of this permits spending the already allocated ν/4 a second time.
