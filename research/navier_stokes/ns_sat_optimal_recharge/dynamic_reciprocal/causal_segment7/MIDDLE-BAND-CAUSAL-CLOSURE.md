# Middle-band signed causal ledger and removal of low-input deformation
24 Dec 2026. **Partial rigorous closure on R³, not global regularity.** Remain on the same causal ledger, retain all previous sectors and the pinned CORE nonmonotone regression. Smooth finite-energy solutions, on any compact interval of their smooth existence; sufficient regularity/decay for the indicated Fourier identities and integration by parts. Constants below may depend on the complete initial datum, ν>0 and fixed frequency units, never on a spectral discretization or record count.

## 1. Complete signed moving-band equation

Write G=∇u, S=sym G, Ω=skew G, K=∇²p, q=tr G²=-Δp, A=(S²)^0, B=K^0+A, F₀=||B||₂²/2. Superscript 0 denotes trace-free part and {X,Y}=XY+YX. For full incompressible NS, D_t=∂t+u·∇,
```
(D_t−νΔ)S = −T,              T=S²+Ω²+K,
(D_t−νΔ)A = −{S,T}^0 − 2νΣ_j((∂_j S)²)^0.
```
K^0 = mathcal T q, with mathcal T=(∇²−IΔ/3)(−Δ)^−1. Use the already derived full joint B equation (D_t−νΔ)B=N_B+M_B, keeping the complete pressure commutator and all mixed diffusion terms. In particular S^2, Ω^2 (including vorticity direction), and K are from one velocity field, not prescribed independently.

Let θ_L, θ_H be smooth low-pass multipliers (0≤θ_L≤θ_H≤1) with θ_mid=θ_H−θ_L; the movement may depend on the running record M, and H threshold may also depend on observation time t. Define θ_hi=1−θ_H. At fixed t, each smooth time-dependent choice is admissible, with a.e. derivative; for sharp radial cutoffs interpret the boundary terms in distribution/approximation, not as absent. Let f=|Bhat|²/2, a=−Re(Bhat*:widehat{u·∇B}), n=Re(Bhat*:Nhat_B), m=Re(Bhat*:Mhat_B).
```
F_j=∫θ_j f,
F_j′ + 2ν∫θ_j |k|² f = ∫θ_j(a+n+m) + ∫θ_j′ f.
```
The three motion terms sum exactly to zero, as do the three integrated advection transfers. The transport restricted to a band generally does not vanish. The physical gradient reserve of that band is G_j=2∫θ_j|k|²f; if supported above R_L, G_j≥2R_L²F_j. This uses the very same heat sink νG_B, not a second payment. On a causal history, with W=W_t and W′=−w_t, integrate this identity against W: [W F_j]_0^t+∫w_t F_j+∫WνG_j=∫W[∫θ_j(a+n+m)+∫θ_j′f]. In particular the middle's weighted boundary transfer cancels that of the adjoining bands in the common ledger even if they move repeatedly; it cannot be dropped from a band-specific estimate.

One scalar trace-free component need not monotonically fall. The old exact CORE witness F₀′>0,G_B′<0 remains a mandatory constraint. A positive middle stock has a nonzero gradient floor, but the floor alone is not a proof of cumulative heat domination or mandatory transfer.

## 2. New closed low-INPUT deformation sector (different from low receiving outputs)
The prior low/high receiving-mask result did not distinguish the internal convolution frequencies. For any input cutoff r, let S_l=Q_r S with a real smooth Fourier low-pass multiplier supported |k|≤2r, equal to one for |k|≤r, and S_h=S−S_l. Set
```
X=(S_l²+S_l S_h+S_h S_l)^0 = A−(S_h²)^0,
Y=K^0+(S_h²)^0,       B=X+Y.
```
Thus every deformation quadratic pair with at least one low input is in X (using the exact partition weights); no output-frequency restriction. In particular this removes true nonlocal low-high strain products even when the receiving frequency is very large. Orthogonal trace removal is contractive. Full velocity energy and enstrophy imply by Fourier Cauchy–Schwarz
```
||S_l||∞ ≤ C r^(5/2) E^(1/2),  ||S_l||₂+||S_h||₂ ≤ C Z^(1/2),
||X||₂² ≤ C r^5 E Z.
```
Proof of first inequality: ∫_{|k|≤2r}|k||û(k)|dk≤(∫_{|k|≤2r}|k|²dk)^(1/2)||û||₂. This is the scale exponent 5 in dimension 3; no assumptions on alignment or pressure. For r=r_* (M/Z₀)^(2/5)(1+L)^(2/5), any measurable receiving multiplier 0≤θ≤1, and F_X=||θ^(1/2)X||²/2,
```
∫₀ᵗ w_t F_X ≤ C(r_*,Z₀) E₀ ∫₀ᵗ Z(1+L)²
              ≤ C(u₀,ν,r_*)(1+L(t))².
```
This uses the original kinetic energy balance exactly once as a time budget; no pressure or mixed-gradient debit. The energy clock can be reused as a mathematical upper bound on a sum by collecting constants, not as multiple physically spent heat terms. Constants apply on the continuum, not a finite Fourier grid.

Preserve X–Y signed interference by the exact completed square, for any fixed ε>0 and any θ:
```
F_B,θ = (1+1/ε) F_X,θ +(1+ε)F_Y,θ
        − 1/2||θ^(1/2)(√ε Y−X/√ε)||₂².
```
There is no assertion that the interference itself has a favorable sign. Choose ε=1 for a factor 2 on the remaining stock, or a smaller fixed ε with explicit larger low-input constant. In the previous half-replacement heat ledger use this **only on the remaining middle 2∫w_t F_B,mid**, leaving the already controlled low/high receiving sectors and their single reserved heat debit untouched. Subdivide further if using the previous pressure-dependent low receiving estimate: keep its signed pressure cross once, not as a second independent credit. In either bookkeeping option the new low-input exposure is quadratic in log-record count; the hard remaining middle receives K^0+(S_h²)^0, and the original full joint nonlinear source remains. The factor 1+ε is on the unresolved stock only; the completed square may be retained rather than discarded. This is a true additional frequency restriction of the open deformation interaction, not a replacement claim of regularity.

## 3. Full material evolution of the split; causal integrated net source for X

For time-dependent Q_r, put P_h=I−Q_r. Direct differentiation, with the full material transport rather than prescribing an independent high strain dynamics, yields
```
(D_t−νΔ) S_h = U_h
 U_h = −P_h T + [u·∇,P_h] S + (∂_t P_h) S.
(D_t−νΔ)(S_h²)^0 = {S_h,U_h}^0 − 2νΣ_j((∂_j S_h)²)^0.
(D_t−νΔ) X = −{S,T}^0 − 2νΣ_j((∂_j S)²)^0
              − {S_h,U_h}^0 + 2νΣ_j((∂_j S_h)²)^0.
```
Y inherits the complete projected pressure material equation plus the high-strain equation. Their sum recovers the original B PDE exactly, including both commutators and cancelling input-cutoff motion. The output cutoff motion is separate from this input movement, retained via §1. At all frequencies, f_B=f_X+f_Y+Re Xhat*:Yhat; the derivative includes both cross pairings X:Y_t and Y:X_t. Thus pressure–deformation, rotation, and geometry are physically coupled in the split, not termwise estimates of independently evolving pieces.

There is also a genuine signed bound on the **net** low-input causal recharge. For F_X,θ with the moving output middle mask and actual X equation above, the entire signed source minus its heat, *including both input and output motion*, equals F_X,θ′. Consequently for W_t(t)=0,
```
∫₀ᵗ W_t F_X,θ′ = −W_t(0)F_X,θ(0)+∫₀ᵗ w_t F_X,θ
                 ≤ C(u₀,ν)(1+L(t))².
```
No assumption on number/overlap/direction of refill episodes. This bound is a mathematical accounting of the complete X-stock net change; its heat is not an available second B-gradient reserve. The cross and Y balance are still required; none of the signed individual nonlinear terms is claimed bounded separately. The bound is derived from actual norms and full equations, not an open replacement lemma.

## 4. Limits and exact finite regression

The residual high-high input interactions can both feed and deplete the moving middle. The estimate has removed low inputs through r~M^(2/5)(1+L)^(2/5), not all of the high-high band. No proof that the residual cumulative J_r exceeds or stays below a given rate; no proof that every positive injection eventually returns. The existing required lower bound for each actual record c_n ΔJ_r,n≥ν(log2)^2/4 and its superquadratic consequence remain unchanged. The new closed component does not give the needed upper bound on the complete J_r. Remain open: high-high strain together with pressure and joint nonlinear/mixed source in the partial heat replacement. No new episode-count assumption.

The accompanying middle_band_exact.py reuses the SHA-pinned rational CORE witness to check the full material S_h and A_h tangent, input-cutoff derivative, output-moving partition, one heat, and signed completed square, without numerical tolerances or solver substitution. Its finite-mode algebraic check is not a continuum certificate.
