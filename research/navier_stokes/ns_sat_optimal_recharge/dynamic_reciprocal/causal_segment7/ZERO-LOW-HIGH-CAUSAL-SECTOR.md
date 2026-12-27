# Zero-mode / low-frequency storage and high receiving absorption
24 Dec 2026. **Closed continuum sector bounds and exact moving spectral budget** for smooth decaying unforced R³ NS prefixes; separate periodic mean statement. Previous full signed heat/record ledger, nonlinear counterexamples and all closed sectors preserved. No new general upper bound on the remaining generic source.

## 1. Zero mode is not a gradient reservoir
On the normalized periodic torus, K⁰ at k=0 is zero (pressure Hessian has zero mean), so the actual mean of the joint tensor is b₀=⟨B⁰⟩=⟨(S²)⁰⟩. The zero-mode storage F_{00}=|b₀|²/2 obeys
```
|b₀| ≤ C ||S||₂² ≤ C Z, F_{00}≤C Z².
b₀′ = −⟨{S,S²+Ω²+K}⁰⟩−2νΣ_l⟨((∂_l S)²)⁰⟩.
F_{00}′=b₀:b₀′.
```
The second equation follows either by averaging the joint B⁰ heat equation (pressure multiplier mean0, advection average0) or by differentiating mean A⁰ through the full material strain equation. No direct Laplacian zero-mode loss. The actual signed mixed viscosity/strain/pressure sources remain. The mean is quadratic diagnostic storage from actual S, not an independent velocity field. In the advective part, u·∇b₀=0; there is no direct transport out of the constant B⁰ part by that operator. This does not preclude actual pressure/strain relocalization.

Finite energy gives the closed raw exposure inequality ∫|b₀|dt ≤ C E₀/ν (hence duration of |b₀|≥a at most CE₀/(νa)). This does not imply a uniform-in-time raw mean, rule out spikes, or prove that every growing mean subsequently transfers to nonzero modes. What is crucial for the actual record ledger: w_t≤1/(4M²), M≥Z≥0 and M≥Z₀>0 imply
```
∫₀ᵗ w_t F_{00} ≤ C∫ Z/M ≤ C E₀/(ν Z₀).
```
Thus the entire periodic zero-mode **linear causal pressure-square action** is uniformly finite independently of record count and of any required later transfer. It is not a hidden gradient sink. On R³ a point k=0 has zero spectral measure for L² B⁰; there is no nonzero constant finite-energy B⁰ reservoir. The corresponding physical question concerns a low-frequency neighborhood, below.

An exact negative control to any blanket claim of compulsory nonlinear spectral transfer of the mean: periodic u=(a exp(−νt)cos z, a exp(−νt)sin z,0) solves unforced NS, q=0,K=0,G²=0 and u·∇B⁰=0. The tensor B⁰ has mean and ±2z modes, all decaying by the common e^(−2νt) factor; nonlinear N_B=0 from S²+Ω²=0. Thus a nonzero mean does not by itself generate new nonlinear modes. Not an example of indefinitely growing mean and no claim about arbitrary high data.

## 2. A closed low receiving pressure-square sector on R³
Let v̂(k)=|k||û(k)|. Full projected pressure gradient geometry gives a uniform Fourier amplitude bound:
```
|qhat(k)| ≤ C(v̂*v̂)(k) ≤ C Z,
|A⁰hat(k)|≤C(v̂*v̂)(k)≤C Z,
|B⁰hat(k)|≤C Z
```
by Cauchy–Schwarz and bounded pressure Hessian multiplier, no cutoff. Additionally q=∂_i∂_j(u_i u_j), so |K⁰hat(k)|≤C E₀ |k|² at small receiving k (pressure mean absent; strain square may have nonzero low coefficients). With F_lo(R)=1/2∫_{|k|≤R}|Bhat(k)|²,
```
F_lo(R)≤C R³ Z².
```
For fixed R, ∫sqrt(F_lo(R)) dt≤C R^{3/2} E₀/ν, a real finite exposure-duration statement. Let R_L(s)=R_* (M(s)/Z₀)^(1/3)(1+L(s))^(2/3), fixed base frequency R_*>0 (dimensionless record ratio). Then
```
∫₀ᵗ w_t F_lo(R_L) ≤ C R_*³/Z₀ ∫₀ᵗ Z(1+L)² dt
                  ≤ C(u₀,ν,R_*) (1+L(t))².
```
This **closes the entire low receiving portion of the linear pressure-square action** at the target quadratic-in-log-record rate. It does not impose a physical spectral truncation or force later back-transfer. If omit log factor in R_L, this gives a uniform finite bound. On a fixed periodic cell use count of modes ≤C(1+R)³ plus the zero case; analogous record bound.

## 3. Exact nonmonotone separated spectral ledger and gradient refill
f_k=|Bhat(k)|²/2, source a_k (advection, Σa=0), n_k (actual nonlinear pressure–strain), m_k (mixed viscous) as in NONMONOTONE-SHELL-CAUSAL-LEDGER.md:
```
f_k′=a_k+n_k+m_k−2ν|k|² f_k.
```
For any smooth nonincreasing cutoff θ(|k|/R(s)) with R nondecreasing, actual F_lo=Σ θ f:
```
F_lo′+2νΣ θ|k|² f=Σ θ(a+n+m)+Σ (∂_s θ)f.
```
The moving boundary contribution has exactly opposite sign in the complementary stock; it represents changing classification, not physical dissipation. Use fixed k shells to isolate physical exchanges. Integrate entire [a,b] or use actual record weights on whole history; no reset at overlapping recharges. The exact CORE witness's initial growing F₀ / falling G_B comes from positive mass-weight center |k|²≈3.118 and negative center≈5.206, followed on actual ν=.001 dynamic by a rise in positive mean |k|² and refill. This is a measured spectral redistribution, not a directional law. In particular zero-mode contribution does not have to cause the refill; the actual n_k,a_k,m_k determine it.

## 4. Correct high-frequency absorption in the existing one-budget ledger
Original pressure-square ledger: J_r+∫D dμ = A_t +4∫ w_t F₀, where A_t comprises the actual initial P and the signed terms ||Sω||²−||q||²−V₄/12−2νT1, retained unchanged. Exact heat identity F₀′+d=N+m, d=νG_B, with full nonviscous N, mixed m, and ONE already allocated quarter d/4 for the nonviscous estimate. Partially substitute only HALF of 4∫wF₀ using the actual primitive W_t:
```
J_r+∫D dμ+(3/2)ν∫ W_t G_B
 = A_t +2∫w_t F₀+2W_t(0)F₀(0)+2∫W_t(N−d/4+m).
```
This is an exact convex accounting identity, not an additional dissipation account. The already spent quarter enters the indicated N−d/4; no second use.

Define R_H²=max(R_L²,4w_t/(3ν W_t)) where W_t>0; when W_t=0 also w_t=0, no action and set R_H=R_L. Then F_hi=Σ_{|k|≥R_H} f≤G_B/(2R_H²) and pointwise
```
2 w_t F_hi ≤ (3/4)ν W_t G_B.
```
Absorb into the left of the *one partial replacement ledger*. At least (3/4)ν∫W_t G_B remains; nothing is spent twice. This closes the actual high-receiving pressure-square exposure beyond this time-dependent physical heat threshold, without requiring the instant derivative of F₀ negative. In combination with the proven low bound, the precise remaining middle receiving band is R_L<|k|<R_H if nonempty, and the actual combined source N−d/4+m still needs a signed cumulative bound. All prior physical pressure terms remain. Do not separately deduct the same whole F₀ heat term again.

On a complete nonterminal block M_n≤M≤2M_n and observation M(t)≥4M_n, prior actual record-weight estimate W_t≥w_t²/(2A), A=Cν^(−3), and w_t≥c/M_n² give R_H≤max(R_L,Cν^(−2)M_n). This identifies the active middle band from the record low radius to a physically viscous threshold of order M_n. The trivial full amplitude estimate on that band still yields possible cost Cν^(−7)M_n² c_n, not quadratic in record count. Thus no general O(1+L²) proof. The actual lower gradient/energy costs for X_n still apply to the retained fraction (constants reduced), but they are not a second heat allocation and cannot eliminate this remaining middle nonlinear source by themselves.

## 5. Independently verified extra pressure-dependent intermediate sector
Because q=∂_i∂_j(u_i u_j) exactly by incompressibility, |K⁰hat(k)|≤C min(Z,E|k|²). A⁰hat≤CZ. For ANY spectral Ω⊂{|k|≤R}, retain exact signed expansion before bounding:
```
F_{0,Ω}−(1/2)||P_Ω A⁰||₂²
 = ∫_Ω [(1/2)|K⁰hat|²+Re⟨A⁰hat,K⁰hat⟩].
```
Use K²≤CE Z |k|² and |A K|≤CEZ |k|², hence absolute value of this *combined pressure-dependent difference* ≤CEZR⁵. Set R_K=R_* (M/Z₀)^(2/5)(1+L)^(2/5); since w≤1/(4M²),
```
∫ w_t |F_{0,Ω}−(1/2)||P_Ω A⁰||₂²|
 ≤ C E₀ R_*⁵/Z₀² ∫ Z(1+L)²
 ≤ C(u₀,ν)(1+L_t)².
```
Use ONLY on the leftover receiving band R_L<|k|≤min(R_K,R_H), if nonempty, of the same half-replacement ledger. It is not a second low or high payment; the pure A⁰ exposure in this interval remains, and for k>R_K the joint unresolved midband remains. Asymptotically R_K grows faster than R_L (2/5 vs 1/3); the pressure-dependent low receiving estimate has genuinely been extended. Exact signed expansion retained, not an instantaneous sign assumption. The independently checked proof does not claim that the full intermediate band is closed.

For the periodic helical shear counterexample in §1 (unit amplitude at t=0), mean B⁰=diag(−1/24,−1/24,1/12), Fzero=1/192, F₀=1/48, nonzero (±2z) storage=1/64, G_B=1/8 at t=0. All these quadratic storage values scale e^(−4νt); the nonzero and zero proportions are exactly constant. No nonlinear refill is forced by the mean. This confirms why its actual causal record cost—not a presumed one-way transfer—is the rigorously closed part.
