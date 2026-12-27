# High–high coupled strain/pressure: angular receiving sector and exact Gram remainder
24 December 2026. **Rigorous partial closure for smooth finite-energy unforced NS on R³, ν>0. Not a global regularity proof.** All earlier signed record allocations and both moving-boundary cancellations remain; no new use of the already allocated viscous reserve.

## 1. Exact tensor decomposition before estimates
Use G=∇u, S=sym G, Ω=skew G, K=∇²p, q=tr G²=−Δp. Let u_h=P_h(t)u be the high-input portion from MIDDLE-BAND-CAUSAL-CLOSURE (real radial multiplier), and G_h=∇u_h. The residual deformation is A_h=(S_h²)^0, where ^0 denotes trace-free part. Exactly
```
A_h = C_h + U_h,
C_h = (S_h²+Ω_h²)^0/2 = (sym G_h²)^0/2,
U_h = (S_h²−Ω_h²)^0/2 = ((G_h G_h^T+G_h^T G_h)/4)^0.
```
Thus the first component is half the material velocity-gradient production in the strain equation; the second is a trace-free Gram tensor, not a pure transport or pressure term. The unprojected Gram is positive semidefinite; this does NOT give its time derivative a sign.

For two actual Fourier inputs p,q, k=p+q, amplitudes a,b with p·a=q·b=0, use the symmetrized ordered pair. Write symOut(a,b)=a⊗b+b⊗a. Omitting the common multiplier (−1/8) and subsequent trace-free projection, the exact strain-square pair is C+U where
```
C = (p·b) symOut(a,q)+(q·a) symOut(p,b),
U = (p·q) symOut(a,b)+(a·b) symOut(p,q).
```
This follows by multiplying (a⊗p+p⊗a)(b⊗q+q⊗b) and its reverse. Products with the skew-gradient analog verify C is the sym G² part and U the Gram part. The actual pressure Hessian trace-free pair is
```
K_hh^0(k;p,q) = (−k⊗k/|k|²+I/3) [−(p·b)(q·a)]
```
(up to consistent Fourier normalization), k≠0. The tensor multiplier is bounded. The R³ zero point has measure zero and on the periodic cell the pressure zero coefficient is absent. Thus C_h+K_hh^0 is the half-material strain deviation plus its pressure counterpart from the SAME velocity inputs. Keep its signs; the cross term with U_h is not discarded.

## 2. A new angular receiving sector; closed linear exposure and complete signed net recharge
Let g(p,q)=|p×q|(1/|p|+1/|q|), with zero-input limits interpreted via the original products. Incompressibility yields |p·b|≤|p×q||b|/|q| and |q·a|≤|p×q||a|/|p|; also g≤2|k| since p×q=p×k. For C_h and the selected same-pair pressure contribution,
```
|C_h(k;p,q)| + |K_hh^0(k;p,q)|
 ≤ C g(p,q)(|p|+|q|)|a||b|.
```
For any symmetric selection 0≤χ(k,p,q,s)≤1 of these HH pairs, also symmetric under conjugate reversal, whose g values at receiving k are bounded by g_max(k,s), define X_χ as the convolution of the signed C_h+K_hh^0 terms with that selection. If the pressure part has already been paid in a previous sector, select C_h only there, not the spent pressure part. No absolute values are taken within the original physical identity. By Cauchy–Schwarz, using the full E=||u||²/2 and Z=||ω||²,
```
|Xhat_χ(k)| ≤ C g_max(k,s) ||û||₂ || |p|û ||₂
            ≤ C g_max(k,s) sqrt(E Z).
```
The estimate applies to arbitrary angular/radial sub-selections and each helical sign pair. Summing the four helical possibilities gives only a fixed factor. It does NOT assume that the rate of the selected stock is negative.

Use only the leftover middle receiving mask (from the half-replaced original pressure-square ledger), AFTER the closed low receiving, high receiving and low input sectors. Set
```
R_K = R_* (M/Z₀)^(2/5)(1+L)^(2/5),
R_A = R_* (M/Z₀)^(2/3).
```
Disjoint selections: on |k|≤R_K select all C_h pairs there (include pressure only if unspent); on R_K<|k|≤R_A select pairs with g≤g_*(1+L), with fixed frequency unit g_*>0. Empty intervals contribute zero. Let X be the sum of these receiving-disjoint tensor selections, weighted by the actual middle output multiplier θ. Then
```
F_X = (1/2)||θ^(1/2) X||₂²
 ≤ C E Z [ R_K^5 + g_*² (1+L)² R_A³ ].
∫₀ᵗ w_t(s) F_X(s) ds ≤ C(u₀,ν,R_*,g_*) (1+L(t))²,
```
because w_t≤1/(4M²), R_K^5=R_*^5(M/Z₀)²(1+L)² and R_A³=R_*³(M/Z₀)²; ν∫Z≤E₀. Smooth band cutoffs with enlarged fixed constants or sharp limits give the same conclusion. This is a new bounded deformation component even with BOTH inputs high, and extends the angularly selected receiving radius from the former exponent 2/5 to 2/3. It does not bound the uncompensated Gram tensor. No assumption on support/number of active modes, no spectral truncation of the state, and no new heat expenditure.

For the previously remaining exact tensor Y=K^0+A_h, on the same middle mask split Y=X+Y_rem. Preserve all cross contractions by
```
(1/2)||θ^(1/2)Y||²
 = (1+ε^−1)F_X +(1+ε)F_rem
   − (1/2)||θ^(1/2)(√ε Y_rem−X/√ε)||², ε>0.
```
This is the same signed square accounting used for the earlier low-input component, applied only to its residual with its explicit existing coefficient. The new F_X exposure is bounded at the target quadratic-in-log-record rate; a fixed multiplier on F_rem is retained. The nonnegative square is not a new viscous resource. Never add duplicate pressure or low-input components.

## 3. Full causal evolution, helicity and rotation
For k≠0 the solenoidal helical projectors Π_k^σ=(ℙ_k+σ i k×/|k|)/2 diagonalize curl. For actual inputs of helicity σ,τ the full symmetrized generated velocity tangent is
```
N^s_k(p,q) = (τ|q|−σ|p|) Π_k^s(a×b)/2
           = −i Π_k^s[(q·a)b+(p·b)a]/2.
```
The projection includes the pressure, and both receiving helicities are retained. The exact equality yields a minimum of helical-gap and angular bounds for the same birth. Equal signed curl radii or collinearity can suppress the velocity birth; they do not automatically suppress the HH strain stock: C vanishes for collinear inputs but U can be nonzero. This is why the previous helical quartic source proof cannot simply be copied onto the complete storage.

For each projected high velocity coefficient V_p=h_p û(p), actual tangent
```
V_p′ = h_p N_p −ν |p|² V_p + h_p′ û(p),
N=ℙ(u×ω).
```
For any fixed bilinear tensor map T_{k,p,q} (including the above pressure), let F_pair=T(V_p,V_q). Its exact birth and response equation is
```
F_pair′ +ν(|p|²+|q|²)F_pair
 = T(h_p N_p+h_p′û(p),V_q)+T(V_p,h_q N_q+h_q′û(q)).
```
A symmetric moving angular/radial mask χ gives χ′F_pair as an additional term; the complementary mask gives its negative. At receiving k, splitting decay gives exactly −ν|k|² Xhat + 2ν∫χ(p·q)F_pair plus all actual births and mask motion. The signed mixed term has no fixed sign, including nearly antiparallel p,q. It is the same diffusion already in the full joint storage equation, not new heat. For output multiplier θ retain F_X′=Re∫θ Xhat*:Xhat′+ (1/2)∫θ′|Xhat|². All input and output boundary terms cancel at the **full tensor derivative** level with its complement; individual squared stocks require their cross pairings as well.

Let W_t(s)=∫_s^t w_t, W_t′=−w_t, W_t(t)=0. Thus the COMPLETE signed rate of the selected stock, including births, mixed/ordinary heat and moving masks, satisfies exactly
```
∫₀ᵗ W_t F_X′ = −W_t(0)F_X(0) + ∫₀ᵗ w_t F_X
               ≤ C (1+L(t))².
```
For sharp masks with jumps one uses the Stieltjes/product-rule version or smooth cutoffs; the boundary increments are not thrown away. This is genuine cumulative net-source control through arbitrary overlapping cycles. It is not a separate bound on the positive source or a new estimate of physical dissipation.

The remaining Gram dynamics can be written exactly using G_h from the full velocity:
```
(D_t−νΔ)G_h = V = −P_h(G²+K)+[u·∇,P_h]G+(∂_t P_h)G,
4(D_t−νΔ)U_h
 = [V G_h^T+G_h V^T+V^T G_h+G_h^T V
    −2ν Σ_j(∂_j G_h (∂_j G_h)^T+(∂_j G_h)^T ∂_j G_h)]^0.
```
This shows how strain, pressure, rotation and the actual transport commutator drive the residual anisotropic Gram. The heat square and nonlinear source are coupled; pairing trace-free Gram against the trace-free source is not universally nonpositive. This exact expression locates the still-open feedback, rather than claiming its sign or introducing a new independent reservoir.

## 4. Audit and boundary of the result
The accompanying integer/Gaussian-integer audit checks 81 actual solenoidal ordered-pair decompositions (including 11 collinear pairs, all with nonzero trace-free Gram), 79 pressure trace computations, 240 complex helical projected tangents (72 yield zero). No numerical tolerance. The collinear controls demonstrate explicitly why zero nonlinear birth does not imply zero strain stock. This is an algebraic check, not a time-evolution simulation or a certificate of a continuum solution.

The retained broad-angle/high-high Gram, pressure outside the selected region, and joint nonlinear birth/mixed cross history are OPEN. The bound just proved controls one more disjoint HH component and its whole signed net causal rate; it does not prove that the entire HH excess must leave towards closed sectors, nor J_r≤C(1+L²). The record energy lower bound remains unchanged. Keep all earlier exact closures and nonmonotone CORE regression.
