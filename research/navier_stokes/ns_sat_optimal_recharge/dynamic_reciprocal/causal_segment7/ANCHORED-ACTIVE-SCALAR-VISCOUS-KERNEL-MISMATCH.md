# Joint scalar viscosity matching: active pair kernel defect bounded
An exact finite viscosity KERNEL defect accompanying the already closed physical-radial/filtered-transport difference. It isolates the actual scalar high-pass viscosity on the active pair shells. It does NOT prove that this high-pass viscosity is negative or can be spent twice, and does not close the stock endpoint.

## 1. Exact signed difference on original full scalar receiver
For h=|u|u, Q_h=Σ D²h(u)[∂_i u,∂_i u], scalar receiver T real even self-adjoint, the exact full scalar viscosity in its stock evolution is
V(T)=ν[2⟨h,ΔT u⟩−⟨Q_h,T u⟩].
All prior source, pressure and stock conventions remain. The original physical scalar kernel K_j=χ_jρ^-3, m_j=∫K_j, T_j=m_j I−K_j*. Comparable receiver T_mid,j=T_j(Π_K−Π_Λ) with exact smooth adaptive upper cutoff K and fixed low cutoff Λ as before. By linearity,
V(T_j)−V(T_mid,j)=V(T_j(I−Π_K))+V(T_jΠ_Λ).
The last low receiving viscosity is already uniformly bounded by actual aggregate critical low-receiver proof, even under further shell-only indicators: aggregate symbol min(k²,k^-2) persists by absolute shell envelope; no time derivatives of these selectors in this force estimate. No new credit.

Let π_K=K³π(Ky) fixed smooth lowpass kernel. Define A_j=K_j*π_K−K_j. Exact operator identity
T_j(I−Π_K)=m_j(I−Π_K)+A_j*.
This uses original physical K_j and the same adaptive receiver as transport matching, not an independent pressure kernel. Thus
V(T_j)−V(T_mid,j)=m_j V(I−Π_K)+V(A_j*)+V(T_jΠ_Λ).
Original scalar coefficient 2(c/3)(κ+1) and bounded exterior ζ_j remain as in master.

## 2. Uniform absolute active-pair KERNEL viscosity defect
On original remaining pair shells r_j>R_pair the actual geometry gives Kr_j≥c s_j^-δ, since d_eff≤C r_j as proved earlier. By Plancherel, cutoff ψ(k/K)=1 at low frequencies and smooth annular K_j,
||A_j||₂≤C_N r_j^-3/2 (Kr_j)^−N,
||Δ A_j||₂≤C_N r_j^-7/2 (Kr_j)^−N
for every fixed integer N≥1 (higher derivatives on original smooth scaled K_j cost r_j^-N). No incomplete approximation of kernel; this is exact multiplier difference.

Move Δ onto the convolution kernel and use E finite, ||h||₁=2E, ||Q_h||₁≤C Z (bounded weak D²h with same regularization). Then
|V(A_j*)|≤ Cν [E^(3/2)||Δ A_j||₂ +√E Z ||A_j||₂].
Choose Nδ>7/2. Shell sum finite uniformly active record history, integrate using finite upper time horizon and ∫Z≤E0/ν. This proves a new exact finite viscosity defect on the SAME active pair shells where the smooth transport kernel mismatch was proved. No assumption on sign or dynamics of remaining high-pass term, no projection Lp assertion, no D3 allocation.

## 3. What remains of common viscosity
The actual high-pass scalar receiver I−Π_K is an increment operator with kernel π_K:
V(I−Π_K)=−ν∫∫π_K(y)[δ(∇h):δ(∇u)+(1/2) δQ_h·d] dXdy.
For compact Fourier lowpass profile, π_K need not be nonnegative; even for positive heat kernel, pair J=δh·δu is not jointly convex (scalar same-sign example J=(U+V)(U−V)²). Thus one cannot declare this viscosity nonpositive from spectral positivity or re-use old physical common viscosity square. Actual coincident matrix P_h, C_h and curvature are retained. The earlier full physical common-square allocation was on K0 and other exact masks, not on this transformed scalar high-pass kernel. Any cancellation/absorption here needs the precise leftover square and coercive net stock, not an independent extra D3.

Direct tail estimates illustrate exact unresolved powers:
|V(I−Π_K)|≤Cν[K^-1 Z^(3/4) A2^(3/4)+K^-2 Z^(1/4) A2^(5/4)],
using high receiver u H² tails, ∇h₂≤C Z^(3/4)A2^(1/4), Q_h₂≤C Z^(1/4)A2^(3/4), and bounded smooth multiplier supported ≥K. These not uniform in current clocks on general recovery cap. For example algebraic A2∼Z²∼Q² gives d∼Q^-1, fixed shell K∼Q, first envelope Q^(5/4), not implied integrable by ∫Z. This is not a fluid counterexample. An independently proved deeper high receiver Sobolev-tail estimate may bound the part K≥Q^(1+ε), but no such estimate is assumed in this note; low/recovery branch still needs actual control.

Inactive pair shells r_j≤R_pair have pressure/transport bounds from earlier work, but their FULL original scalar viscosity was not thereby paid; this note does not extend the active kernel defect to them or erase remaining square. The actual scalar comparable stock endpoint/coercivity also remains open (global Hessian audit warns removing full scalar stock can lose Y). Thus this is a partial exact matching and finite active viscosity defect, not whole comparable scalar joint closure. Other masks, nonhomogeneous pressure, geometry/mixed obligations remain. Single reserved ¾D3 whole.