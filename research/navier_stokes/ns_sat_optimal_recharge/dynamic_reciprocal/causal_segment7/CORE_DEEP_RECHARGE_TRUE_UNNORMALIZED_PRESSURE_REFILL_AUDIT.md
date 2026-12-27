# CORE: actual unnormalized pressure refill also occurs in the deep N-renewal construction

**DOKAZANO, refinement of 69d00f46467fca4e22038107c357681f5bb6823e:** the continuously active positive-pressure finite N construction can be chosen so the raw physical pressure contraction −∫ω·Hess p ω, its actual normalized form Π0, and the density-log weighted pressure Π_b each themselves decline and refill N times, together with the matched pressure store Pst and full Splus. Thus the observed repeated recharge can include actual physical pressure-input variation, not only an artificial change of external normalizing denominator. No claim sign of pressure jerk or full signed cumulative divergence. One fixed actual history per N, varying initial data across N. No new J_E/A, ¾D3.

Use exactly the two-cell steady Euler/passive packet and genuine finite-time positive-viscosity R³ transfer in 69d00... . At elliptic cell R_e(t)=cos²λ_e t+Q_e sin²λ_e t, Q_e>1, local pressure Hess +λ_e² I; at weak hyperbolic cell E(t)=exp(2λ_h t), local pressure Hess −λ_h² I. Choose a sufficiently close to1/4 (weak hyperbolic λ_h>0) so, for finite N and T_N=Nπ/λ_e,
```
E(T_N)−1 < (Q_e−1)/(8Q_e),
Q_e exp(−λ_hπ/λ_e)>1.
```
These strict choices possible as λ_h→0 and λ_e,Q_e have fixed positive finite nondegenerate limits. Set initial raw mass ratio **β=r0=λ_h²/(4λ_e² Q_e)**, m_h=η,m_e=βη. For sufficiently weak λ_h this obeys previous raw stretching positivity condition β C_e≤λ_h/4. Then log weights m_h L_h=Q,m_e L_e=r0Q can use equal L_h=L_e=Q/η, i.e. equal radii if desired (orientation frequencies/packet scalar amplitudes may differ).

Define model pressure numerator
```
N_p(t)=λ_h² E(t)−λ_e² r0 R_e(t) ≥3λ_h²/4>0.
```
At consecutive extrema t_j=jπ/λ_e, t'_j=(j+1/2)π/λ_e, t_{j+1}:
```
N_p(t'_j)−N_p(t_j)
=λ_h²(E(t'_j)−E(t_j))−λ_e²r0(Q_e−1)
< −λ_h²(Q_e−1)/(8Q_e)<0;
N_p(t_{j+1})−N_p(t'_j)
=λ_h²(E(t_{j+1})−E(t'_j))+λ_e²r0(Q_e−1)>0.
```
So strict alternating gaps already occur in **raw physical pressure model**, not solely in divided log means. The sum of actual two real packet pressure contractions before division by Z, −∫ω H_pω, approaches η N_p(t); normalized Π0 approaches η N_p/Z. This uses actual pressure Hess near stationary cells, actual passive gradients and exact transfer, no imposed pressure. Z=Z_h+O(η sup(E+r0R_e)), so choose η sufficiently small to preserve gap signs also after division (relative denominator change Oη, all finite N margins). Directional covariance accuracy and small radii preserve actual raw pressure signs and all finite gaps, relative to strict scale η>0.

The exact leading common log-density expansion in 69d00... gives actual Π_b/Q→N_p/Z (up to arbitrarily small chosen orientation errors) because β=r0 and L_h=L_e; its remainder O(1)/Q vanishes. Thus weighted pressure Π_b also has strict gaps of same direction. Prior normalized matched pressure and full storage model functions G(e_t),Fmodel(e_t) retain strict decreasing dependence on oscillating elliptic weighted ratio e_t, each with N endpoint gaps. All positive pressure branches active uniformly throughout finite reference interval. Choose sufficiently small positive actual ν and sufficiently large finite whole-space L exactly as prior; genuine normalized pressure contractions and raw per-volume pressure converge (Hessian Poisson stability, high moment convergence). Raw pressure sign/gap after multiplying by actual volume V_L positive factor unchanged. On the same single finite actual ℝ³ history,
```
Π0(t_j)>Π0(t'_j)<Π0(t_{j+1}), Π0>0 throughout,
[ZΠ0](t_j)>[ZΠ0](t'_j)<[ZΠ0](t_{j+1}),
Πb(t_j)>Πb(t'_j)<Πb(t_{j+1}), Πb>0 throughout,
Pst(t_j)>Pst(t'_j)<Pst(t_{j+1}),
Splus(t_j)>Splus(t'_j)<Splus(t_{j+1}),
χ>1 throughout (arbitrary specified deep activation by ν choice).
```
All strict differences actual, no switch deactivation. Raw unweighted pressure ZΠ0 is physical contraction, Π0/Z convention already normalized in original Π0, Π_b retains actual spatial log density, matched z additionally divides by B,c²,ν². Distinguish all, no equation between their derivatives inferred merely from endpoint signs.

The repeated raw pressure effects arise from actual changing strain/covector geometry at elliptic cell against weak growing hyperbolic gradient baseline. The underlying horizontal pressure Hess field steady in Euler reference, so raw pressure variation can arise by changing actual vorticity gradients and spatial weight, not requiring a time derivative of pressure Hess itself to be dominant. Actual positive-viscosity whole-space pressure is not exactly steady, retained via stability; no claim local jerk vanishes. To assess net jerk and cumulative price use exact original signed identity ∫ξJ_z=[ξz]+∫ξ(2+3χ+X)z−∫ξ_s z; repeated recharge cannot be assigned solely to J_z or new dissipation. This refinement does not evaluate that full net over arbitrary N, and does not provide an infinite fixed-datum realization. No energy-only uniform cap on the number of these actual finite recharges; data-dependent constants and future compensation remain possible. Global regularity remains OPEN.
