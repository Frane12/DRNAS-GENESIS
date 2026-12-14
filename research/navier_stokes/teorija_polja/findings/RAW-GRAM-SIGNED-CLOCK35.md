# RAW-GRAM-SIGNED-CLOCK35 — five-factor heat clock and signed time normal form

14.12.2026. Targeted integration of GRAM-UV34, GRAM-TRIAD33, GRAM-EXCHANGE32, MOMENT-GRAM31 and the inherited FIXED-HIT14/TERMINAL chain. Smooth real solenoidal unforced Navier–Stokes on R³, ν>0, sufficient decay and regularity on smooth prefixes, physical L² and unitary Fourier. Normalized periodic Fourier–Galerkin tests are separate. General R³ OPEN; no bibliographic novelty claim.

## 1. Exact quintic clock from full NS
Fix M≤B/2 and U≥2B, let A=−Δ, C=curl, N(u)=Π(u×Cu), and write F(u)=S_mid(u)=<Gbar_B(u),N(P_{>M}u)>−<P_{>U}Gbar_B(u),N(P_{>U}u)> as in UV34. Gbar uses the full field's actual signed curl measure, so it is cubic in u, and F is a homogeneous quintic functional over real fields. All masks and cutoffs remain fixed within each trajectory interval. In the cyclic signed-triad expansion each term contains three helical amplitudes at a closed triad k1+k2+k3=0 and the quadratic spectator |û_σ(b)|² of the Gram weight. Under linear heat evolution H_a=e^(−νaA) each such monomial is multiplied by exp(−νa L5), L5=p²+q²+r²+2|b|². The factor 2|b|² is essential: freezing the Gram measure would omit two evolving factors. All retained terms have M<min(p,q,r)≤U, max(p,q,r)>B and |b|>B. The triangle inequality in squared form p²+q²≥r²/2 for sorted radii gives L5≥(7/2)B². No assumed sign or phase decorrelation.

## 2. Finite heat primitive and exact signed integration
For ℓ>0 define Φ_ℓ(u)=∫₀^ℓ F(H_a u) da. This inserts the exact factor (1−exp(−νℓ L5))/(ν L5) on each quintic monomial. The nonlinear direction is the full N(u), not N(H_a u). On a smooth NS prefix,

  dΦ_ℓ(u(t))/dt = −F(u)+F(H_ℓ u)+C_ℓ(u),
  C_ℓ(u)=DΦ_ℓ(u)[N(u)]=∫₀^ℓ DF(H_a u)[H_a N(u)] da.

Proof: differentiate through the fixed heat semigroup; the viscous direction is the derivative with respect to a, hence its integral is the difference of the two endpoints. The Fréchet derivative acts on both the quadratic spectator and the three helical legs (five insertions). C_ℓ is homogeneous of degree six. Thus exactly

  ∫_s^T F(u)dt=Φ_ℓ(u(s))−Φ_ℓ(u(T))+∫_s^T F(H_ℓ u)dt+∫_s^T C_ℓ(u)dt.

This keeps all actual signs and does not add a separate viscosity budget to UV34. ℓ is constant in time on each interval, even if chosen as a function of K. No claim that either the primitive or the sextic term is small separately.

## 3. Analytic magnitude bounds
Let a_u(ξ)=Σ_σ|û_σ(ξ)|, a_N=Σ_σ|Nhat_σ|, c_F=(2π)^(-3/2), A_u=c_F∫_{M<r≤U}r a_u, A_N defined similarly. Write m_B=∫_{r>B}|û|², m_t=∫_{r>B/2}|û|², D_B=∫_{r>B}r²|û|², J_B=∫_{r>B/2}(sqrt(m_B)r+sqrt(D_B))² a_u². UV34 gives |F|≤18 A_u J_B≤144 A_u m_t D_{B/2}. Applying the same absolute convolution estimate with the heat factor to each quintic monomial yields

  |F(H_ℓ u)|≤exp(−(7/2)ν B²ℓ) 18 A_u J_B.

For a single spectator b, TRIAD33's coefficient proof with a unit point mass gives |kernel|≤9p(r+|b|)². The heat denominator satisfies (r+|b|)²≤(3/2)(r²+2|b|²)≤(3/2)L5. Sorted-triad convolution, summing helicities and Cauchy in the two larger legs (both >B/2), therefore yields

  |Φ_ℓ(u)|≤(27/(2ν)) A_u m_B ∫_{r>B/2}a_u²≤(27/ν)A_u m_B m_t.

For completeness define V_u=∫_{r>B/2}a_u², V_N=∫_{r>B/2}a_N² and B_uN=∫_{r>B}Σ_σ|û_σ||Nhat_σ|. The five insertions and the same denominator bound give

  |C_ℓ(u)|≤(27/(2ν))[2 B_uN A_u V_u+m_B A_N V_u+2m_B A_u sqrt(V_u V_N)].

The first summand accounts for the two spectator insertions, the second for the smallest triad leg, the third for the other two legs. These are conservative upper bounds, not decay estimates for arbitrary trajectories. All formulas extend to normalized periodic Fourier sums with c_F=1 separately. No physical R³ Sobolev constant is transferred to a normalized lattice.

## 4. Elimination of the heat remainder at a hypothetical first hit
Inherit UV34/FIXED-HIT14 conditions, one fixed solution, fixed smooth start s, hypothetical finite endpoint T*, T_K→T*, H_K≤h_* up to its first hit T_K, B_K proportional to K^(4/9), M_K growing slowly as in GRAM32, U=K. The first-hit threshold includes the smallness needed for absorption of S_uv. UV34 gives liminf ∫_s^{T_K} F≥4ν²h_*/S² where S is the product of the physical homogeneous Sobolev constants used in CURL-DEFECT30. Fix a dimensional reference K0>0 and take ℓ_K=log(K/K0)/(ν B_K²) for K>K0. Then the heat factor is (K/K0)^(-7/2). UV34's weighted Cauchy yields A_u≤sqrt(3/2)sqrt(h_*)K²/π. Since m_t≤2E(s) and ∫_s^{T_K}D≤E(s)/ν, the integral of |F(H_{ℓ_K}u)| is O(K^(-3/2)) with fixed dimensional parameters and tends to zero. At fixed smooth s the gradient Fourier L¹ norm is finite and the L² tails vanish, hence Φ_{ℓ_K}(u(s))→0 by §3. Therefore a hypothetical finite endpoint necessarily satisfies

  liminf_K [−Φ_{ℓ_K}(u(T_K))+∫_s^{T_K} C_{ℓ_K}(u(t))dt] ≥ 4ν²h_*/S².

A strict upper gap for the combined signed expression excludes that endpoint under the inherited premises. The final primitive and sextic correction have NOT been uniformly bounded below the threshold. In particular the elementary energy law does not control the magnitude bound for C_ℓ. This is a new conditional normal form, not a proof of global regularity.

## 5. Executed tests and limits
Actual full retained rotational Fourier–Galerkin RK4 solver inherited unchanged from UV34/GRAM33/GRAM32/GRAM31/DEFECT30/FORCE27. Normalized T³, ν=.02, M=1,B=2,U=4, ℓ=12.5; strict component 3|mode_i|<n dealiasing. Five completed configurations, all previously used initial families: multiscale seed41632, n24 dt=.005 T=.02; matched short T=.01 n32 and n24 dt=.005 and n24 dt=.0025; broad seed41634 n24 dt=.005 T=.01. A longer n32 attempt and an initial batched refinement exceeded the tool timeout, were not counted; final separate runs completed. 61 completed RK stage evaluations, each with full nonlinear operator and composite 6-point Gauss–Legendre heat quadrature on five panels (30 nodes); endpoint checks with 10-point quadrature and independent centered directional differences. Exact scalar checks: 2000 closed integer triangle rate inequalities and 2000 rational denominator-square identities, all pass. Not proof by sampling.

Maximum clock ledger defect 2.582803e−9; independent heat derivative integral defect 2.620127e−14; centered directional derivative defect 7.007728e−9; 6→10 heat quadrature maximum difference 4.638966e−6 (broad control), ≤3.387046e−8 in multiscale cases. All stage magnitude checks pass; max primitive/cap 6.219831e−6, max correction/cap 2.723202e−5. Magnitude caps remain loose. Fine short multiscale24 clock ledger defect 7.84116e−11. At matched T=.01, source integral 24³→32³ difference 4.275149e−8; dt halving on 24³ difference 1.641952e−10. Max Q4 edge on multiscale 6.345391e−5, broad24 .004975855 FAILS .001 diagnostic; broad is a negative resolution control, no convergence claim. Sampled-stage quadrature, not interval/continuum enclosure.

Representative multiscale32 at T=.01: ∫F=.00311014949000515, ΔΦ=−.252016742869180, ∫F(H_ℓu)=−3.12687583195e−9, ∫C=.255126897047971 (spectator .000287857672984, legs .254839039374987). The correction is far larger than the net signed source; cancellation with the endpoint is essential. On longer multiscale24, ∫F=.00993550730569 versus ∫C=.506880212171; no universal small-correction assertion. All parameters selected autonomously. No new R³ DNS, native CORE binary dispatch, proof-ledger admission or independent peer review. Next: retain joint signed terminal/correction expression and derive a scale-resolved bound on the six-factor insertions.

## 6. Reproduction
Run `python exact35.py` and `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check35.py` (or specify cases 0..4). Existing sibling modules are imported unchanged in the repository; local archive includes the parent hierarchy. Full results part0..4.json and summary.json. A separate GitHub Actions replay uses the same full retained periodic solver, not a native CORE proof or R³ certificate.
