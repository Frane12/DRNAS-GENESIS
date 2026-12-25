# NEMESIS saved-field unified current pair audit
25 December 2026. **Numerical diagnostic on actual accepted fields; no rerun, no new evolution, no continuum proof.** All native archives are hash-verified; same parity seed and verified handoff, not independent trajectories. Current actual field reconstruction with N128 padded grid, full native retained support (max |k_i|≤31, all quadratic outputs ≤62 <64), pressure from -Δp=tr((∇u)^2), FFT gradients and Laplacian. This does not project the material force back onto the evolution's Galerkin support. For the nonpolynomial pair factors quadrature is approximate. x-mean on uniform torus grid, three fixed Cartesian displacements y=(2π/16)e_i, equal mean over the three (opposite directions give identical mean). Not full spherical angular quadrature, not annular integration, no history, no strong-sector masks. No doubling of master D3.

## Exact sampled definitions
κ=1/4,c=3/(8π), ρ=|y|, n=y/ρ, d=U−V, h=|u|u, Hpair=δh, J=Hpair·d, q=n·d, K0=ρ^-3(κI+3nnᵀ). Raw pressure P_pair=(c/3)[δ(Dh(−∇p))·K0d+Hpair·K0δ(−∇p)]. Split K0 into scalar (κ+1)I and mean-zero angular 3nnᵀ−I (both times ρ^-3). Raw signed separation C_pair=−c(1+κ)qJ/ρ⁴. For each common X direction a_i,b_i are actual endpoint gradients, m_i=(a_i+b_i)/2, B_i=a_i−b_i, S=sym(K0(Dh(U)+Dh(V))/2), b=(K0(Dh(U)−Dh(V)))m_i, z_i=B_i+S^-1 b/2. Γ_i=(D²h(U)[a_i,a_i]−D²h(V)[b_i,b_i])·K0d. Exact full common Hessian G_i=2 z_iᵀ S z_i+Γ_i−bᵀ S^-1 b/2. Sampled Mvis=−ν(c/3)∑(Γ_i−bᵀS^-1b/2), Qvis=+ν(c/3)∑2 zᵀSz. Separate full viscous endpoint force is checked against −ν(c/3)∑G_i by x-integration by parts. R=P_pair+C_pair+Mvis, net=R−Qvis. These are the signature ingredients of the present current source, not a reconstruction of actual selected R_new in the master inequality (its pressure/projectors, selection and other bounded terms differ).

## Result in time order
Each line uses 64³ x quadrature on full pressure padding N128; final row called N128 quad additionally checks nonpolynomial quadrature, not evolution refinement.

|t|native|P|C|Mvis|Qvis|R|net|
|---|---|---:|---:|---:|---:|---:|---:|
|.0381|N80 anchor|-1331.2371497|2016.1563243|-.27903109|7.32011566|684.6401435|677.3200279|
|.04945|N64|-1435.8688628|2733.7856665|-.40398345|8.76172418|1297.5128203|1288.7510961|
|.0579375|N80|-1417.0118510|3335.5848885|-.54533911|10.35488517|1918.0276984|1907.6728132|
|.0662000|N96 dt|-1331.9675172|3966.7293859|-.74012798|12.48265649|2634.0217407|2621.5390842|
|.06620625|N96 half|-1331.8819976|3967.2182522|-.74030141|12.48452180|2634.5959532|2622.1114314|
|.06620625|N128 quad|-1331.8831225|3967.2177545|-.74047073|12.48452595|2634.5941613|2622.1096353|

The full-grid final pressure scalar split is +105.4352127 and angular −1437.3183352. Signed contraction C+≈+13198.5331/C−≈−9231.3153; mixed viscosity M+≈+3.13440983/M−≈−3.87488056. Spatial average viscosity favorable but local adverse contribution in 55.216% of sampled positions/directions. Raw trio remains large positive although pressure offsets contraction. At final full quadrature full mixed Hessian reconstruction relative residual 1.64e−16; direct force −13.22497247 vs gradient −13.22499668, residual 2.421e−5; R x-quadrature 64 vs 128 relative change 6.80e−7. Native N96 dt vs half terminal times differ (6.25e−6); they are NOT matched at the same time. Gate stops retain only accepted fields, not physical turns. No continuation beyond gate. Four-endpoint sparse trapezoid on t=.0381,.04945,.0579375,.06620625 gives ∫P≈−39.175197, ∫C≈82.905339, ∫Mvis≈−.0132201, ∫Qvis≈.266817, ∫R≈43.716922; this merely describes sampled chronological trend and is not certified or converged temporal integration or actual full-shell budget. It is not a counterexample to a datum-dependent bound.

## Provenance/replay
Download each GitHub Actions artifact as github-actions-artifact-ID.zip in working directory, verify SHA256 below, run `python audit_nemesis_current_pair.py` (numpy, scipy). The script outputs each full row including three individual directions and sums. No changes to solver. Artifacts:
- 17805039912: sha256 8f29dae01181754de1fd87559e628d28df4ceb45d201953fe60b29ada7f7927c
- 17805344333: sha256 ca13013e0695359df3b5649055c01ece7c2aff91b88861f8c4d579d68d583125
- 17807639747: sha256 a4823cef116fb581516a44defdf45eda0cebbca03860a641e58a0013f009e299
- 17809852121: sha256 2df837207facc65caefd3fb75707df5db2995d8c6f82185e1ddf9b86fdda3903
- 17816160972: sha256 54a667cb02cbc3436a3a70a05299c02ed290a42b17ee6845d002d26969ec0366

No global regularity inference. The **same** instantaneous local three-source sign can be positive in an accepted full 3D state despite favorable average mixed viscosity. To test cumulative closure we still need full angular shell, actual source selectors, physical time resolution and same-history full cycle. Preserve the existing reserve ¾D3.
