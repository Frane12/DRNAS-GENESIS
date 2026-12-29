# DRNAS 4.1 — source-dependent phase feedback, new-mode activation and self-consistency

Research-only. Reference systems 4.0.1 main 810ae72 and independent MIX audit 8e127de. Full pressure; no artificial forces or assumed decoherence. Every positive and negative signed term retained. Three different mathematical decompositions must not be added as independent physical budgets. ¾D3 untouched.

## 1. Exact triad source dynamics (whole-space or periodic Fourier conventions)

Use L=-Δ, N=-P G, G=(u·∇)u, v=u_t=N−νLu. On a periodic lattice take a directed triad k=p+q and c=conj(û_k)·P_k[(û_p·q)û_q]. The real energy transfer is 2 Im c (because N_k=-i P_k convolution). For enstrophy multiply by |k|². Sum ordered donors, or merge both orders first with the same convention throughout. Complete conjugate pairs and full signed sums preserve reality and energy cancellation. For the whole space use the corresponding convolution integrals if all are integrable.

The differential of c in any direction h has exactly three terms, perturbing receiving velocity, first donor, and second donor. On the full solenoidal tangent use v in all three. Decompose v=h_C+h_p+h_ν with h_C=-G, h_p=-∇p, h_ν=-νLu. Keep P_k in the trilinear test even for the separate nonsolenoidal directions. The three directional contractions add exactly; the split by source depends on the specified extension off the solenoidal manifold. Do not equate its pressure sign with the different material Hessian contraction.

In particular derivative in the viscous direction is
c'_ν=-ν(|k|²+|p|²+|q|²)c.
For c≠0, writing c=a e^(iθ), a'=Re(conj(c)c')/a and θ'=Im(conj(c)c')/a². Thus direct viscosity of a single triad acts on the amplitude and not its phase. Nonlinear geometry/pressure can rotate phase and create donors. Viscosity can still change aggregate phase by selectively reweighting various triads; its indirect effect through u history remains.

The exact derivative of signed transfer at nonzero c is
2 Im c' = 2 a' sinθ + 2a θ' cosθ.
Use Cartesian form c' and keep c=0 branch as its own true activation term. Do not set its derivative to zero. At an isolated activation c may vanish while c' is nonzero. Near a numerical zero we assign the full c' to unresolved/near-zero channel and preserve the signed total; do not divide by tiny c.

For a fixed receiving/donor grouping, define a signed transfer S, total complex amplitude A=Σ2w|c|, utilization η=Σ2w|Im c|/A, and sign cancellation χ=S/Σ2w|Im c| when denominators positive, so S=Aηχ, 0≤η≤1, |χ|≤1. This avoids assigning a physical phase orientation to the arbitrary choice of representatives of conjugate triads. w≥0; if a weight is signed, incorporate sign into c first and freeze the grouping. Individual phase transfer invariant under spatial translation; pressure deformation and mean advection need their actual frame. Changes of group or mask require explicit boundary terms. Only signed total is invariant under regrouping; amplitude/phase splits are not additive after changing grouping.

For a fixed complex phase convention the pairwise coherence deficit A0²−|Σc|²=2Σ_{i<j} a_i a_j(1−cos(θ_i−θ_j)). Under direct viscosity its derivative is −2Σ(λ_i+λ_j)a_i a_j(1−cosΔθ)≤0, λ_i=νΣtriad rho², but this is an *absolute* deficit, not normalized coherence. For r_i=a_i/A0, m=Σr_i exp(iθ_i), direct viscous contribution to (|m|²)' is −2Re(conj(m)[Σr_i λ_i exp(iθ_i)−(Σr_i λ_i)m]). It is a covariance with no fixed sign. No assumed global angular monotonicity.

## 2. CORE exact trilinear differential on the 4.0.1 phase twins

Run phase_pair.py (uses the exact Gaussian-rational phase pair from mix_curvature/core_phase_exact.py; no search, no spectral truncation). Exact source-specific amplitude, phase rotation, new donor, new receiver and geometric-zero sums, per directed triad. Active amplitude and phase-use metrics evaluated numerically; all signed derivatives exact rational. All triad sums equal direct 2P and (2P)' exactly and direct viscous phase/new activation terms exactly zero.

On new NEMESIS twin both P=7/20, A=1.1, η=1, χ=7/11 (same initial scalar signed and amplitude/phase summaries). Z''=+14.864608... versus −3.135392..., difference exactly −18. Both active convection-amplitude derivative +3.465 and identical viscous amplitude derivative −.0609128041; active phase rotation zero.

| Source in (2P)' | plus | minus | difference |
|---|---:|---:|---:|
| Convection new donors | −84.12 | −90.12 | −6 |
| Convection new receivers | +68.78 | +52.78 | −16 |
| Pressure new donors | +26.8738655462 | +30.8738655462 | +4 |
| Active terms (same) | | | 0 |

All −18 comes from **birth/activation of previously zero triads**, not from rotation of the already active triads. This identifies a missing sector for a predictor that only evolves the phases of current active modes. Earlier PDF twin delta +7 similarly from activation (convection +17, pressure −10). Neither initial phase-alignment scalar nor fixed phase-only state determines the development. The directions are for the specific projected triad extension; compare 4.0.1's RAW directional extension only via total.

## 3. Grouped source phase diagnostics on actual MIX fields

For affordable computation define N_s as actual donor-block interaction (LL, HH, LH+HL) after Leray, fixed cutoff. Modal c_sk=conj(û_k)·N_sk, signed transfer uses Re c, not Im (−i already in N). Derivative c'_s=conj(v_k)·N_sk+conj(û_k)·N'_sk; N'_s differentiates both donor factors in same native discrete operator. More detailed amplitude/polarization/phase factorization:
B_s=Σ w ||û_k||||N_sk||, A_s=Σw|c_sk|, P_s=Σw Re c_sk, P_s=B_s (A_s/B_s)(P_s/A_s). Here A/B detects vector polarization alignment, P/A phase alignment including cancellation. At c=0 maintain the entire derivative in zero branch; at near zero use explicit recorded arithmetic cutoff only for allocation, never deleting any signed rate. For grouped c direct viscosity may rotate the summed phase by differential donor attenuation, even though no single triad does.

On independent MIX 4.0.1 replay N64 (saved states at t=0,.4, high resolution checks in mix_curvature), grouping rho<2. At t=0 all grouped contractions zero to roundoff but P'=1.2539911014, all meaningful derivative in new/zero-near activation: mixed convection .03963535, pressure .47845535; HH convection .11890606, pressure .61699433. This is the birth of future source from full dynamics, not an already existing source changing its phase. At .4 P=.3389185449, P'=.4944137642; mixed P=.16260417 with alignment .06150, HH P=.17633337 with alignment .39724. Full grouped data and arithmetic threshold controls 1e-12/1e-14 relative to a common donor norm saved. Different groupings produce different allocations; exact signed sum unchanged. Code uses native Galerkin tangents (finite periodic model) and fixed masks; previous H² control and full tangent leakage remain distinct.

## 4. Real N160 native MAC: source amplitudes and phase response

Original public raw MIX archive SHA256 9d191c1ed6100b7e6e0b3cf72d3cf623875b337f61883dfe9a9ca06abaaa4c4a, 334939992 bytes. Replay original MAC definitions inspected in user-provided research package; no future field used for derivative at lock. N160, ν=.004, periodic spatial means, discrete λ=Σ(2 sin(k_i h/2)/h)², phase-shifted MAC projection, rFFT multiplicity, receive weights w=2λ W, donor width rho<16 fixed. At actual native step573/t=1.6320806768, total 2P=20.55583036, A=47.08213549, B=63.10274094, polarization .74611871 and signed phase .43659512. Exact numerical allocation:
(2P)' = +22.73100312 amplitude −12.13461791 phase = +10.59638521.
Phase reaction offsets 53.38% of amplitude drive at this state, not an imposed sign. Different donors:
- LL→H: coherence .843622; derivative +5.091218 = +5.578404 −.487186.
- mixed→H: coherence .191197; derivative +4.562242 = +7.058182 −2.495939.
- mixed→L: coherence −.706982; derivative −3.153524 = −3.16173 +.008206.
- HH→H: coherence .085188; derivative +.164335 = +.191312 −.026977.
- Low receiver full P' .778590 = +9.375852 −8.597262; high receiver +9.817795 = +13.355151 −3.537356.
At adjacent actual step574 total P'=+10.57380318 = +22.61282209 −12.03901891, coherence .43637057. Both total and source decomposition exact as floating point diagnostics; total phase allocation is *not* sum of separate donor phase allocations (nonlinear normalizations after grouping), only signed derivative sums add. Raw archive only has 5 complete captured fields and no raw 3D field at t≈2.91 turn. Cannot claim actual modal phase path at that unsaved time. Native versus continuum centered tangent discrepancy retained; no continuum pass.

N160 report's long polynomial error at t≈2.91 is +16.65415 in 2P. The report's *raw* directional pressure error negative, viscous directional error positive, native MAC residual error large. In particular at first combined warning t=2.31856, derivative without discrete residual almost vanishes (−.05951 vs full −4.97006). Do not attribute entire error solely to phase. Native discrete result is a causal diagnostic of this particular archived path, not general predictive validation. Source package analysis was retrospective.

## 5. New blind predictor — phase-only improvement is insufficient

Separate independent periodic seed 20261230 and 8 different Fourier mode pairs, U0=1, ν=P0/(2A2)=.000182961954895. Locked before future evolution, SHA256 fe7133bfea98f8015d281d8f2d83c2a343264ade96426ae976442a7f7d3eec4b. Per-mode phase frequency ω=Im<N,N'>/(||N||²+1e−8 max||N||²), phase-rotated fourth-order source jet integrated through heat Duhamel; plain (ω=0) and scalar quartic Z' exact initial coefficients fixed comparators. No clips activated. T=.6. All numerical lanes observed no downward crossing, as predicted. Actual N48 Z'=.8617944551; scalar .8473657212 (1.6743% relative), plain heat 1.049391645 (21.7682%), phase-rotated .994184489 (15.3621%). Spatial H² N36/N48 at .6=.0012229 -> FAIL; pass only through .2 (4.66e−7); dt/2 N24 final 3.15e−10. No interval Taylor remainder. At accepted spatial sample .2 relative rates phase .77825%, plain .01163%, scalar .02359%.

For B=Σrho²||û||||N|| and κ=P/B, exact difference ΔP=(B_pred−B_actual)κ_actual+B_pred(κ_pred−κ_actual). Actual B=1.91700459946, κ=.22586693556, P=.43298795433. Phase prediction B=2.21374559207, κ=.22552148348, P=.49924718997; ΔP amplitude +.06702397866, coherence −.00076474302, combined defect 4.23e−18. Plain B=2.00606161536, κ=.26262735576; ΔP amplitude +.02011503527, coherence +.07374366793. Phase correction improves coherence but worsens amplitude enough to lose to scalar. Relative closure residual .76998 (phase), .70569 (plain). Source prediction did not preserve N=N(u) sufficiently. This is a useful blind FAIL, not grounds to fit phase law after seeing data. Locked code/JSON/results included.

## 6. Predictive certificate from full closure residual (new exact conditional inequality)

Let a smooth divergence-free predictor ~ u be fixed solely from past data on [0,T], same mean as true u on torus. Compute r=~ u_t+νL~ u−B(~ u,~ u), B(a,b)=−P[(a·∇)b]. On common smooth prefix e=u−~ u satisfies e_t+νLe=B(~ u,e)+B(e,~ u)+B(e,e)−r. L² test gives d/dt ||e||₂≤||∇~ u||∞||e||₂+||r||₂, hence integral Grönwall bound depending only on predictor and initial error. No future measurements needed.

A rate certificate needs more than L² or H¹. Fix positive inverse reference length kappa, H^m norm ||(kappa²+L)^(m/2)·||₂. By H² Sobolev product and Leray, ||B(a,b)||H¹≤C ||a||H²||b||H² with C depending on domain and kappa (not future u). Set E2=||e||H²², M=||~ u||H², R=||r||H¹. Pair error equation in H² using H³/H¹ duality; ||e||H³²=kappa² E2+||∇e||H²². Young then gives
E2'≤2ν kappa² E2+ν^-1||B(~ u,e)+B(e,~ u)+B(e,e)−r||H¹²
≤ (2ν kappa²+12C² M²/ν)E2+(3C²/ν)E2²+3R²/ν.
A scalar majorant b with same RHS and b(0)≥E2(0) controls E2 on every common prefix while finite; if b stays finite to T and ~ u is H² bounded, standard local continuation extends the actual strong solution there. This is an a posteriori bound with certified input norms/time envelopes, not a proof independent of the predictor; majorant may fail or blow up even on regular flows. Error dissipation not credited to original physical budget.

For an actual rate sign, compute Y_NS(~ u)=2< L~ u,N(~ u)>−2ν||L~ u||² (not just derivative of predictor's own Z). With δ=sqrt(b), ||L e||₂≤δ, Sobolev product yields
|P(u)−P(~ u)|≤C0[δ(M+δ)^2+M(2Mδ+δ²)],
|A2(u)−A2(~ u)|≤2Mδ+δ².
Thus error of true Y versus predicted physical Y_NS ≤ twice first bound +2ν times second. When Y_NS margin exceeds *certified* envelope, sign is rigorous. Otherwise UNKNOWN. For Galerkin predictor evaluated against continuum include full residual including omitted Fourier modes. Sampled residual/norms alone do not certify interval time suprema. Do not call the numerical blind run a validated forecast; its huge residual suggests rejects without future-data fitting.

All these are independent sufficient error controls, not proofs of universal regularity. Global regularity remains open. Next aim: build phase/amplitude/zero-activation predictor that remains self-consistent under full N(u), with certified residual bound, rather than a free phase adjustment.

## 7. Additional raw N160 captures and exact source-direction convention

| step | total 2P | total phase coherence | (2P)' amplitude | (2P)' phase | total (2P)' |
|---:|---:|---:|---:|---:|---:|
|375|13.71413751|.49181686|19.29250490|−5.94344848|13.34905643|
|573|20.55583036|.43659512|22.73100312|−12.13461791|10.59638521|
|574|20.58346230|.43637057|22.61282209|−12.03901891|10.57380318|
|1980|7.28425675|.35018171|−4.87361112|+.48787808|−4.38573304|

Late phase contribution is positive on the same archived fluid while donor amplitude decline dominates; a universal phase brake is false. No actual raw field at t≈2.91, so no direct claim for intervening phase path. The full grouped derivative, not every separate nonlinear amplitude and phase allocation, is additive.

Freeze the native RAW MAC polynomial extension c=conj(u_hat)·C_h(u,u) from the supplied study (rather than c=conj(u_hat)·Pi C_h when evaluating separately nonsolenoidal directions). On step573:
| source | net (2P)' | amplitude rate | phase rate |
|---|---:|---:|---:|
| convection | +143.05991831 | +125.95612738 | +17.10379093 |
| pressure | −103.39124156 | −62.27637278 | −41.11486877 |
| viscosity | −29.07229155 | −40.94875148 | +11.87645993 |
| sum | +10.59638521 | +22.73100312 | −12.13461791 |

For projected extension the net directions are instead −33.34724563, +73.01592239, −29.07229155, full total unchanged. The physical tangent is on the solenoidal manifold; separate convection and pressure directions are not. Thus isolated directional pressure sign is not universal or invariant under choice of extension. The material Hessian balance is still another valid signed decomposition, not an extra budget. MAC group phase can be affected by viscosity even directly due to differential donor rates.

Run `python n160_modal.py [path-to-original-public-ZIP]` (none takes public URL) to reproduce all four captures and RAW direction split, independently of attached archive executables. Verified SHA required. `python phase_pair.py` reproduces exact pair and `python grouped_mix.py 64 initial/end 1e-12` reads the corresponding state regenerated by mix_curvature/replay.py. Blind predictor runs separate lock/source: preserve failures, compare results, no new fitting. A residual-based gate should be tested next using the predictor's own closure defect, not retrospectively fitted phase constants.
