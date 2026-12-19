# SIGNED-RESPONSE41 — concentration, dissipation and signed adjoint response
14.12.2026 | RESEARCH_ONLY | R³ OPEN | no native CORE dispatch or new H12 certificate.

## Exact composition
On smooth unforced solenoidal T³ (normalized mean) or sufficiently decaying R³, A=-Δ, N(w)=-P[(w·∇)w], B(a,b)=-P[(a·∇)b]. Let f=v_t+νAv-N(v), e=u-v, L_v e=B(v,e)+B(e,v)-νAe. Thus e_t=L_v e+N(e)-f.

R59: m=||e||², b²=||∇e||², ρ=b²/m for m>0, R=Ae-ρe, F=e_t+νAe. ρ'=2(<R,F>-ν||R||²)/m. At m=0 use the unnormalized energy and gradient equations. An upper bound for m alone does not give an upper bound for ρ.

R64: D=A+λI, λ>0 (λ=0 also permitted on mean-zero T³). Exactly
-ν||∇e||²-<e,f>=νλm+||D^(-1/2)f||²/(4ν)-ν||D^(1/2)e+D^(-1/2)f/(2ν)||².
For g≥||S_v||_op,∞ this gives m'≤2(g+νλ)m+||D^(-1/2)f||²/(2ν). On the normalized mean-zero torus compare a'=≤(g-ν)a+||f|| with a=sqrt(m). Propagate the minimum of valid comparisons, without resetting the incoming error.

R67: Q(v)=P(v)-ν||Av||², P(v)=-(4/3)∫tr(S_v³). g_v=4P div(S_v²)-2νA²v (P here denotes Leray). Exactly
Z'_u=Q(v)+<g_v,e>-4∫tr(S_v S_e²)+P(e)-ν||Ae||².
For G≥||S_v||_F,∞, the mixed quadratic term is bounded by (2/√6)G b². If an independently validated self estimate P(e)≤C(b||Ae||)^(3/2) is available and b≤B, then P(e)-ν||Ae||²≤[27(CB)^4/(256ν³)] b² by maximizing over ||Ae||/b≥0. One may replace this by the sharper existing SELF42 envelope on its validated domain. The torus constant is not automatically an R³ constant.

R70 with an approximate adjoint: pick terminal time t; d=-ψ_s-L_v*ψ, r=g_v(t)-ψ(t), L_v*ψ=P[(v·∇)ψ-(∇v)^T ψ]-νAψ. Then
<g_v(t),e(t)>=<ψ(0),e(0)>+<r,e(t)>-∫<ψ,f>+∫∫e^T S_ψ e-∫<d,e>.
This identity uses the full signed residual and includes the adjoint defect, initial and terminal mismatch. If a(s)≥||e(s)|| is certified, an upper bound Dψ is the signed integral -∫<ψ,f> plus ∫||S_ψ||_op,∞ a² +∫||d||a+||r||a(t)+||ψ(0)||a(0). For equal initial conditions the final term vanishes.
Hence a common goal bound is Q(v)+min(||g_v||a,Dψ)+[(2/√6)G+27(CB)^4/(256ν³)]B². Keep all existing valid routes. No double counting of negative square in an individual budget. This is a conditional estimate, not a closed a priori regularity proof.

## Executed independent finite-dimensional diagnostic
Script: ../evidence/RAW-SIGNED-RESPONSE41/response41.py. Local executed source SHA256 c7bc293db9a1adec5b72e0bcd327da8b51e5e4b6405caa8e7cf11b98debfb901; local results.json SHA256 0c27137a069bcbf366a4b7078ba42369f2263018623afd9af3979aa13b20472d. Reproduce with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python response41.py results.json; dependencies NumPy/SciPy. Floating-point results may vary by platform.
Two distinct initial fields (seed 4101, ν=.02, ||u0||=.6; seed 4102, ν=.005, ||u0||=1.2), each at n16 dt=.004, n16 dt=.002, n20 dt=.004. T=.12; strict dealiased Fourier-Galerkin RK4; same low reference support max|k_i|≤2; two endpoint goals .06 and .12 per run. Residual includes all retained output modes, not a continuum certificate. 240 total RK4 steps. At 12/12 terminal checks, signed linear margin with measured error is 15.21–29.89% narrower than ||g_v||a. Repeated reference-only sampled tube comparison: 29.01–37.65% narrower, all 12 sampled endpoint error norms below the sampled tube, dual velocity route selected in 38/240 steps. No hidden exact u is used for the latter linear margin, but maxima on three time samples and grid nodes are not rigorous continuous upper bounds. The terminal nonlinear remainder in the full-Q comparison uses actual norms; not a reference-only certificate.
Max numerical defects: R59 scaled 4.5265e-12 (skip zero/tiny denominator); R64 absolute 4.7948e-15; R67 absolute 2.0019e-15; R70 absolute 1.5654e-11. R70 uses backward RK4/Hermite midpoints, not interval enclosure. On seed4101 n20 at .12, actual Q=-.2197624, sampled oracle terminal bound -.1212921→-.1552032. On seed4102 n20 at .12, actual Q=+1.0132722, bound +4.5080229→+4.2275156. Preserve the increasing-enstrophy control. Spatial convergence not certified; two seed families, not six independent holdouts.

## Matched H12 protocol (not yet executed)
H12 seed 417150, 5 pairs, K=6, ν=1/200, amplitude 2/25, target T=50/9. Freeze SELF42 r24 1920-mode support, h=25/576 and original subcells; no changes to polynomial reference or prior carried A/B. The CI logs of DISSIPATION40 run 49237054642, TRANSFER41 49239085410, SELF42 49239493042 report best negative prefixes 3725/3072, 6475/4608 and 3575/2304 respectively (targeted, not blind or independently replayed here). Use SELF42 as comparator.
1. Reconstruct the signed polynomial f, not just its nonnegative mode envelopes; include all outputs outside the retained reference support.
2. Compute approximate adjoint ψ on fixed reference, and enclose its full residual d including outside adjoint support and terminal mismatch r. Use exact polynomial convolution and continuous time bounds for signed integral and corrections. A new endpoint solve alone cannot certify all intervening times; use a time-parameterized adjoint enclosure or interval correction.
3. Reuse certified carried a/B, no reset, select min with existing SELF42 upper bounds. Compare identical cells and log negative prefix, first unknown cell, margin, time cost and defect contribution. Preserve failed controls. No claim that narrowing a sampled linear margin extends the rigorous H12 prefix.
4. Only after independent replay and holdout test consider theory-index integration. No R³ or global regularity claim.
