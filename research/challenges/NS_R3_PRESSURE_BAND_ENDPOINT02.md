# NS R3 PRESSURE-BAND-ENDPOINT02 — derivative localization and near-endpoint source cutoff

Inactive proof adapter, stacked on #269 exact head d73c21e5f7c1df75dfb12468230dd03fa0643d21, dedicated run 47531392203 and common run 47531392186 success, dedicated actual log confirms arithmetic replay only. #259 LOCK24 and #258 LOCK23 supply a conditional necessary band-recharge inequality; their independent continuum review is pending. This is not a new experiment or scheduled worker, no registry/main/ledger/certificate/schedule modifications. Domain: unforced incompressible NS on R3, nu>0, smooth finite-energy sufficiently regular H^s prefix [t0,T), normalized Newton pressure, smooth solenoidal data. No T3 transfer or claim of novelty/global regularity.

## 1. Exact vector primitive of a velocity-band pressure work

Use m=|u|, n=u/m where m>0, g=n.grad m, G=||grad u||2², E0=||u(t0)||2²/2>0. Zero datum trivial. Let L>0 be fixed and

 J_L(m)=integral_L^(2L) (m-lambda)_+ d lambda
 =0 for m<=L, (m-L)^2/2 for L<m<=2L, Lm-3L²/2 for m>2L.

Put j=J_L(m)n, zero on m<=L. It is a C1 function of u including zeros. Incompressibility gives div n=-g/m, hence div j=(J_L'-J_L/m)g=B_L(m)g where B_L is the weight of #269. In particular for every admissible scalar pressure component q,
 Bwork_L[q]=integral B_L(m) q g = -integral j.grad q,
 whenever the pairings exist. For a smooth bounded q with bounded gradient, cutoffs justify the latter identity: j in L1 from J_L<=m²/6, and div j in L1 by B_L<=3m/8 and u,grad u in L2. This does not differentiate the velocity cutoff in time. The bound
 0<=J_L(m)<=m²/6 * 1_(m>L)
 is sharp at m=3L: on m>=2L, m²-6J_L=(m-3L)²; on L<m<=2L, (m-L)/m<=1/2 implies 6J_L<=3m²/4. The omission of the high-speed intercept would violate the bound.

## 2. Improved far-pressure radius: exponent 1/3 instead of 2/9

Retain the exact source decomposition of #269 with a fixed cutoff mu<=L and smooth radial distance cutoff chi(r/R)=1 for r<=R, zero for r>=2R. The far pressure is K_ij(1-chi)*[u_i u_j 1_(m>mu)], with K_ij the ordinary Newton Hessian off zero. All tensor contractions retained. Differentiating the smooth separated kernel, INCLUDING derivative of the cutoff, gives ||grad p_far||inf<=C E0/R^4 (also ||p_far||inf<=C E0/R³). No derivative of the source indicator is needed. By the sharp J bound, Sobolev and |A|<=2E0/L², A={m>L},
 ||j||1<= (1/6) integral_A m² <= C G (E0/L²)^(2/3).
Therefore the full far signed work obeys
 |Bwork_L[p_far]| <= C E0^(5/3) R^(-4) L^(-4/3) G.
This is a genuine integration-by-parts improvement over #269's amplitude estimate, not a local pressure approximation. The bound also holds with the actual high-source energy in place of its first E0 factor if retained. Set U*=nu³/E0, ell*=E0/nu², z=L/U*>=1. Choose R=ell* z^(-1/3). Then the displayed coefficient apart from C is EXACTLY nu^4/E0. Compared to R_old=ell* z^(-2/9), R_old/R=z^(1/9); at z=2^72 the new radius is 256 times smaller. The source neighborhood of each target has radius 2R in both constructions, so the ratio is unchanged. This is a dimensionless scale comparison, not a measured physical vortex radius. Constants in the two different bounds need not coincide. At alpha>1/3 the same bound gives z^(4alpha-4/3), and vanishing of a scalar energy tail alone supplies no rate to offset it; not a counterexample to PDE regularity.

## 3. Low-source cutoff approaching the 1/3 endpoint with explicit log loss

Write P for the pressure scalar and p>=3 for an integrability exponent. For the double Riesz operator T_ij directly (not composing two separate Lp bounds), ||T_ij||_(Lp->Lp)<=C p for p>=3. For completeness use its standard weak-(1,1) and L2 bounds (the smooth Calderon-Zygmund Newton Hessian plus its contact term, see e.g. https://web.math.princeton.edu/~seri/papers/AAnal.pdf, Theorem 6.3). For q=p/(p-1) in (1,3/2], split f at level t. The weak-(1,1) estimate on f1_{|f|>t} and L2 Chebyshev on f1_{|f|<=t} bound |{|Tf|>t}| by C[t^-1 integral_{|f|>t}|f|+t^-2 integral_{|f|<=t}|f|²]. Integrating q t^(q-1) dt gives ||Tf||q^q<= C q[(q-1)^-1+(2-q)^-1]||f||q^q. Duality, since T_ij self-adjoint, gives C p with C independent of p. No unjustified L-infinity pressure bound.

Then ||P_lo||p<=C p mu^(2-2/p) E0^(1/p). The #269 Holder exponents (p,2p/(p-2),2), Sobolev and measure of A give
 |Bwork_L[P_lo]| <= C p E0^(1/3) mu^(2-2/p) L^(-2/3+2/p) G.
Fix the integer p=3+ceil(log_2 z) and mu=U* z^(1/3)/sqrt(p) (mu<=L). The coefficient divided by nu^4/E0 becomes p^(1/p) z^(4/(3p)) <= 2*2^(4/3)<6, since p<=2^p and z<=2^(p-3). Thus this source cutoff is allowed all the way to exponent 1/3 with a square-root logarithmic loss. The old mu=U* z^(1/4) remains separately admissible, so one may take the larger of the two cutoffs, using the corresponding estimate. At z=2^72, p=75, the new cutoff is 64/sqrt(75) times the old one (about 7.39). This is an analytic scaling of the cutoff, not a resolved pressure trajectory. Removing the logarithmic factor in this particular proof leaves an unbounded coefficient; it does not refute other approaches.

## 4. Exact contact-term cancellation

In the distributional Newton Hessian, the delta term is -delta_ij delta_0/3. In the high source pressure at each target with m>L>=mu it is exactly -m²/3; it is retained until cancellation. For any speed-only function a(m) continuous/piecewise smooth on the active region, integral a(m) B_L(m) g = integral u.grad Psi(m)=0 with Psi'(s)=a(s) B_L(s)/s and Psi=0 below L. On compact smooth prefixes m bounded; since L>0, |u Psi(m)| is integrable using energy. In particular the contact contribution to band work vanishes exactly. This is NOT a cancellation of the local pressure force or of the remaining singular-integral kernel; the principal value near term of the high-speed source is still present. No local or nonlocal pressure contributions otherwise removed.

## 5. Conditional terminal implication and falsification boundary

Let P_near be the remaining principal-value pressure contribution from high-speed sources at distance <=2R with the original smooth cutoff. For any time interval I on a compact smooth prefix,
 |integral_I (Bwork_L[P]-Bwork_L[P_near])dt| <= C nu^4/E0 integral_I G dt.
The removed low and far works separately have that absolute time-integral bound; contact work exactly zero. Constants uniform in L and center, no future norm in the thresholds. For a hypothetical finite maximal T, the first hitting times t_L->T. Under the independently unaudited LOCK23/24 necessary band inequality, liminf_(L->infty) nu^-3 integral_(t_L)^T Bwork_L[P_near]dt >= c1 log 2>0. Therefore a strictly smaller liminf is sufficient for continuation; it is not shown to hold. The smaller radius R still greatly exceeds the critical length nu/L (ratio z^(2/3)); critical concentration can fit entirely inside, and high sources with m~L exceed the cutoff. With velocity ~L, length nu/L and duration nu/L² the normalized work can be O(1). This is scaling only, not a solution, and no global obstruction to self-similar blowup follows. External Alpöge–Buckmaster repo main ad53419de079eb8f95f60313473374624a348546 checked 2026-12-05; README/lean/NOTICE say certificate and verifying computation not supplied. Conditional formalization is not reproduced existence; CLAIMED/PENDING, no fabricated profile or cylinder. No forced/fractional-to-classical inference.

Typed open obligation (inactive proposal, not inserted into active registry): id R3-PRESSURE-BAND-ENDPOINT02-NEAR-SIGNED-RECHARGE; domain R3_UNFORCED_NU_POSITIVE; premises LOCK23/24 actual continuum implication and above independently reviewed local bounds; proposed conclusion liminf normalized near work < c1 log 2 on every hypothetical finite maximal prefix; status UNKNOWN. Native CORE selection and independent NHC replay required before any registered experiment; source integration and proof obligations pending. The estimate itself is a scoped analytic derivation, not an accepted theorem certificate. The proposed conclusion is stronger than what is proved here.

## 6. Arithmetic pre-admission checks

Executed exact JS check: {"band_jets":12544,"sharp_controls":64,"low_endpoint":178,"far_scaling":1755,"above_endpoint_controls":12,"speed_shift":4160}; independent local Python Fraction replay: {"above_endpoint_control":4,"band_integral":2005,"far_scaling":504,"low_endpoint":474,"negative_intercept":5,"no_log_control":158,"speed_shift":1056}. Python source SHA256 64b55a555cf07d710c86e4670c024a60466f21f35580622ce6bd0a25d8d4bc97. Reproduce node research/challenges/ns_r3_pressure_band_endpoint02.js and python3 research/challenges/ns_r3_pressure_band_endpoint02_replay.py. These test arithmetic, piecewise weights and exponent controls, NOT pressure Poisson solutions, a PDE trajectory, independent continuum theorem audit, or native SAT decision. Fixed-speed discrete shift tests are algebra only. No source cutoff is applied to the physical equation; no residual omitted, no reset, no numerical trajectory here. CI pre-admission only. analytic_review=PENDING; native_CORE=NOT_RUN; universal_regularity=UNKNOWN.
