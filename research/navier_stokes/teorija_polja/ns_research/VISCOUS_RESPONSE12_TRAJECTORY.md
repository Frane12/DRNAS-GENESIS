# DRNAS VISCOUS-RESPONSE12
CHECKPOINT37/FEEDBACK10 gives only four retained fields. WAVE/GEOMETRIC CSVs lack fixed-R core χ and tangent discrepancy. Reuse SLOW-HIGH32 RHS plus CHECKPOINT37 canonical N64 initial state on all grids. Workflow matrix uses 48³, 48³ half maximum step, 64³ and 96³ with synchronized physical times, ν=.015, Re=960, seed17, τ_turn=12. Check initial state hash and realized max dt before comparison; comparable output cadence alone does not demonstrate numerical convergence. Dense and decimated ledger comparisons require no extra PDE run.
At each state: Bnear, Bfar, D, Qnear, full and Galerkin tangents on identical data. Jnear=∫ 1Qnear>0 Qnear² Z dt; cross=∫ 1Qnear>0 Qnear Qfar Z dt. Integral check: ΔQnear_+ + 2(Jnear+cross)=∫active g_projected Z dt. The full frozen source is a comparison diagnostic, not derivative of the sampled trajectory. Root crossings use linear interpolation and censoring flags; nothing is interval-certified.
Core χ(z)=smoothstep((z−z*)/z*) at fixed z*=2〈z(0)〉, z=|ω|²/2. Store signed mask time motion, advection, viscous flux and explicit projection defect. C¹ Eulerian level-set mask is not material. Nonpolynomial χ does not inherit Fourier dealiasing; retain the core residual rather than claiming exact quadrature.
Local 16³, 48³ and 64³ short smoke traces; `--extra-pad` can strengthen quadrature checks. NumPy 2.3.5 / SciPy 1.17.0. No work pushed.

## VISCOUS-RESPONSE12
Gradient response is computed at each synchronized diagnostic state (not every internal RK stage). Write s=|ω|², a_j=ω·∂_jω. On a fixed instantaneous resolved set, D_mag=νΣa_j²/s and its directional derivative is νΣ(2 a_j a'_j/s−a_j² s'/s²); D_dir′=D_total′−D_mag′ there. Near ω=0 all gradient and derivative are assigned to an explicit unresolved bucket, so exact algebraic total is checked. No regularized division in the unresolved set. A varying indicator produces interface transfer; magnitude/direction endpoint residuals are intentionally retained. Nonpolynomial ratios are quadrature-dependent even at the dealiased grid for the full polynomial channels. Record signed derivatives from nonlinear full, nonlinear projected and shared viscous directions and their sampled time integrals. Neither an isolated positive viscous-recovery term in the H equation nor these directional terms imply a pointwise monotone budget.

TG96 uses 145 time samples, exactly the 48/64 decimation coordinates; the low-grid 289 series allows pure diagnostic-cadence sensitivity. All use the same normalized canonical 64 reference. The half-step lane multiplies the minimum of the fixed, CFL, and viscous caps by 0.5 before clipping to the next output target. Report the nominal factor, maximum actually realized step and canonical input SHA-256; adaptive paths and target clipping mean realized maxima need not have an exact ratio of one half. Synthetic cases check crossing, censoring, a closed wave, signed cross-cancellation, and the zero-safe shear D′.

### PHYSICAL-BRAKE13 diagnostic postprocessing (no repeated DNS)

Postprocessing reports each positive near-excess interval: peak B_near,
enstrophy-weighted near rate alpha_n=B_near/(2Z), delay from that peak to
a closed H_near crossing, dimensionless lag alpha_n,peak times that delay,
magnitude/direction gradient changes and signed derivative sums, the
post-closure dissipation peak before the next episode, and moving-core
transport. Censored intervals or boundary peaks are explicitly marked.
These are same-path descriptive timings; a peak sequence or correlation
cannot establish causation. We do not fit memory or assume each wave decays.
The same postprocess independently integrates full J₊=(Q_near+Q_far)₊²
and near/far squared doses against the sampled energy clock, then checks
Minkowski for these piecewise-linear interpolants. The full J₊ values
are from the same trajectory, not joined from different archives.
TG96 uses 145 time samples, exactly the 48/64 decimation coordinates; the low-grid 289 series allows pure diagnostic-cadence sensitivity. All use the same normalized canonical 64 reference. The half-step lane multiplies the minimum of the fixed, CFL, and viscous caps by 0.5 before clipping to the next output target. Report the nominal factor, maximum actually realized step and canonical input SHA-256; adaptive paths and target clipping mean realized maxima need not have an exact ratio of one half. Synthetic cases check crossing, censoring, a closed wave, signed cross-cancellation, and the zero-safe shear D′.

## PHYSICAL-BRAKE13 signed source extension
For each fixed-R synchronized state, split the full untruncated frozen B_near' into pressure Hessian, direct viscosity, deformation (strain −K sym[(∇u)²] and the two vortex stretching contractions), and filter transport commutator u·∇KS−K(u·∇S). Global periodic advection of the cubic contraction integrates to zero. Check all terms sum to the direct full frozen Eulerian derivative and check pressure via the independent Poisson source. This split is not the derivative along the truncated trajectory. D′ and its separate positive recovery −D′_visc=2ν²〈|∇²ω|²〉 are preserved, not reclassified as stretching or pressure. Added channels are per diagnostic row with shared FFTs, reuse the existing trajectory, and do not require new DNS.
