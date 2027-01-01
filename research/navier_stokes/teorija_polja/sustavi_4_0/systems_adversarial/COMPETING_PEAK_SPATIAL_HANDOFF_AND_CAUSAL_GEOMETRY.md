# Competing vortex maxima and moving spatial zones: signed three-axis handoff
2027-01-01. Exact identities for smooth full unforced incompressible NS, followed by new finite periodic simulations. Follows c882a445, 6c244882, bd36b98e. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## 1. Actual competing maxima, not one particle (DOKAZANO)

On a nonzero, isolated nondegenerate local vortex maximum x_i(t), define h=log|ω|, Y_i=h(t,x_i), K_i=−D_x²h>0, f=D_t h. Differentiate ∇h=0:
  x_i' = K_i^(-1) ∇∂_t h,
  x_i'−u = K_i^(-1)∇f,
  Y_i'=f,
  Y_i''=D_t f+(x_i'−u)ᵀK_i(x_i'−u).                 (1)
The second equality uses ∇f=∇∂_t h+K_i(−u) at the peak. With K_i eigenvalues κ_a>0, migration is exactly Σ_a κ_a |(x_i'−u)·e_a|² = Σ_a |∇f·e_a|²/κ_a. All three axes count, at repeated eigenvalues the grouped sum is invariant. The pressure and viscous terms are within the actual NS temporal derivative f, not additional forces acting independently on a selected point. Degenerate critical points are not covered by this inverse.

A local peak can decelerate materially but improve its own peak growth rate via migration. A distinct peak may catch and surpass it *without* either peak curve being singular. For two smooth branches crossing transversely from Y_0>Y_1 to Y_1>Y_0, the upper envelope has upward slope jump Y_1'−Y_0'>0. If a global maximum on a finite interval is realized by a finite sequence of these nondegenerate branches with finitely many switches (do not assume this universally), its log Y satisfies:
 Y(t)=Y(a)+(t−a)Y'_+(a)
       +∫_a^t(t−s)(D_tf+migration)(s,x_active(s)) ds
       +Σ_{a<t_k<t}(t−t_k)(Y'_{new}−Y'_{old})(t_k).           (2)
This is exact piecewise integration; it shows why actual material braking alone cannot rule out singularity. For that branch regime, a sufficient but unproved global target is a uniform finite weighted positive budget of the two continuous terms and all switches in (2) to finite T. A bounded Y gives bounded maximum vorticity and smooth continuation by the usual vorticity criterion. Infinite branches, nonattainment/degeneracy and quantitative control of the budget on the same fluid remain OPEN. No R³ proof from numerical branch selection.

## 2. Two real spatial cores plus overlap and rest

For any two smooth tracked peak centers c_A(t),c_B(t), choose smooth localized weights a,b in [0,1] translating with the respective center. On T³ we use a(x)=exp(Σ_i(cos(x_i−c_Ai)−1)/ell²), likewise b; on R³ a smooth decaying bump works. Four weights χ=(a(1−b), b(1−a), ab,(1−a)(1−b)) form exact partition of unity. These are moving observation zones, NOT material particles, hard disjoint regions, or separate fluids. They are distinct from the intensity bands in bd36b98e.

Write m=|ω|², P=ω·Sω, Q=|Sω|², H=D²p, d=ν∆ω, D=ν∆S. Let Z_i=∫χ_i m/2. Full signed balance:
 Z_i' = ∫χ_i P −ν∫χ_i|∇ω|² −ν∫∇χ_i·(∇m/2)
          +∫ (u·∇χ_i)m/2 +∫ (∂tχ_i)m/2.                    (3)
For translating a and b, D_t a=(u−c_A')·∇a, D_t b=(u−c_B')·∇b. Thus actual fluid advection and mask-motion terms are measurable separately; neither equals net production. Their sums, and the viscous boundary flux sum, vanish across all four zones. The two-mask derivatives are (D_t a)(1−b)−aD_t b etc; each pair transfer cancels with its partner. Combining mask motion with advection gives observer-relative transport. Diffusive flux and true viscosity loss remain distinct.

The production balance for the same mask on the same trajectory is
 (∫χ_i P)'=∫χ_i[Q−ωᵀHω+ωᵀDω+2(Sω)·d]
                +∫(u·∇χ_i)P+∫(∂tχ_i)P.                    (4)
No discard of any pressure trace, rotation, or vortex direction. In Galerkin data the actual acceleration residual r equals actual acceleration minus full pointwise acceleration; append ∫χ_i ω·curl r to (3), and ∫χ_i[2(Sω)·curl r+ωᵀsym(∇r)ω] to (4). Independently compare these right sides against Eulerian ∂_t from the actual Galerkin RHS.

## 3. NEMESIS new full 3D numerical control (NUMERICAL ONLY)

Same irregular initial potential and ν=.02 as 6c244882; full T³ Fourier Galerkin N32 dt=.0025, N48 dt=.0025, N48 dt=.00125. 21,21,41 time nodes to .2. All three competing local maxima selected by distinct refined maxima at t=0 then continued from preceding positions (no reset to the instant winner); full padded pressure and Galerkin corrections. Three mask widths ell=.55,.75,1.0, all grid points, four zones each. The actual polynomials have other possible maxima; the three branches plus the grid-seeded competitor are a numerical candidate set, not certified global search. All sampled branches separated by ≥1.029 and positive local curvature eigenvalues ≥.948 (N32), ≥.9504 (N48); gradient log residual ≤2.48e−7. Coordinates tracked continuously modulo box. Finite controls not continuum certification.

N48 dt/2:
|initial label|ρ(0)|ρ(.2)|integrated material log-accel|integrated migration|change of log growth rate|
|---|---:|---:|---:|---:|---:|
|A|5.00879035|4.79162086|−.22554010|+.40927763|+.18373751|
|B|4.71137677|5.27069398|−.35073073|+.05511496|−.29561578|
|C|4.68508446|4.38827796|−.30007284|+.06591943|−.23415341|

For A, the weakest-curvature axis supplies 96.6% of the migration correction (three integrals .39542343,.00487655,.00897765), confirming strong anisotropy in this field. B is different: its strongest-curvature axis supplies 60.5%. All three integrated material accelerations are negative while B grows and takes over. The exact local second derivative calculation uses the actual Galerkin tangent of RHS, not a finite difference of a selected peak; pointwise acceleration closure ≤5.4e−15, independent integrated slope reconstruction error ≤3.4e−7 for coarse time samples, ≤1.9e−8 on fine samples. Max center-position integration error ≤1.51e−7 coarse and ≤8.6e−9 fine.

A/B cross in sampled bracket [.060,.065] (fine). Cubic Hermite interpolation using actual relative log slopes gives t≈.0637174671 and slope jump .87280949. N32 .06374398; N48 .0637174768. These are interpolants, NOT rigorous crossing times to displayed digits. First-order prediction from only t=0 .0589424; quadratic from actual initial accelerations .0626324; both underestimate actual delay, latter closer. No uniform error bound for such prediction has been proved. A useful negative control: at t=.065 the best grid-point seed followed by local refinement still chooses A even though continued B is higher. Tracking competitors is genuinely necessary for this diagnostic; single grid maximum is not a robust certificate.

For ell=.75, signed spatial zone Z integrals on N48 dt/2:
|zone|ΔZ|production|true viscous loss|viscous flux|fluid advection|mask motion|
|---|---:|---:|---:|---:|---:|---:|
|A only|−.004773816|+.000041601|−.002038697|−.000262683|+.001222372|−.003736409|
|B only|+.003398157|+.002664615|−.002275213|−.000224205|−.001842551|+.005075511|
|overlap|−.001543420|+.000672250|−.001325345|−.000372307|−.000132361|−.000385657|
|rest|−.002837390|+.001712120|−.005207801|+.000859196|+.000752540|−.000953445|

The new winning neighborhood B gains enstrophy even though actual fluid advection and viscous flux through this mask are both negative. The positive mask-motion contribution is larger than the total gain; combined relative transport +.00323296 covers ~95.1% of its gain, the actual weighted material subtotal (with viscous flux) only ~.0001652. For ell=.55 relative transport +.00186549, ΔZ=.00279949 (~66.6%); for ell=1 relative transport +.00362842 exceeds ΔZ=.00329058, because the local material/viscous subtotal is negative. This is a true measured distinction between the motion of the observation volume and physical advection, not a claim that the specific material core gains Z. Mask widths affect magnitudes. Pressure work in B's P budget is −.002055645 at ell=.75, while its self-Q is +.012068485 and ΔP=+.005172766. Pressure negative there does not rule out gain. All masks' flux sums cancel independently; instantaneous Z/P closures ≤2.8e−17/1.03e−14 over runs, temporal endpoint residual coarse ≤1.5e−9/5.7e−9 and fine ≤6.5e−11/2.81e−10. Space/time control agrees on signs, not a continuum certificate.

Source and three complete compressed JSON traces in `competing_peak_zones`, summary.json. Reproduce `OPENBLAS_NUM_THREADS=1 python competing.py --N 48 --dt .00125 --sample .005 --out raw.json`. The output separates grid_seed_label from candidate_winner. Existing numerical data were postprocessed to correct this label distinction only, not the physical coefficients; identical branch computations are retained.

## 4. CORE selective audit / connection to supplied causal denominator PDF

The user-provided DRNAS_Kauzalni_nazivnik_3DNS(1).pdf (10 pages) defines σ'=X²/(Λν³), b=exp(−σ−σ²), a=bu. Its inverse J=∫||∇a||⁴/(Λν³)=F(σ) saturates at J_*; its own pages explicitly distinguish smooth flat representation from stable original-field continuation. Independently checked the product-rule cleared system, F' = b⁴, and inverse amplification db/dJ=−(1+2σ)b^(-3), d(1/b)/dJ=(1+2σ)b^(-5); these are consistent. The full estimates with all exact Sobolev constants were not rederived in this selective audit.

A new exact bridge to the actual migrating maxima: on every b>0 prefix, ω_a=bω, so h_a=log|ω_a|=log b+h. Thus:
   ∇h_a=∇h, Hess_x h_a=Hess_x h,
   local maxima positions, their identities and all pairwise log-height gaps identical,
   relative log-rate differences and switch slope jumps identical,
   ∇∂_t h_a=∇∂_t h and peak velocities identical.
In particular the numerical candidate ordering cannot be altered by the common causal denominator. All normalized vortex directions and normalized S ratios remain unchanged. Actual material velocity is u=a/b, NOT a; true relative migration x_i'−u and material deformation still require that recovery. No scalar normalization removes the physical spatial geometry or licenses an extension through b=0.

Explicit endpoint conditioning: let δ=J_*−J=∫_σ^∞ exp(−g(y))dy, g(y)=4(y+y²). Integration by parts, monotone g' and g''=8 give
 b⁴/[g'(σ)(1+8/g'(σ)²)] ≤ δ ≤ b⁴/g'(σ).
The threshold is exponentially close as σ grows; absolute numerator accuracy alone cannot guarantee recovered fluid or relative peak geometry. At b=0 the log normalized field is undefined. These exact identities strengthen the distinction between representing a smooth prefix and proving classical continuation; no new unconditional lower δ bound.

Next physical target: use full spatial relative transport and genuine production in (3)-(4) on successive shrinking neighborhoods, not a single intensity band nor material braking alone; derive same-trajectory cumulative restriction on relocation plus switch budget (2) with full pressure and viscosity. Codex's separate 60-field experiments reported similar migration and delays but its local files were not independently reproduced. The present data are our own independent solver runs, not a validation of Codex's particular dataset.
