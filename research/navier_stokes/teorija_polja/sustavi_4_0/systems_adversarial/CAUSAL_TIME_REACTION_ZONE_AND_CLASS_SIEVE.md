# Causal time, reaction competition, and the final overnight physical class sieve

2027-01-01. Exact continuum analysis on R³, smooth finite-energy solenoidal unforced NS, ν>0. All directions, true transport, full pressure and viscosity. This report joins the preceding fixed-p and vortex-line pressure derivations, not a new unbudgeted loss.

**GLOBAL REGULARITY — OPEN; ¾D₃ untouched.**

## 1. A strictly sharper necessary causal-time action for a hypothetical singularity

Use p=4 fixed, W=||ω||₄, Y=log W, μ=Y', θ=5/8, q=1/θ=8/5, B=ν^{−3/5} W^{8/5}. On a nontrivial smooth strong path with finite W (the standard rapidly decaying initial class; one may start at any positive smooth time with finite W), write S=σ(t)=∫₀ᵗ B(r)dr, g=μ/B, F_c=(A+V)/B² with the full signed material acceleration and selection variance (no spatial peak choice). From the exact equations:
```
G(S)=∫₀^S g(s)ds=Y(t(S))−Y(0),
B(t(S))=B(0)e^{qG(S)},
t(S)=B(0)⁻¹∫₀^S e^{−qG(s)}ds,
dg/dS+qg²=F_c.                                            (1)
```
All quantities are computed from the actual past; no future T enters their definitions. The previously proved first-norm differential inequality forces B→∞ and S→∞ on a genuine finite-time singular path. Let
```
L(S)=log(1+S),  E_w(S)=∫₀^S (1+s)g(s)² ds.
q² E_w(S) is a weighted rate action, NOT kinetic energy.
```
Cauchy gives G(s)≤√(E_w(S)L(S)) for s≤S. On any hypothetical finite-time singular trajectory, I(S)=∫_{S/2}^S e^{−qG(s)}ds→0 by (1). Consequently
```
I(S) ≥ (S/2) exp[−q√(E_w(S)L(S))],
q√(E_w(S)L(S)) ≥ log[S/(2 I(S))].
```
With δ(S)=log[S/(1+S)]−log[2 I(S)]→+∞, the right side is L+δ, positive eventually, so
```
E_w(S)−q⁻² L(S) ≥ q⁻²[2δ(S)+δ(S)²/L(S)] → +∞.          (2)
```
This improves the previous uniform bounded-excess exclusion: **bounded excess along even one unbounded causal subsequence** excludes finite-time loss of regularity. At p=4 the coefficient q⁻²=25/64. It differs from the terminal-time acceleration threshold θ=5/8 in the prior report; neither is an achieved universal upper.

Direct exact identity on the common physical source, including the terminal term, all signs and returns:
```
q E_w(S)=∫₀^S(1+s) F_c(s)ds − (1+S)g(S)+g(0)+G(S).      (3)
```
Bounded-above excess of this signed expression minus q⁻¹ L(S), even on an unbounded subsequence, is a sufficient continuation barrier. A bound on pressure alone or on material deceleration alone does not give (3): the full selection term and endpoint remain.

## 2. Dyadic and logarithmic class extensions (no future path assumed)

For S_m=2^m and L_m=L(S_m), each disjoint dyadic interval of the same causal clock satisfies
```
t(S_{m+1})−t(S_m)
 ≥ B(0)⁻¹ 2^m exp[−q√(E_w(S_{m+1}) L_{m+1})].
```
Hence the **divergent** lower-bound series (4) below proves regularity:
```
Σ_m exp[ m log2 − q√(E_w(2^{m+1})log(1+2^{m+1})) ] = ∞.  (4)
```
A singular trajectory necessarily makes the series finite. This includes all oscillations and rare exceptional blocks, not merely a positive-density subsequence, and is only a sufficient sieve (convergence does NOT imply singularity). If E_w(S)≤q⁻²L(S)+K at arbitrarily late S then (2) already excludes a singularity; one can use preceding dyadic S, since E_w nondecreasing and L grows at most log2 across the interval.

There is also a larger explicit regular class: if eventually at every S
```
E_w(S) ≤ q⁻²[L(S)+2 log L(S)+C],                           (5)
```
then qG(S)≤√[L(L+2log L+C)]≤L+log L+C/2 at large S. Therefore e^{−qG}≥e^{−C/2}/[(1+S)log(1+S)], which is nonintegrable. The same arithmetic-geometric inequality extends (5) with finitely many iterated logs, each with coefficient 2, provided the final resulting harmonic integral diverges. A singular path must violate every such eventual fixed upper with arbitrarily large positive excess, not necessarily at every late S. These are countably specified dynamical sufficient classes, all subclasses inherit the same theorem. No exhaustive enumeration of initial fields is assumed.

Exact log-clock coordinates make the critical shape transparent. Let x=L(S), y(x)=qG(S)−x. Then on the same path
```
t(S)=B(0)⁻¹ ∫₀^x e^{−y(z)}dz,
q² E_w(S)−x=2y(x)+∫₀^x y'(z)²dz,
y''+y'+(y')²=q(1+S)² F_c(S).                               (6)
```
The second equation follows by direct change of variables, not a sign assumption. The exact action is thus the excess logarithmic clock growth plus actual variations about its critical curve. No extra physics is assigned to this reparametrization.

The logarithmic scale is genuinely sharp at the scalar-clock level: G(S)=q⁻¹[log(1+S)+a log log(e+S)] gives B/B0=(1+S)log(e+S)^a and finite real time iff a>1, while q²E_w=L+2a log L+O(1). This is only an abstract scalar comparison, **not an NS trajectory or singular initial field**. It explains why seeking a fixed leading coefficient alone may miss arbitrarily slow logarithmic excess. No false blow-up witness is produced.

Class ladder: (i) finite critical integral ∫B before a proposed finite maximal T excludes singularity by the standard continuation estimate already proved; (ii) unbounded clock with bounded-excess subsequence, divergent dyadic series, or (5)/iterated-log upper excluded by (1)–(5); (iii) remaining potential singular cases require unbounded clock, diverging excess (2), finite lower-bound series (4), violation of every eventual upper (5), and the previous terminal-time threshold. Split their first enstrophy-doubling records into A (bounded R_j m_j/ν³) and B (unbounded, including oscillatory rare spikes); both retain the common clock, and A alone admits the uniform strengthened trace threshold. This is a covering sieve of **necessary properties**, not the assertion that its complement contains a singular solution. The old certified safe-entry classes remain valid and can be joined by union; a proof for a witness is not a class proof.

## 3. Separate three genuinely different “zone takeovers”

For fixed even p≥4 let ρ=|ω|, ξ=ω/ρ, h=logρ, γ=ρ^p/I_p. From the exact shared diffusion cancellation, define
```
a = α−ν|∇ξ|²−ν(p−1)|∇h|², α=ξ·Sξ, μ=⟨a⟩,
D_t γ=νΔγ+p(a−μ)γ,                 ⟨·⟩=∫γ·.
```
The surviving reaction contribution is p Var_γ(a), not the raw material p Var_γ(f), where f=D_t logρ. The shared diffusion curvature cancels between A and V; no second deduction.

For a smooth nonnegative partition χ_i(t,x), Σχ_i=1, on the **same whole fluid** let q_i=∫γχ_i, a_i=∫γχ_i a/q_i for positive masses. Write
```
F_mot,i=∫γ∂tχ_i,   F_adv,i=∫γ u·∇χ_i,
F_diff,i=ν∫γΔχ_i=−ν∫∇γ·∇χ_i,
q_i'=F_mot,i+F_adv,i+F_diff,i+p q_i(a_i−μ).                (7)
```
Every column sums separately to zero. True phase-space competition must be obtained **after subtracting both relative material transport and diffusion** from the observed weight change. Precisely
```
V_between=p Σ q_i(a_i−μ)²
 = (1/p) Σ_i (q_i'−F_mot,i−F_adv,i−F_diff,i)²/q_i,
V_within=p Σ q_i Var_i(a),
V_between+V_within=p Var_γ(a).                            (8)
```
These are exact conditional-variance identities, with empty regions interpreted by continuity of the weighted expressions. They do not depend on a privileged partition, include all three coordinate directions, nor assume monotone membership.

For Gχ=ess sup Σ |∇χ_i|²/χ_i finite, Cauchy with ∇γ=pγ∇h yields
```
Σ F_diff,i²/q_i ≤ [ν p²/(p−1)] Gχ D_rad,
D_rad=ν(p−1)⟨|∇h|²⟩.                                    (9)
```
This is information from the *same* existing radial loss, not an extra loss. The actual flux signs remain in (7). For two periodic smooth bumps A=e^{−κΣ(1−cos(x_j−c_j))}, B similarly and four weights A(1−B), B(1−A), AB, (1−A)(1−B), Gχ≤4κ. Indeed the partition's derivative sum factors as |∇A|²/[A(1−A)]+|∇B|²/[B(1−B)]; |∇A|²/[A(1−A)]≤2κA(−log A)/(1−A)≤2κ, since sin²≤2(1−cos) and −A log A≤1−A. Zeros at bump centers are harmless by continuous extension.

On any positive-mass interval the square-root zone-vector satisfies
```
r_i=d(√q_i)/dt − (F_mot,i+F_adv,i+F_diff,i)/(2√q_i),
(4/p) Σ r_i² = V_between.
∫ V_between dt ≥ [4/(p Δt)] || Δ√q−∫flux/(2√q)dt ||².   (10)
```
Cauchy proves the last line. This is the actual cost in positive reaction-variance, **not kinetic dissipation**. If apparent rapid weight transfer is entirely flux-driven, V_between can vanish; conversely, weight changes can vanish while substantial reaction and flux terms cancel. The same result in causal time divides r by B and V by B².

A countable refinement can track missed subzone competition without inventing physics. If χ_i=Σ_j χ_ij, the conditional-variance identity gives V_between(refined)=V_between(coarse)+pΣ_iΣ_j q_ij(a_ij−a_i)², a nonnegative difference. For nested ordinary dyadic spatial cells generating the Borel σ-algebra, conditional means converge in L²(γ) to a on every smooth slice with finite reaction variance, so the between-zone component tends to the full variance. Boundaries of hard cells require actual flux distributions in (7); use smooth weights for numerics. No finite partition or uniform convergence up to a supposed T is asserted. This is a countable diagnostic hierarchy, not a class-wide regularity theorem.

The three physically distinct phenomena:
- new spatial maximum wins (Eulerian peak selection and switch);
- a moving observation zone accumulates different particles (relative transport and diffusion);
- individual zones actually become better/worse reaction environments, as (8) measures after both fluxes are removed.

One can occur without another. A moving seat in the diagnostic is not itself a cause of growth and a material particle does not inherit the entire spatial maximum.

## 4. How this connects to the full 3D physical chain

The preceding overnight commits are kept as independently checkable links rather than a universal sequence imposed on all fluids.
- Force and energy: f86b8aa3 and 4801ec99. Actual acceleration is −∇π+νΔu in three components. Pressure exchanges component kinetic energy (sum zero); nonzero cross stress and objective gradient covariance prevent treating instantaneous planar flow as invariant 2D.
- Exact material tensor: 1ba2a5ff and b529981c. J'=AJ, J''=(−H_π+νΔA)J; detJ=1 but no bound on separate stretches; material metric C=JᵀJ, pressure cancels directly in W=JᵀJ'−J'^TJ but indirectly affects rotation through noncommutation of stretch, no spectral gaps.
- Actual strain-frame work: bf32d630, 10721192, 8fe95383, 953bdf55, bd36b98e. Largest axis need not dominate; exchanges between all three, exact clustered gap-free sum and four-zone balances. Whole-frame cancellation prevents assigning internal rotation as new dissipation.
- Local peak dynamics: e2edd8cf, 451fc651, c882a445, a2d6bc2. For ρ>0 at a nondegenerate peak, h=logρ, C=−∇²h, f=D_th; x*'−u=C⁻¹∇f and (log M)''=D_tf+∇fᵀC⁻¹∇f. Migration contribution nonnegative, slope switches upwards. Thus material deceleration alone does not force the global maximum to decelerate; gap-free variance a01a16c removes the need to label peaks (including degenerate peaks).
- Full pressure and mixed-viscosity response: cd5a9000, f7fcf481, 170445bf, 3f0b7e45. Far contributions controlled separately, but actual near pressure and mixed diffusion/conversion remain in one signed cumulative work. On three-time record test, required signed near work ≥.1425522334, or joint A_j L_j≥η², both branches. A gap in the upper, not the lack of a necessary lower, remains.
- Fixed-p thresholds and pressure geometry: 6e9428b5, ff9f8b72. Terminal 5/8 threshold of fixed L4 log-norm; strict trace enhancement in bounded A only. Full pressure P=(p−1)⟨(ξ·∇π)(ξ·∇h)⟩+⟨P⊥∇π·(ξ·∇)ξ⟩. Linear scaled pressure activity entails linear existing directional loss on causal time, but the pressure sign is not universal. The rest of the flow may transfer or replenish the activity; do not conclude the loss is a net brake.
- Current (3),(7),(8) connect all force, reaction, diffusion, migration and pressure pieces to exactly the same rate action. The sufficient upper must cover all these **simultaneously**; not a new scalar to be estimated independently of the dynamics.

## 5. NEMESIS: actual reaction-zone replay and the dense causal action

The original user archive has SHA256 9c35aae561a18d8cb29ee9f233d86b5bc0feae61da935dc8cc206d0361f257bb. From the native initial Fourier coefficients, independently evolve full dealiased complex Fourier velocity with SSPRK3 over native steps. N48 71 steps/13 diagnostic nodes, N80 165 steps/15 nodes; no external forcing or field resets. Use the same polynomial p4 norm and actual Galerkin equation. In finite Galerkin diagnostics, a_N=f−νΔγ/(4γ) includes the true Galerkin projection residual, independently checked against stretching, viscous gradients and projection. It is not the continuum a with the projection defect dropped.

Two initial intense sites, separated by >π/2 in torus distance, seed the two bumps in §3. Independently evaluate both stationary masks and translating masks: centers advance with the SSPRK3 stages of the actual Fourier velocity (direct trigonometric interpolation), masks translate but are not actual material regions. Width parameter κ=2 and 4; [A-only, B-only, overlap, outside] cover every point exactly. Actual q' computed from Eulerian ω_t and explicit mask motion, not by using (7) to manufacture the result. N48/80 initial centers discretely selected separately (not a matched path); pad-control run uses same N80 centers.

Results:
- N80 Z 1000 → 2001.923641586 (first overshoot), max replay relative reference Z error 5.51e−14. N48 to 1720.123584 only; earlier incomplete interval. Full reaction mean versus μ discrepancy ≤1.43e−14, pointwise weighted physical reconstruction mean abs ≤7.88e−15, density transport ≤1.11e−14.
- Across main N48/80 and all four mask controls, maximum nodal absolute residual of (7) ≤6.40e−14, (8) variance reconstruction ≤3.64e−12, flux-form between variance ≤1.60e−12; column sums ≤1.22e−13. Diffusive flux Fisher / its explicit cap (9) ≤0.163. The positive remaining variance is not an extra kinetic loss.
- Same-N80 padded quadrature control at pad189, 8 matching nodes and identical initial/material center histories: total reaction-variance relative difference ≤4.73e−7, between-zone relative difference ≤4.19e−14, weights absolute difference ≤4.45e−16. This validates the diagnostic quadrature (not the Galerkin-to-continuum solution).
- The striking N80 node i=24, t=.0018350359226, moving κ=2: actual between-zone reaction variance .8110596053, whereas blindly interpreting all q' as reaction gives 183.6851847. The actual four conditional reaction means are 51.4244, 52.1018, 52.4497, 52.4368 (nearly equal), yet the outside weight grows at rate +7.42542 and overlap falls −6.13105. Overlap actual intrinsic reaction is **positive** +.305398, mask motion −6.368751, physical advection −.062103, diffusion −.005597. Hence the observed falling overlap weight has the opposite sign to its actual reaction term. Its migration/flux is real in the diagnostic, not intrinsic loss of growth ability.
- On the first N80 Z-doubling with moving κ=2, outside normalized p4 share increases .156934→.402682; temporal approximate decomposition Δq=.245748 against integrated reaction +.229143, mask motion +.021610, fluid advection −.006039, diffusion +.000342 (stride-12 trapezoid q' endpoint discrepancy .000692). Overlap Δq=−.063305, integrated mask motion −.054905, reaction −.007044, advection −.001220, diffusion −.000052. No rule that every change of diagnostic membership represents a physical reaction.
- N80 ∫V_reaction/B dt=.0015658408. Moving κ2 between contribution .00024875981 (15.89%), κ4 .00034070476 (21.76%); most is **within** these broad zones. Fixed κ2 .00024280935; κ4 .00033662756. At final node moving κ2 V_between=1918.947939, V_within=10521.490972, V_reaction=12440.43891. A four-zone average alone conceals most growth competition.
- On the same N80 stride-12 clock grid, weighted ∫(1+s)F_c ds≈−.11811587, reaction variance contributes +.56253595 (within +.46944292, between +.09309303 at κ2 moving), remaining signed response −.68065182. Thus measured reaction competition cancels ~82.65% of the negative remainder's weighted action; the exact shared diffusion cancellation was already performed. This is a finite accumulated comparison, not a universal ratio or a permanent brake.

Dense independent clock replay: compute the Eulerian Y'' directly from the actual projected w_t,w_tt at all 166 N80 native time nodes using the polynomial I4 moment (pad105). This includes full NS evolution with actual pressure implicit in the Leray projection. The individual pressure/viscosity split was previously audited, but this dense scalar derivative is an independent whole-field cross-check. Then integrate the exact clock identity (3) and compare at different strides of the **same** path.
```
S=595.6385115554, E_w=.030436799704,
q⁻² log(1+S)=2.496606024108, excess=−2.466169224404.
G exact=.342131051700, G trapezoid=.342145284539.
∫(1+s)F_c ds=−.119384690807;
(1+S)g(S)=.176212847821; qE_w=.048698879526.
```
The (3) temporal residual using exact endpoint G is 1.40e−5 at stride1, 5.56e−5 at stride2, 2.22e−4 at stride4 and 8.97e−4 at stride8. Reconstructed t error 4.88e−8, 1.95e−7, 7.79e−7, 3.11e−6 respectively. This tests quadrature on native nodes, not solution time-step refinement. The finite prefix is far below the eventual necessary excess threshold but that **does not** provide a universal upper or imply later regularity. Measured g is positive at the endpoint and does not monotonically fall.

Reproducers and raw results: `fixed_p_cumulative/p4_zones.py`, `p4_clock_dense.py`, `zone48.json.gz`, `zone80.json.gz`, `zone80pad7.json.gz`, `clock80.json.gz`, `zone_clock_summary.py` (decompress JSON before running the summary), `zone_clock_summary.json`. Zones use padded grid96/160, pressure action was separately verified using full pressure gradient. Periodic Galerkin diagnostics only; no R³ continuum error certificate, no extrapolated infinite renewal.

## 6. The actual remaining decision

**Proven:** within the admissible strong NS class, full signed time history must meet (2) and the earlier terminal threshold before a genuine singularity could occur. Full pressure consumes only already-present geometric loss in the joint square; total pressure has either sign across admissible initial states. Actual changes of weighted regions depend independently on flux and reaction, with all transfers accounted once. The countable class sieve grows without changing admissible data.

**Open:** give a universal cumulative upper of the exact common expression (3) on sufficiently late causal subsequences, or another valid continuation barrier including the complete causal history. Use the spatial reaction hierarchy to identify where compensation occurs, and the previous A/B near-response adjoint bridge to attempt control of the same high-intensity regions. A has a strict enhanced trace requirement and finite-window overlap; B has no uniform critical bound, including rare exceptional cohorts, and must retain its genuine distribution. Neither has a proven full upper. It is not sufficient to bound one material particle, impose a sign for pressure or viscosity on a higher-order norm, or treat a migrating observation region as a material set.

This is why the next experiment should compare material neighborhoods, moving observation zones, and multiscale subzone reaction after removing both fluxes, on the **same path and same clock**, while retaining full pressure response and all three directional deformation channels. No universal monotonicity assumed.