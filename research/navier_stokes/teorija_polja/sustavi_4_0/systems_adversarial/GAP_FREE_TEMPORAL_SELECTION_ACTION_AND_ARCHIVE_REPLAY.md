# Gap-free full-fluid acceleration measure: temporal variance, migration and handoff
2027-01-01. Exact continuum identities for smooth unforced NS on R³ (sufficient decay and all required derivatives in L²∩L∞ on compact smooth subintervals), or T³. Finite periodic simulations and a separate independent archive replay. Follows a2d6bc2a0a18df38d19185fb791e396eef2f5a55. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## 1. One field, no moving eigenbasis, no maximum labels (DOKAZANO)

Put ρ=|ω|, h=logρ where ρ>0, f=D_t h, d=ν∆ω, F=Sω. For even p≥4 define
 I_p=∫ρ^p, Y_p=(log I_p)/p, γ_p=ρ^p/I_p, ⟨g⟩_p=∫γ_p g.
On the torus use spatial means consistently. For a nonzero smooth field, using incompressibility and actual material differentiation before integrating:
  Y_p' = μ_p=⟨f⟩_p,
  D_t γ_p = p(f−μ_p)γ_p,
  Y_p'' = A_p+V_p,
  A_p=⟨D_t f⟩_p,
  V_p=p(⟨f²⟩_p−μ_p²)=p Var_p(f)≥0.                         (1)
At zeros the formulas are interpreted by the polynomial derivatives of I_p:
 I_p'= (p/2)∫m^(p/2−1) D_t m,
 I_p''= (p/2)∫m^(p/2−1) D_t²m+(p/2)(p/2−1)∫m^(p/2−2)(D_tm)², m=ρ².
Hence no division by the Hessian of a local maximum, eigenvalue gap, artificial resetting, or choice of one material label. The normalized density evolves on the same velocity u. Its time-dependent weighting is essential; replacing γ_p by a fixed mask loses V_p.

The exact geometric action:
  V_p=(4/p)∫|D_t √γ_p|².                                    (2)
In fixed material label coordinates X(a,t) the flow preserves volume, so √γ_p(X(a,t),t) is a unit vector in L². Its squared-speed action is exactly (2). For any complete interval [s,t], smooth nonzero evolution, the spherical distance between these two material-label vectors is d=arccos ∫√γ_p(X(a,s),s)√γ_p(X(a,t),t) da. Integrating curve length and Cauchy gives ∫_s^t V_p≥4d²/[p(t−s)]. For disjoint label replacements of fixed positive d this is a real time-action lower bound; it is NOT a second kinetic energy expense and vanishes as p→∞ for fixed-length interval. No assumption that such replacements must occur or that their action is bounded.

For any measurable nonnegative spatial partition χ_i with sum one, q_i=⟨χ_i⟩_p, μ_i=⟨χ_i f⟩_p/q_i on q_i>0. Total variance exactly
 Var_p(f)=Σ_i q_i Var_{p,i}(f)+Σ_i q_i(μ_i−μ_p)².
Zeros have zero contribution. If the partition moves smoothly, q_i'=⟨D_tχ_i⟩_p+p Cov_p(χ_i,f). Thus within-region growth-rate differences and competition between regions are separated without losing masks' transport or double counting. This is compatible with the 4 true spatial observation zones in a2d6bc2a, not an assertion that the mask is a material mass.

## 2. Full pressure, viscosity, and signs

At ρ>0, let φ=D_tω=F+d. Then
 D_t f = |(I−ξ⊗ξ)φ|²/ρ² − f² + (ω·D_t²ω)/ρ²,
 ξ=ω/ρ,
 D_t²ω = −Hω+ν(∆S)ω+ν S∆ω+ν D_t∆ω, H=D²p.                 (3)
Indeed D_tS=−S²−O²−H+ν∆S and Oω=0 imply D_t(Sω)=−Hω+ν(∆S)ω+νS∆ω. Do not commute D_t and ∆: D_t∆ω=∆(D_tω)−(∆u·∇)ω−2Σ_k(∂_ku·∇)∂_kω. Pressure trace remains in H. In addition, direct scalar vorticity gives
 μ_p=⟨α−ν|∇ξ|²−ν(p−1)|∇h|²⟩_p,
 α=ξ·Sξ.
Equivalently the last term is −4ν(p−1)/p² times ||∇√γ_p||². Temporal selection action (2) and spatial smoothing here refer to the SAME actual field; neither supplies an extra energy reserve.

For the periodic Galerkin replay, r=actual acceleration minus full pointwise acceleration,
 φ=F+d+e, e=curl r,
 D_t²ω=the four continuum terms in (3)+(sym∇r)ω+S e+D_t e.
The code calculates r and r_t directly from the actual RHS derivative (including pressure and convection derivatives), and compares this full source against independent D_t^2ω from ω_tt, true u, relative acceleration and mixed spatial/time derivatives. Independent Eulerian differentiation of I_p gives Y_p''=⟨h_tt⟩+p Var_p(h_t) as another spatial-quad check. Both exact expressions converge only with adequate quadrature of the high power.

The periodic pressure split uses H_far=ball average of FULL Hessian at d=π/3 (multiplier 3 j1(d|k|)/(d|k|)); H_near=H−H_far. This is a fixed-distance smoothing/residual split, not independent sources, not a local singularity certificate. The actual signed pressure near and far contractions sum exactly; trace not discarded.

## 3. Taking the maximum WITHOUT nondegenerate branches (DOKAZANO on compact smooth prefixes)

Y_p→Y=log||ω||∞ uniformly on each compact nonzero smooth time interval. Upper via ||ρ||_p≤M^(1−2/p)||ρ||₂^(2/p), lower via a uniformly sized ball where ρ is within any fixed fraction of M (bounded spatial gradient and positive lower M). On T³ normalized measure gives same limit. On each such compact interval μ_p and A_p are uniformly bounded as p→∞: split ρ≥M/2 where f,D_tf bounded, and ρ<M/2 where weighted numerators of |f|,|D_tf| are bounded by (M/2)^(p−2) times integrals of ρ|φ|, |φ|², ρ|D_t²ω|. Denominator bounded below by the volume of a uniform ball times (3M/4)^p. These constants depend on the actual smooth interval, not uniform up to hypothetical T.

Integrate (1): ∫ V_p bounded on that compact interval by endpoint μ_p and ∫|A_p|. Extract subsequences A_p weak-* in L∞ and V_p dt weak-* as positive finite Radon measures. Distributionally
    Y'' = A + dμ_selection,     μ_selection≥0.                (4)
No strict maxima or finite number of switching peaks required. At unresolved ties/degenerated extrema the separate components need not have unique limits; total distribution Y'' is unique. This is a precise gap-free version of peak acceleration. It implies local semiconvexity of Y on smooth prefixes, NOT uniform control at a singular endpoint.

When there is exactly one isolated nondegenerate active peak, Laplace expansion of γ_p around the peak has covariance K^(-1)/p; hence V_p→∇fᵀK^(-1)∇f=(x'−u)ᵀK(x'−u), all three axes. For finitely many isolated nondegenerate competing branches with transversal ties, away from tie times the same limit holds. A two-branch tie with slopes f0,f1 produces the positive measure atom f1−f0 at upward switch; this also follows from the distribution derivative of max(Y0,Y1) and bounded A. Locally weights have Laplace amplitudes a_i∝det(K_i)^(-1/2), so switching of the soft measure is shifted relative to equal height:
 t_p−t_* = −log(a_1/a_0)/(p(f_1−f_0)) + o(1/p)
 for the leading equal-weight crossing, assuming other branches stay strictly lower. This is not a universal forecast from initial data. At transverse switch V_p has an O(p) peak, even for completely smooth fields; no plausible uniform pointwise cap on V_p across p can follow. Its integrated area, not spike height, is physical selection action.

A genuine cumulative target, with no labels or Hessian inverses, from (1):
 Y_p(t)=Y_p(0)+t μ_p(0)+∫_0^t(t−s)(A_p+V_p)ds.              (5)
A uniform upper bound for the signed last integral for even p≥4, every t<T finite, suffices to exclude a singular endpoint. Indeed pass p→∞ at each t to bound M, then X'=2P−2νY with |P|≤M X gives bounded H¹ and local continuation. Conversely classical continuation through T bounds the signed integral by smoothness. Thus this is a precise equivalent obstruction, NOT yet an upper bound. A stronger sufficient target is sup_p ∫_0^T(T−s)[(A_p)_++V_p]ds<∞. No need to impose future monotonicity of any branch. Infinite selection must be tested jointly with material action, not assumed incompatible.

No energy-only pointwise upper even for one fixed p: construct a compact solenoidal smooth velocity by cutoff vector potentials, agreeing in two disjoint small balls with local shears u=(0,x1,0) and u=(0,x1+x1³/3,0) in local coordinates; one may rotate either patch and add a third distinct patch without changing them. On the first inner ball α=0, ρ=1, f=0; on the second α=0, ρ=1+x1², f=2ν/(1+x1²). Pressure is canonical, and actual local vorticity PDE gives f exactly. For legal initial data u_λ(x)=λ^(3/2)u(λx) the kinetic energy is exactly fixed; on those scaled balls the f separation is at least cν λ². Each has fixed positive normalized γ_p mass (amplitude cancels), so V_p(0)≥p q1 q2 c²ν² λ⁴. This is a family of different admissible full NS initial states, not artificial rescaling along one trajectory or a singular solution. The only possible closure is cumulative same-fluid physics.

## 4. NEMESIS: variance captures the real three-axis switch without tracking peaks

New full T³ Fourier Galerkin simulations, same irregular reference initial state ν=.02 as a2d6bc2a, through .2. N32/64 diagnostic padding dt=.0025, N48/96 dt=.0025, N48/128 dt=.00125, N48/96 bandlimited vector interpolation to independent full 192³ quadrature dt=.00125 (dense .0025 around switch). The high quadrature uses retained full 3K-bandlimited vector fields; no label selection. Separate 11-node selected 256³ high-quad resolution control below. Actual Galerkin material vector identities close to ~5e−12. No continuum certification; high p requires separate spatial and temporal refinement; coarse p512 is deliberately retained as a failed control.

Independent previous three-peak trace (main a2d6bc2a) gives switch interpolant .063717467, jump .87280949; spline integration of active branch migration .19640835, material log acceleration −.32628949. Thus the finite-branch estimate of μ_selection mass is 1.06921783, not an assumption used in the present solver.

|p|∫V_p (q192)|∫A_p (q192)|integrated total|
|---:|---:|---:|---:|
|64|1.02543069|−.30568366|.71974704|
|128|1.05559920|−.31654895|.73905025|
|256|1.06257748|−.32161316|.74096432|
|512|1.06713649|−.32400502|.74313147|

The trend approaches the separate branch estimate without selecting a peak. At p512 actual finite-norm slope change .74190283 vs integrated .74313147, error .00123; pointwise independent Eulerian-material acceleration residual up to .04385. Thus p512 q192 is a strong diagnostic still REFINE, not certified. N48 q128 p128 time integration error 4.64e−7, spatial derivative discrepancy 1.39e−4; q192 p128 discrepancy 7.12e−11, temporal nonuniform integration error .00030. q128 p512 time/space errors substantial (integrated discrepancy .06333), q96 even larger; do not promote them. At 11 selected 256³ quadrature nodes the p512 independent acceleration residual falls to ≤3.03e−4 (versus .04385 at 192³); on 10 common nodes the largest absolute V difference is .04937 (peak at .065: 97.96191 vs 97.97072). This supports local spatial robustness of the spike, not a fully refined time integral at p512.
At q192 sampled V_128 peak 25.07235 near .0675, V_256=49.12053 at .065, V_512=97.97072 at .065. The true field is smooth there. Curvatures from previous independent tracked branches give log(a1/a0)=−.5268615 and leading equal-weight centers .06843/.06608/.06490 for p128/256/512. This explains the finite-power delay due to the three curvature axes. It is not exact peak timing: other finite-p shape/migration effects and quadratic terms remain.

p128 on q128, full actual signed material source integrals:
 intrinsic turning +.14710668; radial square −.04159894;
 near pressure −.30411388; far pressure −.05301560;
 viscous strain −.00132049; viscous vortex −.02784218; viscous acceleration −.03586151; finite projection +.00009648.
Total A=−.31654944, but actual selection V=+1.05529772. Full material pressure braking is not enough to stop selection. This is a finite NF periodic numerical observation and demonstrates why comparing negative material jerk to overall vortex maximum is insufficient.

## 5. Causal denominator and hypothetical external similarity competitor

For the common positive spatially constant b(t) of user-provided DRNAS_Kauzalni_nazivnik_3DNS(1).pdf, normalized γ_p and V_p are exactly unchanged by ω→bω, because f shifts by the common (log b)'. Y_p and μ_p shift, A_p changes by (log b)''. Use physical drift u=a/b, not a. The common denominator cannot hide the actual temporal selection action even on dense field measurements; at b=0 no such physical inverse is supplied.

For a hypothetical (possibly periodic up to orthogonal motion) similarity profile s=−log(T−t), y=x/√(T−t), ω=(T−t)^−1 Ω(y,s), if Ω∈L^p and its norm is periodic, then Y_p=(1−3/(2p))s+log||Ω||_p. Use actual rescaled material drift U+y/2, div=3/2 (DO NOT use div=0 in y). With g=(∂s+(U+y/2)·∇)log|Ω|, normalized periodic expectation,
 μ_p=e^s(1+⟨g⟩), A_p+V_p=e^(2s)[1+⟨g⟩+⟨D_sg⟩+p Var(g)].
The rescaled log-norm derivatives are 3/(2p)+⟨g⟩ and ⟨D_sg⟩+pVar(g). Over one actual period of length L the second averages to zero and the normalized sum integrates to (1−3/(2p))L. Thus the weighted signed action in (5) would diverge linearly in s along a true such profile; not a contradiction. This is an exact diagnostic for the claimed Alpöge–Buckmaster orbit if its accessible profile is supplied, not a verification or refutation of that claim. The external data remain inaccessible here; no values assumed.

## 6. Independent replay of user's supplied DRNAS_A_puni_tenzor_provjere(1).zip (partial NEMESIS reproduction)

Source ZIP SHA-256 9c35aae561a18d8cb29ee9f233d86b5bc0feae61da935dc8cc206d0361f257bb. No original ZIP published. Independently constructed full-complex Fourier code from archived initial coefficients (Hermitian completion, projection, SSPRK3), using exact archived time nodes only. No archived later states drive evolution; no supplied code executed. Recomputed true full stress p, C, plane and mean components, full pressure current and Hessian, signed α/transport and compensation R.
- N48: 71 time steps, 13 diagnostics, Z=1000→1720.123584000725 (stops below one doubling), relative Z errors ≤1.238e−14. Weighted P −.133235432965697, weighted R +.0627422705260, Cauchy gap 3662.53358062463.
- N80: 165 steps, 29 diagnostics, Z=1000→2001.923641586045 (grid endpoint overshoot), relative Z errors ≤7.31e−14; weighted P −.328540070131024, weighted R +.0761323338929611, Cauchy gap 5060.34487746411 (30.4957% ordinary integrated stress credit). Pressure/Hessian discrepancy ≤1.82e−12; full stress abs ≤5.24e−10 across controls, signed α/transport abs ≤1.78e−14. These independently reproduce archive full-field values, not branch A R³ proof.
- Static independent check of 245 stored snapshots across all seven archive runs: all 4×4 receiver Grams symmetric positive definite at sampled states, all 16 terms sum to full current norm within 1.39e−10; pressure rows close ≤2.28e−12, total ≤2.73e−12; zone R sums ≤1.40e−12. This is check of provided rows, not independent recreation of marker FV trajectories or fresh moderate/return tests. No separately maximizing mask currents or spending stress residual as physical energy. Source and derived comparison values in `soft_peak_variance`. Reproduce the main controls:

```sh
OPENBLAS_NUM_THREADS=1 python softpeak.py --N 32 --quad 64 --dt .0025 --sample .01 --out soft32q64.json
OPENBLAS_NUM_THREADS=1 python softpeak.py --N 48 --quad 96 --dt .0025 --sample .01 --out soft48q96.json
OPENBLAS_NUM_THREADS=1 python softpeak.py --N 48 --quad 128 --dt .00125 --sample .005 --out soft48q128.json
OPENBLAS_NUM_THREADS=1 python softpeak.py --N 48 --quad 96 --evalquad 192 --dt .00125 --sample .01 --out soft48q192.json
OPENBLAS_NUM_THREADS=1 python softpeak.py --N 48 --quad 96 --evalquad 256 --dt .00125 --sample .01 --out soft48q256_selected.json
python summary.py ../competing_peak_zones/trace_N48half.json.gz soft*.json.gz
python zip_fullstress.py ORIGINAL_USER_ZIP --N 48 --out zip48.json
python zip_fullstress.py ORIGINAL_USER_ZIP --N 80 --out zip80.json
python zip_static.py ORIGINAL_USER_ZIP
```
The selected q256 times are explicitly set in the script and not used as a complete time integral.

Status: exact gap-free variance, measured pressure and selection competition, and independent archive full-field replay verified. The actual time-integrated uniform bound in (5) is still missing, as is full R³ verification; no closure claimed.
