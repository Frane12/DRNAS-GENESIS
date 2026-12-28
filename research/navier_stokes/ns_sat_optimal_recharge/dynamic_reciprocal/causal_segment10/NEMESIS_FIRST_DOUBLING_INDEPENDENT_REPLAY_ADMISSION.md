# NEMESIS first complete numerical doubling replay — frozen admission

28 Dec 2026. **Pending numerical control; no continuous first-passage or R³ theorem.** Starts from immutable original extreme t0 polynomial in evolve.py (U0=100.010016, Z0=M0=1348.250064, ν=10⁻⁸). Original adaptive numerical history remains intact; these are separately evolved independent finite Galerkin replays of the same datum, not a byte-identical continuation of its old checkpoint path.

## Exact invariant Fourier cell

The four original conjugate wavevector pairs lie in the additive lattice Γ=3ℤ×4ℤ×2ℤ. Every quadratic convolution of supported fields remains in Γ; Leray multiplication and the heat term are diagonal in wavevector and preserve it. Hence the finite spherical Galerkin solution and its RK stages starting from this exact datum remain on Γ by induction (also the smooth continuum periodic solution preserves its three translation symmetries by uniqueness on its smooth interval). No assumption about small amplitudes of reachable modes; every reachable physical mode within the original spherical cutoff is included.

Compute on the symmetry cell with physical frequencies 3m_x,4m_y,2m_z and grid lengths n_i=2ceil(N/(2d_i)), d=(3,4,2). Since d_i n_i≥N>3cut, quadratic convolution cannot alias onto an active receiver, while all available donor modes are included before full Leray projection. The reduced grid 64×48×96 for N192, 76×56×112 for N224 is exact structural economy (roundoff only), not artificial donor filtering. A deterministic N48 preflight compares both immutable datum and a random solenoidal Γ-supported field against original full native FFT and checks unsupported contributions; no evolution begins if preflight fails.

## Frozen independent controls

Three lanes from t0: N192 dt=5×10⁻⁵, N192 dt/2, N224 dt=5×10⁻⁵. Original physical spherical cut N//3−1. Every candidate RK stage and endpoint retains original tail ≤10⁻⁴ and conservative Fourier velocity CFL h·cut·sum|û|≤.2. Numerical horizon .063 (brackets old observed first doubling .06045→.06105). 16 min native time guard, 22 min overall native + read-only postprocess guard and 30 min Action lane wall. No run past first observed doubling, no late restart, no adaptive relaxation. Preserve cutoff or wall failure.

First numerical crossing only, not a certified continuum event: save the left and right actual accepted proposal spectra and their Z; refine the last step by recomputing actual fractional RK4 from its accepted left state, with time bracket tolerance 10⁻¹¹ and true numeric threshold residual. No interpolation. Intermediate exact-ODE crossing time is not proven. Store original accepted native sequence SHA and all signed per-step scalar history, actual common-time field samples every .005 and at .06045, bracket and final fields. Temporary sparse all-step states support direct recomputation of full native nonlinear terms once per step; reproducible from immutable datum, fixed step and stored last fractional step. No reduction to a few unobserved scalar endpoints.

At C=1, late window length 1/M²=5.5012211099e−7. If in final accepted step, evaluate genuine fractional RK4 state at that time from the actual step's left state (not interpolated), compute signed terminal Duhamel endpoint contraction, phase margin and approximate energy; otherwise explicitly abstain. Same numerical controls and limits apply. The actual old heat gate uses νλ(b−s)≥1 at j=0; expected structurally empty on these supported finite modes, not assumed in general. Use Λ_*=a_0/2 (<a_0) for the actual low correction with cap Λ_*(M/Z0)^(3/5). This is j=0 and does not address unbounded record thresholds.

## Full signed temporal Gram increments

For accepted native step endpoints (t_i), let (z_i=H_{t_i}P_Bu_i), (g_i=z_i-z_{i-1}), (y=z_0), (e=z_{last}-y). With real λ-weighted Fourier inner product (∇ pairing),
[
 ||\nabla e||²=Σ_i ||\nabla g_i||²+2Σ_i \langle\nabla Σ_{k<i}g_k,\nabla g_i\rangle.
]
Every signed old/new increment (2\langle \nabla y,\nabla g_i\rangle) telescopes exactly to the phase cross term. Numerical step endpoint differences are authentic semigroup increments along one replay, not an exact continuum Duhamel integral by themselves. Direct all-step N contractions ∫<N,q> ds are compared with the endpoint I, retaining positive/negative data and quadrature defect, no pointwise sign assumption.

At every native sample use full projected nonlinear dynamics, Φ=L H_s e/M, q=Φ−<Φ,u>u/U. On actual low receiver, retain low correction −h<N,u_L> and high <N,Φ−hu_H> separately. Split Φ by old heat age and, for diagnostic fresh partition, physical transition λ≤M/U0 vs larger receiving λ. This is a fixed j=0 diagnostic, not equivalent to the theoretical extreme λ≈M² selector (explicitly report empty at these native cutoffs). The three actual doubly projected pieces have six independent Gram components and signed injection sum; store every row and exact discrete stock differences. No omission of moving-age membership; all endpoints included, no claim of continuum derivative. Numerical B, δ, Θ, P, AP, M/P² and E/D clocks measured with physical time and actual Z, including sampled off-record variation. No new master viscosity or J_E/A debit, ¾D₃ untouched.

## Frozen matching decision

Compare all actual common-time sample fields and each lane's own refined terminal field. Require homogeneous H² relative <10⁻⁶; U,Z,A,P common sample relative <5×10⁻⁷; signed summary relative <5×10⁻⁷; complete first numerical root residual <10⁻⁸ relative, all original stage tail/CFL gates, direct signed source quadrature defect <10⁻⁵ relative and temporal Gram endpoint telescopes. If any lane missing, failed, or gate rejected, complete matched numerical certificate NOT ACCEPTED. No continuation of next record until first gate and fresh resource review. A passing finite Galerkin gate is still not rigorous continuous first-passage certification or global R³ regularity.

## Run admission

Initial run 52278529770 queued with known status-file bug (flush after close). This was detected before intended computation and repaired only the status flush, then explicitly cancelled to avoid duplicate heavy replay. Cancellation request verified by job 161673072068. Repaired run [52278635712](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52278635712), pinned commit 6994ba146cba068384ecd66e8636d96a942f9302. Original cancellation preserved, no results from it promoted. No gate changed to rescue a witness.

**GLOBAL REGULARITY — OPEN.**
