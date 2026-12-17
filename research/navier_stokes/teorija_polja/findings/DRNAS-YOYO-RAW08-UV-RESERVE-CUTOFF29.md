# DRNAS YO-YO — UV reserve cutoff, narrower intermediate band 29

17 December 2026. Targeted continuation of ULTRAVIOLET-ADDITIVE-ERROR28 (df7316192ae0f96e5df1e5ce3108ac40d4491927), SIGNED-STRESS-RESERVE19 and DIRECT-RESTART18. Parallel REV3.29 addresses material logarithmic deformation, not this fixed spectral reserve. One target: reduce the upper extent of the remaining band from O(K^(7/4)) to O(K^(5/4)) by charging a DISJOINT portion of the already existing viscous remainder, rather than estimating a second absolute additive error. No claim of bibliographic novelty, no proof admission.

## 1. Exact signed upper bound, R3

Smooth real solenoidal finite-energy unforced NS prefix [0,T), nu>0, sufficient regularity/decay, physical L2 and unitary Fourier with radian wavevector. Keep the original fixed W=clip((r²-K²)/(3K²),0,1), B*=sup_[0,T) ||P_{>=K/2}u||²/2, rho=1/16, alpha=2nu K², Q=K0^(1/3)K^(2/3)<=K/2, b=P_{>=Q}u. The exact F equation from 19 is

    F' + alpha F = J_far + J(b) - nu D_extra,
    D_extra = integral (r²-K²) W |uhat|²,
    J(b) = -<Wb,(b.grad)b>.

Fix L>=3K, R=L+2K, c=P_{<=R}b, h=b-c, c_*=P_{>L}c, v=(1-W)b=(1-W)c. Since the test has frequencies <2K, the support/cancellation identity in 28 implies

    Delta J = J(b)-J(c)
            = -<grad v, h tensor h + h tensor c_* + c_* tensor h>.

Use conventional gradient (grad v)_ij=partial_j v_i. Write G=||grad v||_infty (Frobenius), H=||h||2, C=||c_*||2. Then

    |Delta J| <= G(H²+2HC) <= (5/3)G(H²+C²).

Last inequality follows by completing the square: (5/3)(H²+C²)-(H²+2HC)=(2/3)(H-3C/2)²+C²/6. The orthogonal supports give H²+C²=||P_{>L}u||². Let D_hi and D_lo partition D_extra at L, with >L and <=L respectively, not at R. W=1 above L, so D_hi >= (L²-K²)(H²+C²). Consequently for every time,

    |Delta J| <= (5/3) G D_hi/(L²-K²).

No uniform sign of the ultraviolet return. This is a joint accounting on the actual field, not a separately evolved truncated NS solution.

## 2. Deterministic upper cutoff from the exact energy identity

E=||u||²/2 <= E0. For the actual complementary ramp phi(x)=1 for 0<=x<=1, (4-x²)/3 for 1<x<2, zero above 2, Fourier Cauchy gives the sharper fixed bound

    G <= G0(K) = sqrt(E0) K^(5/2) sqrt(796/567)/pi.

Indeed the unitary inverse-transform norm bound is (2pi)^(-3/2) sqrt(2E0) times sqrt(4pi K^5 integral_0^2 x^4 phi(x)^2 dx). The dimensionless integral is exactly 796/567; the omitted modes below Q only decrease it. Units: G inverse time, D_hi energy/length².

For any fixed 0<eta<1 choose BEFORE evaluation

    L_K² = max(9 K², K² + 5 G0(K)/(3 eta nu)),
    R_K = L_K + 2K.

Then |Delta J| <= eta nu D_hi on the WHOLE smooth prefix, with no small critical-tail assumption, no division by B*, no averaging of phases. In particular

    J(b)-nu D_extra <= J(c)-nu D_lo-(1-eta)nu D_hi
                    <= J(c)-nu D_lo.

At fixed nu,E0>0 and fixed eta this R_K is O(K^(5/4)), versus the O(K^(7/4)) additive-error route in 28. The tradeoff is that a portion eta of the same high reserve is used and cannot also be counted against J(c). This is not a uniformly stronger numerical bound than 28, which retains the whole reserve and controls an additive error. This cutoff is still not proportional to K and is not an adjacent-shell locality theorem. For E0=0 the solution is trivial. No derivative of a moving projection; L,R fixed for each K.

## 3. Conditional P0 continuation, same original eligible windows

Define C_band(K) as sup of the positive part of the signed integral of exp(-alpha(t-v)) [J(c)(v)-nu D_lo(v)] dv divided by B*, with the original RAW08 eligible intervals Z>0 in the interior, length <=1/(nu K²), and zero convention when B*=0. Alternatively retain -(1-eta)nu D_hi for a weaker sufficient condition. By the pointwise upper bound C_K <= C_band(K) where C_K is the original effective near-memory functional of 19. The remote estimate of 17 is unchanged. Therefore DIRECT-RESTART18/19 gives the same sufficient condition

    limsup_(dyadic K->infty) C_band(K) < 3/16.

The two-octave tail recurrence is the existing one; no new additive UV error, no new energy sink, no change to the original S_K threshold. We have NOT proved this strict inequality. Material signed pressure traction, deformation action and B_hi record constraint remain separate; no same-trajectory spectral-to-volume lower bound was obtained. R3 OPEN.

## 4. Executed independent finite tests

Local Python/NumPy, seed171229. 10000 exact Fraction checks of the quadratic inequality, zero failures; exact radial integral 796/567. Five projected real Gaussian fields generated once on a 24^3 grid, retaining cube max_i |k_i|<=7, zero mean, normalized T3 spatial means and unit L2 norm. Embed same coefficients on N32 and N48, projection and normalization identical, products computed on full grid then masked. (K,Q,L)=(1.25,.5,3),(1.75,.75,4),(2,1,4.5), R=L+2K. These test cuts have L>2K; the proof's sufficient L>=3K is merely a conservative cutoff choice, the core inequality needs L>=2K. Use eta=.5 and choose nu=1.01*(5/3)*Gcap/[eta*(L²-K²)] with Gcap=sum r|vhat|, the finite-series gradient Fourier envelope; verifies the conditional absorption algebra, NOT an independent test of the R3 G0 constant or a fixed-viscosity trajectory. 30 correlated static cases (15 distinct fields/cuts across two padded grids). Compare independently the signed advective work and complement stress, check full reserve partition and one-sided inequality. Results:

    maximum absolute identity defect 3.8163916471489756e-17
    maximum |Delta J| / [(5/3) Gcap D_hi/(L²-K²)] = .00013198282800684101
    minimum signed upper-bound margin 9.093470088658142
    finest signs 9 positive, 6 negative
    max N32/N48 difference of Delta J 2.992397996059992e-17.

All assertions pass. This is fixed-polynomial padding consistency, not evolved grid convergence or dt convergence. Initial output serialization of numpy.int64 failed after all assertions; corrected serialization only and reran successfully. Script SHA256 a35f906c8c455db86a8fde8a54646557f3cf142f5bc15476483e05c79a9b2fb7; results JSON e725317e374a2119e63a543ed309fd144de9707151300eb76275a0e8d7ccaca9, local files not separately transferred to GitHub. Reproduce with normalized FFT norm='forward'; for each field/cut compute Jb and Jc via -Re sum conj(W*b)*FFT((b.grad)b) (and c), the stress via spatial means of -partial_j v_i*(h_i h_j+h_i c_*j+c_*i h_j), D_hi and D_lo via their exact Fourier sums, and Gcap via sum r|vhat|. Use identical input coefficients, nu rule and parameters above.

### Adverse exact periodic initial operator (new, not time evolution)

The cutoff cannot simply be replaced by a fixed small multiple of K with no amplitude/viscosity dependence. On normalized (2pi)^3 take K=1,Q=.5,L=3,R=5, nu=1/1000, and divergence-free mean-zero field
    u=(0,A sin x,0)+B(1,-1,0) cos(4x+4y)+C(4,-5,0) cos(5x+4y),
    A=B=1, C=1/5.
Both high modes lie above R, c is the low mode with J(c)=0. Complement contraction gives exactly Delta J=9ABC/4=9/20, D_hi=31B²+820C²=319/5. Thus Delta J/(nu D_hi)=7.05329153605 >1. For whole-field reversal, J changes sign and reserve does not. Verified by exact rational arithmetic and independent N32 FFT of explicit trigonometric field: J=+/-.44999999999999996, D_hi=63.8, max spectral divergence 3.38e-15. This violates absorption at the deliberately insufficient cutoff only, not the derived adaptive cutoff, a fixed-data R3 asymptotic result, or regularity. It is an admissible initial field of the full unforced NS, not forced scalar dynamics.

## 5. Operations and next

Read actual HEAD 53c8fdd1f62f76aac991ed4c0881f86e7894e444, canonical P0, issue416, #300 comment7791056260, 17–19 and 28, RAW-MID-BAND11/RAW-RESERVE09/RAW-GRAM-UV34 and CLOCK11. GLOBAL_SYNTHESIS has 413 nodes and 7 open priorities. Three new parallel commits c654ef50,4d428360,53c8fdd1 report REV3.29 full logarithmic deformation and correction of endpoint versus all-sample determinant residuals. Four local related T3 restarts to 3.2, N32/N40 dt .02/.01, endpoint log-action/cap .8889–.9022, N40 dt half change 5.92e-8, max all-time determinant defect 6.06056e-7, maxima of marker gradient not spatially converged. These are repository-reported runs, not independently replayed here; binary checkpoint transfer pending there. No new complete RAW08 upcrossing. Critical label volume K^-3 still permits summable deformation cost; no double payment.

Latest 20 Actions runs completed, zero queued/in_progress, zero runs at starting HEAD. Scoped runs 49648202110/49648784770/49649696068/49654108754/49660793690 have unchanged 14/10/17/12/1 successful jobs and 54 unexpired artifacts, IDs checked; last 15 artifact IDs unchanged. Latest skip job153992765863; orchestrator failed job153990944416, two successes and one skipped in run49959347987. Prior audits of these logs noted in 18, no new run/job/artifact IDs to download, no confirmed new successful CI after repair. Clock11 matched shape/Re archive threshold diagnostics and exact same-Re counterexample already done. Independent nu-only and matched-Re nonlinear phase/scale/coherence histories not completely inventoried; 256 native run linkage not established; 18 continuous RAW08 interiors still unverified. No new full historical archive audit. No DNS/native CORE dispatch (NOT_RUN), no change to schedules, thresholds, or proof ledger. Background only: Aluie & Eyink (2009), DOI 10.1063/1.3266948, on scale locality in turbulent inertial ranges; no transfer of their hypotheses or results to our fixed-data criterion.

Next single priority: use the narrowed [Q,R_K] work and remaining D_lo on actual full late-record windows, or derive a distinct cancellation in that band. Do not spend further cycles on the already paid UV return. R3 OPEN.
