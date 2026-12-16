# CORE — finite Stokes memory of nested strain and nonlinear renewal gate
16 Dec 2026 UTC. Prewrite HEAD 93f6bcdb73a7916ac303dba6224e2af161c3a04f. Additive continuation of 998d9109 (nested-strain obstruction) and f6066f53 (first-order near/far gate). Reviewed REV3.18 joint perpendicular-amplitude mask in 058cb307 and index 93f6bcdb; preserve its independent P0 price. This note uses standard heat and dyadic multiplier estimates; no bibliographic novelty claim.

## 1. Uniform time-integrated INITIAL nested strain despite arbitrary instantaneous growth
For the compact solenoidal building block v_R(x)=R v_1(x/R) in 998d9109, the componentwise heat semigroup obeys
    ||grad exp(nu t Delta)v_R||_infty
      <= min(||grad v_1||_infty, C (nu t)^(-2) R^4 ||v_1||_1).
The first bound is heat-kernel contraction; the second follows from the L-infinity norm of the differentiated 3D Gaussian and ||v_R||_1=R^4||v_1||_1. Choose C1>=both constants. Split the time integral at tau_R=R^2/nu:
    int_0^infty ||grad exp(nu t Delta)v_R||_infty dt <= 2 C1 R^2/nu.
This is a norm bound, not a claim that the actual nonlinear strain at a particle decays monotonically. For R_j=R_1 4^(1-j), j=1..J, and alpha=M0/(2C) as in 998d9109, the entire linear initial strain stack satisfies
    int_0^infty ||S(exp(nu t Delta) alpha sum_j v_Rj)||_infty dt
      <= (32/15) C1 alpha R_1^2/nu,
uniformly in J, whereas its instantaneous origin strain is J alpha. Exact rational checks: sum_{j=0}^(J-1)16^-j=(16/15)(1-16^-J), and the factor 2 yields 32/15. Core rigid-rotation cutoff chosen as a fixed scaled shape has the same R_J^2/nu bound times M0; the optional energy-matching filler can be a fixed scaled compact shape with bounded amplitude and contributes a separate finite uniform bound. This is an exact estimate for the linear Stokes contribution of the previously constructed smooth R3 initial data; it is NOT a lifetime bound for the full nonlinear solution or its nested structures.

## 2. Full NS decomposition: separate old memory from newly generated force
On a smooth unforced decaying solenoidal R3 prefix, ell=u cross omega, Leray projection P. From (u.grad)u=grad(|u|^2/2)-ell,
    u(t)=exp(nu t Delta)u0+int_0^t exp(nu(t-r)Delta) P ell(r) dr.
Pressure is eliminated by projection, not assumed small or signed favorably. Use smooth Littlewood-Paley annular filters Delta_j, physical wavenumbers k_j=2^j k_0, j>=0, with a matching lowpass and finite overlaps. Use consistent fixed filters throughout. For a band-limited field f_j, insertion of a smooth enlarged annular cutoff and rescaling of the heat multiplier give
    ||grad exp(nu tau Delta) f_j||_infty <= C k_j exp(-c nu tau k_j^2) ||f_j||_infty.
For example derivatives of the smooth compact Fourier multiplier are bounded by polynomials in nu tau k_j^2 times an exponential; integrate by parts in its inverse transform and absorb the polynomial into a weaker exponential to obtain the L1 kernel bound. Integrate the exact Duhamel equation and use Tonelli on nonnegative norm bounds:
    int_0^T ||grad Delta_j u||_infty dt
      <= C/(nu k_j) [||Delta_j u0||_infty + int_0^T ||Delta_j P ell||_infty dt].
The lowpass term is bounded by C T k_0^(5/2) sqrt(2K0) by Bernstein and the original energy identity. Hence an explicit sufficient continuation criterion is
    int_0^T sum_(j>=0) k_j^-1 ||Delta_j P ell||_infty dt < infinity
at a putative finite endpoint T, for smooth initial data with finite initial sum. Indeed int_0^T ||S||_infty dt is finite by the preceding estimates, and either the maximum-vorticity equation or the H1 energy estimate yields continuation. No maximum-branch derivatives, fixed sign of pressure, monotonicity of Q, or new energy measure is required. This is conditional; the new force sum is not bounded universally here. Constants independent of J and terminal time; no claim that this criterion is necessary or sharper than standard critical regularity conditions.

## 3. Exact relation to the original dissipative measure and an observable
Let Y=||omega||_2^2 and dmu=-dK=nu Y dt. For nontrivial decaying solenoidal flow, Y>0 on the nontrivial smooth prefix (zero velocity case trivial). Bernstein gives an L2-based sufficient upper proxy for the renewal integral:
    int sum k_j^-1 ||Delta_j P ell||_infty dt
      <= C/nu int sum k_j^(1/2) ||Delta_j P ell||_2/Y dmu.
On any disjoint record intervals I_n, define E_n=int_I_n dmu and Q_jn=int_I_n ||Delta_j P ell||_2^2/Y^2 dmu. Then the contribution from those intervals is bounded by
    C/nu sum_n sqrt(E_n) sum_j k_j^(1/2) sqrt(Q_jn).
This is only an upper proxy, not a signed work identity; if intervals omit parts of the trajectory, those parts need separate control for this gate. The P0 REV3.18 masked force concerns b and omega_b with frozen cutoffs, and its V/(n+1) is not this full-field force or its frequency-weighted sum. No inference from small mask volume or finite unweighted price to finite renewal integral is valid without new estimates. Units: k^-1||ell||_infty dt and k^(1/2)||ell||_2 dt both L^2/time, divided by nu they are dimensionless; low term T k_0^(5/2) sqrt(K0) dimensionless. This retains the original energy account, not an additional dissipation.

## 4. Falsifiable next diagnostic
Use already archived full evolved fields, if present, with smooth annular filters and the actual pressure-projected full Lamb force. Compare initial heat memory and time integral of force response per band against direct strain, on matched evolved N/dt and recorded complete ascent intervals. Compute the band Duhamel residual before interpreting the renewal proxy. Do not equate signed force with norm or reuse the same reconstructed residual as independent evidence. The initial nested-strain family predicts linear impulse area uniform in stack depth, but nonlinear regeneration is unbounded by this calculation; measuring or bounding it is the next specific missing step. No new campaign needed before determining available time-history resolution. R3 OPEN.

## Operations
Actual main at start 93f6bcdb; reviewed intervening 058cb307 and index 93f6bcdb. Latest run 49915322266 job 153839354872 success and artifacts 17053476798/17053054923 unchanged from prior ledger (METHOD_STAGNATION, no proof admission already recorded). Orchestrator run 49912588715 artifacts 17052919887/17052307428/17051893948/17050899484 unchanged. No newer runs in recent list; no duplicate download or dispatch. REV3.18 reports 48 static T3 panels, max split residual 6.023589e-15, no evolved N/dt convergence; this is the orchestrator's result, not a new experiment executed here. No new full-state arrays, DNS, archive bytes or interval certificate analyzed in this cycle. This step is analytic heat-memory estimate and full NS renewal criterion, separate from the orchestrator's joint mask price.
