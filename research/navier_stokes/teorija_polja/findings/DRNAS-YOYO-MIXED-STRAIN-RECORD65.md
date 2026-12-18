# P0 YO-YO — signed mixed-strain record cost and harmonic summability (65)
18 Dec 2026. Start/prewrite HEAD f2cf6144fb2894bcc5ceb0699c725fc0bb0ae2d8. Canonical directive blob 1248f2428c3ffe663bddb564dea57701696b4743. Read RECORD64, CORE-P0-SPECTRAL-ESCAPE-SIGNED-CLOCK, HARMONIC-COST07 6.40R, #300 clock directive and #416 including 7832052215, 7832087499, 7832114244, 7832329585. This is a refinement of the existing enstrophy P0 criterion, not a second proof obligation, not the quartic pressure B_hi of 6.40R, and not a bibliographic novelty claim. The mathematically distinct step is to polarize the integrated cubic strain identity before taking a bound, retaining the low-share factor previously discarded.

## Exact (smooth solenoidal finite-energy R3 regular prefix; also periodic with consistent integrals)
E=||u||_2²/2, Y=||curl u||_2², X=||grad curl u||_2², P=int omega^T S omega, S=sym grad u. E'=-nu Y and Y'=2(P-nu X). Fix sharp Fourier cutoff M on each record, l=P_<M u, h=u-l, A=S_h, C=S_l, Y=Y_h+Y_l. Write Pself=int omega_h^T A omega_h and Pmix=P-Pself as in RECORD64. Assume enough smoothness and integrability for integrations by parts; all estimates are on compact regular prefixes and then pass to a hypothetical first singular time. Pressure pairing cancels globally, but pressure is not assumed to vanish locally.

Integrated cubic strain identity (Betchov): int tr((grad u)^3)=0 by integration by parts and divergence-free (equivalently int det grad u=0, tr grad u=0); expansion with skew part Omega gives int tr S³=-(3/4)P since Omega²=(omega omega^T-|omega|² I)/4. Apply to u and h separately. Exactly
 Pmix=-(4/3) int [tr((A+C)^3)-tr(A^3)]
     =-4 int int_0^1 tr(C(A+sC)^2) ds dx.
Negative contributions are retained in this identity. In 3D any symmetric traceless H obeys tr H^4=(tr H²)^2/2 (eigenvalues sum zero). Therefore |H²-(|H|_F²/3)I|_F=|H|_F²/sqrt(6). Since tr C=0, |tr(C H²)|<=|C|_F |H|_F²/sqrt(6); the matrix constant is sharp (e.g. H=diag(1,-1,0), C=diag(-1,-1,2)). Integrating, Fourier orthogonality int A:C=0 and int |A|²=Y_h/2, int |C|²=Y_l/2 yield
 |Pmix| <= (2/sqrt(6)) ||S_l||_{infty,F} (Y_h+Y_l/3).
This is an absolute upper bound on the signed exact mixed work, not an assertion of its positive sign.

## Record cost with actual low enstrophy fraction
R3 unitary Fourier normalization: ball volume 4pi M³/3 and Cauchy imply ||S_l||_{infty,F}<=M^(3/2) sqrt(Y_l)/(sqrt(12) pi). No Lp sharp multiplier theorem assumed. Put f=Y_l/Y in [0,1], c= sqrt(2)/(3pi). The exact global ledger on J=[a,b] is log(Y(b)/Y(a))=B+L, B=2 int_J(Pself-nu X)/Y dt, L=2 int_J Pmix/Y dt. Hence
 |L| <= c int_J M^(3/2) sqrt(Y) sqrt(f) (1-2f/3) dt
     <= c sqrt(D_J/nu) sqrt(F_J),
 D_J=E(a)-E(b)=nu int_J Y dt,
 F_J=int_J M³ f(1-2f/3)² dt.
For a doubling and deficit delta=log 2-B>0, necessarily
 D_J F_J >= (9pi²/2) nu delta².
D_J has units L^5/T², F_J T/L³, product L²/T as nu; B,L,f dimensionless. This does not spend the physical energy twice. No material pressure work is added, no monotonicity of Q, volume, or enstrophy imposed outside the selected final ascent. For a finite-time blowup candidate, D_J ->0 along disjoint late records; keeping a fixed positive B deficit would require unbounded weighted low-band exposure F_J. Small f by itself is insufficient because M grows.

## Stronger harmonic summability on the EXISTING adaptive P0 cuts
Use exactly the prior CORE-P0-SPECTRAL-ESCAPE-SIGNED-CLOCK construction: Y_n=2^n Y0; I_n first-hit interval, J_n final ascent subset (Y>=Y_n), D_n=nu int_{I_n}Y, sum D_n<=E0. K_n=K0 (Y_n/Y0)^(1/3)(n+1)^(2/3); M_n=2K_n frozen on J_n. q_n=sup_{J_n} f. Existing projected estimate gives sum q_n/(n+1)<infinity along hypothetical blowup. Here H_K=2Pself=-8 int det S_h, so B is precisely that prior signed clock B_n=2 int(r_n-1)dt/tau_X, tau_X=Y/(nu X), r_n=Pself/(nu X). The positive energy dissipation clock Theta=int nu Y/(2E)dt is distinct, and the 6.40R quartic epsilon=int 2nu(G+W)/Q dt is also distinct; no equality with these clocks or 6.40R B_hi is claimed.
Using sqrt(Y)<=Y/sqrt(Y_n), we get
 |B_n-log 2|=|L_n|<= C0 (n+1) sqrt(q_n) D_n,
 C0=c(2K0)^(3/2)/(nu sqrt(Y0)).
Thus by Holder with exponents 3/2 and 3,
 sum_n |B_n-log 2|^(2/3)/(n+1)
 <= C0^(2/3) (sum_n D_n)^(2/3) (sum_n q_n/(n+1))^(1/3) < infinity.
This strengthens the old first-power harmonic error integrability at small errors; it uses both existing low-band escape and actual energy expenditure. On any record where B<=log 2-delta and q_n>0, D_n>=delta/[C0(n+1)sqrt(q_n)]. q_n=0 forces L=0. The sign of B itself is not controlled by this estimate. Indeed on most late records in harmonic measure, hypothetical blowup would need high-only net signed work close to log 2 despite vanishing low-band fraction. This does NOT exclude such a trajectory: the high-only term can still pay the full record. Next sole mathematical target: its signed temporal activation/cancellation via the projected high-band dynamics; stop trying to bound mixed supply alone as if sufficient for regularity.

## Verification and provenance
Executed local Python check.py (SHA256 5082888e88be2c4ff576ad0dd4e90ed4fad91b681264f5731238d073e514ce28), results.json (6108de11b6107d33974e6c6265b5b98e4e1f24a5c66aaf640c2f393af33e0a20). 10,000 exact integer matrix triples of checks (quartic trace, contraction bound, cubic polarization), sharp diagonal equality. One 3D solenoidal six-mode trigonometric initial field and its sign reversal on N16/32/64; spatial mean Pmix=-1.96386755254 and +1.96386755254, max cubic-vorticity mismatch 5.3291e-15. N64 sampled absolute cap 246.75917, deliberately loose; sampled infinity norm is not a certified continuum upper bound. These are static quadratures of a fixed polynomial, not evolved grid/dt convergence, independent DNS, or NHC. No new archive fields processed or new physical findings claimed from the old IDs; no fresh RAW08 windows. Literature context (distinct dissipation-wavenumber regularity approach): Cheskidov-Shvydkoy arXiv:1102.1944.

## Operational ledger
Actual HEAD as above; all 54 priority jobs and same 54 artifact IDs checked (runs GEOMETRIC23 49648202110 14, IMPULSE24 49648784770 10, UNIFIED25 49649696068 17, EVENT26 49654108754 12, EPSILON27 49660793690 1). Latest repository runs list and status-specific checks in_progress/queued/requested/waiting/pending all zero; no new run IDs after 50195476214, same orchestrator 50194620391 (3 success, 1 skipped) and CORE continuation (1 success). Artifact metadata IDs/digests reread, not new binary download; prior inspected logs not duplicated. Also rechecked RECHARGE08, MATERIAL01 original/repeat, Lagrange02 and known NEMESIS50065099119 listings, no new IDs. New parallel reports #416 7832052215, 7832114244, 7832329585 distinguish fixed-window and material packet local rates from conserved transfer; latest central material z +2.13289%, remote -4.98820% but not proof of causal transfer. No duplication of these replays.
CLOCK: existing Lagrange pair scaled64 (A=1,nu=.035) vs strong64 (A=2,nu=.07), both N64, known IDs 17068896496/17068466956; not a new experiment or a verified new threshold result. Existing CLOCK52/53 negative controls and censored thresholds retained. Historical scale/coherence/torus inventory incomplete, no new full matched-Re holdout, no verified uncovered dispatch. Native CORE/NEMESIS/NHC NOT_RUN. Global R3 OPEN.
