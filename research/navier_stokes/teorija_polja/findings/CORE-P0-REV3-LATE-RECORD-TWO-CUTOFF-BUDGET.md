# P0 REV3.13 — two expanding cutoffs paid by actual final-ascent energy

16 December 2026. Start HEAD e157edd1a9611a774b8654ccd8b0ed9855f9a993; prewrite HEAD fea62991c93f869d171b90c4ec7b1c564639760f. Integrates the existing REV3.8–3.11 line; parallel REV3.12 5cf2cadd and spectral-records preprint fea62991 reviewed, left unchanged. This is a relative refinement of the existing P0 criterion, not a bibliographic novelty claim, not a new independent campaign, and not a proof of global regularity.

## Exact on R3: pay exponentially expanding input and output ranges on final ascents

Smooth decaying solenoidal unforced NS prefix, sufficient Sobolev regularity, nu>0, E=||u||2²/2, Y=||grad u||2², Y_n=2^n Y0>0. Completed first-hit intervals I_n, final ascents J_n=[last touch of Y_n before t_(n+1),t_(n+1)]. Only on J_n is Y_n<=Y<=2Y_n. These intervals are disjoint up to endpoints and E'=-nu Y. Put
    Lambda_n=Lambda0 (Y_n/Y0)^(2/5),
    M_n=M0 (Y_n/Y0)^(4/9), M0>=Lambda0>0.
Cutoffs frozen on I_n. Write a=P_<Lambda u, b=u-a, C=curl, Y_b=||Cb||², Z_b=||C²b||²; N_mix=-Leray[(a.grad)u+(b.grad)a], H=P_>=Lambda Leray(b cross Cb). Then Y_b'=2(P_hh+P_mix-nu Z_b), P_hh=<C²b,H>, P_mix=<C²b,N_mix>. All pairings include the actual pressure projection. No future bound on Y is used except the first-hit definition.

The low-input Bernstein estimate in REV3.8 remains valid for any frozen Lambda. With C_j=1/(pi sqrt(2j+3)), j=0,1,2, C_mix=2 C_1+C_0+C_2,
    |P_mix| <= C_mix sqrt(Y_b Y) sqrt(E) Lambda^(5/2).
Indeed integrate the derivative of (a.grad)grad b to zero, bound the two differentiated products by ||grad a||inf sqrt(Y), the uncancelled (a.grad)grad a by ||a||inf Lambda sqrt(Y), and (b.grad)grad a by ||grad²a||inf sqrt(Y)/Lambda. Pressure pairs to zero. The unitary Fourier ball estimate supplies all constants. Also Y_a<=2 E0 Lambda_n², so d_n=2 E0 Lambda_n²/Y_n is summable (decays geometrically like 2^(-n/5)). Choose n0 with d_n<=1/2 for all n>=n0. On J_n, Y_b>=Y/2 and the exact endpoints give
    log(Y_b(t_(n+1)^-)/Y_b(s_n)) >= log(2-d_n) >= log 2-d_n.
Using dt=(-dE)/(nu Y), the exponentially expanding low inputs cost a finite amount:
    sum_(n>=n0) int_Jn |2P_mix/Y_b| dt
       <= 4 sqrt(2) C_mix Lambda0^(5/2) E0^(3/2)/(3 nu Y0).
This stronger cutoff is specific to final-ascent normalized enstrophy, NOT the previous cubic full-I_n ledger. The latter is not changed.

For the output split H_lo=P_<M H, H_hi=P_>=M H, P_lo=<C²b,H_lo>, P_hi=<C²b,H_hi>, Z_hi=||C²P_>=M b||². On R3 with the unitary Fourier transform,
    |Hhat(xi)| <= (2pi)^(-3/2) |xi| ||b||2².
It follows directly by integrating |xi|^6 over the ball that
    ||C² H_lo||2 <= sqrt(2)/(3pi) E M^(9/2),
    |P_lo| <= 2/(3pi) E^(3/2) M^(9/2).
Consequently on J_n, using Y_b>=Y_n/2 and Y>=Y_n,
    sum_(n>=n0) int_Jn |2P_lo/Y_b| dt
       <= 16 M0^(9/2) E0^(5/2)/(15 pi nu Y0²).
This removes the signed low-output work, not its squared force norm. It is not a claim that individual triads have a positive or small flux. The nonnegative low-output viscosity Z_b-Z_hi is discarded only in the upper bound for growth; it is not spent twice.

## Conditional sharper remaining force criterion

Let K be the sum of the two finite constants and sum d_n. Integrate the exact log Y_b identity and subtract the paid pieces:
    sum_(n0<=n<N) int_Jn 2(P_hi-nu Z_hi)/Y_b dt >= (N-n0) log 2-K.
Since 2(P_hi-nu Z_hi)<=||H_hi||²/(2nu) by completing the square with C²P_>=M b and H_hi,
    sum_(n0<=n<N) int_Jn ||H_hi||²/Y_b dt >= 2nu[(N-n0)log 2-K].
At a hypothetical finite first H1 breakdown, a liminf of the left side / N strictly below 2nu log 2 is sufficient for continuation. It now suffices to investigate interactions with BOTH input wavenumbers >= Lambda_n and output >= M_n, where both cutoffs grow exponentially in record index. This is an alternative necessary high-high force criterion, not an unconditional bound, not a uniform finite-energy regularity proof. The previous regression-credit signed criterion uses the full H at matched input/output; do not silently apply its invariant cancellations to H_hi alone.

A further exact average-budget refinement: allow Lambda_n=Lambda0 (Y_n/Y0)^(2/5)(n+1)^(2/5), M_n=M0 (Y_n/Y0)^(4/9)(n+1)^(2/9) on sufficiently late intervals (M_n>=Lambda_n eventually). Then d_n is still summable. The two paid costs on J_n are bounded by constants times (n+1) Delta E_n, where Delta E_n=nu int_Jn Y dt. Since sum Delta E_n<=E0, (1/N)sum_(n<N)(n+1)Delta E_n ->0 (split at any fixed index and bound the remaining average by the summable tail). Hence the same necessary asymptotic threshold 2nu log 2 holds with o(N) rather than a constant error. No arbitrary faster weight justified. Units: Lambda,M inverse length; Y L^3/t², E L^5/t²; P_mix,P_lo L^3/t³; both paid costs dimensionless; integrated force/Y L²/t, same as nu. No new energy account.

## Actual independent replay of the previously archived full 3D retained states

Downloaded artifact 16858375545 and authenticated hold72/states.npy SHA256 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3 against its metadata. N72, M23 retained cube, nu=.0025, solver dt=.0125, stored stride .025. Computed 36 N72 panels from stored indices at stride five plus endpoints and 6 N96 same-state padding panels; 34 distinct saved times, 40 valid panels, 2 excluded near-empty b at i=0 (B~4.59e-32). No new evolution; retained Galerkin tangents only. For each frozen nominal record label n use Lambda=1.5*2^(2n/5), M_out=3*2^(4n/9) in nondimensional periodic units (unweighted version). Full b_t=P_ret P_>=Lambda Leray(u cross curl u)-nu C²b; split full high-high and mixed. Stable centered affine regression of C²b on b,Cb; compute R,D,rho_reg,p(C)N_b, signed renewal, ||CR||², force and split pairings directly. Compare D' from renewal minus viscosity with the tangent pairing. Retained mode alias-free for 3M<N; padding comparison does not imply convergence of evolved solutions.

Approximate first-hit stored brackets i=0,81,140,160 (t=0,2.025,3.5,4; last incomplete). n0 late-record premise not verified in these early brackets; n=0 integration starts at i=5 (t=.125) because high-pass reservoir initially empty. These sampled windows are not certified final ascents; no test of the R3 theorem by periodic numerical constants.
| n | integrated 2(P_hh-nu Z_b)/Y_b | integrated high-output net | integrated 2P_mix/Y_b | integral rho_reg ||H||²/Y_b | D ledger abs defect |
|0|-.04976071958|-.00431794567|10.7512131343|.00009213433|8.89261e-5|
|1|-.02444489858|.04686205164|1.42296472874|.00173728285|.00025132263|
|2|-.01555146152|.01774477939|.44546072329|.00085255517|.00026853000|

In n=1 (approximate complete bracket), integrated signed residual renewal=16.2475482194, integrated ||CR||²=1064.2653237351; D endpoint increment=27.1740211428, integrated D'=27.1737698202. rho_reg ranges .1581630641 to .4887340143; high-pass enstrophy growth is dominated by mixed input, NOT evidence of a late internal growth condition. n=0 normalized log ledger integration defect .0513380720 near initially empty tail, n=1 2.26858e-6, n=2 2.96228e-7. Report this failure rather than claiming machine precision of time integration. Max instantaneous D' algebra defect 2.84217e-14, invariant pairing 3.03577e-18, regression production pairing 2.77556e-17, output split 3.46945e-17, full energy readback 2.22045e-16; max N72->96 same-state p(C)N_b squared norm discrepancy 1.13687e-13. A denser replay of all stored states timed out; no dt or actual evolved-N convergence, no continuous violations count. Prior 18 RAW08 interior windows remain unverified. Local reproduction record_audit.py SHA256 dba64552d3a41e3a9f9f23327d23f399c5aebcdc7ee9a8187c296af564de7699; record_results.json SHA256 65515b7485d46a066d1b15022337f387c93ce5456aa54964132cb6790bb4b9ee. Code uses SciPy/NumPy and archive metadata; summary reproduced above. No new RAW08 full transition certified.

## Synthesis and operations

Minimal existing route: original energy -> disjoint final ascents -> pay mixed inputs and low output -> remaining signed high-high net -> sufficient upper bound on its mean record gain (or the force proxy). Cubic route independently retains geometric test, pressure, resets, viscosity and harmonic exposure; do not add the two different ledger observables. The helical regression, residual heat memory, zero-residual renewal, and new parallel 2D3C viscosity comparison are mechanisms or auxiliary controls, not additional universal premises. The fixed-energy concentrated initial states and the new preprint's finite-record counterexamples concern varying data/finite runs; do not assume one trajectory repeats forever. Global R3 remains OPEN.

Fresh scoped jobs: 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes; 49777187164/49777255129 4/4 each; 49815176375 1/1; 49495633293 3/3; 49502512752 2/2 (68). PR433 open, head 9a2d6a5a; artifact IDs 16861630328/16861370897, no new run or full Actions/dispatch enumeration. Prior spectral pair ledger net .2107220440 (0–2 to 2–4), forward .2114981743, return .0007761303, loss .0236003869217, sink .0236003869543, abs defect 3.253e-11; previous calculation, not newly recalculated. Issue416 open. EXIT63_PENDING re-read; 2.6 titles located but full independent EXIT/FT31 audit and old certificate ZIPs not completed. No native CORE or independent NHC execution claimed. Next: use the paid expanding ranges and actual record trajectory to bound the remaining high-high mean, with complete accepted-step ledger and convergence; avoid new unrelated campaigns.

## REV3.14 — invariant spectral shift at the expanding output cutoff
16 Dec 2026. Additive refinement of REV3.13, preserving concurrent stopped-diffusion lifetime criterion (185186fc) as a separate conditional result. Same smooth R3 prefix, frozen Lambda_n,M_n on J_n, notation as above. No bibliographic novelty claim.

**EGZAKTNO.** Full high-high H is orthogonal to b, because <b,Leray(b cross curl b)>=0 and b lies in the retained input space. Do not assert this for H_hi alone. For fixed M define R_hi=(C²-M²)P_>=M b, R_lo=(C²-M²)P_<M b. Exactly
    P_hh=<R_hi,H_hi>+<R_lo,H_lo>.
Thus the shift in the high-output pairing is compensated by the low-output pairing. On the high band set eta_M=||R_hi||²/Z_hi for Z_hi>0 (0 otherwise). It lies in [0,1] because (|xi|²-M²)^2<=|xi|^4 there. More explicitly eta_M=1-(2 M² Y_hi-M^4 B_hi)/Z_hi, with Y_hi=||C P_>=M b||², B_hi=||P_>=M b||². On low output, the same Fourier bound as REV3.13 implies
    ||(C²-M²)H_lo||² <= (2 E²/pi²) int_0^M (M²-r²)² r^4 dr
                        =16 E² M^9/(315 pi²).
Hence |<R_lo,H_lo>| <= 4 sqrt(2)/(pi sqrt(315)) E^(3/2) M^(9/2).
This is 6 sqrt(2)/sqrt(315) (~0.4781) times the previous absolute low-output constant 2/(3 pi). Same disjoint J_n energy payment bounds it by this factor times the previous cumulative constant. The same polynomially enhanced cutoffs also give o(N) cost, as in REV3.13. No new physical energy loss, no differentiation of diagnostic cutoffs.

With Z_hi>0 and eta_M>0, complete the square exactly:
    2(<R_hi,H_hi>-nu Z_hi)
       = eta_M ||H_hi||²/(2nu) - (2nu/eta_M)||R_hi-eta_M H_hi/(2nu)||².
For eta_M=0 the net is -2nu Z_hi<=0. At Z_hi=0 the upper estimate is zero. Consequently the same record argument yields, at hypothetical finite first H1 breakdown,
    sum_(n0<=n<N) int_Jn eta_M ||H_hi||²/Y_b dt
       >= 2nu[(N-n0) log 2-K_shift],
where K_shift is the previous K with the low-output constant reduced by the stated factor (or o(N) with enlarged cutoffs). Strict liminf of the left-hand side/N below 2nu log 2 excludes breakdown; finite weighted integral suffices. This is a more selective sufficient criterion than the unweighted force proxy, not a proof of universal boundedness. The shift does not alter H itself, and eta_M close to one is possible for spectra far above M. No uniform nonzero credit is proved. Units eta_M dimensionless, R_hi L^-1/t, both pairings L³/t³, integrated force/Y L²/t. For fixed M on an interval, the identity also holds for retained Galerkin tangents with orthogonal Fourier projections; no continuum trajectory equivalence claimed.

**Actual archive replay:** used authenticated existing hold72/states.npy, SHA256 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3, artifact 16858375545. Same N72 retained M23, nu=.0025, dt=.0125, snapshots .025, 36 N72 and six N96 same-state padding panels; 40 valid, two near-empty excluded. Approximate brackets, not certified final ascents. Integrated force/Y unweighted -> shifted: n0 (.125–2.025) .0007391196913 -> .00006867664776 (ratio .0929168152); n1 (2.025–3.5) .002088423571 -> .0006877982106 (ratio .3293384639); n2 (3.5–4 incomplete) .001154429289 -> .0004877734991 (ratio .4225234959). Signed shifted high net integrals -.00505410669, .02012638383, -.00579671894; signed shifted low integrals -.00104155219,-.00118589545,.01849959817. Maximum actual shifted pairing identity residual 4.16334e-17, no sampled upper-bound violation above 1e-12; max same-state padding force-proxy difference 4.33681e-19, shifted net 3.64292e-17. Prior log integral defects .051338 (initial near-empty tail), 2.269e-6, 2.962e-7 remain. These are normalized T3 spatial means, not physical R3 constants or a new DNS. No full accepted-step trajectory, evolved-N/dt convergence, RAW08 windows or native certificate. All 18 previously unverified interior windows remain unverified, continuous violation count unknown. New local script shift_audit.py and shift_results.json available in cycle artifacts. Next: seek a uniform bound on the weighted high-output force on actual final ascents, including spectra far above M; do not conclude from early sampled ratios. Global R3 OPEN.
