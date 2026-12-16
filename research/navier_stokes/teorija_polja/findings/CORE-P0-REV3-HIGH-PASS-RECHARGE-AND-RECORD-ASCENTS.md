# P0 REV3.8 — high-pass recharge ledger and internal enstrophy growth on actual final ascents
16 Dec 2026. Additive continuation of actual main ed0983d82240cda262d3b7795f34f3efe19bc844, low-input split a2d95185, invariant-null test 4b092307. Same record trajectory, independent auxiliary diagnostic for P0, not a proof of global regularity or bibliographic novelty. Unlike REV3.7, all intervals below refer to ONE solution and its actual first hits.

## 1. Exact signed energy transfer and a finite weighted recharge budget
Smooth decaying unforced solenoidal R3 prefix, nu>0, E=||u||2²/2, Y=||grad u||2², E'=-nu Y. On each complete record interval I_n=[t_n,t_(n+1)] with Y(t_n)=Y_n=2^n Y0 and Y(t_(n+1))=2Y_n, freeze Lambda_n=Lambda0(n+1)^(4/5), Lambda0>0 (inverse length). Put a=P_<Lambda_n u, b=u-a, B_b=||b||2², Y_b=||grad b||2², Z_b=||Delta b||2². Split the exact projected nonlinearity N=N_mix+H0, N_mix=-Leray[(a.grad)u+(b.grad)a], H0=-Leray[(b.grad)b]. Define J=<b,N_mix>. Since b is divergence-free, <b,H0>=0 and <b,(a.grad)b>=0, so
    J=-<b,(a.grad)a>-<b,(b.grad)a>,
    B_b'/2=J-nu Y_b.
The cutoff for b is the SAME as its output projector in this energy identity. No claim of energy orthogonality under a distinct output cutoff M_n. Pressure cancels in the energy pairing, not in every nonlinear geometric work term.

With C_j=1/(pi sqrt(2j+3)), the Fourier-ball Cauchy-Schwarz bound ||grad^j a||inf<=C_j sqrt(E) Lambda_n^(j+3/2) for j=0,1,2 uses tensor Frobenius norms and the unitary Fourier convention. Also ||b||2<=sqrt(Y)/Lambda_n. Thus
    |J|<=||b||2 ||a||inf ||grad a||2+||grad a||inf B_b
        <=(C_0+C_1) sqrt(E) Lambda_n^(1/2) Y.
Define frozen w_n=(n+1)^(-2/5). Since w_n sqrt(Lambda_n)=sqrt(Lambda0), the original energy identity gives
    sum int_In w_n |J| dt <= K_J,
    K_J=2(C_0+C_1) sqrt(Lambda0) E0^(3/2)/(3nu).
This is an absolute cumulative bound for weighted recharge, including reverse transfer and all dips. It is not a bound for unweighted transfer. Because Lambda_n increases, B_b drops at each diagnostic reset, and w_n decreases too. Let R_B=sum of the nonnegative internal jumps (w_n B_b^- - w_(n+1) B_b^+). Exact endpoint accounting gives
    sum int_In w_n J dt = nu sum int_In w_n Y_b dt
        +(w_(N-1) B_b(t_N^-) - w_0 B_b(t_0^+) + R_B)/2.
Consequently R_B<=2K_J+w_0 B_b(t_0^+). These are diagnostic spectral reset credits, not physical dissipation. Both apply without a lower bound Y>=Y_n on full I_n.

## 2. Internal high-high production must carry essentially every late enstrophy doubling
Let s_n be the LAST time at level Y_n before t_(n+1), and J_n=[s_n,t_(n+1)] the final ascent, on which Y_n<=Y<=2Y_n. Write P_hh=<grad b,grad H0>=-<Delta b,H0> and P_mix=<grad b,grad N_mix>. Exact filtered NS gives Y_b'=2(P_hh+P_mix-nu Z_b). Pressure and output projections cancel in this pairing with retained solenoidal b, not in general in the P0 cubic test.

Since Y_a<=2 E0 Lambda_n², define d_n=2 E0 Lambda_n²/Y_n. Then d_n is summable and eventually <=1/2. For those n on J_n, Y_b>=Y/2>0. At its endpoints Y_b(t_(n+1)^-)>= (2-d_n)Y_n and Y_b(s_n)<=Y_n, hence Delta log Y_b>=log(2-d_n).

Estimate P_mix directly, using transport cancellation <grad b,(a.grad)grad b>=0. For grad(a.grad u), the product term costs ||grad a||inf sqrt(Y), and the uncancelled transport of grad a costs ||a||inf ||grad² a||2. For grad(b.grad a) the two terms cost ||grad a||inf sqrt(Y)+||b||2||grad² a||inf. The pressure term pairs to zero. Since ||grad² a||2<=Lambda_n sqrt(Y), this proves
    |P_mix| <= C_mix sqrt(Y_b Y) sqrt(E) Lambda_n^(5/2),
    C_mix=2 C_1+C_0+C_2.
On late final ascents |2 P_mix/Y_b|<=2 sqrt(2) C_mix sqrt(E0) Lambda_n^(5/2). Unlike the cubic low-input work bound, this normalized enstrophy contribution is absolutely summable even WITHOUT record weights, because on J_n only, dt<=Y dt/Y_n and
    sum int_Jn |2 P_mix/Y_b| dt
      <= K_P = 2 sqrt(2) C_mix sqrt(E0) (E0/nu) sup_n Lambda_n^(5/2)/Y_n < infinity.
Hence for all completed late records n0<=n<N,
    sum int_Jn 2(P_hh-nu Z_b)/Y_b dt
       >= (N-n0) log 2 - K_P - sum_{n>=n0} d_n.
This is a linear necessary growth law at hypothetical finite first H1 breakdown, rather than a harmonic-weighted exposure condition. It gives an alternative sufficient criterion: liminf along unbounded completed-record counts of the LEFT SIDE divided by N is strictly below log 2. No such bound is proved. This is a different observable than the cubic P0 source; do not identify their numerical values or replace the P0 proof with an assumption. Viscosity is retained in full, and the proof is independent of monotonicity on the full I_n.

## 3. Exact spectral-centroid mechanism and the remaining gap
When B_b>0 define sigma=Y_b/B_b (mean squared wavenumber in high-pass energy measure). Quotient rule gives
    sigma'=2(P_hh+P_mix-sigma J)/B_b
            -2nu [Z_b/B_b-sigma²].
The bracket is precisely the variance of |xi|² under the probability spectral energy measure of b, and is nonnegative by Cauchy-Schwarz. This is the exact viscous reduction of the spectral centroid, not a claim that the full centroid is monotonic. High-high energy orthogonality does not imply P_hh=0. Also log B_b'=2J/B_b-2nu sigma; the paid weighted absolute J does NOT bound J/B_b, since B_b may be arbitrarily small. The centroid can increase while high-pass kinetic energy falls. This is why a finite weighted recharge budget alone does not close regularity. At resets sigma can jump up without dynamical concentration (removed low band); do not count these jumps as physical production.

The new precise target is the signed time-integrated internal redistribution 2(P_hh-nu Z_b)/Y_b on actual final ascents, with independent B_b, sigma, variance and J measurement, compared with the existing cubic q-weighted high-high ledger and invariant-null test. A bound preventing sustained mean gain log 2 per completed record would close the alternative criterion. No claim of equivalence to a pointwise cap, positive pressure, fixed-energy concentration counterexample along one trajectory, or control of relative recharge by the absolute recharge budget.

Units: B_b,E L^5/t²; Y_b,Y L³/t²; Z_b L/t²; J L^5/t³; P_hh,P_mix L³/t³; w_n dimensionless; K_J L^5/t²; K_P and d_n dimensionless; sigma L^-2; its variance L^-4. All continuum integrals on physical R3.

## Operational ledger
Actual start/prewrite main ed0983d8; no push runs at that head. Fresh scoped job/artifact metadata for 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes, 49777187164 and 49777255129 4/4 each, 49815176375 1/1, 49495633293 3/3, 49502512752 2/2 (68 jobs); all same job/artifact IDs as preceding ledger. No new log or artifact bytes analyzed, no broad Actions discovery/dispatch, no duplicate campaign, no new DNS or numerical grid/dt/native interval certificate. Previous 18 RAW08 interior windows remain unverified. Next single priority: extract the signed high-pass final-ascent growth and spectral-centroid ledger from available accepted-step histories; if inadequate, specify only the missing diagnostics in existing record worker. Global R3 OPEN.
