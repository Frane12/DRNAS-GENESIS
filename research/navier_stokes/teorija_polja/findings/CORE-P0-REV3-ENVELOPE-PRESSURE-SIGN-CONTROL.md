# P0 REV3 — exact adverse pressure sign for the actual smooth record envelope
16 Dec 2026. Targeted negative control of CORE-P0-GAUSSIAN-DETAIL-RENEWAL-BUDGET.md and CORE-P0-REV3-EFFECTIVE-ENVELOPE-RESET.md, actual start HEAD 8ecb5ef9a35dadcd1a1ddcd5ff909f7f7053a340. Latest orchestrator archive shows 23 negative pressure log-rates and one zero; this does NOT imply a universal sign. Earlier pressure negative controls for other reservoirs (e.g. 788560ad, ac38f394, 3ebc01b9) are not claimed new. Here test the specific current REV3 amplitude envelope at its actual record threshold, including initially increasing enstrophy, rather than repeat a static energy-only cap or a DNS. No bibliographic novelty claim.

## 1. Exact pressure channel and reversal
Use S=sym grad u, H=Hess p, b=|S|², d=-2 S:H. Pressure part of b_t is d, with pressure determined by -Delta p=tr((grad u)²). For any fixed k>0 put r=sqrt(b+k²), F=r-k=b/(r+k), T_k=int F², A_k=int |grad F|², B=Z/2, ell=sqrt(Y/Z). The previous calG=(A_k/B)^(3/2)(2T_k/Y)/[(n+1)ell] has pressure-only log rate
    R_p=(3/2) A'_p/A_k+T'_p/T_k,
    F'_p=d/(2r), T'_p=2 int F F'_p,
    A'_p=2 int grad F.grad F'_p=-2 int Delta F F'_p.
No direct pressure term in Y',Z' by solenoidality; no reset derivative within a fixed first-hit interval. This is the exact pressure part of the full tangent, not an evolution in which the other terms are discarded. Under u->-u, S changes sign and H does not. Thus b,k,T_k,A_k,B,Y remain unchanged (including k=beta(n+1)Yn/(6c0) at initial record), whereas d and R_p change sign. A universal nonpositive pressure rate would force R_p identically zero. We now show strictly positive R_p even for actual growing-enstrophy initial states.

## 2. Exact finite Fourier control (T3)
On the 2pi torus take psi=cos x+cos y+cos(x+y), w=sin x+cos y+sin(x+y), v=(partial_y psi,-partial_x psi,w). Solenoidal, zero mean, independent of z; use normalized spatial means. With D=pressure-only tangent and b,d as above, exact Fourier polynomial convolution gives
    <b²>=33/4, <|grad b|²>=23/2,
    2<b d>=13/20, 2<grad b.grad d>=9/4,
    Y=5, Z=8, P=-<grad v:grad((v.grad)v)>=1/4.
In particular d has zero spatial mean by Hessian orthogonality but its weighted work is nonzero.
For fixed smooth v as k->infty, 2k F->b, 2k F'_p->d in H1. Thus
    lim R_p=(3/2)*(9/4)/(23/2)+(13/20)/(33/4)=5651/15180 >0.
Under amplitude a>0, P=a³/4, Z=8a² and the large-k pressure limit is multiplied by a. For a>32 nu, the actual unforced NS tangent has Y'=2(P-nu Z)>0. Continuity gives a positive pressure contribution for sufficiently large k; this does not assert a completed record or the sign of the entire log-envelope derivative.

## 3. Exact extension to smooth finite-energy R3 at the actual initial-record k
Fix nonnegative, nonzero zeta in C_c^infty(R3). Let V=curl(-Delta_T)^(-1)v be its periodic zero-mean vector potential. For a fixed amplitude a>0 define u_R=a curl(zeta(x/R) V(x)). This is compactly supported, smooth, solenoidal, genuinely localized also in the third direction. G_R=grad u_R=a zeta_R G_v+O(R^-1) in C^1 on a support of volume O(R³); in particular G_R and its first derivatives are uniformly bounded. Let b_R=|S_R|², d_R=-2 S_R:H_R. We have
    b_R=a² zeta_R² b_v+o(R^(3/2)) in H1 error norm.
For pressure, tr G_R²=a² zeta_R² tr G_v²+O(R^(1/2)) in H1 error norm. The periodic polynomial tr G_v² has zero mean (integration by parts); all its finitely many Fourier frequencies are nonzero. Hessian multiplier M_ij(xi)=-xi_i xi_j/|xi|² is bounded and continuous at each such frequency. For each nonzero frequency l, Plancherel, xi=l+eta/R and dominated convergence with Schwartz zeta² give
    ||M(D)(zeta_R² exp(i l.x))-M(l) zeta_R² exp(i l.x)||_2=o(R^(3/2)).
The same normalized estimate holds for first derivatives (commute derivative, envelope derivative O(R^1/2)). Thus H_R=a² zeta_R² H_v+o(R^(3/2)) in H1 error norm. Uniform C1 bounds on S_R and bounded periodic S_v,H_v imply
    d_R=a³ zeta_R³ d_v+o(R^(3/2)) in H1 error norm.
Periodic averaging now yields R^-3 times int b_R² and int |grad b_R|² tending to a^4 int zeta^4 times the corresponding normalized means in section 2; 2 int b_R d_R and 2 int grad b_R.grad d_R analogously tend after R^-3 to a^5 int zeta^5 times their means. Also Y_R/R³->5a² int zeta², Z_R/R³->8a² int zeta² and P_R/R³->a³ int zeta³/4 (integrated strain determinant identity). Choose a>32 nu int zeta²/int zeta³; then actual local smooth R3 NS solutions from u_R have Y'(0)>0 for all sufficiently large R.

Use the actual frozen initial-record threshold k_R=beta Y_R/(6c0), c0=4/(3sqrt(6)), arbitrary fixed beta>0 (units L^-1), hence k_R->infty. Uniform bounds on b_R and its first derivatives, with ||b_R||H1+||d_R||H1=O(R^(3/2)), give
    ||2k_R F_R-b_R||H1+||2k_R F'_p,R-d_R||H1=o(R^(3/2)).
Indeed 2k F=b times 2k/(sqrt(k²+b)+k), and 2k F'_p=d times k/sqrt(k²+b); both multipliers approach 1 in C1 uniformly. Therefore
    lim_(R->infty) R_p(u_R,k_R)=a (int zeta^5/int zeta^4) *5651/15180 >0.
This is an analytic adverse family of smooth finite-energy R3 initial data at the ACTUAL record threshold, not merely a freely chosen smoothing parameter or a periodic surrogate. The initial data have different finite energies; no claim of fixed-E universal failure, actual active p>0, a completed doubling, or blowup. Units: R_p T^-1; ratios of cutoff integrals dimensionless, a is the numerical amplitude in fixed reference units. For each finite R all integrals are physical R3 integrals. The threshold jump remains the separate exact reset credit already established in 3d3ef02.

## 4. Executed independent tests
Local exact SymPy rational/complex Fourier dictionaries on Z², cos coefficients 1/2 at +/-l, sin coefficients -i/2,+i/2. Derivative coefficient i*l_j, multiplication discrete convolution, integral mean zero coefficient, pressure coefficient tr(G²)_l/|l|² at l!=0. Constructed all G,S,H,b,d and the eight displayed moments directly, verified d mean zero on a related control; the stated target moments are exactly as in section 2. P independently from gradient of full advection (not assumed determinant identity). Second control w=sin x+cos y without sin(x+y): <b²>=39/8, <|grad b|²>=5, 2<b d>=1/5, 2<grad b.grad d>=4/5, large-k R_p=274/975, Y=4, P=0.
Local NumPy/SciPy finite-k check of main polynomial on two 2D grids 48²/96² (exact z-independence; equivalent to 48³/96³ for these normalized means), no DNS. Pressure via FFT Poisson, all derivatives Fourier. For k=1,4,16,64,256 on 96², rates .3921182869314934,.36269487772031106,.37132868210097164,.3722057170744526,.3722623559226026. Max between-grid absolute log-rate difference 7.1511e-12; max absolute derivative integration-by-parts defect |A'_p+2<Delta F F'_p>| across both grids 4.43052e-12. This is static nonpolynomial quadrature convergence only, no time dt convergence, no R3 numerical simulation or validated interval bounds. The R3 result is analytic, not obtained from torus measurements.

## 5. Operational ledger and consequence
Read latest GLOBAL_SYNTHESIS additions 8ecb5ef9 (effective eta bound C_gamma=2.29222452, exact reset sensitivity [0,5], conditional dyadic target) and prior 3d3ef02, cc68c21, 3887f34, ee49ee5, plus signed shape clock f42893a. The archived RECHARGE-ANGLE08 artifact 16858375545 and 19 unique saved times, reported pressure rates and spectral ledger are existing orchestrator evidence, not newly computed here.
Fresh targeted Actions status and artifact listings: original five runs 49648202110/49648784770/49649696068/49654108754/49660793690 have 14/10/17/12/1 successful jobs and 14/10/16/12/1 unexpired artifacts; RECORD-BLOCK49 49777187164 and RECORD-WINDOW 49777255129 four successes each; NEMESIS 49815176375 job 153482414775/artifact 17007852101 unchanged, log re-read; PR433 replay 49502512752 two successes, same artifacts 16861630328/16861370897. No new run/job/artifact ID established in targeted sets; no exhaustive run enumeration, no new archive download, dispatch, solver evolution or NHC/interval certificate. Existing 18 RAW08 interior windows remain unverified. Rechecked actual main 8ecb5ef9 before additive write; no parallel changes overwritten.

Conclusion: the latest archive's negative pressure tendency cannot be promoted to a universal restoring pressure sign, even on initially growing enstrophy at the actual REV3 threshold. It does NOT refute a time-integrated signed pressure/rotation balance or the dyadic continuation criterion. Keep actual signed R_p and exact reset credits in the record history. Next single priority: a dynamical bound on net production of calG over complete first-hit intervals AFTER pressure, rotation, transport and reset are combined; no further single-term sign assumptions. Global R3 OPEN.
