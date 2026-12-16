# P0 — Gaussian-node occupation budget and reciprocal record concentration cost
16 Dec 2026. Continuation of 7770e702c0b554bc01405477992ca4392493975a (weighted Gaussian nodes), coordinated with actual main 43961989402bf8b94df4bd8d9b9c4d3eee6bc9d8 (orchestrator clipped-Newton clock). Uses the user-supplied DRNAS_Energetski_cvorovi_rev2.pdf, pp. 3, 5–6, 10–11, and its localized extension already in main. New result: exact all-scale node mass budget, a per-record dual concentration cost, and a necessary harmonic divergence. This is not a repeat of the clipped-Newton lifetime, does not identify the two measures, and does not claim bibliographic novelty. Smooth unforced finite-energy solenoidal R3 prefix; enough regularity for integrations, nu>0, nonzero solution (zero solution trivial), physical spatial integrals.

## 1. One heat envelope controls the entire smaller-scale continuum
H_s=exp(s Delta), k=(H_s |u|²-|H_s u|²)/2, C=2s k/nu², Y=||grad u||², Z=||Delta u||², E=||u||²/2. At each nonzero state set s_*=Y/Z. Let S=sym grad u, f=|S|_F, q=3 sqrt(6)(-det S)_+/f³ (zero when f=0), m(x)=sup_{0<s<=s_*} q(x)² C(x,s). The Gaussian variance identity gives
    k(x,s)=int_0^s H_(s-a)|grad H_a u|²(x) da <= s H_s |grad u|²(x)
by heat-semigroup Jensen. In dimension three the kernel s² G_s(z)=(4pi)^(-3/2) sqrt(s) exp(-|z|²/(4s)) is increasing in s for every z. Consequently, without a dyadic sum or a sampled supremum,
    m(x) <= q(x)² (2s_*²/nu²) H_s* |grad u|²(x)
         <= (2s_*²/nu²) H_s* |grad u|²(x).
By mass preservation of the heat kernel,
    int m dx <= 2 Y³/(nu² Z²) <= 8 E(t)²/(nu² Y(t)).
The second step is the exact Plancherel/Cauchy inequality Y²<=2EZ. This controls a dimensionless critical concentration integrated over physical space (units L³). For A_eta(t)={x:m(x,t)>eta}, eta>0,
    |A_eta(t)| <= 8 E(t)²/(eta nu² Y(t)).
On a final record ascent Y>=Y_n this bounds the volume by a constant /Y_n. It does NOT bound the pointwise maximum or claim that a particular node decays. For the prior signed backward history B_eff(x,t) constructed in 7770e70, the recurrence C=C_coarse/16^N+signed_sum and C_coarse>=0 imply B_eff<=sup_{s<=s_*} C. Thus the same unweighted mass bound holds also for B_eff, when its history is defined. Sign cancellations are retained; do not replace B_eff by the sum of positive contributions.

## 2. Finite occupation budget in the actual dissipation clock
Use dgamma=nu Z/Y dt (dimensionless), E'=-nu Y. On every smooth time interval [a,b],
    int_a^b Y(t) int m dx dgamma
       <= (2/nu) int_a^b Y³/Z dt
       <= (4/nu) int_a^b E Y dt
       = 2[E(a)²-E(b)²]/nu².
Likewise eta int Y |A_eta| dgamma is bounded by the same budget. This is an exact bound on repeated occupation including newly formed centers; no monotonicity of individual nodes, no extra energy loss, no differentiation of adaptive s_*. The weighted measure has units L^6/T². For finite hypothetical maximal T*, disjoint record windows have total budget <=2E0²/nu², and the budget remaining after any late time tends to zero as E has a finite monotone limit. The result is a measure/occupation bound, not a cap on residence time at one point or the weighted production itself.

## 3. Necessary concentration cost for each record doubling
Retain D_*=int_0^s* |S-H_s S|² ds/s²+f²/s_*, rho=int D_*/Z<=log 2+1/2, P=-4 int det S and P_-=4 int(det S)_+ >=0. Earlier localized inequality:
    P/(nu Z) <= (2/sqrt(3)) int sqrt(m) D_*/Z dx - P_-/(nu Z).
Let eta=3/[4(2 log 2+1)²], exactly one quarter of m0 in the PDF. On A_eta^c the first term contributes at most 1/2. Set F_eta(t)=int_A_eta sqrt(m) D_*/Z dx. Then
    d(log Y)/d gamma <= -1+(4/sqrt(3))F_eta-2 P_-/(nu Z).
Take Y_n=2^n Y0, J_n=[a_n,b_n] the final ascent from last hit of Y_n to first hit of 2Y_n (no monotonicity assumption), Gamma_n=int_Jn dgamma, Xi_n=int_Jn P_-/(nu Z) dgamma>=0. Integration gives
    int_Jn F_eta dgamma >= (sqrt(3)/4)(log 2+Gamma_n+2Xi_n).
Define
    M_n=int_Jn Y int_A_eta m dx dgamma,
    L_n=int_Jn int_A_eta D_*²/(Y Z²) dx dgamma.
Cauchy in joint space and time, with factors sqrt(Y m) and D_*/(sqrt(Y) Z), gives
    M_n L_n >= (3/16)(log 2+Gamma_n+2Xi_n)².
Since M_n<=2[E(a_n)²-E(b_n)²]/nu², every completed record requires
    L_n >= 3 nu² (log 2+Gamma_n+2Xi_n)²/[32(E(a_n)²-E(b_n)²)]
        >= 3 nu² (log 2)²/[64 E0 Delta E_n^J],
where Delta E_n^J=E(a_n)-E(b_n)>0. If M_n=0 the doubling is impossible. The lower bound is not a new dissipation charge; it is a necessary concentration of the spatial heat-defect density on the above-threshold nodes. It retains the full negative determinant credit and the true clock duration. Small energy cost of a doubling now demands a large concentration cost. Units L_n=T²/L^6, as required.

In hypothetical finite H1 blowup all records exist and sum Delta E_n^J<=E0. Cauchy on finite partial sums yields sum [1/(n+1)² Delta E_n^J] (where Delta E_n^J is in the denominator) divergent, since (sum 1/(n+1))² <= (sum Delta E_n^J)(sum 1/[(n+1)² Delta E_n^J]). Thus necessarily
    sum_n L_n/(n+1)² = infinity.
Finiteness would exclude finite first H1 blowup. This gives a distinct dual criterion from the earlier signed weighted node exposure. It is not shown finite by the basic energy law. A finite M budget alone cannot bound the product: under exact NS scaling u_lambda=lambda u(lambda x,lambda²t), same nu, corresponding s_* scales lambda^-2, m invariant in rescaled variables, D_* scales lambda^6, Y and Z scale lambda and lambda³, dgamma invariant. M scales lambda^-2 and L scales lambda² on corresponding smooth intervals. If an interval has positive L, this excludes a uniform upper cap for L based only on an upper bound on E across varying initial data. It does not construct an infinite chain on a fixed trajectory or refute regularity. Next obligation is an a priori space-time cap for concentration on the actual active regions, or a stronger signed cancellation; do not infer it from vanishing volume.

## 4. Actual local checks, scope and coordination
Executed Python NumPy/SciPy static quadrature, not time evolution, on normalized 2pi T3 fields ABC u=(sin z+cos y,sin x+cos z,sin y+cos x), and positive triad u=-10(sin y,0,sin x+sin(x+y)), nu=.05. Two grids 24³,48³, 25 logarithmically spaced s/s_* in [2^-12,1], D_* via 32 Gauss-Legendre nodes with stable expm1 Fourier difference; physical volume factor (2pi)^3. All four panels passed sampled C<=2s² H_s|grad u|²/nu²<=single-scale envelope, sampled int m <= analytic mass cap, rho<=log 2+.5, and P/(nu Z)<=envelope-based production bound. Max relative defect of envelope spatial integral from its exact cap 4.44e-16. On 48³, sampled int m / mass cap .04524128 (ABC), .10712037 (triad); rho .82287556/.83604695; P/(nu Z) approximately 0/16.66666667, envelope production bound 7.89511505/111.72010531, so it is conservative and does not settle the sign in the adverse field. 24³ values of the sampled mass ratios .04495365/.10710262. Not independent trajectories or evidence of temporal or spatial DNS convergence. 1210 exact Fraction checks of the energy-square telescoping identity also passed (algebra, not a PDE certificate). Reproduction: FFT gradient/strain/Delta on the stated polynomial, heat multiply exp(-s |k|²) for |u|² and u, form C=s(H_s|u|²-|H_su|²)/nu², evaluate q from det S, and compare maximum of q² C on the 25 scales against the single-scale envelope. No continuous supremum claimed from samples.

Actual main 43961989402bf8b94df4bd8d9b9c4d3eee6bc9d8 read including its new clipping audit, preserved all parallel changes. Rechecked known RECORD-BLOCK49 run 49777187164 (same four job IDs 153350751997/153350979147/153350979170/153350979184 success), RECORD-WINDOW run 49777255129 (153351002329/153351341819/153351341892/153351341979 success), NEMESIS audit 49815176375 (153482414775 success). No new IDs in these targeted runs; no new archive download, logs replay, exhaustive Actions inventory, new DNS, NHC/interval certificate or independent review. The orchestrator's already executed padding and archive checks are not counted as our own new evidence. Next single priority: measure M_n, L_n and the actual signed F_eta/negative determinant credit on existing complete record windows with sufficient saved fields and refined heat-scale quadrature; if absent, specify minimal diagnostic in existing record worker rather than repeat a solver campaign. Global R3 OPEN.
