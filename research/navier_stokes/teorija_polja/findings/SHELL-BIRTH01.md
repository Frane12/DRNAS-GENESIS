# SHELL-BIRTH01 — birth of previously empty shells, discontinuity of radial projection

14.12.2026. | EGZAKTNO under specified smooth finite-periodic assumptions; NUMERIČKI POTVRĐENO local short periodic tests; R³ OPEN. Main 8953fc777d29801138ccdd3c7a81d265f2dba2fa. [NS08](RAW-SHELL-NS08.md), [NS09](RAW-SHELL-NS09.md), [NS10](RAW-SHELL-NS10.md), [SHELL-CONSERVATION01](SHELL-CONSERVATION01.md), [RAW REVISION08](RAW-REVISION08.md), [issue 416](https://github.com/Frane12/DRNAS-GENESIS/issues/416). This is not a bibliographic novelty claim.

## 1. Exact local limit, not a discontinuity of velocity

Use NS09 notation at fixed K, ν>0 and fixed high-pass b=Π_{≥Q}u. On each integer squared-frequency shell x, let U_x=||b_x||², T_x=Re<b_x,N_x(b)>, and D_x=νm_x U_x/M, J_x=G_x T_x/M, s_x=G_x²||N_x(b)||²/(4νm_x M) (zero where m=0). Here m=(x−qK²)G≥0, M>0, N=−Π div(b⊗b). Define c_x=J_x²/(4D_x) when D_x>0 and zero when D_x=0. Always 0≤c_x≤s_x. Let t0=0 be a smooth initial time, b(0)=u(0), so full u uses the same nonlinear RHS at t0. Assume positive D(0), continuous multipliers and an active shell with m_x(0)>0. If U_x(0)=0, its exact full NS derivative is b'_x(0)=N_x(b(0)) since x lies in the high-pass support and the viscous term vanishes. For A_x=N_x(b(0))≠0, b_x(t)=t A_x+o(t) and N_x(b(t))→A_x in that shell. Hence

    U_x(t)=t²||A_x||²+o(t²),
    T_x(t)=t||A_x||²+o(t),
    lim_{t↓0} c_x(t)=G_x(0)²||A_x||²/(4νm_x(0)M(0))=s_x(0).

If A_x=0, c_x≤s_x→0. If U_x(0)>0 and m_x(0)>0, c_x is continuous. Inactive shells with G=0 on an open time neighborhood contribute zero. For a finite Galerkin system with no root hitting a lattice shell this proves

    V_rad(0+)−V_rad(0)=Σ_{x: U_x(0)=0, m_x(0)>0} s_x(0).

For the specific trigonometric-polynomial initial field in SHELL-CONSERVATION01, the same statement applies on T³ to the actual local smooth PDE: q(0)K²=339.1 is separated from all integer x, q stays nearby for a short time, G bounded and |G/(x−qK²)| bounded uniformly. Smoothness gives continuity of N(b) in L², initial N has finite support, so tail sums of s_x(t) over initially absent N shells tend to zero by the uniform multiplier bound and Parseval. This justifies summation via c_x≤s_x and gives the same right limit. No analogous uniform-in-K or R³ conclusion is proved. At a lattice root, or with a nonzero omitted low component, this simplified formula requires separate treatment.

Also E_x=U_x/2 on an empty shell obeys E_x'(0)=0, E_x''(0)=||A_x||² for smooth full NS. Thus source creation is a second-order onset of physical shell energy, but the ratio diagnostic c_x can jump at time zero. Dimensions: D,J,s,c_x,V_rad all 1/time in NS07 normalization; not physical heat or kinetic energy. The fluid velocity and energy are continuous. This is redistribution of an already counted source between radial and orthogonal projection residual, not an additional energy loss. The previous exact pointwise counterexample remains valid, but cannot be extended to a tiny time-averaged radial fraction merely by continuity. No universal positive interval fraction established.

## 2. Local independent calculation and short-time test

SHELL-CONSERVATION01's exact field K=8, ν=.01, P(0)=.1082051876866, P'(0)=.15367304903, V_rad(0)=0. Independent sparse full convolution gives S(0)=.904993734719519 and birth contribution .525460550531566, i.e. 58.062341% of S(0). Largest activated squared radius x=466 contributes .363592700559919; other positive x=18,169,259,358. No numerical extrapolation needed for the limit formula. 3000 exact rational scalar checks of the empty-shell projection identity (not independent proof of PDE); eight short RK4 full periodic nonlinear integrations, 72³/96³, same initial field, two endpoints t=.0001 and .001, paired full/half dt. At N96: V_rad(.0001)=.525044719251, V_rad(.001)=.521358068442. Maximum matched space difference 1.8214241e−8; time difference 8.6375351e−14; absolute total nonlinear energy-work defect 2.103e−19. Those are paired numerical differences, not certified continuum error. Sparse and FFT S(0) agree to floating precision. See [local evidence](../evidence/SHELL-BIRTH01/local_summary.json). Same field used deliberately to falsify the inference from zero instantaneous variance to persistent coherence; no duplicate expensive NS09 trajectories.

## 3. Global connection and next test

The pointwise counterexample excludes any universal instantaneous V_rad≥κS, κ>0, on the active periodic band. Birth identity explains why an initially coherent field can quickly acquire radial variance, without showing that it must reach any fixed positive proportion for every trajectory. The global continuation target remains an upper bound on **signed** Pρ memory in issue 416, not a lower bound on a projection cost. Both receiver growth and donor depletion may increase ratio P; do not identify either with dissipation. DOUBLE-LEDGER01 is the same global enstrophy budget in two representations; do not add costs twice. EXIT68 PR 413 still conditional, H12 69.5625/128 conditional, FT31-I and R³ open.

New CI uses the same coherent countercontrol only, not the already archived overlap trajectory: reproduce short-time limit using original exact initial field, then sample paired continuation to .5 (72³ dt=.0025/.00125, 96³ dt=.0025), with diagnostics of P, V_rad/S, and RAW08's sharp B, signed memory for K=8,16,32, ρ=1/16. The exact integrating factor yields interval numerator Z(t)−e^{−λ(t−s)} Z(s); sampled positive knots and sampled sup B are only a finite-grid proxy, not a bound on continuum S_K (unobserved sign, maximum, and truncation). Initial P=.1082 is not a full .1→.2 first-hit passage. Track whether .2 is sampled or not. If no crossing occurs, retain as negative control, not a proof of universal failure. Native SAT/MATH/NHC NOT_RUN; registered CI not yet verified. No formal proof admission. 


## 4. Završni CI audit: 4/4 SUCCESS
[Run 49392424291](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49392424291) — tri produžene putanje i kratki limit. Izvorni četiri ZIP-a i prethodni CONSERVATION01 ZIP neovisno preuzeti; 5/5 SHA256 i CRC PASS. CONSERVATION01 JSON hash je identičan lokalnom prethodnom rezultatu. 39 dodatnih arhivskih provjera (153 uzorka, ponovljena aritmetika svih prozora); kratki lokalni i CI V ili birth razlikuju se najviše 1.11e−16. Izvodi su u [log_review01.json](../evidence/SHELL-BIRTH01/log_review01.json).

| N | dt | max sampled P (t=.10) | P(.50) | active Vrad/S |
|---|---|---|---|---|
| 72 | 0.0025 | 0.119440664981 | 0.004676070695 | 52.9410%–99.9776% |
| 72 | 0.00125 | 0.119440664976 | 0.004676070697 | 52.9410%–99.9776% |
| 96 | 0.0025 | 0.119513123006 | 0.004850590280 | 52.9274%–99.9785% |

P(0)=.1082051876866, no sampled .2 crossing, final N96 P falls 95.52% from initial. Peak same-dt spatial difference .06066%, final relative spatial difference 3.732%; paired time differences much smaller. Max nonlinear energy work defect 2.8118e−17. All sampled kinetic energies nonincreasing. No proof of no between-knot maximum. This refutes the attempted persistence inference for this example, not a universal bound. The exact instantaneous zero-variance counterexample remains valid.

RAW08 sharp-B sampled endpoint memory: 253 positive sampled windows at K8 and 1209 at K16 per path; positive maximum zero in all. N96 largest signed numerator −5.10978e−6 and −2.59661e−8 respectively. K32 has no positive sampled windows; zero proxy is vacuous there. B* sampled, not true supremum. Different product ratio P and RAW08 Z are not interchangeable. This is a fixed countercontrol not a holdout or R³ proof. No reason to repeat this trajectory unless a new discriminating hypothesis is registered.

## 5. Global synthesis decision
Combine only the global energy/enstrophy telescope, exact signed balance and projection identities; retain independent continuum obligations. Parallel VORTEX-DECAY06 (current main) exhibits an explicit Schwartz sign pair on R³, identical initial magnitude geometry and opposite stretching. Its conditional geometry/record criterion is preserved but not independently certified here. The next priority is a bound on signed cumulative source on a *single* arbitrary solution (issue 416), not pointwise uniform decoherence or finite energy alone. EXIT68 PR 413 still open; H12, FT31-I, GLOBAL_R3 OPEN. Native SAT/MATH/NHC NOT_RUN. Local 6.13R final PDF 1277 pages, 454 bookmarks, final CI addendum and SHA manifest, binary upload pending.
