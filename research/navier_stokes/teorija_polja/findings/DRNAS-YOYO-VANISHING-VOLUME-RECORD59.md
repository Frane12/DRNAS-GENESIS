# P0 YO-YO — vanishing-volume high-high angular record localization (59)
18 Dec 2026. Start HEAD 25bcfbab9fedab273608c5866efde9232f16e126; prewrite HEAD 25bcfbab9fedab273608c5866efde9232f16e126. Read canonical directive, #300 CLOCK comment7791056260, RHYTHM48 #300/7825386096, #416/7825287477 and /7825389632, CORRIDOR57, HARDY58, CONVEX-VORTICITY-RECORD-GEOMETRY, CLOCK11, TORUS06. This is a new composition of standard Calderon-Zygmund, Sobolev and previous record estimates, not a bibliographic novelty claim. Classical high-vorticity directional depletion background: https://pmc.ncbi.nlm.nih.gov/articles/PMC8065050/. No new DNS or proof-memory admission.

## 1. Exact signed amplitude split
Smooth finite-energy unforced solenoidal R3 NS regular prefix [0,T), finite T, nu>0, E0>0, Y>0. E=||u||2²/2, Y=||omega||2², X=||grad omega||2², P=int omega.S omega. E'=-nu Y, (log Y)'/2=(P-nu X)/Y. Take any measurable positive threshold M(t), w=|omega|, H(t)={w>M}, L(t)=complement. Split P exactly into P_L (all sources, receivers in L), P_HL (receivers H, sources L), P_HHnear and P_HHfar (both in H with the spatial radius rho_n of CORRIDOR57). Use the full strain operator T=sym grad curl(-Delta)^(-1) on the masked vorticity sources. Masked vorticity need not be solenoidal; T is a linear order-zero Calderon-Zygmund operator bounded on L3 for arbitrary vector fields. This is an instantaneous source decomposition, not an evolution of masked fields. No derivatives of threshold, no material-volume claim.

Since ||S||2=sqrt(Y/2), |P_L|/Y <= M/sqrt(2). For omega_L=1_L omega, ||omega_L||3 <= M^(1/3)Y^(1/3). Hölder, L3 boundedness of T and the R3 Gagliardo-Nirenberg inequality ||omega||3²<=C_G sqrt(Y X) give
 |P_HL|/Y <= C M^(1/3)Y^(-1/6) sqrt(X)
 <= beta nu X/Y + C²/(4 beta nu) M^(2/3)Y^(2/3),   0<beta<1,
where C=C_T C_G is a finite universal constant; no sharp value claimed. Write R_beta=M/sqrt(2)+C² M^(2/3)Y^(2/3)/(4 beta nu). Hence the exact signed low-amplitude contribution minus its allocated beta fraction of viscosity is bounded above by R_beta. Negative signed work has not been changed into a positive physical flux. The other (1-beta) fraction of viscosity is retained below; no double debit.

For the HH-near angular pairs use exactly D,c,h,k of HARDY58: D=-(e_x.n)((n cross e_x).e_y), c=3/(4pi), h=68/25, k=c²h/4=153/(400pi²). Define A_HH and I_HH+/- by the same nonnegative pair integrands, now both endpoints restricted to H, |x-y|<rho_n. B_HH<=h Y X follows by domination by the full unmasked Hardy integral (no solenoidal claim on the masks). Put F_HH=I_HH+²/(h Y X)<=A_HH. Then
 (P_HHnear-(1-beta)nu X)/Y
 <= k F_HH/((1-beta)nu) - c I_HH-/Y
 <= k A_HH/((1-beta)nu).
This follows by completing the square with (1-beta)nu, not a new dissipation. Both signs of geometry are allowed. HH-far retains the same pointwise norm bound as 57, because ||omega_H||2<=sqrt(Y) and integral_H w²<=Y. Pressure is absent explicitly in the curl equation but shapes the actual field; material K and signed pressure ledger are not independent payments.

## 2. Dissipative-tail cutoff with shrinking occupied volume
Let d(t)=(nu/E0) integral_t^T Y(s)ds, the normalized remaining energy loss to the candidate finite endpoint. It is well defined by energy equality on the regular prefix, d in (0,1] and d'=-nu Y/E0 a.e. If d vanishes on a terminal interval then Y=0 there and there is no growing-record sequence. This is a retrospective theoretical diagnostic, not a forward prediction. Choose L0=E0/nu² (a positive fixed length) and
 M(t)=sqrt(Y(t))/L0^(3/2) * d(t)^(-1/4).
By Chebyshev |H(t)|<=L0³ sqrt(d(t)) ->0. This is a time-varying Eulerian superlevel set, not a material packet and not necessarily connected.

On every tail [s,T), change variables with the exact energy identity:
 int_s^T M² dt = (2 E0/(nu L0³)) sqrt(d(s)),
 int_s^T M^(2/3) Y^(2/3) dt = (6 E0/(5 nu L0)) d(s)^(5/6).
Also int_s^T M dt <= sqrt(T-s) sqrt(int_s^T M² dt). Therefore int_s^T R_beta dt ->0 for each fixed beta>0. These bounds use only the global energy equality, not a bound on X, and hold even for unbounded Y. More generally the exponent 1/4 can be any fixed alpha in (0,1/2), using integrability of d^(-2alpha) and d^(-2alpha/3); we fix 1/4 before any future numerical replay.

Dimensions: Y L³/T², X L/T², M T^-1, R_beta T^-1, d dimensionless, L0 length, A_HH,F_HH L²/T². For fixed-nu NS scaling u_lambda=lambda u(lambda x,lambda²t), E0->E0/lambda, L0->L0/lambda, M->lambda² M, d invariant at matched time; H volume scales lambda^-3, integrated angular dose invariant.

## 3. Necessary concentration of the record dose on vanishing-volume high-high pairs
Use completed final dyadic ascents J_n=[s_n,t_(n+1)] on a hypothetical finite first H1 breakdown trajectory, Y_n<=Y<=2Y_n. These intervals are disjoint, s_n->T. Set rho_n³=E0²/(nu² average_J Y), delta_n=nu int_J Y/E0 as in 57. Then
 (log 2)/2 <= int_J R_beta + delta_n/sqrt(10pi)
                 + k/((1-beta)nu) int_J F_HH.
For fixed beta, both first two terms tend to zero on late records. F_HH is independent of beta. Consequently liminf_n int_J F_HH/nu >= (1-beta) log(2)/(2k) for every beta in (0,1). Only AFTER taking liminf let beta decrease to zero. This yields
 liminf_n int_J A_HH/nu >= liminf_n int_J F_HH/nu >= log(2)/(2k)=8.942599299159628.
Thus the entire asymptotic necessary floor from 58 survives restricting BOTH source and receiver to a superlevel set with vanishing occupied volume, while also shrinking the spatial separation rho_n. Low-amplitude contributions cannot supply that late dose after accounting for a fixed arbitrarily small fraction of viscosity. This is a new localization of the necessary condition, not an estimate proving that such a sequence is impossible. A uniform late upper gap below the floor would imply continuation, but no such gap has been shown. Vanishing occupied volume alone gives no upper estimate on the singularly weighted angular integral; critical scaling permits nonzero dose on shrinking regions across different data. No equality to RAW08 B_hi, no new energy sink, no transfer of R3 coefficients to T3.

## 4. Executed checks and ledger
Two exact symbolic antiderivatives checked with SymPy; 1000 seeded rational Young square identities checked with Fraction arithmetic; numerical k=.0387553527431942, floor8.942599299159628. Synthetic d values 1,1e-2,1e-4,1e-8 give relative volume cap 1,.1,.01,.0001. These are algebra/limit checks, not NS simulations. No new grid/dt or continuum certificate. P_L and P_HL estimates involve signed budgets; no monotonicity of Y or Q assumed.
Actions scoped five priority runs 49648202110/49648784770/49649696068/49654108754/49660793690: 14/10/17/12/1 successful jobs, same 54 listed artifact IDs/digests, none expired. Latest listed autonomous 50159215125 3 success/1 skipped, 4 unchanged artifact IDs; continuation 50160211630 success, 2 unchanged artifacts. No queued/in-progress runs in queries. Already audited logs and ZIP bytes of these IDs in 57/58, not re-counted or re-downloaded. New parallel commit25bcfbab rejects underresolved central strain turn at N80: t=.192 continuum-form +.04917739, projection -.06516486, discrete -.01598747, N64 no turn to .24. 11205 sampled RAW08 windows, 0 certified; not independently rerun. RHYTHM48 direct complementary pressure replay on same labels, covariance contribution positive at 19 sampled nodes, not a universal sign; no new CLOCK threshold. Existing CLOCK11 matched-Re T3 scaling check already done, TORUS06 archive phase summaries already audited; full 256³/YOYO historical archive matrix remains incomplete. Latest parallel extension has no full modal checkpoint and is not a suitable resolved late record. No verified new eligible dispatch route or missing matched input established: native CORE/NEMESIS/NHC NOT_RUN.
Next single priority: measure the restricted HH angular dose and signed negative term on genuinely resolved completed late ascents, including sensitivity to threshold and finite-box kernel; seek an independent upper bound linked to directional structure, not another equivalent square. R3 global regularity OPEN.
