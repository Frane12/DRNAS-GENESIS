# DRNAS YO-YO — high acceleration action / parent-tail bound 26
17 Dec 2026. Targeted continuation of LOW-ACCELERATION-DECAY25 (cb594990c11ac25a1da278133fedbde156169bf8) and DOUBLE-MEMORY-COMMUTATOR24. Same frozen W,Q,K,M_d, B*, eligible intervals and 3/16 criterion. No new proof admission or bibliographic novelty claim.

## Exact derivative relocation, R3
Smooth unforced real solenoidal finite-energy NS on [0,T), unitary Fourier transform, sufficient integrability. Let b=P_{>=Q}u, w_h=P_{>ell}P_{>=Q}N_full(u), with ell as in 25. M=M_d fixed at a given time and lag. By skew adjointness and div w_h=0, C4(M;w_h)=<w_h,[b.grad,M]b>+1/2<b,[w_h.grad,M]b> equals
 C_h=<w_h,(b.grad)Mb+(grad Mb)^T b-M[(b.grad)b]>.
The gradient convention is (grad v)_ij=partial_j v_i. Indeed -(grad b)^T Mb differs from +(grad Mb)^T b by -grad(b.Mb), which pairs to zero with w_h. No assumption of small far acceleration or positive sign.

## Parent-tail estimate
Let b_l=P_{<K/2}b, b_H=b-b_l, B=||P_{>=K/2}u||2²/2. Keep the actual low norm rather than assuming a sharp Fourier projector contracts L3. From 25, r² M<=2/(3nu): for K<r<2K use M<=1/(6nu K²); for r>=2K use r²/(2nu(r²-K²))<=2/(3nu).
Let C_S be a valid homogeneous Sobolev constant for ||v||6<=C_S||grad v||2, also valid for vector/tensor fields via the norm gradient inequality. Hence ||grad Mb||6<=2 C_S ||b_H||2/(3nu), and ||grad Mw_h||6<=2 C_S||w_h||2/(3nu). The first two terms of C_h cost at most 2||w_h||2||b||3||grad Mb||6. In the third term integrate by parts, <Mw_h,(b.grad)b>=-<grad Mw_h,b tensor b>. The b_l tensor b_l term is zero by support: its frequencies are below K where M vanishes. The remainder is b_H tensor b+b_l tensor b_H. Hölder gives
 |C_h| <= (2 C_S/(3nu)) sqrt(2B) ||w_h||2 U3,
 U3=3||b||3+||b_l||3.
This is scale-consistent and does not lose the parent-tail factor. It is an absolute upper bound of a signed term, not its sign or an independent physical energy sink.

For I original eligible window of length <=tau=1/(nu K²), B*=sup B>0, define A_h(I)=int_I ||w_h||2², D_Q(I)=int_I ||grad b||2², E_Q*=sup ||b||2²/2. Cauchy in time yields
 |int_I C_h(M_(t-v);w_h(v))dv|/B* <= (2 sqrt(2) C_S/(3nu sqrt(B*))) sqrt(A_h(I) int_I U3²).
Interpolation ||b||3²<=C_S||b||2||grad b||2, also for b_l by L2 Fourier contraction, and Minkowski in time imply
 int_I U3² <=16 C_S sqrt(2 E_Q*) sqrt(tau D_Q(I)).
Thus a sufficient condition for this one channel to vanish uniformly is
 sup_I A_h(I) sqrt(E_Q* tau D_Q(I))/(nu² B*) ->0.
The product is dimensionless and invariant under NS scaling when K,Q,ell scale with the data. D_Q([0,T)) ->0 by dominated convergence and the exact energy identity; no rate or bound on the remaining normalized acceleration action follows. Energy alone bounds the stress in L_t^(4/3)L_x² by interpolation but does not bound its derivative w_h in L_t²L_x². In particular do not replace A_h by the enstrophy budget. Neither B* bounded away from zero nor tail uniform smallness assumed. B*=0 uses zero normalized contribution. Remaining initial endpoint and cubic viscous terms from 24 also need control; no new equivalence to material B_hi or proof of C_K<3/16. R3 OPEN.

## Executed independent finite periodic verification
Local NumPy script, normalized (2pi)^3 FFT, N=24, real Gaussian fields with seed171226 projected to zero-mean solenoidal max_i |k_i|<=7. Eight fields, (K,Q,ell)=(5,.5,1.25),(6,1,1.5),(7,1,1.75), nu=.02,.2, d=.4/(nu K²). Products on full grid then projected to retained support. 48 correlated static operator cases. Original two commutators vs relocated-gradient expression max absolute defect 9.86623976961809e-18. All satisfy the directly measured Hölder cap 2||w_h||2||b||3||grad Mb||6+||grad Mw_h||6||b_H||2(||b||3+||b_l||3), maximum ratio .0016843342935982215. 30 positive,18 negative; max sampled nu r² M=.27237784009257027. These are actual local initial-operator calculations, not DNS, independent trajectories, N/dt convergence, or numerical evaluation of the R3 Sobolev constant.

## Operations
Verified HEAD cb594990 and finding25. Recent five run IDs 49960039050/49959347987/49953385565/49953378033/49953348826 and five artifact IDs 17072824842/17072604286/17072559249/17071405764/17071150446 unchanged. No repeated archive downloads or full historical/ledger audit; no fresh CI success. No DNS/native CORE dispatch (NOT_RUN), no proof ledger, threshold, index or schedule edits. Next single target: exploit w_h=-P div(u tensor u) to control the signed integrated action rather than assume an L2 acceleration bound. If not attainable, isolate a critical-scale obstruction.