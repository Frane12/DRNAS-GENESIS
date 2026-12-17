# DRNAS YO-YO — RAW08 signed stress / viscous reserve 19
17 Dec 2026. Based on verified HEAD 76cf27ab2493a4442f658cacc7e1eaf6979e3aa7 and DIRECT-RESTART18, SIGNED-NEAR-REDUCTION17, RAW-RESERVE09, ENERGY-PAID-RENEWAL-LIFETIME. Alternative sufficient route, not a proof of the N_K bound or of general regularity. No bibliographic novelty claim.

## Exact R3: complete the square with the existing viscous remainder
Use unchanged R3 conventions, K, Q, W, B*, rho, Z, eligible windows, b=P_{>=Q}u, alpha=2nu K² and tau as in DIRECT-RESTART18. Smooth real solenoidal finite-energy unforced NS prefix, sufficient decay and trilinear regularity. Let n=-P_Leray div(b tensor b) (near acceleration), so J_near=Re<u,W n>. Set r=|xi|, R=integral (r²-K²) W |uhat|² >=0. The exact F equation is F'+alpha F=J_far+J_near-nu R. Here R is the remaining part of D_W after removing 2K² F; NOT another physical dissipation.
On r>K define X=sqrt((r²-K²)W) uhat and L=sqrt(W/(r²-K²)) nhat, zero elsewhere, with unitary Fourier transform. The ratio has a bounded limit at r=K; assign zero there since W=0 and the pairing is unchanged. Set H=||L||2² and G=||X-L/(2nu)||2². Then
    J_near-nu R = H/(4nu)-nu G.
This is exact, retains actual signs and includes alignment and mismatch. Both signs of net near work are possible. For projected stress Ahat_b=(I-e e^T) Fourier(b tensor b)e, e=xi/r, nhat=-i r Ahat_b, one has
    H=integral_(r>K) [r² W/(r²-K²)] |Ahat_b|² <= (4/3)||P_{>K} A_b||2².
Proof: in K<r<2K the factor is r²/(3K²); for r>=2K it is r²/(r²-K²). Maximum 4/3 at 2K. No nonsmooth sqrt(W) commutator is used. Physical units: F,B L^5/T², R L³/T², H L^7/T^4, G L³/T²; each term of F' L^5/T³. Pressure cancels in this global spectral test only, not in the material energy balance.

## Conditional R3: a new sufficient observable, not an independent energy budget
Define C_K as sup over original eligible windows of [integral exp(-alpha(t-r_time)) (H/(4nu)-nu G) dt]_+/B*, with zero convention when B*=0. By reduction17, far memory is o(1) on the same fixed trajectory. Apply the unchanged direct restart comparison of 18 to the exact F equation but with effective source J_far+H/(4nu)-nu G. It yields the SAME tail contraction under limsup_dyadic C_K<3/16. In particular either of the following stronger sufficient conditions works:
    limsup sup_I integral_I exp(-alpha(t-s)) H(s) ds / (nu B*) < 3/4;
    limsup sup_I integral_I exp(-alpha(t-s)) ||P_{>K} A_b(s)||2² ds / (nu B*) < 9/16.
The last follows from H<=4/3 times stress norm squared. These are dimensionless. They do NOT imply the original N_K<3/16; they use the viscous remainder which the earlier direct comparison discarded. They are alternative diagnostics, not additive constraints. Do not combine with the old R or material dissipation as another sink. The energy-paid negative-order stress action from ENERGY-PAID-RENEWAL-LIFETIME does not imply this normalized zero-order action bound. For the simultaneous NS scaling u_lambda(t,x)=lambda u(lambda²t,lambda x) at fixed nu and correspondingly scaled K,Q, this zero-order normalized action is invariant while total E scales lambda^(-1), so a small total E alone cannot enforce the threshold by scaling. No proof of the fixed-data asymptotic signed stress condition, nor of equivalence with B_hi or of a material pressure bridge.

## Executed finite exact checks and adverse T3 initial operator
10000 exact rational scalar checks (Python Fraction, seed171219) of completed-square identity and multiplier bound, including negative work, no failures. Reproduce:
    from fractions import Fraction as F
    from random import Random
    rng=Random(171219)
    for _ in range(10000):
        x=F(rng.randrange(101,2001),100); w=min(F(1),(x-1)/3)
        u=F(rng.randrange(-40,41),7); N=F(rng.randrange(-40,41),11); nu=F(rng.randrange(1,21),13)
        R=(x-1)*w*u*u; J=w*u*N; H=w*N*N/(x-1)
        assert J-nu*R==H/(4*nu)-nu*(x-1)*w*(u-N/(2*nu*(x-1)))**2
        assert x*w/(x-1)<=F(4,3)
Exact initial periodic field (normalized 2pi torus mean): u=(sin y,0,cos x+sin x sin y), K=1, Q=1/2, nu=1/4. It is solenoidal and the nonlinear term is (0,0,sin x sin y-cos x sin² y), already divergence-free. This is an initial-operator control, NOT a new time integration. At r²=2 W=1/3; r²=5 W=1; r²=1 W=0. Thus F=1/24, R=1/12, J=1/12, H=1/12+1/64=19/192, ||P_{>K}A_b||²=1/8+1/80=11/80. For u and -u respectively, exact executed Fraction arithmetic gives net work 1/16 and -5/48, nonnegative mismatch nu G=7/192 and 13/64. Identical stress norm and energy do not determine the sign of the effective renewal. No T3 normalization used to assert R3 bounds.

## Operations
Read current main, DIRECT-RESTART18 full diff including preceding audit ledger, canonical priority, #416, #300 comment 7791056260, reduction17, RAW-RESERVE09, RAW-MID-BAND11, RAW-TRIAD-ABSORPTION09, ENERGY-PAID-RENEWAL-LIFETIME. Recent 20 runs unchanged; queued/in_progress counts both 0. Job 153992765863 skipped; old run 49959347987 job153990944416 failed and 153990458928/153990944410 succeeded, 153991594184 skipped. No new successful CI after repair established. Latest 10 artifact IDs checked; latest three 17072824842/17072604286/17072559249 already audited in prior notes, no new IDs; no redundant download or old log replay. Did not newly exhaust older historical archive inventory or independently replay the global ledger. No new N/dt convergence data or full late-record fields; earlier 18 interior windows remain unverified per 18. No new DNS or native CORE: NOT_RUN. No changes to index, proof ledger, threshold, schedules, or previous work. Next: measure H and G together with signed near work on existing complete windows where full fields become available, or obtain a uniform fixed-data bound on the effective signed source; do not treat the stress norm alone as a measured prediction. R3 OPEN.
