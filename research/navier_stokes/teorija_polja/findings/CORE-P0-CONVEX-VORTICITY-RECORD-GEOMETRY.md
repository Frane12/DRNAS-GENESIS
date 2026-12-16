# P0 — convex vorticity reservoir: removing the indefinite viscosity/pressure source
16 Dec 2026. Alternative to the unresolved signed residual in 9e97e73eb9ffb10f23504c3be883b4f398206cdc, using the same full-trajectory first-record bookkeeping, not another pressure-sign assumption. Also uses 20a2d2e (record scale), 0cc5d6e (weighted bending) and 979bbf6 (centered Fourier bound). Main at start and recheck 9e97e73e. No claim of bibliographic novelty; Lp vorticity identities and integration by parts are standard. New composition here is a nonsingular convex log-reservoir across record dips, adaptive source-only cut, and a sharper joint longitudinal/angular dissipation metric. Smooth unforced real solenoidal finite-energy R3 NS prefix, sufficient decay/regularity for the indicated integrations, nu>0, E0>0, Y0>0. Start at a positive smooth time if necessary. Physical spatial integrals.

## Exact convex vorticity budget
E=||u||2²/2, Y=||omega||2², X=||grad omega||2², omega=curl u, S=sym grad u. Set a=|omega|, xi=omega/a where a>0, Q=(int a^4)^(1/2)=||omega||4². Testing the full vorticity equation by a² omega gives
    Q'=2(A4-nu D4)/Q,
    A4=int a^4 xi.S xi,
    D4=int [3 a²|grad a|²+a^4|grad xi|²]>=0.
Indeed grad(a² omega):grad omega=a²|grad omega|²+2a²|grad a|²; split |grad omega|²=|grad a|²+a²|grad xi|². Weighted integrands are zero at a=0, with Sobolev chain rule. No pressure Hessian in this tested equation; pressure remains implicit in the true velocity/vorticity evolution. This changes reservoir, not a proof of the old b residual or a statement that all viscous cross terms in that residual are negative. Units [Q]=L^(3/2)/T², [A4]=L³/T⁵, [D4]=L/T⁴. Use q(t)=log(1+Q/Qref) with a fixed Qref>0 having units Q. At Q>0,
    q'=2(A4-nu D4)/[Q(Q+Qref)].
At Q=0 set ratios zero a.e.; the locally absolutely continuous nonnegative Q has derivative zero a.e. on its zero set. No division at pointwise vorticity zeros.

## Record threshold and complete-path Abel reduction
Let Yn=2^n Y0 and tn first hits (t0 initial), In=[tn,t_(n+1)], Jn final ascents, Delta E_n=nu int_In Y. At higher first hits, Y'>=0, hence J=int omega.S omega >=nu X. By Cauchy, J<=||S||2 Q=sqrt(Y/2)Q (solenoidal integration identity). Since X>=Y²/(2E0),
    Q(tn)>=nu Yn^(3/2)/(sqrt(2) E0) (n>=1).
Thus q(tn)>=a0 n-C0, a0=(3/2)log 2, C0 finite nonnegative constant depending on Qref,Y0,E0,nu; take C0 large enough also at n=0. With h_n=1/(n+1), exact Abel summation gives
    sum_(n=0)^N h_n (q(t_(n+1))-q(tn))
      = h_N q(t_(N+1))-q(t0)+sum_(j=1)^N(h_(j-1)-h_j)q(tj)
      >= a0 sum_(n=0)^N h_n - C0 - q(t0).
A hypothetical finite first H1 blowup forces divergence, regardless of dips of Q or Y between records.

Use existing M_n=2K0 (Yn/Y0)^(1/3)(n+1)^(2/3), and on the entire In set m(t)=M_n min(1,(Y(t)/Yn)^(1/3)). On Jn it equals M_n, in dips it decreases. This is a source decomposition only: do not differentiate a moving projected field. Split u=v+w, v=P_{<m(t)}u, w=P_{>=m(t)}u, S=S_l+S_h. All vorticity omega is the full field. At Y=0 take S_l=0. Fourier Cauchy gives ||S_l||inf<=C m^(3/2) sqrt(Y) <= C M_n^(3/2) Y/sqrt(Yn)=C' (n+1)Y. Consequently for A4l=int a^4 xi.S_l xi,
    sum_n h_n int_In |2 A4l/[Q(Q+Qref)]| dt <= (2 C'/nu) E0.
This absolute low-input bound holds even through the record gaps; no derivatives of m(t), no Lp boundedness assumption for sharp spherical multipliers (only L2 and low-frequency Bernstein). In particular at a hypothetical blowup the signed residual
    sum_n h_n int_In 2(A4h-nu D4)/[Q(Q+Qref)] dt
diverges to +infinity (partial sums), where A4h uses S_h, and the full D4 is retained. A finite upper bound on this signed sum excludes finite first H1 blowup. This route avoids the open b-pressure residual instead of falsely closing it.

## Joint longitudinal/angular geometry and a sharper conditional gate
Define kappa=(xi.grad)xi and d=div xi where a>0. Since div omega=0, xi.grad a=-a d. The full divergence of a^4 xi tensor xi equals a^4(kappa-3 xi d). Since xi tensor xi is symmetric, integration by parts gives
    A4h=-int a^4(w_perp.kappa-3 w_parallel d),
where w_parallel=w.xi and w_perp=w-w_parallel xi. In a tangent frame xi=e3, the two nonzero components of kappa are third-column entries of grad xi; d is the sum of the two tangent diagonal entries. Their squares are disjoint, hence |grad xi|²>=|kappa|²+d²/2. Also a²|grad a|²>=a^4 d². Combining BOTH contributions yields the stronger budget
    Db4=int a^4(|kappa|²+(7/2)d²) <= D4.
This is a subset of the existing D4, not extra viscosity. Define U4=int a^4(|w_perp|²+(18/7)w_parallel²), c4=A4h/sqrt(U4 Db4) with zero on degenerate factors, beta4=Db4/D4 with zero when D4=0. Then |c4|<=1, beta4 in [0,1] by weighted Cauchy, and
    A4h=c4 sqrt(U4 Db4).
Here [U4]=L^5/T^6, so sqrt(U4 Db4) has units A4. The coefficients 7/2 and 18/7 are dual: 3²/(7/2)=18/7. In particular longitudinal amplitude-gradient cost cannot be ignored.
Pointwise maximization in z=sqrt(D4) of (c4)_+ sqrt(U4 beta4) z - nu z² yields
    (A4h-nu D4)_+ <= U4 beta4 (c4)_+²/(4nu).
No assumed temporal decay of beta4 or c4. Thus a sufficient same-trajectory criterion is
    sum_n h_n int_In [U4/Q²] beta4 (c4)_+² dt < infinity,
with zero ratios at Q=0. In fact one can restrict integrands to {A4h>nu D4}; the regularized log derivative is bounded there by [U4/Q²] beta4(c4)_+²/(2nu). U4/Q² is an a^4-weighted squared high velocity, units L²/T², not a global kinetic-energy share. The upper bound U4/Q²<=(18/7)||w||inf² and earlier centered Fourier inequality ||w||inf²<=C sqrt(Y_h V_h) (V_h=X_h-Y_h²/||w||2²) yield weaker sufficient conditions; none are shown finite for arbitrary solutions. In particular ordinary energy controls neither this concentration-weighted velocity nor its time integral. This is conditional regularity, not a closure of P0 or proof of a universal decay law. It is related to classical velocity Serrin-type criteria but retains actual angular and signed localization.

## Executed exact arithmetic and operations
Local Python Fraction checker: all 3^6 tangent derivative matrices with entries -1,0,1, all 3² transverse amplitude derivative pairs at a=1 with longitudinal derivative fixed by -d, all 3³ velocity triples: 177147 combinations. Verified Db4<=D4 and (u1*k1+u2*k2-3*u3*d)^2 <= (u1²+u2²+18*u3²/7) Db4 exactly in every case. Also 13 exact rational finite Abel checks on nonmonotone test sequences q_j=max(0,j-3)+5(j mod 3); equality and lower bound checked. These are algebra regression, not PDE/interval certificates. No new DNS or archive reread. Rechecked actual RECORD-BLOCK49 run 49777187164 (same four job IDs 153350751997/153350979147/153350979170/153350979184 success), RECORD-WINDOW run 49777255129 (153351002329/153351341819/153351341892/153351341979 success), NEMESIS audit 49815176375 (153482414775 success, previously reviewed); no new IDs in targeted runs. No exhaustive Actions inventory, independent NHC or interval cert. New analytic note, no replacement of prior work. Next P0 priority: derive a bound for the actual concentration-weighted signed geometry factor or analyze it in already saved record fields (not launch a duplicate DNS); distinguish low-input summability already proved from the open high-input temporal control. Global R3 OPEN.
