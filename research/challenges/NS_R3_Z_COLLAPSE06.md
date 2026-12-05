# NS R3 Z-COLLAPSE06 — weak-critical depletion restart gate

Research-only sequel to #272–276. #276 dedicated arithmetic CI 47560173171 succeeded. Scope: actual unforced classical incompressible NS smooth H^s prefix on R3 (s sufficiently large, e.g. s>5/2), nu>0, finite initial energy E0=||u0||_2^2/2. No Planck cutoff, axial symmetry, one-core assumption or claim of novelty/global proof. Main, native registry, proof memory and scheduler untouched.

## 1. Statement

For a fixed amplitude Lambda>0 define
    C_Lambda(t)=nu^(-1) sup_(lambda>=Lambda) lambda |{x:|omega(x,t)|>lambda}|^(2/3).
This is the weak L^(3/2) quasi-norm of omega 1_(|omega|>Lambda), divided by nu, since thresholds below Lambda cannot increase the supremum. It counts every hot component, not just one connected core or one axis. There exist universal positive constants epsilon and c such that, if C_Lambda(t0)<=epsilon at a smooth restart slice with E0>0, the actual smooth solution cannot have its finite maximal time less than
    t0 + c*nu^3 * (sqrt(2E0))^(-12/5) * Lambda^(-8/5).
Equality of the lifespan bound is not needed for the argument below. In particular for every fixed Lambda>0, a finite maximal smooth time T implies liminf_(t->T) C_Lambda(t)>=epsilon. The smallness threshold is a sufficient one, not a numerically identified sharp threshold or guarantee of vortex extinction.

For a quantitative moving threshold choose Lambda(t)=c0*nu^(15/8)*(sqrt(2E0))^(-3/2)*(T-t)^(-5/8) with c0>0 sufficiently small depending only on c. Then for all t<T on a hypothetical finite smooth prefix C_Lambda(t)(t)>epsilon (otherwise the restart window exceeds T). Thus some lambda>=Lambda(t) has lambda^(3/2)|{|omega|>lambda}| >= (epsilon*nu/2)^(3/2). No conclusion on the connectedness or individual axial thickness of this set. E0=0 gives the trivial zero solution.

## 2. Proof from the full velocity equation

Normalize v=u/nu, eta=curl v=omega/nu, tau=nu(t-t0). Write S=sqrt(2E0)/nu, L=Lambda/nu and H=||eta 1_(|eta|>L)||_(3/2,infty). Here H=C_Lambda(t0). On the restart slice ||v||_2<=S. For R>0 and heat kernel G_s,
    v=G_(R^2)*v+K_R*eta,  K_R=int_0^(R^2) curl G_s ds,
because -Delta v=curl eta. The matrix curl kernel has ||K_R||_1<=C R and |K_R(x)|<=C/|x|^2 from Gaussian integration. Define b=G_(R^2)*v+K_R*(eta 1_(|eta|<=L)), g=K_R*(eta 1_(|eta|>L)).
Then ||b||_infinity<=C(R^(-3/2)S+R L). The weak fractional integration inequality yields ||g||_(3,infty)<=C H.

For clarity that weak mapping follows from standard HLS endpoints: split f=eta 1_(|eta|>L) at arbitrary magnitude A>0. The distribution bound mu_f(s)<=(H/s)^(3/2) gives ||f_>A||_1<=3 H^(3/2) A^(-1/2), ||f_<=A||_2^2<=4 H^(3/2) A^(1/2). Convolution dominated by |x|^-2 is weak type (1,3/2) and strong type (2,6). At output threshold q>0 choose A=q^2/H for H>0 and use the union bound at q/2. Both pieces then have measure <=C H^3/q^3. If H=0 the high part vanishes. This proves the claimed weak mapping with a universal constant.

Choose R=(S/L)^(2/5). Then B=C S^(2/5)L^(3/5) bounds ||b||_infinity. Let v_hi=v 1_(|v|>2B) and v_lo=v-v_hi (these pieces are not asserted to be solenoidal). Since |g|>=|v|/2 on the high set, ||v_hi||_(3,infty)<=2||g||_(3,infty)<=C H. Since |v_lo|<=2B and ||v_lo||_2<=S, ||v_lo||_6<=(2B)^(2/3) S^(1/3)<=C S^(3/5)L^(2/5). Direct heat smoothing gives
    sup_(0<tau<=delta) tau^(1/4)||G_tau*v||_6 <= C1 H+C2 delta^(1/4) S^(3/5)L^(2/5).
One elementary proof of weak L3 heat smoothing: for f with W=||f||_(3,infty)>0, ||f_>A||_2^2<=3 W^3/A and ||f_<=A||_6^6<=2 W^3 A^3 by integrating the distribution. Apply the L2-to-L6 heat bound C tau^(-1/2) to the high part and L6 contraction to the low part, choosing A=W/sqrt(tau). W=0 is trivial.

Use the actual smooth solution's Duhamel formula including the Leray projection. The standard L3-to-L6 gradient projected heat bound follows from boundedness of the Leray projection on L6 and Gaussian gradient smoothing:
    ||e^((tau-s)Delta) P div (v tensor v)||_6<=C (tau-s)^(-3/4)||v||_6^2.
Let X(q)=sup_(0<tau<=q) tau^(1/4)||v(tau)||_6 on the actual prefix. X is continuous, tends to zero at restart, and
    X(q)<=A_delta+C3 X(q)^2,
where A_delta=C1 H+C2 delta^(1/4)S^(3/5)L^(2/5), and C3 includes finite integral int_0^1 (1-r)^(-3/4) r^(-1/2) dr. Choose H<=epsilon so C1 H<=1/(16C3) and delta=c S^(-12/5)L^(-8/5) with C2 delta^(1/4)S^(3/5)L^(2/5)<=1/(16C3). A first hit of 2A_delta contradicts X<=A_delta+C3 X^2, as 4 C3 A_delta<=1/2. If A_delta=0 the solution is trivial (or use a positive upper bound for A_delta). Hence X<=2A_delta up to the earlier of delta and the actual maximal time.

If the actual finite maximal time is within this interval, the L6 norm is uniformly bounded on the second half of that positive-length interval. The standard continuation criterion (e.g. H1 energy estimate with ||v||_6^4 times ||grad v||_2^2 on the right, and local H1 existence) then extends the smooth solution, a contradiction. This is a bootstrap on the SAME actual solution, not a claim that amplitude-truncated pieces are independently NS solutions. Restoring time yields delta/nu=c nu^3 (sqrt(2E0))^(-12/5) Lambda^(-8/5). No assumption of small full L3 or small full kinetic energy.

The argument is a specialization of standard small critical Lorentz/Kato theory; no novelty claim. Context: Hao Jia, "Uniqueness of solutions to Navier-Stokes equation with small initial data in L3,infinity(R3)", arXiv:1409.8382; HLS endpoint inequalities; Seregin arXiv:1104.3615 for the previous strong L3 route.

## 3. Application to the vanishing-circulation halo

For the proposed kinematic family u_h=a(h) chi(r)(-y,x,0)/(h^2+r^2), 0<=chi<=1 with fixed smooth compact cutoff, |u_h|<=a(h)/r away from r=0, and |curl u_h|<=C_chi a(h)/(h^2+r^2). Hence ||u_h||_(3,infty)<= (4*pi/3)^(1/3) a(h) and ||curl u_h||_(3/2,infty)<=C a(h). If a(h)->0 then all C_Lambda->0, even when a(h)^3 log(1/h)->infinity (e.g. a(h)=log(1/h)^(-1/4) in dimensionless units). Therefore an actual finite-energy NS trajectory cannot approach singularity while retaining this global weak-critical depletion; the criterion in Section 1 contradicts it. This is stronger than checking the curl residual of that specific ansatz. More general cores/halos need not obey these weak bounds.

## 4. NEMESIS: energy and size alone do not force depletion

For a fixed nonzero Schwartz solenoidal V and a>0, u_h(x)=a*nu/h V(x/h) has energy proportional to a^2 nu^2 h, but the full weak L^(3/2) norm of curl u_h divided by nu is a||curl V||_(3/2,infty), independent of h. For any fixed Lambda, as h->0 the truncated weak norm tends to the same full value by monotone threshold expansion. Thus arbitrarily small energy, tiny geometric size and arbitrarily large maximum vorticity can coexist with non-small C_Lambda. These are admissible smooth initial slices, not a singular trajectory. No universal conclusion from energy alone. The exact geometric shell controls also demonstrate how weak L3 may vanish while strong L3 grows; these scalar distributions are not asserted to be solenoidal fields or PDE solutions.

## 5. Gate and reproducibility

Exact integer replay checks truncated moments of finite dyadic distributions, multiscale shell separation, the scalar first-hit barrier, and critical scaling. This is arithmetic only. Native CORE NOT_RUN for this adapter; independent continuum audit PENDING; universal regularity UNKNOWN. The new open obligation is to derive actual weak-critical depletion below epsilon at suitable late times from the dynamics, or an incompatible necessary recharge cost, including multiple cores and nonlocal interactions. No SAT certificate or numerical experiment is a substitute for that step.
