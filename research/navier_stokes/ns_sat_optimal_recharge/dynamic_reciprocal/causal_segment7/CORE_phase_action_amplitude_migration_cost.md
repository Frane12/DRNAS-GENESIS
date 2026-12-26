# CORE phase/polarization versus necessary amplitude migration on true records

Full smooth unforced NS on R³, ν>0. λ=|ξ|², a=|û|, e=û/a on a>0, N=−Leray(u·∇u), N_parallel=Re(e* N̂), U=2E, Z,A raw positive moments, c=Z/U, K_spec=UA/Z² (equals running K=UA/M² at true record), Δ=A/Z−c. All allocations untouched.

## 1. Phase action not a necessary universal price

On a>0, a_t=N_parallel−νλa, e_t=(N̂−eN_parallel)/a. Pointwise ||N̂||²=N_parallel²+a²||e_t||². On zero set retain undivided ||N̂||²; for smooth time coefficients N̂=0 almost everywhere on identically zero time branch, crossings allowed.

Actual periodic 2D3C shear histories used in certified finite regeneration/order/near-saturation (d15d1ad,50991ebd,0d938ae): each Fourier coefficient lies in fixed real line times i, base shear polarized e2, passive scalar modes polarized e3. Nonlinear N̂ lies on same real line for each mode (full actual convection). Thus e_t=0 on every nonzero mode except sign changes at zero, and weighted angular action is exactly zero a.e.; all nonlinear action is amplitude change. Real n>0, positive S_o, true growing records and verified finite W_J regenerations occur despite no angular movement. Pressure is constant in this family, not general 3D.

Small nonzero genuine pressure perturbation σ sin z to first component, as explicit 3D near-saturation previously constructed, preserves strict finite-interval positive feed/record signs and exact ν-retuned boundary. Initial odd real u remains odd, so Fourier coefficients still purely imaginary (no scalar complex phase rotation, real polarization may move). As σ→0, true smooth local solutions converge in high Sobolev norms for a common fixed finite interval; each nonzero base coefficient has parallel N and angular defect zero. For modes identically zero, N=0; isolated coefficient zeros have measure zero in time (analytic linear passive-scalar coefficients). Strong convergence and uniform high-frequency tail of N imply ∫Σ angular defect→0 by finite-mode dominated convergence plus tail. Hence nonzero-pressure actual 3D can have arbitrarily small angular action on positive record-gain interval, no universal positive angular lower price inferred from such signs.

Actual compact R³ limit for angular fraction, in addition to prior strict sign localization: use even compact slow envelope χ(x/L) and exact periodic amplitude family U_a(t,x) from dd457dde. Leading field and nonlinear source U_χ,N_χ have Fourier packets i d_k f_k(x/L)e^{ik·x}, i d_k g_k(x/L)e^{ik·x}, respectively; d_k fixed real coordinate, f_k,g_k real even compact. At rescaled packet coordinate η=L(ξ−k), their transforms are real, so N parallel e wherever f̂≠0. Real-analytic Fourier transform of compact f has zero set measure zero unless f identically zero; for a.e. time either nontrivial coefficient or both identically zero (choose one envelope amplitude with nontrivial analytic periodic coefficient, then its temporal zeros discrete). Finite packet disjointness and uniform smooth Fourier tails reduce to finite packet coordinates, and actual u_L,N_L converge in normalized L² to leading sums by the previous projected localization residual/difference estimates. The angular defect functional |N|²−[Re(e*N)]² is continuous at u≠0 and also at (u,N)=(0,0), bounded by |N|²; strong L² convergence and subsequence a.e. convergence imply normalized integrated angular defect→0. Tail control from uniform summable periodic coefficient decay. Small σ≠0 pressure perturbation followed by sufficiently large L gives true finite-energy R³ nonzero pressure with arbitrarily small angular fraction and strict physical feeding signs. Varying initial data, not infinitely reactivated one fluid. ν-fixed spatial scaling may fix total E0 across such families while compressing time, weighted angular action scales λ_scale^-1 and record log gain unchanged. No uniform data-dependent bound disproved.

The previous assigned continuous fixed-L K2,v.25 saturation (0d938ae) can also be chosen with radial nonnegative amplitudes and angular fixed phase/polarization on each cap. Pure radial dilation preserves e wherever a>0; assigned F=u_t+Lu purely amplitude, ∫||F||²/M² finite and n−j=μ exactly. It already fails true nonlinear trijad beyond support as proved. This shows scalar+fixed L+phase action alone cannot force harmonic margin; actual nonlinear transfer essential.

## 2. Genuine necessary amplitude migration (signed tail trijad cost)

ρ(ξ,t)=a²/U probability, Eρ λ=c, Eρ λ²=K_spec c². Consider actual smooth interval [t_a,t_b], endpoints c_b/c_a≥32K_* and K_spec(t_b)≤K_*. Set FIXED threshold R=c_b/2 for this interval and high spectral mass F_R=∫_{λ≥R}ρ.
 Paley–Zygmund at b: F_R(b)≥1/(4K_*).
 Markov at a: F_R(a)≤c_a/R≤1/(16K_*).
 Therefore F_R(b)−F_R(a)≥3/(16K_*), and sqrt(F_R(b))−sqrt(F_R(a))≥1/(4sqrt K_*).

Orthogonal sharp Fourier high-pass u_H (λ≥R), u_L complement. Exact normalized tail derivative
 F_R'=2P_H/U−2ν∫_H(λ−c)ρ, P_H=<N,u_H>.
 The viscous term is always nonpositive: ∫_H(λ−c)ρ=F_R(1−F_R)(conditional mean high−conditional mean low)≥0, including trivial mass 0/1. This is stronger than an unsigned amplitude transport estimate. Thus actual signed nonlinear cross-band feed must satisfy
 ∫_{t_a}^{t_b} P_H/U dt ≥3/(32K_*).
 Internal tail transfer cancels exactly: with B(a,b)=−Leray(a·∇b), <B(u_H,u_H),u_H>=<B(u_L,u_H),u_H>=0, so P_H=<B(u_L,u_L)+B(u_H,u_L),u_H>. Real cross-boundary trijad feed, all signs retained, not an angular lower bound and not a separate physical debit.

By Cauchy P_H≤sqrt(U F_R)||N_parallel||_H, hence (sqrt F_R)'≤||N_parallel||_H/sqrt U (regularize by sqrt(F+ε) at zeros). Integrate to get actual amplitude cost
 ∫_I ||N_parallel||_H/sqrt U dt≥1/(4sqrt K_*).
 Weighted action lower via Cauchy:
 ∫_I ||N_parallel||_H²/M² dt ≥ [16K_* ∫_I M²/U dt]^-1.
 This is a genuine necessary migration cost on each record-factor interval, requiring only endpoint bounds above, even if off-record dips between. No U floor needed. With infinitely many such disjoint intervals, if ∑ reciprocals of ∫_I M²/U diverged, finite known weighted nonlinear action would contradict. But no such harmonic lower series proved. In previous scalar saturation x'=κx^11/9,Z=M=x^9,U→U*>0, factor cycles have ∫_I M²/U ~ x^8 (geometric increase), so reciprocals summable. Actual assigned fixed-L profile obeys same necessary migration costs and clocks but not true trijad coupling.

A simpler global amplitude bound at growing record: P=<N_parallel,λa>, energy orthogonality <N_parallel,a>=0, so ||N_parallel||²≥P²/(A−Z²/U)=P²/(ZΔ). As P≥Zg/2, M=Z, weighted ≥g²/(4 ZΔ). If K_spec bounded and U floor, gives finite ∫g²/Z² on growing records. α>.5 scalar saturation obeys it while ∫g diverges.

If additionally K_spec≤K_* throughout [a,b] (continuous growing-record sector with K_rec bounded, or explicitly actual spectral kurtosis bounded), known Sobolev ||N||≤K6 Z^.75 A^.25 gives ||N||/sqrt U≤K6 K_*^.25 M_b^.25 U_b^−.75 Z. Combine amplitude migration to obtain actual positive kinetic-clock lower
 ∫_I Z dt≥U_b^.75/(4 K6 K_*^.75 M_b^.25).
 For K_rec≤K_* and z=Z/M≥z_*, replace by extra factor z_*^.5 (actual K_spec≤K_*/z_*²). Do NOT assume K_spec bounded off-record solely because running K bounded; without z lower, use ||N||/sqrt U≤K6 K_*^.25 M_b^.5 U_b^−.75 Z^.75 and time Hölder. Even with U floor, geometric record growth makes lower series M_b^-1/4 summable; scalar α=.9 pays larger per-cycle ∫Z~M^-1/9. Thus no energy-only harmonic contradiction.

## 3. Exact phase product memory interpretation
For full triad energy product T(k,p,q)=Re[-i(û_p·q)(û_q·conj û_k)], exact derivative includes −ν(|k|²+|p|²+|q|²)T plus three full factors with N replacing each û. In phase-polarization variables, even when angular terms identically zero, product derivative may be large via signed amplitude feeding/polarized advection; actual shear memory law and pressure perturbation already show this. The necessary tail migration above uses actual cross-band nonlinear feed, not presupposed phase rotation. Existing weighted phase/action clocks cannot alone yield the missing divergent record margin; need new full nonlinear coupling over all scales of same fixed fluid. No double-counting or global conclusion.
