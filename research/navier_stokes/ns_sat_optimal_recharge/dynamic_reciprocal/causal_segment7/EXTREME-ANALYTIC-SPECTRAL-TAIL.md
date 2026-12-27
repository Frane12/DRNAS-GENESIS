# Extreme spectral tails of the actual pure nonlinear strong remainder

24 December 2026. **Uniform direct record-action closure of all sufficiently far absolute high-frequency tails.** The proof is on R^3, from the full viscous projected dynamics, not from observed numerical tail convergence or an analytic assumption on initial data. This additionally narrows the still-open strong nonlinear band.

Use E=||u||_2^2/2, Z=||curl u||_2^2, D=nu||Delta u||_2^2, H=P-D=Z'/2, M(t)=max_{s<=t} Z(s), L=log(M/Z0), A={Z=M,H>0}, J_r=int_A H^2/M^3 dt, as before. Let w=u-exp(nu t Delta)u0 be the exact nonlinear memory of the full solution. Preserve all earlier signed masks including the strong helical remainder and the initial heat-memory split. Assume nontrivial smooth admissible H^m initial data as in the direct record proof. No lower bound on E is used.

## 1. Local analytic radius at the actual current record scale

Choose t0>0 sufficiently small that the standard smooth local solution exists through 2t0 with its finite H^m norms (for any fixed admissible datum). For any later t>=t0 on a smooth prefix put m_* = M(t). Fix a>0, depending on nu,t0,Z0 only, sufficiently small that a <= c0 nu^3 and a/Z0^2 <= t0. Let tau=a/m_*^2 and s=t-tau. The actual field on this whole interval satisfies Z(r)<=m_*; no global continuation beyond t has been assumed.

For a fixed Fourier regularization N>0 define psi_N(k)=min(|k|,N). This radial weight is subadditive under convolution. On [s,t] set theta(r)=beta sqrt(nu/tau)(r-s), beta>0 fixed small. Let U=exp(theta psi_N(D))u, Z_theta=||Lambda U||_2^2, A_theta=||Lambda^2 U||_2^2. The full projected equation u_t+nu Lambda^2 u=b, b=-Leray div(u tensor u), gives exactly the weighted H^1 balance

 (1/2) Z_theta' + nu A_theta =
   theta' <Lambda U, psi_N(D) Lambda U>
   + Re <Lambda^2 U, exp(theta psi_N(D)) b>.

No pressure energy term is discarded independently: the Leray symbol is retained and its operator norm is used. Because psi_N is subadditive, the weighted b convolution is bounded in L2 by

 ||exp(theta psi_N(D)) b||_2
    <= C ||hat U||_1 ||Lambda U||_2
    <= C Z_theta^(3/4) A_theta^(1/4).

The last step is elementary Fourier Cauchy-Schwarz: split at |k|=R, bound the two pieces by C R^(1/2) Z_theta^(1/2) and C R^(-1/2) A_theta^(1/2), then optimize R. The theta derivative term is at most theta' sqrt(Z_theta A_theta) because psi_N<=|k|. Young with the single actual viscous coefficient now gives

 Z_theta' <= C (theta'^2/nu) Z_theta + C nu^-3 Z_theta^3
           <= (C beta^2/tau) Z_theta + C nu^-3 Z_theta^3.

At r=s, theta=0 and Z_theta(s)=Z(s)<=m_*. Bootstrap Z_theta<=2m_* on [s,t]. Under this bound the differential rate of its logarithm is <= C beta^2/tau +4 C nu^-3 m_*^2. Choosing beta,c0 small once makes the integrated rate strictly less than log2. The bootstrap closes uniformly in N,m_*,t. This is a local-in-history consequence of the actual smooth interval, not an assumption of future regularity. At r=t let N->infinity by Fatou:

 int |k|^2 exp(2 c_* |k|/M(t)) |hat u(k,t)|^2 dk <= 2 M(t),
 c_*=beta sqrt(nu a)>0.                                      (1)

The cut weights justify the estimate even for nonanalytic initial data; the first t0 interval is accounted for separately. No differentiating a moving cutoff in the PDE is needed.

## 2. Transfer the analytic bound to pure nonlinear memory

For t>=t0, theta=c_*/M(t)<=c_*/Z0. The heat memory h=exp(nu t Delta)u0 satisfies
 ||Lambda exp(theta Lambda)h||^2 <= C(u0,nu,t0),
by the maximum of exp(2 theta rho-2 nu t rho^2). Thus w=u-h (and any instantaneous orthogonal high-frequency projection of w) satisfies

 int rho^2 exp(2 theta rho) |hat w|^2 <= C M, theta=c_*/M.      (2)

The constant is uniform in t and M. The helical projectors are orthogonal and commute with these radial weights. Fourier Cauchy-Schwarz on the full amplitude yields

 ||hat w||_1 <= (int rho^2 exp(2 theta rho)|hat w|^2)^(1/2)
               (int rho^-2 exp(-2 theta rho) dk)^(1/2)
             <= C M.

For a tail above R/2 the actual fractional stock obeys

 int_{rho>=R/2} rho^3 |hat w|^2
    <= C M^2 exp(-c_* R/(2M)).

Indeed rho exp(-2 theta rho)<=C theta^-1 exp(-theta rho), and on the tail exp(-theta rho)<=exp(-theta R/2). No assumed form of spectral transfer, no monotonic tail decay in time, no numerical tail threshold.

## 3. Bound the exact far-frequency part of the actual pure nonlinear residual

Recall the previous identity P=P_closed+P_R,h+P_R,w, with the original actual masks retained, where in P_R,w all three Fourier factors are nonlinear memory and P_R,h has already been closed. Let P_tail be the selected P_R,w receiving terms for which max(rho_a,rho_b,rho_c)>=R(t); keep the exact original selection, helicities, pressure projection and sign. P_band is the other receiving terms (all radii<R(t)). Thus P_R,w=P_tail+P_band exactly and no previously closed sector is counted again.

In ANY receiving interaction the absolute projected coefficient times the three amplitudes is bounded by C rho_receiver^3 times their product: the advecting mode is solenoidal (c dot U_b=-a dot U_b). The two largest radii in a triad are comparable by triangle inequality. If max>=R both are >=R/2, and rho_receiver^3<=C (rho_i rho_j)^(3/2) for those two labels. This estimate is valid even when only some receiving partners are included, as here; no complete-triad transfer cancellation is assumed on partial masks. Sum the actual signed selected receiving terms, bound their absolute integral by the corresponding nonnegative convolution, split by which two radii are largest, and apply Young/Cauchy:

 |P_tail| <= C ||hat w||_1 ||Lambda^(3/2) w_{rho>=R/2}||_2^2
           <= C M^3 exp(-c_* R/(2M)).                        (3)

Finite helicity sums only affect a fixed constant. Arbitrary further angular, phase, helical, receiving or adaptive masks can only shrink this upper estimate, so this remains a bound of the genuine strong residual after the initial-memory split.

Take the analytical (not computational) cutoff

 R_*(t) = (2/c_*) M(t)(1+L(t)).

By (3), for t>=t0,

 |P_tail| <= C M^3 exp(-(1+L)) = C Z0 M^2.

On the true record set,

 B_tail(T)=int_A |P_tail|^2/M^3 dt
           <= C(u0,nu) int_A M dt
           <= C(u0,nu) E0/nu.

The fixed initial smooth interval [0,t0] also has finite constant contribution to B_tail, using the bounded H^m norms and the absolute receiving convolution estimate for all w modes on that interval. Thus B_tail is UNIFORMLY finite on every smooth prefix, with initial-data and viscosity-dependent constants; there is no frequency resolution, final-time, or reactivation-count dependence.

Consequently

 |int_A H P_tail/M^3 dt| <= epsilon J_r+B_tail/(4 epsilon).

This proves a new whole-history closure of every sufficiently far absolute high-frequency tail of the actual pure nonlinear strong residual. No extra physical viscous drain is subtracted: the estimate uses the actual local Gevrey balance and the original finite enstrophy time clock; D stays exactly once in the signed record ledger. Increasing M normalization is not called physical dissipation.

## 4. One exact narrowed remainder; no premature conclusion

The direct record ledger is now exactly

 J_r= int_A (H/M^3)[ P_closed + P_R,h + P_tail + P_band - D ] dt.

All first three groups are bounded by epsilon J_r+C_epsilon(1+L^2), selecting fractions of epsilon to combine them. The residual P_band consists solely of pure nonlinear-memory contributions of the original strong triads, outside the prior receiving masks, where every participating radius is <= C(u0,nu) M(1+L), and all radii exceed the earlier low-touch cutoff. The joint cubic renewal/occupation action remains available for these terms. No numerical field was used as a premise.

The growing intermediate high-frequency band can still have large partner volume, and (1) does not give a uniform bound when M diverges. The missing O(1+L^2) upper bound for its combined P_band-D remains open. The result excludes the arbitrarily far spectral tail itself from supplying the unbounded record contribution at hypothetical infinitely many records, but it does not exclude singularity or prove universal turnover. All earlier counterexamples and exact signed budgets remain valid.
