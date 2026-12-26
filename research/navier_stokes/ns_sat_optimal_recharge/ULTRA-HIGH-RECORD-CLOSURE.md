# Ultra-high parent triads — finite action from actual viscous tail smoothing
24 Dec 2026. **Exact partial sector estimate, R³ smooth rapidly decaying prefixes, ν>0.** No assumed uniform high Sobolev norm, analytic radius or future enstrophy bound. This pays arbitrarily high parent rates above a specified record-dependent threshold, not the generic active band. Same signed high newly generated source as the preceding two subclosures.

## 1. Conditional-on-current-record but explicit tail damping law
Use M(t)=max Z, B(t)=B0+ν^-2 M(t), with B0>0 fixed frequency scale. Both nondecreasing on the actual smooth prefix. A physical frequency threshold can be defined using M(t) itself without assuming M(t) stays finite at a potential endpoint.
For dyadic annulus R<=|k|<2R, write U_R(t)=||u_hat_R||₂, Z_tail(R,t)=∫_{|k|>=R}|k|² |u_hat|². The already proved full nonlinear Fourier inequality
    |N_hat(k)|² ≤ C |k| (f*f)(k),  f(k)=|k|²|u_hat(k)|²
has a useful strengthened annular version:
    ||N_R(t)||₂² <= C R Z(t) Z_tail(R/2,t).
Indeed for |k|>=R every convolution pair k=p+(k-p) contains at least one input of radius >=R/2; integrate the restricted f*f. The pressure projection is present in N; no independent nonlinear inputs or artificial removal of high modes.
The exact forward mild equation projected to annulus R gives
    U_R(t) <= exp(−νR² t) U_R(0)
                 +∫_0^t exp(−νR²(t-s)) ||N_R(s)||₂ ds.
For any fixed integer n>=0 prove inductively the uniform-in-prefix estimate
    Z_tail(R,t) <= C_n M(t) [B(t)/R]^n     for ALL R>0.
n=0 is the definition of M. For R<B(t) the RHS is harmless (take C_n>=1). Suppose valid at n. Since M(s)<=M(t), B(s)<=B(t),
    ||N_R(s)||₂ <= C_n R^{1/2} M(t)[B(t)/R]^{n/2}
on s<=t, hence
    U_R(t) <= U_R(0)+C_n ν^-1 M(t) R^-3/2 [B(t)/R]^{n/2}.
Square, multiply by (2R)², and use ν^-2 M(t)<=B(t). The nonlinear term is <=C_n M(t)[B(t)/R]^{n+1}. The initial term is controlled with the FIXED (n+1)-order spectral tail moment of smooth rapidly decaying u0; M(t)>=Z0>0, B(t)>=B0, so its constant is independent of future record levels. Sum geometric annuli for all frequencies >=R to get n+1. This is forward diffusion smoothing from the full coupled N, not a bound on M; each C_n may depend on ν, u0 and n, never on future records or resolution. For arbitrary dyadic R use the usual fixed-enlargement constants in the annular norms. No use of eventual regularity or analytic continuation.

## 2. Extremely high generic parent source is cumulatively finite
For a parent triad τ with R<=sqrt(Λτ)<2R, at least two legs have magnitude comparable to R, by the triangle constraint. No near-equilateral or low-leg assumption needed. For any term in the quartic nonlinear derivative nτ of P, the production symbol is at most C R³ (two receiving derivatives and one curl). Replacing a velocity leg with the actual N may be on a high or remaining leg.
At birth time r use M=M(r), B=B(r), Z=Z(r). From section 1 a high velocity annulus has
    U_R <= C_n sqrt(M) R^-1 (B/R)^{n/2}.
For all modes within C R,
    ||u_hat_{<=CR}||₁ <= C R^{1/2} sqrt(Z)
by Cauchy with |k|^-2 integrable on the ball, and
    ||N_hat_{<=CR}||₁ <= C R² Z
by Cauchy from the full N dot H^-1/2 estimate (∫_{|k|<=CR}|k| dk=O(R^4)).
If replacement is a high leg, use one N_high L²<=C R^{1/2}Z, remaining high u L² with the improved tail, and remaining u L¹ above. Young gives
    ∫_{parent shell}|nτ(r)| <= C_n R³ Z^{3/2} sqrt(M)(B/R)^{n/2}
                            <= C_n R³ Z M (B/R)^{n/2}.
If replacement is the remaining leg, use N_{<=CR} L¹ and BOTH high u L² tail bounds:
    ∫_{parent shell}|nτ(r)| <= C_n R³ Z M (B/R)^n .
These are magnitude estimates of the already combined nonlinear P-triad derivative, not separate arbitrary pressure/strain/viscosity assumptions. Above B both are bounded by the first displayed R³ Z M (B/R)^{n/2}. For arbitrary shell ordering split finitely into which two legs are high; this accounts all terms.

The existing actual record kernel K^hi_(t,Λ)(r)<=Cν^-4/Λ<=Cν^-4/R². For any fixed ε>0 choose the ultra-high parent threshold at birth
    R_ultra(r)=B(r)(1+M(r)/Z0)^ε .
Take the integer n so ε(n/2−1)>=2 (n>2). Sum dyadic R comparable to or larger than R_ultra:
    ∫_{ultra-high parent rates at birth} |nτ(r)| K^hi_(t,Λτ)(r) dτ
      <= C_n ν^-4 Z M ∑_{R>=c R_ultra} R (B/R)^{n/2}
      <= C_n ν^-4 Z M B (1+M/Z0)^[-ε(n/2−1)]
      <= C(u0,ν,n,ε) Z.
The last step uses B=B0+ν^-2 M and fixed Z0>0, not any uniform bound on M. The time integral is then <=C(u0,ν,n,ε) E0/ν via the actual energy identity. This is UNIFORM action, stronger than O(L²), for the ultra-high part of the high newly generated source. It holds for arbitrary parent-rate spread, using forward viscous smoothing as the mechanism. No new dissipation bill; partition after low-rate, initial-history, near-equilateral and high-high-low sectors already paid, or restrict to their complement with the same upper estimate. Time-dependent ultra-high membership is at birth only; no PDE modes filtered.

## 3. Remaining active band, no universal claim
This proof closes all sufficiently ultra-high parent rates above roughly M^(1+ε) for fixed ε>0; it does NOT cover the entire nonlinear active band from the earlier growing low cutoff (about M^(4/9) times a log factor) through M^(1+ε). Constants worsen as ε→0; no endpoint estimate at ε=0 by taking a limit. The bounded near-radius and small-leg sectors inside that band have already been paid. The unresolved all-high broad-radial active band remains. This is a real diffusion tail bound dependent on current record, not a uniform H^s bound or a proof of global regularity.
