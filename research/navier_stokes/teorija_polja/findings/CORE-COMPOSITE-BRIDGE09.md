# CORE-COMPOSITE-BRIDGE09 — endogenous smooth spectral quantile and energy-paid flux barrier
13 Dec 2026. Analytic extension of BRIDGE08, no new DNS. R³ global regularity OPEN.

## Setup
Use physical R³ energy E=||u||²/2, A=||Λ^(1/2)u||²/2, Z=||Λu||²/2, B=||Λ^(3/2)u||²/2, E'=-2νZ; N=-Leray(u·∇u). On a smooth nonzero solution prefix assume the differentiability of these quantities (or use smooth approximations). Define dα=(1/2)|ξ||û(ξ)|²dξ, r=|ξ|, w=r²/(r²+K²), H(K,t)=∫w dα. For A>h>0 there is a unique K(t)>0 satisfying H=h, since H decreases strictly from A to 0; its derivative is ∂_{log K}H=-L, L=2∫w(1−w)dα>0. This smooth quantile avoids gaps in the sharp spectral density. On A≤h the critical norm is already small; formulas for K apply on connected intervals A>h. Define P_H=Re∫ r w conj(û)·Nhat dξ, B_H=∫r²w dα. At a fixed K, ∂t H=P_H−2νB_H. Implicit differentiation gives (log K)'=(P_H−2νB_H)/L exactly. The numerator is signed. L can be arbitrarily small for separated spectral populations; no uniform lower bound assumed.

## Two exact elementary bounds
Since r K²/(r²+K²)≤K/2, A−h=∫(1−w)dα≤K E/2. Since w≤r/(2K), h≤Z/(2K). Thus
2(A−h)/E≤K≤Z/(2h).
Consequently ∫ K dt≤[E(t0)−E(t1)]/(4νh) on an interval where A>h. This L¹ time control alone does not imply a bound on K or the weighted expenditure of BRIDGE08.
For sharp tail A_high(K)=∫_{r>K}dα≤2H=2h, since w≥1/2 there. Choose h=(dν/C_H)²/2, d=149/84 and C_H the BRIDGE08 Sobolev constant; then the high advector absorption condition holds for this quantile. BRIDGE08 yields A'+aνB≤2K^(3/2)√E Z/(√3π), a=19/84, and the same energy-paid integral with this well-defined endogenous K.

## Signed energy-normalized flux barrier
For any fixed p in [0,1], define Q_p=K E^p. Exactly
(log Q_p)' = (P_H−2νB_H)/L−2pν Z/E = F_p.
Hence on any connected interval starting at t0 with A>h, if ∫_{t0}^t F_p ds≤C uniformly for all t on that interval, then Q_p(t)≤Q_p(t0)e^C and
A(t)≤h+(K(t0)E(t0)^p/2)e^C E(t)^(1−p)≤h+(K(t0)E(t0)/2)e^C.
One sufficient stronger condition is P_H≤2νB_H+2pν(Z/E)L, which gives C=0. Another is integrability of (F_p)_+. The exact signed criterion, rather than pointwise positivity, is the useful target. If a hypothetical finite-time divergence of A occurs, it must involve unbounded positive cumulative F_p on a final A>h interval (or a sequence of prefixes with uncontrolled integrals). Standard strong continuation follows from bounded A together with ∫B finite; for p<1, the energy-paid bound below supplies the latter. For p=1, on intervals with E bounded below, the same integral is finite. Bounded A alone at a finite endpoint can alternatively invoke the established critical L∞_t L³_x continuation theorem, not a new proof.

For p<1 and Q_p≤C_Q, weighted energy cost is bounded directly:
∫ K^(3/2)√E (−dE)≤ C_Q^(3/2)∫ E^((1−3p)/2)(−dE)
≤ [2 C_Q^(3/2)/(3(1−p))] E(t0)^(3(1−p)/2).
For p=1 the analogous bound is C_Q^(3/2) log(E(t0)/E(t)), which need not be finite if E→0. No claim that either flux criterion holds for arbitrary solutions.

## Scaling obstruction to energy-only renewal accounting
Under exact NS scaling u_λ=λu(λx,λ²t), E scales λ^−1, A invariant, Z scales λ, B scales λ². With fixed h, H_λ(λK)=H(K), hence K_λ=λK and L_λ=L. The signed quantile flux and viscous terms scale λ². The weighted cost ∫K^(3/2)√E(−dE) is invariant, while ordinary energy expenditure scales λ^−1. A hypothetical sequence of scale-doubled episodes with geometric energy expenditures can have finite ordinary cost and infinite critical weighted cost; this is a scaling/accounting obstruction, not a constructed NS solution. A universal lower energy cost per scale doubling cannot be inferred from scaling and E identity. Need actual signed flux/geometric control or a proof that such episodes cannot concatenate. No double-counting of viscous terms, no additional simulations launched.
