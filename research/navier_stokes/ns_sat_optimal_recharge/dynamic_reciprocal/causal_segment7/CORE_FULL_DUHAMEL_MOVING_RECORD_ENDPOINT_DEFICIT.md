# CORE: full Duhamel record deficit and moving high-high-high necessity

Scope: actual smooth unforced finite-energy incompressible NS on R^3 on [0,T), Fourier transform unitary, U=||u||_2², Z=||∇u||_2², A=||Lu||_2², L=-Δ, N=-P_Leray div(u⊗u). U'=-2νZ. M=max_{s≤t} Z(s), K=UA/Z² at actual records, c=Z/U. No endpoint regularity, no energy equality past T, no C4 upper, no use of J_E/A or 3/4 D3. This strengthens the necessary saturation obstruction, NOT the global closure.

## 1. Sharp endpoint lower defect, not merely PZ
For λ=|k|² and fixed cutoff R, with H={λ>R}, Z_H≥Z−RU. Cauchy Z_H²≤U_H A implies
    U_H≥(Z−RU)_+²/A.
Suppose along actual growing records b→T, Z_b→∞, K_b≤K*<∞. Then U_H(b)≥(1−R/c_b)_+² U_b/K*. Since U_b→U_*≥0 and c_b→∞, liminf U_H(b)≥U_*/K*. For K*≥1; U_*=0 is a separate case.

For any finite R the Fourier mild formula gives strong L² convergence on {λ≤R} as t↑T: the forcing satisfies |Nhat(k,t)|≤(2π)^(-3/2)|k|U0 by Cauchy; hence projected forcing in L² is uniformly bounded there by const R^(5/4)U0. Heat semigroup on this bounded-frequency region is Lipschitz in time with generator norm≤νR. The consistent projected limits plus uniform total energy define weak L² endpoint u_T. Consequently
    ||u_T||² ≤ U_*(1−1/K*) 
and defect d=U_*−||u_T||²≥U_*/K*. This is stronger than the 1/(4K*) Paley-Zygmund bound. If K* tends to 1, the endpoint is zero even if U_*>0. If U_*=0, total strong convergence to zero is automatic, but finite energy clock alone does not rule out extinction here.

For fixed R, P_H=<N,1_H u>, H_R=||1_H u||²:
    H_R'=2P_H−2νZ_H.
For each fixed R the signed improper integral of P_H exists by this identity, since H_R(T−)=U_*−||1_{λ≤R}u_T||², and Z integrable. For φ∈C¹[0,T], integration by parts gives
    lim_{R→∞} ∫₀ᵀ φ P_H dt = d φ(T)/2.
Indeed H_R(t)→0 at each fixed t<T, dominated by U0, initial tail→0, and ∫ Z_H→0 by dominated convergence. Thus actual signed nonlinear flux to arbitrarily high modes must contain a terminal ATOM (in the time distribution sense), magnitude ≥U_*/(2K*) on this bounded-K subsequence. No bound of absolute flux or measure total variation is asserted. For a smooth multiplier high-pass with values [0,1], zero below sqrt R and one above 2 sqrt R, the same statement holds; bounded annuli also converge strongly at endpoint. Fixed low input triads cannot carry this atom: split u=l+h with |k|≤Λ fixed. For the term low advector and two high velocity factors, antisymmetry pairs k↔q and replaces the multiplier m_R(k) by m_R(k)−m_R(q); shift bounded by |p|/sqrt R, and derivative frequency |q|≤2sqrt R+Λ whenever difference nonzero. Its magnitude is ≤C∫|p| |lhat(p)| dp · ||u_{|k|>sqrt R−Λ}||². A term with low differentiated velocity endpoint is bounded by ||∇l||∞ ||u_{|k|>sqrt R−Λ}||², by Fourier convolution and Cauchy (low receiver contributes zero at high mask). Two low inputs cannot reach shell once sqrt R>2Λ. Fixed low bounds depend on Λ,U0 only. Dominated convergence on physical times eliminates these terms, so terminal atom, if any, requires arbitrarily high minimum input frequency. This uses a smooth multiplier only for the cancellation; no change of terminal defect or dissipative charge.

## 2. Actual moving heat-window necessity, also when U_b→0
Fix θ∈(0,1), at the records above define R_b=θ c_b (λ cutoff), a_b=b−τ_b, 
    ℓ_b=log(2 sqrt(K*U0/U_b)/(1−θ)),
    τ_b=ℓ_b/(ν R_b).
As b→T>0, τ_b→0: U_b log(const/U_b) is bounded and Z_b→∞. For late b, a_b≥0. Cauchy from section 1 gives high output amplitude
    ||1_{λ>R_b}u(b)||≥(1−θ)√U_b/√K*.
The old heat term has norm ≤ exp(−νR_bτ_b)√U0 = (1−θ)√U_b/(2√K*). Full exact projected mild equation therefore requires
    ∫_{a_b}^b e^{−νR_b (b-s)} ||1_{λ>R_b} N(s)|| ds 
        ≥ (1−θ)√U_b/(2√K*).
Cauchy in time, kernel square integral ≤1/(2νR_b), implies
    ∫_{a_b}^b ||1_{λ>R_b}N||² ≥ νθ(1−θ)² Z_b/(2K*).
Since M(s)≤Z_b, weighted total source action in this window at least νθ(1−θ)²/(2K*Z_b). Positive physical absolute cost, but geometric records allow summable lower bounds; no contradiction with existing finite weighted source action. No energy lower floor required.

## 3. Remove genuinely low inputs from the moving heat window
Choose fixed reference units and 0<α<1/3, Λ_b=c_b^α as a wavenumber (or Λ_b=Λ0(c_b/Λ0²)^α). Let l=proj_{|k|≤Λ_b}u, h=u−l. On [a_b,b], record property and energy equality imply
    U(s)≤U(a_b)≤U_b+2νZ_bτ_b=U_b(1+2ℓ_b/θ).
Split u⊗u=h⊗h + l⊗u + h⊗l. Bernstein from Fourier Cauchy yields ||l||∞≤C Λ_b^(3/2) sqrt(U0); low-input stress norm ≤2C Λ_b^(3/2) sqrt(U0 U(a_b)). The exact Leray/gradient heat norm is ≤(2eνr)^(-1/2), including all output frequencies; high-pass can only decrease this. The combined low-input Duhamel contribution at final time divided by sqrt(U_b) is bounded by
    C_(ν,U0,θ) Λ_b^(3/2) c_b^(-1/2) sqrt(ℓ_b (1+ℓ_b)).
Here ℓ_b=O(1+log c_b) since U_b=Z_b/c_b and late Z_b≥Z0>0. Thus this ratio →0 even if U_b→0. It follows actual high-high input, output λ>R_b, must alone have Duhamel norm ≥(1−θ)√U_b/(4√K*) on late record windows. Both inputs |k|>Λ_b→∞; output |k|>sqrt(θ c_b)→∞. If N_hh=−P div(h⊗h), then
    ∫window ||1_{λ>R_b}N_hh||² ≥ νθ(1−θ)² Z_b/(8K*).
This is a necessary full modal nonlinear condition. N_hh alone cannot be charged to the already controlled total |N|²: signed cancellation with other inputs is possible. Only section 2 total N bound directly belongs to previous action clock. Even the total-N lower bounds sum at geometric records as 1/Z_b; summability is compatible with the clocks. No d→0 proof.

## 4. Low-frequency anisotropic memory excludes zero endpoint for some data
Additional assumption here ONLY: real initial data in L¹ with finite first moment (e.g. Schwartz). Divergence-free and Fourier continuity force uhat0(0)=0; Taylor gives uhat0(rn)/r→ i Bn, B real skew, by k·uhat0(k)=0. For finite T the time-integrated symmetric stress
    C=(2π)^(-3/2)∫₀ᵀ∫ u(x,s)⊗u(x,s) dx ds
is finite, positive semidefinite. Exact mild formula and dominated convergence (energy bound, u⊗u L¹ at each time) give a continuous representative away from k=0 and directional low-frequency endpoint jet
    uhat_T(rn)/r → i[Bn−(I−nnᵀ)Cn].
Dominated convergence also works in angular L². No derivative of the full stress nor spatial moment of u(t) at late time assumed. If u_T=0, this jet must vanish. Exact sphere identities
    ∫|Bn−P_n Cn|² dn = (4π/3)||B||_F² + (4π/5)||C−(tr C/3)I||_F²
follow from ∫ n_i n_j=(4π/3)δij and fourth moment (4π/15)(δijδkl+δikδjl+δilδjk); cross contraction zero by skew/symmetric. Hence zero endpoint requires BOTH B=0 and C isotropic. Nonzero B ensures nonzero weak endpoint and U_*>0 for such data, yet does not rule out a positive fractional defect. B is a genuine low-frequency signed invariant contribution while anisotropic memory survives full Poisson projection. General datum need not have moments, B may vanish, and integrated stress can be isotropic. No universal endpoint strong continuity claim.

## 5. Remaining target
A bounded-K blowup-like trajectory with U_*>0 would require a genuine terminal nonlinear energy flux atom, necessarily produced by triads whose minimum frequency escapes; even U_b→0 requires the moving high-high-high heat-window feed and, in the moment class, the stringent zero-endpoint jet conditions. No known estimate in this ledger rules out either mechanism. Finite energy is not endpoint strong L² compactness. The earlier exact continuously dilated fixed-L profile is only a kinematic assignment, and its real triad outputs violate the assigned dynamics; it is not a counterexample to the actual NS implication. To finish one needs actual full nonlinear control of terminal flux or stronger signed record deficit; these are unresolved, not presented as replacement proved lemmas. All protected j and 3/4 D3 untouched.
