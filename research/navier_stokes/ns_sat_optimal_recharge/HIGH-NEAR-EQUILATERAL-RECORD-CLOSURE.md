# Closed HIGH near-equilateral radial sector in the actual causal record kernel
24 Dec 2026. **Exact partial estimate on R³, ν>0, smooth rapidly decaying prefixes.** It pays new nonlinear high-rate sources of a precisely specified radial-near-equal sector through arbitrarily many records. Generic high radial-spread source remains OPEN. Same signed P′ ledger, not a substitute sufficiency hypothesis.

## 1. Cancellation before magnitude
Use parent production triple τ=(a,b,c), a+b+c=0, Λ=|a|²+|b|²+|c|². The symmetrized mode energy-transfer contributions e_a,e_b,e_c sum to zero. Differentiate this identity along the actual projected full nonlinear vector field N=P_L(u×omega). Its quartic derivative contributions n_a^E etc sum to zero too. Thus the nonlinear source nτ in pτ′+νΛ pτ can be written
    nτ=∑ (|a|²−κτ²)n_a^E
with κτ²=min(|a|²,|b|²,|c|²). The common radius cancels exactly, before bounding. Only the squared-radius spread δτ=max |a|²−min |a|² multiplies the remaining signed terms. For equal radius the source vanishes identically; for near-equal we can now pay its residual.

## 2. Bound on full projected nonlinear source at one parent rate
Write Z=||∇u||², M=max Z, L=log(M/Z0). Fourier divergence-free gives N_hat(k)=−i Π_k k_j (u_j u)_hat(k). For k≠0, by Cauchy-Schwarz in convolution:
    |N_hat(k)|²
       <= C |k|² (∫ dp/(|p|² |k−p|²))
                 ∫ |p|² |u_hat(p)|² |k−p|² |u_hat(k−p)|² dp
       = C |k| ∫ f(p) f(k−p) dp,
where f(p)=|p|²|u_hat(p)|², since the elementary homogeneous integral is finite and scales as 1/|k| in dimension 3. Therefore
    ∫ |N_hat(k)|²/|k| dk <= C Z².
Pressure is included through Π_k, with all input modes feeding N retained. No separate pressure estimate.

At a birth time r (write L_r,M_r,Z_r), consider parent-rate shell R<=sqrt(Λτ)<2R with all |a|,|b|,|c| comparable to R, and δτ<=Δ(r). Each derivative of the unweighted cubic transfer has ONE curl frequency of size O(R), ONE N_hat replacement, and TWO u_hat factors. On the enlarged annulus A_R,
    ||N_hat_A||₂ <= C R^{1/2} Z_r,
    ||u_hat_A||₂ <= C R^-1 sqrt(Z_r),
    ||u_hat_A||₁ <= C R^{1/2} sqrt(Z_r).
Last follows from annulus volume O(R³) and Cauchy. By convolution Young,
    ∫_{a+b+c=0, annulus} |N_hat(a)||u_hat(b)||u_hat(c)|
       <= ||N_hat_A||₂ ||u_hat_A||₂ ||u_hat_A||₁ <= C Z_r².
Permutations and curl on N introduce same O(R) factor. Consequently, AFTER exact parent triad energy cancellation,
    ∫_{τ in shell, comparable, δτ<=Δ(r)} |nτ(r)| dτ <= C Δ(r) R Z_r².
Triangle measure contains two free wavevectors. This bounds the already-subtracted near-equal residue, not generic quartic sources or separate physics.

## 3. Causal sum over unbounded spatial frequencies
Existing observation-time high partition uses θ(Λ/R_low(L_s)^2), R_low(L)=R_* exp(4L/9)(1+L)^(2/9). Its Duhamel kernel is K^hi_(t,Λ)(r)=∫_[r,t](1−θ) exp(−νΛ(s−r)) dμ(s), with dμ=dL/(2M²).
Use the previously proved unconditional bound
    0<=K^hi_(t,Λ)(r) <= min(1/(4 M_r²), Cν^-4/Λ).
Define near radial spread AT BIRTH by Δ(r)=Δ0(1+L_r)², Δ0>0 fixed from initial scale and ν. Choose fixed R_* so large that R_low(L)^2>=100 Δ0(1+L)² for every L>=0; possible since exp(8L/9)/(1+L)^(14/9) has positive minimum. If K^hi is nonzero then Λ>R_low(L_r)^2 (observation time s≥r has L_s≥L_r). Hence δτ<=Δ(r) forces all three parent radii comparable; the annulus hypothesis is automatic. This is a disjoint partition of the remaining HIGH newly generated source, not a second accounting of the growing low sector or initial history. Membership is determined at birth, no presumption of future sign.

For dyadic R, multiply the already-canceled source estimate by its positive kernel bound and sum:
    ∫_{high near at birth} |nτ(r)| K^hi_(t,Λτ)(r) dτ
      <= C Δ(r) Z_r² ∑_{R dyadic} R min(M_r^-2, Cν^-4 R^-2)
      <= C Δ(r) ν^-2 Z_r²/M_r
      <= C Δ(r) ν^-2 Z_r .
The geometric sum splits at R approximately ν^-2 M_r. All frequencies covered, no grid maximum. Constants independent of record count and smooth lifetime. Therefore the entire signed high-near source satisfies
    |∫_0^t ∫_{high near at birth} nτ(r) K^hi_(t,Λτ)(r) dτ dr|
      <= C Δ0 ν^-3 E0 (1+L(t))² .
Only ONE kinetic identity ∫ Z<=E0/ν is used. Division by (1+L²) yields a uniform contribution bound to C, since (1+L)²<=2(1+L²). No double counting record D or variance debit as independent energy. Fixed Δ0 independent of L would give uniform cumulative bound before normalization. Absolute magnitude is applied ONLY after the exact common radial cancellation to this specified near residual, preserving the full coupled nonlinear N.

Exact closure is for radial squared-radius spread bounded by the stated polynomial at birth, with arbitrary absolute wavenumber. This is a genuine infinite-frequency high sector, beyond exact equal-radius triples. Not all comparable radii or all high triads are near-equal. For generic δτ~Λ, the same dyadic estimate has no convergent high-rate sum using only ∫Z; the remaining widely spread high nonlinear source must exploit further actual signed dynamics. Do not silently drop it, assume geometric alignment or infer closure from finite numerical tests. Global regularity remains open.
