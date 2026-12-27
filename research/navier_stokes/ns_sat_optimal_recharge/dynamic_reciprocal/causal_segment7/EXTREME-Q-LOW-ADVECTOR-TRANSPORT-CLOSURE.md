# Complementary extreme-pressure transport: low-advecting sector paid from the same signed pressure term
24 December 2026. **A partial exact bound on smooth unforced finite-energy R³ prefixes.** Companion TRANSPORT-INDUCED-VISCOUS-FEEDBACK. All actual pressure/transport cross terms remain; no new dissipation is manufactured.

The selected moderate q commutator was bounded in the preceding result on the short-response time set. Write the complementary actual scalar q_e=(1−χ)q, with 0≤χ≤1. For a divergence-free Fourier low-pass u_l=Q_r u (smooth cutoff supported |k|≤2r) and u_h=u−u_l we have exactly
```
[u·∇,ℒ]q_e=[u_l·∇,ℒ]q_e+[u_h·∇,ℒ]q_e.
```
This is a partition of the remaining source (no modification of the trajectory). Each piece uses the full pressure Hessian multiplier. The earlier selected q_c contribution is not counted here. No claim is made that the K-only internal transport cancellation holds within a single submask; it holds after summing all actual pieces. All signs are retained before bounding.

Fourier Cauchy–Schwarz on the actual velocity and ∇u gives two independent bounds for the same low advector:
```
||u_l||∞²≤C min(E₀ r³,Z r).
```
For the latter, ∫_|k|≤2r |û|≤(∫_|k|≤2r |k|^(−2))^(1/2)|| |k| û ||₂. No assumed angular alignment. The projection commutator divergence identity and strong L² pressure multiplier imply
```
|⟨V,[u_l·∇,ℒ]q_e⟩|
 ≤ C G_B^(1/2) ||u_l||∞ ||q_e||₂
 ≤ ε ν G_B + C_ε ν^−1 min(E₀ r³,Zr) ||q_e||₂².
```
For actual observation time t use the same w_t,W_t from the original record ledger. At w_t>0 choose
```
r_E=(c_ε ν w_t/(E₀ W_t))^(1/3),
r_Z=c_ε ν w_t/(Z W_t),
r=max(r_E,r_Z).
```
The constants c_ε are chosen small enough that the second term with the existing factor 2 satisfies
```
2 W_t |⟨V,[u_l·∇,ℒ]q_e⟩|
 ≤ 2ε ν W_t G_B + (1/4) w_t ||q||₂².
```
Indeed the minimum is bounded by the chosen r_E branch when r=r_E and by r_Z branch otherwise; ||q_e||₂≤||q||₂. The case w_t=0 gives no causal exposure; Z=0 is the trivial zero-gradient field. No lower bound on E is used. This works at ANY actual time, and can be restricted to the remaining short-response subset where q_e was previously unbounded. It controls arbitrary extreme pressure scalar amplitudes with sufficiently low advecting velocity. Shorter causal age permits a larger controlled advector band. The full advector frequency boundary is moved algebraically in the exact source splitting; no state reset or invented transfer is involved.

**Explicit single allocation.** In ZERO-LOW-HIGH-CAUSAL-SECTOR the retained original signed record term in A_t is −∫w_t||q||₂²; subsequent Gram, short-response and commutator closures kept it unchanged in that partial ledger. Use only a quarter of that existing term for the newly selected low-advector q_e forcing, leaving −(at least 3/4)∫w_t||q||₂² in the ledger. This is not a new physical dissipation or duplicated pressure variance loss. Also use at most another 1/16 of the original weighted joint gradient, choosing 2ε≤1/16: from the previous ≥5/16 unallocated reserve this leaves ≥1/4. The pressure term and heat fractions are simultaneously recorded. The selected contribution is therefore absorbed without a new positive cost, in addition to the previously closed O(1+L²) moderate-q component. Keep the remaining signed high-advector commutator of q_e and all joint pressure–strain cross interactions; do not use the same quarter again.

No bound for that genuinely high-velocity/high-pressure transport birth, remaining extreme nonlinear generation or mixed viscosity, and hence no universal upper bound for J_r, has been established. This is a true enlargement of the already bounded set in the same original signed record inequality, not a purported proof of the open global regularity claim.
