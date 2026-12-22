# DRNAS NS STRUCTURAL PROOF01

**Status: exact necessary constraints and finite source-checked proofs; full continuum closure UNKNOWN.** No new DNS, and no edits to solver, CAPTURE, B-decomposition, HANDOVER29, or user-facing proof memory. This work asks what certified budget would rule out divergent record concentration, rather than encoding an unproved bound as a premise.

## Exact outer constraints from full unforced NS

Use E=||u||²/2, Z=||ω||²/2, P=∫ω·Sω, D=||∇ω||². On smooth finite-energy intervals E'=-2νZ and Z'=P−νD. Thus dτ=Zdt, τ≤E₀/(2ν), F=(P−νD)/Z², and Fτ=(P′−νD′)/Z³−2F². The normalization term is not viscosity. Preserve the signed B-decomposition, gradient-stock recovery and pressure in P′−νD′; an instantaneous sign, or a Galerkin observation, is not a universal bound.

Let M be the running Z record, Z₀>0, and Iᵢ disjoint consecutive first-passage intervals Z=2^i Z₀→2^(i+1) Z₀. Restrict to advancing records, where Z=M and the record log derivative equals F₊ a.e. Thus ∫record∩Iᵢ F₊ dτ=ln2, and Cauchy with dᵢ=∫Iᵢdτ and jᵢ=∫Iᵢ F₊²(Z/M)^(4/3)dτ yields dᵢjᵢ≥(ln2)²>4/9. Dropping off-record terms in this argument is justified by nonnegativity, not by assuming forward decay. ln2>2/3 follows from the positive power series for 2 atanh(1/3).

If an independently certified group G has ∑jᵢ≤b_G, let λ_G≥0 and cᵢ=∑_{G∋i}λ_G. Verify aᵢ≥0 and aᵢ²≤cᵢ exactly in rationals. A necessary weighted dual inequality is

    ((2/3)∑ aᵢ)² ≤ (E₀/(2ν)) ∑ λ_G b_G.

This follows from (2/3)aᵢ≤√(dᵢ cᵢ jᵢ) and a second Cauchy across intervals. Spatial weighting, rounding, numeric optimization and bin encoding cannot invent a b_G. Overlap of G is allowed only with the explicit λ-weighted count; telescope neither arbitrary gaps nor recycled allocations. A hypothetical lower/upper finite contradiction is **conditional on the independent source of every cap**.

## Physical signed source that would pay this debt

Reuse GEOMETRIC25/HANDOVER29's stock K=(W₃/2)^(1/3)/M^(4/3), W_j=∫|ω|²α₊^j. Its physical W₃′=-W₄+3I−νD_f and signed source R=K(3I−νD_f)/(3ZW₃) remain distinct from Galerkin projection effects. The normalized quartic term pays F₊²(Z/M)^(4/3)/12. Clipping (K−δ)₊ justifies a uniform-in-δ signed-prefix condition. An upper prefix bound B_N on the clipped signed source through the Nth record gives ∑_{i<N}jᵢ≤12(K(0)+B_N). It is sufficient already to prove B_N=O(N²log(N+1)) with constants depending on full initial datum: apply Cauchy on each disjoint dyadic group of N records, use the monotone cost prefix to bound its denominator, and get group clock ≥c/(1+log₂N). This diverges over dyadic groups, contradicting finite τ. For a replacement slowly varying weight L the same sufficiency follows when ∑1/L(2^k)=∞. No such arbitrary-initial-data B_N has been proved. A Galerkin observer adds its actual signed defect rather than silently dropping it.

## True checks and falsification controls

- **Native weighted proof.** The deliberately weaker two-clock-copy outer encoding has two artificial copies of the entire clock cap, capacity 9 each in units of 1/9. The illustrative additional assumptions are d total≤1 and every jᵢ≤1, hence each record costs ≥4 units; every hypothetical continuous solution maps to the first copy. For five records even this relaxed encoding is UNSAT: existing DRNAS CORE reconstructs an exact weighted capacity certificate 5>2+2, and the existing independent CNF checker accepts it. Four records admit six selector partitions in the weaker relaxation. They do not prove physical consistency or existence. This test is intentionally over-relaxed rather than introducing a discretization that could reject a true flow.
- **Scalar countermodel.** ν=1, Z(τ)=(1−τ/2)^−1, E(τ)=5−2τ on 0≤τ<2, t=1−(1−τ/2)², H=Z³/2, D=Z³, P=3Z³/2, F=Z/2 and A=(P′−D′)/Z³=3Z²/4. It has E≥1, the exact scalar balances, D≥2Z²/E, the cubic scaling of the standard stretching inequality, infinitely many dyadic records and dᵢ=2^(−i), jᵢ=2^(i−1), dᵢjᵢ=1/2. It models these scalar constraints only, not a velocity field. It invalidates any inference of global regularity from these necessary scalar constraints alone; it does not refute Navier–Stokes regularity or the missing signed cap.
- **Orchestra.** GENESIS reconstructs and verifies the exact signed normalized derivative identity from input relations. NEMESIS/NHC refutes an over-tightened scalar product lower threshold 5/9 at 1/2, not the exact ln²2 lower bound. Native CORE and DRNAS NS-SAT separately check concrete finite catalogues: SAT for an admissible abstract class, UNSAT for requiring an entry to satisfy and violate the same Cauchy gate. Existing CAPTURE/B-decomposition selftests check event, tail, signed budget and zero-crossing behavior on test records, not dynamics of an arbitrary flow.

Archive `local-receipt/` contains the exact local execution records. CI uses the existing CORE compilation and independent verification; no DNS enters this workflow. The next target is a physically derived per-datum bound on the clipped near signed residual across recharge, not a larger finite encoding.
