# Record-adaptive output cutoff: closed growing-band debits

This extends proven fixed-low components of the original HANDOVER weighted budget, without introducing a dynamical cutoff hypothesis. Use definitions in README.md, Z₀>0, smooth full unforced R³ solutions. Define Λ(t)=Λ₀ (M(t)/Z₀)^(1/3) with fixed Λ₀>0. M running max is continuous/locally AC. Projection is used **instantaneously to split source terms**, never differentiated; no omitted moving spectral flux. All bounds apply before any possible singularity and do not assume Z bounded.

Z∫βr²≤8 Z^(1/3)M^(−4/3), and the previous pointwise sharp-band bounds are valid at every Λ: ||Hp≤Λ||op∞≤ ZΛ³/(9π²), ||S≤Λ||∞²≤ZΛ³/(6π²).
Thus physical dt rates for these two low-only terms are bounded by 8Λ³w/(9π²) and 8Λ³w/(6π²). Since
Λ(t)³ w = Λ₀³ Z/Z₀ · (Z/M)^(1/3) ≤ Λ₀³ Z/Z₀,
the cumulative debits are **the same constants** as fixed Λ₀:
4Λ₀³ E₀/(9π²νZ₀), 2Λ₀³ E₀/(3π²νZ₀).
This is a genuine enlargement of the controlled output frequency range as records rise. No uniform cap on the entire spectrum is inferred.

## Disjoint bookkeeping after WEIGHTED-PALINSTROPHY-CLOCK.md
Retain fixed INPUT split u_l,u_h at Λ₀ and the total proved mixed-input pressure debit. LL output has support ≤2Λ₀ and is independently bounded by fixed output estimates. For remaining HH pressure use adaptive OUTPUT projection of p_HH only, q_HH=tr((∇u_h)^2) with ||q_HH||₁≤2Z, so the exact same growing-band pressure cap applies. Its output >Λ(t) remains open. This avoids double-counting LL/LH output. For turning, fixed S_H high-only square can be split further into mid Λ₀<|k|≤Λ(t), upper >Λ(t); the mid-only square is bounded by the same adaptive low-strain estimate. Retain the signed mid–upper cross and upper square. No assertion that the earlier fixed INPUT mixed bound automatically extends to this adaptive threshold. The mask for negative alignment can be retained when taking the mid-only square upper bound, but its mid–upper mixed part is not asserted closed.

## Adaptive low palinstrophy
From LOW-PALINSTROPHY-AND-HIGH-TURN-GUARD.md active phase H>0 implies Z≥z_min=2ν⁴/(C_S⁴E₀). L≤Λ(t)≤2Λ(t)^4 Z by Plancherel, actual positive recovery coefficient gives dt rate ≤4ν²Λ(t)^4 w/Z =4ν²Λ₀⁴ Z₀^(−4/3) Z^(1/3). On the active set Z^(1/3)≤z_min^(−2/3) Z, so its debit is bounded by 2νΛ₀⁴E₀/(Z₀^(4/3) z_min^(2/3)), time independent. Use this once for the whole adaptive lower L band, rather than charging the fixed term and the same adaptive band twice.

## Scaling and exact limitations
Under NS scaling Λ₀→λΛ₀, M/Z₀ invariant, and the original weighted debit and bounds scale consistently with λ. At growing record Z=M, using only the energetic bound ∫Zdt, Λ³ can universally be taken proportional to M, not a higher power by this elementary route. Abstract divergent Z examples with finite ∫Z and power growth of the cutoff illustrate this limit of the estimate, not NS singular solutions. High output >Λ(t), mid–upper turning cross and remaining all-high weighted terms remain OPEN. No new equality is claimed to close them; no simulation or finite-catalog extrapolation. Independent analytic derivation and coefficient audit completed; no exact prior project overlap found (not a literature novelty claim).
