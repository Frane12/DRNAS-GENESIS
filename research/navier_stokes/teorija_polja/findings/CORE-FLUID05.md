# CORE-FLUID05 — konačni vremenski most (uvjetni kriterij)

11.12.2026. Research-only adapter for CORE-FLUID01/03/04. CORE-FLUID04 screenshot was supplied by the user; its source certificate was not located or independently replayed. No new DNS or native Core run; no proof-ledger admission.

## Analitički kriterij

For the unforced incompressible NS equation on R³, use Fourier transform hat f=(2π)^(-3) integral exp(-ix·ξ) f(x) dx. Define X=integral |hat u|/|ξ|, U=||u||_2, G=||grad u||_2, E=U²/2. For a,b>0, weighted Cauchy–Schwarz and Plancherel give

X² ≤ (a U²+b G²)/(4π sqrt(ab)),

since integral dξ/(|ξ|²(a+b|ξ|²))=2π²/sqrt(ab). Minimize a/b (or take a limit for zero norms) to obtain X²≤UG/(2π). This convention has product convolution without an extra constant; check compatibility when importing any external certificate.

Assume a sufficiently regular finite-energy solution on [0,T], positive viscosity ν, and energy identity E'=-νG². If X(t)≥ν throughout the interval, then U G≥2πν², hence E G²≥2π²ν⁴ and (E²)'≤-4π²ν⁵. Thus T>E(0)²/(4π²ν⁵) contradicts nonnegative energy. There must be a time with X<ν; apply Lei–Lin global mild well-posedness and uniqueness/regularity continuation in the matching solution class (https://arxiv.org/abs/1203.2699). This is an elementary conditional sufficient criterion, not a claim of novelty or proof that the required smooth interval always exists.

Direct exit: at a certified endpoint, if a rigorously bounded reference X(p) plus the carried error X(u-p) is strictly below ν, use the same theorem immediately. Reference jumps must be charged before testing; never reset to a DNS point.

Energy exit: with certified E upper at the start of a contiguous certified smooth interval, use the exact sufficient bound E_upper²/(4 p_lower² ν⁵), where p_lower=333/106<π (Machin identity and alternating series establish the strict lower bound). Can restart the energy clock with a proven lower energy upper bound at a later certified time, but the solution/error chain must remain connected to the original datum.

## Handoff contract

- Require R³, zero forcing, consistent Fourier convention, exact ν, initial-data provenance, and rigorously certified continuity/regularity of the preceding full PDE chain.
- Endpoint reference norm must be a genuine χ^-1 upper bound; carry the full error, including reference transitions.
- Try direct exit at every certified endpoint, then energy exit. If neither passes, refine Picard/reference or continue the chain. Failure of an exit test is insufficient evidence, not singularity.
- This module accepts rational scalar bounds and does not authenticate these premises or prove the PDE residual inequality. Its two flags are explicitly conditional.
- For universal global regularity, the unresolved obligation is obtaining one of these exits for every admissible datum without assuming the necessary regularity or allowing finite-time accumulation of unsuccessful steps.

## Reproduction

Run python3 research/navier_stokes/teorija_polja/evidence/CORE-FLUID05/finite_bridge.py. Standalone local self-test passed 12 exact scalar checks: strict boundaries, scaling, invalid inputs, and π lower bound. E=0.01 and ν=0.08 are illustrative, not CORE-FLUID04 source parameters. Sufficient rational time upper ≈0.77306024.

No change to production runtime, existing workflows, schedules, or main. Independent PDE review and authenticated source integration required before use as a proof channel.
