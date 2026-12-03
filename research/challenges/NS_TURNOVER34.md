# NS TURNOVER34 — normalized spectral variance and extended turnover test

Research-only follow-up to merged RAMP-FLUX32 (#175, main merge
5d628b9d77ac01e7abc02f5072fef1092d5c6bf6) and stacked RAMP-FLUX33
(#176, exact head 07b6f758b27155711868c4ac06f997db74d4677e).
Do not merge before the parent and exact-head dedicated/common CI pass.
No production registry, NHC, NEMESIS, memory or schedule change.

## Analytic identity and sufficient decay condition

For smooth unforced divergence-free finite-energy R3 solutions
(or periodic smooth solutions, with consistent volume normalization),
E=||u||_2^2/2, Z=||omega||_2^2/2, D=||grad omega||_2^2,
P=int omega dot S omega. E'=-2nu Z, Z'=P-nu D.
At E>0 define q=Z/E. The probability measure with density
|uhat(k)|^2/(2E) in the unitary Fourier convention (or the corresponding
modal weights) has mean q of x=|k|^2 and variance

    V=D/(2E)-q^2 >= 0.

Then

    q' = P/E - 2nu V,
    Z' = E(q' - 2nu q^2).

Thus P/E <= 2nu V implies q'<=0 and strictly negative Z' for q>0.
The exact turnover threshold is instead P=nu D, and at that point
q'=2nu q^2: the mean squared frequency may still grow while total
enstrophy begins declining. In particular P/E between 2nu V
and 2nu(V+q^2) produces decreasing Z but increasing q.
This distinction prevents interpreting all enstrophy decay as
a transfer to lower frequencies. The variance term is only a
sufficient comparison, not a universal bound on production.
If integral (P/E-2nu V)_+ dt is uniformly bounded up to a putative
finite maximal endpoint (while E>0), then q and hence Z<=E(0)q
are bounded and standard H1 continuation applies. The premise is not
established for arbitrary data; the E=0 solution is trivial.
This is a rearrangement of the energy/enstrophy identities, not a
claim of originality or a solution of the millennium problem.
No finite sample supplies a uniform continuum bound.

## Exact controls and numerical experiment

Forty exact rational finite spectral moment fixtures: four nonnegative
modal energy distributions, two viscosities, five production scenarios.
Synthetic P values are not asserted to arise from a velocity field.
Replay variance by pairwise weighted differences and derivatives by
independent quotient-rule formulas. Six tamper controls and five native
CORE finite decisions, independently verified. These are algebraic checks.

Reuse unchanged source-pinned FLUX33 numerical kernel at 96^3 and
128^3 to t=8; the parent uses t=6 and does not save restart states,
so these two extended runs necessarily replay the earlier prefix.
No replacement or cancellation of the parent CI. For each run
archive the sampled production, dissipative loss, q and V, exact-sign
classification of the computed floating values, first sampled crossing,
post-peak decline and flux increments. Compare the grids, check moment
identity numerically and maintain a separate quality gate for high
spectral tails. The parent records D as nu times the analytic D.
All numerical results remain periodic finite-dimensional proxies.
A qualified numerical crossing still does not certify continuum
regularity. An unresolved grid, missed crossing, or resource limit
remains UNKNOWN. No CDCL fallback or proof promotion.
