# Independently frozen exact analytic reference subset

This is a rigorous manufactured periodic check, not a result on unseen arbitrary full fields. Normalized periodic average over [0,2π]^3, u=(cos z,sin z,0), ν≥0, ε>0. Then ω=−u, G has only z derivative column, q=Gω=Sω=0, U=Z=A=c=m=1. Density ρ=1, r=1+ε, b=B=log(1+1/ε), C0=1−εb, Be=(1+ε)b−1. ∇ρ=∇log r=∇d=0, d=1, p=0, k=−ν, h=ν. Hess ω norm²/Z=1. Actual F_J divergence zero, gradient q zero and strain contraction zero. Thus both raw seven-coordinate Qsp/QKsp numerators in original order are exactly
(0, 2ν²/r, 0, 0, 0, 0, ν²(−4b−2/r)).
Five signed Fisher-Hessian constituents are
ν²(−4b,0,0,0,−2/r).
Total = −4ν²b, normalized for ν>0 only = −2b/Be. At Euler all seven raw entries and five viscosity-weighted constituents exactly zero. Never divide by ν=0. This verifies exact many zero coordinates and arbitrarily small nonzero raw total by ν→0, without relative error at zero; cancellation between directional and density-square exact. These are manufactured analytic tests, not blind general quadrature.

For rational ε=1/16, b=log17. Rigorous positive-term rational interval from t=8/9:
S_N=2 Σ_(j=0)^(N−1) t^(2j+1)/(2j+1),
S_N < b < S_N + 2t^(2N+1)/[(2N+1)(1−t²)].
Take N=256, exact rationals; interval arithmetic applied to relevant raw and normalized expressions. All signs of nonzero entries can be certified by rational lower/upper endpoints. Shared b dependency may be retained when simplifying total; do not sum two widened independent intervals if one can algebraically cancel first. No general interval quadrature claim for 512 unseen fields.

Synthetic cancellation stress (distinct from physical actual condition numbers):
for rational ρ_scale=10^6,10^9,10^12, let two raw components x1=(ρ_scale+1)/2, x2=−(ρ_scale−1)/2, remaining coordinates zero. Exact signed sum1, sum absolute=ρ_scale; condition ratio exactly ρ_scale. Mutation preserving sum (x1→x1+1, x2→x2−1) is rejected by coordinatewise exact intervals even though total identical. These are synthetic arithmetic tests, not claimed realizable fluid contractions. For actual unknown fields, report cancellation ratio sum_i|x_i|/|sum_i x_i| with zero-containing total interval unresolved; do not force a sign. Coordinatewise disjoint interval exclusion is the rule, not aggregate relative error; empirical floating grid envelopes in bafb45f are explicitly not formal interval certificates.
