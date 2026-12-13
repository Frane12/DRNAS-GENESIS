# BRIDGE-DONOR-LOWSTRAIN05-REFINEMENT — retain positive-part viscosity and split quantile stock
13.12.2026. Independent derivation converged with the parallel BRIDGE-DONOR-LOWSTRAIN05 (blob 212481adf1fe773707305670be5ed5503e055363). This supplement extends that result; does not introduce a competing duplicate theorem. Smooth unforced incompressible R³ prefixes and the inherited integrability and small-tail hypotheses of MOVING-RENEWAL03. R³ OPEN. No bibliographic novelty claim.

## 1. Quantile control and exact smallness factor
H=∫w dα, w=r²/(r²+k²), dα=r|û|²dξ/2. Let H_l be the part on r<k/8 and H_z=H−H_l. For v=P_{r<k/8}u, Fourier Cauchy with the H weight gives L_v²≤(2π)^(-3)2H_l ∫_{r<k/8}(r²+k²)/r dξ. The radial integral is πk⁴(129/4096), so L_v≤sqrt(129)/(128π) k² sqrt(H_l), as independently obtained in LOWSTRAIN05. Use physical R³ norms; do not copy this continuum constant to normalized periodic grids.
Let a0=18990617/5898240, c_*=(19sqrt(2)/3)S_{1/2}³+512/(3π) as MOVING-RENEWAL03, with valid Sobolev constants. Assume H≤h and c_*sqrt(65h)≤a0ν. For H>0 define σ=c_*sqrt(65H)/(a0ν)≤1, t=H_z/H∈[0,1], b=B_H/(k²H). By Cauchy and the parent's low/high estimate, C_z≤65 H_z and B_z≤B_H+k²H_z. The low contribution obeys
17 L_v C_z ≤1105 L_v H_z ≤ (a0ν/14) σ k²H t sqrt(1−t),
because 1105sqrt(129)/(128π c_*sqrt(65)) ≤3315sqrt(129)/(65536sqrt(65))<1/14, verified by squaring positive sides.
The high contribution obeys c_*sqrt(C_z)B_z≤a0νσ sqrt(t)(B_H+k²H_z).
Crucially keep the exact positive part of the inherited viscous bound ℳD≥2a0ν[B_H−4k²H]_+, rather than replacing it by a potentially negative linear lower bound. Thus
R/(a0νk²H) ≤ f(b) := σ sqrt(t)(b+t)+(σ/14)t sqrt(1−t)−2[b−4]_+,
R=ℳI−ℳd. The H=0 case is zero. This is a sufficient upper bound, not a closed nonlinear PDE model. No new viscous reserve has been added.

## 2. Positive renewal and optional retained viscous reserve
For any 0≤ρ≤2−σ sqrt(t), the piecewise-linear function f(b)+ρb is nondecreasing on [0,4], nonincreasing on [4,∞), so its supremum is at b=4:
R+ρ a0ν B_H ≤ a0νk²H [σ sqrt(t)(4+t)+(σ/14)t sqrt(1−t)+4ρ].
Define f0(t)=sqrt(t)(4+t)+t sqrt(1−t)/14.
Since sqrt(t)≤(1+t)/2 and t≤1, letting y=sqrt(1−t) yields f0(t)≤5−(5/2)y²+y/14≤5+1/1960 by completing the square. In particular
R_+ ≤ a0ν σ k²H(5+1/1960).
A slightly weaker estimate without the H_l/H_z split is R_+≤a0νσ(71/14) k²H, from f(b)≤σ(b+15/14)−2[b−4]_+.
Using kH≤Z/2 and −dE=2νZ dt on any AC moving cut with H≤h gives
∫ R_+/k dt ≤ (a0/4)∫ σ f0(t)(−dE) ≤ (20680781913/5138022400) ΔE.
The final coefficient ≈4.025047051760615 replaces the coarser LOWSTRAIN05 positive-renewal coefficient 2411808359/330301440≈7.3018402795943, a 44.8763% reduction. This comparison is for uniform coefficients in the positive-part bound; the earlier mobility-sensitive bound can be tighter state by state, so take the minimum of valid pointwise bounds. No claim about actual reduction of renewal. The bound is still weighted by 1/k.
On a nondecreasing AC moving cut, the same exact stock identity A'=R−P−k' A_k gives
∫(P+ρ a0ν B_H)/k dt ≤ A(s)/k(s)−A(t_end)/k(t_end)+(a0/4)∫[σ f0(t)+4ρ](−dE).
Here t in f0 is the spectral fraction H_z/H, not time; ρ may vary measurably subject to the above range. No derivative of ρ arises because it weights the retained viscous term, not stock. Both moving-boundary terms are nonpositive. This is signed power, not total positive power; do not add the two reserves. At ρ=0 it provides a signed alternative; at positive ρ it trades expenditure for retained damping. For fixed σ=1 the earlier uniform full-damping bound remains valid. No bound on unweighted ∫R_+ or general regularity follows. Remaining J_a+J_c not controlled by this ledger.

## 3. Executed independent regression
Local Python Fraction script, seed4505, 4000 synthetic scalar fixtures and 28000 exact assertions in loops plus rational coefficient checks, all PASS. The second 2000 fixtures use a rational unit-circle parametrization for sqrt(t),sqrt(1−t); check the piecewise-linear envelope for three values of ρ and the common square-completion upper bound. These are not Navier–Stokes trajectories, DNS, a new Sobolev proof or a continuum certificate. Code SHA256 3c2bc733931d4a86fe5711955abe0ea8ecf66a17760d930c86fd6912af2c721f; local output SHA256 95f930901ee771425fa8a76e73164d3c2dfcb868421bf3066d013a2d5e65591a. See accompanying verifier. 
HEAD at initial read 6d1c2e39fd2f423f9cb7c50bf0b6759338b4c013; before integration 93ddbe99512f49ca25201bffa5f0f991c1f10711 (parallel LOWSTRAIN05). Source MOVING-RENEWAL03 blob 662325a43265911037229017434abcf46c595318; OCCUPATION04 5af79a9d234d4f22fb43a7957b7d138cc92676d9. LOCAL-DONOR02 last checked 5/6 SUCCESS, 256³ still in progress (job 151239850411). No new DNS/native dispatch or change of schedules, proof ledger or PDF. Next: use actual split moments and compare against archived trajectories with correct domain constants; seek a bound on unweighted critical transfer and on the remaining resolved work. R³ OPEN.
