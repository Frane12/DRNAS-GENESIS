# Exact cumulative cost of maintaining moment-rate compatibility

26 Dec 2026. **DOKAZANO** on actual smooth R³ NS prefixes. We do not assume rigid shapes, monotonicity of D, or that any singular solution must satisfy D=0. This treats connected intervals and arbitrary measurable revisits, not just initial Taylor jets.

Use H=A/Z³, J=B/Z⁵, D=(log H)′, D_B=(log J)′, U=2E, c=Z/U, m=A/Z, γ=c/m, V=B/A−m, Δ=m−c, j=J_E/A=V+Δ²/m, n=GA/A−νc(3−γ). Here J is a rate ratio, NOT the earlier positive storage or J_E.

## 1. Exact signed physical cost expressed in rate coordinates

On the entire smooth trajectory,
    m=H Z²,
    V=(J/H−H) Z²,
    γ=1/(H U Z),
    j=Z² [J/H−H + H(1−γ)²],
    n−νj=½D+(3/2)Z′/Z−νc.

These are simultaneous identities; no physical cost appears twice. Strict whole-space spectral Cauchy implies J>H² and 0<γ<1 on nonzero R³ fields. Strict inequalities need not have uniform gaps.

For any [a,b] in the actual solution,
    ∫_a^b (n−νj) dt
      =½ log[H(b)/H(a)]+(3/2) log[Z(b)/Z(a)] +½ log[U(b)/U(a)].
If D≡0 on [a,b], the first term vanishes. If also D_B≡0, H=H_a>0 and J=J_a>H_a² over that interval, regardless of spatial phase or shape. Thus the actual gradient response satisfies the unconditional-in-that-sector lower bound
    ν∫_a^b j dt ≥ν (J_a/H_a−H_a) ∫_a^b Z² dt.
This is the actual cost of maintaining both ratios, not a proof the assumed regime occurs or persists. Since j is on the original dissipative side in the global proof, this lower bound is not an extra debit and does not give a new uniform upper bound for n.

## 2. Arbitrary incomplete/reactivated intervals

Suppose an actual measurable mask (including arbitrary returns, not necessarily unions of completed cycles) satisfies H≥h_*>0, U≥u_*>0, Z≥2/(h_*u_*). Then γ≤1/2 there, so
    j≥H Z²/4 ≥ h_* Z²/4.
This bound uses the second joint channel alone and needs no uniform V. Equivalently, on any mask with J/H−H≥a_*>0, the first joint channel gives j≥a_* Z². The two lower estimates are properties of the actual j; use the maximum or the exact sum only once. In particular every visit to the first mask pays at least νh_*/4 ∫Z² over that visit. No counting of reactivations is necessary. For a finite maximal time with unbounded Z the universal H¹ lower blowup envelope gives ∫Z² dt=∞ over the whole terminal interval. If one of the masks covers that whole tail, its actual unweighted j cost must diverge. In general the coverage, duration and amplitude may all vary; neither lower estimate is asserted everywhere.

The proved finite budgets control weighted j/X, not unweighted j. A divergence of the actual j near a candidate singular time is therefore not a contradiction. Preserving the entire j on the left of the original record law is essential. To exclude such a regime still requires an upper constraint on the actual coupled n. The exact signed endpoint identity also shows why an indefinitely positive source can in principle coexist with a growing dissipative response in the scalar ledger. The user-protected remaining primitive is n before this cost, not n−νj.

## 3. What the finite repair sequence does and does not show

The original Gaussian rate-defect family, the genuine 3D Gaussian IVT D=D_B=0, and CORE's triple D=D′=D″=0 local witness with subsequent D‴≠0 demonstrate that finite-dimensional equality constraints can be successively repaired at one time. They do NOT prove sustained equality throughout any nonzero interval. With ν>0, the local strong NS solution is real analytic in time on interior smooth intervals; accordingly an analytic rate defect which is not identically zero has isolated zeros there. This is not a bound on zeros accumulating as t→T*, and no restriction on arbitrary near-zero defect is implied. No claim any singular candidate is stationary or obeys these rate constraints.

Any hypothetical rigid full similarity with U∝1/q and nonzero conserved skew low-frequency jet is already excluded by the explicit positive-energy floor. General time-varying rescaled profiles allow positive U(T−) and are not ruled out. Exact rescaled full NS law in c7fccc1 makes no imposed phase/shape restriction. Neither isolated Taylor failure nor cumulative lower dissipation alone proves the upper n inequality.

**OTVORENO**: actual coupled uniform cumulative n on the unpaid mask, including cases with D sign switches, varying H/J, vanishing spectral gaps, and permanent positive feed. Full J_E/A and ¾D3 netaknuto. No new higher norm bound.
