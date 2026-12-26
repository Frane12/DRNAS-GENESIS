# DRNAS YOYO — signed Lamb/gradient sector, same N192 continuation

Status: exact partial closure in the **original enstrophy/record-action balance**, not a new proof of global regularity, and not a closure of the previous B/HH tensor remainder. No new trajectory, no new independent dissipation reserve. The identities below require a smooth unforced incompressible NS solution, with periodic boundary conditions (consistent spatial averaging) or sufficient decay on R³, ν>0. Degenerate E=0 or Z=0 gives no enstrophy production; all ratios below are used only when E,Z>0.

## Exact coupled identity

Use the existing conventions E=||u||²/2, Z=||ω||²/2, P=<ω,Sω>, D=ν||∇ω||², H=P-D, R=P/D, G=P_+^4/(Z²D³), J_+'=H_+²/Z³. All inner products/norms use the same domain measure. E'=-2νZ and Z'=H. Set

    L = u × ω, c = curl ω = -Δu, μ=Z/E, w=c-μu.
    C=||w||²=D/ν-2Z²/E, d0=2νZ²/E.

Rotational NS: u_t + νc = L - ∇(p+|u|²/2). Integration by parts (or the enstrophy equation) gives P=<L,c>=<L,w>, because L·u=0 pointwise. Also <c,u>=2Z, so <w,u>=0 and D=d0+νC. Completing the square gives the **exact signed joint budget**

    H=||L||²/(4ν)-d0-ν||w-L/(2ν)||².

Let Lσ be the full Leray projection of L. The complementary gradient is ∇(p+|u|²/2), up to a constant pressure gauge. Since w is solenoidal, and the gradient is L²-orthogonal, the same identity is

    H=||Lσ||²/(4ν)-d0-ν||w-Lσ/(2ν)||².

This eliminates the gradient part of L *exactly*, not as a separate unsigned estimate. This is the Bernoulli-pressure gradient, **not** the pressure Hessian; the identity does not close its subsequent evolution. The two displayed completions are alternative representations of the same ledger, not separate payments. The negative squares are a completing-square representation, not a proof of future feedback or independently available dissipation.

Define s=ED/(2νZ²)≥1, the ratio of the second spectral moment of |k|² to its mean squared, and Γ=E||Lσ||²/(8ν²Z²). From P²≤||Lσ||² C,

    R² s² ≤ 4Γ(s-1).
    H/Z² ≤ (2ν/E)[2√(Γ(s-1))-s] ≤ (2ν/E)(Γ-1).

The first inequality holds for all signed P; the last follows from (√(s-1)-√Γ)²≥0. Thus H>0 requires Γ>1 and 2√(Γ(s-1))>s. At fixed Γ there is a bounded spectral-dispersion window compatible with H>0; neither Γ's boundedness nor crossover is assumed or proved here. This is a necessary physical growth condition, not a sufficient global criterion.

For P>0, G=(2ν/E)R⁴s. Thus actual increase of s pushes G upward at fixed R and E; decline of G is not explained by a growing normalized dissipation alone.

## A fully bounded sector for every smooth trajectory

Fix any finite λ>0, without assuming that all fluid satisfies the cutoff. Define pointwise sets Aλ={|u×ω|²≤λ Z |ω|²}, Bλ=complement; at ω=0 include the point in Aλ. The partition concerns transverse velocity in physical space, not low/high Fourier frequency. Let

    P_A=∫_A L·w, H_A=∫_A (L·w-ν|w|²).
    H_B=∫_B (L·w-ν|w|²).
    H=H_A+H_B-d0.

The sector integrals use the same measure as the original identity. At every instant, ∫_A |L|²≤2λ Z², so exact square completion on A gives H_A≤λ Z²/(2ν). No derivatives of A, stopping-time assumptions or residence-time conditions are used. Thus on *any* collection of disjoint time intervals I, up to smooth existence,

    ∫_I (H_A)_+²/Z³ dt ≤ λ²/(4ν²)∫_I Z dt
                         ≤ λ² E(0)/(8ν³).

This is unconditional on the whole trajectory and does not depend on the number, heights, or times of records. The complement retains the complete signed balance, including the baseline d0. In particular on any time collection I,

    sqrt(J_+(I)) ≤ sqrt(λ² E(0)/(8ν³))
                  + [∫_I (H_B-d0)_+²/Z³]^(1/2).

This follows from (H)_+≤(H_A)_+ +(H_B-d0)_+ and the L² triangle inequality. No assumption on H_B or monotonicity. The bound proves a real closed local-amplitude sector, not equivalence to or automatic control of B/HH. It is an alternative derivation of the original J_+ cost and is not added to an already debited reserve. Constants can be large at small ν; the statement is not a useful numerical estimate for the total J_+ without complementary control.

There is also a closed contribution to the G²Z clock itself. Put G_A=(P_A)_+^4/(Z²D³), using the original total D. By Cauchy and C≤D/ν,

    G_A≤(2λ² E/ν³) [||1_A w||²/(D/ν)]² ≤ 2λ² E/ν³.
    ∫_I G_A² Z dt ≤ 2λ⁴ E(0)³/(3ν⁷).

The second bound uses ∫ E² Z = (E(0)³-E(T)³)/(6ν), directly from the original kinetic energy balance. No separate dissipation demand. Since G is nonlinear in P, G_A is **not** an additive component of total G and this does not bound mixed high terms. The signed H partition above is the proper direct consequence for J_+.

## N192 readout (existing artifacts, no new evolution)

Source branch prior terminal report commit 0bf77fa41641092813aa5f5257d3ff905a896708. The archived all-eligible-samples.csv was independently recalculated; relative variance s-1 went 0.923743 (t=.8) → 9.892493 (t=2.88); R 6.75304 → 1.89239; D/Z² .0206794 → .124653; G 43.0066 → 1.59864. G falls because R⁴ falls much more than D/Z² grows, despite E decreasing. No inference of monotonically falling G for other data.

Native t=2 and t=2.8 anchors (SHA indicated in JSON, original segment artifacts 17702893227 and 17714015929, ZIP hashes b93b28d17148e16abbdb851758ad71f770220450f49dabb07b5d70c9fbdaeba6 and 81cfd5f7405f1f57faed5e5d6d55d81a8494157d753ea7636075af46a40139f8) independently reconstructed from Fourier state. audit.py uses N=254 (>4K, K=63) to integrate polynomial field pairings and the full quadratic Lamb vector without Galerkin cutoff. FP64 identities checked; this is a readout of band-limited numerical fields, not certification of the continuum trajectory.

At t=2 / t=2.8:
- gradient fraction ||L-Lσ||²/||L||²: .8288272691 / .8506736205.
- Γ=548.0244 / 525.4907, far above the no-growth threshold of 1: the pointwise criterion **does not** establish a forthcoming shutdown.
- Raw positive supply ||Lσ||²/(4ν) ≈44.49 / 110.07, while the combined negative terms grow as well. Exact H=1.46758 / 2.23523, still positive.
- For diagnostic λ=1 (native nondimensional units), sampled A volume fraction .98953766 / .99310590, P_A=1.70036 / 3.99378, H_A=1.23177 / 2.19259; signed complement H_B-d0=0.23581 / 0.04264. This is a sampled spatial partition (indicator cutoff is not polynomial), not a certified continuum integral. This sample supports pursuing the residual high-transverse-velocity region but is not a bound for it in future. Frequency HH can occur within A too.

Pad-288 repeat is a quadrature check on the *same* two fields, not additional spatial DNS refinement. No use of post-tail-gate data. The remaining research obligation is the joint cumulative high-transverse-velocity complement, and its relationship (not proven here) to existing pressure-Hessian and recent HH budget. No inference of general regularity or inevitable crossover.

At padding 288, λ=1: H_A=1.23145353 / 2.19130011 and complementary signed remainder=.23612410 / .04393411. Thus the complement shrinks by about 81.4% on the two reconstructed snapshots and remains positive. The indicator partition is approximate; the identities involving polynomial fields agree to absolute residual <9e-14 on both grids.
