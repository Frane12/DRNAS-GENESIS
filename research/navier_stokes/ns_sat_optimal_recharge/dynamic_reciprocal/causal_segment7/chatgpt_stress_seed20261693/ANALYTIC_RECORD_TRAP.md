# Analytic terminal record trap and its precise limitation (unforced NS, ν>0)

**Status.** Self-contained small-state sufficient condition and chronological active-sector budget. Not a global regularity result. In particular, we have not proved that a smooth solution must reach the trap before a hypothetical finite maximal smooth time T*. This note uses no numerical fit, no D3 reserve, and no new dissipative term. The small-state argument is classical in character; no priority claim is made.

## 1. Whole space R³: scale-invariant trap without a frequency cutoff

For a nonzero smooth, sufficiently decaying, divergence-free unforced solution, use unnormalized Lebesgue integrals U=||u||₂², Z=||ω||₂², A=||∇ω||₂²=||Δu||₂², P=∫ω_i ∂_j u_i ω_j, Y=P−νA. All identities below are justified for smooth fields with the indicated finite norms and integrations by parts. U'=−2νZ, Z'=2Y. By div ω=0, integration by parts gives P=−∫u_i ω_j ∂_j ω_i. Thus |P|≤||u||∞√(ZA).

Use the unitary Fourier transform on R³. For any R>0, by splitting the inversion integral and applying Cauchy–Schwarz,

```
||u||∞ ≤ (2π)^(-3/2) [(4π R³/3)^(1/2) U^(1/2) + (4π/R)^(1/2) A^(1/2)].
```

Indeed the high-frequency squared weight has integral ∫_{|k|>R}|k|^(-4) dk = 4π/R. Choosing R=(A/U)^(1/4) yields

```
||u||∞ ≤ C U^(1/8) A^(3/8),
C=(1+1/√3)/(√2 π) < 1/2.
```

(The zero-field case is trivial.) Plancherel/Cauchy–Schwarz gives Z²≤UA. Consequently

```
|P| ≤ C U^(1/8) Z^(1/2) A^(7/8)
    ≤ C (UZ)^(1/4) A
    ≤ (1/2)(UZ)^(1/4) A.
```

Let W=UZ. If W≤ν⁴ at a time τ, then Y≤−νA/2; U'≤0, Z'≤−νA≤0, hence W cannot leave that sublevel (the same signs hold throughout the sublevel, with strict negative W' at any nonzero boundary state). This is a self-maintaining low-state region, not an asserted universal instantaneous damping. Since Z²≤UA, the recorded χ=UY/(νZ²) satisfies χ≤−1/2 there. Therefore the active weight ξ, G1 and f from the archived ledger are identically zero subsequently, as long as smooth dynamics continues. The signed ledger itself becomes constant; **new active record increments vanish, not necessarily the numerical value of historical Ib**. In the zero-field case the physical dynamics is trivial; undefined normalized ratios are not evaluated.

Moreover for t≥τ in the region, Z'≤−ν Z²/U(τ), giving

```
Z(t) ≤ Z(τ) / [1 + ν Z(τ)(t−τ)/U(τ)].
```

For a globally continuing smooth trajectory this gives decay to zero without assuming eventual monotonicity before entry. The criterion W≤ν⁴ is scale invariant under u_λ(x,t)=λu(λx,λ²t), since U scales λ^(-1), Z scales λ. It is not uniform as ν→0. This R³ bound is not obtained by substituting normalized periodic mean-square energy into the whole-space formula.

## 2. Exact active-sector duration and conditional entrance

The energy identity yields

```
(U²)'=−4ν UZ=−4ν W,
∫_a^b W dt=(U(a)²−U(b)²)/(4ν) ≤ U(a)²/(4ν).
```

Thus any smooth trajectory which exists throughout a sufficiently long interval from a must reach W≤ν⁴ no later than a+U(a)²/(4ν⁵). Otherwise W>ν⁴ throughout and the exact integral budget would be exceeded. This is an upper time bound conditional on smooth existence to that horizon, not a way to infer smooth existence. If χ>1 then Y>0 and P>νA; the bound on P requires W>16ν⁴. In particular the total elapsed time spent in χ>1 on any smooth portion, even with repeated activations, is bounded by U(a)²/(64ν⁵). It is duration, not a bound on the number, heights, or cumulative critical costs of record episodes.

In terms of the configuration clock L=log(W/ν⁴), L'=2νc(χ−1). The positive variation of L is exactly ∫2νc(χ−1)_+dt. With the monotone energy expenditure variable b=U(a)²−U(t)², db=4νW dt, on nonzero states

```
dL/db = (χ−1)/(2U²).
```

This exposes the precise gap. A finite b budget is not an upper bound on the integral of the positive factor (χ−1)_+/(2U²). The record envelope of L has derivative supported on new maxima, and its positive cost is the same factor restricted to record growth. A uniform integrable bound on that restricted factor, or its signed coupled compensation, would be substantive; we do **not** have it. A finite duration budget also permits infinitely many shorter intervals before finite T*. No circular claim that the critical accumulated source is already bounded, and no use of dissipative reserve twice.

## 3. Periodic 2π torus, mean-zero, normalized means: explicit cutoff-independent variant

This version uses the normalization of the archived N192 simulation. Mean zero removes the k=0 mode, and is preserved by unforced evolution (or subtract a uniform mean via Galilean shift and use fluctuation energy). Parseval gives A=∑|k|⁴|û_k|². Cauchy–Schwarz on the Fourier series gives

```
||u||∞ ≤ [∑_{k∈Z³\{0}}|k|^(-4)]^(1/2) √A.
```

For integer max-norm shell m≥1, there are (2m+1)³−(2m−1)³=24m²+2 modes and |k|≥m. Hence

```
∑_{k≠0}|k|^(-4) ≤ 24∑m^(-2)+2∑m^(-4)
= 4π²+π⁴/45 < 42.
```

The strict last bound follows already from π<22/7 (rational upper bound 4503136/108045<42). Thus |P|≤√42 √Z A. If Z≤Z*=ν²/168, then Y≤−νA/2. With the mean-free Poincaré inequality A≥Z, Z'≤−νZ. This is invariant, and for t≥τ after entry Z(t)≤Z(τ)e^(−ν(t−τ)); χ≤−1/2 and active record production is identically zero, as above. No frequency cutoff appears in the constant. The same estimate applies to the Fourier-Galerkin ODE, as the retained velocity and vorticity are tested against the orthogonal spectral projection, which drops out of their energy/enstrophy contractions. A fixed finite-dimensional Galerkin evolution is globally defined by its energy bound; this fact must not be transferred to the continuum without a uniform continuation argument.

To bound conditional entrance, U'≤−2νU and ∫_t^(t+1/(2ν)) Z ds≤U(t)/(2ν). For any initial a, set t0=a+log_+(U(a)/Z*)/(2ν). Then U(t0)≤Z*. If smooth evolution exists throughout [a,t0+1/(2ν)], the mean Z on [t0,t0+1/(2ν)] is ≤Z*, so it contains a trap-entry time, and the invariant argument applies. The explicit (very conservative) horizon is

```
T_trap ≤ a + [log_+(U(a)/Z*)+1]/(2ν).
```

For the archived periodic seed with ν=0.0002 and initial normalized U=1, Z*=2.380952380952381×10⁻¹⁰ and T_trap≤57895.8759055893 in the simulation's dimensionless time, **conditional on smooth existence this far** in the continuum. At a=3.50 using the N192 numerical U=0.989122938025618, the same explicit Galerkin bound gives 57872.0342813397. These are sufficient worst-case upper limits, not fitted predictions, not physical calendar time, and not evidence of a singularity at or before any particular time. The actual numerical Z at 3.50 is 21.9176, far outside this sufficient small-state regime.

## 4. What is closed, and what is not

Closed: explicit low-state trapping and decay on both domains; once the sufficient threshold is reached, records in the active sector cease, with no reset. Whole-space active time has an exact upper budget from energy expenditure; the periodic conditional horizon is explicit and independent of spectral cutoff. No pressure sign assumption was imposed. Open: showing that an arbitrary whole-space smooth solution cannot terminate *before* entering the trap; ruling out concentration/infinitely many record episodes in a finite earlier interval; a uniform bound on the accumulated critical signed residual or a uniform-in-ν horizon. These are the central missing facts for the Millennium problem, not consequences of the terminal trap.
