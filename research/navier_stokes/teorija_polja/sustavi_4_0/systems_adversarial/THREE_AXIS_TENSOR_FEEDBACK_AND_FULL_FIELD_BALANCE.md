# Three-axis material feedback tensor and full-field polynomial balance

2027-01-01. Continuation of `cd941552a6b4ecc338c66e8f363b73167e6250c5`. Same full periodic irregular initial field and unforced NS, controls N32/N48 and half dt. All three axes, all cross contractions, no reset, no independent donor forcing. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## 1. Exact full-field identity (including zeros)

Write A=∇u, S=sym A, O=skew A, w=ω, m=|w|², P=w·Sw, q=tr(A²)=|S|²−m/2, H⁰=∇²π+qI/3. For smooth incompressible NS, define R_P=D_tP−mq/3 and R_q=D_tq+3P/2. These are precisely the full geometry, shared deviatoric Hessian, viscous and, in Galerkin controls, projection residual contributions from the preceding study. The polynomial F=P²+(2/9)m q² has the exact identity

`D_t F = 2P R_P + (4/9)m q R_q + (2/9)q² D_t m`.

The cancellation 2P(mq/3)+(4/9)mq(−3P/2)=0 is algebraic, not a discarded force. The identity crosses vorticity zeros without any normalization or division. On the full periodic domain ∫u·∇F=0, therefore the integrated material RHS equals the actual Eulerian time derivative. For ℝ³ the same conclusion on decaying smooth fields holds when the integrals and boundary decay justify it. F is nonnegative but this does not assert monotonicity.

## 2. Three actual axis storages, not arbitrary scalar summands

Define m_i=w_i², P_i=w_i(Sw)_i, q_i=(A²)_ii. Their sums are m,P,q. Use the actual signed component storage `F_i=P P_i+(2/9)m_i q²`. It is not a new conserved energy per axis. The sum is F. For each fixed Cartesian axis

```
D_t P_i = (D_t w_i)(Sw)_i + w_i[(D_t S)w+S D_t w]_i,
D_t q_i = [(D_t A)A+A(D_t A)]_ii,
D_t m_i = 2w_i D_t w_i,
D_t F_i = P_i D_tP + P D_tP_i + (2/9)(q² D_t m_i+2m_i q D_t q).
```

All equations retain the full three-dimensional tensors and both-order matrix contractions. In particular the viscous term in P_i is `(νΔw_i)(Sw)_i + w_i[(νΔS)w+SνΔw]_i`, not twice one component product (which would agree only after summing). In q_i the scalar trace identity must not be used axiswise: the geometric term is `−2(A³)_ii`, and the isotropic pressure term is `(2/3)q S_ii`; both are retained. The trace exchange contribution to F_i after separating the common pair is

`C_i=(q/3)(m P_i−P m_i),   Σ_i C_i=0`.

Each F_i is a scalar advected by the same u. Its full periodic integral therefore has zero advective contribution individually; each separate complete component ledger can be compared against its actual time derivative, without assuming independent axes. This is the correct mathematical analogue of Frane's component-decomposed motion intuition: unlike ideal projectile motion, the axes here are coupled and have a shared evolving operator.

## 3. Coordinate-free tensor: all nine components, internal trace exchange

Define the symmetric tensor

`𝓕 = P sym(w⊗Sw) + (2/9)q² w⊗w`.

Its diagonal in any fixed orthogonal basis equals F_i, trace F. It need not be positive semidefinite. For each mechanism k denote d_k w, d_k S and d_k(Sw)=d_kS w+S d_kw, and decompose D_tP and D_tq as above. The full tensor derivative follows by the ordinary product rule; the code evaluates all nine components including off-diagonals and compares directly to Eulerian derivative. The coupled isotropic trace exchange is

```
𝓒_tr = (q/3)[m sym(w⊗Sw)−P w⊗w]
      = (q/3)mρ sym(w⊗b),  ρ=|w|, b=(I−ξξᵀ)Sξ.
tr 𝓒_tr=0;  ||𝓒_tr||_F=|q|m²|b|/(3 sqrt(2)).
```

The polynomial first representation holds through zeros; vector representation away from m=0. Thus this exchange vanishes when Sξ is aligned with ξ, not just due to a coordinate convention. Its diagonal signs and off-diagonal entries change under passive rotation, while the actual tensor and trace/invariants transform covariantly. No physical assertion that one Cartesian direction is intrinsically preferred.

## 4. Exact joint deviatoric pressure residual and its invariant axial split

For the polynomial full-field work, set X=w⊗w−mI/3. The actual combined deviatoric term is

`T:H⁰`, where `T=−2P X−(8/9)m q S`.

It is one contraction with the same Hessian. `X:X=2m²/3`, `S:X=P`, `q=||S||²−m/2`. Consequently

`T:X=−(8/9)mP(m+||S||²)`.

For m>0 put `S_perp=S−(3P/(2m²))X`. The exact invariant split is

`T:H⁰=−(4/3)P(m+||S||²)(ξ·H⁰ξ)−(8/9)m q (S_perp:H⁰)`.

For q<0 the axial coefficient from qS offsets at most 1/3 of the direct axial coefficient, because q/m≥−1/2; it cannot cancel it completely. The perpendicular component remains independent of that algebraic axial limit, and the actual Hessian work has no fixed sign. At zeros use the polynomial T directly. On N48 actual initial field, axial +0.40315798294 and perpendicular +0.14184263143, summed +0.54500061437 equals direct +0.54500061437. Pointwise split error ≤4.55e−13; max observed negative-q axial offset ratio 0.3328201, below 1/3. Passive rotation of the complete initial tensor derivative changes diagonal entries `[1.20015549,−.63742984,−1.40824160]` to `[.80414209,−.24141644,−1.40824160]` for rotation .71 radians about z, but trace remains −.84551595. This follows by covariance, not by attributing independent dynamics to lab axes.

For normalized pair (where rho>0), the pressure part is `−T_n:H⁰` with `T_n=2α(ξξᵀ−I/3)+(8/9)(q/m) S`, since T=−m² T_n. Its norm squared is `(8/3)α²+(64/81)(q/m)²||S||²+(32/9)(q/m)α²`. The last term is negative for q<0: **a rigorous shared-Hessian reduction in the coefficient norm** compared with separately bounding both contributions, not a sign theorem. This is the direct analytical attack on simultaneous regeneration. All viscosity, orientation and spatial transfer terms remain.

## 5. Full 3DNS finite numerical balance without spatial alias of the polynomial

Same initial field, full NS Galerkin evolution, three configurations N32 dt=.0025 to .36, N48 dt=.0025 and N48 dt=.00125 to .24. Material cubes and moving controls integrated at same RK stages. To evaluate **whole-field** F and its derivative, pad to HN=81 (N32 K=10) and HN=121 (N48 K=15), HN>7K. All material polynomial RHS products have degree at most seven times K (the pressure and unprojected e support ≤2K). Spatial torus quadrature is free of alias in exact arithmetic. The true unprojected numerical Galerkin defect e and its derivatives enter every balance. The independent time derivative of F from RHS Fourier fields is directly checked against physical material source sum. Full-field spatial closure max ≤1.9985e−15 across controls; N48 half dt ≤1.23e−15. Source axis and pressure-matrix sums agree at arithmetic precision. These are numerical finite-field checks, not interval continuum proof.

| control | interval | full ΔF | Simpson endpoint error | Δ kinetic mean |
|---|---|---:|---:|---:|
| N32 dt=.0025 | 0–.12 | −.0927086483 | 5.59e−9 | −.000858826 |
| N32 dt=.0025 | 0–.36 | −.2732263221 | 7.28e−9 | −.00253788 |
| N48 dt=.0025 | 0–.24 | −.18051053 | 1.160e−7 | −.00170257 |
| N48 dt=.00125 | 0–.24 | −.18051053 | 1.159e−7 | −.00170257 |

N48 fine integrated terms on 0–.24: geometry +.12593506, shared pressure +.15023341, viscosity −.45667942, projection +3.10e−7; ordinary viscosity dominates in this trajectory. No use of ¾D₃.

Canonical axes N32 0–.24 actual changes ≈[+.2650667,−.1172684,−.3280387], sum −.18024048. Integrated internal trace exchange [−.129742,+.039973,+.089769]; zero total within quadrature. N48 tensor control 0–.12 actual axes [+.1432457,−.0665187,−.1694616], sum −.09273458. Full separate axis spatial closure ≤1.85e−13 (N48) and all nine tensor components ≤8.89e−15. Tensor Simpson endpoint closure max ≤8.22e−8 N48, ≤5.16e−9 N32. N48 0–.12 trace exchange matrix includes offdiagonal entries:
```
[[-.061634,+.041361,−.046357],
 [+.041361,+.019647,+.017275],
 [−.046357,+.017275,+.041987]]
```
The component trace is zero at data precision. It demonstrates genuine coupled directional changes; not independent projectile coordinates.

## 6. Normalized material feedback is not monotone, even in this trajectory

Same N48 fine sharp B cube, 0–.24, E=α²+(2/9)(q/ρ)². E rises 1.08881113→1.12642905 while full F decreases. Exact normalized signed balance integrated:

| contribution | value |
|---|---:|
| damping from actual D_t logρ (subtracted) | .13805011 |
| residual geometry | +.13040992 |
| common deviatoric pressure residual | +.23870336 |
| viscosity residual | −.19344855 |
| projection + trace/interpolation defect | +.00004827 |
| integrated E derivative | +.03766289 |
| actual E change | +.03761792 |

Actual E closure −4.50e−5. Growing fraction .98879 in B, rotation-dominant fraction 1. On actual growing samples, damping +.13816107 and net residual +.17566332: **compensation really occurs**, not just a theoretical possibility. But over N32 0–.36 E increase is only .00465 after earlier increase .04005 and later decline; integrated damping .187233 and residual .192199. Thus a genuine nonmonotone response, not monotonicity imposed by the test. On N48 fine B, absolute magnitude of common pressure residual integrated (.25525887) is only .436695 of separately absolute-valued axial+q terms (.58452493); joint tensor norm/triangle estimate ratio .585283. They are substantially overestimated by taking moduli independently. Both signs and same time support retained. Still no proof of cumulative control over every record.

## 7. Exact full PDE countertest to universal monotone F

The observed decrease of full F cannot be promoted. `exact_full_field_countertest.py` constructs seven explicit solenoidal trigonometric Fourier wave pairs with integer real/imag coefficients (all three dimensions), computes the actual t=0 Navier–Stokes derivative with full Leray pressure projection, using modular DFT and exact CRT. Nquadrature=16>7K, K=1. The derivative is a rational with denominator dividing 18·lcm(|k|²)=6480 for Euler and unit viscosity terms. The coefficient ℓ¹ bound M=96 gives a conservative integer magnitude bound 97387593162817536000000, below half the CRT modulus. Four primes 1000033,1000081,1000193,1000273 give exact Euler derivative −885481696/45 and unit-viscosity derivative −418925288/9. Opposite initial velocity sign (same amplitude, no rescaling during evolution) flips only Euler contribution; at ν=1/50 the actual initial full NS derivative is **+4217945836/225**. Double FFT computation agrees with both exact rational terms. This is a genuine smooth periodic counterexample to unconditional monotone global F, not a singularity or ℝ³ claim. No artificial forcing, no removed viscosity, no use of reserves.

## 8. Global direction still OPEN

We now have a full coordinate-covariant joint feedback ledger that closes numerically over the whole field and all components, with exact algebra across all signs and zeros. What is not proved: the signed repeated-time accumulation of the shared Hessian, strain geometry, and viscous response cannot regenerate sufficiently for an infinite sequence of peaks. Local damping is real but local compensation is also real; the full global polynomial storage is not universally decreasing. The correct remaining target is cumulative common residual constraint on one same trajectory, not separate maxima, fixed axis or artificial monotonicity. Keep original kinetic ledger and untouched ¾D₃. All scripts and raw diagnostic traces in `material_feedback_axes_control`.
