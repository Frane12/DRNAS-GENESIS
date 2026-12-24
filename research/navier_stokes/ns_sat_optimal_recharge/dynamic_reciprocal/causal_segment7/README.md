# DRNAS – pressure contraction cumulative ledger / exact NS-SAT stress tests
24 Dec 2026. Existing research branch; no new regularity claim. This material uses exactly the prior stored N160/N192 Fourier states, restored via compact part manifests from commits 6e6c6c19 and 4f6277d5. Verified compact SHA256:
- N160 t=.051525: fab917b8eb394d13bbaca24879e9cbebe9debdc8f2dc1308e6f762a7b4f20c42
- N160 t=.0597: 0da31ea0302d72f6debf57ef96c3ae3a542af2e12fbed24d5c3884405e23b446
- N192 t=.06045: a6fc61a7d1b239a4f2f3c30d19fbd1568e9bb05332623936e199c6483f0b7ee5

## Exact continuuum contributions
Read PRESSURE-CONTRACTION-COUPLED-RECORD.md and JOINT-PRESSURE-STRAIN-HEAT-LEDGER.md. Pressure term P′_p=−∫ω Kω has exact relation P′_p=4F₀−||q||²−V₄/12, F₀=||K⁰+(S²)⁰||²/2. With Q_p=||K⁰||²/2, C=∫K:S², T=∫S:K², the T terms in C′ and (3/2)Q_p′ cancel identically; the negative pressure-variance contribution is not independent spendable dissipation. The actual T derivative has nonpositive strain square and nonnegative rotation square plus actual signed pressure cube, material pressure and viscosity. F₀ has a single exact coupled heat equation with diffusion ν||∇B⁰||² and mixed viscosity retained. That is integrated once through the actual primitive of the old causal record kernel. The signed ledger includes all overlaps without reset. **This does not prove O(1+L²)** for the still-open generic active source.

## Numerical attribution (existing checkpoint sequence, no new extreme integration)
`pressure_square_audit.py` computes all generated tangent modes of the filtered polynomial fields (K26/grid160 and K31/grid192, n>6K), direct pressure contraction, independent global square reconstruction, Q_p′ and F₀′, and joint heat/tensor derivatives. Same t and original matched trajectory. The K31 panel retains .99962 / .99675 / .99615 of D respectively. Numerical checks do not certify the continuum. In K31:

| quantity | .051525 (N160) | .0597 (N160) | .06045 (N192) |
|---|---:|---:|---:|
| P′_p | 154734.92 | 179382.24 | 182043.60 |
| Q_p′ | +47478.25 | −51465.29 | −62504.28 |
| T | +35598.14 | −38613.36 | −46893.01 |
| F₀ | 269955.60 | 352284.94 | 362424.61 |
| F₀′ | +7473601.30 | +12916910.78 | +13593016.08 |
| T′ | −7292451.40 | −10874865.56 | −11204019.15 |
| net strain+rotation part of T′ | −2911595.79 | −4067797.73 | −4180715.71 |
| material pressure part of T′ | −4259686.75 | −7116981.81 | −7383597.48 |
| joint gradient viscosity in F₀′ | −.387775 | −.759197 | −.811748 |

The actual continued growth of F₀ is not caused by a rise in pressure variance. At .06045 the signed T transfer is −93786.03 in (3/2)Q_p′ and +93786.03 in C′, exactly cancelling. Net C′ remains negative (−7137552.73); strain-fourth derivative is +46286230.68; subtracting redundant fourth-vorticity trace is −25461905.45. This plus (3/2)Q_p′ gives positive F₀′. Strain self-deformation term in the fourth-moment derivative rises +67.91M→+119.05M while vortex rotation is −34.05M→−62.00M and pressure is −6.94M→−10.76M. Viscous coefficient ν=10⁻⁸ means the higher generated joint gradients do not yet overwhelm the active nonlinear source. Joint heat residuals are approximately 4e−9 absolute against terms of O(10⁷), not an interval-certified PDE convergence bound. This identifies the physical redistribution and the remaining competing source without inventing a second dissipation debit.

## Actual independent finite SAT
See DRNAS-PRESSURE-SAT-EXACT.zip and its README-SAT.md. SHA256 0508a53886878b6ce8a482a5971c60e642255fe989ea30f860bcc4b141dc9b6e. Native original DRNAS CORE v0.1.2, no CDCL fallback, 13 queried encoded finite truth tables (7 SAT MODEL, 6 finite UNSAT DRUP), each verifier audited. First panel 729 exact rational amplitude rows; later exploratory seeds 0 and 1, each 729 rows. Every queried SAT-returned model independently checked using direct Fraction Fourier computations with full generated Leray tangent. E.g. actual seed1 model H>0,H′>0,T<0,Q_p′<0,P′_p>0,F₀′>0; actual seed0 model H>0,H′>0,T>0,T′>0,Q_p′>0,P′_p>0,F₀′>0. These strict signs persist for some actual local smooth periodic NS interval by continuity, without a quantified lifetime. Discrete truth-table UNSAT is not continuum UNSAT or a proof of global regularity; no R³ transfer claimed. Neither pressure contraction reversal nor a positive sign at an instant establishes/destroys universal cumulative damping.
