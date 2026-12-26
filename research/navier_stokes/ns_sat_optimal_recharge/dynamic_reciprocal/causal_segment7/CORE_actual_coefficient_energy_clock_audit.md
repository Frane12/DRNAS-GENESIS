# CORE independent audit: actual coefficient and energy-clock selector

Audited root a293c8d9dc136a12915b2a4f0b191edde579cfaa. Smooth unforced NS on R³, ν>0. U=2E, Z=||∇u||², A=||Lu||², B=||∇Lu||², m=A/Z, c=Z/U, Δ=m−c, δ=Δ/m, v=(B/A−m)/m, M running record, X=M/M0, z=Z/M, H=ν⁴A/(M²Z), a=A/M², τ'=M²/ν³. All claims on smooth prefixes.

## Verified normalization and record measure
On P>0, η=(1−r)ell/m=GA Z/(A P), GA/A=ηP/Z exactly. With K6=C6^(3/2), Hölder and Sobolev give |P|≤K6 Z^(3/4) A^(3/4). Thus η_+ A^(3/4)≤ C Z^(1/4)(Z+a) suffices for source-only integral over a measurable selector; no derivative of selector, no additional viscosity. At M=Z this is precisely η_+a^(3/4)Z^(1/4)/(1+a/Z)≤C. At almost every M'>0, Z=M and M'=Z'=2P−2νA, so GA/A dt=η/2 dlogM+νη A/M dt, even after measurable selection. It need not hold on broader K>1.

Normalized bound =K6 η_+H^(3/4)√z. Clock (Z+a)/τ'=(ν³/M0) z(1+H/ν⁴)/X. For invariant constants across both NS scalings, equivalently use finite clock Z+ν⁴a and coefficient C_inv M0/ν³: (Z+ν⁴a)/τ'=(ν³/M0)z(1+H)/X. ν-fixed spatial scaling by λ gives Z,A,M,a→λZ,λ³A,λM,λa and physical source constant scales λ. Amplitude-time scaling ν→λν gives Z,A,M→λ² times old, a→λ^-2 a, source→λ source; ν⁴a and Z both scale λ², and physical constant scales λ^-1. Original Z+a is valid for fixed ν but not homogeneous under amplitude-time scaling.

## Logical redundancy and sharpened alternative
With the constant K6 quoted in a293c8, the new bound is dominated by the prior relative source upper K6 η_+ H^(3/4)√z√δ (same actual η, δ≤1), obtained from |P|≤||N||sqrt(ZΔ). Thus under equal normalized clock threshold this specific new sufficient test does not expand old relative coverage. Comparing only to older η≤C'/X misses the intermediate relative gate. Neither this arithmetic nor any finite sample proves strict expansion of all selectors.

One can sharpen the enstrophy Sobolev factor: S symmetric trace-free implies |ω·Sω|≤sqrt(2/3)|S||ω|², and divergence-free Plancherel gives ||S||²=Z/2. Hence C_P=K6/√3. Exact joint smaller envelope, no new expenditure,

 (GA/A)_+/τ' ≤ η_+K6 H^(3/4)√z min(√δ,1/√3).

For δ>1/3 and η>0 this is strictly less than the earlier relative bound. Intersect with true gradient/mixed Bessel upper, previous raw bound and prior selectors; do not sum overlapping receipts. No universal actual-flow coverage claimed.

## Strict upper envelope gap on true finite-energy R³ initial fields
Use previously established compact smooth solenoidal localization of parameterized 2D3C family from 4c4681802a06ec5ffefdd842f49a95aa557fc04b, with true P>0, Z'>0 and simple sign crossing of GA through zero between nearby parameters. Add a spatially disjoint low-frequency compact solenoidal reservoir w_R(x)=b R^(-3/2)w((x−x_R)/R) with prescribed arbitrary fixed energy, R large and center far enough to avoid overlap. Raw U contribution fixed, Z,A,B contributions scale R^-2,R^-4,R^-6. P and GA local cubic moment contractions (full pressure cancellation by divfree tests) exactly additive at t0 on disjoint supports; reservoir contributions scale R^-9/2,R^-13/2. None of these requires a positive minimum wave number. Thus choose reservoir energy sufficient to guarantee δ>1/3, and R large to retain strict P>0,Z'>0, and opposite endpoint signs of GA. Continuous dependence on family parameter gives actual GA=0 and nearby actual small positive GA; η can be made arbitrarily small. G>0 by strict R³ Fourier Cauchy. At actual t0 growing record X=z=1, K>1; smooth short-time NS exists.

The gradient and mixed exact Bessel source upper bounds are each bounded below by the strictly positive P/(Zτ') (ellθ/m≥1); the prior nonrelative raw upper is also strictly positive in this limiting configuration. The new and old relative upper bounds tend to zero with η_actual. Their strict gap persists near this crossing; choose a clock threshold between the two relative values at one such fixed datum. The sharpened relative bound is then strictly tighter than old relative, gradient/mixed and nonrelative raw bounds on this actual field. This establishes envelope strictness, not strict extra coverage of the entire union with previously frozen constants: old weighted η and price sectors may already cover this datum, and constants chosen here merely demonstrate the upper comparison. Short same-field persistence follows by strictness and smoothness. No infinite fixed-data record or inability to return is shown.

## Remaining obstruction
Prior record identity controls ∫P/Z², not ∫P/Z or ηP/Z on the remaining intersection. The new selector is sufficient and source-only; it does not establish that actual η enters it. At r=1 the prior actual R³ witness has outward crossing r'<0. No monotonicity inference, no raw C4, no minimum wave number, no extra dissipation, full J_E/A and ¾D3 untouched. Global regularity remains open.
