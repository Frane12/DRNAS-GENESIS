# GENESIS — one joint channel: energy-clock receiver, recent pressure, high speed and future deformation

31.12.2026. Synthesis of [power–energy clock](MIDDLE_GENESIS_PRESSURE_FLOW_POWER_ENERGY_CLOCK.md), [particle history](MIDDLE_CORE_PARTICLE_HISTORY_PDF_POWER_CIRCUIT_BRIDGE.md), [local pressure increment](MIDDLE_GENESIS_HOMOTOPY_SPEED_LEVEL_PRESSURE_INCREMENT.md), [moving-band history](MIDDLE_CORE_MOVING_BAND_PDF_SPEED_LEVEL_BRIDGE.md) and signed p3 CORE. Full unforced incompressible R³, ν>0. One fluid, one energy, all signed returns, ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Receiver record and exact high-speed history (all A/B)

Let X=||∇u||₂²=2Z, G=2|S|²≥0 and first-complete doubling I_j=[t_j,t_{j+1}], R_j=Z(t_j). Write
\[
 g_j=\int_{I_j}\int G\,dxdt=[E(t_j)-E(t_{j+1})]/ν>0,\quad
 \sum g_j≤E(0)/ν.
\]
Use the audited c_*=37.6722373389... (safe 37.67223733). From D≤2∫|u|G and signed p3 log-enstrophy:
\[
 \int_{I_j}\int |u|G\ge c_*ν²/2.
\tag{J1}
\]
This is the ordinary p3 cost in another representation, not a second energy debit. Keep every intervening decrease.

Let U(t,s) be the actual scalar passive transport-diffusion evolution with the same full u and ν. For fixed receiver I_j, \(Z_j(s)=\int_{I_j\cap[s,t_{j+1}]}U(t,s)^*G(t)\,dt\). For any s before t_{j+1}, Z_j≥0 and its mass is the corresponding remaining ∫G≤g_j. The total Z_T of the previous PDF is the sum of these receiver weights for disjoint I_j, no claim of disjoint source histories.

Use a smooth convex speed truncation φ_M(r), φ_M'=0 on r≤M, φ_M'=1 on r≥2M, 0≤φ_M'≤1 and φ_M(0)=0. Thus φ_M≥r−2M, φ_M≤r. The exact chain equation for r=|u| on r>0 and by smooth extension at zero (φ_M vanishes on an open neighborhood):
\[
 (\partial_s+u·∇−νΔ)\phi_M(r)=
 -\phi_M'(r)n·\nabla p
 -ν\left[\phi_M'(r)r|\nabla n|²+\phi_M''(r)|\nabla r|²\right].
\]
Both diffusion contributions nonnegative. Pair with Z_j (terminal zero and source G1_{I_j}), integrate from initial a=0 (or fixed regular a before all receivers). Exact
\[
 \int_{I_j}\int \phi_M(r)G+ν\int_a^{t_{j+1}}\int Z_j
 [\phi_M' r|\nabla n|²+\phi_M''|\nabla r|²]
 =\langle \phi_M(r(a)),Z_j(a)\rangle
 -\int_a^{t_{j+1}}\langle Z_j\phi_M'n,\nabla p\rangle .
\tag{J2}
\]
The term through the transition M<r<2M is retained, no sharp-interface assumption. 

Pick \(M_j=c_*ν²/(16g_j)\). If infinitely many records, g_j→0, M_j→∞; for sufficiently late j \(M_j>\|u(a)\|_\infty\), so the initial term in J2 is **exactly zero**, not merely bounded. J1 and φ_M≥r−2M give
\[
 -\int_a^{t_{j+1}}\langle Z_j\phi_{M_j}'n,\nabla p\rangle
 \ge (3c_*/8)ν².
\tag{J3}
\]
Even after all signed returns, pressure acting where the *source* speed exceeds M_j must pay this on each late receiver, plus the nonnegative directional and transition diffusion terms. A pressure history from low initial speeds alone cannot directly supply this response. It may of course indirectly contribute by determining future u/p; no artificial independence assumption.

## 2. Old times are paid uniformly by ordinary energy (no deformation exponential)

For any regular prefix, divergence-free passive evolution has L¹ contraction and L² energy law. Nash from Sobolev and interpolation gives L¹→L² norm ≤C(ν(t−s))^-3/4. The reverse adjoint has the same energy and mass estimates (reversed time, opposite solenoidal drift); compose and dualize to obtain
\[
 \|U(t,s)^* f\|_3≤ C(\nu(t-s))^{-1}\|f\|_1 .
\]
This bound is independent of drift derivatives. In addition full pressure \(b=\nabla p=-Q(u·∇u)\) obeys \(\|b\|_{3/2}≤C \|u\|_6\|\nabla u\|_2≤CX\) by Leray gradient projection bounded on L3/2. For lag ≥τ, the **absolute** discarded part of the actual signed J3 is at most
\[
 \int_{t\in I_j}\int_{a≤s≤t-\tau}
 \left|\langle\phi_{M_j}' n·b(s),U(t,s)^*G(t)\rangle\right|dsdt
 \le C\frac{E(0)\,g_j}{ν²\tau}.
\tag{J4}
\]
Here ∫Xds≤E(0)/ν, receiver G has mass g_j; all signs otherwise retained. Choose η=c_*/16 and \(\tau_j=C E(0)g_j/(\etaν^4)\) with proved norm constant large enough, hence J4≤ην² and τ_j→0. If lag exceeds the prefix, its older part is empty. This rules out a fixed distant source age as the sole explanation for indefinite record production without claiming all old particles give negative work. 

## 3. Far spatial pressure paid on the same recent source times

Use actual full pressure decomposition \(p=\beta_\ell+\pi_\ell\) from previous Constantin-based smooth radial averaging (local form, same velocity). \(\|\nabla\beta_\ell\|_\infty≤C_\theta E(0)\ell^{-4}\), \(\pi_\ell\) is the exact signed quadratic velocity-increment expression over |z|≤2ℓ. Let
\[
 Z_j^{rec}(s)=\int_{t\in I_j,\ 0≤t-s<\tau_j}U(t,s)^*G(t)\,dt.
\]
Nonnegative, mass for each fixed receiver is preserved. By Tonelli
\(\int_a^{t_{j+1}}\|Z_j^{rec}(s)\|_1ds≤\tau_jg_j\).
Hence on precisely the recent source pairs of section2,
\[
 \left|\int\langle Z_j^{rec}\phi_{M_j}' n,\nabla\beta_{\ell}\rangle ds\right|
 \le C_\theta E(0)\,\ell^{-4}\tau_jg_j .
\]
Take \(\ell_j^4=C_\theta E(0)\tau_j g_j/(\etaν²)\); positive ℓ_j→0 and omitted averaged pressure ≤ην². Both discarded costs J4 and this bound are actual signed contractions bounded in absolute value, not new dissipation. Combining J3:
\[
 \boxed{
 -\int_a^{t_{j+1}}\langle
 Z_j^{rec}(s)\phi_{M_j}'(|u|)n,\nabla\pi_{\ell_j}(s)\rangle ds
 \ge c_*ν²/4.
 }\tag{J5}
\]
All three requirements hold **jointly**, on same source-receiver pairs: source high speed M_j∼1/g_j, source age <τ_j∼g_j, actual local pressure increments from neighborhoods of radius ≤2ℓ_j=O(g_j^{1/2}) (constants with physical units as above). The receiver is genuine future strain G on the actual doubling interval. Adjoint transport may move the receiver in space; no assertion that source and receiver centers stay at same x. The spatial bound concerns pressure increments at source. This covers A/B without imposing a fixed spatial scale, monotonic intensity or fixed donor roles. 

These scales depend on actual completed-record energy; not a forecast made before the record. On compact initial homotopy E and ∥u0∥∞ uniform, same choices with Emax apply on every regular prefix. For singular-limit neighboring parameters with arbitrarily many completed records, total g budget limits the number with M_j≤∥u0∥∞. Hence a common per-record requirement persists through the family, not a result of changing initial fields within a record.

## 4. In fast A the entire joint channel uses finitely many recent records, natural spatial scale

Under bounded X_j=R_j∫_{I_j}Z/ν³, g_j=2∫Z≤C_Aν³/R_j. Also \(g_j≥cν³/R_j\) from \((\log Z)'≤Cν^{-3} Z²\), integrated across complete doubling with Z≤2R_j. Thus M_j comparable R_j/ν in A. The established fast-record smoothing gives \(\sup_{I_i}|u|≤C_A R_i/ν\) at late i. Since φ'_M=0 below M_j, sources from i≤j-L for sufficiently large fixed L depending only on A have **identically zero** direct gated pressure action (the finite initial prefix also for large j). This is stronger than bounding old source magnitudes. It concerns a specific convex high-speed test, not all interactions. 

Consequently in A choose the recent window [t_{j-L},t_{j+1}] (retaining pairs s≤t) instead of τ_j. In receiver normalized units viscosity 1 and scale \(u=(R_j/ν)U,\ y=(R_j/ν²)x,\ \sigma=(R_j²/ν³)(s-t_j)\), the window has uniformly bounded duration C_{A,L}. Regular normalized U L4 bounded on source records by RF1 and smoothing (rescale i→j). Receiver G^norm L² bounded by normalized gradients H^k. Thus \(\|Z_j^{norm}(s)\|_2≤C_{A,L}\) by L² adjoint contraction. For smooth radial average at fixed radius B>1 in receiver units \(\|\nabla\beta_B\|₂≤ C/B\,\|p\|₂≤C/B\,\|U\|₄²\). Integrated far term ≤C_{A,L}/B in normalized pressure work (physical factor ν²). Choosing fixed B large, the analog of J5 holds with \(\ell_j=Bν²/R_j\) and a fixed count L of preceding record sources, both natural spatial/time scales, matching the independent moving-band finite-history reduction. This is still a necessity, not an upper bound.

## 5. The same circuit, now with actual history as channel geometry

For J5 put \(\eta_j(s,x)=Z_j^{rec}\phi_{M_j}'(r)/r\), set zero below M_j. No division at u=0. Smooth regular prefixes with cutoff imply η_j∈H¹ and decays; coarea as prior PH2. On each positive η_j level define whole superlevel boundary (outward normal), actual normal speed q=u·n_boundary and Qλ=∫q+ =∫q−. Let π_in/out,λ flow-weighted pressures of the **same local component** πℓ_j; sum π+β = full. Then exactly
\[
 -\int\langle \eta_j u,\nabla\pi_{\ell_j}\rangle ds
 =\int \int_0^\infty Q_\lambda(s)
    [\pi_{{in},\lambda}(s)-\pi_{{out},\lambda}(s)]\,d\lambda ds.
\tag{J6}
\]
Only these channels with jointly recent deformation weight, high current source velocity and short spatial pressure increments remain necessary, ≥c_*ν²/4. The signed circuit law J6 including outward flows cannot be assigned freely; future geometry fixes adjoint weight from same u. Coarea removes every pressure function constant on each history level, but does not force the residual to zero. No autonomous one-zone model. No extra Gram probe or independent energy cost.

## Status / significance

**DOKAZANO:** J1–J6 within regular prefixes with stated late initial gate; conditional A natural-record-scale refinement. The previous idea of irreversible global energy, local reversible alignment, pressure-flow, signed p3, history and moving-band are all linked by one precisely localized receiver mechanism. The high-speed gating is exact; time and spatial discarded terms are bounded before claiming their joint source set, no product of marginal tests. All viscosity paid through actual chain and record price. Numerical data not rerun here.

**OPEN:** upper on the remaining signed joint history-circuit work along disjoint receiver blocks. For instance, an average strictly below c_*/4 in units ν² for these same tests would contradict necessity. Need full dynamics of pressure increments, channel renewal and recipient strain; no deduction from ordinary energy, orthogonality or locally observed braking alone. Global A/B OPEN; ¾D₃ untouched.
