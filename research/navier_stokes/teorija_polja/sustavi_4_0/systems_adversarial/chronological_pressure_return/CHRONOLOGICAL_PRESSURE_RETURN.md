# Causal pressure source history: old configuration, new deformation, and last-return channel

FIZIKA FIRST. **Global regularity OPEN; ¾D₃ untouched.** Starting point main 0e2a5dfa1cc5656871c3dd674e31a7228fb6466b. This report studies a new diagnostic, not modified physical equations.

## CORE — exact identities on a smooth finite-energy NS prefix (PASS)

Let A=∇u, S=sym A, ω=curl u, q=tr(A²)=|S|²−|ω|²/2 and T=∇²(−Δ)⁻¹, so H=Tq. All three axes, all cross entries, and all pressure sources are kept. Assume enough smoothness and integrability for the displayed L² and adjoint manipulations; the periodic versions use the zero-mean inverse Laplacian.

```
(∂t+u·∇−νΔ)q = f − 2 S:Tq,
f = −2 tr(S³) − 3/2 ωᵀSω − 2ν|∇S|² + ν|∇ω|².
```

Derivation: material S equation has −S²−Ω²−H+νΔS, and tr(SΩ²)=ωᵀSω/4. The vorticity equation is D_tω=Sω+νΔω. Product diffusion gives the two gradient-square terms with the signs above.

Fix a single actual trajectory u,S,ω. Use a partition μ_A+μ_B+μ_C=1, μ_i≥0, transported from the original fluid labels when material zones are intended. Define B(t)g=−u·∇g+νΔg, C(t)g=−2S:Tg, and U(t,s), V(t,s) the propagators for B+C and B respectively. Only the diagnostic is linear; the fluid remains fully nonlinear.

At any anchor a on the *same* evolution, define
```
M_j(t)=U(t,a)[μ_j(a)q(a)],
F(t)=∫_a^t U(t,s)f(s)ds.
q(t)=M_A(t)+M_B(t)+M_C(t)+F(t).
```
This is an exact signed decomposition by time of origin, not a decomposition into independently evolving fluids. q components may have nonzero mean individually; T annihilates the constant mode on the torus. All cross terms in q itself are included before labeling.

More explicitly, for the old core contribution M_A,
```
O_A=V(t,a)[μ_A(a)q(a)],
R_{i←A}(t)=∫_a^t V(t,s)[−2μ_i(s) S(s):T M_A(s)]ds,
M_A=O_A+R_{A←A}+R_{B←A}+R_{C←A}.
```
These are disjoint last *feedback injection* labels. M_A under the integral retains all previous interactions, including repeated returns, so this is not just the first Volterra iterate. The injection in B can have old A origin even if the passive field at that moment has spread elsewhere. The receiver can also be A, B or C through T. Do **not** add the three R's to M_A; they replace part of it.

The P' pressure matrix density is J(g)=−sym(ω⊗Tg ω); its trace is −ωᵀTg ω. For any receiving weight μ_r and symmetric test matrix D (e.g. eeᵀ for *any* unit direction e), let
```
L_r,D(g)=∫ μ_r D:J(g) dx = −⟨T*(μ_r sym((Dω)⊗ω)),g⟩.
```
All identities above hold under this signed functional, including on a time interval. This is not the kinetic pressure work, nor the complete P' (other terms remain), nor a new dissipation. It measures the pressure term on the actual state.

## GENESIS — causal adjoint shortcut and memory bound (PASS; global consequence OPEN)

For the integrated receiver response J=∫_a^b L_r,D(q(t))dt, solve one backward adjoint for that receiver and test direction:
```
−∂t ψ = (B+C)*ψ − T*(μ_r sym((Dω)⊗ω)), ψ(b)=0,
(B+C)*ψ = u·∇ψ+νΔψ−2 T*(S ψ).
```
Then J=Σ_j ⟨ψ(a), μ_j(a)q(a)⟩ + ∫_a^b⟨ψ,f⟩. This follows by the product rule and integration by parts; no new energy estimate. For vector/tensor responses use symmetric matrix basis (six components), or trace directly. A time-dependent D is allowed as a prescribed receiver test, without differentiation of D in this integrated functional. For a chosen last-hop subset use the passive adjoint and the respective R source. This removes the quadratic-in-time storage of a direct history matrix.

A useful sharper memory norm estimate: T maps L² scalars to L² Hessians with operator norm 1, and its trace-free part has operator norm sqrt(2/3) (rank-one Fourier multiplier minus I/3; zero mode excluded). Since tr S=0,
```
½ d/dt ||M||₂² + ν||∇M||₂²
 = −2 ⟨M,S:T M⟩
 ≤ 2 sqrt(2/3) ||S||_{∞,F} ||M||₂².
```
Hence ||U(t,a)||₂→₂ ≤ exp(2 sqrt(2/3) ∫_a^t ||S||_{∞,F} ds). The identical bound holds on a band-limited orthogonal Galerkin scalar space. For the passive propagator the right side is zero. This quantifies why forgetting cannot be assumed: the pressure feedback can regenerate the old-source response even while passive diffusion damps it. It is not a universal bound independent of the actual strain; no deduction excluding finite-time singularity. A positive signed receiver response is not a sign assertion about this L² production.

## NEMESIS — periodic experiment design

Unforced 3D Fourier Galerkin NS with integer 2/3 cutoff and RK4, ν=.035, same smooth divergence-free vortex-tube experiment previously used on main. Initial u is the full tube + tilted strain and cross shears; integrate from t=0, anchor a=2.6, end=3.35. No restarting the physical path or changing pressure. Soft labels initially μ_A=.8 exp(−3r), μ_B=.8 exp(−.6r)−μ_A, μ_C=1−.8 exp(−.6r), r=2−cos x−cos y. Labels are semi-Lagrangian transported using cubic interpolation, bounded and renormalized; measure clipping and volume drift. This is approximate material transport, not exact tracking. The initial weights are broad overlapping zones and are not the old sharp tube particles or K5 Sobol labels.

Use q_N=P_N tr(A²), full projected source f_N=∂t q_N−B_N q_N−C_N q_N computed independently from the velocity RHS. P_N is the retained Fourier projector. This source is **exact for the chosen semi-discrete velocity**; compare with P_N f to quantify Galerkin/projection defect. The full pressure Hessian acting on the retained field is Tq_N; unresolved higher harmonics are not claimed to vanish in the continuum. Evolve old M_A,M_B,M_C, fresh F, passive O_A, three last-feedback R fields on the same RK4 velocity stages. Source μ_i times feedback is projected once, not counted repeatedly. Verify q reconstruction, nested old-A reconstruction, strain–rotation forcing defect, mask positivity, volume drift, spatial tail and dt/2. All pressure receiver contributions are per-volume means. A preliminary spectral transport of μ had negative weights (reject as physical material labels; retain only as a linear-algebra diagnostic). Bounded semi-Lagrangian controls supersede it.

## Numerical outcome (five complete runs, 16 nodes each)

Signed receiver A trace, per unit box volume, at t=3.35 (the pressure term in D_tP, not total P evolution):

| grid / dt | old A | old B | old C | fresh | full | old A passive | last A→B→A | last A→C→A |
|--|--:|--:|--:|--:|--:|--:|--:|--:|
|32³ / .025|−.097903|−.007812|+.059859|−.131105|−.176961|−.110889|+.004004|+.006950|
|32³ / .0125|−.102228|−.010311|+.057785|−.128360|−.183114|−.114093|+.003682|+.006375|
|40³ / .025|−.096646|−.005994|+.060049|−.131894|−.174485|−.111056|+.004383|+.007416|
|40³ / .0125|−.099409|−.008954|+.057295|−.127953|−.179020|−.113251|+.004215|+.007162|
|48³ / .025|−.096434|−.004842|+.060623|−.131508|−.172160|−.111584|+.004644|+.007711|

The omitted last A→A→A term is also positive at the endpoint in all five runs and appears in summary.json. At 48³, the old C contribution begins −.154123 and ends +.060623, but its cumulative signed integral remains −.022232. Thus a positive late response is **not** a positive whole-cycle receipt. Old A total remains negative despite constructive last-hop responses from B/C. The total signed integral into A is −.263086; old A passive −.125376, old A total −.119412 (the difference is exactly the sum of last returns). Kinetic energy and enstrophy both decrease. No conclusion that the fluid cannot create a later positive total response.

40³ dt/2 complete symmetric pressure response matrices at t=3.35:
- Old C eigenvalues −.00175635, +.01508300, +.04396865. Despite positive fixed-axis diagonals, not all oblique directions are constructive.
- Full pressure eigenvalues −.10379654, −.06557289, −.00965072: all directions are braking **this pressure channel**, not all full dynamics. Base dt agrees in sign. This is measured in projected finite periodic NS, not a universal result.
- Last A→B→A and A→C→A are positive in trace but indefinite as matrices, so a scalar positive return hides directional cancellation.

Numerical ledger: max relative q reconstruction 1.79e−6 (dt halves <1.0e−7); max nested old-A q error <5e−16; receiver trace reconstruction <1.41e−7 (dt halves <7.54e−9); nested trace closure <2.3e−16. Independent random-field adjoint checks at 16/24/32³ close to 1.05e−17; squared trace-free Hessian Fourier norm = 2/3 to 1.12e−16.

**PASS (discrete):** all five advances, old/new signed accounting, last-hop accounting, persistent endpoint sign of old-C reversal and B/C feedback traces. **REFINE:** material volume drift up to .0215 (on 48³ .0102 absolute fraction); clipping corrections up to roughly .05; 48³ needs its own dt/2, full matrices and finer spatial controls; physical source projection discrepancy 20.4% on 32³, 9.98% on 40³, 5.92% on 48³; late D-tail .147→.0563→.0334. The integral of an exact diagnostic on our finite state does not certify continuum material labels or convergence of amplitudes. **OPEN:** universal cumulative price of repeated reconstruction.

Reproduce: `python chronology.py 40 .0125 sl40half.json`, change N and dt for other controls. `python audit.py`; `python summarize.py`. Raw full per-node pressure-diagonal, Gram, and ledger records for all runs, plus full symmetric matrices on 40³ controls, are in archive. All controls use the same initial conditions, not repeated resetting of u. Coarse spectral-mask attempts are archived as explicitly invalid material controls, not evidence.
