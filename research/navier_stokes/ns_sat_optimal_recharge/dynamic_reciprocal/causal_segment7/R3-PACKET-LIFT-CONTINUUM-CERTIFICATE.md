# Certified smooth R³ lift of the 8,019 CORE configurations, and unrestricted local dynamic evolution

25 December 2026. **Independent exact certificate for a stated family, not a proof of global regularity.** The original finite SAT job 51694085444, commit 609bf8bd05473733195eeb21044a96218fa45094, decided all 13 queries (8 SAT controls, 5 independently checked DRUP UNSAT; no CDCL fallback). Native archive SHA256 41ba07f89b13b42a3d3c3e75fa9454267754d43307351c3f448ba648d2b84d3c. The new checker packet_lift_cert.py independently recomputes all 8,019 integer-complex profiles from the archived domain/rows, verifies exact projected coefficients, energy-conserving triad sum and P, and selects a specific nonzero exterior component for each eligible row. It does not merely repeat CORE's status.

| Panel | Exact configurations | Exterior component certified | Rank-three center set certified | Strict positive P certified |
|---|---:|---:|---:|---:|
| Triad phases/polarizations | 729 | 592 | 0 | 48 |
| Six-mode ternary | 729 | 712 | 632 | 168 |
| Eight-mode ternary | 6561 | 6540 | 6344 | 2292 |
| Total | 8019 | **7844** | **6976** | **2508** |

There are also 2,508 strict negative P rows. The minimum, over the 7,844 chosen exterior witnesses, of the absolute real/imaginary component of the projected central coefficient is exactly 1 (not merely positive). The proof below conservatively uses ≥1/36. There are 175 rows without a chosen nonzero central exterior output, including 3 zero rows. No claim is made for a zero central signed P or zero central exterior coefficient after smooth lifting. 'Rank three' in the table is the rank of the packet centers: all nonzero lifted fields are genuine 3D functions, with packet neighborhoods open in all three Fourier coordinates.

## 1. Explicit family on R³, not periodic fields extended to infinite volume

Take the real even bump φ(z)=exp(−1/(1−|z|²)) for |z|<1 and 0 otherwise. Its convolution with itself is strictly positive at the origin; the cubic triad integral of three such bumps is strictly positive. Fix δ=10^(-12). For each row let S be its active signed integer centers and U_p its complex transverse vector, satisfying U_-p=conj U_p and p·U_p=0. Define

Vhat(k)=∑_{p∈S} L(k) U_p φ((k−p)/δ),

where L(k)=I−kkᵀ/|k|² is the true Leray projection. The supports are disjoint, avoid zero, and lie in genuine open 3D frequency neighborhoods. V is real, Schwartz, solenoidal, finite-energy and smooth. Every row obeys 1≤|p|≤3, ||U_p||≤5, and |S|≤16, all checked exactly by the replay.

At a central generated q=p+r not in S, the only possible contributors are ordered center pairs p+r=q. All other sums are separated by at least 1 in frequency; δ<1/4. The central projected advection coefficient is the exact numerical integer-complex fraction B_q=N_q/|q|², with N_q the integer numerator from the certificate. For the selected 7,844 rows one of its real/imag components is nonzero. After factoring out the fixed positive Fourier-convention constant δ³ ∫φ(z)φ(−z) dz, the actual continuous output at q differs from B_q by the uniform explicit bound in section 2. Thus it is **provably nonzero**, not merely numerically approximated.

## 2. Uniform rational error proof, no quadrature or empirical tolerance

For |h|≤δ and |p|≥1, the normalized-direction difference is at most 2δ; the difference of the corresponding orthogonal projections is at most 4δ in operator norm. We use the conservative bound 8δ. Hence for V_p(h)=L(p+h)U_p, ||V_p(h)||≤5 and ||V_p(h)−U_p||≤40δ. Write R=3 and B=5. For the exterior output at q fixed, pressure projection L(q) is norm nonincreasing, and the difference of one ordered nonlinear coefficient
((r+h_r)·V_p(h_p))V_r(h_r) − (r·U_p)U_r
has norm ≤δ B²(1+16R)=1225δ. The first factor difference is ≤δB(1+8R); the second perturbation contributes ≤8δRB². Summing at most 16² pairs and integrating the *same positive bump weights* yields a normalized error ≤313600δ=49/156250000<1/72. Since |q|≤6 and the integer projection numerator has a nonzero component, its magnitude at least 1/36 survives. In fact all selected margins were ≥1. The nonzero output is separated from the active input supports, and by continuity persists in an open neighborhood of q.

For P(V)=<−ΔV,Leray(V×curl V)>, use the full projected advection form; projection can be removed only in the pairing with the divergence-free receiving coefficient. Only center triples p+r=k participate (integer separation and δ<1/3). After factoring out the common positive δ⁶ integral ∫∫φ(x)φ(y)φ(x+y) dxdy and the Fourier convention constant, the cubic expression differs from the exact central integer P by at most 4096·10^6 δ =64/15625<1/2. For clarity per ordered term: |r+h|≤4, factor (r+h)·V_p changes by ≤25Bδ; the receiving/other coefficient dot product changes by ≤16B²δ; their product changes by ≤73B³δ, and the receiving |k+h|² changes by at most 7δ. Multiplying out gives ≤(7·4B³+9·73B³)δ<10^6δ, using |k|≤3. At most 16³ ordered triples is a conservative count. Therefore every strict nonzero central P, which is an integer with absolute value ≥1, retains its sign, including all 2,508 strict positives.

Both estimates are uniform over the stated finite family and use the exact full nonlinear interaction and Leray projection. They certify continuum behavior of these explicit functions. They do not prove UNSAT over arbitrary Fourier coefficients, arbitrary widths or arbitrary smooth fields.

## 3. Local genuine nonlinear dynamics, not a forced continuation

Fix any ν>0. For a strict-positive lifted V let e=||V||²/2, z=||curl V||², A=||ΔV||², p=P(V)>0. Set c_* = ν(A+z²/(2e))/p. At the initial datum u0=c_* V, both stationary **rescaled scalar** balances can be matched exactly (dilation coefficient a=ν Z/E). Or take u0=2c_* V, which gives strict H>0 and strict (EZ)′>0, because

K=H−νZ²/(2E)=c²(cp−ν(A+z²/(2e)))>0.

This is allowed for every positive viscosity; exact scaling u_λ=λu(λ²t,λx) can then realize any prescribed positive E0 while retaining the same ν. The initial data are still Schwartz. The classical local NS solution exists for these data. Continuity gives a genuine positive record interval with H>0 and K>0; no mode is removed or forced to vanish.

**Actual forced birth inside that natural evolution.** Let B_q be a small open neighborhood of a certified exterior q, disjoint from initial Fourier support, and let Q denote the corresponding orthogonal Fourier restriction. For the full unforced solution,
Q u(t0+h)=∫_0^h e^{ν(h−s)Δ} Q b(u(t0+s)) ds,    Q u(t0)=0.
Here b=Leray(u×ω) is the same nonlinear functional of the evolving field. Since Q b(u0)≠0 and strong local evolution is differentiable at the initial smooth datum,
Q u(t0+h)=h Q b(u0)+o(h) in L².
In particular for all sufficiently small h>0,
E_Q(t0+h)=(1/2)||Q u(t0+h)||² ≥ (h²/8)||Q b(u0)||²>0.
This is a dynamically necessary **signed transfer**, not a new kinetic-energy source. Every one of the 7,844 rows must create these modes outside its initial packet support. For the positive rows, new mode creation and positive critical product growth coexist on the same true short history. This does not imply they stay growing indefinitely. Fixed-support/dilation ansatz cannot cancel the exterior tangent even if one permits smoothly evolving amplitudes, phases or packet centers whose support remains away from B_q. Dilation and translation derivatives of the prescribed smooth packets are supported on the packet neighborhoods; they cannot suppress the exterior open set. Arbitrary natural NS evolution is allowed to create it. No statement about all 175 central-closed rows.

## 4. General unrestricted dynamic conditions (not fixed support)

For one admissible smooth solution prior to potential T, **no fixed spectral support at any later time is required**. The Duhamel relation
u(t)=e^{ν(t−s)Δ}u(s)+∫_s^t e^{ν(t−r)Δ} b(u(r))dr
holds for every 0≤s<t<T. All modes evolve, and even with returning energy transfer or nonmonotone scale motion the previous state cannot be replaced. A fixed Fourier subset energy E_B has E_B′=<u_B,b_B>−ν Z_B, with full signed projection. For moving smooth orthogonal-energy windows χ_j(t,k) with ∑χ_j²=1, define v_j=χ_j uhat. Then
(1/2)||v_j||²′=<v_j,χ_j bhat>−ν|| |k| v_j||²+<v_j,χ_j′ uhat>.
Summed over all windows, the last terms cancel exactly because ∑χ_jχ_j′=0, nonlinear sum is zero by the physical energy identity, and dissipation is used once. Any further split must preserve the transfer/threshold terms. In particular new-mode births can refeed each other; no conclusion of eventual braking is imposed.

Necessary conditions for a genuine singular history, all already derived or explicitly credited, not a substitute for proof:
- same smooth trajectory with full Leray nonlinearity and all modes, no forced reset;
- exact global E′=−νZ and local material-stress account; total ∫νZ≤E0 and all disjoint material deformation costs obey the same budget;
- if enstrophy diverges via unbounded records, J_r(t_n)/n²→∞, with exact cost c_n ΔJ_r,n≥ν(log2)²/4, no twice-spent energy;
- critical ||u||₃ unbounded by the endpoint ESS theorem (and tends to infinity for the hypotheses of Seregin's stronger theorem). Signed W_3 pressure ledger from PLAN-B-CRITICAL-SIGNED-PRESSURE-LEDGER.md: for each fixed speed threshold the lower-speed work is bounded, so hypothetical divergence requires unbounded signed high-speed pressure work. Pure shrinking scale with a bounded critical profile is excluded.
- no monotonicity of H, Q, curvature or spectral transfer is imposed. These conditions do not establish that a history satisfying them exists, or rule out every true singular history. They supply explicit adversarial requirements for time evolution. A SAT consistency result would not itself imply PDE existence.

## 5. Reproduction

The archived zip contains original CNF, domain, every finite reference configuration, 8 checked SAT witnesses, 5 DRUP UNSAT certificates and native CORE checker logs. Run `unzip drnas-core-singular-profile-cnf.zip -d sat_profile_evidence`; then `python packet_lift_cert.py --root sat_profile_evidence --out packet_lift_certificate.json`. The archived gzip lists every selected exterior q, component numerator/denominator and exact central P. Native zip SHA256 41ba07f89b13b42a3d3c3e75fa9454267754d43307351c3f448ba648d2b84d3c; gzip SHA256 04b3085de04154ff0c7d9381bb678fecc25571de328dca83b0e236efbd5a7e38. This replay is integer/rational only; the continuum inequalities, not floating arithmetic, establish the lift. The original periodic CNF still has finite scope. Universal regularity remains OPEN.
