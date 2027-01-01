# Fixed-p critical-clock threshold, joint full pressure, and unavoidable trace deduction
2027-01-01. Exact continuum analysis on R³ for smooth, solenoidal, finite-energy unforced NS, ν>0. Separate finite periodic archive controls. Follows a01a16c43ea2bd4a4b4c862de93cde3725f2f64c. GLOBAL REGULARITY OPEN; ¾D₃ untouched. We attack the actual signed acceleration integral rather than introduce another energy.

## 1. One fixed norm is enough; no p→∞ or maximum tracking required

Keep previous notation p even≥4, ρ=|ω|, h_log=logρ, γ=ρ^p/I_p, W=I_p^(1/p), Y=log W, μ=Y', A_p=⟨D_tf⟩, V_p=p Var(f), f=D_t h_log, so Y''=A_p+V_p. Denote β=3/(2p), θ=1−β, q=1/θ, and define the causal physical rate
    B=ν^{−β/(1−β)} W^q .                                    (1)
At p=4, θ=5/8, q=8/5, B=ν^(-3/5)||ω||_4^(8/5), I4=ν^(3/2)B^(5/2). B scales as inverse time under NS; it is not enstrophy nor the previous label B for the expensive branch.

Use the actual first-order identity from a01a16c:
 μ=⟨α⟩−ν⟨|∇ξ|²⟩−d_pν F, F=||∇ρ^(p/2)||₂²/I_p, d_p=4(p−1)/p².
Here α=ξ·Sξ, ξ=ω/ρ, zero sets handled by polynomial identities. Hölder, the classical L^p Biot–Savart/Riesz bound ||S||_p≤C_p||ω||_p, and interpolation of ρ^(p/2) between L²,L⁶ yield
 ⟨α⟩ ≤ C_p C_S^(3/p) W F^β.
Let z=d_pν F/B, k_dir=ν⟨|∇ξ|²⟩/B and c_p=C_p C_S^(3/p)d_p^(−β). The same-fluid signed rate satisfies
 g:=μ/B≤c_p z^β−z−k_dir≤K_p,
 z_*=(β c_p)^(1/(1−β)), K_p=(1−β)z_*/β.                    (2)
Exact nonnegative deficits are K_p−c_p z^β+z, k_dir, and c_p z^β−⟨α⟩/B; their sum equals K_p−g. Constants are genuine finite Sobolev/CZ constants, not asserted optimal for divergence-free data. It is not enough to prove a stricter positive K_p. No part of ¾D₃ used; actual scalar and directional viscosity in the log L^p identity are not new expenditures.

Independent continuation check: X=||ω||₂², L^r strain control with r=2p/(p−1), interpolation between L²,L⁶ gives |P|≤C W X^(1−β)||∇ω||₂^(2β). Young in the enstrophy equality yields X'≤C B X. Thus a finite history ∫_0^T B dt suffices for bounded H¹ and continuation. A bounded W suffices a fortiori. This is a fixed-p form of the standard vorticity continuation estimate, derived here from ordinary enstrophy and no higher-order reserve.

For any hypothetical finite first singular time T, B cannot stay bounded along an approaching sequence: (2) gives B'≤q K_p B²; a bounded late value would bound B on the entire remaining smooth prefix and then allow continuation by the preceding estimate. Hence B→∞, and integrating (1/B)'≥−qK_p yields
 B(t) ≥ 1/[q K_p(T−t)],
 Y(t) ≥ θ log[1/(T−t)] + C_{p,ν}.                           (3)
This is a fixed-norm necessary threshold in physical time; no assumption on where the peak lies, its geometry or number of competitors. At p4 the logarithmic coefficient is 5/8, not 1. A strictly subcritical upper growth along even an unbounded subsequence contradicts (3); a uniform bounded acceleration integral is stronger than needed.

## 2. Exact signed cumulative threshold and causal alternative

For analysis of hypothetical T only, write h=T−t, s=−log h. The SAME physical Y obeys
 Y_ss+Y_s = h²(A_p+V_p).
Thus, on any smooth prefix with a fixed initial s0,
 Y(S)−Y(s0) = (1−exp(−(S−s0)))Y_s(s0)
      + ∫_{s0}^S [1−exp(−(S−s))]h(s)²(A_p+V_p)(s) ds.
Combine with (3), for every sufficiently late prefix:
 (1/S)∫_{s0}^S L_S(s) h²(A_p+V_p) ds ≥ θ−O(1/S), 
 L_S(s)=1−exp(−(S−s)).                                      (4)
This is the actual signed threshold to beat, not a bound for one channel. It is exactly scale compatible with a hypothetical periodic similarity profile (a01a16c). A proof of upper liminf strictly below θ suffices, as would any unbounded downward deficit relative to θS. No upper follows merely from identities. Do not mix this dimensionless R³ threshold with periodic measured integrals.

A second version does not know T. Define the causal critical clock σ(t)=∫_0^t B(r)dr, g=μ/B, F_c=(A_p+V_p)/B². Then exactly
 d_σ log B=qg,    d_σ g+qg²=F_c.                            (5)
On an alleged finite singularity σ→∞. A sufficient condition along the same fluid is
 ∫_0^S (1+σ)g²dσ ≤ (1/q²) log(1+S)+C  for every S.
Cauchy gives log B(S)≤log B(0)+log(1+S)+C', whence physical time ∫_0^∞ dσ/B diverges. A strictly smaller limsup coefficient also suffices. The exact weighted counterpart of this target is
 q∫_0^S(1+σ)g² = ∫_0^S(1+σ)F_c −(1+S)g(S)+g(0)+∫_0^S g.
No positive source, boundary term or negative return silently dropped. This provides a causal alternative to (4), not a newly proved inequality.

## 3. Exact elimination of duplicated spatial diffusion curvature (CORE)

At positive ρ put
 a_p=α−ν|∇ξ|²−ν(p−1)|∇h_log|²,
 b_p=(ν/p)∆γ/γ.
The scalar log-vorticity PDE gives f=a_p+b_p, ⟨b_p⟩=0, μ=⟨a_p⟩, and
 D_t γ=ν∆γ+p(a_p−μ)γ.
Define weak pairings ⟨∆a_p⟩=∫a_p∆γ, and ⟨D_t a_p⟩=dμ/dt−∫a_p D_tγ. They equal the classical expressions where smooth; for p≥4 the products involving f, a_p, b_p are integrable (ρ^p cancels their possible second-order denominator in quadratic terms). At zeros use polynomial differentiated γ and its products. In particular for p4, γ=m²/I4, b_p m=(ν/2)(∆m+|∇m|²/m), |∇m|²/m≤4|∇ω|²; no unbounded artificial division. Direct differentiation gives
 A_p+V_p = ⟨(D_t+ν∆)a_p⟩ + p Var(a_p).                     (6)
The individual terms satisfy the same-fluid exact identities
 V_p = p Var(a_p) + 2ν⟨∆a_p⟩ + L_p,
 A_p = ⟨(D_t−ν∆)a_p⟩ − L_p,
 L_p= (ν²/p)∫(∆γ)²/γ≥0.                                   (7)
These follow by expanding p Var(a_p+b_p), using ∫a_p∆γ, not separate Young bounds. L_p is the same spatial curvature contribution with opposite signs in the two descriptions. It MUST cancel before attempting upper bound (4); counting it as additional braking would be false. The reaction variance is also positive and its covariance with diffusion need not have fixed sign. Full a_p still contains actual strain/angle/curvature and (D_t a_p) contains full Hessian and viscosity; no pressure removal.

Finite Galerkin use a_p plus ω·curl r/ρ² with r actual vector acceleration residual. The diagnostic below computes f from actual Galerkin derivatives, b_p from polynomial ∆γ and a_p=f−b_p. No forcing or resetting.

## 4. A genuinely stronger necessary A threshold from the pressure TRACE

The pressure part of A_p is P_p=−⟨ξᵀHξ⟩, H=D²p. Decompose the FULL Hessian:
 P_p = P_p^dev + (1/3)⟨|S|²⟩ − (1/6)⟨ρ²⟩,
 P_p^dev=−⟨ξᵀ(H−(trH)I/3)ξ⟩.
Indeed tr H=−tr(∇u²)=−|S|²+ρ²/2. Neither trace term may be discarded, and the negative ρ² trace is not new viscous dissipation. Define R_p^rest=A_p+V_p+(1/6)⟨ρ²⟩, retaining ALL other terms, including deviatoric pressure and positive trace strain.

Log-convex interpolation of moments I_2=X, I_p, I_{p+2} gives
 ⟨ρ²⟩=I_{p+2}/I_p ≥ (I_p/X)^{2/(p−2)}.
From (1), I_p=ν^(3/2) B^(p−3/2). From (3), with x(s)=h^(1/2)X/ν^(3/2),
 h²⟨ρ²⟩ ≥ (qK_p)^(−2(p−3/2)/(p−2)) x(s)^(−2/(p−2)).
So on every hypothetical singularity the SAME remaining signed work is required to satisfy
 (1/S)∫ L_S h² R_p^rest ds
 ≥ θ + [(qK_p)^(−2(p−3/2)/(p−2))/(6S)] ∫ L_S x(s)^(−2/(p−2)) ds −O(1/S).     (8)
For branch A, x≤C_A finite eventually, hence threshold is strictly higher:
 θ + δ_A(p), δ_A(p)=(qK_p)^(−2(p−3/2)/(p−2))/(6 C_A^(2/(p−2)))>0.
The prerequisite follows from the actual bounded-record class: use X(t)≥√c_0 ν^(3/2)/√h by H¹ local lifespan; if sup_j R_j∫_{I_j}X/ν³=L<∞ for X first-hit records R_j, then tail integral≤2Lν³/R_j while ≥2√c_0ν^(3/2)√h_j. Therefore X(t)≤2Lν^(3/2)/(√c_0√h) on the prefix between records. No extra response reserve. In p4 this new trace deduction is h²⟨ρ²⟩/6≥(qK_4)^(-5/2)/(6 C_A). Branch B is not assumed to have bounded x; (8) remains valid and is stronger on any sequence of blocks with positive mean x^(−2/(p−2)), but may give zero additional long mean for expensive paths. Energy alone allows scalar X∼h^(-3/4) as integrable with x→∞; NOT a NS witness. This explains why both branches still require actual dynamics.

This strengthens a necessary threshold after removing one exact trace term, NOT a proof of upper R_p^rest. It is not an independently spendable positive reserve; the common pressure balance below must be respected.

## 5. Joint pressure cap with true receiver on the same clock

Let U_p=γ ξ⊗ξ=ρ^(p−2)ω⊗ω/I_p, U_p^dev=U_p−γ I/3, and f0=−divdiv U_p, f1=−divdiv U_p^dev. The actual full and deviatoric pressure contractions are P0=⟨p_pressure,f0⟩, P1=⟨p_pressure,f1⟩. At Fourier k≠0 the same stress T=u⊗u has orthogonal scalar pressure p_pressure, transverse nonlinear response C, and transverse plane T_perp:
 ||u||_4^4=||p_pressure||₂²+2||C||₂²+||T_perp||₂²
 (plus separate stress-mean norm on T³). This was independently replayed in a01a16c; not a new energy source.

For the actual causal clock (5), take weights a=1/B and w=B^(1/2) in physical time (more generally multiply both by a nonnegative test of σ). Let P_i^*=∫a P_i dt and G_ij=∫(a²/w)⟨f_i,f_j⟩dt. These are scale invariant on R³. Direct orthogonal projection of sqrt(w)p_pressure onto span of (a/sqrt(w))f_i yields
 (P^*)ᵀG^†P^* +2∫w||C||² +∫w||T_perp||² ≤∫w||u||₄⁴.   (9)
The vector P* belongs to range G even at degeneracy, and difference is exactly nonnegative shared pressure residual. T³ includes mean stress in left side. Do NOT maximize full and deviatoric pressure independently or use P0 twice after splitting trace. The particular terminal kernel in (4),(8) can use a=L_S h and w=h^(-1/2); then G uses L_S² h^(5/2). Same physical identity, natural similarity dimensional weights. This gives a valid cumulative upper for joint pressure capacity, not its sign and not by itself a uniform cap. Controlling normalized stress credit and receiver norms on the actual same trajectory (plus nonpressure terms) is still missing, especially in B. Even A upper X and ordinary energy alone give ||u||₄⁴≤C E^(1/2)X^(3/2) so the h^(-1/2)-weighted integrand may behave like h^(-5/4), which is worse than needed O(log). No false contraction by raw stress norm.

## 6. NEMESIS: fixed p4 on actual archive first record (NUMERICAL ONLY)

Same supplied ZIP DRNAS_A_puni_tenzor_provjere(1).zip (SHA in a01a16c) independently replayed from its initial mode table and actual accepted times, no later states. N48 71 steps/13 slices, N80 165/15 slices (stride12). Both actual full 3D periodic Galerkin paths, ν=.01, normalized spatial means. p4 polynomial derivative diagnostics are padded to >6K (96/160); pressure-current norm pad >8K (121/210) contains degree-four tensor exactly. This is separate from previous archive full-stress replay because receiver is γ4 ξ⊗ξ, not L² normalized vortex. No comparison of these periodic numbers to R³ thresholds (4),(8); no continuum/singular certification.

|quantity|N48 partial record|N80 first archived Z crossing|
|---|---:|---:|
|X/X0|1.72012358|2.00192364|
|B/B0|1.60785980|1.72876915|
|causal σ interval|430.41084|595.64126|
|g initial|.0021793418|.0021793418|
|g minimum|.0002803579|.0002722514|
|g final|.0002803579|.0002953427|
|∫ A4/B dt|−.002383162|−.002924031|
|∫ V4/B dt|+.000987074|+.001562927|
|∫(A4+V4)/B dt|−.001396088|−.001361104|
|∫ pressure/B dt|−.002142908|−.002837604|
|∫ positive S trace/B|+.001040775|+.001562746|
|∫ negative ρ² trace/B|−.012829389|−.015866267|
|∫ deviatoric P/B|+.009645706|+.011465916|
|∫ I4/(6XB)|.005856463|.007631948|

The actual enstrophy is still increasing while normalized g drops by almost an order of magnitude and then rebounds on N80 (minimum around sampled t=.00877869; no precise extremum claimed). At late first hit A4≈−11217.14 while V4≈+12450.42; full pressure is more negative (−15578.40) than at start (−8985.24), yet acceleration becomes positive because selection rises and transverse response grows. This corroborates the user's time/regeneration insight: cannot infer an impending stop from negative pressure or material braking alone. It does NOT mean pressure causes the rebound or the field is singular. The exact trace split shows why discarding the trace would completely reverse the pressure sign in this case.

N48/N80 max first physical mean closure ≤4.27e−14, independent Eulerian-material acceleration closure ≤7.28e−12, weighted material source decomposition ≤5.46e−12; direct large vector abs residual ≤5.32e−6 (unscaled). Temporal Simpson log-B residual ≤3.02e−5; causal g-clock integral residual ≤6.0e−7. Use finite quadrature accuracy, not claims about continuum.


### Cumulative actual joint pressure cap and covariance test

Using the actual causal weight, signed P0*,P1* and receiver Gram from an independent >8K current reconstruction, not taking the pressure signs from the earlier Hessian contraction:
|quantity|N48|N80|
|---|---:|---:|
|P_full^*|−.002142908|−.002837604|
|P_dev^*|+.009645706|+.011465916|
|common pressure norm ∫w||p||²|549339.2881|796343.8426|
|joint Gram projection PᵀG⁺P|53610.80191|68822.30299|
|projection fraction of pressure norm|9.759%|8.642%|
|shared full-pressure capacity sqrt(G00 norm)|.00899290|.01203371|
|shared deviatoric capacity sqrt(G11 norm)|.04116759|.05460561|
|capacity / completely isolated stress capacity|.453120|.462778|

The actual dev work is positive, full work negative, on the same field and clock. Shared stress restricts the isolated pressure capacity substantially, but the remaining cap is WAY too broad to assert a universal signed bound. The two-current Gram is positive definite in these finite tests (N80 eigenvalues 1.77259e−10, 3.74891e−9); projection residues and transport/plane/mean all in one common stress ledger, maximum integrated common budget roundoff ≤1.11e−9. Direct spectral current and full Hessian agree ≤1.46e−11, deviatoric ≤2.92e−11. No pressure assumed independent in (8).

Variance cancellation (7) independently from actual f, ∆γ and a=f−b, all physical spatial derivatives:
|∫term/B dt|N48|N80|
|---|---:|---:|
|V4|.000987073961|.001562927283|
|4 Var(a4)|.000983240878|.001557756944|
|2ν⟨∆a4⟩|.000003705821|.000004882611|
|L4|.000000127262|.000000287727|

Instantaneous covariance term changes sign (N80 range −16.82356 to +35.16758); polynomial weighted b mean zero within 7.1e−18 and variance split closure ≤1.41e−11. In this fixed-p record the reaction-rate variance dominates, not the curvature square. The same curvature square cancels between A4 and V4, so it cannot be an extra brake. The exact negative rotation-trace term is 1.67–2.74 times its elementary moment lower bound on the N80 samples.

The measured weighted causal-clock check ∫(1+σ)g² was .02393 (N48), .03044 (N80); identity residuals −4.10e−5/−6.00e−5 from quadrature. These are finite interval numbers with volume-mean normalization, not a proof of the infinite-clock logarithmic cap. N80's positive final normalized acceleration and gradual g recovery are adversarial against a monotone-braking assumption.

Source and raw data: `fixed_p_cumulative/p4_archive.py` and `p4_pressure.py`, output p4_48.json, p4_80.json, pcap48final.json, pcap80final.json, summary.json. Reproduce using the original user ZIP (not published):
```sh
OPENBLAS_NUM_THREADS=1 python p4_archive.py ORIGINAL_USER_ZIP --N 48 --stride 6 --out p4_48.json
OPENBLAS_NUM_THREADS=1 python p4_archive.py ORIGINAL_USER_ZIP --N 80 --stride 12 --out p4_80.json
OPENBLAS_NUM_THREADS=1 python p4_pressure.py ORIGINAL_USER_ZIP --N 48 --stride 6 --out pcap48final.json
OPENBLAS_NUM_THREADS=1 python p4_pressure.py ORIGINAL_USER_ZIP --N 80 --stride 12 --out pcap80final.json
python summary.py .
```
The N48 p4 metadata i/Zref were corrected by matching exact archived t (initial diagnostic variable shadowed idx), only labels/reference values affected; physics data unchanged and source fixed.

## 7. Smallest remaining obligation

A fixed p (p4 is enough) avoids the need for an infinite family of moving peaks or p→∞ estimates altogether. The necessary signed target (4) has explicit logarithmic threshold θ; (8) gives a strictly larger remaining-work threshold in bounded-record A once the actual pressure trace is accounted for. The alternative causal (5) has a mathematically sufficient logarithmic action cap. The exact variance/diffusion cancellation (6)-(7) removes a false extra brake. The joint pressure bound (9) is valid with the same actual pressure and full tensor, but requires a uniform normalized current/stress bound and a signed cumulative bound for the other channels on a single fluid's real history. Current finite measurements show both braking and regeneration with no universal monotonicity. Do not equate any finite periodic measurement with R³ global regularity; no ¾D₃ spent.
