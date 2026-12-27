# Independent common-record source ownership audit — 26 Dec 2026

**Scope:** one fixed smooth pre-maximal unforced incompressible NS history on R³, ν>0, with admissible solenoidal H^s data (s≥3, or smooth rapidly decaying), positive finite Z0 unless u=0. All moment and differentiation identities are evaluated on existing smooth compact prefixes; no limit at a hypothetical singular time is presumed. Smoothness plus finite kinetic energy alone, without global derivative integrability, does not by itself imply a finite Z0; this is not a proof for such an enlarged data class. No new use of the original ¾D3.

## 1. DOKAZANO: dependency and normalization recount

Relevant immutable repository commits and proofs re-read for this audit:

- 0e52c5b65f1666c3d3a346d2c6229a96ea1a3cab, 296d8006c785e02de832f1f23b35ff8a15675625 (complete critical geometric stock, original tagged ownership, explicit internal jumps).
- b9126f9f031d2b77dcced2756c80383d60e6df15 (history cancellation and single D3 debit).
- e71cf4fb741d3a2e3ad140a03497966b2274612a, a8f186422f10b412db8b2d60219f7c7fa9e97191 (common weighted record proof and constants).
- 26e415ff36042c6d87fc95ab1cec1e35493e3483, 3c475413f0f2fb6014e0addbf001136c13afc17e, 90471f19d32f6fc2de0cc9e2c1498e781766610d (orthogonal law, smaller record gate, exclusive slack).
- e53d593ba060d2ebbdcfa3e4ce0776f865409e6e, a8d988115d5f64271c638ad03be021fbf290336c, f3eeb46442b49e1343e5016606b54c7cd2573aea, c83efd6ddc6b54f0b2395151b43fbe0d882c2c13 (signed one-leg, Bessel gradient, mixed/resolvent caps).
- 4c4681802a06ec5ffefdd842f49a95aa557fc04b, a293c8d9dc136a12915b2a4f0b191edde579cfaa, 6eb98a8bf75946dbac89114862e8024b72e5ec98 (relative source selector and sharpened correction).
- a3051f6f6f1d2032436ac74c9604eaf3f2bda1c2, 5a4d483c6c43a1af9c020152a79209ff0013020c (explicit H¹ endpoint and independent arithmetic/compactness audit).

Use U=2E, Z=||∇u||₂² (NOT half enstrophy), A=||Lu||₂², B=||∇Lu||₂², L=−Δ, N=−𝓟(u·∇u), P=<N,Lu>, G_A=<N,L²u>. Exact U′=−2νZ, Z′=2P−2νA, A′=2G_A−2νB, <N,u>=0. Let M=sup_{s≤t}Z(s), a=A/M², X=M/M0, M0=Z0. Nonzero L²(R³) yields Z,A,U>0 and UA−Z²>0 (strict spectral variance; a sphere has measure zero). If the flow becomes zero, zero continuation is immediate; no ratio at the zero field is required. Set m=A/Z,c=Z/U,Δ=m−c,V=B/A−m, γ=c/m,δ=1−γ=Δ/m, F=G_A/A, p=P/Z, C_N=F−p. All are actual fields, not independent samples. V≥0, Δ≥0; no uniform lower Gram gap assumed.

Relative/signed identity: ell=(UB−ZA)/(UA−Z²)=m+V/δ, π=c(ell−m), R=(L²−ell L+π)u, R⊥u,Lu. S_o=<N,R>, G_A=ell P+S_o. At P>0, r=−S_o/(ell P), η=(1−r)ell/m=F/p. Hence F_+=η_+p and Xη_+≤C iff X F_+≤C p. The last equivalence is a raw comparison without division by P; it is **only** the relative-rate selector on P>0. As P tends to zero one may retain the raw G_A and P pairings; at P=0 no r assertion. Orthogonal determinant numerator cancellation (5a4d483…): 2(UA−Z²)S_o=(UA−Z²)A′−(UB−ZA)Z′+(ZB−A²)U′; viscosity row is −2ν times second moment row, so no additional dissipation credit. S_o sign is not determined by the four moments.

## 2. DOKAZANO: finite clocks and weighted common cost, independently recomputed

Let C6=2/√3 be the conservative whole-space Sobolev constant used in the cited proof, K6=C6^(3/2), C_P=K6/√3. Pointwise trace-free strain gives |ωᵀ S ω|≤√(2/3)|S||ω|² and ∫|S|²=Z/2 by solenoidality. Interpolation yields |P|≤C_P Z^(3/4) A^(3/4), C_P^4=64/243. Therefore

∫Z ≤ E0/ν,
∫(Z′/M²) = Z(t)/M(t)^2 − 1/M0 + 2∫ Z dM/M³ ≥ −1/M0,
|P|/M² ≤ C_P Z^(1/4) a^(3/4) ≤ νa/2 + 27 C_P^4 Z/(32ν³).

This gives νM0∫a ≤ A_* = 1 + (27 C_P^4/16)B0, B0=E0M0/ν⁴, and C_clk=B0+A_*. M is locally AC, M′≥0, M′>0 implies Z=M and M′=Z′ a.e. No count of record intervals. z=Z/M, H=ν⁴A/(M²Z), v=V/m, τ′=M²/ν³: ∫ X^-1 z(1+H)dτ≤C_clk, M0/ν∫√(Za)dt≤√(B0A_*). These are integrability statements, not additional physical debits.

Verify key covariance constants without raw C4: ∥N∥₂≤K6 Z^(3/4)A^(1/4); since ∂j commutes with Leray which is an L² contraction, product rule and H¹→L⁶ on tensors give
∥∇N∥₂≤K6 Z^(1/4)A^(3/4)[1+(BZ/A²)^(1/4)].
With q=(L−m)u, ∥∇q∥²=AV and <∇N,∇q>=A C_N. Cauchy, (1+v)^(1/4)≤1+v^(1/4), and one Young inequality per resulting term yield
|C_N|≤2K6(ZA)^(1/4)√V+K6√Z V^(3/4)
≤ενV + (2K6²/(εν))√(ZA) + (27K6^4/(32ε³ν³)) Z².
The ε split is ε/2 for each term. Also P=<N,(L−c)u>, ∥(L−c)u∥²=ZΔ gives
|p|≤ενΔ+K6²√(ZA)/(4εν).
These are estimates after exact common transfer/covariance identities, not independent pressure or orthogonal budget allocations. Use same Ω everywhere in following law.

Q_J=2E0²A/(MEZ0); K_rec=UA/M²; exact Q_J=K_rec X(E0/E)². With Φ_J=log_+(Q_J/κ), Ω_J={Q_J>κ}, 0<κ<1, chain rule gives on same measure
Φ_J′+2ν1_ΩJ(V+Δ)+(log X)′=2 1_ΩJ F.
At equality of log threshold derivative of AC level set is zero a.e.; all increasing records lie in Ω_J. Multiply by 1/X and integrate:
Φ_J/X+∫Φ_J dX/X² + 1−1/X + 2ν∫_ΩJ(V+Δ)/X = Φ_J(0)+2∫_ΩJ F/X.
All LHS terms nonnegative. Put L_J=ν∫_ΩJ(V+Δ)/X. The recomputed covariance/energy-source estimates imply
∫_ΩJ |F|/X ≤ ε L_J+Rε,
Rε ≤ [K6²/ε +27K6^4/(32ε³)] C_clk + K6² √(B0A_*)/(4ε).
Indeed √(ZA)/X=M0√(Za), H^(.5)z≤z(1+H)/2 and z²≤z. With 0<ε<1, the signed law gives 2(1−ε)L_J≤Φ_J(0)+2Rε, hence weighted absolute F bounded by [Rε+εΦ_J(0)/2]/(1−ε). No use of future sup X. This rechecks a8f1864…; constants finite for fixed initial data. This estimate does NOT remove 1/X.

Strict all-record smaller mask Ω={K_rec>1} is valid on R³: at M′>0, z=1 and K_rec=UA/Z²>1 by strict Cauchy; no positive uniform gap required. Periodic exact monochromatic equality has P=0 and cannot create increasing record, but this is not a replacement of whole-space strictness. Also Ω⊂Ω_J. Let Φ=log_+ K_rec. Exact on smooth prefixes:
Φ′ + 2(log X)′ + 2ν1_Ω (B/A+c) = 2 1_Ω F.
Weighted integration gives Φ/X+∫Φ dX/X²+2(1−1/X)+2ν∫_Ω(B/A+c)/X = Φ(0)+2∫_ΩF/X.
Previous weighted *absolute* bound restricts to Ω, therefore the weighted cost and full J_E/A weighted integral are bounded. This is a second exact view of the same ledger, not a second reservation of viscosity. Weighted record term 2(1−1/X) and weighted Φ/X are not coercive as X→∞; unweighted conclusion cannot use them alone.

## 3. DOKAZANO on stated sectors; not complete coverage

Freeze finite constants independent of t, truncation and actual future maxima (may depend on u0,ν,T). Old clock and cost caps bound unweighted F only if the actual common upper cap lies below a fixed integrable threshold T(t), e.g. max of Cτ′z(1+H)/X and Lτ′H(v+1+γ)/X. Both thresholds have proved finite integrals on Ω; max is bounded by sum of known scalar integrable bounds, NOT physical debit. Earlier subcases of S_clk or S_price are not additive receipts if already in those gates. Ordered fresh source owner masks make a disjoint union. On P≤0 one-leg B_C from e53d593… can be used if it meets the clock/cost threshold; P≤0 itself does NOT prove F≤0. Since on growing records p≥νm>0, P≤0 occurs only off their support, but Ω can remain active there. Replacing Ω by {M′>0} loses genuine Φ boundary evolution on intervening intervals.

The signed Bessel bounds are common-source caps
b_g=p+r_g, r_g²=(V/A)(∥∇N∥²−P²/Z);
b_m=λθ p+r_m, λθ=ellθ/m≥1,
r_m²=(Rθ/A²)(∥N∥²+θ∥∇N∥²−P²M0θ/Dθ),
where M0θ is the actual resolvent moment (NOT record M0), Dθ is the actual positive resolvent Gram determinant; θ=1/m and Rθ as in f3eeb464… . Both are valid without a raw C4 bound; M4θ≤B/θ from spectral resolvent (no uniform bound on B asserted). Use the min of the two positive caps, NOT their sum. For P≤0 if both caps fail T≥0, necessarily r_g>T−p and r_m>T−λθ p, strict; no division by P. At P=0, F=S_o/A, both permit positive F; no automatic sign. For P>0 with p>T or λθ p>T corresponding failure is automatic, not a lower bound on both residual widths. Threshold complement is conjunction of failed full gates; complement of an individual gate formed by several conditions is union of individual failures. Periodic P4 interval uncertainty is not a proof actual gate failure.

The relative raw source sector X F_+≤Cp (P>0) is paid by ∫Ω_J |p|/X already proved using weighted common Δ. Relative energy-clock bound at 6eb98a8…:
F_+/τ′ ≤ K6 η_+ H^(3/4)√z min(√δ,1/√3).
The 1/√3 follows from trace-free strain and Z/2 above. Original bound a293c8… without min is algebraically weaker than prior √δ; do NOT count it as new coverage. Sharpened bound strictly reduces the relative upper envelope where δ>1/3; an exact real R³ envelope improvement witness is archived at 6eb98a8…, but other prior selectors can still own that point. Full union improvement not established. Invariant clock Z+ν⁴a is preferable to Z+a when changing ν via amplitude-time similarity; both finite on fixed ν history. No new assumption of actual suppression or forced reentry. Proven outward crossing of r=1 in actual R³ at 4c468… rules out treating that free source sector as invariant. Optional net-only or fractional slack gates are alternatives, not another source receipt with their physical cost simultaneously claimed unspent.

## 4. Exact remaining primitive retaining FULL J_E/A and ¾D3

Define J_E=AV+ZΔ² (nonnegative), q_E=(L−c)u, ∥q_E∥²=ZΔ=Aδ. Then
J_E/A=V+Δ²/m, V+Δ=J_E/A+cδ,
B/A+c=V+m+c=J_E/A+c(3−γ).
The last identity is precisely earlier slack plus 2c, not an independent extra dissipation. Direct moment differentiation verifies W_E′=2G_A−4cP−2νJ_E, W_E=Aδ. This alone does not bound ∫F (δ bounded does not control ∫δ dlog A).

Let C be union of the actually selected **source-only** owners with proved uniform signed upper primitives on Ω. Assign the actual signed F after joint cancellation to C and its measurable complement U_rem=Ω\C (not kinetic U=2E). F≤0 can be included as a free upper owner; no assumption of invariance. For a fixed finite collection of clocks, taking ordered disjoint masks means the actual total ∫_C F has a proved finite upper bound; avoid double counting multiple refinements of the same threshold. If using a countable collection, require an actual summable common cap, not an infinite sum of finite constants. Do not mix in owners that were only paid by net absorption of the full cost. Using all still unspent slack c(3−γ) once on U_rem, exact integrated law becomes

Φ(t)+2log X(t)+2ν∫_Ω J_E/A+2ν∫_C c(3−γ)
=Φ(0)+2∫_C F+2∫_{U_rem} [F−ν c(3−γ)].

This retains FULL J_E/A over Ω. If other fractional slack owners are already chosen, use only genuine residual share and retain its complementary positive term on LHS; no reuse. No artificial boundary terms: masks multiply the source measure after the exact Φ derivative; no derivative of a stock with a binary mask. This identity includes arbitrarily many switches, nested or permanently incomplete intervals. A sufficient uniform signed upper bound of the last actual primitive on the known complement would bound log X by dropping only nonnegative terms. This is **OTVORENO**, not a new unconditional estimate or proof of coverage. Uniform boundedness of M on the same history would conversely make both weighted absolute F and weighted cost unweighted finite, since X bounded; thus the residual criterion remains equivalent to bounded M, not a simpler solution by relabeling. If one insists on keeping all slack too, target ∫_{U_rem} F instead (stronger sufficient, also unresolved). Do not demand finite positive variation of unknown signed primitive unless actually needed; negative phases may cancel. Do not separately estimate ell P and S_o to claim this last signed primitive closed.

## 5. Conditional H1 endpoint and separate original physical ledger

a3051f6…, independently checked 5a4d483…: maximizing 2 C_P Z^(3/4)A^(3/4)−2ν A yields ≤(27/128)C_P⁴ ν^-3 Z³ = Z³/(18ν³) with above C6. Thus (Z^-2)′≥−1/(9ν³); initial Z≤K0 gives a uniform H¹ local lifespan τ=9ν³/(2K0²) and Z≤√2 K0. Retaining νA in the Young estimate gives Z′+νA≤(4/9)ν^-3 Z³. Energy and ∫A, projected nonlinear L² bounds make the band-limited-continuum approximants uniformly L∞H¹∩L²H² with u_t∈L²L²; local Rellich/Aubin–Lions and weak global limits yield exact strong solution, Hilbert triple continuity preserves initial H¹ trace. Difference energy transport/pressure cancel; remaining term bounded by ν||∇w||²/2+C6²||∇v||₃²||w||²/(2ν), whose coefficient integrable because ||∇v||₃²≤C6√(ZA). Uniqueness and interior smoothing yield same-history continuation through T* by choosing start t_n near T* with t_n+τ>T*. No higher moments assumed bounded at T*. **Endpoint conditional on uniform M, not proved by its weighted estimates.**

Original geometric route is separate: 0e52c5b… has S_net≥Y=∫|u|³/3, actual master with R_rem=bJ_other+V_mixed,fresh+U_actual_unmatched. It preserves one ¾ D3, with D3=ν∫|u|(|∇u|²+|∇|u||²). Tagged source partitions have actual matching jump cancellation only and the remaining real unmatched terms; the full common moment law above is NOT an identification with those tagged densities. No proof that original R_rem equals this record primitive. The original signed upper bound would, via Gronwall or verified Osgood, bound ∫D3. Sobolev on |u|^(3/2) gives ∥u∥9³≤3D3/ν with C6²=4/3; estimate P≤C6^(1/3)∥u∥9 Z^(1/3) A^(2/3), and Young yields Z′+νA≤(32/27)C6 ν^-2∥u∥9³ Z, hence H¹ continuation. This bridge remains **UVJETNO** and no new D3 allowance is claimed from the record route.

## 6. Status and adversarial boundaries

- DOKAZANO: full algebraic identities, exact selectors/partition and conditional local continuation; all clocks uniform under specified smooth-prefix assumptions; no C4 upper, no minimum wave number or L∞ projection used.
- DOKAZANO only on corresponding selector domains: source bounds, strict Gram geometry and boundary r=1 escape. Same-instant full moments cannot prescribe nonlinear sign (5a4d483… actual matching field pair); the one-form 2 S_o dt/A=dlog m−(V/Δ)dlog c is not generally exact as a four-moment endpoint potential. Neither is a fixed-data infinite recurrence counterexample.
- NUMERIČKI/finite periodic continuum only: archived extreme N384/N448 trajectories and P4 periodic certificates. Actual moment histories and numerical sign/correlation are not a universal R³ estimate; H¹ error alone cannot bound A/B on new slabs.
- OTVORENO: actual signed common net primitive above on every remaining disjoint owner, including P≤0 and permanent adverse residence; no full dynamical control from the known finite clocks. Original tagged geometric R_rem still separately open. No implicit proof of global regularity, no assumption of самокоčenje or monotonicity.

This is an independent focused audit of the actual current record route and endpoint, not a re-verification of every historical spatial lemma. Each earlier spatial closure is carried only in its documented applicable domain with original coefficients; any unrecovered ownership remains unresolved.
