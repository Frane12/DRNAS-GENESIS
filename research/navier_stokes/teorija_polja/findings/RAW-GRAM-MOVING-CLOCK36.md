# RAW-GRAM-MOVING-CLOCK36 — prescribed terminal heat horizon and band-resolved sextic budget

14.12.2026. Targeted continuation of RAW-GRAM-SIGNED-CLOCK35, GRAM-UV34, GRAM-TRIAD33 and inherited FIXED-HIT14/TERMINAL chain. Smooth real solenoidal unforced NS on R³, ν>0, sufficient decay and regularity on smooth prefixes, physical L² and unitary Fourier. Normalized periodic Fourier–Galerkin tests separate. No bibliographic novelty claim; general R³ OPEN.

## 1. Exact elimination of the terminal primitive

Retain fixed M≤B/2, U≥2B, A=−Δ and N(u)=Π(u×curl u). F=S_mid is CLOCK35's homogeneous quintic signed Gram functional, H_a=exp(−νaA), Φ_l(u)=∫₀ˡF(H_a u)da, C_l(u)=DΦ_l(u)[N(u)]. For any absolutely continuous nonnegative prescribed heat horizon l(t), on a smooth prefix,

  dΦ_l(u(t))/dt = −F(u)+(1+l'(t)) F(H_l u)+C_l(u).

The derivative of the moving integration endpoint supplies l'F(H_l u). The full NS viscous direction supplies F(H_l u)−F(u). The five insertion derivative is unchanged and always uses N(u), not N(H_a u). Set l(t)=T−t with a fixed terminal T within the smooth prefix. Then

  ∫_s^T F(u)dt = Φ_(T−s)(u(s)) + ∫_s^T C_(T−t)(u(t))dt.

Φ_0=0: both the terminal primitive and separate heat remainder disappear exactly. This is a Duhamel-type normal form in the quintic observable, not extra dissipation, a new NS trajectory, or a proof that C is small. For each intermediate t replace the terminal equality by ∫_s^t F=Φ_(T−s)(u(s))−Φ_(T−t)(u(t))+∫_s^t C_(T−r)(u(r))dr.

More flexibly, l(t)=min(l0,T−t) with fixed l0>0 gives the exact capped-horizon identity

  ∫_s^T F = Φ_min(l0,T−s)(u(s)) + ∫_s^T C_min(l0,T−t)(u(t))dt + ∫_s^max(s,T−l0) F(H_l0 u)dt.

The derivative is valid almost everywhere at the single kink. No moving frequency cutoff. This representation absorbs the joint signed endpoint/correction cancellation of CLOCK35 into a shorter correction. It does not imply the remaining integral becomes uniformly small.

## 2. Band-resolved bound on the six-factor insertions

Let a_u=Σσ|ûσ| and a_N=Σσ|Nhatσ|, c_F=(2π)^(-3/2); define A_u=c_F∫_(M<r≤U) r a_u, A_N similarly. For c>0 let m(c)=∫_(r>c)|û|² and L(c)=∫_(r>c)Σσ |ûσ||Nhatσ|. For d>0 set V_u(d)=∫_(r>d)a_u² and V_N(d)=∫_(r>d)a_N². Define the positive majorant

  Q(c,d)=(27/(2ν))[2 L(c) A_u V_u(d)+m(c) A_N V_u(d)+2m(c) A_u sqrt(V_u(d)V_N(d)).

It is CLOCK35's resolvent bound with separately restricted spectator and two large legs. In its cyclic quintic expression the sorted first triad has p≤q≤r, q≥r/2, M<p≤U, r>B, and the spectator |b|>B. The single-spectator coefficient is at most 9p(r+|b|)². With L5=p²+q²+r²+2|b|², (r+|b|)²≤(3/2)L5. Integration supplies (1−exp(−νlL5))/(νL5). Differentiate the two spectator factors and the three triad factors, and apply Cauchy in the spectator and in the two larger triad legs. This gives Q(B,B/2) for the unrestricted magnitude; Q(c,d) restricts spectator |b|>c and both larger legs >d, without restricting the smallest leg further. These restrictions remain valid under any of the five insertions because the replaced factor keeps its output frequency. All helical signs are included. No bound on the *inputs* of N at this step.

For any V≥B, partition monomials by max(r,|b|)≤V, |b|>V, or r>V. In the first sector L5≤5V², so the kernel factor is ≤η=min(1,5νl V²). The second sector is bounded by Q(V,B/2). In the third sector q≥r/2>V/2, so use Q(B,V/2). These last two positive caps may overcount their overlap, which is safe. Consequently

  |C_l| ≤ min{ Q(B,B/2), inf_(V≥B) [η Q(B,B/2)+Q(V,B/2)+Q(B,V/2)] }.

At l=0 the correction is exactly zero. On a fixed smooth field, the cap tends to zero as l→0 by taking V→∞ with lV²→0; there is no uniform-in-trajectory conclusion near a hypothetical singularity. For normalized T³ use Fourier sums and c_F=1 separately. The bound controls absolute magnitude, not all signed cancellations. The infimum in the numerical checker is over a finite candidate panel only, a valid (possibly larger) upper cap.

## 3. Conditional first-hit reduction, no terminal boundary term

Inherit UV34/CLOCK35 hypotheses on one fixed solution: hypothetical finite endpoint T*, fixed smooth start s, first hits T_K→T*, H_K≤h_* up to T_K, B_K proportional to K^(4/9), slow M_K from GRAM32 and U=K. The already proved lower bound is liminf ∫_s^T_K F≥4ν²h_*/S², S=S1 S1/2 physical Sobolev constants. CLOCK35's uniform-in-l primitive cap gives Φ_l(u(s))→0 at this fixed smooth start because the Fourier gradient L¹ norm is finite and high L² tails vanish. For the full horizon l=T_K−t we therefore obtain

  liminf_K ∫_s^T_K C_(T_K−t)(u(t))dt ≥ 4ν²h_*/S².

The same necessary bound holds with l=min(l_K,T_K−t), l_K=log(K/K0)/(ν B_K²), since the extra heat remainder on [s,max(s,T_K−l_K)] is bounded in absolute integral by CLOCK35's O(K^(−3/2)) estimate. Thus a strict upper gap for the new signed correction, or its integrated band cap in §2, suffices to exclude this endpoint under inherited hypotheses. This does not establish that gap. It replaces the separately large terminal primitive and correction by a single signed time integral with an explicit shorter-horizon factor; R³ OPEN.

## 4. Executed tests

Verified all 18 parent CLOCK35 SHA256 manifest entries from immutable reproduction archive. Used its unchanged Clock evaluator and full retained periodic NS solver. Actual normalized T³ Fourier–Galerkin RK4, strict 3|mode_i|<n mask, ν=.02, T=.01, M=1,B=2,U=4, both l=T−t and l=min(.005,T−t). Six configurations: multiscale seed41632 n24/32 dt=.005, n24 dt=.0025; broad seed41634 n40/48 dt=.005, n40 dt=.0025. All initial geometries reused, not independent holdout. 70 full operator stages, 140 correction-cap checks; 3000 exact rational support/rate regression fixtures. Use 3-point Gauss–Legendre integration over the short heat horizon, independent 6-point comparison at beginning/kink/end; one-sided RK stage evaluation for the capped residual at the exact step-boundary kink. No tolerance relaxation. Both ledgers pass; max full ledger 6.078701986211854e−10, capped 3.675290349836047e−10, heat quadrature difference 8.881784197001252e−16; refined multiscale24 full residual 7.824230846553704e−12. Max sampled Q4 edge fraction 8.92625485364554e−5; all six below .001 diagnostic, including broad48 at 4.249190345977518e−7. Max divergence 9.027231622811331e−17. No validated continuous-time or spatial continuum enclosure.

Representative multiscale32 at T=.01: ∫F=.00311014949000515; full moving initial Φ=.00121147423652258; ∫C=.00189867539984982 (spectator .00000132691861718, triad legs .00189734848123264). Terminal Φ=0 and no residual. The unchanged CLOCK35 fixed l=12.5 replay for this configuration had ∫C=.2551268970479711 and ΔΦ=−.252016742869180; moving correction 134.37 times smaller in this representation, not a physical suppression of F. Integrated sampled band cap 476.8751878873 versus unrestricted resolvent cap 13840.5481859368, 96.5545% reduction, but still much greater than ∫C. Broad48 ∫F=.02112534153518, initial Φ=.01539881751439, moving ∫C=.00572652462866, band cap 1816.7096299622 vs 13889.4097611011 (86.92% reduction). Actual sampled correction/new cap max 4.2999473e−6; conservative. Positive bound quadrature is sampled and may cross optimization kinks, not a certified integral bound. Matched space differences in ∫F: multiscale24→32 4.27515e−8; broad40→48 1.21550e−8. Matched time halving on multiscale24 and broad40: 1.64195e−10, 1.45172e−9. No new R³ simulation, native CORE dispatch or proof-ledger admission.

## 5. Reproduction and provenance

Initial main 7184676c6f05021d16bbe95ba7a9d076a93add79. Independently fetched CLOCK35 CI run 49231913830, all five jobs success with actual log summaries and five artifact metadata entries; binary CI archives were not downloaded in this audit. Preserve all concurrent HOLDOUT branches and results. Local parent package SHA256 ee1f14febb8b24e1f90e1b2cf55419302e7b7b2489b545b9d902c1cb3f554d1d. Autonomous choices of horizons, candidate V panel, grids and step sizes. Streaming container execution unavailable; used actual normal executions. Run `python check36.py exact`, then `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check36.py` (or case indices 0..5). GitHub checker imports unchanged sibling CLOCK35 and ancestors; local package includes the parent ZIP, extract into parent/. Source SHA256 b97806b544eda02dd7a5df9d965d0f7dfcb82ac8dabe159c965b9072eba87671, summary SHA256 e4454a3c72bd290a6d1effc5932f124d391345a2dcd1149170220577e934565d. Next: control the actual N-tail terms in the band-resolved budget, and distinguish low-frequency transport insertions from genuine high-frequency production. R³ OPEN.
