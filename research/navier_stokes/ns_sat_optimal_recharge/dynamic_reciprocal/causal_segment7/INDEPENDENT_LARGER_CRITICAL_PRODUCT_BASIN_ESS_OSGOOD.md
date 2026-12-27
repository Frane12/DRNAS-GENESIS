# Independent enlarged critical-product invariant basin, elementary interior proof, and endpoint continuation

26 Dec 2026. **DOKAZANO** invariant hitting gate and conditional product-record Osgood criterion; endpoint continuation uses existing ESS theorem. **OPEN** no proof arbitrary datum reaches gate or bounds product. No global regularity claim. Preserve full J_E/A and ¾D3. Prior Bessel small-product gate c2709945a4a080cca0af58e5a212303799024776/003c8ffdce15017d9c77346ea0a2786de8b702d6.

Conventions: unforced incompressible R³ NS ν>0, smooth finite-energy prefix from admissible smooth decaying data, U=||u||²,Z=||∇u||²,A=||−Δu||², P=<N,−Δu>, p=P/Z, m=A/Z,c=Z/U, K=UA/Z²=m/c (instantaneous spectral shape, not record K_rec), δ=1−1/K≥0. U′=−2νZ,Z′=2(P−νA). Nonzero data on compact smooth prefix U,Z>0; zero solution separate. Use established Bessel source bound |p|≤ C_B√Z m^(3/4)√δ. To avoid collision with palinstrophy moment B, denote critical product here B_c=UZ.

## 1. Exact larger invariant product threshold

Algebra at every time:
```
p/(m+c) ≤ C_B (UZ)^(1/4) K^(1/4)√(K−1)/(K+1)
         ≤ (C_B/2)(UZ)^(1/4).
```
The last sharp scalar factor follows
(K+1)²−4√K(K−1)=(K−2√K−1)²≥0,
with maximum at K=3+2√2 (K>1). No assumption shape bounded. Exact full signed product balance:
```
B_c′=2B_c[p−ν(m+c)]
≤2 B_c(m+c)[(C_B/2) B_c^(1/4)−ν].
```
Let B_*=(2ν/C_B)^4=16ν⁴/C_B⁴. If at actual t0 B_c≤B_*, the set B_c≤B_* is invariant. Rigorous including equality: on any compact smooth prefix after t0, scalar x↦2x[(C_B/2)x^(1/4)−ν] is locally Lipschitz near B_*, equals 0 at B_*, and m+c bounded there since U,Z>0. Therefore derivative of positive part (B_c−B_*)_+≤C_prefix (B_c−B_*)_+ a.e.; Gronwall with zero initial gives no crossing. On invariant region B_c′≤0, so B_c remains ≤its hitting value. No assumption that enstrophy Z separately decreases in all this larger region.

Compare earlier B_min=27ν⁴/(4 C_B⁴), where direct Bessel optimization of Y>0 implication ensures Z′≤0. Since 16>27/4, the new basin is strictly larger as product threshold; this is an algebraic sufficient condition (actual hitting not guaranteed).

## 2. Elementary continuation for strict interior

If B_c(t0)=B0<B_*, set κ=ν−(C_B/2)B0^(1/4)>0. Invariance and nonincrease imply B_c′/B_c≤−2κ(m+c)≤−2κ c. Two possible actual futures:

- If B_c ever reaches B_min, previous invariant region gives nonincreasing Z thereafter, hence standard H¹ continuation.
- Until that event or if it never happens, B_c≥B_min and integration gives ∫_{t0}^t c≤(1/(2κ))log(B0/B_min). Since U′/U=−2νc, 
  U(t)≥U(t0)(B_min/B0)^(ν/κ)>0. Thus
  Z(t)≤[B0/U(t0)](B0/B_min)^(ν/κ).
  Uniform bound extends across any later hit by preceding case.

If B0≤B_min direct older gate applies; no log of negative ratio used. This is an elementary strict-interior proof independent of endpoint regularity theorem. At B_c=B_* exact comparison already gives bounded product. If C_B is the precise Sobolev-times-Hölder constant in ||N||≤||u||₆||∇u||₃≤C_B Z^(3/4)A^(1/4), strict Hölder interpolation at nonzero smooth R³ fields gives strict p bound: equality in ||∇u||₃≤||∇u||₂^.5||∇u||₆^.5 demands |∇u| constant a.e. on its nonzero set; continuity and finite L² exclude nonzero constant magnitude across all connected space or boundary of support. Then B_c′<0 at B_*, immediate strict interior. This strictness observation requires that constant provenance; the invariant comparison and endpoint theorem below do not require it.

## 3. Existing endpoint theorem for arbitrary bounded product

By Sobolev and interpolation,
```
||u||₃≤||u||₂^(1/2)||u||₆^(1/2)≤C6^(1/2)(UZ)^(1/4).
```
Therefore uniform product B_c at finite putative terminal time gives uniform L³ norm; no positive lower bound on energy U needed. Existing Escauriaza–Seregin–Šverák endpoint result applies, not reproved here. Primary source: *L_{3,∞}-solutions of the Navier–Stokes equations and backward uniqueness*, Russian Math Surveys 58 (2003), 211–250, DOI https://doi.org/10.1070/RM2003v058n02ABEH000609; Theorem 1.3, condition (1.13), explicitly gives smoothness and uniqueness of Leray–Hopf R³ solution under L∞_t L³_x. The introduction explicitly states finite maximal smooth time necessitates divergent limsup L³ norm for smooth decaying solenoidal data. Full English paper https://pdmi.ras.ru/~seregin/Recent%20Publications/engESS3.pdf. This is strong L³ in space, not weak Lorentz L^{3,∞}. For arbitrary ν>0 scale τ=νt,v(x,τ)=u(x,t)/ν, pressure p/ν², to theorem's unit viscosity. CMI smooth rapidly decaying datum is within the stated Cauchy setting; global weak extension to T* is Leray–Hopf and agrees with smooth solution before T* by weak–strong uniqueness. Endpoint theorem excludes finite maximal smooth time under uniform L³. No inference of strong terminal energy from the ordinary energy inequality alone.

Do not silently replace this uniform/limsup statement by full limit for greater generality than cited theorem. Seregin's distinct result *A certain necessary condition of potential blow up for Navier-Stokes equations*, arXiv:1104.3615, Theorem 1.1 uses initial compactly supported smooth solenoidal datum in condition (1.3) explicitly (for simplicity). Its stated limit-norm result applies to that scope. Compact support suffices for CMI subset; no proof of broader limit here. Uniform ESS criterion alone is enough for the invariant basin and product-record gate.

Thus every actual trajectory hitting B_c≤B_* continues (strict interior by elementary proof above, equality by ESS comparison, even if not claiming strictness). More generally proving uniform bounded B_c by any actual estimate suffices; no need to bound Z directly or assume energy floor. Arbitrary initial data may remain outside this basin; no proof every fluid hits.

## 4. Direct actual critical-product-record Osgood route

Let Bmax(t)=max_{s≤t} B_c(s), L_B=log(Bmax/B_c(0)); Bmax locally AC, active ℛ_B={Bmax′>0}. If initial product zero, trivial field separate. Every true growing product record is a true growing enstrophy record: if Z(t)<M(t)=max Z, earlier s≤t with Z(s)=M has U(s)≥U(t)>0 and B_c(s)>B_c(t), contradicting product record. On active product record B′>0 forces Z′>0 from B′=UZ′−2νZ². Thus ℛ_B is a subset of earlier enstrophy records and fast sector (indeed μ_M>2νc), not every enstrophy record. Plateaus and incomplete excursions handled by absolute-continuity running max, no presumed reentry.

For exact actual normalized geometry on this subset (or arbitrary nonzero time), use η=p/[C_B√Z m^.75√δ] from prior, when δ>0 (strict R³ nonzero Cauchy); at δ=0 use P=0 and no positive product growth. Define
```
Θ=2 K^(1/4)√(K−1) η/(K+1) ∈[−1,1],
g_B=(p−ν(m+c))/Z=(K+1)/U [(C_B/2)B_c^(1/4) Θ−ν].
L_B′=2 1_ℛ_B Z g_B.
```
All true signed production and viscosity inside one net efficiency. For positive Osgood ψ with reciprocal locally integrable and divergent ∫₀∞dℓ/ψ, on fresh actual product-record subset where
```
[g_B]_+≤C ψ(L_B)
```
the transformed growth is exactly bounded by 2C∫Z≤2C E0/ν. Orientation-free sufficient mask may use Θ≤1 or exact scalar shape factor without η; no j expenditure. If the combined actual disjoint product-record ownership covers all such growth up to bounded transformed primitive, Osgood bounds L_B and B_c. Then ESS continuation, no assumed U floor. This is a new smaller required target than all growing enstrophy records or positive fast sector (the latter includes submaximal positive B growth). No proof remaining product-record complement satisfies the upper gate.

Caution L_B≤L_M because Bmax≤U0 M and B_c0=U0 Z0. Therefore earlier actual enstrophy-record cap Cψ(L_M) for nondecreasing ψ need not imply product-record cap Cψ(L_B); cannot transfer without checking. All previous paid sectors remain disjoint and no fictional extra dissipation. This direct product route uses existing endpoint theorem and explicit source-only gates, not a renaming of a proved global estimate.

**Verdict:** larger critical product basin and elementary strict interior continuation verified. Actual arbitrary-data hitting or bounded B_c remains open. Global regularity not claimed. Full J_E/A and ¾D3 untouched.
