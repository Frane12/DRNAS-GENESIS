# Independent sharpened Osgood complement: geometric efficiency, critical product, and exact fast-sector reduction

26 Dec 2026. **DOKAZANO** actual source-only selected gates, instantaneous small-product continuation and a new conditional complementary fast-sector reduction. **OPEN** full fast complement and fixed-data uniform record closure. No global regularity claim. Preserve full J_E/A and ¾D3. Based on independent 4c45c35aef23cc877d8618b75c6caeb002b7b838 and actual source-only record ledger.

Use unforced incompressible R³ NS, ν>0, L_op=−Δ,N=−𝓟(u·∇u), U=||u||²,Z=||∇u||²,A=||L_opu||²,B=||∇L_opu||², P=<N,L_opu>, GA=<N,L_op²u>, p=P/Z,g=GA/A,Y=P−νA=Z′/2, m=A/Z,c=Z/U,γ=c/m,δ=1−γ,Δ=m−c,V=B/A−m, j=J_E/A=V+Δ²/m≥mδ². U′=−2νZ. M=running max Z, L=log(M/Z₀), μ_M=M′/M, ℛ={M′>0}, K_rec=UA/M². At arbitrary time distinguish K_inst=UA/Z²=m/c; on growing record K_rec=K_inst=K>1. Nonzero smooth finite energy R³ implies strict spectral Cauchy UA>Z²; zero field separate. No positive energy floor.

## 1. Exact signed normalized efficiency and geometric gate

Established full Bessel bound:
```
|p|≤ C_B √Z m^(3/4)√δ = D,
D = C_B Z^(1/2)m^(3/4)δ^(1/2).
```
Comes from ||N||≤C_B Z^(3/4)A^(1/4) and R1=(L_op−c)u⊥u, ||R1||²=Aδ, P=<N,R1>. At true record m=KZ/U, δ=1−1/K:
```
G_geom=mδ² K²/U²=Z K(K−1)²/U³;
D/Z=C_B G_geom^(1/4).
η=p/D ∈[−1,1], η_ν=νm/D>0, ε=η−η_ν.
h=Y/Z²=C_B G_geom^(1/4) ε,  η_ν=νK/[C_B U G_geom^(1/4)].
```
Here h=2H_norm, signed before selecting the growing record (h>0, ε>0 there). No assumption that η favorable or viscosity dominates. For positive nondecreasing ψ with reciprocal locally integrable and ∫₀∞ dℓ/ψ(ℓ)=∞, actual fresh record mask satisfying
```
[G_geom^(1/4) ε]_+ ≤ C ψ(L)
```
has finite transformed growth ∫_mask L′/ψ(L) ≤2C C_B ∫_mask Z≤2C C_B E0/ν. Osgood can use e.g. ψ=1+L or (1+L)log(e+L). This is source-only; full j untouched. The earlier criterion jK²/U²≤Cψ^4 implies a raw G_geom cap since j≥mδ², but the actual net efficiency gate can cover much larger G_geom if ε small. No universal attainment.

Orientation-independent stronger selected cap than raw Bessel alone:
```
[C_B G_geom^(1/4)−νK/U]_+≤Cψ(L).
```
If using prior independent tensor estimate ||S||∞≤(AB)^1/4/√(10π), pointwise |ω·Sω|≤√(2/3)|S||ω|² gives |p|≤(AB)^1/4/√(15π). Then source-only selector may take the exact min of these two caps (same actual numerator, no double spending):
```
[min(C_B G_geom^(1/4),(AB)^1/4/(Z√(15π)))−νK/U]_+≤Cψ(L).
```
This is not a universal improvement in every field and not a uniform B/C4 bound. Only actual assigned masks are paid; any overlap with earlier owners remains counted once.

## 2. Necessary critical product and invariant small-data threshold (all times)

At ANY time with Y>0 (not merely record), νm<p≤D. Square positive quantities:
```
δ > ν² sqrt(K_inst)/(C_B² sqrt(UZ)),
UZ > ν⁴ K_inst/(C_B⁴ δ²)
   = (ν⁴/C_B⁴) K_inst³/(K_inst−1)².
```
For K_inst>1, f(K)=K³/(K−1)² has derivative sign K−3, minimum 27/4 at K=3. Thus
```
Y>0 implies UZ>B_min=27ν⁴/(4 C_B⁴).
```
This is a critical-product smallness threshold from the already established Bessel envelope; consistent with standard energy-enstrophy small-data criterion. At instantaneous δ=0, P=<N,R1>=0 and Y=−νA≤0, no ratio used.

If at any actual time UZ≤B_min, the above strict implication forces Z′≤0 there. On boundary UZ=B_min for nonzero field,
(UZ)′=U Z′−2νZ²≤−2νZ²<0.
First-crossing invariance: after entering the closed small-product region one cannot cross upward (negative derivative at first boundary crossing on smooth trajectory). Therefore Z remains nonincreasing thereafter; uniform H¹ gives standard continuation. No proof every initial datum ever enters this region before hypothetical T*. On any finite-singular history this gate must be avoided at ALL times, hence UZ>B_min throughout. If U→0 at T*, then U(t)²=4ν∫_t^T* UZ ≥4νB_min(T*−t); this is only a necessary lower energy-rate bound, not nonextinction. At true records MU=UZ>B_min. Also δ²>ν⁴K/(C_B⁴ MU) at records, so δ can shrink as MU grows; not separated uniformly from zero. K may also grow. Neither inequality establishes energy floor or bounded shape.

## 3. Exact evolution of η and actual nonlinear alignment

Let a=A′/A=2(g−ν B/A), μ=Z′/Z=2(p−νm); actual N_t=B(v,u)+B(u,v), B(x,y)=−𝓟(x·∇y), v=u_t=N−νL_opu. Exact c′/c=μ+2νc,m′/m=a−μ, γ′/γ=2μ+2νc−a, δ′=−γ(2μ+2νc−a)=2γ(S_cen−ν(V−Δ)), S_cen=g−2p. Thus physical spectral spread evolution includes actual centered signed transfer, not pure dissipation.

On nondegenerate δ>0, D′/D=d=3a/4−μ/4+δ′/(2δ), and
```
η′=P′/(Z D)−η(μ+d),
η_ν′=η_ν[(a−μ)−d],
ε′=Y′/(Z D)−ε(μ+d).
```
Here P′ full material or projected time expression from earlier audit, Y′=P′−νA′, all true signs. Undivided normalization:
```
(D²)′=C_B² Zm^(3/2)[(3a/2−μ/2)δ+δ′].
```
For near-zero denominator retain actual P−νA or p−νm and D²; no uniform ratio derivative assumed. On R³ smooth nonzero δ>0 strictly on compact prefix, but not uniform as possible terminal time approached.

Actual geometric alignment:
```
R1_t=(L_op−c)N−νL_op R1−c′u,
(Aδ)′=2(GA−2cP)−2νJ_E,
P′=<N_t,R1>+<N,R1_t>.
```
The gradient equation follows <R1,u>=0 and ||∇R1||²=J_E. This is the EXISTING square, not a second credit. If ||N||,||R1||>0 define χ=<N,R1>/(||N||||R1||), ρ_N=||N||/(C_B Z^(3/4)A^(1/4))≤1. Then η=ρ_N χ. Full tangent alignment derivative
```
χ′=< (I−Nhat_unit⊗Nhat_unit) N_t/||N||, Rhat_unit>
   +<Nhat_unit, (I−Rhat_unit⊗Rhat_unit) R1_t/||R1||>
  =P′/(||N||||R1||)−χ[<N,N_t>/||N||²+(GA−2cP−νJ_E)/(Aδ)].
ρ_N′=<N,N_t>/(||N|| C_B Z^(3/4)A^(1/4))−ρ_N(3μ/4+a/4).
```
Unit vectors here in real L² Hilbert space, not Fourier ̂. The viscous decrease of denominator R1 can increase normalized χ; no generic anti-correlation or dissipation-induced loss of alignment. At vanishing N or R1, P=0 so no growing record, use unnormalized P. On active record ε>0 and μ_M=μ, h>0: d log h/dL=α−2, α=ZY′/(2Y²), while
```
d log ε/dL = α−2−(1/4)(d log G_geom/dL),
(log G_geom)′= μ_M + (1+2K/(K−1)) K′/K +6νc
```
along uninterrupted actual growing records. Across excursions keep actual threshold reentry jumps from previous BV trace; no global integration of this logarithmic ratio through zeros. Complement of combined η gate can have δ→0, η→0/weak alignment or small ε with growing weight; does NOT imply either geometric spread or fixed alignment separated from zero. These exact derivatives are not a uniform source bound.

## 4. New complementary fast-sector reduction without energy floor

Define critical product Bcrit(t)=M(t) U(t) (record M, not instantaneous Z off records). Exact
```
(log Bcrit)′=μ_M−2νc.
```
At true growing records, μ_M=2D ε>0 and
```
2νc/μ_M = η_ν/(K ε).
```
Off growing records μ_M=0; L constant. Integrate exact record-level law using monotone AC running record change of variable (first upcrossing t(ℓ), as earlier):
```
log Bcrit(t)−log(M0U0)
 = ∫₀^{L(t)} [1−η_ν/(K ε)]_rec dℓ
   −2ν∫_{nonrecord≤t} c ds.
```
No division off growing record. At every attained first upcrossing level ℓ>0, Bcrit(t(ℓ))≥B_min: even if L′(t(ℓ))=0 or a plateau begins there, L(s)<ℓ for all earlier s sufficiently close to that first upcrossing, so local AC and nonnegative L′ give actual growing-record times s_j↑t(ℓ) with L(s_j)→ℓ. At each s_j the strict instantaneous critical product holds; continuity of M,U gives the nonstrict endpoint lower. This applies also to the last attained positive level of a finite prefix. For ℓ>0 in growing record range, this yields
```
∫₀^ℓ [η_ν/(K ε)−1]_rec dℓ′ +2ν∫_{off≤t(ℓ)} c ds
 ≤ C0=log(M0U0/B_min).
```
If initial Bcrit already below threshold, small-product continuation resolves, no need this inequality. Otherwise C0≥0 fixed. No assumed floor for U or K bound.

Fix arbitrary σ>0. Partition true record levels into slow S={ε≤η_ν/[K(1+σ)]} and fast F={ε>η_ν/[K(1+σ)]}. These are actual disjoint level owners, threshold may vary/approach zero. On S the signed integrand η_ν/(Kε)−1≥σ; on F it is ≥−1 since η_ν>0. Let L_s(ℓ),L_f(ℓ) be their cumulative level measures, L_s+L_f=ℓ. Then
```
σ L_s(ℓ)+2ν∫off c ≤ C0+L_f(ℓ),
L_f(ℓ) ≥ [σ/(1+σ)]ℓ−C0/(1+σ).
```
This is true cumulative fast efficiency necessity, independent number of reentries. It does NOT claim all slow phases eventually turn fast; only signed proportion on unbounded record range. Off-record energy consumption helps necessity and is retained in original identity. If terminal time is inside incomplete plateau, evaluate at previous actual upcrossings, no artificial completion.

For nondecreasing ψ>0 (locally AC or BV reciprocal, Osgood divergent ∫dℓ/ψ as above), w=1/ψ nonincreasing. Stieltjes integration by parts on actual level counts:
```
∫₀^ℓ w dL_f = w(ℓ)L_f(ℓ) − ∫₀^ℓ L_f dw
 ≥ [σ/(1+σ)]∫₀^ℓ w(s)ds − [C0/(1+σ)] w(0).
```
Sign use dw≤0 and pointwise cumulative lower. For w continuous monotone no jump conventions needed (counts L_f continuous AC); standard right-continuous Stieltjes version also valid. Therefore if L were unbounded, fast sector transformed growth ∫_F dL/ψ(L) must diverge. **It suffices to control only fast complement by the actual source-only efficiency/Osgood gates**; slow sector need not be separately estimated. This is a genuine complementary reduction: given finite transformed growth on fast sector, slow cannot sustain unlimited records with the same fluid. No energy-floor assumption, no bounded K, no gradient debit, no assumption every phase exits, no forced reversal. Fast threshold may shrink if K large or η_ν small; not a fixed lower bound on alignment. It is not proof of finite growth on fast sector. All remaining fast masks where the actual net source gate fails still require a uniform upper primitive.

The triggering rate equivalently μ_M>2νc/(1+σ) on fast, ≤ on slow. Thus the product comparison is physical signed record-growth vs energy-loss competition, not new positive viscosity. On fast, h>ν/[U(1+σ)] (since μ_M=2Zh); if U→0, normalized h must accordingly be large. This is necessary actual dynamic growth, not universal contradiction.

**Status:** exact sharper geometric source and orientation-free min selectors, unconditional critical small-product invariant regime, actual efficiency and spread dynamics with degeneracies, and exact fast-only complementary reduction are proved. No proof remaining fast transformed growth is uniformly finite; full open HHHH dynamics not closed. No global regularity claim or double use of J_E/A and ¾D3.
