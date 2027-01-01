# Concentration-radius clock: exact full-flow dynamics, dissipation and pressure renewal

2027-01-01. Scope: smooth finite-energy unforced incompressible NS on R³, ν>0; every equality on a regular prefix. User's DRNAS_Vrijeme_reorganizacije(1).pdf, equations (1)–(14), independently audited by CORE; full-stress supplement DRNAS_A_puni_tenzor_kumulativni_test(1).md. Related main: f069e14d, b320535f. GLOBAL REGULARITY OPEN. ¾D₃ untouched.

## CORE — independent audit of PDF

Set Z=||∇u||₂²/2=||S||₂², B=||∇S||₂², a=2^19ν³, P=∫ω·Sω=−4∫det S, Z'=P−2νB. The Hessian cancels only in the global strain energy, not local material evolution. Yukawa duality + sharp Young: ||G_μ||_{3/2}=2^(-4/3) 2/(3μ), Young constant (3/4)^(3/2), optimizing μ=||∇f||₂/||f||₂ gives ||f||₃²≤sqrt(3)/2^(7/3)||f||₂||∇f||₂. The tracefree determinant inequality |det S|≤|S|³/(3sqrt(6)) gives |P|≤C_P Z^(3/4)B^(3/4), C_P=1/(4·3^(3/4)). Maximizing over the *actual* B gives Z'≤Z³/a. First-hit records R_j=2^j R_0, I_j=[t_j,t_{j+1}], m_j=∫_I Z, d_j=|I_j| obey
  196608 ν³/R_j²=3a/(8R_j²) ≤d_j≤m_j/(2R_j)+m_j²/(2a)≤3m_j²/(2a).
Indeed Z(t)≥[1/(4R_j²)+2(t_{j+1}−t)/a]^(-1/2), even through returns. Hence sum sqrt(d_j)≤sqrt(3)/(2048ν^(5/2)) [E(t_0)−E(t_N)]. On an infinite sequence T=lim t_j finite, T−t_j≥a/(2R_j²), T−t_j≤(E(t_j)−E_*)²/(8aν²), R_j(E(t_j)−E_*)≥2^20ν⁴.

For q_*=(2aνB/(3Z³))^(1/4), s=P/(C_P Z^(3/4)B^(3/4)), exact nonnegative defect
  D_clock=(q_*−1)²(3q_*²+2q_*+1)+4(1−s)q_*³=1−aZ'/Z³.
Thus not only d_j=3a/(8R_j²)+∫D_clock, but the **same** kinetic budget gives m_j=a/(2R_j)+∫Z D_clock. In A, X_j=R_jm_j/ν³≤M implies ∫Z D_clock/m_j≤1−2^18/M, and η_j=m_j^(-1)∫Z(s_+)^4≥2^18/M. These are constraints on actual efficiency, not extra independent energy charges. Both return signs retained.

Independent local estimate audit: use φ(y)=(1+|y|²)^(-5/4), w(x)=φ((x−z)/r), scaled G=∇_y v=(r²/ν)∇u. Weight φ∈A_{3/2} (power −5/2 lies strictly between −3 and 3/2), translation uniform. Weighted double Riesz pressure bound is valid for the full Poisson source tr(G²). On unit cubes H¹→L⁴, ||G||₂ locally≤C sqrt(M_r); for drift subtract mean v over moving unit ball, Poincare chain bounds ||(v−z')/(1+dist)||₂ locally by C sqrt(M_r). The weighted transport, G² and pressure terms are bounded by C sqrt(M_r)(F+J) with J=∫φ|∇G|². This closes the small M_r bootstrap and global differentiated gradient estimates (11), with all pressure included. Eq (8),(12) are valid: for sufficiently small universal fixed ε, M_{r_j}(t_j)=ε² implies d_j≥c r_j²/ν and, for first hits j≥1, m_j≥c R_j r_j²/ν. Therefore ∑R_j r_j²<∞. No assumption Z≥R_j throughout a record.

Eq (13),(14): [Egamberganov–Yao, Theorem 1.4](https://arxiv.org/html/2512.13456v1) genuinely supplies unbounded L² vorticity along a global smooth axisymmetric Euler evolution with no swirl, finite energy, compact smooth odd nonnegative-upper vorticity away from axis and finite vertical moment. Finite-time H⁴ inviscid-limit estimate at chosen finite T for small μ gives arbitrarily many **finite** records on global no-swirl NS paths ([Gallay–Šverák](https://arxiv.org/abs/1510.01036)). Scaling u=νλV(λx,νλ²t) gives Z=ν²λ Z_V and E=ν² E_V/λ; preserves record first hits. Low-frequency solenoidal axisymmetric packet sqrt(D)δ^(3/2)g(δx) has energy D and ∇H³=O(sqrt(D)δ). Difference estimate for ∇H³ valid using ||h||∞≤C(||∇h||₂+||∇²h||₂). Uniform C¹ convergence of enstrophy, regular transverse first hit and IVT in D produce exact target E for ER/ν⁴≥C0, no reset. Distinct data may be used for each finite test, not one infinite path. Constants in all (1)–(14) checked independently; optimality of 196608 is not proved.

## 1. Exact radius dynamics including degenerate active maxima

F(t,r,z)=r/ν²∫w|A|², A=∇u, M_r=max_z F. Let M_{r(t)}(t)=ε². For each nonzero state M_r is continuous, strictly increasing from 0 to infinity. For λ≤1, M_{λr}≤λ M_r, and
  r∂_r F=(r/ν²)∫w|A|²[1+(5/2)|y|²/(1+|y|²)], y=(x−z)/r.
Thus 1≤r F_r/F≤7/2. For any compact smooth prefix, r(t) locally Lipschitz: the convolution vanishes as |z|→∞, uniformly on compact (t,r) sets by tightness of L² gradients. Active centers form compact nonempty sets. F_t,F_r are uniform continuous on relevant compact sets, and strict radial slope bounds the root displacement. At a differentiability time of r(t), each active z satisfies F(t,r(t),z)=ε² and F(s,r(s),z)≤ε² for all nearby s. Differentiating gives F_t+r'F_r=0 simultaneously for *all* active z; no differentiable selection is needed. At any smooth time, one-sided slopes exist:
 r'_+=min_active(−F_t/F_r), r'_−=max_active(−F_t/F_r).
Proof: directional envelope expansion on compact active set gives max of F_t+d F_r for right direction, min for left; unique root by positive F_r. This handles both crossing and degenerate maxima. A measurable active center can be selected on every compact prefix. Every active center has ∇_zF=0 and Δ_zF≤0.

K(t)=log(r(t_1)/r(t)), H=∇²p, q=tr A²=−Δp. Let D=rF_r, ε²≤D≤(7/2)ε². The full actual generator is K'=N+T+P_c−V, where
 N=−2r/(ν²D)∫w A:A²,
 T=r/(ν²D)∫(u−c)·∇w |A|²,
 P_c=−2r/(ν²D)∫w A:H,
 V=r/(νD)[2∫w|∇A|²−∫Δw|A|²].
Here c is ANY constant vector (e.g. actual local mean velocity); subtracting it changes nothing because ∇_zF=0. **V≥0** at every active maximum, not merely integrated over a cycle. The trace H=-q/3 I+H^o stays dictated by full q; its contraction with A vanishes because tr A=0. No pressure trace assumption. At all differentiability times the total is common to every active center, although individual components can differ. This is a genuine physical concentration clock, not a velocity norm proxy. It includes expansion, stalls and recurrence.

In scaled units F=ε², J=∫w|∇G|², N+T+P_c (before dividing by D and converting time) ≤ C ε(F+J). Since Δ_zF≤0, exact K'≤(ν/r²)[Cε F−(2−Cε)J]/D. For the sufficiently small ε of the PDF, K'≤Cεν/r². Consequently (r²)'≥−2Cεν a.e.; on any regular prefix r(t)²−r(s)²≥−2Cεν(t−s). Shrinking the radius by a fixed factor takes time of order r²/ν. A nonzero radius cannot shrink by an arbitrary jump at a change of active core. If infinite enstrophy doublings occur, r(t_j)→0 by energy, so r(t)²≤2Cεν(T−t). This is compatible with finite-time collapse and is not a proof of divergence.

## 2. A: independent strictly positive viscous *concentration* cost

Assume only A: X_j≤M on a hypothetical infinite record history. First hits give Z≤2R_j throughout I_j; energy and the audited backward integral give T−t_j≤C(M)ν³/R_j². The radius rate above implies
  ε² ν²/(4R_j) ≤r(t)≤C_r(M,ε)ν²/R_j (t∈I_j).
In normalized radius-one variables, F=ε² and global ||G||₂²=2rZ/ν²≤N_M. There is a strictly positive lower bound J≥j_M>0 *on every such time*, including all returns: choose L with φ(L)N_M<ε²/2 so ∫_{B_L}|G|²≥ε²/2. Choose L'>L with (L/L')³ N_M<ε²/8. The constant mean of G on B_{L'} has ||mean||²_{L²(B_L)}<ε²/8, so ||G−mean||²_{L²(B_{L'})}≥ε²/8 by triangle inequality. Ball Poincare gives ∫_{B_{L'}}|∇G|²≥c ε²/(L')². Multiply by φ(L') to get j_M. No fixed material center needed.

Hence V≥(2ν/r²) j_M/[(7/2)ε²]. With d_j≥196608ν³/R_j² and upper r, ∫_{I_j}V≥δ_M>0, uniformly on every record. Thus across consecutive L completed records
  ∫(N+T+P_c) = log[r(t_j)/r(t_{j+L})]+∫V
                 ≥ L(log 2+δ_M)−O_M(1).
This is a strict necessary average source cost for actual concentration, on precisely the same signed path. It does NOT prove the source cannot renew. V is the same viscosity, not a new loss added to the energy ledger. A would be excluded by an independent upper mean strictly below log2+δ_M; merely bounding the source by O_M(L) does not suffice.

## 3. B: exact block deficit required

Set b_j=K_j−j log2/2. R_j r_j²=R_0 r_1² exp(−2b_j). Sum finite yields on every advancing block
  (1/J)∑_{j=J}^{2J−1}b_j ≥ (log J)/2 + (1/2)log[R_0 r_1² / ∑_{j=J}^{2J−1}R_jr_j²].
The extra term tends to +∞. The requested upper bound on an unbounded sequence would contradict this. More explicitly
 (1/J)∑ b_j=K_J−(3J−1)log2/4 +∑_{i=J}^{2J−2}(2J−1−i)/J ∫_{I_i}(N+T+P_c−V).
This is the actual signed physical quantity to bound. No discarding expensive histories. Hölder with φ^(3/2) integrable and Sobolev gives ε²≤Cr_j³||∇²u(t_j)||₂²/ν², hence ∑ R_j/||∇²u(t_j)||₂^(4/3)<∞. A sufficient but unproved alternative upper is suitable logarithmic mean of endpoint palinstrophy/R_j^(3/2); ordinary past smoothing only supplies much larger O(R_j³/ν⁴).

Countertest to static universal larger radius: scale a legal exact-energy globally regular finite first-hit example of PDF (13),(14). M_r scales exactly to M_{λr} of the base solution. Slow packet tuning converges uniformly in M_r on compact radii by gradient L² stability. For arbitrary large R with fixed E and ν, first-hit r~ν²/R remains possible. Therefore instantaneous E,R and first-hit sign cannot imply a lower r~R^(-1/2). This is not a counterexample to infinite same-fluid block bound. Scalar-only countermodel: ν=R0=1, R_j=2^j, r_j~[R_j(j+2)log²(j+2)]^(-1/2), m_j~[(j+2)log²(j+2)]^(-1), d_j=(log2)m_j/R_j. Exponential interpolation of Z between records has required first hits, all energy and growth-clock inequalities for sufficiently late j (choose constants), X_j→∞ and b_j−(log j)/2~loglog j. Such a scalar profile is NOT an NS field. It shows a new dynamical ingredient is necessary.

## 4. Nonlocal pressure: remove genuinely far donors without removing the fluid

For a fixed receiver x, use canonical Newtonian kernel G_N=1/(4π|x|), q=tr A². A cutoff in the actual stress T=u⊗u (per receiver) produces pressure Hessian at x by integrating ∂_{abij}G_N(x−y) against masked stress; the complementary mask contains all omitted terms. Source farther than d gives |H_far|≤C E_0/d⁵ by b320535f. No absolute force claim, separation is genuine and mask derivatives are in the distributional source. A cutoff in actual q instead gives |H_far|≤CZ/d³, trace entirely in near term. These are distinct exact attribution choices, never add their bounds as independent energy.

For the FULL weight w (not L¹, but L²), ∫w|A|≤||φ||₂ r^(3/2)√(2Z). Taking stress separation d(t)≥sqrt(ℓ_* r(t)) with fixed physical ℓ_*>0, the far pressure contribution to K' obeys
 |P_c,far|≤C E_0 r^(5/2)√Z/(ν² ε² d⁵)≤C E_0√Z/(ν² ε² ℓ_*^(5/2)).
Thus ∫_{t_1}^T |P_c,far|<∞ on any hypothetical finite-time sequence, by ∫Z finite. This works in A and B including actual changing maximum. A fixed distant donor cannot maintain divergent direct contraction via its Hessian; even the cutoff distance sqrt(ℓ_*r) shrinks. It says nothing about historical influence through the current A.

In A, using the q kernel and d=Λr, P_c,far≤C r^(-1/2) Z^(3/2)/(ν² ε² Λ³)≤C_M R_j²/(ν³ Λ³). Whole-record cost≤C_M Λ^-3; choose Λ_j=(1+j)^β, β>1/3 for absolute summability with d_j→0. For B and general r(t) the same pointwise q estimate is only a scale-dependent cap; no uniform relative Λ bound claimed. A further exact local q estimate at instantaneous radius threshold: since M_r≤ε² at every center, q L¹ against φ around any receiver≤ε²ν²/r. For source distance≥Lr, |D²p_far|≤C ε²ν² r^(-4)L^(-1/2) (kernel decays as distance^-3 vs weight decay distance^-5/2). For sources outside center ball B_{2Lr}, recipients in B_{Lr}, same. Relative far-gradient variation small on radius-r neighborhood; constant acceleration must not be equated to Hessian. On disjoint initial c r_j²/ν windows with M≤4ε², local compact receiver contractions of far-source q are O(ε³ L_j^-1/2) in normalized variables, summable for L_j=(1+j)^4; actual d_j=L_jr_j→0 by (12). Rest of B records retained.

## 5. All four material zones, one stress and one pressure

Material marker m(t,x)=m0(X_flow^-1(t,x)) with D_t m=0, spatial activity mask b; χ=(mb,m(1−b),(1−m)b,(1−m)(1−b)), sum 1. Set W_a=wχ_a, T_b=χ_b u⊗u, q_b=divdiv T_b (full mask derivatives), p_b=(-Δ)^-1 q_b; sum q_b=q and p_b=p. The exact receiver current f_a=−divdiv(W_a A)=−A:∇²W_a−∆u·∇W_a. Then −∫w A:H=∑_{a,b}⟨p_b,f_a⟩. There are 16 signed entries, not 4 independent energies. For a fixed r,z with time-dependent masks,
 (ν²/r)∂t F_a=∫[w D_tχ_a+χ_a u·∇w+νΔW_a]|A|²
 −2∫W_a[A:A²+ν|∇A|²]+2∑_b⟨p_b,f_a⟩.
For actually moving r,z add r'/r F_a and weight material derivative change [(u−z')/r−(r'/r)y]·∇φ. If active center jumps, use instantaneous exact summed clock (Section 1), not fictitious derivative of a discontinuous partition. All recruitment and boundary terms sum to full ledger. Diffusive flux ΔW_a keeps cross terms 2∇w·∇χ_a+wΔχ_a.

Donor renewal:
 ∂t T_b=−u·∇T_b+(D_tχ_b)T−χ_b(u⊗∇p+∇p⊗u)+νχ_b ΔT−2νχ_b∑_k ∂_k u⊗∂_k u.
Thus ∂t p_b=(-Δ)^-1 divdiv(∂tT_b), including actual full pressure and migration. Kinetic E_b'=∫e D_tχ_b+∫p u·∇χ_b+ν∫eΔχ_b−ν∫χ_b|A|², e=|u|²/2. Summed E'=-2νZ. Zone energy is stock; not an independent fresh source every interval. Source pressure can change sign without consuming stock directly. This is the unresolved near-donor replacement/regeneration mechanism.

## 6. Link with full stress and helicity (new supplement)

On each A record use true NS scale ℓ_j=ν²/R_j, h_j=ν³/R_j², U=ℓ_j u/ν. For signed radius pressure integral use receiver g=(2 r̃/D) f, f=−divdiv(w ∇U), r̃=r/ℓ_j, over the actual dimensionless intervals (joint Hilbert space). P_blk=∫⟨p̃,g⟩ is exactly ∫P_c dt. Let K_blk=∫⟨|U|²,g⟩, F_test=∫||g||². Full orthogonal stress split from f069e14d yields
  [P_blk²+(P_blk+K_blk)²/2]/F_test + 2 A_prod²/D_eff,X + Plane_dev + Res ≤ Credit,
where Credit=∫||U||₄⁴, A_prod=∫α̃, and C=(-Δ)^-1 curl N_NS, α̃=production/X̃. As shown in uploaded full-stress note and checked algebraically, C⊥w_v, curl w_v for w_v=Ω/√X̃ by nonlinear kinetic and helicity neutrality. d_eff is d projected off their span (d⊥w_v already), D_eff,X=∫||d_eff||²/X̃. This replaces D_X without changing ν-normalized ⟨C,d⟩; degenerate denominator implies zero pairing. The same full stress must support actual enstrophy growth and pressure contraction, but physical radius transport T is a distinct signed term, not identical to C transport allocation. The trace component p+|U|² retained; the supplement's positive trace bound uses PSD test (∆φ_log)I−∇²φ_log, φ_log=log(1+|x−y|²)/2, whose radial/tangential eigenvalues are 2/(1+s²),2/(1+s²)² and ||∆φ_log||₂²=5π²/2. Its A good-set bound constrains this SAME credit, not a second energy sink. No independent bound of the total N+T+P_c below log2+δ_M has been proved. Keep signed channels, no premature modulus.

## Status and next physical question

DOKAZANO: minimum time, concentration energy ledger, exact nonsmooth-radius active envelope, viscous sign at every active maximum, positive A viscous concentration cost, absolute summability of genuinely far direct pressure work, shared signed 16-channel true-fluid ledger, exact spectral/helicity allocation.
UVJETNO: A/B exclusion from a strictly stronger independent cumulative bound. Physical far-source removal does not remove historical geometric effect; near multi-zone renewal still possible pointwise.
NUMERIČKI: see separately archived NEMESIS controls; finite periodic paths cannot certify R³. Uploaded full-stress supplement's 96/80/etc measurements not rerun here.
OTVORENO: Can near pressure, relative transport and strain of the SAME fluid jointly maintain necessary positive concentration production over successive rescalings, despite actual viscous loss? This is now a precise physical generator, not the same question recast as separate arbitrary costs. No infinite continuation or singular solution has been constructed. GLOBAL REGULARITY OPEN.
