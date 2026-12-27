# Final physical loop: Gronwall-compatible fresh amplitude allocation (R³)
26 December 2026. **A new proven source sector, not global regularity.** The actual goal is still the joint signed prefix of the original bJ_other+V_mixed,fresh+U_actual_unmatched. Preserve all earlier matching Q/P_H allocations, S_net≥Y and ¾D3. Full master and exact interface identities: COMPLETE-PHYSICAL-REGULARITY-LOOP-AUDIT.md (0e52c5b…), independent CORE audit 296d8006…. All norms and constants refer to R³ smooth prefixes; finite t<T*, fixed u0 and ν>0. For initial construction use smooth solenoidal H^s (s≥3), e.g. Clay smooth rapidly decaying class. Literal C∞∩L² alone need not imply Z0 or Y0 finite; see §6.

## 1. Sufficient weaker target: proven equivalence of final implication, not proof of premise
Start from verified preferred master
 S′+¾D3+Q_unused+I_transfer ≤ C0 S+B_known+R_rem,
 S=S_net≥Y≥0, R_rem=bJ_other+V_mixed,fresh+U_actual_unmatched.
Let C_B bound the signed primitive of B_known on each finite smooth prefix, not its total variation. Suppose the actual common signed residual satisfies
 ∫₀ᵗ R_rem ≤ C_R + ∫₀ᵗ g(s) S(s) ds
 with g≥0, ∫₀^T* g<∞ and constants uniform in t<T*, shells, number of reactivations. Then, integrating the master and dropping only nonnegative terms,
 S(t) ≤ S(0)+C_B+C_R+∫₀ᵗ (C0+g)S.
With C0≥0 enlarged if necessary, integral Gronwall gives sup S≤(S(0)+C_B+C_R)exp(C0T*+∫g) (choose prefactor nonnegative). Use the same integrated inequality to bound ¾∫D3. Neither ∫|R_rem| nor separate positive variations are required. No circular use of future S bound.
From finite energy ∫Z≤E0/ν and record weighted palinstrophy a=A/M², as explicitly shown in complete-loop note, ∫a≤1/(ν Z0)+Cν^−4∫Z. Thus g=C_*(Z+a) is genuinely integrable. This is a rigorously weaker sufficient target than bounded R_rem primitive alone; for a smooth finite extension both hold under the actual earlier integrability hypotheses. Its validity for arbitrary existing smooth history up to a potential first singular time remains unproved.
 From ∫D3<∞, Sobolev for |u|^{3/2} gives ∫||u||₉³≤Cν^−1∫D3. P=⟨u·∇u,Δu⟩ bounded by C||u||₉ Z^{1/3}A^{2/3} via Hölder 9,18/7,2 and interpolation ∇u L18/7; Young implies Z′+νA≤Cν^−2||u||₉³ Z. Gronwall bounds Z, energy bounds L², so standard H¹ local strong existence and unique continuation with positive lifespan depending only on ν and H¹ bound extend over T*. The contradiction to finite maximal time is entirely conditional on the displayed residual bound.

## 2. A new exact signed fresh-owner allocation
Only use the genuinely untouched matched full-h block G=Q/2+Hnet, Hnet=P_H−N_H. Earlier selections remain fixed, never re-use their positive response or reserve. Work on existing remaining actual θ_j≥0 on Rν<r_j<Rfar, kernel K_j=χ_jρ^−3≥0, disjoint ordered owner. As in a9389d41 and 41fd67a7, use the previously validated bound Hnet≥cO−C P_partner, O=r g_U+s g_V, P_partner=s g_U+r g_V, r=|U|,s=|V|, g_U=|G_U|². Set K=2C/c and orient r≤s (ties allocated once). Exact algebra:
 Hnet≥(c/2)O−C s g_U−C r g_V 1_{s≤Kr}.
Retain sign and own positive term; do not make P_H and N_H independent absolute charges. On selected fresh source one may retain Q/2 and cO/2 if desired but only once. The estimate does not change original matched density or physically move the mask.
Set a fixed normalization S_*>0 in units of S, σ=1+S/S_*≥1. Nothing assumes σ bounded close to T*. Let δ1,δ2>0 fixed, η_i=(r_j/Rfar)^δ_i, B_i=(Z+a)σ η_i. On each annulus define
 C_j=min(r_j^−1/2 √E, ||u||₃),
 L_G,j=[ B_1/(C_j(ZA)^{1/3}) ]^{3/2},
 T_E,j= E Z r_j^−3/B_2,
 T_Y,j=(Y Z r_j^−3/B_2)^{1/2},
 T_G,j=min(T_E,j,T_Y,j).
 Constants (2,3,K, Sobolev and kernel factors) are absorbed in fixed C_* of the resulting inequalities; equivalently include them in cutoffs. Define only on nonzero flow; E,Z,Y,A>0 then. Zero flow trivial. Source masks can be time-dependent and use S because no new stock differentiation occurs. Keep all earlier exact real boundaries unchanged. No change of θ_j in earlier estimates.

### Low endpoint bound from the actual cubic energy
As in the independent clipping audit 0983f439…, on R³
 ∫_{|u|≤L}|∇u|³≤2√3 L √(ZA).
Here is the proof: for scalar v use Lipschitz clipping T_L(v), integrate ∇T_L·|∇v|∇v by parts. Divergence expands to |∇v|Δv+(∇v)^TD²v∇v/|∇v|. Separate Cauchy and ||Δv||₂=||D²v||₂ bound by 2L||∇v||₂||D²v||₂. The vector norm inequality (Σ rows²)^{3/2}≤√3 Σ rows³ and Cauchy over components give stated constant (level sets handled by a.e. derivative zero; regularize zero gradient and spatial cutoff). The original pointwise constant 2 for divergence alone is NOT used.
Young and kernel scaling:
 ||K_j*|u|||₃≤C min(r_j^−1/2√E,||u||₃)=C C_j,
 from kernel L^{6/5} and L¹ respectively. For min(r,s)≤L, orientation r≤s, first negative cost has g_U on |U|≤L. In the only region where second cost needs paying, s≤Kr, so g_V confines to |V|≤KL. Hölder 3,3/2 with clipping yields
 ∫∫ K_j 1_{r≤s,min≤L} [s g_U+r g_V 1_{s≤Kr}]
 ≤C C_j (1+K^{2/3}) L^{2/3}(ZA)^{1/3}.
Use L=L_G,j then cost ≤C B_1. Opposite orientation at most doubles. Use only still-fresh θ_j and drop mask only in these nonnegative upper costs. Unlike previous bound, C_j uses actual ||u||₃, and allowance σ grows with the actual retained stock; this does not assume future bounded S.

### High endpoint tail bound from both actual energy and cubic stock
For any λ>0,
 || |u|1_{|u|≥λ} ||₁≤min(2E/λ,3Y/λ²).
This is pointwise multiplication of |u| by its own high-speed indicator, not a local bound on ∇u nor new dissipative expenditure. On max(r,s)≥T, first costly partner has speed s≥T; second is paid only when s≤Kr, hence r≥T/K. Kernel K_j L∞≤C r_j^−3, each other endpoint gradient integral ≤Z. Therefore
 ∫∫ K_j 1_{r≤s,max≥T}[s g_U+r g_V 1_{s≤Kr}]
 ≤C_K Z r_j^−3 min(E/T,Y/T²).
Use T=T_G,j. If T_G=T_E, energy bound gives ≤C B_2; if T_G=T_Y, cubic bound gives ≤C B_2. Both exact branches allowed, no maximum velocity assumed. Allocate high selector only after new low selector to avoid intersection. If high and low thresholds are compared with earlier thresholds, restrict to actual fresh owner, so previous proof receipts unchanged.
Sum over all such dyadic annuli inward from possibly moving Rfar: Ση_i≤C/(1−2^−δ_i) independently of t, shell count and reactivations. Thus full fresh combined selection contributes at most C_ν,c,C,δ (Z+a)σ to the original V_mixed,fresh source, retaining once the assigned Q/2 and possible cO/2. Integral bound exactly
 C∫(Z+a)+C/S_*∫(Z+a)S.
First finite independent of t, second suitable for Gronwall. No separate D3 consumed (all ¾D3 untouched), no stock moved, no new artificial interface. Constants depend on fixed initial profile units and chosen original coefficients, not temporal resolution or number of switches.

### Actual coverage and remainder (OPEN)
If L_G,j≥T_G,j, entire previously fresh matching owner on that shell belongs to low∪high. Otherwise the newly uncovered matching owner lies on
 L_G,j<min(r,s)≤max(r,s)<T_G,j
 in addition to ALL original ownership exclusions. This is a genuine rigorous expansion of the sufficient Gronwall-paid sectors, not proof of overlap or emptiness. In particular it narrows old lower/upper thresholds but not necessarily on every pair. Example admissible scalar scaling regime E,Y,S=O(1) positive, Z=M→∞, A=Z³,a=Z, r_j∼Z^−1, Rν∼Z^−2, Rfar fixed, δ1=δ2=1/3: C_j∼1, L_G∼Z^−1, T_E∼Z^{10/3}, T_Y∼Z^{5/3}, so no automatic overlap. This is abstract scale algebra, not a full NS witness or fixed-data divergence. Existing signed global group selection may be performed first on fresh θ only, then these masks. No previously absorbed positive group response recycled.
 Updated master with same coercive S:
 S′+¾D3+Q_unused,new+I_transfer ≤ (C0+C_*(Z+a)) S+B_known,new+ R_G,
 R_G=bJ_other−(νc0/3)Σ∫θ_G χ_jρ^−3(P_H−N_H)+U_actual_unmatched.
 The new B_known includes the finite C(Z+a) additive term and original receipts once, no extra dissipation. θ_G is surviving matching share after new exclusive selectors. If one keeps signed whole groups for joint compensation, preserve all still-available opposing signs before applying new sufficient bounds; this alternative is a one-sided estimate, no proof that whole joint source is positive. Other unmatched sources unchanged. The *original* target remains equivalent as a sufficient upper-bound route; the user asked to attack the joint signed source, and no separate bound on the other two terms is asserted.

## 3. Actual scalar telescope audit and limits of weighted exposure
J_other=F_lo′+F_hi′−V_mid−B_move−J_paid from original complete projected identity. The bounded F_hi endpoint, old moving receiver cost, and J_paid cannot pay an unbounded F_lo endpoint or unmatched V_mid. F_lo∈L^p_t, p<4/3 alone gives neither uniform endpoint nor a signed upper prefix ∫F_lo′. Switching time-slice masks would require retaining actual boundary jumps; it does not prove a new bound. Full scalar stock subtraction can erase coercivity exactly on compactly supported solenoidal initial fields (CORE 296d8006); full pressure-viscosity Hessian identity returns D3 and cannot be invoked while keeping ¾D3 unchanged.
A conditional direct estimate can use actual receiver multiplier constants (NOT assumed): if each T_j is bounded in both L³ and L^{3/2}, then for actual projected J_mid
 |J_mid|≤C Σ_j(||T_j||_{3→3}+||T_j||_{3/2→3/2}) Y^{2/3} √(ZA).
Indeed Dh(u)T_j u and T_j h each L^{3/2} bounded by those norms times ||u||₃², Leray(u×ω) is L³ bounded by C||u||₆||ω||₆≤C√(ZA). Consequently high-S slices can be controlled by gS if the actual multiplier sum and threshold fit; no automatic bound on the sum or remaining time. No such conditional estimate is spent as a closed sector in this master.

## 4. Why energy clocks and finite Lp exposure do not close this by themselves
One scalar consistency model, NOT a solution of NS, on [0,1):
 Z=M=z=(1−t)^−3/5, A=z³, a=z, E=E0−ν∫Z with E0>5ν/2, P=νA+Z′/2.
 The energy/enstrophy law and |P|≤(ν+.3)(ZA)^{3/4} hold. Take S=√z, finite ∫S^p for p<4/3 (even p<10/3), and ∫(Z+a)S=20. Yet S′=(3/10)(1−t)^−13/10 diverges in cumulative primitive, scaling like S^{1/3}√(ZA); artificial abstract equality R=S′+¾ with D3=1, C0=B=Q=I=0 defeats the weaker bound at the level of these scalar clocks alone. This is NOT a full NS configuration, no actual R_rem or same-history singularity claimed. It proves that these particular budget statements plus the abstract master and fresh mixed Hölder control do not logically force bounded S. The missing information is the actual signed NS coupling.
 
## 5. Causal W, full ownership and actual event
The exact gradient identities from complete-loop audit remain unchanged:
 L₂T=−δ(G²+Kp)=F, Γ=T:T/2, W=ν|∇_X T|²/2,
 L₂W=νΣ_i T_i:(∂_iF−J_i)−ν²|∇²_XT|²,
 D₂Γ=T:F+νΔ_XΓ−2W.
For actual pair density masks θ, pressure flux ∫k∂_Xiθ Tij∂_Xjδp does not vanish merely because full radial shell pressure cancels. Full critical Hessian uses common as well as relative gradients, plus mixed blocks. No direct identity that equates diagnostic Γ/W and original critical stock; no extra reserve derived from W lower cost. Identical-density partition boundary ∑A_i=0 exactly, different density ∑_{i<j}(f_i−f_j)(λ_j A_i−λ_i A_j), proof in complete-loop audit. 
Early W′ event at approximately .03316312 is numerical, not universal; actual component values from supplied dense replay show +pressure,.02201274; negative deformation −.00891276 and transport −.01309074, higher dissipation −.00014314, diffusion +.00013391. W′ approximately zero because signed sum cancels. Cause of transition requires D₂W′ and higher derivative signs over actual history, not merely these values. Independent signed jet run 51938625546 succeeded (8cd07a68…). Five actual event sample field+pair SHAs match prior dense replay, W′ discrepancy ≤2.92e−14, jet coefficient balance ≤1.26e−11. Linear roots dt and dt/2 .03316312551912217 and .03316312325973059; quadratic .033163122595361125 and .03316312257361909 (no certified Taylor remainder). At .033125 W″=+.3615918224: deform+.2778608893, pressure−.06143218957, commutator+.14514937889, diss−.00044149516, diffusion+.00045523892. W‴=−.1504628175: deform+.4084681154, pressure−.4746890609, commutator−.07992874909, diss−.00387052027, diffusion−.00044260263. This explains the sampled transition by positive change in deformation and commutator overcoming weakening pressure and small other terms; no universal sign. Stage .05→.30 51938490327 original lane valid; supposed half CLI step mistaken, correct half lane 51938719592 admitted with explicit dt=.000125; no false independent control. P4 exact carry separate, 51936784070.

## 6. Initial data precision and manuscript status
Smooth pointwise plus finite L² does not automatically supply finite initial Y or Z. Choose nonzero real solenoidal v∈C_c∞ in unit ball and disjoint centers x_n=3n e1, λ_n=2^n. u0(x)=Σ λ_n v(λ_n(x−x_n)) is smooth (locally finite), solenoidal, E=E(v)Σλ_n^−1<∞, but Z=Z(v)Σλ_n=∞ and Y=Y(v)Σ1=∞. No implication about blow-up; just shows the *initial* ledger as written needs finite H¹ and cubic stock, e.g. smooth rapidly decaying data for standard regularity formulation. Extending to literal C∞∩L² requires separate justification/initial smoothing, cannot assume it.
This is a mathematical partial manuscript that states the exact preferred master, proves the new allocations and conditional continuation, and identifies the original minimum uncovered sources. It is not a self-contained complete proof of all prior DRNAS receipts; those are explicitly referenced and a complete unified proof would still have to reproduce all original parameter-dependent allocation lemmas and close the above R_G from the full coupled dynamics. Independent CORE audit 9cbb22ad012eac18a56fbfc755974a66a2b1c3aa verified these cutoff formulas and non-overlap, and independently derived a direct high-S fresh Hessian estimate. Numerical reproductions support mechanisms only. No global smoothness assertion.