# GENESIS: signed p3 — moving band, late-block trace, B localization and homotopy gate

31.12.2026. Companion [independent CORE audit](MIDDLE_CORE_SIGNED_P3_PDF_COMPLETE_AUDIT.md). One full unforced R³ fluid, one energy ledger. ¾D₃ netaknuto. GLOBAL REGULARITY OPEN.

## A. Stronger late-block trace requirement (conditional on prior A trace/RF1)

At normalized units ν=1 for simplicity, let t_j first Z=R_j, R_j doubles, (8) holds and terminal trace u* satisfies \(\|u(t_j)-u_*\|_2≤C R_j^{-1/2}\), local ball lower \(\int_{B_r(x_*)}|u_*|²≥cr\), RF1 and upper bounds as in prior A. We use **same** trace and physical trajectory, not separately fabricated states.

Uniform weak L3 follows from RF1: dyadic \(\|P_{\le K}u\|_\infty≤CK,\ \|P_{>K}u\|_2²≤C/K\) with all scales (low RF1 and high gradient), select K∼amplitude λ. Same terminal trace bound by RF1. Thus \(m(\lambda)=|\{|u_*|>\lambda\}|≤C\lambda^{-3}\). Lower for large λ: choose r=β/λ, β small so that λ² |B_r|≪cr. Energy ≥c'/λ in B_r where |u*|>λ. Weak L3 gives ∫_E|u*|²≤C|E|^{1/3}, hence m(λ)≥c''λ^-3. 

Set \(F(a)=\frac13\int\min(|u_*|,a)^3\). Select \(a_j=C R_j\) with \(\|u(t_j)\|_\infty≤a_j\) from branch A. Cubic difference for two clipped magnitudes ≤ C|u−u*| times sum of clipped squares; weak L3 implies ∥min(|u|,a)∥4²≤C a^1/2. Strong L² trace error then \(\left|L_3(u(t_j))-F(a_j)\right|≤C\) uniformly j. Integrating layer-cake \(F(a_2)-F(a_1)=\int_{a_1}^{a_2}\lambda²m(\lambda)d\lambda\) between c log ratio and C log ratio. Restore ν:
\[
 c_A L-C_A\le [L_3(u(t_{j+L}))-L_3(u(t_j))]/ν³\le C_A L+C_A .
\tag{A1}
\]
Every sufficiently late complete block of L records, not only initial prefix. c_A>0 path-dependent. Hence C6 + directional price from CORE implies **signed** \(\nu^{-3}\int_{\text{block}}J_3≥(c_*+c_A)L-C_A\). ∫D≤C_A L in A from (8) and durations. For fixed enough small band/time error ε, ratio \(W/D≥1+(c_A−2ε)/C_A-o(1)\) on every increasingly long late block. If independently upper ≤1+o(1) on common blocks, contradiction. No uniformity across hypothetical paths, no conclusion outside stated A trace.

## A. Exact frozen band dynamics and moving-cut rub

In actual physical record, v_j=P_j u, P_j selects frequencies \(\kappa R_j/ν²<|k|≤N R_j/ν²\), fixed throughout interval. For q(v)=|v|v and canonical b(v) computed from full c(v), 
\[
(\partial_t+v_j·∇−νΔ)v_j=-b(v_j)+F_j,\quad
F_j=\Pi[c(v_j)-P_j c(u)] .
\]
Hence in scaled record U,V, viscosity1:
\[
\boxed{L_3(V)' +D(V)=J_3(V)+\langle q(V),F\rangle,\quad
F=(I-P)\Pi c(V)-P\Pi[c(U)-c(V)].}
\tag{A2}
\]
Self-out term retained even if V belongs band: q(V) generally not bandlimited. Cross \(c(U)-c(V)=(V·∇)w+(w·∇)V+(w·∇)w\), w=U−V; retain all three positions. Physical in/out of a term = positive/negative part of actual scalar〈q,V source〉 after common pairing, not arbitrary forcing. D(V) as physical p3 viscous, pressure self J3(V) not real P pressure. Difference to full J3 controlled separately by (9).

Under (8), \(\|c(U)-c(V)\|₂≤C(\sqrtκ+N^{-1})\). Low \(\|P≤κ c(U)\|₂≤κ\|U⊗U\|₂≤Cκ\), since c divergence and U4 bounded; high \(\|P>N c(U)\|₂≤N^{-1}\|\nabla c(U)\|₂≤CN^{-1}\). Thus \(\|F\|₂≤C(\sqrtκ+N^{-1})\) and |∫〈q(V),F〉|≤C_M(\sqrtκ+N^-1) per record. Same actual temporal returns.

Moving jump at t_j is 
\(\Delta_j=[L_3(v_j(t_j))-L_3(v_{j-1}(t_j))]/ν³\), j≥1.
At same field, rescaled U_{j+1}(0,y)= (1/2)U_j(h_j,y/2); hence jump equals moment difference with P_{2Λ} vs P_Λ at identical U_j endpoint. Exact total:
\[
W^{int}_n-D^{int}_n=
[L_3(v_{n-1}(t_n))-L_3(v_0(t_0))]/ν³
-\sum_{j=1}^{n-1}\Delta_j-\sum_{j=0}^{n-1}\int\langle q(V),F\rangle.
\tag{A3}
\]
Using same nodes, errors ≤O(ε n) (not claimed summable fixed band); for each fixed κ,N endpoints bounded (finite shells L3 sum O(1+log(N/κ))). A1 strict actual excess therefore **forces linear negative signed moving jumps** on sufficiently late long blocks, after choosing errors small relative to c_A. Cannot drop jumps by endpoint telescoping or assume harmless fixed cutoff. This is the first missing upper bound: dynamic exclusion of persistent negative jump plus signed leakage. 

### Locate the loss in terminal low octaves

In j unit at t_j write k=κ/2 (old lower), M>2 and Mk<1 fixed. w=P_(k,2k]U,a=P_(2k,Mk]U,z=P_(Mk,N/2]U. Mixed L3 difference from w and distant z bounded \(C\int|w||z|(|a|+|w|+|z|)≤CM^{-1/2}\) by ∥w∥∞≤Ck, ∥a∥₂,∥w∥₂≤Ck^-1/2, ∥z∥₂≤C(Mk)^-1/2. Top new band contribution O(Cκ N^-5/2) by H³; lower finite bands actual vs terminal scaled ∥U−U*∥₂≤C and L4²≤C(Mk)^1/2 yield
\[
\Delta_j=
L_3(P_{(2k,Mk]}U_j^*)-L_3(P_{(k,Mk]}U_j^*)
+O(M^{-1/2}+\sqrt{Mk}+C_\kappa N^{-5/2}).
\tag{A4}
\]
All use same u*. Choose M large, κ small then N large. No dynamic sign proven yet.

**STATIC CORE countertest** to any sign argument based only on these trace constraints. \(F(x)=a\times x/|x|²\), nonzero a, homogeneous −1, div-free; \(u_*=\chi(|x|)F\) compact radial cutoff χ=1 near origin, L², mass in small ball ∝r, RF1 (Fourier F∝−i a×ξ/|ξ|³, cutoff-difference gradient L²). Exact band \(P_{(1,M]}F=F(x)[j_0(r)-j_0(Mr)]\), spherical j0=sin r/r (angular j1 integral primitive −j0). Moment \(B_M=c_a\int_0^\infty|j_0(r)-j_0(Mr)|³ dr/r\). Scale invariance gives \(L_3(P_{(2,M]}F)=B_{M/2}\); set s=Mr, difference dominated O(s²) near0, O(s^-1) tail, tends ∫[|1-j0(s)|³−|1-j0(s/2)|³]ds/s=log2, times c_a. Hence negative jump for large fixed M. Cutoff u* at increasingly high scales approximates F within any fixed band in L³ via ∇[(χ(x/K)−1)F] L²=O(K^-1/2) and Bernstein. This trace-shape counterexample is **not a true singular NS solution**; shows RF1+annulus geometry alone doesn't exclude linear loss. Need evolution restriction, not extra algebraic sign.

## B. Signed first probe, actual low/high cutoffs and directional price (all clocks)

Notation Z=R_j first records, m_j=∫_I Z, \(X_j=R_jm_j/ν³\) prior clock (not instantaneous X=2Z). True \(\int\Delta u²≤Cν^{-4} R_j²m_j\) from enstrophy inequality on full record (Z≤2R_j; endpoint difference signed). Agmon gives \(B_j^+≤Cν^{-1}\sqrt{\int Z\int\Delta u²}≤C X_j\). Therefore Eq(7) first-probe leakage sum ≤π²/6 by τ_j=(1+j)^−4/(1+C X_j), even unbounded/oscillatory B and varying terminals. Overall signed pressure work survives this choice; total inverse Gram action not bounded.

Actual q=|u|u, b Fourier pairing. Sharp low cutoff \(\|P≤K q\|₃≤C K²\|q\|₁≤CE0 K²\) by inverse HY and compact ξ-ball volume (no sharp Lp multiplier); \(\|b\|_{3/2}≤CZ\) by Q Lp and Sobolev. ∫|J_low|≤CE0 K_j²m_j. Since ∑m_j<∞, choose K_j→∞ slowly with ∑K_j²m_j<∞, or per record K_j²=εν³/(CE0m_j). High: ∥P>H q∥₂≤H^-1∥∇q∥₂≤2H^-1√(u∞ D), ∥b∥2≤u∞√(2Z). Young and common p3 D gives
\[
\int|J_{high}|≤ην\int D+
\frac{C}{ην H_j²}\int u∞³ Z≤ην\int D+
\frac{Cν³}{η}X_j(R_j/(ν² H_j))².
\]
Use past local H1 smoothing on scale ν³/R_j² (enstrophy below next record on whole past elapsed window) \(\sup_{I_j}u∞≤CR_j/ν\) for late j, and B_j^+ bound. Pick \(H_j=(R_j/ν²)\sqrt{C X_j/(ηε)}\). Then middle **q,b signed** pairing cumulative ≥(1−η)c*n−2ε n−O(1) (or subtract summable low loss), using full p3 balance, one D once. This is localization of actual contraction, not band self of u; H_j may grow in B; no fixed relative band universal claim.

Additional directional price from D=2Dm+Ddir and Dparallel≤2Ddir. On full prefix c*n−O(1)≤C√[(∫||u||₃² Dm/ν⁴)(∫Ddir/ν²)] by (4) and time Cauchy. Let M_j=max(1,X_0,...,X_j). Actual passive U pressure Duhamel \(\|b\|_{3/2}≤CZ\). Solenoidal drift heat smoothing by Nash gives L^{3/2}→L4 time exponent5/8, →L2 exponent1/4 (integrated ordinary source). Bathtub for each source record with caps Z≤2R_i and mass m_i bounds source L4≤Cν^(.5)R_i^(.25)M_j^(.375), L2≤Cν² R_i^(-.5)M_j^(.75). Split at R_i≈νλ (geometric series), Chebyshev older L4 and younger L2 plus initial passive L3 contraction imply \(|\{|u|>\lambda\}|≤Cν³ M_j^{3/2}\lambda^{-3}\). Energy low levels and u∞≤CR_j/ν high levels give ||u||3²≤Cν²M_j(1+j)^{2/3}. ∫Dm≤Cν² X_j. Thus
\[
\nu^{-2}\int_{0}^{t_n}D_{\rm dir}\ge c n²/\sum_{j<n}(1+j)^{2/3}M_j X_j .
\]
If \(X_j≤C(1+j)^\alpha,\alpha<1/6\) (includes genuinely unbounded B), extra divergent directional price ≥c n^{1/3−2α}. Full signed p3 necessary lower adds it once. Still no contradiction without independent upper.

Material zone B subset with strong terminal kinetic trace: actual full projected F=−Πc, ∥F∥3/2≤CZ, heat source L² ≤Cν^-1/4 R_i^1/4 m_i^3/4 = Cν² R_i^-1/2 X_i^3/4 by same bathtub. If \(\sum_i R_i^{-1/2}X_i^{3/4}<∞\), source tails vanish uniformly to T*, old finite sources converge strongly by heat continuity, hence ΔE=0. Covers unbounded B clocks (e.g. geometric growth slower than R_i^{2/3}). (13) therefore excludes C_i≥c M_i at K_i=O(√M_i) in this subset, but not all B or all scales.

## NEMESIS actual periodic snapshots and moving switch

[Reproduction + all controls](p3_signed_band_nemesis/README.md), commit ded363b75ae49fbd028b0c330c6dc186712fff3e. Independent 2D3C full periodic h=Ae^-νt(siny,sinx), θ actual advection-diffusion, three Fourier Galerkin resolutions/steps, all checked low/mid bands below numerical truncation. Four band [0,1.05],(.8,2.2],(1.01,3.8],[0,4.2] fixed integrated residual fine ≤6.13e−7 (gradient), coarser 1.73e−4→9.98e−6→6.13e−7. Cross changes signs (e.g. −4.787 to+.8029); self term also changes signs, at t0 .8,2.2 self −.78552116 and cross+.80290415 nearly cancel. Actual switch t=.5 doubling both endpoints jumps +3.18428535,−6.21195146,−2.32075491,+.44957911. Omitting jumps order-one defect; inclusion exact Laplacian p3 form residual −6.21e−8,+1.04e−7,−4.22e−8,+9.60e−7; scalar gradient quadrature cusp remains REFINE −2.22e−5. No interval cert, no A/B record or continuum proof, never autonomous solve band.

## DOT_upute.pdf: homotopy program — valid conditional, improve to p3

Read all 3 pages. For arbitrary compact smooth solenoidal target U0, path \(u_0^\epsilon=\Pi[((1-\epsilon)h+\epsilon U_h,U_3)(x_h,\epsilon x_3)]\), h fixed horizontally solenoidal, ε=1 exactly U0. Distance from R1 reference ≤C ε^{2/3}∥Uh−h∥3; latest all-time R1 class ⇒ small ε0 regular. Continuous H^s on [ε0,1] by dilation/Π; each regular parameter open by stable finite continuation to strict p3 small basin and ensuing globality. Closedness remains missing; compactness of initial family no uniform future cap. 

**Explicit common safe horizon:** \(E_\max=\sup E(u0^\epsilon)\). Improved conservative R=7.36796. By interpolation ∥u∥3≤(2Emax)^1/4 S^1/2 X^1/4; choose \(X_{\rm safe}=(Rν/2)^4/[(2E_\max)S²]\) (zero trivial). \(T_{\rm safe}>E_\max/(ν X_{\rm safe})\); a regular path until T_safe must have X<Xsafe at some time (ordinary energy), hence p3 basin invariant and at common deadline ∥u∥3≤Rν/2. Quantitative openness via exact reference V=regular member, eV=0, A1: initial L3 difference <(Rν/4)exp(−C_m∫_0^{T_safe}∥∇V∥∞) stays small relative throughout, safe handoff. No uniform lower radius near critical parameter without extra bound. 

**Prefer weaker signed p3 gate** to proposed p4 one: prove uniform over regular member prefixes on compact parameter interval 
\[
\int_0^T J_3≤\theta\nu\int_0^T D+C_1+C_2\int_0^T X L_3,\quad 0≤\theta<1.
\tag{H1}
\]
Then exact p3 balance and energy Gronwall yield uniform L3≤(sup L3(0)+C1)e^{C2 Emax/ν}, and uniform ∫D (use that bound and ordinary energy). (5) gives uniform H1 continuation through T_safe, continuous dependence passes to first critical parameter and further. More simply uniform finite ∫J3 suffices by C6. H1 is not derived; it is the real missing uniform signed cap. G4 (terminal-free direct Gram rate) was already proven on main; no duplicate result. Homotopy organizes target but does not reduce Clay difficulty by assumption. 

**OPEN:** A moving low-trace budget and B middle signed contraction; homotopy uniform signed p3 H1. Nothing claims universal regularity. ¾D₃ netaknuto.
