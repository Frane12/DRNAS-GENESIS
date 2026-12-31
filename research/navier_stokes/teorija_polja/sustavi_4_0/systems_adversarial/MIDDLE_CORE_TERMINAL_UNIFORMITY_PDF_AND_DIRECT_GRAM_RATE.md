# CORE: uniformnost.pdf — terminalni spektar, stvarni singularni kriterij i trenutni Gram

31.12.2026. Neovisni analitički audit svih 8 stranica dostavljenog PDF-a uniformnost.pdf (nastavak 2ad7829c). [Spektralni rep](MIDDLE_CORE_PRESSURE_GRAM_SPECTRAL_TAIL_ANALYTIC_FRAME.md), [materijalni frame](MIDDLE_CORE_MATERIAL_GRAM_FRAME_PRESSURE_HESSIAN.md). GLOBAL REGULARITY općenito OPEN. ¾D₃ netaknuto.

## 1. DOKAZANO: čak hipotetski singularni prefiks ima ∫u∞ konačan

Za finite T0 i regularni u na [0,T0), X=∥∇u∥₂², Y=∥Δu∥₂², ordinary energy ∫ X finite. T³ subtract constant mean, transport mean skew. Standard enstrophy Young:
\(X'+νY≤C_\nu X^3\) (∥∇u∥2,3 interpolation). Divide by (1+X)²:
\[
-\frac{d}{dt}\frac1{1+X}+\nu Y/(1+X)^2\le C_\nu X .
\]
Integrate: ∫Y/(1+X)² finite uniform over prefixes. Agmon (R³/mean-free T³) ∥u∥∞≤C X^{1/4}Y^{1/4}, and Holder
\[
H=\int_0^{T_0}\|u\|_\infty\,dt
\le C(\int_0^{T_0}(1+X))^{3/4}(\int_0^{T_0}Y/(1+X)^2)^{1/4}+T_0|\bar u|<∞ .
\]
This is L¹_t L∞, NOT Serrin L²_t L∞; does not itself close singularity. Proof holds on any finite regular prefix and limits up to T0, does not assume regularity at T0.

## 2. NOVO: terminal-free direct Gram necessary rate

PDF's two initial probes sum exactly to \(D=Q(|u|²u)\), pressure \(J_4=-\langle b,D\rangle\). Let \(c_0=1519ν²/150\), and define without any future terminal
\[
\boxed{G_{\rm direct}(t)=\frac{c_0 X(t)}{\nu}\,\|D(t)\|_2^2,\quad L_{\rm direct}(T)=\sup_{0≤t≤T}G_{\rm direct}(t).}
\tag{U1}
\]
Since \(\|b\|₂≤\|u\|∞\sqrt X\), 
\[
|J_4|\le\sqrt{\nu/c_0}\|u\|_\infty\sqrt{G_{\rm direct}}.
\]
Full p4 viscosity nonnegative implies \(M(T)^4\le M(0)^4+4H\sqrt{\nu/c_0}\sqrt{L_{\rm direct}(T)}\), M=∥u∥4. If T*=finite maximal regular time, mild L4 local rate \(M(T)\ge c_\nu(T^*-T)^{-1/8}\): heat Oseen L²→L4 on tensor L² has time singularity h^-7/8 in 3D, first doubling must occur before T* (bounded L4 on finite interval continues by Serrin), hence doubling time ≥cν M^-8. Consequently
\[
\boxed{\liminf_{T\uparrow T^*}(T^*-T)L_{\rm direct}(T)>0 .}
\tag{U2}
\]
This gives a terminal-independent conditional continuation test at candidate finite T0: if \(\liminf_{T\uparrow T_0}(T_0-T)L_{\rm direct}(T)=0\), continuation (and in particular if it is bounded). Does not assert every u achieves test. One physical direct norm and ordinary energy, no protected D3. This is stronger as a sufficient test than PDF's corresponding terminal peak condition because \(G_{\rm direct}(t)≤\|S_T(e_1+e_2)\|²≤2\Lambda_T\).

## 3. CORE PASS: necessary finite-time divergence of C_T^opt

Define S_T,B_T,g_T,j_T,Λ_T, P_T(x) as PDF. \(F_T≥c_0 X\), \(S_T(e1+e2)=√(F_T/ν)D\), so J4² ≤2Λ_T∥B_T∥². Thus U2 also implies Λ_T≥c/(T*−T) for hypothetical T*. Choose fixed compact I⊂(0,T*) with ∫_I J4²>0 (else L4 cannot diverge). K,K* contractions and finite local u L²∩L∞ bounds give sup_{t∈I,T≥sup I}∥g_T(t)∥≤R_I. For x=R_I/Λ_T all positive eigendirections on I included, actual pressure captured ≥J4²/(2R_I) by projection onto S_T(e1+e2). Then
\[
C_T^{opt}=\sup_x \log(1/x)P_T(x)\ge \log(\Lambda_T/R_I)\int_I J4²/(2R_I)
\ge c\log(1/(T*-T))-C.
\tag{U3}
\]
PDF finite candidate sufficient tests valid: liminf Copt/log(T0/(T0−T))=0 or liminf P_T(((T0−T)/T0)^α)=0, 0<α<1. Absolute Λ and earlier fixed I matter; normalized tail alone can artificially classify old action as tiny eigenmodes due increased global Λ. No claim these tests universally hold.

## 4. CORE PASS: regular terminal and rank drop criterion

For finite polynomial probes, smooth regular extension through T0>0, ΛT0>0. Sums of size k principal minors \(d_k=\sum\det g_{II}, n_k=\sum j_I^T\operatorname{adj}(g_{II})j_I\). For any k, \(0≤n_k≤\|B_T\|² d_k\) since invertible minors encode projection onto selected columns, singular principal blocks contribute zero (j_I in range); on generic rank k, \(n_k/d_k\) exactly I_loc density. 

Joint complex-time extension of g,j on finite cover (as previous tangent-disc method): left endpoint and middle split at fixed real w<T0, terminal T varies around T0. For right tangent disk use coordinate s=T−t fixed, actual path complex segment \(T-s+\theta s\) in holomorphic regular u region; passive forward/reverse transpose uses Re s>0, no inverse heat across endpoint. Real pairings extended bilinear. Thus use analytic expansions in δ=T0−T, \(m\)=first non-identically-zero Taylor order of generic rank minor d_r, set \(\tilde d=d_r/δ^m,\tilde n=n_r/δ^m\) (n lower orders vanish by n≤C d real, analytic coefficients identity). Same m in right coordinate due lower coefficients identically zero. At δ=0, density \(p_*=\tilde n/\tilde d\) a.e.; rank r0 at T0 density p0=n_r0/d_r0, p*≥p0 by variational lower semicontinuity. \(E=\int(p*-p0)\ge0\). Uniform positive finite Λ bounds; minor sublevel measure ≤C/log(1/y) from fixed tangent-disc lemma and centers nonzero simultaneous, uniform for \(\tilde d(δ,\cdot)\) and d_r0(T0,\cdot). 

Check PDF equivalence:
* δ≥θ², θ=x^{1/[4(m+1)]}: low eigen positive ≤xΛ on rank r implies \(\tilde d≤Cx/δ^m≤C√x\); uniform log measure bound ×MB².
* δ<θ²: exclude small minors ≤θ (log cost), rest ratios pδ≤p*+Cδ/θ; if E=0, p*=p0 a.e. Fixed v=g0†j0 satisfies \(\|v\|≤C/\sqrt θ\) from positive λmin≥cθ. Quadratic objective under gδ,jδ differs by ≤Cδ/θ; remove low eigencomponents at cost ≤2∥v∥√(xΛ)MB≤C√x/√θ. Remaining tail density ≤Cθ. Integrated gives uniform Copt.
* Necessity: x=Kδ, Weyl puts all ranks above r0 below xΛ for K sufficiently large. On a.e. interior t positive old spectrum stays separated; its action tends p0, total tends p*. Dominated convergence P_T(Kδ)→E. If E>0, Copt≥c log(1/δ); upper O(log(1/δ)) by splitting x≤δ^{2(m+1)} as first estimate vs larger x and bounded total.
Thus **local uniform Copt iff E=0**, in particular stable generic rank r=r0. All for fixed finite polynomial probe family. No automatic uniform property for nonanalytic |v|v probes or arbitrary singular endpoint. This is rank-defect action, not new physical forcing.

## 5. CORE PASS: even globally smooth finite periodic case can violate uniform Copt as T→∞

PDF 2D3C example with V=(sin y,sin x), W=(V·∇)V=-∇(cos x cos y), τ=νt,R=νT,L=R−τ. True globally smooth u=e^-τ(V,z(τ)), z solves \(z_\tau=(1+Δ)z-q\mathcal D z,\ q=e^{-τ}/ν,\mathcal D=V·∇\). b=−e^-2τ W independent of z. All mean zero. On mean-free fields H_s=e^{s(1+Δ)}, P first shell, H_s contraction, higher part e^-s. Rescaled passive R_L=e^L U(T,t), generator A−qe^-s D, L² contraction and H^m norm ≤e^{C_mq} via divergence-free transport and integrated derivative coefficient qe^-s. Diff from heat O(q) on smooth f with one extra derivative. 

Independent re-derivation of geometric inequality: S=d e2^T+E (two columns sum d), \(d_0=\|d\|/\sqrt2,\eta=\|E\|,\rho=\eta²/d_0²\). At most one eigenvalue above xΛ if x≥ρ; first left singular vector has perpendicular component to d ≤η/d0=√ρ (by rank-one residual). Captured action≥MB(t)² c_H² for any actual nonzero H in span, large-mode action≤MB(t)²(c_D+√ρ)². Hence positive tail≥MB²[c_H²−(c_D+√ρ)²]_+. Explicit squared definition of ρ is essential for exponent e^-8R.

Terminal v1^4 probe: f=sin y, h=(R_L f)^3, symmetries inversion and (π−x,y+π) yield P h=γ sin y, γ=3/4+O(q). Reverse adjoint Duhamel expansion \(R_L^*h=H_Lh+q\int_0^L e^{-s}H_s D H_{L-s}h ds+O(q²)\) uniform smooth inputs (inner error bounded by q∫_s^L e^-r dr). Q(e1 sin y)=0, \(D f=W_1\) on second heat shell, \(Q(e1 W_1)=W/2\). Thus after Q:
\[
Q(e1 R_L^*h)=\gamma q(1-e^{-2L})W/4+O(q²+(1+qL)e^{-L}),
\]
for fixed large τ, then large L, direction arbitrarily close to W. Probe scale \(4 e^{-3R-L}\) cancels in its direction, but not Gram eigenvalue.

Direct D°=Q((|V|²+z²)V): H^m bounded z, Pz→Z=αcos x+βcos y with O(q) (inversion), high Duhamel O((1+τ)e^-τ), resonant D Z on λ−1 shell gives z=Z−τq D Z+O(q). Check divergence for generic Z =−2 sinx siny[(α(α+β)−1)cosx+(β(α+β)−1)cosy], not parallel to W div since zero at origin whereas div W(0)=2. Exceptional zero means α=β=±1/√2, next limit D°/(τq) from Q(2(cosx+cosy)sinx siny V), divergence −4 at (π/2,π/2) where divW=0. Hence D° nonzero and angle strictly separated from W for late fixed τ. On a fixed such I, terminal probe norms O_I(e^{-L-(p−1)R}) p≥4, ratio ρ≤C_I e^{-8R}. Choose x_R=2C_I e^-8R, actual tail ≥m_I>0 on I by geometric inequality, B lower bound, dt=dτ/ν. PDF's
\(C_T^{opt}\ge m_I(8νT-\log(2C_I))\)
valid for regular periodic flow. **OPOVRGNUTO uniform C_Topt bound for original 49 unnormalized probes on globally smooth T³**; does not prove same large-T behavior on R³. Not blowup. Numerical table R=7,9,13,17, approx tail .01753, final Copt lower estimate1.524425 supplied, not rerun here.

## 6. Status / kako koristiti

This confirms the old material frame distinction: small λ does not mean small actual action; \(P_T(x)\) can depend on terminal normalization and collapse of column scales. Use projector action, local/adaptive physical frame and signed work. Neither Copt divergence nor nearly zero λ alone is a singularity signature; finite actual U2 direct-peak required rate is independent of terminal and useful conditional criterion. On certified classes [new slow reference](MIDDLE_CORE_ARBITRARY_VERTICAL_CORE_FLUX_LERAY_RETURN.md), H1/H2 etc bounded, direct criterion satisfied. Need universal signed direct/relative response bound (A/B), not merely prevent coordinate-dependent Copt divergence. **DOKAZANO:** PDF analytic results and U1–U2; **NUMERIC supplied** page8; **OPEN** opći uniform physical growth exclusion. ¾D₃ netaknuto.
