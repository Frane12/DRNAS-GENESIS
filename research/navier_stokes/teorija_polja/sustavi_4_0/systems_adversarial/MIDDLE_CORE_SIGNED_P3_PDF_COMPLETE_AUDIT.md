# CORE: p3 potpisani rad — audit svih (1)–(13), novi prag i globalna spora referenca

31.12.2026. Neovisni analitički audit DRNAS_p3_potpisani_rad.pdf (9 pages) and checks ZIP. Current main baseline includes MIDDLE_CORE_GRAM_GROWING_TERMINALS.md (after 618e2958). Puni neforsirani 3DNS R³, ν>0. ¾D₃ netaknuto. GLOBAL REGULARITY OPEN. Proofs below distinguish sufficient classes and necessary hypothetical singularity conditions.

## (1) Sharp Hausdorff–Young and two separate Fourier bounds — PASS

[Morosi–Pizzocchero (2.18)–(2.19)](https://arxiv.org/pdf/1611.00734) gives for unitary (2π)^−3/2 Fourier and conjugate p,q, inverse \(L^p\to L^q\) norm \((p^{1/p}/q^{1/q})^{3/2}(2π)^{-3(1/p-1/2)}\). For p=3/2,q=3, constant \(\sqrt3/(2\sqrt{2π})\). Weighted Hölder 1/p=1/2+1/6 on Fourier side:
\[
\|g\|_3≤\frac{\sqrt3}{2\sqrt{2π}}(\mu²\|g\|_2²+\|\nabla g\|_2²)^{1/2}
(\pi²/(4\mu³))^{1/6}.
\]
Integral over ξ of (μ²+|ξ|²)^−3 as stated. Optimize μ=∥∇g∥₂/∥g∥₂ (zero case trivial). \(\|g\|_3²≤H_0\|g\|_2\|\nabla g\|_2\), \(H_0=3/(4π)(π²/4)^{1/3}\). For g=|v|^1.5, Sobolev \(\|g\|_6≤S\|\nabla g\|_2\), \(S=(2/π)^{2/3}/\sqrt3\) from [Cotsiolis–Tavoularis](https://www.numdam.org/articles/10.1016/S1631-073X%2802%2902576-1/), same Laplacian convention. Chain rule gradient=(3/2)√r ∇r, at r=0 weighted zero. \(\|v\|_{9/2}²\|v\|_9^{1/2}=\|g\|_3^{4/3}\|g\|_6^{1/3}≤(3/2)G_0\|v\|_3√{D_m}\), \(G_0=H_0^{2/3}S^{1/3}\). No confusion H0 exponent.

Separate \(f=|\nabla u|\) is scalar H¹ with ∥∇f∥₂²≤Y (Plancherel Hessian norm), p=18/11,q=18/7, Hölder 1/p=1/2+1/9. ∫(μ²+|ξ|²)^−9/2=32π/(105 μ⁶). Optimize μ²=2Y/X:
\[
\|f\|_{18/7}≤A_* X^{1/3}Y^{1/6},\ 
A_*=(p^{1/p}/q^{1/q})^{3/2}(2π)^{-1/3}\sqrt3\,2^{-1/3}(32π/105)^{1/9}.
\]
Numerically A*=.6711916970608626, A*³=.3023707146094311, G0=.35427152454821886. Scalar modulus chain rule, not tensor-valued HY assertion.

## (2) Hytönen heat transform and trace-free contraction — PASS

Checked actual primary [Hytönen §2, (2.1)–(2.2)](https://arxiv.org/pdf/0809.3127#page=3): for finite-dimensional real Euclidean N→M fields and heat H_t=e^{tΔ/2}, A acting between gradient spaces, representation ∫〈A∇H_t f,∇H_t g〉dt yields Lp norm ≤(p*−1)∥A∥. Complex interpolation by doubling real/imag (same block diagonal norm). Constant A Fourier symbol contracts spatial slots with ξ/|ξ| because ∫e^-t|ξ|²dt=|ξ|^-2. Operator has L² bound first, then extends via Hytönen. No claim independent Riesz transforms norm sharp.

E=tracefree sym 3×3 with Frobenius norm. \(\mathcal A(Z)_i=-\sum_j (Z_j)_{ij}\), adjoint onto E columns \(-proj_E(y⊗e_j)\). Norm square sum =\(\sum_j(|y|²/2+y_j²/6)=5|y|²/3\), hence ∥A∥=√(5/3). Output scalar symbol −ξ^TFξ/|ξ|². L² norm √(2/3) (tracefree direction projection). L5 norm ≤4√(5/3); interpolation to 9/4 weight 5/27, including |F|=√(2/3)r² factor gives \(\|p+r²/3\|_{9/4}≤P_0\|v\|_{9/2}²\), \(P_0=(2/3)40^{5/54}\approx .93809674495\). Isotropic r²/3 term doesn't contribute to J3 by div v=0.

## (3) Mixed operator and Leray — PASS

Two heat matrices acting on X∈R³×R³: \(\mathcal A_m X=-X+(4/3)X^T+(2/3)tr X I\) and \(\mathcal A_\Pi X=X-(1/3)X^T-(2/3)tr X I\). Contract X=ξ⊗y: identity yields |ξ|² y, transpose and trace each ξ(ξ·y). Symbols 2Q−I and Π. Scalar/traceless sym/antisym decomposition orthogonal; eigen triples (7/3,1/3,−7/3), (−4/3,2/3,4/3), so matrix norms 7/3,4/3 respectively. Both actual Fourier multipliers L² norm1. Interpolate first endpoint p6 Hytönen factor5 (weight1/2), second p4 factor3 (weight2/3), yields \(C_m=\sqrt{35/3}=3.41565,\ C_\Pi=4^{2/3}=2.51984\). Real/complex same argument. No inappropriate Q:L∞ assumption.

## (4) New threshold — PASS; optional strict improvement

Previous exact weighted incompressibility identity with λ=557806/10⁶, \(A=2-9λ²/4>0,B=5(1+λ)/2-A>0\). D≥2√{AB}√{D_mD_parallel}, separate D≥2Dm. Holder 9/4,18,2 in J3, (1),(2):
\(|J_3|≤(3/2) G_0 P_0 \|v\|_3√{D_mD_parallel}≤\|v\|_3 D/R\),
\(R=4√{AB}/(3G_0P_0)\). \(G_0^{18}=3^9/(2^{28}π^8)\). Rational exponents give \(R^{54}=2^{138}(AB)^{27}π^{24}/(3^{27}40^5)\). Independently checked by [BigInt rational Machin code](p3_signed_core_audit/verify_constants.js): **7.36796917047016 < R < 7.36796917047018**. Safe 7.36796ν, no claim of optimality. Same proof with interpolation endpoint p=49/10, \(\theta=p/[9(p-2)]=49/261\), \(P=(2/3)[(p-1)\sqrt{5/2}]^\theta\), gives rational 522nd power and verified **7.3682 < R_{49/10} < 7.3684**. This optional tiny improvement maintains strict margin if adopted consistently; for PDF audit use original R and exact constants. 

Relative equation for arbitrary smooth solenoidal V, eV=(∂t−νΔ)V+Πc(V), w=u−V, \(\mathscr L_u w=Q c(w)+(2Q−I)((w·∇)V)-e_V\) exactly by Q equality of both mixed convection divergences. p3 test with (3),(4) gives \(y³'/3+(\nu-y/R)D(w)≤H'y³+fy²,\ H'=C_m\|\nabla V\|_{\infty,op}\). Bootstrap, weight e^-3H once, ∫D≤Ycal³/[3(ν−Ycal/R)], u in L³_t L9_x if reference. Continuation from (5). For finite T need ∥V(T)∥3+Ycal(T)<Rν as before. Gaussian swirl cases independently computed (η,L,eps,Ycal/ν): (4,32,.09,7.19704558), (4,64,.14,7.06934274), (2,1000,1.3,7.19239521), (1,4e6,3,7.04646500), lower L3/ν 8.1597806,10.2540722,11.6925903,100.1222575 respectively. All strict. 

## (5)-(6) Every full regular prefix: signed lower and additional directional price — PASS

Enstrophy test, Holder 9,18/7,2: \(X'/2≤A_*\|u\|_9 X^{1/3}Y^{2/3}-νY\). Max a z^{2/3}−νz at z=(2a/(3ν))³ equals 4a³/(27ν²). Thus \((\log X)'≤8A_*³\|u\|_9³/(27ν²)\); \(\|u\|_9³≤(9/8)S²D\), so (5) holds. First doubling of Z=X/2: \(\nu^{-2}\int_{I_j}D≥c_* =3\log2/(A_*³ S²)\). Exact p3 balance telescopes L3 endpoints, no discarding returns. For any n:
\[
\nu^{-3}\int_{t_0}^{t_n}J_3≥c_* n+(L_3(t_n)-L_3(t_0))/ν³≥c_*n-L_3(t_0)/ν³ .
\tag{C6}
\]
Rational c_*^{12} formula \( (\ln2)^{12}π^{24}11^{33}105^4/(12^{12}3^6 7^{21})\); independent BigInt uses atanh log2 with geometric upper tail; **37.67223733893315<c_*<37.67223733893317**. Safe 37.67223733. Not each J3 integral ≥c*, only D and summed signed work. 

NEW more precise: \(D=2D_m+D_{\rm dir},\ D_{\rm dir}=\int r³|\nabla n|²\). (5) uses only 2Dm, since ∥u∥9³≤(9/4)S²Dm. Therefore
\[
\nu^{-3}\int J_3≥c_*n+\nu^{-2}\int D_{\rm dir}+(L_3(t_n)-L_3(t_0))/ν³ .
\]
div(rn)=0 ⇒ \(D_\parallel≤2D_{\rm dir}\) from tangent-plane trace Cauchy. Same D (not D3) used once, extra directional price analyzed in A/B followup.

## (7) Physically signed first probe vs inverse Gram action — PASS

\(A_1=Q(|u|u)/ν³\), \(S_t c=\sqrt{\mathfrak F/ν}\sum c_i A_i,\ B=-\sqrt{ν/\mathfrak F}b\), G=∫S*S, m=∫S*B. ∫∥B∥²≤B_j^+=∫∥u∥∞²/(c_Fν) with \(c_F=1519/150\). For spectral P^-=1_[0,τ](G),
\[
|e_1^TP^-m|=|\int\langle S_tP^-e_1,B\rangle|≤\sqrt{B_j^+}\sqrt{e_1^TP^-GP^-e_1}≤\sqrt{\tau B_j^+}.
\]
No eigengap or rank assumption, any terminal for other probes, even if changes per record. Same inequality for instantaneous g(t),j(t), ∫|e1^T P^-(t)j(t)|≤√(ρ|I| B_j^+), ρ=τ/|I|. Choose τ=x/(1+B_j^+), loss ≤√x. x_j=(1+j)^−4 summable loss ≤π²/6. Fixed x gives linear √x n loss. This controls first signed scalar only, not m^T G†m: diag(1,s) B=(0,1) countertest. **No need to control entire pseudoinverse for signed p3 continuation criterion.** A/B sharpening of B_j^+ in followup.

## (8)–(12) Conditional A finite band and common time nodes — PASS with explicit hypotheses

Use (8) branch A scaled record h_j, U∞, ∇U₂, ∇³U₂ uniformly bounded and low RF1 ∥∇P≤k U∥²≤Ck (prior strong trace/smoothing, CONDITIONAL). Dyadic low shell ∥U_k∥₂≤Ck^-1/2, ∥U_k∥∞≤Ck, ∥U_k∥4≤Ck^1/4; high ∥U_k∥₂≤Ck^-3, ∥U_k∥∞≤Ck^-3/2, ∥U_k∥4≤Ck^-9/4. Sum tails gives (9) exactly via q=|U|U Lipschitz derivative, canonical b(V) from all product modes. Dq globally Lipschitz, D difference controlled by ∥w∥∞ +∥∇w∥₂. Uσ H¹ bounded by ΔU (∇³ scale), c(U) derivative via ∥∇U∥4²≤3U∞∥ΔU∥2. For Vσ similarly sharp spectral projection only applied on L²/H¹, no sharp Lp multiplier assumption (V reconstructed dyadic shell bounds). J3′,D′ bounded a.e. by Holder estimates stated in PDF; |V|V weak chain at zeros. Midpoint m cells error ≤C/m since h_j bounded; cutoff integrated O(κ^1/4+N^-3/2). Thus (10) valid. No finite grid certification, continuum band retained.

(11), (12) follow by C6, D lower and (4), with same times. Fixed small tolerance ε yields \(D_n≥(c_*−ε)n,\ W_n-D_n≥-L_0-2ε n\); only ≤1−δ upper can contradict without extra premise. Strong terminal trace assumptions imply L3 growing linearly, hence strict ratio gap as PDF. Further block strengthening and exact moving-cut budget in followup. 

## p.8 all-time nonlinear slow reference — PASS

Use R1 arbitrary vertical mean plus already verified N7 and θ/G bounds. Z=Aτ W, Aτ=e^{τ∂_s²}, τ=ν ε²t, V=ΠεZ. This is same initial reference (ΠεW0), not different physical trajectory. \(\|W\|_{W^{3,3}}\le Cd\), \(d=(1+t)^{-2/3}\): differentiate θ Duhamel; each fixed derivative hθ L1_y,L3_y O((1+t)^-3/2) from uniform θ derivatives/N7 h∞, old gradient heat t^-7/6, recent t^-1, initial t^-2/3. Compact s support W before Aτ; θ derivative decay uniform. ∫ horizontal ∇W∞ finite. H_c=V−Z, ∥H_c∥_{3,scaled}≤Cε by earlier R2 commuting Aτ. ∇ε H_c components ε double Riesz applied ∂s Z3, hence ∥∇ε H_c∥∞≤C ε d min(1,τ^-1/2) by W^{2,3} embed and s-heat ∂s. Same for ε∂s Z∞. Split t~(νε²)^−1, integral Oν(ε^{1/3}) (tail t^-7/6). Total H∞≤C uniformly ε.

Project residual: H_c·∇ε Z integrable Oε from ∥H_c∥3≤Cε and integrable ∇Z∞; V·∇ε H_c, εZ3 ∂s Z, εe3 ∂s Aτ p_h each L³≤Cε d² (for pressure use 2D Riesz and two L6 factors N7), integrable. Horizontal commutator K=(Aτh)·∇h Aτ W−Aτ(h·∇h W)=−2∫_0^τ A_{τ-z}[(∂sA_z h)·∇h∂sA_z W] dz by differentiating product intermediate evolution. ∥K∥3≤C ε² t(1+t)^−13/6 integrable (h_s∞ t^-3/2, W derivatives L3 t^-2/3), no missing pressure term. Physical L³ Jacobian ε^-1/3:
\[
\boxed{\int_0^\infty\|e_V\|_{3,x}dt≤C\epsilon^{2/3},\quad H(\infty)≤H_*,\quad \|V\|_{9,x}≤ Cε^{-1/9}d.}
\]
This **strengthens R3 finite handoff to global reference, same initial data**. R1 class with arbitrary fixed nonradial h, vertical core mean, full projected surrounding flow, perturbation radius Rν e^-H*/4 for sufficiently small ε; no need pre-set handoff. Full physical mixed pressure from A1, ¾D₃ untouched. Not arbitrary ε close1.

## (13) Material zones — PASS

For complementary zone responses \(f=f_A+f_B=P_j[u(b)-e^{ν(b-a)Δ}u(a)]\), frequency support ≤K, C=〈∇f_A,∇f_B〉. 4C+=≤∥∇f∥², so √C+≤1/2 K(∥u(b)∥₂+∥u(a)∥₂)≤K√(2E0). C≥c M implies K≥√(c M/(2E0)), no internal Z≥M assumption. As a,b→T* finite, weak L2 trace exists: smooth solenoidal test time derivative bounded by uniform E and test derivatives; dense tests plus L2 bounded. E(t) monotone, ΔE=E(T*−)−∥u*∥²/2≥0. ∥u(t)−u*∥₂→√(2ΔE). Subtract u* at both endpoints, heat C0 continuity; \(\limsup\sqrt{C_+}/K≤\sqrt{2ΔE}\), as PDF. If K≤K0√M, C≥cM forces ΔE≥c/(2K0²). Strong trace would exclude; not assumed universally. Further B strong-trace sufficient series in followup.

## Audit status

**CORE PASS** all numbered (1)–(7),(13) analytically in stated scope; (8)–(12) **CONDITIONAL A**, including trace if claiming strict excess. All-time slow class analytic PASS. ZIP independently materialized, inspected and executed NEMESIS: SHA256 ca2d3312a56bb0fb38c509c0f749056210e1c76a73ad4b4018e024869df93f65, Python 851f148cc75b99eb499bb43bb3dada3827d505a8753f8bc4b9915d52c154f1ac, exact stdout match, CRC clean. Contains algebraic checks, not PDE proof. Independent full periodic band diagnostics in p3_signed_band_nemesis/ (separate report). Global signed upper bound remains **OPEN**. ¾D₃ netaknuto.
