# CORE: Angelin trostruki audit — asimptotika, svih 49 centralnih sondi, ponderirana disipacija

31.12.2026. Neovisna provjera DRNAS_Gram_rastuci_terminali.pdf, posebno pp.8–10 (13 stranica ukupno), [izvorni main](MIDDLE_CORE_GRAM_GROWING_TERMINALS.md), [p3 signed audit](MIDDLE_CORE_SIGNED_P3_PDF_COMPLETE_AUDIT.md). Tri odvojena računa: asimptotika; generička algebra; weighted dissipation. Bez novih sondi ili novih simulacija. **GLOBAL REGULARITY — OPEN**, ¾D₃ netaknuto.

## 1. Asimptotski prijelaz pp.7–10: CORE PASS u točno navedenoj klasi

Pretpostavke: puna globalno glatka neforsirana R³ putanja, ∫(1+|x|)|u0|<∞ i nedegeneracija \(M_t=\mathcal E_t-\operatorname{tr}\mathcal E_t I/3\not\equiv0,\ \mathcal E_t=\int_0^t\int u⊗u\). Dovoljno početna matrica ∫u0⊗u0 nije skalarna; tada derivative M′(0)≠0, positive-time analyticity implies some nontrivial scalar analytic component, M_t≠0 a.e. Ne tvrditi za sve globalne putanje. R1 projected vertical-core podaci općenito imaju polynomial tails i ne moraju imati first absolute moment; Schwartz members/certified approximations eligible ako ispunjavaju oba uvjeta.

### 1a. Low Fourier expansion and passive decay

Nonunitary Fourier kao PDF. Solenoidal continuous \(\hat u_0(0)=0\) (take k→0 in every direction), finite first moment gives \(\hat u_0(k)=-i Lk+o(|k|), L_{ij}=\int x_j u_{0i}\). Full projected Duhamel and \(\|u⊗u\|_1≤2E0\) imply:
\[
\hat u(t,k)=-i(L+\Pi_k\mathcal E_t)k+o(|k|),\quad k\to0,
\quad |\hat u(t,k)|\le C_t |k|.
\]
o(|k|) uniform in direction (dominated product Fourier continuity). Last inequality all k from same initial mean/first moment and finite t.

For \(f_r=U(t+r,t)u(t)\), passive solenoidal drift, both forward and reverse adjoint have Lp contraction. Nash 3D gives L1→2 ≤C(νr)^−3/4, dual L2→∞; for vector use componentwise convex Lp, constants harmless. Thus \(\|f_r\|_\infty≤C(\nu r)^{-3/4}\|f_{r/2}\|_2\). Duhamel \(-\operatorname{div}(f⊗u)\), early half ∇heat L¹→L² norm Cs^-5/4 times \(\int_0^{s/2} \|f_r\|_2 \|u\|_2 dr\); late half ∇heat L²→L² s^-1/2 kernel with f∞ × ∥u∥₂. Define \(G_s=\sup_{r≤s}(1+r)^{5/4}\|f_r\|_2\); late integral ≤C G_s s^-3/2. Heat term ≤C_t s^-5/4 by low Fourier bound. On early integral split fixed large r0, use G_s times \(\int_{r0}^\infty(1+r)^{-5/4}\) small; late after multiplying target (1+s)^5/4 gives Cs^-1/4 G_s. Choose r0 then s large enough, supremum including finite initial segment; absorb jointly. Hence
\[
\|f_s\|_2\lesssim_t(1+s)^{-5/4},\quad
\|f_s\|_\infty\lesssim_t(1+s)^{-2},\quad
N_t=\int_0^\infty\!\int f_r⊗u(t+r)\,dxdr
\]
absolutely finite for fixed t (ordinary energy).

### 1b. Strong rescaled limit and adjoint on same drift

R=√(νs), multiplication of rescaled f by R⁴ yields L² scale R^{5/2}; early Fourier integral after ξ=kR limit uses f_r⊗u integrable L1_xdt, dominator C_t|ξ|e^-|ξ|²/2; late half above gives rescaled error O(s^-1/4). Low initial expansion and heat give
\[
R^4 f_s(R\cdot)\to\Phi_t,\quad
\hat\Phi_t(\xi)=-i e^{-|\xi|²}(L+N_t+\Pi_\xi \mathcal E_t)\xi
\]
in L². Scaled L∞ bound O(1), so interpolate strong convergence all finite q≥2 (not uniform L∞ convergence claimed). In rescaled unit interval τ=r/s, y=x/R, drift (R/ν)u(t+sτ,Ry) has uniform time L²_y bound O(R^-1/2) by energy. On L²∩L∞ inputs, both propagators (forward and reverse backward in parameter with opposite drift, still forward heat) differ from e^Δ by Duhamel O(R^-1/2) in L², since gradient heat kernel time singularity (1−τ)^-1/2 integrable and actual passive L∞ contraction. Density + contraction gives strong convergence on all L²; no artificial adjoint growth or inverse heat. Homogeneity of q=∇Ψ degree p−1 and Q scaled invariance gives
\[
R^{4(p-1)}A_c(R\cdot)\to Qe^\Delta q(\Phi_t) \quad\text{strong } L² .
\]
Use strong L^{2(p−1)} for nonlinear q, p≥3, including q3, no inverse modulus divisions.

### 1c. Projection limit and time-cell extension

Nondiminishing far profile is nonlocal part of \(\Pi_\xi\mathcal E_t\xi\): traceless M_t generates scalar nonzero multiple of \(H=\nabla(M:\nabla²)|x|^{-1}\) plus exponentially decaying derivative errors from heat-smoothed Newton kernel; linear ξ terms Gauss derivatives. [Brandolese–Vigneron context](https://arxiv.org/abs/0706.1489) not relied on for a new passive proof. Algebra below yields positive definite rescaled 49 central Gram. Multiplying each central by \(R^{4(p-1)-3/2}\) in physical x yields unitary dilate of strong limit up to oL². Unit dilations weak→0 (compact-support bounded test & density); direct probes fixed in t with scalar F_T→F∞. Choose a fixed basis of direct span (possibly rank 0,1,2). Mixed central/direct products vanish; after subtracting their projection on direct, central Gram limiting PD. Hence central orthogonalized projection on any fixed B∞ strongly vanishes, and total action tends direct-only. **No claim of all 51 independent on every finite field.** Renormalization used only to prove limiting span; original penalty untouched.

Already-global finite energy implies ∫X finite, eventual strict small ∥u∥3 by interpolation and energy, H1 basin then \(\sup X+\int Y<∞\). Agmon yields ∫u∞² finite, giving common integrable ∥B_T∥² majorant in **unweighted dt**. Dominated projection limit:
\[
I_{\rm loc}(T_n)\to \int_0^\infty\|P_{\rm direct}B_\infty\|²dt,\quad
D_{\epsilon_n}(T_n)\to0\ (T_n\to\infty,\epsilon_n\downarrow0).
\]
Proof: for fixed ε>0 continuity regularized expression; monotonicity \(d_{\epsilon_n}≤d_{\epsilon}\) eventually, then ε↓0 on direct limit. This bypasses needing uniform minimum eigenvalue. Not uniform over initial fields.

Time-cell proof check: global \(\sup Y+\int\|\nablaΔu\|²<∞\) via standard H² energy controlled by ∫X²≤supX∫X or ∫u∞². In either propagation direction, \(\|\nabla(u·∇f)\|₂≤(C\|\nabla u\|₃+\|u\|∞)\|\Delta f\|₂\), integrate Laplacian energy by parts once, coefficient time integral finite (∫∥∇u∥3²≤C∫√XY). Uniform homogeneous H²,H¹ for K,K*. u_t∈L²_tH¹, b_t∈L²_tL², \(\Delta q(a)\in L²_tL²\) by bounded range, q3 weak D²q bounded, \(\|\nabla a\|₄²≤3\|a\|∞\|\Delta a\|₂\). a′=−Kb, A_c′=Q[−(u·∇+νΔ)K*q(a)+K*Dq(a)a′], integrable H¹ temporal action as previous proof. A_d′ from u_t, F′L². Hence g′,j′ bounded in L² uniformly T for fixed probes on this global path. \(\alpha_\epsilon'=(g+\epsilon I)^{-1}(j'-g'\alpha_\epsilon)\), \(\|\alpha_\epsilon\|≤\|B\|/(2√ε)\); cell-mean Poincaré yields \(I_{\rm loc}-I_{E_h}≤D_\epsilon+C h²(\epsilon^{-2}+\epsilon^{-3})\). Set ε=√h and use diagonal result. CORE PASS p10, no hidden eigenvalue lower bound or q3 nonanalyticity. Not finite-singular case.

## 2. All 49 central probes: independent symbolic CORE audit

Actual count 8+15+24 monomials of degrees 4,6,8 (even exponent w3 and positive total w1+w2 exponent), plus radial quartic (has pure w3⁴ missing from monomials) plus radial p3 nonpolynomial = **49 central**; two relative convert to two direct for span, total51. Numerical rank48 on a specific periodic control not contradiction.

Let \(s=x·x,\ v=Mx,\ z=x·Mx,\ h=s^{7/2}H,\ D=s^{9/2}\nabla H\) for symmetric traceless M≠0. Direct \((M:\nabla²)|x|^{-1}=3z s^{-5/2}\). Then \(h=6sv-15zx\), \(D=s\,\partial h-7hx^T=105zxx^T-30s(xv^T+vx^T)-15szI+6s²M\). 
Exact \(\operatorname{tr}D=0,\ \rho=h·h=45z²s+36s²|v|²,\ x·h=-9sz\).
\[
Dh\equiv-270z²sx\pmod{s²},\quad h^TDh\equiv1080z³s²\pmod{s³}.
\]
Second via \(h^TDh=(s/2)h·∇\rho-7\rho(x·h)\). Independent generic 8-variable integer polynomial script [verify_generic_polynomial.js](angela_core_audit/verify_generic_polynomial.js), commit 92f70e82af8b80b9fcc0bacd40c4b59e34f4fbbb; no sampled matrices: general 5 entries of traceless symmetric M, 3 x variables, exact derivative identity nine entries zero, trD and rho differences zero, Dh remainders all zero, hDh mod s³ zero (full hDh has 561 terms). Symbolic supports, not substitutes PDE proof.

For nonzero homogeneous polynomial P(w)=|w|^{2k}F_d(w) of p=2k+d≥3, maximal k, Hessian contraction after discarding trace D:
\[
\rho^k \nabla²F_d(h):D+
4k\rho^{k-1}\nabla F_d(h)·Dh+
4k(k-1)\rho^{k-2}(h^TDh)F_d(h).
\]
Terms with zero coefficient omitted for k=0,1. Euler homogeneity and residues give leading (mod s^{k+1}) 
\[
s^k(45z²)^k (-15z)^d F_d(x)/z \cdot 
[7d(d-1)+24kd+32k(k-1)]/15 .
\]
Coefficient strictly positive for integer p≥3 (k=0,d≥3; k=1,d≥1; k≥2). Fraction cancels. \(s=x²+y²+z_{\rm coord}²\) irreducible rank3 quadratic over R and C (cannot factor two linears); prime polynomial. s∤z=x·Mx since else M scalar and tracefree⇒0. s∤F by maximal k. Thus residue nonzero for any nonzero M, no axial exception. p3 radial nonpolynomial: since H harmonic ∇·H=0, div(|H|H)=H^T(∇H)H/|H| on H≠0; hDh residue nonzero, h=0 only if Mx=0 for real x≠0 (dot x then recover Mx), generic open cone nonzero. No division at zero needed since q C¹. 

Far homogeneous divergences scale different powers r^{-4(p−1)-1}, exponentially small perturbations can't cancel on generic ray. Eliminate p3, then nonzero degree4 polynomial, then p6 and p8 successively. Qe^Δ linear kernel implies div q=0 distributionally when gradient projection vanishes (heat Fourier multiplier nonzero, locally invertible), contradicting nonzero leading term. Thus **ALL 49** limiting central probes independent for M_t≠0, analytic not numeric rank. The algebra says nothing for M_t≡0, no assertion fixed-time finite-terminal independence universally.

## 3. Weighted dissipation, signed work and exactly what remains unpaid

Notation X=∥∇u∥²,Y=∥Δu∥²,w=a0+X (a0>0), F≥c0ν²X (c0=1519/150), B_T=−√(ν/F_T)b. For any regular prefix to maximal T* (finite or infinite), Fourier Cauchy Agmon \(\|u\|∞²≤C_A\sqrt{XY}, C_A=1/(2π)\). Full enstrophy:
\(X'+2νY≤2\sqrt{C_A} X^{3/4}Y^{3/4}\).
Max over Y of right−νY yields \(K_0 X³, K_0=27 C_A²/(16ν³)\). Divide by w²:
\[
(-1/w)' +νY/w²≤K_0 X,\qquad
\boxed{\int_0^T Y/w²≤ν^{-1}(1/a_0+K_0 E0/ν).}
\]
Uniform T, no assumption smooth at T*. **This weighted dissipation is closed.** All returns, no sign assumption on X′, same energy E0. Exact local bound \(\nu\int_a^bY/w²≤K_0\int_a^b X+1/w(b)-1/w(a)\). Reciprocal z=1/w total variation finite (z′_-≤K0 X), strengthens late tail bound (G1 from main). 

\[
\|B_T\|²/w≤ f(t)=C_A\sqrt{XY}/(c_0ν w),\quad
C_B:=\int f≤(C_A/(c_0ν))\sqrt{(E0/ν)L},\quad L=\nu^{-1}(1/a_0+K_0 E0/ν).
\]
Same f all terminals. Weighted pressure action has vanishing late tail uniformly T→finite T*, directly by absolute continuity. Under singular X→∞, local endpoint correction negative on entire terminal tail yields \(\int_a^{T*}Y/w²≤K_0 m_a/ν\), m_a=∫_a^{T*}X; hence \(\int_a^{T*} f≤Cν m_a\to0\).

For residual \(r_\epsilon=\epsilon(g+\epsilon I)^{-1}j\), scalar multipliers \(\epsilon\sigma/(\sigma²+\epsilon)\le\min(\sqrt ε/2,\sigma)\), so for T≤H,
\[
\int|r_\epsilon|≤\tfrac12\sqrt{\epsilon C_B(a_0 H+E0/ν)}.
\]
Fixed finite shared horizon, uniform across T and compact family with same E0 bound, no rank conditions. All-time estimate check low X≤a0: q(v) growth ≤C(r²+r⁷), K,K* contraction, ∥A_i∥≤C(∥u∥4²+∥u∞∥⁴∥u∥6³)≤C(X^{3/4}+X^{5/2}Y), F≤CX there. \(\|S\|\le C(X^{5/4}+X^3Y)\); \(w\|S\|^{4/5}\le C(X+Y)\) by Young (X^{12/5}Y^{4/5}≤C(X^{12}+Y), low X). ∫_low Y≤(2a0)²L; high w≤2X. Hence 
\[
(\int |r_\epsilon|)^2≤ C_B\int w\min(\epsilon/4,\|S\|²)≤ C(\epsilon+\epsilon^{3/5}),
\]
using min(b,y²)≤b^{3/5} y^{4/5}. So O(ε^{3/10}) uniform. This **is unweighted signed error**, not quadratic action. Weak jerk error tested against φ′ plus retained boundaries/skips, not bound on total variation.

Spectral-adaptive choice εθ(t)=θ min(λ_+,X)/w yields unweighted **loss** \(D_{\epsilon_\theta}\leθ C_B\) (since λ_i≥λ_+, multiplier ≤θ/w). Signed ∫r ≤½√(θ C_B E0/ν); at zero rank no residual. Does require instantaneous spectrum and no uniform coefficient derivatives. **It does not bound total I_loc.** Fixed scalar ε proof above only signed error; unweighted loss without spectral adjustment at finite possible singular limit still OPEN.

### Why weight removal isn't implied by ordinary energy

On a scalar non-NS hypothetical record X=(1−t)^−1/2, Y=a(1−t)^−3/2 with positive a sufficiently small relative to constants K0, satisfies X′+νY≤K0 X³ after allowing X prefactor k large enough; ∫X finite, ∫Y/w² finite, yet ∫√XY divergent logarithmically. This is only obstruction to removing w from these scalar inequalities, not a counterexample to Navier–Stokes. Missing PDE information.

For T_n↑T* finite, strong K,K* limits for fixed t<T* justified by split at fixed earlier a and short Duhamel with uniform u L², passive L∞ contraction, gradient heat ∼δ^-1/2 giving interval cost √δ; density extends to L². Then fixed-time S_n,B_n converge, with weighted majorant. In weighted dμ=dt/w, rank defect \(Z_n=\int\|P_n(I-P_*)B_*\|²d\mu\) is the exact remaining diagonal regularization gap by projection identity. Unweighted dμ=dt requires two separate gates: (i) vanishing actual rank-defect action on every compact subprefix; (ii) sufficiently small unweighted late pressure-action tail (sufficient, not necessary for loss alone). Weighted dissipation closes neither automatically; they are logically distinct. For already global smooth path the **unweighted action itself** finite by eventual small H1 and ∫u∞², as proven §1. For localized anisotropic class, also the unweighted *loss* on growing T→∞ proven §1.

## 4. NEW: pressure-action necessity at hypothetical A (why unweighting is real physics)

Keep original 49+2 (don't add probes); direct p3 is already in span as sum of central/relative p3. In each record \(P_T\) actual shared projector, signed J3=〈B_T,S_{direct\,p3}〉. With A bounded clock and (8) plus known L4 upper, \(\mathfrak F≤C_Mν²R_j,\ \|q3(u)\|₂²=\|u\|4⁴≤C_Mν²R_j,\ |I_j|≤C_Mν³/R_j²\), all returns. Thus
\[
\int_{I_j}\|S_{d,3}\|²dt /ν^6≤C_M,\quad
|\int_{I_j}J3|/ν³≤C_M(\int_{I_j}\|P_T B_T\|²)^{1/2}.
\]
Uniform T≥record endpoint, fixed existing family. With actual signed p3 lower \(c_*n-O(1)\) from full prior C6, Cauchy across n:
\[
\boxed{I_{\rm loc}(T)\ge\sum_{j<n}\int_{I_j}\|P_TB_T\|²\ge c_M n-O(1)}
\]
for hypothetical A; with conditional trace block margin gives same linear lower on late long blocks. Thus a universal finite unweighted action bound would indeed exclude A, not merely improve numerical representation. A weighted sum can remain finite even if unweighted grows linearly, because record weight w≈R_j exponential. This is a true physical necessity, not evidence a singular A exists.

For B optionally use history \(Y_j=\sum_{i≤j}2^{-(j-i)/4}X_i^{3/8}\) from previous B passive pressure L4 bound (rename X_j record clock). \(F,\|q3\|²\le C ν²R_j(1+Y_j)^4\). Reciprocal-enstrophy lower on each record \(Z≥R_j/(.5+CX_j)\) implies \(|I_j|≤Cν³ X_j(1+X_j)/R_j²\); finite signed work Cauchy has probe cost \(C_j=C X_j(1+X_j)(1+Y_j)^8\). Thus prefix \(I_{\rm loc}≥(c_*n-C)^2/\sum C_j\). For hypothetically finite uniform total action along growing T with compact old-time contributions bounded, tail split forces \(\sum_{j<n}C_j/n²\to\infty\) (if uniform tail action small; for variable terminal uniform bounded I alone yields just ≥c n² unless equiintegrability). Not a new universal cap, use only under stated clock/history estimates. Avoid claim all B excluded. 

## 5. Conclusion for Angela, and next homotopy gate

**1 PASS:** pp.8–10 fully rederived under stated global/first-moment/nontrivial M_t conditions, including all growing terminal sequences and varying cells. **2 PASS:** all 49 central limiting probes independently symbolic and analytic; not universal finite-time rank. **3 PASS for weighted dissipation and signed error, OPEN for unweighted quadratic action at finite possible slom.** Adaptive threshold loss proven, not total action; new A necessity shows why missing unweighted cap is nontrivial. Do not mix with p3 signed H1 gate. 

For global observation along DOT_upute homotopy, ordinary energy yields uniform weighted bounds and uniform signed first-probe error for finite shared T_safe on compact parameter interval; no more spectral optimization necessary for that signed target. It remains to derive uniform retained **true p3 pressure work** cap (H1 in previous moving-band audit), or independently exclude required A/B unweighted action. Angular theorem for already-global localized paths cannot be used circularly at first critical ε. ¾D₃ netaknuto. Global problem remains OPEN.
