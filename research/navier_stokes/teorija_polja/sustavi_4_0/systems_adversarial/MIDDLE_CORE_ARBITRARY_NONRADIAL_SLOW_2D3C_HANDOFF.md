# CORE: puna nesimetrična 2D horizontalna dinamika u širokoj 3D nonlinear-handoff klasi

31.12.2026. Nastavak [A1–A9 advektivne reference](MIDDLE_CORE_NONLINEAR_2D3C_REFERENCE_GLOBAL_HANDOFF.md). Uklanjamo T2 radial/heat pretpostavku za horizontalnu referencu. Puni neforsirani 3DNS na R³, ν>0. ¾D₃ netaknuto. GLOBAL REGULARITY za proizvoljne početne podatke OPEN.

## 1. Nova velika klasa

Neka \(\psi_0\in C_c^\infty(s;\mathcal S(\mathbb R²))\) proizvoljna realna streamfunction obitelj, **bez radialnosti, symmetries, malog amplitude ili posebne Fourierove geometrije**. \(G_0\in C_c^\infty(s;\mathcal S(\mathbb R²;\mathbb R²))\) proizvoljna. Za svaki fixed s∈R, neka \(h(t,s,y)\) bude stvarno globalno 2D NS rješenje s horizontalnim \(h_0=J\nabla_y\psi_0\), istom ν. \(\theta_t+h·\nabla_y\theta=\nuΔ_yθ,\ θ_0=\div_y G_0\). \(G_t-\nuΔ_y G=-hθ,\ G(0)=G_0\), pa div_y G=θ. 

S ε>0, s=εx₃, y=x_h, legalni full 3D početni podatak je
\[
V_\varepsilon(0,x)=
(h_0-\varepsilon\partial_s G_0,\ \theta_0)(\varepsilon x_3,x_h).
\tag{N1}
\]
Točno div_x=0. **Teorem:** za dovoljno mali ε (ovisno o fiksnim profilima i ν), puni 3DNS iz N1 je globalno regularan. Dopušten je fiksan nenulti L³ radijus solenoidalnih H^s perturbacija (isti kao A1 handoff), zbog čega početna klasa nije 2D invariant podprostor. Ukupni L³ ide ε^-1/3 ako profil nije nula. Sve amplitude početnih presjeka fiksne i proizvoljno velike. Ne tvrdi se da je izbor arbitrarily fast dependence in x3 pokriven.

Svjetski kontekst: [Chemin–Gallagher slowly varying initial data](https://arxiv.org/abs/0710.5408), [Gallay–Wayne 2D asymptotic theory](https://www-fourier.univ-grenoble-alpes.fr/~gallay/ns2.pdf). Ovo nije tvrdnja povijesnog prvenstva slow geometry globalnih klasa: cilj je egzaktno povezati naš p3/Gram/jojo/trzaj certifikat s punom nelinearnom horizontalnom referencom i slow vertical receiverom. Sljedeći izvod uniformnih s-derivative bounds je izravni negative-Sobolev i Fourier-splitting argument, ne pretpostavlja decay po numerici.

## 2. Ključna nova informacija: konačna ukupna kinetička akcija horizontalnih presjeka

2D h ∈ strong global (standardna 2D regularnost/enstrofija). Smooth dependence on initial profiles daje v_j=∂s^j h na finite intervals, obtained by differentiated local mild equations; uniformno na compacts in s. Sve v_j=0 izvan fiksnog kompaktnog s intervala. Define \(E_j=\|v_j\|_2^2,\ A_j=\|\nabla_y v_j\|_2^2,\ N_j=\|v_j\|_{\dot H^{-1}(\mathbb R²)}^2\) (horizontal norms). Initial N_j finite because v_{j,0}=J∇∂s^jψ0, N_j(0)=∥∂s^jψ0∥₂². All initial norms uniform in s.

Base j=0: energy \(E_0'+2ν A_0=0\). On finite intervals negative norm test justified by mild equation (Πdiv tensor bounded L²→Hdot^-1), approximate 1/|k|² multiplier and pass to limit. 2D GN \(\|h\|_4²\le C\|h\|_2\|\nabla h\|_2\):
\[
\tfrac12 N_0'+\nu E_0
\le\|h⊗h\|_2\|\nabla(-Δ_y)^{-1}h\|_2
\le C\sqrt{E_0 A_0 N_0}
\le \tfrac{\nu}{2}E_0+\tfrac C\nu A_0N_0 .
\tag{N2}
\]
Integrating factor and ordinary energy ∫A0 finite:
\[
\boxed{\sup_t N_0+\int_0^\infty E_0\,dt<∞}
\tag{N3}
\]
uniform in s. Ovo je stvarni 2D nelinearni rezultat, nije heat approximation. Nova cijena iz H^-1 početnog podatka, nije 3D reserve ¾D₃. All \(u\) quantities below remain full 3DNS via A1.

## 3. Ista cijena svih konačnih derivacija sporog prostornog parametra

Za j≥1, \(\div_y v_j=0\), exact linearized hierarchy:
\[
(v_j)_t-\nuΔ v_j+\Pi_h\div(h⊗v_j+v_j⊗h+F_j)=0,\quad
F_j=\sum_{\ell=1}^{j-1}{j\choose\ell}v_\ell⊗v_{j-\ell}.
\tag{N4}
\]
j=1 F_j=0. L² test v_j, transport divergence-free, stretching controlled by 2D GN \(\left|\int v_j·(v_j·∇)h\right|\le C\sqrt{E_j A_j A_0}\). Young incl F_j:
\[
E_j'+\nu A_j\le C_\nu A_0 E_j+C_\nu\|F_j\|_2².
\]
Inductively ∫∥F_j∥₂² finite since \(\|v_\ell\|_4^2\le C\sqrt{E_\ell A_\ell}\), lower sup E and ∫A finite, Cauchy. Hence sup E_j+∫A_j finite, uniform in s. No indefinite growth factor in time.

Negative norm test exact:
\[
\tfrac12 N_j'+\nu E_j\le
C\|h\|_4 E_j^{1/4} A_j^{1/4}\sqrt{N_j}
+\|F_j\|_2\sqrt{N_j}.
\]
Young 4,4/3 yields first term ≤νE_j/2+Cν\(\|h\|_4^{4/3}A_j^{1/3}(1+N_j)\). **Integrability check**: by N3 and ordinary energy, \(\int\|h\|_4^2\le C(\int E_0\int A_0)^{1/2}<∞\), therefore \(\int(\|h\|_4^2)^{2/3}A_j^{1/3}<∞\) by Hölder 3/2,3. We do not try to use only ∫h4^4, which would not suffice here. By induction sup N_l,∫E_l,∫A_l for l<j ⇒ ∫∥v_l∥₄² finite ⇒ ∫∥F_j∥₂≤CΣ∫∥v_l∥4∥v_{j-l}∥4 finite. Last term ≤∥F_j∥₂(1+N_j). Gronwall with integrable coefficient gives
\[
\boxed{\sup_t (E_j+N_j)+\int_0^\infty (A_j+E_j)\,dt\le C_j}
\tag{N5}
\]
uniform in s, all **fixed finite j**, constants allowed depend on j. This controls parameter sensitivities from full 2D nonlinear dynamics, not just pointwise reference slices.

## 4. Fourier splitting: uniform decay of all v_j

Mild Fourier representation of N4 (and j=0 quadratic equation) with |\hat v_j(0,k)|≤C_j|k| because streamfunction derivative in L1. \(\int_0^\infty \|v_l⊗v_{j-l}\|_1\le(\int E_l\int E_{j-l})^{1/2}\) incl 0,j from N5. Therefore for every j
\[
|\hat v_j(t,k)|\le C_j|k|,\quad
\int_{|k|\le r}|\hat v_j(t,k)|²dk\le C_j r^4
\tag{N6}
\]
uniform in t,s (2D low-frequency volume). This estimate avoids needing L1 in time for velocity itself.

For j=0, Fourier splitting of exact energy with r²=m/[2ν(1+t)], m>2 gives \(E_0'+m E_0/(1+t)\le C(1+t)^{-3}\). Hence \(E_0(t)\le C(1+t)^{-2}\).

We will use the following interior smoothing lemma (proof below): in the 2D small-data L² ball, scaled time-one solution map is real analytic from L² to W^{m,2}∩W^{m,∞} for each fixed m, with zero map at zero and bounded finite derivative orders on a smaller ball. Natural 2D scaling \(\tilde h(\tau,y)=\sqrt{a}\,h(a(1+\tau),\sqrt a y), a=t/2\), preserves L², sends initial a to time t in unit segment. Since E0(a)≤Ca^-2, reference lies in small L² ball uniformly s for all late t. Thus \(\|\nabla_y^m h(t)\|_2≤C(1+t)^{-1-m/2}\), \(\|\nabla_y^m h(t)\|∞≤C(1+t)^{-3/2-m/2}\).

Now induct on j: suppose lower v_l have those decays. Then \(\|F_j(t)\|₂\le C\sum\|v_l(t)\|∞\|v_{j-l}(t)\|₂\le C(1+t)^{-5/2}\) (j=1 no source). In L² estimate from N4 remove integrable coefficient A0 by multiplying factor exp(−Cν∫A0), bounded above and away from zero. Split gradient integral with r²=m/[ν(1+t)], m>2; low (N6) gives \(O((1+t)^{-3})\), F_j² ≤O((1+t)^-5). Thus \(E_j≤C_j(1+t)^{-2}\).

For all s derivatives through order j after scaling at a=t/2, initial L² derivatives \(\|\partial_s^\ell\tilde h(0,s)\|₂\le C_\ell(1+t)^{-1}\), \(0≤\ell≤j\). Analytic time-one map chain rule: each derivative order j≥1 a sum of bounded Fréchet derivatives of map multiplied with products of these lower or same input derivatives; each product has at least one factor O(t^-1). For j=0 use map vanishes at zero and bounded first derivative. Consequently, rescale back:
\[
\boxed{\|\partial_s^j\nabla_y^m h(t,s)\|_2\le C_{jm}(1+t)^{-1-m/2},\qquad
\|\partial_s^j\nabla_y^m h(t,s)\|_\infty\le C_{jm}(1+t)^{-3/2-m/2}.}
\tag{N7}
\]
For bounded t, uniform strong smooth estimates from compact family. Interpolation gives \(\|\partial_s^j h\|_3≤C(1+t)^{-7/6}\), likewise derivatives. **In particular ∫ every fixed mixed derivative of h in L∞ is finite**, needed for passive scalar θ and G. No radiality.

### Smoothing lemma justification (fixed ν; only finite derivative orders)

For clarity, derive small L² map analyticity via contraction (a standard 2D mild proof). On time [0,1] use \(X=\sup\|v(t)\|_2+\sup t^{1/4}\|v(t)\|_4\). 2D heat L2→L4 t^-1/4. Bilinear B(v,w)=∫e^{ν(t-r)Δ}Π_h div(v⊗w)dr: tensor L² from L4×L4, operator L²→L² C(t-r)^-1/2, L²→L4 C(t-r)^-3/4. Beta integrals with r^-1/2 close X. Contraction for small complex L² data in complexified space too; analytic map via convergent power series, bounded derivatives of each finite order on smaller ball. At positive subtime e.g. 1/8, L4 small. Restart on [1/8,1]: Y=sup L4 +sup (t−1/8)^1/4 L∞, bilinear product L4×L∞ with r^-1/4, kernels L4→L4 t^-1/2 and L4→L∞ t^-3/4; bounded beta integrals close Y. Thus L∞ small at e.g. 1/4. L² remains X bounded. On a further interval from positive restart to terminal use finite weighted spatial derivative norms
\(\sum_{k≤m}\sup \tau^{k/2}(\|\nabla^k v\|_\infty+\|\nabla^k v\|_2)\).
For bilinear bounds split r≤τ/2 (put k derivatives on Oseen kernel with L1 bound C_k(τ−r)^−(k+1)/2 and product bounded L∞×L∞ or L∞×L²), r≥τ/2 (move k derivatives to product, weight r^-k/2, remaining gradient kernel (τ−r)^-1/2). Each weighted integral bounded C_{m,ν} on time≤1. For each fixed m sufficiently small initial L∞+L² at restart, contraction gives analytic map into weights, hence W^{m,2}∩W^{m,∞} at time-one. Smallness threshold can depend on finite m,j; at large t initial L² O(t^-1) uniformly so enough. Operator bounds from Gaussian/Oseen kernel, not \(\Pi:L^\infty→L^\infty\). This establishes needed analytic derivative bound via complex Banach Cauchy on smaller ball. No assumption smooth analytic s input; real smooth s chain rule sufficient.

## 5. Puni 3D handoff: reuse A1–A8 with h nonlinear

Choose \(V_\varepsilon(t,x)=(h-\varepsilon G_s,\theta)(t,\varepsilon x_3,x_h)\), H correction as in previous A3. Each h solves exact 2D pressure \(p_h=\sum_{i,j=1}^2 R_iR_j(h_i h_j)\). ∂s p_h L3 bounded via Riesz and N7 L6; p_h not full true p. In previous A6 defect calculation horizontal combination \((\partial_t-\nuΔ_y)h+h·∇_y h+∇_y p_h=0\) holds now because full 2D NS, not because c_h gradient. Every leftover slow derivative still carries ε. θ,G bounds A2–A5 follow word-for-word from N7: parameter and spatial derivatives θ via differentiated passive equation integrable h derivatives, G via heat hθ; \(\int\sup_s\|\nabla_y θ\|∞<∞\) from old/mid/recent Duhamel split with \(\|h\|∞=O((1+t)^{-3/2})\); \(\sup_s\|θ\|3≤C(1+t)^{-2/3}\). These hold arbitrary nonradial θ0, no fixed polarizations.

Obtain for actual physical x:
\[
\|e_{V_\varepsilon}(t)\|_3\le Cε^{2/3},\quad
\int_0^{T_\varepsilon}\|\nabla V_\varepsilon\|_\infty\le C+CεT_\varepsilon,\quad
\|V_\varepsilon(T)\|_3\le C ε^{-1/3}[(1+T)^{-2/3}+\varepsilon].
\]
\(T_\varepsilon=\varepsilon^{-3/5}\) again. Therefore:
\[
\int_0^{T_\varepsilon}\|e_V\|_3\le Cε^{1/15},\ 
\|V_\varepsilon(T_\varepsilon)\|_3\le C(ε^{1/15}+ε^{2/3}),\
H(T_\varepsilon)\le C_{profiles,\nu}.
\tag{N8}
\]
Relative p3 A1 (R=4.9922577) bootstrap through Tε, then strict p3 handoff. **Global regularity N1 and a fixed-radius L³ perturbation ball** proved. Same finite M,B action, H1/H2, pressure \(\int |J_3|\), global Gram and finite per-terminal jojo/trzaj budgets as previous class, since finite regular prefix + invariant small p3 forever. No universal uniform estimate in profiles or ε. Ordinary 3DNS pressure, including mixed terms, maintained in relative equation A1.

## 6. Egzaktni primjer jake horizontalne nelinearnosti

Now no need large nonlinear vertical source alone. Choose \(\psi_0(s,y)=A\gamma(s)y_1 e^{-|y|²}\), arbitrary nonzero compact slow γ, any fixed A>0. \(\omega_h=Δ_yψ_0=(4|y|²-8)ψ_0\), 
\[
\curl_h c_h(h_0)=h_0·∇_y\omega_h=8A²\gamma² y_1 y_2 e^{-2|y|²}\neq0.
\]
Exact Gaussian integrals ∥q∥₂²=π A⁴γ⁴/4, ∥∇q∥₂²=12∥q∥₂² for q=this curl. Testing Π_h c_h against −J∇q gives
\[
\|\Pi_h c_h(h_0)\|_2\ge\|q\|₂²/\|\nabla q\|₂=
\frac{\sqrt\pi}{4\sqrt3}A²\gamma² .
\]
Thus nonzero actual horizontal projected source (cannot be pressure gradient). Arbitrary additional θ0=divG0 permitted, including previous h·∇θ source. In scaled y,s, \(c_\varepsilon(V0)\to(c_h(h_0),h_0·∇θ_0)\) strongly L², \(\Pi_\varepsilon\to\operatorname{diag}(\Pi_h,1)\) a.e. bounded multiplier, so
\[
\varepsilon^{1/2}\|\Pi c(V_\varepsilon(0))\|_2
\to\|(\Pi_h c_h(h_0),\,h_0·∇θ_0)\|_{L²(ds\,dy)}
\ge \frac{\sqrt\pi}{4\sqrt3}A²\|\gamma²\|_{L²_s}>0 .
\tag{N9}
\]
This is an exact analytical nonlinearity witness; not new finite simulation. For any fixed A enormously large, ε sufficiently slow yields globality. Also asymmetric initial fields, arbitrary finite number of horizontal zones/eddies encoded in ψ0(s,y), changing with s. Their horizontal NS advection and pressure solved jointly; no individual zone independence.

**DOKAZANO:** N2–N7 uniform s-derivative decay from ordinary 2D energy+negative Sobolev, N8 full3D p3 handoff, N9 true nonlinear source. This removes radiality entirely within the specified arbitrary Schwartz streamfunction + arbitrary divergence vertical component slow geometry, fixed amplitude class. **OPEN:** arbitrary large profiles without sufficient slow geometry or equivalent small residual/handoff; terminal A/B common signed cap beyond certified classes. We may not conclude arbitrary 3D global regularity from these families. ¾D₃ netaknuto.
