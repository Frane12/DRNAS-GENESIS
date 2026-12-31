# CORE: veliki stvarno nelinearni 3D podatci iz advektivne reference i sigurnog handoffa

31.12.2026. Nastavak [p3 rational threshold](MIDDLE_CORE_P3_THRESHOLD_RATIONAL_PDF_FOLLOWUP.md), [mixed helicity](MIDDLE_CORE_SAME_SCALE_MIXED_HELICITY_PRESSURE_JERK.md) i [material Gram](MIDDLE_CORE_MATERIAL_GRAM_FRAME_PRESSURE_HESSIAN.md). FIZIKA FIRST. Puni neforsirani 3DNS na R³, ν>0. ¾D₃ netaknuto. Globalan opći problem OPEN.

## 1. DOKAZANO: relativni p3 certifikat ne zahtijeva heat reference

Neka V(t) bude bilo koja fiksno konstruirana glatka solenoidalna R³ referenca na [0,T0], ne mora biti rješenje niti čisti heat. Definiraj stvarni projicirani defect
\[
e_V=(\partial_t-\nu\Delta)V+\Pi c(V),\quad w=u-V,\quad y=\|w\|_3 .
\]
U punoj 3DNS, c(v)=v·∇v, Q=I−Π:
\[
(\partial_t+u·\nabla-\nu\Delta)w=Q c(w)+(2Q-I)(w·\nabla V)-e_V.
\tag{A1}
\]
Točno: razviti \(Q c(u)\) i koristiti \(Q((V·∇)w)=Q((w·∇)V)\) iz div identiteta. Oba miješana tlaka ostaju. S R=4.9922577 (konzervativno ispod točnog Rλ), C_Q=12/25^{1/3}, H′=(1+2C_Q)∥∇V∥∞,op i f=∥e_V∥3 dobivamo isti p3 Y:
\[
\tfrac13(y^3)'+(\nu-y/R)D(w)\le H'y^3+fy^2,\quad
\mathcal Y(T_0)=e^{H(T_0)}\left(y_0+\int_0^{T_0} e^{-H}f\right).
\]
Ako \(\mathcal Y(T_0)<R\nu\), y ostaje ispod te vrijednosti, ∫D(w) konačan. V glatka s ∫_0^{T0}∥V∥9³ finite, pa p3/ H1 continuation potvrđuje cijeli regularni [0,T0] i \( \|u(T_0)\|_3\le\|V(T_0)\|_3+\mathcal Y(T_0)\). Ako je i ovaj zbroj <Rν, globalno glatko nakon handoffa u početni p3 bazen. **Ne pretpostavljamo da je V stvarni fluid**; njegov puni residual plaćamo, a dokaz prati stvarni u. Ovaj test je za fiksnu unaprijed konstruiranu referencu i početni podatak.

## 2. Šira konkretna klasa: pravi nelinearni referentni drift

Pišimo s=εx₃, y=(x₁,x₂), \(\nabla_\varepsilon=(\nabla_y,\varepsilon\partial_s)\). Proizvoljna fiksna obitelj \(\psi_0(s,y)\in C_c^\infty(s;\mathcal S_{\rm radial}(\mathbb R²))\), i \(G_0(s,y)\in C_c^\infty(s;\mathcal S(\mathbb R²;\mathbb R²))\), ne nužno radial, proizvoljne fiksne amplitude/geometrije. Horizontalno
\[
h(t,s,y)=J\nabla_y e^{\nu t\Delta_y}\psi_0(s,y),\quad J(a,b)=(-b,a).
\]
Slicewise heat zadržava točan radijalni swirl; (h·∇_y)h jest gradijent, postoji kanonski 2D p_h s \((h·∇_y)h=-\nabla_y p_h\). Npr. ψ0 radijalni Gauss ili proizvoljni radijalni Schwartz profil, parametar s može mijenjati oblik i amplitude.

Vertikalni dio neka bude **stvarno nelinearno advected** u istom referentnom driftu:
\[
\theta_t+h·\nabla_y\theta=\nu\Delta_y\theta,\quad \theta_0=\div_y G_0,\qquad
G_t-\nu\Delta_y G=-h\theta,\quad G(0)=G_0 .
\tag{A2}
\]
Scalar θ equation je egzaktni puni periodic/unbounded 2D3C razvoj za fiksni s, ali s obitelji nije još legalan 3DNS. Iz div posljednje jednadžbe i θ prve, jedinstvenost linear heat daje div_y G=θ. Mean θ=0, nije namješteno smanjenje amplitude. Konstruiraj legalnu R³ solenoidalnu referencu
\[
W=(h,\theta),\quad H_c=(-\varepsilon \partial_s G,0),\qquad
\boxed{V_\varepsilon(t,x)=W(t,\varepsilon x_3,x_h)+H_c(t,\varepsilon x_3,x_h).}
\tag{A3}
\]
Jer div_ε W=ε∂sθ i div_ε H_c=−ε∂sθ točno. Ovdje G nije tlak, ni Gram; auxiliary horizontal potential evolved by real hθ. Ne tražimo nezavisne evolucije prostornih zona kao rješenje: V je cijela reference koju A1 korigira. Svi članci slow drift iz A3 bit će plaćeni.

Poznati kontekst large-data slowly varying structures [Chemin–Gallagher](https://arxiv.org/abs/0710.5408), [2D3C advection and helicity](https://biferale.web.roma2.infn.it/a226.pdf). Ne tvrdi se prvenstvo konstrukcije globalnih velikih podataka. Ovdje konkretni izravni p3 handoff iz A1 i jedan isti pressure Gram.

## 3. Uniformne procjene reference, bez skrivene vremenske pretpostavke

Sve konstante C u nastavku ovise o fiksnim profilima i ν (i konačnom redu derivacije), ali NE o ε∈(0,1] ili vremenu. Sup s uniforman, svi profili ostaju u fiksnom kompaktnom s intervalu jer slice equations nemaju s-transport. Standardni 2D heat L¹→L∞ derivative kernel daje \(\|D_s^j D_y^k h(t)\|_\infty\le C_{jk}(1+t)^{-(3+k)/2}\) (h ima jedan horizontalni izvod streamfunctiona). Lp norms i derivatives uniformno bounded, h L3(y)≤C(1+t)^-7/6. ∫ svakog ∥D_s^jD_y^kh∥∞ konačan. \(p_h=\sum_{ij}R_iR_j(h_i h_j)\) sign convention from canonical pressure as usual, needed only ∥∂s p_h∥3 bounded: 2D double Riesz applied h⊗h (L3 via L6), derivative s commutes. No arbitrary constant pressure dependence; p_h canonical decaying.

Za θ: maximum principle/transport div-free, Lp contraction p∈[1,∞]. Svim D_s,D_y derivacijama reda ≤m, commute s advection:
\[
(D_t^h-\nu\Delta_y)D^\alpha\theta
=-\sum_{0<\beta\le\alpha}\binom{\alpha}{\beta}(D^\beta h)\cdot\nabla_y D^{\alpha-\beta}\theta .
\]
Svaki forcing ima ukupni order θ≤m. Integral Gronwall uz \(\int\sum_{|\beta|\le m}\|D^\beta h\|_\infty<∞\) daje uniformne mixed s,y W^{m,p} bounds θ, p=1,2,3,∞, pointwise s. (Za p=∞ use maximum/principle or smoothing, p=1 convex approximation.) G mild heat A2 i integrabilni product hθ (all derivatives) daje uniformne W^{m,p} bounds G; \(\div G=\theta\) kroz cijelo vrijeme.

Ključna stvar nije uniformni bound ∇θ∞, nego njegova **integrabilnost**. Duhamel θ=heat θ0−∫div_y heat(hθ). Za t≥2:
* stari r∈[0,t/2]: ∇²heat L¹→L∞≤C t^-2, ∫∥hθ∥1≤C,
* srednji r∈[t/2,t−1]: ∇²heat L∞→L∞ kernel L1≤C/(t−r), ∥hθ∥∞≤C t^-3/2, ukupno ≤Ct^-3/2 log t,
* zadnji r∈[t−1,t]: premjesti jedan izvod na hθ, remaining ∇heat L¹ kernel ∼(t−r)^-1/2, ∥∇(hθ)∥∞≤C t^-3/2 iz uniformne ∇θ∞.
Početni heat ∇θ0 decay t^-3/2. Zato
\[
\int_0^\infty\sup_s\|\nabla_y\theta(t,s)\|_\infty\,dt<∞ .
\tag{A4}
\]
Nema dodatne pretpostavke o stabilnosti nonlinear advection. 
Za L3(y), početni term ≤C(1+t)^-2/3. Stari source r≤t/2 daje ∇heat L¹→L3 decay t^-7/6, ∫∥hθ∥1 finite. Recent r≥t/2, ∇heat L3→L3≤C(t−r)^-1/2, ∥hθ∥3≤Ct^-3/2 iz contraction θ3, integral O(t^-1). Tako
\[
\sup_s\|\theta(t,s)\|_3\le C(1+t)^{-2/3}.
\tag{A5}
\]
Ova 2D t-decay vrijedi čak bez korištenja nultog meana θ; mean-zero potreban konstrukciji solenoidal correction G s Schwartz početkom.

## 4. Puni 3D defect i handoff na makroskopskom vremenu

Prije projekcije, W zadovoljava:
\[
(\partial_t-\nu\Delta_\varepsilon)W+c_\varepsilon(W)+\nabla_\varepsilon p_h
=\varepsilon\theta\partial_s W-\nu\varepsilon^2\partial_s^2W
+(0,0,\varepsilon\partial_s p_h).
\]
Za \(H_c=(-ε G_s,0)\), iz G jednadžbe
\[
(\partial_t-\nu\Delta_\varepsilon)H_c
=(\varepsilon\partial_s(h\theta)+\nu\varepsilon^3\partial_s^3G,0).
\]
Puni \(c_\varepsilon(V)-c_\varepsilon(W)=H_c·\nabla_\varepsilon W+W·\nabla_\varepsilon H_c+H_c·\nabla_\varepsilon H_c\). Svaki ovdje preostali član ima najmanje jedan faktor ε; svih navedenih uniformnih norms dovoljne za \(\|\cdot\|_{L³(ds\,dy)}\le Cε\). Fizički L³(dx) Jacobian ε^-1/3. Kako V legalna solenoidalna, potpuno projicirani A1 defect \(e_V=\Pi[(\partial_t-\nu\Delta)V+c(V)+\nabla p_h]\); pressure p_h nije true full pressure, gradient nestaje samo u ovom projected residual računu. **Puni stvarni tlak u A1 miješanim interakcijama ostaje.** Q/Π L3 bounded, stoga
\[
\forall t\ge0:\quad \|e_V(t)\|_3\le C\varepsilon^{2/3}.
\tag{A6}
\]
Ne integriramo tu uniformnu ogradu do beskonačnosti; uzimamo konkretno vrijeme
\[
T_\varepsilon=\varepsilon^{-3/5}.
\]
Razdioba ∇V: horizontalni ∇h,∇θ plaćeni A4, svi ostali s-derivative ili correction imaju ε i uniformnu normu. Zbog toga \(\int_0^{T_\varepsilon}\|\nabla V_\varepsilon\|_\infty\le C+C \varepsilon T_\varepsilon\le C'\). A6:
\[
\int_0^{T_\varepsilon}\|e_V\|_3\,dt\le C\varepsilon^{1/15}.
\tag{A7}
\]
S A5 i uniformnim G L3,
\[
\|V_\varepsilon(T_\varepsilon)\|_3
\le C\varepsilon^{-1/3}\big[(1+T_\varepsilon)^{-2/3}+\varepsilon\big]
\le C(\varepsilon^{1/15}+\varepsilon^{2/3}).
\tag{A8}
\]
Sve konstante C' ovise o realnim profilima, dopuštene proizvoljne fiksne amplitude, ne male kao uvjet.

**DOKAZANO:** za u0=Vε(0), ε dovoljno maleni, Y(Tε)→0 iz A7, V(Tε)→0 iz A8, A1 daje globalnost. Čak postoji stalan r*>0 ovisan samo o profilima/ν (npr. r*=(Rν/4)e^-Hcap), tako da svi solenoidalni glatki u0 unutar ∥u0−Vε(0)∥3≤r* za dovoljno mali ε imaju Y≤Rν/2 i V(Tε)≤Rν/4, ulazak u safe p3. Dodatak može ovisiti o svim koordinatama, poremetiti svaki swirl/helicity znak. Ako W0≠0, ∥u0∥3→∞ jer \(\varepsilon^{1/3}\|V_\varepsilon(0)\|_3\to\|W_0\|_{L³(ds\,dy)}>0\) i correction in scaled L3 Oε. To je cijela legalna R³ klasa; nije globalni dokaz za arbitrary u0. Handoff Tε preset, ne biran iz budućih mjerenja.

## 5. Dokaz da ovdje nelinearnost nije mala u starom heat smislu

Odaberi npr. Gaussian h0=Aγ(s)(−y₂,y₁)e^-|y|², θ0=Bη(s)∂₁ e^-|y|², G0=Bη(s)e^-|y|²e1. γ,η smooth compact overlapping nonzero. A,B proizvoljno velike fiksne amplitude. Horizontalni exact advection on θ:
\[
h_0·\nabla_y\theta_0=2AB\gamma\eta\,y_2 e^{-2|y|²}\not\equiv0.
\]
Nije homochiral Beltrami, niti za θ proizvoljnu potrebna shared β constraint. Može se pojaviti jaka lokalna nelinearna proizvodnja. Po A3, c_\varepsilon(V0)→(c_h(h0),h0·∇θ0) u scaled L²; \(\Pi_\varepsilon(\xi_h,\zeta)\to\mathrm{diag}(\Pi_h(\xi_h),1)\) a.e. za ξ_h≠0, bounded, pa dominated Plancherel:
\[
\lim_{\varepsilon\to0}\varepsilon^{1/2}\|\Pi c(V_\varepsilon(0))\|_2
=\|h_0·\nabla_y\theta_0\|_{L²(ds\,dy)}
=|AB|\sqrt{\frac\pi8\int\gamma²\eta² ds}>0 .
\tag{A9}
\]
Horizontalni gradient se poništava, vertikalna nelinearna sila zaista ostaje i fizički L² raste kao ε^-1/2. Za A,B large local derivative može biti velika. Nije old heat-source smallness. Nova referenca plaća **razliku** od stvarnoga nonlinear slice drift-a, ne silom potiskuje drift.

## 6. Pressure, Gram, jojo/trzaj

Na [0,Tε] A1 daje finite p3 action, ∫∥u∥9³ finite; nakon handoffa invariant p3 small-data daje ∫_Tε^∞∥u∥9³ finite. Za svaki fiksni u0 u ovoj class, stvarni u stoga ima finite global M,B iz kojih slijede prethodni p3 absolute work \(\int |J_3|\), global H1/H2 cap, Gram \(\sup_{T,\{A_i\}}m^TG^\dagger m\) bounded by same true pressure action, \(\int\|\mathscr L b\|²\) i finite ukupna varijacija \(C_\Psi'\) po fiksnom terminalu (uniform in terminal for fixed entropy) iz prethodnih izvoda. To je prije dokazani general implication iz finite M,B; ne trošimo ¾D₃. Parametri i bound mogu divergence ε→0; ne tvrdimo uniformnost po ovoj cijeloj expanded obitelji.

M5 pressure frame transfer i relativni p4 Hessian imaju stvarne predznake, **ne pretpostavljamo** individual positive brake; nova non-heat reference omogućuje kontrolu stvarne advekcije kroz handoff, bez izbacivanja tog mehanizma. Nema novog spremljenog 3D vremenskog testa u ovom koraku: A9 analitički egzaktan limit, ne proxy numerical evidence.

**DOKAZANO:** A1–A9, nova velika genuinely nonlinear advection class (fiksni arbitrary radial h-profile s-dependence, arbitrary mean-zero θ0=divG0, fully 3D perturbations). **OPEN:** arbitrary horizontal nonradial and arbitrary large 3D overlaps čiji se nonlinear reference residual još ne kontrolira, singularni A/B global cap. ¾D₃ netaknuto.
