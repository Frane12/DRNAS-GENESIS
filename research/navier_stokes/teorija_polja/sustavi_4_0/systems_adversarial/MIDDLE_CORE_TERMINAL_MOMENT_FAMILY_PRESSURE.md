# DRNAS — Svi terminalni momenti jednog fluida: kritični L³ sat i zajednički tlačni Gram

31.12.2026. **GLOBAL REGULARITY — OPEN; A i B OPEN; ¾D₃ netaknuto.** Nastavak [terminalnog zajedničkog Grama](MIDDLE_CORE_TERMINAL_PASSIVE_JOINT_PRESSURE_GRAM.md) i [terminalnog refiltera A](MAIN_PHYSICAL_REFILTER_A_SPECTRAL_TERMINAL_CLOCK.md). Ovdje je jedna familija fizikalnih tlačnih testova, ne nova familija nezavisnih sila.

## 1. Svi superkritični terminalni momenti imaju isti poznati sat

Neka \(a(t)=K_{T_*,t}u(t)\) bude jedinstvena terminalna pasivna slika, \(a'=-K_{T_*,t}b(t)\) za puni \(b=\nabla p\). Pod A, \(X_j\le M,\ R_j=2^j R_0\), prethodno dokazano \(\|a(t)-u_*\|_2\lesssim_M\nu²/\sqrt{R_j}\), \(\|u(t)\|_\infty\lesssim R_j/\nu,\ \|u(t)\|_{L^{3,\infty}}\lesssim_M\nu\); terminalni trag ima \(\int_{B_r(x_*)}|u_*|²\gtrsim_M\nu²r\). Sve ove hipoteze su A-uvjetne (koje smo dokazali za hipotetski singularni A rep), ne pretpostavljaju se za B.

Markov L∞/L1 kontrakcija čuva slabu L³ ogradu: za prag λ podijeli izvor na \(|u|\le\lambda/2\) i rep; prvi slike ≤λ/2, L1 rep ≤Cν³λ⁻². Chebyshev daje \(|\{|a|>\lambda\}|\lesssim_M\nu³\lambda^{-3}\). I L∞ ograda ostaje. Za p>3,
\[
\|a(t)\|_p^p\lesssim_{M,p}\nu³(R_j/\nu)^{p-3}=\nu^{6-p}R_j^{p-3}.
\]
Za donju, uzmi \(r=L_M\nu²/R_j\) s dovoljno velikim fiksnim L_M: L² pogreška ne može izbrisati lokalnu kinetičku masu \(\gtrsim_M\nu²r\). Hölder u B_r daje donju \( \|a(t)\|_p^p\gtrsim_{M,p}\nu^p r^{3-p}\). Dakle za bilo koji fiksni gladak kutni f na S² s \(0<\min f\le\max f<∞\),
\[
C_{p,f}(t)=\frac1p\int |a|^p f(a/|a|)\asymp_{M,p,f}\nu^{6-p}R_j^{p-3},\quad p>3.
\]
Na n potpunih uzastopnih dovoljno kasnih rekorda
\[
\boxed{\Delta\log C_{p,f}= n(p-3)\log2+O_{M,p,f}(1).}
\tag{1}
\]
Isti fluid ima kontinuum egzaktnih asimptotskih clock uvjeta. Njihovi testovi su \(A_{p,f}(t)=QK^*\nabla_v\Psi_{p,f}(a)/C_{p,f}\), \(\Psi_{p,f}(v)=|v|^pf(v/|v|)/p,\ Q=I-\Pi\). \(-\int\langle b,A_{p,f}\rangle=\Delta\log C_{p,f}\), s punim tlakom i svim povratima. \(\|\nabla_v\Psi\|₂^2\lesssim\|a\|_{2p-2}^{2p-2}\), pa normirani test ima kvadrat \(\lesssim_{M,p,f} R_j/\nu^4\), prirodni Gram iste skale. Nema dodatnog viskoznog troška.

**Neutralne razlike.** \(A_{p,f}/(p-3)-A_{q,g}/(q-3)\) pod A imaju zajednički potpisani rad O(1) na n rekorda. Za isti p i različite pozitivne f,g, čak **bez A** \(\Delta\log(C_{p,f}/C_{p,g})\) omeđen je konstantom jer je kutni omjer omeđen. Dakle B također ima proizvoljno mnogo točnih neutralnih kutnih testova (na regularnim prefiksima, nenulti moment). Ne pretpostavlja se ni za B da sam rad trenutno mora biti nula. Neodređeni rub mora ostati u svakoj konačnoj certificiranoj optimizaciji.

## 2. Kritični L³ sat je još jači: jedna pozitivna kutna mjera

Pod A terminalni u_* ima slabu L³ gornju ogradu i lokalnu masu iz §1. To implicira i globalnu donju raspodjelu za sve dovoljno velike λ:
\[
c_M\nu³/\lambda³\le |\{|u_*|>\lambda\}|\le C_M\nu³/\lambda³.
\tag{2}
\]
Dokaz donje: u B_r odvoji amplitudu ≤αν/r (daje najviše Cα²ν²r), te amplitudu >Lν/r (globalni slabi L³ daje kinetički rep ≤Cν²r/L). Odabirom α malene i L velikog ostaje u srednjem amplitudnom razredu najmanje cν²r. Svaka točka nosi ≤L²ν²/r², pa je volumen ≥cr³. Postavi r=αν/λ. To radi za sve male r, ne samo uzorkovane sfere.

Neka \(M_j=M_0R_j/\nu\) ≥\(\|a(t)\|_\infty\), a \(b_j=\operatorname{clip}_{M_j}u_*\) je radijalna projekcija na kuglu u prostoru brzina. (Ovdje b_j nije tlačna sila.) \(\|a-b_j\|₂\le\|a-u_*\|₂\) jer a leži u kugli; \(\|b_j\|_4²,\|a\|_4²\lesssim_M\nu\sqrt{R_j}\). Za \(C_{3,f}(t)=\frac13\int |a|³ f(\hat a)\) i gladak f (može biti potpisan), \(D\Psi_{3,f}=O_f(|v|²)\), stoga:
\[
\left|C_{3,f}(t)-\int \Psi_{3,f}(b_j)\right|\lesssim_{M,f}\nu³.
\]
Layer-cake amplitudnog reza točno daje \(\int \Psi_{3,f}(b_j)=\int_0^{M_j}\lambda²\int_{|u_*|>\lambda} f(\hat u_*)\,dx\,d\lambda\). Za f=1, iz (2),
\[
\boxed{c_M n-C_M\le\nu^{-3}[C_3(t_{a+n})-C_3(t_a)]\le C_M n+C_M.}
\tag{3}
\]
Ovo je linearni, a ne log C_3 sat; vrijedi na svim dovoljno kasnim rastućim blokovima. Prirodni kritični tlačni test \(\nu^{-3}QK^*D\Psi_{3,f}(a)\) ima normu² O_M(R_j/ν⁴), jer \(\|a\|_4^4\lesssim_M\nu² R_j\). Ne pretpostavlja se da je koeficijent u (3) univerzalan.

Još važnije, svi kutni momenti dijele jednu pozitivnu mjeru
\[
d\mu_{a,n}(\theta)=\frac1{\nu³ n}\int_{M_a}^{M_{a+n}}\!\lambda²\int_{|u_*|>\lambda}\delta_{\hat u_*(x)}(d\theta)\,dx\,d\lambda .
\]
Masa je među pozitivnim M-ovisnim konstantama. Egzaktni tlak daje
\[
-\frac1{\nu³n}\int_{t_a}^{t_{a+n}}\langle b,QK^*D\Psi_{3,f}(a)\rangle
=\int_{S²} f\,d\mu_{a,n}+O_{M,f}(1/n).
\tag{4}
\]
Dakle nije dopušteno samostalno birati rad svakog momenta. Za \(f(\theta)=\theta_i\theta_j\), matrica blokovskih kritičnih radova skoro je PSD (pogreška O(1/n)), trag ima pozitivan donji i konačan gornji bound. Za svaku nenegativnu kutnu polinomsku funkciju slijedi nenegativan moment, a za partition of unity momenti se točno zbrajaju. Ovo daje stvarni konačni momentni/SDP ili SAT/UNSAT test unutar izabranih sondi, ali konačna apstraktna kompatibilnost nije sama ostvarivost pune 3DNS. Ne proglašava se da je kutna mjera neovisna o bloku.

## 3. Jedna zajednička kvadratna gornja ograda koja se samo zaoštrava

Koristimo isti \(\mathfrak F=\Phi-C_{4,1}\), \(H_t=Q(q(u)-K^*q(a))/\mathfrak F\), \(y=-n^{-1}\int\langle b,H_t\rangle\), \(w=n^{-1}\int\nu\|b\|²/\mathfrak F\) iz prethodnog zajedničkog Grama. Dodaj konačan izbor sondi \(A_i\) iz (1) i (4), ili njihove neutralne razlike. Definiraj stvarne \(x_i=-n^{-1}\int\langle b,A_i\rangle\) (točni rubovi, ili rigorozni intervali); Gram A_{ij}=n^{-1}\int(\mathfrak F/\nu)\langle A_i,A_j\rangle, križni c_i s H_t i D=n^{-1}\int(\mathfrak F/\nu)\|H_t\|². Sve su to isti stvarni testovi iste sile.
Za bilo koji λ∈R^m, iz egzaktne jednakosti sparivanja i dovršenja kvadrata s istim c_θ iz prethodnog rada:
\[
y-c_\theta w\le \lambda^\top x+\frac{D-2\lambda^\top c+\lambda^\top A\lambda}{4c_\theta}.
\tag{5}
\]
Lijevo već ima puni originalni pressure loss (alternative completion, ne nova rezerva). Optimalno λ=A^\dagger(c-2c_\theta x) daje
\[
\boxed{U_{\rm multi}=c^\top A^\dagger x+\frac{D-c^\top A^\dagger c}{4c_\theta}
-c_\theta x^\top A^\dagger x .}
\tag{6}
\]
Rangovi se čitaju u prostoru slike; x i c su u njemu jer su stvarna sparivanja. Pri dodavanju sonde, stari λ proširen nulom je i dalje dopušten, pa optimalna gornja ograda **ne može postati slabija** (za iste stvarne x i blok). To je točan način proširenja svih fizičkih momenata bez dvostrukog trošenja tlaka. Pri numeričkom rangu i aproksimaciji x, ne smije se izgubiti \(|\lambda|\) puta rubna pogreška.

Pod A lijeva strana (5) iz prethodne log bilance zahtijeva ≥log2+δ_M za fiksni θ>0 i dovoljno velike n. Ako se iz pune dinamike dobije \(U_{\rm multi}\le\log2+o(1)\) na zajedničkom nizu blokova, A isključen. **Još nedokazano:** takva opća gornja ograda. U B neutralne kutne razlike su i dalje dokazano raspoložive bez ograničenog sata, uz izvorni adaptivni log Φ okvir. Za B koji ima \(\sum_i X_i\sqrt{1+X_i}/\sqrt{R_i}<∞\), prethodna pressure L¹ L² ograda osigurava jaki terminalni trag Duhamelom; zatim stvarna lokalna masa \(F(r)=\int_{B_r}|u_*|²\) i pressure tail \(\epsilon(t)=\int_t^{T_*}\|b\|₂\) daju adaptivnu donju \(\int|a|^p\ge |B_r|^{1-p/2}(\sqrt{F(r)}-\epsilon(t))_+^p\). Nema pretpostavke A-ove terminalne koncentracije u općem B.

**Za solver:** za blokovski (5) s p3 sondama može se koristiti stvarna PSD matrica i opći pozitivni kutni momenti iz (4). Za negativni kutni f, x_f≤O_f(1/n); pozitivni maseni bound koristi se s ispravnim predznakom. Time je dopušteno tražiti \(\lambda\) u konačnom prostoru, sa semidefinite/positivity ograničenjima na nepoznatu jednu kutnu mjeru. Potreban je univerzalni certifikat na stvarnim PDE Gramovima, ne samo rješivost skalarnih matrica. Samo visoki postotak obuhvaćenog tlaka ne znači \(U_{\rm multi}\) ispod log2.

## 4. NEMESIS: 49 testova istoga tlaka, ne 49 novih uvjeta na fluid

Ista stvarna 2D3C kontrola iz prethodnog rada, t=0,T=1,\(\nu=.02,\ u_h=e^{-\nu t}(\sin y,\sin x),w_0=\cos x+\cos y-\cos(x+y)\), puni Poissonov \(b_0\). Svi \(K^*\nabla_v \Psi(a)\) iz pune forward/backward integracije istog horizontalnog drifta. Vertikalni nema umjetni izvor. U ovoj provjeri radovi su **nenormirani** u jednom izvornom času; to nije A blok.

Mala familija: dva izvorna testa (p4 centar, relativni p4), tri pozitivne dijagonalne četvrte entropije, radijalni p6, p8 i anizotropni p6. N12 dt=.0025: 39.90898% → 73.71985% (5) → 88.03677% (8). N8 dt=.005: 39.88303% → 73.71416% → 88.04855%.

Iscrpan **simetrijski relevantan** polinomski skup: monomi \(v_x^\alpha v_y^\beta v_z^\gamma\) ukupnog stupnja 4,6,8 sa z-parnim \(\gamma\) i nenultim horizontalnim stupnjem; osim dva osnovna testa 8+15+24 monoma (49 testova, rang 48). U ovoj putanji horizontalne slike su neparne, vertikalna parna pod \((x,y)\mapsto(-x,-y)\); monomi s neparnim horizontalnim stupnjem daju horizontalne gradijente parne, ortogonalne stvarnom neparnom b. Čisti z monomi imaju nulti rad jer b_z=0, Q na k_z=0. Zato je ovo iscrpan tlak-relevantan skup **u toj kontroli**, ne svih mogućih 3D momenata. Polinomski gradientni span može se realizirati pozitivnim koercivnim entropijama \(|v|^p/p\pm\epsilon m(v)\) s dovoljno malim ε, bez tvrdnje da pojedinačni signed monom ima poznati log rate.

| Skup, kumulativni rang | N8 dt=.005 | N12 dt=.0025 |
|---|---:|---:|
| izvorni rang 2 | 39.8830% | 39.9090% |
| svi degree4, rang 9 | 73.7925% | 73.7971% |
| degree6, rang 24 | 97.7817% | 97.8265% |
| degree8, rang 48 | 99.4409% | 99.6315% |

Postotak je \(\|\operatorname{proj}_{\operatorname{span}}b_0\|²/\|b_0\|²,\ \|b_0\|²=.5\), minimalna kvadratna cijena svih izmjerenih radova zajedno. Prostorni Fourierovi produkti evaluirani na 8N+1 kvadraturi; Galerkin integracija dt/2. Reortogonalizacija dva prolaza i rank-tolerancija \(10^{-14}\) relativnog kvadrata; neki dodatni smjerovi mali (near-dependence), nema intervalne potvrde kondicioniranja. Ne tumačiti 99.63% kao dokaz regularnosti niti kao dopušteno približavanje cijele kontinuumske sile u svim poljima. To je potpisani finite snapshot test mehanizma. [Kod](terminal_moment_pressure_family/reproduce.js), [rezultati](terminal_moment_pressure_family/results.json).

## 5. Granica svih momenata i fizičko značenje

Za fiksnu konačnu terminalnu oznaku mase (ne beskonačnu masu R³ na nuli), pushforward distribucija a(t) u prostoru brzina ima slabu continuity jednadžbu s brzinskim driftom \(-K b\) uvjetovano na a. Momentna mjerenja vide gradijentni dio tog uvjetovanog drifta; mogući divergence-free current u prostoru brzina nije vidljiv iz samih skalarnih momenata. Povlačenje K^* i Q dodatno određuje koje komponente stvarne prostorne tlačne sile su u spanu. Ne tvrdi se da su svi momenti kompletni u općem 3D. Treba pratiti i preostali stvarni negativni kvadrat te fizičku obnovu.

DOKAZANO (1)–(4) pod prethodno dokazanim A nužnostima; (5)–(6) točna univerzalna Hilbertova algebra; B neutralni kutni testovi bez A; NEMESIS konačni dokaz mogućnosti velikog obuhvata istog tlaka. OPEN: iz pune dinamike izvesti univerzalni ili dovoljno česti cap (6), uključujući stvarni tlak, pripremu i sve prostorne primopredaje, pa isključiti A ili B. GLOBAL REGULARITY — OPEN; ¾D₃ netaknuto.
