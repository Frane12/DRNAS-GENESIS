# DRNAS — Preklapajuće velike početne klase: toplinski referentni stres, puni tlak i trzaj

31.12.2026. **DOKAZANO GLOBALNO REGULARNO za ovdje definirane klase; opći problem OPEN; ¾D₃ netaknuto.** Nastavak [kompozitnih klasa](MIDDLE_CORE_PRESSURE_ZONE_COMPOSITE_GLOBAL_CLASS.md) i [momentnog jojo mehanizma](MIDDLE_CORE_PRESSURE_MOMENT_FIRST_REGULAR_CLASS_AND_JERK.md). Pri kraju uključujemo zasebno auditirane jače p3 konstante iz dostavljenog PDF-a u povezanom CORE auditu. Toplinski referentni fluid je analitički test, **nije** tvrdnja da on predstavlja stvarni puni NS. Srodna poznata literatura: [Chemin–Gallagher](https://arxiv.org/abs/math/0611044), [sporo promjenjiv veliki podatak](https://arxiv.org/abs/0710.5408); ne polažemo tvrdnju prvenstva.

## 1. Novi početni kriterij s toplinskim referentnim poljem

Prethodni p3 cross-stress teorem (2)–(4) vrijedi za bilo koji regularni solenoidalni referentni v s \(\Pi(v_t-\nu\Delta v+\operatorname{div}(v\otimes v))=\Pi\operatorname{div}T\). Posebno \(v=e^{\nu t\Delta}u_0,\ w=u-v,\ w(0)=0\), \(T\) može biti bilo koji stvarni efektivni stres s \(\Pi\operatorname{div}T=\Pi\operatorname{div}(v\otimes v)\). Tada na punoj stvarnoj NS putanji ista relativna p3 bilanca kao ranije, i bootstrap:
\[
\mathfrak A=\frac{64 a_{\rm mix}³}{9\nu²}\int_0^\infty\|v\|_9³,\quad
\mathfrak B=\frac{64 b_{\rm mix}³}{27\nu²}\int_0^\infty\|T\|_{9/4}³,\quad M_*=(\eta\nu)³/3,
\]
\[
\boxed{\mathfrak B e^{\mathfrak A}<M_*\ \Longrightarrow\ u_0 \text{ globalno regularan}.}
\tag{G1}
\]
\[ \sup_t\|w\|_3³/3\le\mathfrak B e^\mathfrak A,\quad
\int\|w\|_9³\le(4s_3²/\nu)\mathfrak B(1+\mathfrak A e^\mathfrak A).\]
Konstante su iz prethodnog rada (\(s_3=3S/2,\eta=1/(3P_{9/4}S)\), \(a_{\rm mix}=2(1+P_R)s_3^{1/3}\), \(b_{\rm mix}=(2+P_R)s_3^{1/3}\)). Ovo je izričit heat-reference certifikat iz početnog podatka, nije nužan uvjet. Dopušteno je i mali početni w₀ kao ranije. Dovoljno je kontrolirati T do konačnog handoffa, ali niže klase imaju izravno konačan globalni budžet. Ako za T vrijedi čak \(\operatorname{div}T=\operatorname{div}(v\otimes v)\), ne mijenja se ni kanonski tlak referentnog stresa.

## 2. Izdužena gotovo usmjerena, potpuno 3D klasa s velikim L³

Fiksni proizvoljni Schwartzov potencijal \(\Psi=(\psi_2,\psi_3)(z,y)\) sa \(z\in\mathbb R,y=(x_2,x_3)\in\mathbb R²\), \(F=\operatorname{div}_y\Psi\not\equiv0,\ G=-\partial_z\Psi\). Za \(\varepsilon\in(0,1]\), fizički \(z=\varepsilon x_1\) i amplitude \(a_\varepsilon\), definiraj jedan početni podatak:
\[
u_0^\varepsilon(x)=a_\varepsilon\,(F(\varepsilon x_1,y),\ \varepsilon G(\varepsilon x_1,y)).
\tag{G2}
\]
Egzaktno \(\partial_1 u_1+\operatorname{div}_y u_\perp=a_\varepsilon\varepsilon(\partial_z F+\operatorname{div}_y G)=0\). Svi podaci finite-energy Schwartz, mogu imati potpuno 3D strukturu, ne pretpostavlja se osna/planska simetrija niti nezavisne zone. Mogu sadržavati proizvoljno preklopljene potencijale. Norme
\[
\|u_0^\varepsilon\|_3\ge a_\varepsilon\varepsilon^{-1/3}\|F\|_3,\quad
E(u_0^\varepsilon)\asymp_\Psi a_\varepsilon²/\varepsilon .
\]

Toplinski v ima isti oblik s \(F_t,G_t\) iz \(e^{\nu t\Delta_y+\nu\varepsilon²t\partial_z²}\). Za sve fixed Schwartz derivacije, slow heat Lp/mixed-norm kontrakcija, transverse heat L¹→L^p s raspadom \((1+\nu t)^{-(1-1/p)}\) u dvije dimenzije. Stoga
\[
\|v\|_{L³_tL9_x}\le C_\Psi\nu^{-1/3}a_\varepsilon\varepsilon^{-1/9}.
\]
Dominantni \(v_1²e_1\otimes e_1\) nosi velik stres, ali stvarna divergencija mu je mala. Zamijeni samo taj dio tenzorom s komponentama \(T_{1,\perp}=a_\varepsilon²\varepsilon\,\nabla_y\Delta_y^{-1}\partial_z(F_t²)(z,y)\), ostalo zadrži originalno. Tada \(\operatorname{div}T=\operatorname{div}(v\otimes v)\) **točno**, ne samo projicirano. Ovdje \(\Delta_y^{-1}\) je 2D Newtonov operator, \(\operatorname{div}_y\nabla_y\Delta_y^{-1}=I\). Kernel \((2\pi)^{-1}y/|y|²\) rascijepi se na near L1 i far L^{9/4} (p>2). Stoga po z:
\[
\|\nabla_y\Delta_y^{-1}H\|_{L^{9/4}_y}\le\|H\|_{L^{9/4}_y}+C_{\rm far}\|H\|_{L¹_y},\quad
C_{\rm far}=(2\pi)^{1/p-1}(p-2)^{-1/p},\ p=9/4.
\]
Za \(H=\partial_z F_t²\), mixed \(L_z^pL_y^1\) pada barem (1+t)^-1 iz dvaju \(L_z^{2p}L_y²\) faktora, a puni Lp iz dvaju L2p. Cubed time integral konačan jednoliko po ε. Preostali cross članovi su reda \(a²\varepsilon F_t G_t\) i \(a²\varepsilon²G_t⊗G_t\); isti heat raspad. Dakle
\[
\boxed{\|T\|_{L³_tL^{9/4}_x}\le C_\Psi\nu^{-1/3}a_\varepsilon²\varepsilon^{5/9}.}
\tag{G3}
\]
Dominantni član nije izbrisan nego je stvarno ekvivalentno prepisan. Puni tlak nije zanemaren. Za \(a_\varepsilon=\nu A\varepsilon^\alpha\), fiksni A>0 i \(1/9\le\alpha<1/3\), \(\mathfrak A=O_\Psi(A³\varepsilon^{3\alpha-1/3})\) omeđen, \(\mathfrak B/\nu³=O_\Psi(A^6\varepsilon^{6\alpha+5/3})\to0\). (G1) stoga dokazano prolazi za dovoljno male ε, dok \(\|u_0^\varepsilon\|_3/\nu\to∞\). Uz α=1/9 moguć je i umjereni logaritamski rast A³≤c log(1/ε) s dovoljno malom c. Nema pretpostavke male ukupne norme.

## 3. Konačna mala cijena punog stvarnog tlaka i opći pressure criterion

U (G2)-(G3) \(\operatorname{div}T=\operatorname{div}(v\otimes v)\), stoga \(\mathcal R T=p[v]\) kanonski. Za isti stvarni \(u=v+w\),
\[
p[u]=\mathcal R(T+v\otimes w+w\otimes v+w\otimes w).
\]
Iz (G1), \(\|w\|_{L^\infty L3}=O_{\Psi,A}(\nu\varepsilon^{2\alpha+5/9})\), \(\|w\|_{L³L9}=O_{\Psi,A}(\nu^{2/3}\varepsilon^{2\alpha+5/9})\). Puni tlak dakle
\[
\boxed{\|p[u]\|_{L³_tL^{9/4}_x}\lesssim_{\Psi,A}\nu^{5/3}\varepsilon^{2\alpha+5/9}\to0.}
\tag{G4}
\]
Iz drugog polja ne dolazi druga tlačna rezerva. Ovo je stvarno u R³, ne može se automatski prenijeti na periodički poprečni zero mode.

**Poznati pressure-Serrin tip kriterija, samostalan p3 dokaz:** za bilo koji glatki stvarni 3DNS prefiks \(|J_3|\le s_3^{1/3}\|p\|_{9/4}D_m^{2/3}\), isti p3 ledger daje
\[
L_3'+\nu D_g+\nu D_m/2\le\frac{16s_3}{27\nu²}\|p\|_{9/4}³.
\]
Stoga \(\int_0^{T_*}\|p\|_{9/4}³<∞\) jamči \(\int\|u\|_9³<∞\), pa enstrofijski Gronwall i nastavak. Nije dokazano da obična energija uvijek plaća taj pressure norm. U klasi (G2) to dokazujemo stvarnom efektivnom divergencijom i relativnim p3 certifikatom; pressure norm može biti mala iako je L3 početno proizvoljno velika.

## 4. Konkretan početni Gaussov certifikat iz konservativnih konstanti

ν=1, \(\Psi=(e^{-|y|²-z²},0)\), \(\varepsilon=10^{-18}\), \(a=\varepsilon^{1/4}\). Ovo nije više prostorno odvojenih profila. \(\|F(0)\|_3³=8\pi/27\) pa \(\|u_0\|_3\ge10^{1.5}(8\pi/27)^{1/3}>30\).

Za \(B=1+4t\), transverse \(\phi_t=B^{-1}e^{-|y|²/B}\), \(f_t=\partial_{y_2}\phi_t\); \(\|\phi_t\|_\infty=B^{-1}\), L1=π; \(\|f_t\|_\infty\le B^{-3/2}\), L1=2√π B^-1/2. Slow Gaussian norme i derivacije kontrahiraju. Interpolacija L1/L∞ i integracija \(B^{-\gamma}\) daju konservativno:
\(\|v\|_{L³L9}\le6 a\varepsilon^{-1/9}\) (f term ≤2, εφ term ≤4ε);
\(\|T\|_{L³L^{9/4}}\le32a²\varepsilon^{5/9}\) (dominantni inverse div ≤12, dva mixed ≤8, transverse ≤4ε, Cfar<1). Npr. za p=9/4, \(\|f²\|_p\le2B^{-23/9},\ \|f²\|_1\le4B^{-2}\), \(\|\partial_z\chi_t²\|_p\le4\), pa dominantni faktor ≤24B^-2, L³t<12. Ove su grube, lako provjerljive analitičke granice. \(\|v\|_{L³L9}<.02\), \(\|T\|_{L³L^{9/4}}\le32\cdot10^{-19}\), \(a_{\rm mix}<18,\ b_{\rm mix}<10,\ \eta>1/6\) iz prethodnih konstanti. Stoga \(\mathfrak A<1,\ \mathfrak B<10^{-47}\), \(\mathfrak B e^\mathfrak A<M_*\). Egzaktan globalni dokaz ovog velikog početnog podatka (brojčani sigurnosni rubovi su konservativni; ekstremna geometrija). Isotropna NS skala nakon konstrukcije čuva L³/prirodni certifikat i može podići početnu lokalnu amplitudu/enstrofiju koliko god želimo - to je legalni novi početni podatak, ne namješteni razvoj pojedinog fluida.

## 5. Još šire: proizvoljna mikroskopska 3D Fourierova geometrija

Neka \(V\) bude bilo koji nenulti realni mean-zero solenoidalni konačni Fourierov trigonometrijski polinom na T³ (sve tri koordinate i proizvoljni smjerovi), \(\operatorname{curl}A=V\) njegov konačni periodički potencijal sa srednjakom nula, χ nenulta realna Schwartzova ovojnica s kompaktnom Fourierovom potporom. Postavi 
\[
u_0^\varepsilon=a_\varepsilon\operatorname{curl}[\chi(\varepsilon x)A(x)]
=a_\varepsilon[\chi(\varepsilon x)V(x)+\varepsilon\nabla\chi(\varepsilon x)\times A(x)] .
\tag{G5}
\]
Ovo je legalni R³ podatak. Za ε dovoljno mali Fourierova potpora u fiksnom kompaktnom prstenu odvojenom od nule. \(\|u_0^\varepsilon\|_p\lesssim a_\varepsilon\varepsilon^{-3/p}\), a periodički averaging i ε-korekcija daju \(\|u_0^\varepsilon\|_3\asymp a_\varepsilon/\varepsilon\). 

Heat semigroup s fiksnom glatkom potporom odvojenom od nule ima Lp normu \(Ce^{-c\nu t}\): multiplikator \(e^{-\nu t|k|²}\varphi(k)\), \(\varphi=1\) na potpori, ima kernel L¹ kontroliran konačnim brojem L² derivacija, sve su polinom t puta eksponencijalni pad. Stoga 
\[
\|v\|_{L³L9}\lesssim\nu^{-1/3}a_\varepsilon\varepsilon^{-1/3},\quad
\|v\otimes v\|_{L³L^{9/4}}\lesssim\nu^{-1/3}a_\varepsilon²\varepsilon^{-4/3}.
\]
Biramo \(T=v\otimes v\) bez dodatnog poništenja. Za \(a_\varepsilon=\nu A\varepsilon^\alpha,\ 2/3<\alpha<1\), \(\mathfrak A\lesssim A³\varepsilon^{3\alpha-1}\), \(\mathfrak B/\nu³\lesssim A^6\varepsilon^{6\alpha-4}\to0\). Na granici α=2/3 dovoljno mali fiksni A također prolazi. Puna zajednička dinamika globalna, \(\|u_0^\varepsilon\|_3/\nu\asymp A\varepsilon^{\alpha-1}\to∞\). Ovo je dokaz za **bilo koji fiksni konačni mikro-uzorak**, ne samo skoro paralelne strukture, dok širina ovojnice i amplitudni odnos zadovolje certifikat. Ne tvrdi se da proizvoljan nerazrijeđeni veliki uzorak automatski zadovoljava G1.

**Dopuna (G5).** Srednjak nula potencijala potreban je za tvrdnju o fiksnom prstenu. Dodavanje konstante $\bar A$ prije lokalizacije stvara niski član $a_\varepsilon\varepsilon\nabla\chi(\varepsilon x)\times\bar A$. Njegov toplinski razvoj skaliranjem ima norme $O(a_\varepsilon\nu^{-1/3})$ u $L^3_tL^9_x$ i $O(a_\varepsilon\nu^{-1/6})$ u $L^6_tL^{9/2}_x$. Trokutna nejednakost za cijeli $v$ prije kvadriranja druge norme zadržava sve miješane članove. Stoga isti rezultat za regularnost vrijedi i za taj izbor. [Neovisni CORE audit](MIDDLE_CORE_P3_GRAM_JERK_INDEPENDENT_AUDIT.md) daje detalje na str. 9.

## 6. Egzaktne finite-window ograde jojo/trzaja u obje klase

Fiksni T, k i p≥3; \(\nu,\Psi,V,\chi\) fiksni. Oznake \(a=a_\varepsilon\to0,\ d_s=1,\sigma=\varepsilon\) za G2; \(d_s=3,\sigma=1\) za G5. Tada
\[
\sup_{t\le T}\|v\|_{W^{k,\infty}}\lesssim a,\quad
\|v\|_{W^{k,p}}\lesssim a\varepsilon^{-d_s/p},\quad
\|T_{\rm eff}\|_{W^{k,\infty}}\lesssim a²\sigma,\quad
\|T_{\rm eff}\|_{W^{k,p}}\lesssim a²\sigma\varepsilon^{-d_s/p}.
\]
Isto za fiksni broj vremenskih izvoda reference i stresa. U G2 kernel inverse-div near integrabilan, far bounded s L1_y izvora za L∞; p>2 za far Lp. U G5 obični produktni heat stres, bez obrata predznaka.

Iz egzaktne mild razlike s projekcijom
\(w=-\int_0^t e^{\nu(t-s)\Delta}\Pi\div[T_{\rm eff}+v\otimes w+w\otimes v+w\otimes w]\,ds\).
Oseen L1 kernel bound \(C(\nu(t-s))^{-1/2}\): direktni gradijent heat, a projected dio \(\int_{\nu(t-s)}^\infty\nabla³ e^{r\Delta}dr\), isti L1 bound. W^{k,∞} Banach algebra i mali a na fiksnom T daju bootstrap \(\sup\|w\|_{W^{k,\infty}}\lesssim_T a²\sigma\). Miješani W^{k,p} produkt s već dobivenim W∞ daje
\[
\sup_{t\le T}\|w\|_{W^{k,p}}\lesssim_T a²\sigma\varepsilon^{-d_s/p}.
\tag{J6}
\]
Nema ograde uniformne u proizvoljno rastućem T iz ovog koraka. Ovo je stvarni u, ne numerički prediktor.

Za \(\Pi\div,Q\div\) mapping \(W^{k+2,\infty}\to W^{k,\infty}\) točno se može koristiti heat kernel split \(\int_0^1\nabla³ e^{r\Delta}F\) (dvije derivacije premjestiti na F, ostaje r^-1/2) i \(\int_1^\infty\) r^-3/2. Iz (J6), jednadžbe w i stvarnog \(b[u]= -Q\div(T_{\rm eff}+v\otimes w+w\otimes v+w\otimes w)\) slijedi za fiksni T:
\[
\boxed{\sup_{t\le T}\big(\|b[u]\|_{W^{k,\infty}}+\|\mathscr L b[u]\|_{W^{k,\infty}}\big)\lesssim_T a²\sigma,\quad
\|b[u]-b[v]\|_\infty+\|\mathscr L_u b[u]-\mathscr L_v b[v]\|_\infty\lesssim_T a³\sigma.}
\tag{J7}
\]
Za vremenske izvode koristi \(w_t\) iz projected full difference, O(a²σ) u W^{k,∞} uz dva viša glatka izvoda, zatim \(b_t\) iz stvarnog tensor deriviranja. \(\mathscr L_u b=b_t+u·∇b-\nuΔb\) sa svim komutatorima iz prethodnog izvještaja; nije samo \(u_{tt}\). Puni pressure jerk je mali **relativno prema toj klasi**, ne zaključuje se nulti materijalni trzaj ili univerzalni znak.

Za fiksni terminal T, \(\mathbf a(t)=K^u(T,t)u(t)\). Iz (J6) i \(v_t-\nuΔv=0\),
\(\|\mathbf a(t)-v(T)\|_p\le \|w(t)\|_p+\int_t^T\|u·∇v\|_p\lesssim a²\sigma\varepsilon^{-d_s/p}\). U G2 normirani v·∇v ima ε faktor iz glavnog smjera; G5 σ=1. \(v(T)\) Lp≥c_T a ε^-d_s/p: u G2 slow heat konvergira identitetu u reskaliranim koordinatama, nonzero F transverse heat ostaje nonzero; G5 razlika v(T) od \(a\chi(\varepsilon x)e^{\nu TΔ}V(x)\) je O(aε ε^-d_s/p) po heat convolution i pomaku ovojnice, periodic averaging. Stoga za fiksni p≥4 \(C_p(t)=\frac1p\int|\mathbf a|^p\asymp_T a^p \varepsilon^{-d_s}\). Iz egzaktnog momentnog jerk (J3), pressure contraction, moment norms (za p−2≥2 koristi i običnu L2 energiju/interpolaciju),
\[
\boxed{\sup_{t\le T}\frac{|C_p'|+|C_p''|}{C_p}\lesssim_{\Psi,V,T,p,\nu} a\sigma.}
\tag{J8}
\]
Relativni pressure-driven jojo signal i zakrivljenost su dakle mali na fiksnom prozoru i za proizvoljno veliku ukupnu početnu L³ normu. Nije zabranjen obrat (znak može biti bilo koji). Pokriva p≥4 u ovoj izvedbi, p3 zasebno traži L1/pressure L2 kontrolu ili prethodni signed L3 budget.

**Dopuna (J8) za kritični moment.** Uz iste fiksne prozore, u (J6) uzmemo $p=3$ i dovoljno prostornih izvoda. Primjenom $Q$ u $L^3$ na derivacije stresa, s $w_t$ iz jednadžbe razlike, dobivamo $\|Kb\|_3+\|K\mathscr L b\|_3\lesssim_T a^2\sigma\varepsilon^{-d_s/3}$. Za Hessianov član vrijedi $\int |D^2\Psi_3(\mathbf a)[Kb,Kb]|\le2\|\mathbf a\|_3\|Kb\|_3^2$. Drugi je član omeđen s $\|\mathbf a\|_3^2\|K\mathscr L b\|_3$. Nakon dijeljenja donjom ogradom za $C_3$ dobivamo (J8) i za $p=3$. Konstante mogu ovisiti o terminalu.

Mogući certifikat predikcije: koristi reference \(K^v\), \(b[v]\), \(\mathscr L_v b[v]\) za *procjenu* stvarnog C′,C″ preko (J3), ne kao točni C′ referentnog toplinskog polja (v nije NS). Razlika pasivnih propagatora iz Duhamel \((K^u-K^v)f=-\int K^u(w\cdot\nabla K^v f)\), (J6)-(J7) i Lipschitz q daju na fiksnom T pogrešku prvog/drugog pressure signala reda \(a^{p+2}\sigma\varepsilon^{-d_s}\) (relativno \(O(a²\sigma)\), p≥4; konačni constants iz stvarnih smooth bounds). Ako dva verificirana referentna signed signala s marginom većom od te ograde imaju suprotni znak, to omeđuje stvarni obrat. Nije izvedena svaka konkretna intervalna margin za R³. Time korisnikova "vremenska prognoza iz dinamike" ima legalni matematički put bez pretpostavljanja budućeg predznaka.

## 7. NEMESIS: puni 3D periodic finite test elongacije i egzaktni geometrijski obrat

Periodic kontrola u \((z,y_2,y_3)\in T³\), fizički k=(ε n₁,n₂,n₃). U (G2) odaberi \(\psi_2=\cos z\cos y_2\cos y_3,\ \psi_3=\cos(z+y_2)\cos y_3\), \(a=\varepsilon^{1/4},\nu=1\). Solenoidalno na svim modovima, puna Galerkin NSE konvekcija i kanonski tlak, 3D (ne 2D3C), t∈[0,.5]. N2 dt=.01 i N3 dt=.005, cijeli spectral triad proizvodi, 4N+1 kvadratura za quartic; \(b_t=-Q[(u_t·∇)u+(u·∇)u_t]\), stvarni \(\mathscr L b=b_t+u·∇b-\nuΔb\), ne razlika presjeka. Korišten prostorni srednjak. [Kod](heat_reference_overlap_jerk/reproduce.js), [rezultati](heat_reference_overlap_jerk/results.json).

| ε | max ‖b‖₂ | max ‖ℒ b‖₂ | max ‖u−heat‖₂ | max ‖ℒb‖₂/(a²ε) |
|---:|---:|---:|---:|---:|
| .5 | .1162987 | .2678430 | .0124892 | .7575744 |
| .25 | .0284300 | .0893520 | .00472537 | .7148158 |
| .125 | .00843926 | .0313209 | .00171200 | .7087106 |
| .0625 | .00281944 | .01105445 | .00060981 | .7074848 |

N3 energy residual <4e−16, divergence <9e−17; konačni outer tail najviše 2.31e−7 (ε=.5), ε=.0625 1.83e−11. Scaling gradient i materijalna regeneracija potvrđuju kvalitativnu finitu kontrolu. Ovo nije kontinuumski prostorni certifikat. U periodic transverse geometriji postoji zero-mode tlačni doprinos, što nije R³ inverse-div proof; zato ne prenosi raw p Lp norm na G4.

**Trzaj tlačnog rada, egzaktno inicialno.** \(J_4=-\int |u|² u\cdot b\). Početni modovi imaju isti \(|k|²=\varepsilon²+2\), pa \(J_4(0)=0\) i viskozni dio Eulerovog \(J_4'(0)\) nestaje (jednoliko heat scaling na izvoru). Neviskozni \(J_4'(0)/a^6\) karakteriziran punim Poissonom, do modova ±3 i svi produkti, izračunat **racionalno** BigInt bez truncating međumodova. Rezultati:
\(\varepsilon=.5:-89519/33587200<0\);
\(.25:3499424339/44007851819008>0\);
\(.125:159066219490771/2141330231577804800>0\);
\(.0625:941982030131734513/43149747730807454171136>0\).
N3 početni rezultati se poklapaju do rounding; N2 za ε=.25 daje **krivi** početni J4′ predznak zbog izgubljenog pressure source moda, sačuvan FAIL. Finite kasni J4 na tim kontrolama malen i znak spatial REFINE. Nije dokaz o \(u_{tt}\) znaku.

Budući da je točan racionalni \(J_4'(0)/a^6\) kontinuitetan u ε>0, bisekcija s egzaktnim predznacima daje najmanje jedan **geometrijski** zero u \([295985/1048576,\ 295986/1048576]\) = [0.2822732925,0.2822742462]. Na rubovima signed vrijednosti +2.4828e−9 i −6.6873e−10 iz egzaktnog rationals (ne rounding odlučivanje). Ovo je potvrđeni početni signal prijelaza s promjenom oblika, ne univerzalno vrijeme obrata niti jedinstvenost svih korijena.

[Neovisni CORE audit](MIDDLE_CORE_P3_GRAM_JERK_INDEPENDENT_AUDIT.md) daje strožu ogradu $0.28227404385402<\varepsilon_*<0.28227404385404$ i dokazuje jedinstvenost pozitivnog geometrijskog prijelaza egzaktnim polinomom. To je zasebna tvrdnja od vremenskog obrata.

## 8. Status i prioritet

**DOKAZANO (G1)–(G5)** za definirane R³ početne klase, (J6)–(J8) za fiksne prozore tih stvarnih malolokalno-amplitudnih referentnih klasa, pressure criterion i puni pressure budget. Posebni eksplicitni primjer L³>30ν. Višerazinska i prostorna kompozicija iz prethodnog rada i dalje vrijedi. **NUMERIČKI** puni periodic 3D finite controls; dodatni exact početni rational sign audit i geometry bracket. **OPEN** opće veliko lokalno međudjelovanje / bilo koja nerazrijeđena konfiguracija, optimalni practical certified prozori i globalni upper cap za A/B. ¾D₃ netaknuto.
