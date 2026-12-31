# DRNAS — Dokazana široka klasa združenih prostornih i višerazinskih konfiguracija

31.12.2026. **DOKAZANO GLOBALNO REGULARNO za niže definirane klase. Opći Clay problem OPEN; A/B općenito OPEN; ¾D₃ netaknuto.** Nastavak [prve p3/p4 klase i trzaja](MIDDLE_CORE_PRESSURE_MOMENT_FIRST_REGULAR_CLASS_AND_JERK.md) i [terminalnog momentnog Grama](MIDDLE_CORE_TERMINAL_MOMENT_FAMILY_PRESSURE.md).

Cilj: izaći iz male **ukupne** L³ norme, ne zanemarujući stvarnu međuzonsku nelinearnost i puni Poissonov tlak. Konstrukcija razmaknutih ili skalno razdvojenih regularnih profila pripada poznatoj ideji nonlinear stability/profile decomposition (vidi [Chemin–Gallagher](https://arxiv.org/abs/math/0611044), [Gallagher](https://www.numdam.org/item/?id=BSMF_2001__129_2_285_0)). Ovdje izveden zaseban samostalan p3 signed cross-stress certifikat, konačan siguran handoff i eksplicitne konzervativne ograde iz početnih normi; ne tvrdimo novost općeg koncepta stabilnosti niti optimalni prag.

## 1. Jedan stvarni fluid i potpuni cross-stress

Neka \(U_i\) za i=1,…,N budu neforsirana globalno regularna R³ rješenja s istim ν, solenoidalni glatki podaci. Na početku uzimamo ih iz već dokazane klase \(\mathcal K_{34}\) (L³ <0.79988699ν), ili iz drugih neovisno certificiranih globalnih finite-energy klasa. Mogu biti legalno translirani/dilatirani prije konstrukcije početnog podatka. Njihova suma \(v=\sum_i U_i\) je **referenca**, ne tvrdnja da je nelinearna suma rješenje. Puni cross-stress 
\[
R=\sum_{i\ne j}U_i\otimes U_j,\qquad
v_t-\nu\Delta v+(v\cdot\nabla)v+\nabla \sum p_i=\operatorname{div}R.
\]
Jedini stvarni fluid je \(u\) iz \(u_0=v(0)+w_0\), \(w_0\) dopušteni solenoidalni H^s dodatak. Na njegovom maksimalnom glatkom prefiksu \(w=u-v\),
\[
w_t-\nu\Delta w+(v+w)\cdot\nabla w+w\cdot\nabla v+\nabla p_w=-\operatorname{div}R,\quad
p_w=p_u-\sum_i p_i=\mathcal R_{ab}(w\otimes w+v\otimes w+w\otimes v+R)_{ab}.
\tag{1}
\]
Točni kanonski puni tlak \(p_u\) zadržava svaki cross član. Nije pretpostavljena odsutnost međuzonske komunikacije.

Može se upotrijebiti bilo koji stvarni efektivni stres \(R_{\rm eff}\) s \(\Pi\operatorname{div}R_{\rm eff}=\Pi\operatorname{div}R\) (npr. uklanjanje izotropnog dijela ili druge egzaktne gradijentne/bez-divergentne komponente). Pridruženi \(p_w\) u (1) tada se u unprojected računu zamjenjuje ekvivalentnim tlakom; stvarni kanonski \(p_u\) rekonstruira se s izvornim R. Razlog je točno Leray poništenje, ne brisanje fizičkog tlaka. Pišimo \(T=R\) ili takav efektivni stres dalje.

## 2. Egzaktni p3 tlačni ledger razlike

\(L_w=\|w\|_3³/3,\ r=|w|,\ D_g=\int r|\nabla w|²,\ D_m=\int r|\nabla r|²,\ D=D_g+D_m\). To su stvarni p3 dissipativni momenti razlike, ne zaštićeni D₃. Test (1) s \(q_3(w)=r w\):
\[
L_w'+\nu D=-\int (w\cdot\nabla v)\cdot r w+\int p_w\, w\cdot\nabla r+\int T:\nabla(rw).
\]
Prvi transport \((v+w)\cdot\nabla w\) nula po solenoidalnosti; pressure i cross-stress ostaju (svi predznaci). Stresni i pressure cross dio iste sile egzaktno je \(\int T:\nabla\Pi(rw)\). Stoga ako znamo stvarni signed rad, možemo koristiti njega prije modula. Ovdje prvo dajemo dovoljno robusnu univerzalnu gornju ogradu.

Koristimo \(S=2^{2/3}/(\sqrt3\pi^{2/3})\), \(s_3=3S/2\), \(p=9/4\), \(H_p=\cot(\pi/(2p))\), \(P=4H_p²(2p+1)^{-1/p}\) iz prve klase, \(P_R=4H_p²\) za opći Frobenius stres. Za zadnje: normalized rotation formula \(\mathcal R_{ab}T_{ab}=4\iint H_\theta H_\phi(\theta^TT\phi)d\sigma_\theta d\sigma_\phi\), pa \(\|\mathcal RT\|_{9/4}\le P_R\|T\|_{9/4,F}\) (nema 9 dodatnih komponentnih troškova). Sobolev \(\|w\|_9^{3/2}\le s_3\sqrt{D_m}\).

**Vlastiti tlak**: \(|\int p_{ww} w\cdot\nabla r|\le s_3 P\|w\|_3 D_m\). Budući da \(D_g\ge D_m\), za \(\|w\|_3\le\eta\nu,\ \eta=1/(3PS)\), najviše \(\nu D/4\).

**Miješani transport + tlak**: po dijelovima na \(w\cdot\nabla v\) i \(|\nabla(rw)|\le2r|\nabla w|\),
\[
|\int r w\cdot(w\cdot\nabla)v|\le2s_3^{1/3}\|v\|_9\|w\|_3 D^{2/3}.
\]
Hölder s 9,18/7,2 na \(v,r^{3/2},r^{1/2}\nabla w\), \(\|r^{3/2}\|_{18/7}\le\|w\|_3 s_3^{1/3}D_m^{1/6}\). Miješani tlak \(\|p_{vw}\|_{9/4}\le2P_R\|v\|_9\|w\|_3\), pa signed rad po modulu ≤\(2P_Rs_3^{1/3}\|v\|_9\|w\|_3D^{2/3}\) iz \(\|r^{1/2}\|_{18}=\|w\|_9^{1/2}\le s_3^{1/3}D_m^{1/6}\).

**Stvarni cross-stres i njegov tlak**: direktni \(\int T:\nabla(rw)\) ≤\(2s_3^{1/3}\|T\|_{9/4}D^{2/3}\), odgovarajući pressure rad s \(\|\mathcal RT\|_{9/4}\) ≤\(P_Rs_3^{1/3}\|T\|_{9/4}D^{2/3}\). Ovdje se procjenjuje jedna stvarna signed kontrakcija, ne dvije fizičke rezerve.

Definiraj
\[
a=2(1+P_R)s_3^{1/3},\quad b=(2+P_R)s_3^{1/3}.
\]
Na bootstrapu \(\|w\|_3\le\eta\nu\), Young \(cD^{2/3}\le\nu D/4+64c³/(27\nu²)\), dvaput (miješani i cross), daje jednu zajedničku ogradu
\[
\boxed{L_w'+\nu D/4\le F_v(t)L_w+F_T(t),\quad F_v=\frac{64 a³}{9\nu²}\|v\|_9³,\quad F_T=\frac{64 b³}{27\nu²}\|T\|_{9/4}³.}
\tag{2}
\]
Oduzeto je samo fizičko p3 D. Konstantna procjena je namjerno konzervativna; stvarni joint pressure projection i izvorni signed predznaci mogu dati znatno manji bound. Ne tvrdi se da su velike pojedinačne amplitude zabranjene.

## 3. Zatvaranje nove klase: sve do sigurnog bazena u konačnom vremenu

Stavi \(\mathfrak A_T=\int_0^T F_v,\ \mathfrak B_T=\int_0^T F_T,\ M_*=(\eta\nu)^3/3\), \(L_{w0}=\|w_0\|_3³/3\). **Kriterij \((\mathcal K_{\rm mix})\):**
\[
\boxed{m_*=(L_{w0}+\mathfrak B_T)e^{\mathfrak A_T}<M_* .}
\tag{3}
\]
Tada bootstrap ostaje, i
\[
\sup_{t\le T}L_w(t)\le m_*,\quad
I_w(T):=\int_0^T\|w\|_9³\,dt\le \frac{4s_3²}{\nu}(L_{w0}+\mathfrak A_Tm_*+\mathfrak B_T).
\tag{4}
\]
Zaključak (4) vrijedi na regularnom prefiksu do T. Ako hipotetski T_*<T, \(\int_0^{T_*}\|u\|_9³<∞\) iz (4) i \(v\in L³L9\). Enstrofijski Young:
\(\big|\langle (u\cdot\nabla)u,\Delta u\rangle\big|\le C\|u\|_9 Z^{1/3}\|\Delta u\|^{4/3}\le(\nu/2)\|\Delta u\|²+C\nu^{-2}\|u\|_9³Z\). Gronwall i standardni H1 continuation isključuju konačni slom prije T. To dokazuje regularnost do T bez pretpostavljanja iste.

**Konačni handoff.** Neka \(I_u^{\rm cap}=[(\int_0^T\|v\|_9³)^{1/3}+I_w(T)^{1/3}]³\) (koristi gornju (4)), \(E_0=E(u_0)\), i bilo koji \(\kappa_s=0.79\) unutar stroge prethodne K34 klase. Ako
\[
\boxed{T>\frac{(2E_0)^2 I_u^{\rm cap}}{(\kappa_s\nu)^7},}
\tag{5}
\]
onda postoji regularno \(t_s<T\) s \(\|u(t_s)\|_3<\kappa_s\nu\). Naime \(\|u\|_3^7\le\|u\|_2^4\|u\|_9³\) je obična interpolacija L2/L9, a \(\|u(t)\|_2²\le2E_0\). Ako bi \(\|u(t)\|_3\ge\kappa_s\nu\) kroz cijeli interval, integriranje krši (5). U \(t_s\) primjenjujemo već dokazani \(\mathcal K_{34}\). **Global REGULARITY za sve podatke koji zadovoljavaju (3),(5).** Nema potrebe pratiti cross-stres poslije T, nema beskonačne numerike, ni ¾D₃. Osigurana je tragom ista stvarna putanja od t=0 do ulaska. Ako su A,B umjesto toga konačne kroz [0,∞) i (3) vrijedi globalno, (4) izravno isključuje svako konačno T_*.

Nije dovoljno staviti \(w_0=0\): **R mora stvarno biti kontroliran**, jer v nije točno NS rješenje. Kriterij se može koristiti i kad je R velik normom ali postoji egzaktni mali efektivni \(\Pi\operatorname{div}\) stres. Ne tvrdi se da proizvoljan overlap prolazi.

## 4. Proizvoljan broj prostornih zona — izričita početna klasa, arbitrarily large L³

Za svaki prethodno regularni finite-energy glatki profil \(U_i\), \(\sup_t\|U_i\|_3<∞\) i \(\int_0^\infty\|U_i\|_9³<∞\). Za malko L³ slijedi iz p3 dokaza; za bilo koji već globalno certificirani profil energija \(\int Z<∞\) daje neka kasna vremena s malim Z i onda malim L³ interpolacijom E,Z. Od tog vremena K34 i p3 dissipacija vrijede; raniji regularni finite prefix konačan. Ovaj korak ne pretpostavlja regularnost nepoznatih podataka.

Transliraj \(U_i^a(t,x)=U_i(t,x-a_i)\). Za svaki i≠j, \(\|U_i^a U_j^a\|_{9/4}\le\|U_i\|_9\|U_j\|_3\). Pri \(|a_i-a_j|\to\infty\), produkt u L^{9/4} teži nuli za skoro svaki t (aproksimacija kompaktnom potporom). Dominirana konvergencija u L³_t jer \(U_i\in L³_tL9\), \(U_j\in L^\infty_t L3\). Za konačan N \(\|R\|_{L³_tL^{9/4}}\to0\). \(\mathfrak A\) je jednoliko omeđena po translacijama iz trokutaste nejednakosti. Stoga za svako konačno N postoji dovoljno velik **konačan** razmak takav da (3) prolazi s \(w_0=0\), čak i globalni cross gate. Stroga margina dopušta nenulti mali solenoidalni H^s dodatak, npr. spojno polje među zonama.

U početku za dovoljno razmaknute kopije \(\|\sum U_i(0,\cdot-a_i)\|_3³\to\sum_i\|U_i(0)\|_3³\) po disjoint aproksimaciji; N kopija norme κν imaju ukupnu približno \(N^{1/3}\kappa\nu\). N proizvoljan, ukupni L³ proizvoljno velik. **To je stvarna nova kompozitna klasa u našem registru, izvan globalno malih ukupnih L³ podataka.** Ne radi se o smanjenju ukupne amplitude niti promjeni viskoznosti. Jednadžba u razlici (1) upravo obrađuje svaku moguću interakciju značenja R.

## 5. Konzervativni, potpuno početni razmak — bez reference numerike

Za osnovne profile iz K34 s \(\kappa_i=\|U_i(0)\|_3/\nu<0.799887\), \(E_i,Z_i\) početne obične energije/enstrofije, \(m_i(0)=\frac12\int(1+|x|²)|U_i(0)|²<∞\), stavimo
\[
\delta_i=2-s_3P\kappa_i>0,\quad 
I_i=\frac{s_3²\|U_i(0)\|_3³}{3\nu\delta_i}.
\]
Iz p3 bilance \(\int_0^\infty\|U_i\|_9³\le I_i\). \(Z_i(t)\) pada i \(\int\|\Delta U_i\|²\le Z_i/[\nu(1-S\kappa_i)]\). Uzmi a priori \(I_v=(\sum_i I_i^{1/3})³\), \(\bar A=64 a³ I_v/(9\nu²)\). Izaberi \(\bar B=M_*e^{-\bar A}/2-L_{w0}>0,\ \epsilon_R=(27\nu²\bar B/(64b³))^{1/3}\). Tada (3) slijedi za \(\|R\|_{L³(0,T;L^{9/4})}<\epsilon_R\), s \(m_*\le M_*/2\), \(I_w^{\rm cap}=(2s_3²M_*/\nu)(1+\bar A)\). Izračunaj \(I_u^{\rm cap}=(I_v^{1/3}+(I_w^{\rm cap})^{1/3})³\) i izaberi fiksni T iz (5) s \(\sqrt{2\bar E_0}=\sum_i\sqrt{2E_i}+\|w_0\|_2\). Ovo je neovisno o odabiru centara.

**Prostorni rep do T iz početnih momenata:** lokalna puna kinetička bilanca s \(m_i(t)=\frac12\int(1+|x|²)|U_i|²\) daje
\[
\sqrt{m_i(t)}\le \sqrt{m_i(0)}+\sqrt{E_i}\int_0^t\|U_i\|_\infty+\sqrt2\int_0^t\|p_i\|_2+3\nu\sqrt{E_i}\,t.
\]
Dokaz: \(\nabla(1+|x|²)=2x,\Delta=6\), potpisani flux \((e+p)u\); Cauchy daje \(m'\le(2\sqrt E\|u\|_\infty+2\sqrt2\|p\|_2)\sqrt m+6\nu E\), te \(m\ge E\) za dijeljenje. Truncation \(1+|x|²/(1+|x|²/R²)\) ima iste kontrolne konstante, monotono prelazi u m, pa se ne pretpostavlja budući ponderirani moment.

\(\|p_i\|₂\le\|U_i\|4²\le(2E_i)^{1/4}(S\sqrt{2Z_i})^{3/2}\) (tensor Fourier operator norm ≤1). Agmon iz unitary Fourier low/high split, \(\|U\|_\infty\le C_A\|\nabla U\|₂^{1/2}\|\Delta U\|₂^{1/2}\), \(C_A=\sqrt2/\pi\); stoga \(\int_0^T\|U_i\|_\infty\le C_A(2Z_i)^{1/4}T^{3/4}[Z_i/(\nu(1-S\kappa_i))]^{1/4}\). Ovo daje eksplicitno \(m_i^{\rm cap}(T)\). L³ spatial rep:
\[
\|1_{|x|>L}U_i(t)\|_3\le \Theta_i(T)L^{-1/2},\quad\Theta_i=(2m_i^{\rm cap})^{1/4}(S\sqrt{2Z_i})^{1/2}.
\]
Za \(|a_i-a_j|\ge2L\), svaka točka je izvan barem jednog početnog koordinatnog centra (centri su ovdje fiksne referencije, ne pretpostavka da se materijal ne pomiče), pa
\[
\|R\|_{L³(0,T;L^{9/4})}\le L^{-1/2}\sum_{i\ne j}(\Theta_i I_j^{1/3}+\Theta_j I_i^{1/3}).
\]
Odaberi L veći od kvadrata sume podijeljene \(\epsilon_R\). Sve ovisi samo o početnim normama, momentima, N,ν i odabranom margin w0. Ovo je eksplicitna početna klasa (stroga nejednakost razmaka), ne prepoznavanje buduće regularnosti. Konzervativna ograda može biti **astronomski** velika zbog Gronwalla i grubog A; ne predstavlja fizički optimalan razmak.

Npr. ν=1, četiri kopije \(\nabla\times(e^{-|x|²}e_3)\) normalizirane na L³=.79, imaju L³ ukupno koje teži 1.2540468 > ranijeg šireg 1.1718 praga. Za taj profil bazni E=(π/2)^{3/2}, Z=5E, m(0)=9E/4, \(\|U_{\rm base}\|_3³=2π²/9\); sve amplitude kvadriraju E,Z,m. Konzervativni račun daje \(\bar A\approx72083\) s trokutastim I_v, što potvrđuje da eksplicitni razmak nije praktičan prag. Ne tvrdi se da je numerički timeout u maloj udaljenosti kontraprimjer; treba koristiti stvarni signed tlak/Gram da se zaoštri \(\mathfrak A,\mathfrak B\).

## 6. VIŠERAZINSKA KLASA čak na istom prostornom središtu

Proširenje izvan prostorne separacije: za već certificirane \(U,V\), legalni skalirani profil \(U^\lambda(t,x)=\lambda U(\lambda²t,\lambda x)\). To je **konstrukcija početnih podataka**, ne samovoljno skaliranje jedne stvarne singularne povijesti. Stvarni ukupni fluid uvijek rješava punu (1).

Za svaki fiksni \(T_0>0\), visoki/brzi profil ima
\[
\|U^\lambda V\|_{L³_tL^{9/4}_x(0,T_0/\lambda²)}\le \lambda^{-1}\sup_{0\le t\le T_0/\lambda²}\|V(t)\|_\infty
\left(\int_0^{T_0}\|U(s)\|_{9/4}³ds\right)^{1/3}.
\]
Norma U^λ u L9/4 skalira λ^-1/3, a dt λ^-2; V je glatko na početku. Drugi (kasniji) dio
\[
\|U^\lambda V\|_{L³_tL^{9/4}_x(T_0/\lambda²,\infty)}
\le \sup_t\|V(t)\|_3 \left(\int_{T_0}^\infty\|U(s)\|_9³ds\right)^{1/3}.
\]
Prvo odaberi T0 veliki po postojećem finite L³L9 budžetu, zatim λ veliki, te ukupni cross ide nuli. Za konačan N profila s parwise razdvojenim omjerima skala (npr. λ_i=L^i kad L→∞), iz iste scaling-invariant cross norme svi parovi teže nuli, čak ako imaju isto središte. \(I_v\) invariantan po pojedinačnim NS skalama i omeđen trokutasto. (3) sada vrijedi za dovoljno velike **konačne** razlike skala, pa globalna regularnost dokazano slijedi.

Ukupna početna L³ norma opet može biti proizvoljno velika. Za dva profila pri λ→∞, iz \(|\,|a+b|³-|a|³-|b|³|\lesssim |a|²|b|+|a||b|²\), \(\|U^\lambda\|₂²=\lambda^{-1}\|U\|₂²\), glatki V∞ i V4 daju iščezavajuće integrale miješanih početnih modula. Za konačan N parovi su isti nakon reskaliranja, pa \(\|\sum U_i^{\lambda_i}(0)\|_3³\to\sum_i\|U_i(0)\|_3³\). Ovo je **višerazinska, prostorno preklapajuća** klasa s velikim normama, ali ne proizvoljan amplitudni overlap iste skale. Puni tlak i međurazinski stres obrađeni su u (1) i (2), ne pretpostavljeni nula.

## 7. Nasljeđivanje klasa i idući korak s jojo/trzajem

Može se rekurzivno: bilo koje konačno mnogo već certificiranih regularnih finite-energy profila imaju konačan \(L³_tL9\) i omeđen L³ po §4. Zato prostor legalnih početnih konfiguracija može se širiti operatorom kompozicije (3) s prostornom ili skalnom razdvojenošću i malim solenoidalnim aditivnim ostatkom. Svaka dokazana podklasa nasljeđuje zaključak; nije potrebno ponavljati dokaz pojedinačnih profila. Countable sums zahtijevaju dodatnu stvarnu konvergenciju u odgovarajućim početnim i vremenskim prostorima (nisu univerzalno prekrivene ovim certifikatom).

**Zaoštravanje iz našeg mehanizma umjesto astronomskih ograda:** neka \(W_R(t)=\langle R,\nabla\Pi q_3(w)\rangle\) stvarni potpisani rad. Na glatkim prefiksima gdje je chain rule legalan,
\(W_R'=\langle R_t,\nabla\Pi q_3(w)\rangle+\langle R,\nabla\Pi[D q_3(w)w_t]\rangle\) (nule p3 tretirati regularizacijom). \(R_t=\sum_{i\ne j}(U_{i,t}\otimes U_j+U_i\otimes U_{j,t})\) iz punih stvarnih pojedinačnih profila, \(w_t\) iz (1) s punim tlakom. Umjesto grube pozitivne veličine F_T može se kontrolirati stvarni potpisani rad, pa primjenjivati momentni Gram i materijalni trzaj iz prethodnog rada na isti w i ista izvorna vremena. Treba dokazati neovisnu gornju signed ogradu za znatno manje razmake/veća međudjelovanja; ne mijenjati (2) u pretpostavljeni dobar predznak. Nijedan od ovih novih certifikata ne pokriva proizvoljnu nerazdvojenu početnu konfiguraciju.

**Status:** DOKAZANO (1)–(6) kriteriji, stvarna globalna klasa dovoljno razmaknutih i/ili skalno razdvojenih konačnih superpozicija s proizvoljno velikom ukupnom L³ normom, konačni handoff i konzervativni izričiti početni razmak. Nema izvedene nove kombinirane 3D vremenske simulacije i ne tvrdi se praktična preciznost normne ograde. OPEN: optimalni signed interakcijski budget, proizvoljno miješanje velikih razina i globalno pokrivanje svih konfiguracija. Opća regularnost A/B OPEN. ¾D₃ netaknuto.
