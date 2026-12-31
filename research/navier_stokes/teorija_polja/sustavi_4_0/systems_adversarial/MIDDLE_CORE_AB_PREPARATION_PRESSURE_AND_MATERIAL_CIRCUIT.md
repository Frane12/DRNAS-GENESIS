# DRNAS — Paralelni A/B: priprema obrata, stvarni tlak i materijalni krug

31.12.2026. **GLOBAL REGULARITY — OPEN; A i B OPEN; ¾D₃ netaknuto.** Nastavak [Codexova logΦ audita](MIDDLE_CORE_PRESSURE_LOG_JOINT_WORK_AUDIT.md) na df3fd4e1, [refiltera A](MAIN_PHYSICAL_REFILTER_A_SPECTRAL_TERMINAL_CLOCK.md) i dostavljenog [CORE izvoda o sudarima svojstvenih vrijednosti](DRNAS_CORE_C_sudari_i_saldo.md). Jedan fluid, jedan tlak, cijeli povratci. Ovdje su dva analitička napada i neovisni konačni kontratestovi. Nema pretpostavke da svi fluidi imaju iste obrate.

## 1. CORE: geometrijski audit i dodatna ortogonalnost

S oznakama dostavljenog CORE izvoda, \(\omega=\nabla\times u,\ S=\operatorname{sym}\nabla u,\ H=\nabla^2p,\ L=D_t-\nu\Delta\), 
\[
L(S\omega)=-H\omega-2\nu\sum_i(\partial_iS)\partial_i\omega,\quad
L(\omega\times S\omega)=-\omega\times H\omega-2\nu\omega\times\sum_i(\partial_iS)\partial_i\omega-2\nu\sum_i\partial_i\omega\times\partial_i(S\omega).
\]
Oba vrijede na nulama i kroz sudare, bez spektralnog inverza. Za stvarnu proizvodnju \(P=\int \omega\cdot S\omega\), \(D=\|\nabla\omega\|_2^2\), \(V=\|\Delta\omega\|_2^2\), \(F=(\omega\cdot\nabla)\omega\), \(\mathcal H=\int\omega^TH\omega\) vrijedi
\[
P'=\|S\omega\|_2^2-\mathcal H-2\nu M_1,\quad
(P+\nu D)'=\|S\omega\|_2^2-\mathcal H-2\nu N_1-2\nu^2V.
\]
\(M_1,N_1\) su iz privitka. Koristi se \(\int\Delta u\cdot F=0\) jer \(F=\nabla(|\omega|^2/2)-\omega\times\operatorname{curl}\omega\). Za lokalni rez to poništenje nije dopušteno bez rubova.

**Novo.** Ista sila \(F\) ortogonalna je u \(L^2\) na \(\omega\) i \(\operatorname{curl}\omega=-\Delta u\). U homogenoj \(H^1\) normi projicirajmo \(u\) na ortogonalni komplement njihova raspona, \(u_*\), \(G_*=\|\nabla u_*\|_2^2\). Pseudoinverz pokriva degeneracije. Budući da je \(\nabla p\) u \(H^1\) ortogonalan na solenoidalni raspon i \(P=-\langle F,u\rangle=-\langle F,u_*\rangle,\ \mathcal H=-\langle F,\nabla p\rangle\), istom Hölder–Soboljevljevom optimizacijom iz (10) privitka,
\[
\boxed{P^2/G_*+\mathcal H^2/\|-\Delta p\|_2^2\le 2C_0^3(2Z)^{1/2}D_m^{1/2}D_d.}
\]
Nulti nazivnik izostavlja nulti rad. Za nenulto polje na R³, \(0<G_*<2Z\): ako \(u\) pripada rasponu \(\omega,\operatorname{curl}\omega\), Fourierov uvjet \(1=a\lambda+b\lambda^2\) na helicitetskim svojstvenim vrijednostima \(\lambda=\pm|k|\) prisiljava potporu na konačnom broju sfera nulte mjere. Štoviše, samo projekcija na \(\operatorname{curl}\omega\) daje
\[
\theta=G_*/(2Z)\le1-D^2/(2ZV).
\]
\(V\) se ne troši kao rezervna disipacija, samo algebrajski nazivnik u jednoj projekciji. Na R³ nema univerzalne fiksne redukcije: realno parno, linearno polarizirano solenoidalno glatko Fourierovo polje u prstenu [1,2], plus isto polje \(u(\lambda x)\) u odvojenom prstenu, daje enstrofijsku masu visokog dijela \(O(\lambda^{-1})\), \(D\sim\lambda,\ V\sim\lambda^3\). Helicitetski križni produkti nula; \(\theta\to1\).

## 2. A: uklonjena promjena Helmholtzova udjela, recentni prsten

U Codexovu (24) neka je \(q=|u|^2u,\ f=\Pi q,\ h_q=(I-\Pi)q,\ r=\alpha q-h_q,\ v=-c-\gamma g,\ b=\nabla p,\ \langle q,v\rangle=0\). \(\mathcal N=q_t-\nu\Delta q\) je stvarni izvor:
\[
\mathcal N=-u\cdot\nabla q-(|u|^2I+2u\otimes u)b-\nu[2|\nabla u|^2u+4\sum_i\partial_ie\,\partial_i u].
\]
Za adjungirani test \(-\psi_t-\nu\Delta\psi=v/\Phi,\ \psi(T)=0\), **cijeli** \(\alpha\)-dio (uključujući \(\alpha'\) i početni rub) je
\[
\langle\alpha(a)q(a),\psi(a)\rangle+\int[\alpha\langle\mathcal N,\psi\rangle+\alpha'\langle q,\psi\rangle]dt=\int\alpha\langle q,v\rangle/\Phi\,dt=0 .
\]
Nije izbačen sam član iz salda. \(J=-\langle h_q,b\rangle\) jer \(Qv=b-\gamma g\) i \(\langle h_q,g\rangle=0\). S kanonskim tlakom i toplinskim propagatorom \(H_t\) to daje egzaktno
\[
\int_{I_j}\!J/\Phi=-\int_{I_j}\frac{\langle H_{t-a}h_q(a),b(t)\rangle}{\Phi(t)}dt-\int_{I_j}\int_a^t\frac{\langle\mathcal N(s),H_{t-s}b(t)\rangle}{\Phi(t)}ds\,dt.
\tag{A1}
\]
\(Q\) nestaje iz sparivanja jer je drugi faktor gradijent. Ovo nije isti numerator kao idealni vrtložni rad.

Pod A, stvarna prošla zaglađenja daju \(\|u\|_\infty\lesssim R_i/\nu,\ \|\nabla u\|_2\lesssim R_i^{1/2},\|\Delta u\|_2\lesssim R_i^{3/2}/\nu^2\), a \(\Phi\asymp_M\nu^2 R_i\), \(|I_i|\lesssim_M\nu^3/R_i^2\). Hölder i interpolacija daju \(\|\nabla u\|_4^2\lesssim R_i^{5/2}/\nu^3\), \(\|\mathcal N\|_2\lesssim R_i^{7/2}/\nu^3\). Stoga \(\int_{I_i}\|\mathcal N\|_2\lesssim_M R_i^{3/2}\). Na primatelju \(\|b\|_2/\Phi\lesssim_M R_j^{1/2}/\nu^3\). Sve stare izvore \(i\le j-L\) u (A1) zajedno stoga plaća geometrijski rep \(C_M2^{-3L/2}\), a fiksni rani podatak \(O(R_j^{-3/2})\).

Za stvarni primateljski prsten \(\kappa R_j/\nu^2<|k|\le N R_j/\nu^2\), \(\|P_{\le\kappa R_j/\nu^2}b\|_2\le(\kappa R_j/\nu^2)\|u\|_4^2\lesssim_M\kappa R_j^{3/2}/\nu\), a \(\|\nabla b\|_2\lesssim R_j^{5/2}/\nu^3\) daje visok rep \(C N^{-1}R_j^{3/2}/\nu\). Toplina i projekcija komutiraju. Zbrojem,
\[
\boxed{|\text{puni } \int_{I_j}J/\Phi-\text{recentni prsten iz (A1)}|\le C_M(\kappa+N^{-1}+2^{-3L/2})+O(R_j^{-3/2}).}
\tag{A2}
\]
Fiksni \(\kappa,N,L\) daju malu grešku po rekordu, ne automatski sumabilnost. Oduzima se isti \(d\nu\int\|v\|^2/\Phi\), ne nova rezerva. Preostala meta je neovisni potpisani cap recentnog zajedničkog rada. U \(-\langle\mathcal N(s),H_{t-s}P_{\rm prsten}b(t)\rangle\) transport je kvartični stres protiv derivacije testa, tlačna obnova je matrica \(|u|^2I+2u\otimes u\) protiv istoga testa, a dva viskozna člana ostaju.

**Egzaktni protivnik trenutnog predznaka.** Na torusu stvarni 2D3C
\(u=(e^{-\nu t}\sin y,e^{-\nu t}\sin x,w)\), \(p=e^{-2\nu t}\cos x\cos y\), \(w_t+u_h\cdot\nabla w=\nu\Delta w\). Početni \(w_+=\cos x+\cos y-\cos(x+y)\), \(w_-=\cos x-\cos(x+y)+\cos(x-y)\).
Racionalni Fourierov nulti mod (prostorni srednjak):

| \(w\) | \(J\) | \(\langle (|u|^2I+2uu^T)b,b\rangle\) | \(\langle u\cdot\nabla q,b\rangle\) | \(\langle W,b\rangle\) |
|---|---:|---:|---:|---:|
| + | 1/4 | 23/16 | −17/16 | −1/2 |
| − | 1/4 | 11/8 | −2 | −1/2 |

\(W=2|\nabla u|^2u+4\sum\partial_i e\,\partial_i u\). Puni dijagonalni izvor obnove je \(3/8-\nu/2\) odnosno \(-5/8-\nu/2\). Za \(\nu=0.1\), +0.325 i −0.675, isti početni tlak i pozitivan J. Potvrđeno egzaktno BigInt Fourierom i zasebno mrežom 64². Strogi početni predznaci prenose se na R³ sporo moduliranim solenoidalnim curl odsječkom \(\operatorname{curl}[\chi(x/\mathcal R)\mathcal A]\). Lerayev komutator na konačnim nenultim modovima ima \(O(\mathcal R^{1/2})\) u L², dok osnovne norme imaju \(\mathcal R^{3/2}\); nakon normalizacije izvorni J teži \(\frac14\int\chi^5\), radovi \([3/8,-5/8]\int\chi^6-(\nu/2)\int\chi^5\). Odaberimo plato koji dominira. Na R³ ne tvrdi se da su tlakovi dvaju različitih odsječenih polja egzaktno jednaki. To opovrgava trenutni predznak, ne kumulativni cap.

## 3. B: stvarni prozor rasta umjesto cijelog čekanja

Neka \(R(t)=\max_{s\le t} Z(s), d\tau=R^2dt/\nu^3, h=\nu^3R'/R^3, k=\nu^4D/R^3=m+d_*\). Oznaka \(h\) ovdje nije Helmholtzovo polje. Na stvarnom rastu rekorda \(F_j=\{R'>0\}\cap I_j\), \(Z=R,\ f=\nu^3P/R^3=h+k\), \(\int_{F_j}h\,d\tau=\ell=\log2\). Definiraj \(\mathcal L_j^+=\int_{F_j}d\tau\le2 X_j,\ V_j^+=\int_{F_j} k\,d\tau\). Ojačana simultana geometrijska cijena iz §1 i (10) privitka glasi
\[
(h+k)^2/\theta+\pi_p^2 \le K^2\sqrt m\,d_*,
\quad K=2^{5/4}C_0^{3/2},\quad
\pi_p^2=\nu^6 R^{-6}\,2Z\mathcal H^2/\|-\Delta p\|_2^2.
\]
Minimum \((h+m)^2/\sqrt m\) pri \(m=h/3\) daje \(d_*\ge c_0 h^{3/2}/\theta+\pi_p^2/(K^2\sqrt m)\), \(c_0=16/(3\sqrt3K^2)\). Također, budući da \(m\le h+k\),
\[
\int_{I_j}\nu D_d/Z\,dt\ge K^{-2}\frac{(\ell+V_j^+)^{3/2}}{\sqrt{\mathcal L_j^+}}+K^{-2}\int_{F_j}\pi_p^2/\sqrt{m}\,d\tau,
\tag{B1}
\]
kao i \(c_0\ell^{3/2}/\sqrt{\mathcal L_j^+}\). Na frontu \(\nu D_d/Z\,dt=d_*d\tau\), a komplement je nenegativan. Dakle B s ogromnim pauzama ne može automatski sakriti stvarnu cijenu brzog fronta. Za svaki \(\eta>0\), cijena je barem \(c_0\sqrt\eta\,\int_{\{h\ge\eta\}}h\,d\tau\). Ako bi se zahtijevala konačna kumulativna usmjerena cijena, pravi frontovi nužno usporavaju u mjeri logaritamskog napretka, a i tlačni kvadrat u (B1) mora biti sumabilan. **Ne tvrdi se da NSE već jamči konačnost te cijene.**

Na frontu optimiziraj \(m^{1/4}d_*^{1/2}\le (\sqrt2/3^{3/4}) k^{3/4}\). Uz \(\widetilde K=K\sqrt2/3^{3/4}\) vrijedi \(k\ge (h^2+\pi_p^2)^{2/3}/\widetilde K^{4/3}\). Alternativni potpisani izvor iz \((P+\nu D)'\), težina \(R^{-3}\) i isti rub daju za blok
\[
\mathcal I_+=\Delta(f+k)/3+\int(h^2+2hk)d\tau
\ge \Delta(f+k)/3+\sum_j \left(\ell^2/\mathcal L_j^++2\ell^{7/3}/(\widetilde K^{4/3}(\mathcal L_j^+)^{4/3})\right).
\]
Ovdje \(\mathcal I_+=\nu^3\int[(P+\nu D)']/R^3\,dt/3\). Na prvim dosezima \(0\le k\le f\le\widetilde K k^{3/4}\) pa je rub omeđen, ne novo trošenje V. Ovo su alternativne ograde, ne smiju se zbrajati. Privitak (15) vrijedi na svim rastućim blokovima s omeđenim **prosječnim** X, čak i kad sup X nije konačan. Zamjena cijelog sata frontom jača donju stranu novog testa. Ne daje automatski gornju stranu.
Na bilo kojem kasnom rekordu prethodni prvi doseg traje barem prirodnu skalu po enstrofijskoj ODE ogradi. Reskalirano prošlo H¹ zaglađenje daje \(V\lesssim R_j^5/\nu^8\) neovisno o X. Stoga na \(\{h\ge\eta\}\) vrijedi \(D^2/(2ZV)\gtrsim\eta^{8/3}\); u A spektralna tightness iz refiltera dodatno daje pozitivan M-ovisni jaz kad je Z usporediv s rekordom. Nema gubitka na sudaru svojstvenih vrijednosti.

## 4. B: adaptivni memorijski budžet punog tlaka

\(\|b(s)\|_{3/2}\lesssim Z(s)\) iz Rieszove procjene \(u\cdot\nabla u\); pasivni puni drift \(U(t,s)\) ima \(L^{3/2}\to L^4\) Nashovu ogradu \(C[\nu(t-s)]^{-5/8}\). Jedan izvorni rekord s masom \(m_i=\int_{I_i}Z\), \(Z\le2R_i\) daje raspodjelnom optimizacijom
\(\int_{I_i\cap\{s<t\}} (t-s)^{-5/8}Z(s)ds\le C R_i^{5/8}m_i^{3/8}\).
Stoga na cijelom \(I_j\), čak uz povratke,
\[
Y_j=\sum_{i\le j}2^{-(j-i)/4}X_i^{3/8},\qquad \Phi(t)\le C_{a,\nu}\nu^2R_j(1+Y_j)^4.
\tag{B2}
\]
Stara fiksna \(L^4\) norma uključena u konstantu. Može se zadržati dob izvora: \(D_{ij}=R_i^2(t_j-t_{i+1})/\nu^3\ge\frac12\sum_{k=i+1}^{j-1}2^{2(i-k)}X_k\) za \(i\le j-2\). Zamijeni \(X_i^{3/8}\) u pojedinom članu minimumom \(X_i^{3/8}, X_iD_{ij}^{-5/8}\). Odgoda može smanjiti utjecaj skupe povijesti, ne pretpostavlja se automatski.

Iz \((-1/Z)'\lesssim Z/\nu^3\) do sljedećeg dosega, \(Z\gtrsim R_j/(1+X_j)\), \(|I_j|\lesssim \nu^3X_j(1+X_j)/R_j^2\). Codexov \(b_j=\int\nu G/\Phi\), \(a_j=\int(J-d\nu\|v\|^2)/\Phi\). Postavi \(U_j=(1+Y_j)^8(1+X_j)^2\); prostor–vremenski Hölder daje \((a_j)_+\le Cb_j^{3/4}U_j^{1/4}\). Na uzastopnom bloku od N rekorda,
\[
\sum b_j \ge c\,\frac{[N\log2-C-4\log(1+Y_a)]_+^{4/3}}{(\sum U_j)^{1/3}} .
\tag{B3}
\]
Koristi se točna logΦ bilanca, donji kraj \(\log\Phi(t_{a+N})\ge\log(c\nu^2 R_{a+N})\) i gornji rub iz (B2), svi povratci. Konkretna podklasa B: 
\[
\mathfrak M_{a,N}=\sum_{j=a}^{a+N-1}(1+X_j)^5+\sum_{i<a}2^{-(a-i)/4}(1+X_i)^5\le M N.
\]
Jensen i Young \(A^2B^3\le(2A^5+3B^5)/5\) daju \(\sum U_j\le C\mathfrak M_{a,N}\), a početni gubitak je \(O_M(\log N)\). Tada isti Codexov strogi jaz prosjeka \(a_j\) iznad \(\log2\) vrijedi i na takvim B blokovima, iako \(X_j\) može biti neograničen (npr. skalarni niz s iznimkama \(X_{2^k}\sim 2^{k/5}\)). Niz nije NS svjedok. Eksponencijalno skupe iznimke i opća gornja ograda ostaju OPEN.

## 5. Zajednički A/B: priprema i zadnji uspon, ne prazno čekanje

Neka je \(s_j=\max\{t\in I_j:Z(t)=R_j\}\) prije sljedećeg dosega. Priprema \([t_j,s_j]\) vraća se na istu enstrofiju; zadnji uspon \([s_j,t_{j+1}]\) ima \(R_j\le Z\le2R_j\). Njegov neto \(\int Z'/Z=\log2\), dok je na pripremi nula. Sve negativne povratke uključujemo. Ako \(P_{\rm prep}=\int_{[t_j,s_j]}(Z'/Z)_+\), isti usmjereni geometrijski račun sa stvarnim Z kao trenutnom skalom daje cijenu \(\nu\int D_d/Z\ge c_0 P_{\rm prep}^{3/2}/\sqrt{\int_{\rm prep,Z'>0}Z^2dt/\nu^3}\). To je postojeća pozitivna geometrijska disipacija, ne dodatna rezerva. Dugačak miran dio s malim \(Z'\) nije isključen ovom procjenom.

**Toplinski cut na staru pripremu, i u B.** Neka \(\tau_j=\nu^3/R_j^2\), \(K=\kappa R_j/\nu^2\). Na stvarnom glatkom prefiksu zbog prethodnog prozora s \(Z\le2R_j\) vrijedi \(\|\mathcal N(r)\|_2\lesssim R_j^{7/2}/\nu^3\) na kasnom \(I_j\), neovisno o njegovoj duljini; na zadnjem usponu \(\|b(t)\|_2/\Phi(t)\lesssim R_j^{1/2}/\nu^3\). Također \(\|h_q(t_j)\|_2\le\|u(t_j)\|_6^3\lesssim R_j^{3/2}\). Ako je \(s_j-t_j\ge L\tau_j\), za visoki primatelj \(P_{>K}b(t)\), cjelokupni doprinos starog ruba \(h_q(t_j)\) i izvora \(t_j\le r\le s_j-L\tau_j\) u (A1) integriran preko zadnjeg uspona zadovoljava
\[
\boxed{|\text{stara priprema na zadnjem visokom tlačnom odzivu}|\le C(\kappa^{-2}+\kappa^{-4})e^{-\kappa^2 L}.}
\tag{AB1}
\]
Dokaz: \(H_{t-r}P_{>K}\) nosi \(e^{-\kappa^2(t-r)/\tau_j}\); u dvostrukom integralu nakon množenja normi pojavljuje se \(C/\tau_j^2\), a svaki od dva integrala eksponencijalne jezgre daje \(\tau_j/\kappa²\). Početni rub se plaća jednom i daje \(\kappa^{-2}\). Nema X u konstanti, ni pretpostavke da je završni uspon kratak. Ograda ne uklanja stari **niski** tlak, niti stvarnu kasniju regeneraciju u \(\mathcal N\). Ako pozitivni visoki rad traje, novi odziv mora se obnavljati pred obrat ili putem novih međurazinskih izvora, ne pasivno čekati na istoj visokoj frekvenciji.

## 6. NEMESIS: puni tlak na 2D3C pripremi i udvostručenju

Na periodičkoj stvarnoj kontrolnoj klasi \(a=1,\nu=.02,\ w_0=3\cos x\), horizontalne dvije komponente i kanonski p su egzaktni kao u §2, vertikalni w integriran Fourier Galerkinom i RK4. \(Z(0)=2.75,\ Z'(0)=-.11\). Kontrole N=12,16,20 (po osi ±N) i dt=.005,.0025:

- obrat \(Z'\): 0.04913124, povrat \(Z=2.75\): 0.09834948, prvi \(Z=5.5\): 1.73933212 (interpolacija po spremljenim vremenskim presjecima od .01).
- maksimalna energija vanjskog spremljenog sloja do udvostručenja na N20: \(2.20\,10^{-16}\); nije intervalni certifikat.
- priprema: \(J(s_j)\approx0.10850695\); na dosegu \(J\approx-0.04475848\).
- tlak b je egzaktno jedna toplinska svojstvena grupa \(|k|^2=2\). Zato početni komad istoga q-odziva u trenutku dosega iznosi \(J(s_j)e^{-4\nu(t_{j+1}-s_j)}=+0.09515771\); novi algebrajski potpisani ostatak iznosi −0.13991619. Ovaj ostatak izračunat je razlikom egzaktnog Duhamelova ruba i aktualnog J, ne neovisnom kvadraturom svih članova \(\mathcal N\). Pripremni \(\int J\approx0.00537724\), zadnji uspon \(\approx0.49489719\) (trapezi). Tlak na kraju i integral nisu ista veličina.

Znakovi pokazuju da povoljan stari odgovor ne određuje znak trenutnog novog rada. Ovo je kontrolna klasa, ne opći dokaz, i nije test generičnog visokog cijelog spektra (AB1). Pregled prethodnih spremljenih C i saddle384 CSV-ova (3+2 rekorda) nije pokazao pad između uzoraka; oni nisu dovoljni za test stvarne pripreme. Rezultati i kod: [results](parallel_ab_material_preparation/results.json), [reproduce](parallel_ab_material_preparation/reproduce.js).

## 7. Materijalni krug: egzaktne prostorne primopredaje

Za materijalnu zonu \(\Omega(t)\), volumen je očuvan. Sa stresom \(\sigma=-pI+2\nu S\),
\[
\frac d{dt}\int_\Omega |u|^2/2=\int_{\partial\Omega}u\cdot\sigma n-2\nu\int_\Omega |S|^2 .
\]
Nema konvektivnog e fluksa kroz materijalnu granicu; fiksna Eulerova granica nosi Bernoullijev \(e+p\). Zajedničke plohe imaju istu brzinu i isti stres, suprotne normale; potpisano sparivanje poništava se egzaktno. Analogija razlika tlaka ↔ napon, volumni protok ↔ struja, \(\Delta p\,Q\) ↔ snaga vrijedi kao bilanca, ne kao linearna konstitutivna mreža. Pomična materijalna granica može prenositi rad tlaka i uz nulti relativni prolaz mase. Tlak je Poissonov odgovor cijeloga polja. Lokalni deformacijski gradijent \(F\), \(\det F=1\), ima \((Fa)\cdot(\operatorname{cof}F n)=a\cdot n\). Površina elementa mijenja se po \(-n^TSn\), duljina po \(\tau^TS\tau\); kut između njih ostaje važan. Sužavanje nije dovoljno za univerzalni predznak tlačnog rada.

**Obavezno odvojiti središte od deformacije.** \(U_\Omega=\fint_\Omega u,\ G_\Omega=\fint_\Omega\nabla p,\ m=|\Omega|\). Tlačni unutarnji rad u vlastitom središnjem okviru je
\[
P_{\rm rel}=-\int_\Omega (u-U_\Omega)\cdot(\nabla p-G_\Omega),\quad P_{\rm raw}=P_{\rm rel}-mU_\Omega\cdot G_\Omega.
\]
Relativna kinetička bilanca je isti stres na granici s testom \(u-U_\Omega\) i ista \(-2\nu\int|S|^2\). Dvije spojene zone s različitim središtima imaju dodatni član:
\[
P_{\rm rel}(\Omega_1\cup\Omega_2)=P_{{\rm rel},1}+P_{{\rm rel},2}-\frac{m_1m_2}{m_1+m_2}(U_1-U_2)\cdot(G_1-G_2).
\]
To nije međupovršinski rad nego relativno gibanje središta. Za sparivanje zajedničkog stresa treba na obje strane koristiti isti roditeljski okvir, uključujući stvarni vanjski rub. Na otvorenom sučelju referentni tlak mora biti isti (za gauge-invariant prikaz oduzmi zajedničku referencu).

**Potpuni Hessian–geometrijski saldo finite-size.** Za dva materijalna markera a,b uniformno u zoni, \(\Delta x=x_a-x_b,\ \bar H_{ab}=\int_0^1\nabla^2p(x_b+\theta\Delta x)d\theta\). Tada
\[
\boxed{P_{\rm rel}/m=-\frac14\mathbb E[\bar H_{ab}:D_t(\Delta x\otimes\Delta x)] .}
\]
Slijedi iz kovarijance i točnog gradijentnog inkrementa. Vremenskom integracijom po dijelovima nastaju pravi početni/završni geometrijski rub i \(\frac14\int\mathbb E[(d\bar H_{ab}/dt):(\Delta x\otimes\Delta x)]\). Puna evolucija Hessiana na pomičnoj spojnici ostaje, uz viskozni stres. Bez linearizacije, valjano u R³. Za bilo koji materijalni D, \(P_{\rm raw}=-\frac d{dt}\int_Dp+\int_D p_t\); u općem slučaju upravo je stvarni \(p_t\) s Poissonom dio obnove koji nije plaćen iz rubova.

## 8. Test povezanih zona i egzaktno predviđanje vremenskog intervala

Na istoj putanji §6 uz rotirane koordinate \(r=(x+y)/\sqrt2,\ s=(x-y)/\sqrt2\), \(A(t)=ae^{-\nu t}\), \(\Lambda=\int_0^t A\), materijalni pravokutnik \(|r_0|<\epsilon,\ |s_0|<2\epsilon\) podijeljen na jezgru \(|s_0|<\epsilon\) i dva krila \(\epsilon<|s_0|<2\epsilon\). Zona se proteže cijelim periodom z (p ne ovisi o z); horizontalno gibanje je stvarni nelinearni transport, nije namješteno linearno sedlo. Na maloj skali \(r\approx r_0e^\Lambda,s\approx s_0e^{-\Lambda}\), neto tlak po volumenu
\[
\epsilon^{-2}P_{\rm raw}/m\longrightarrow A^3(e^{2\Lambda}-c e^{-2\Lambda})/3,
\quad c_{\rm jezgra}=1,\ c_{\rm roditelj}=4,\ c_{\rm krila}=7.
\]
Za svako krilo centrirano \(s_0\) ima varijancu \(\epsilon²/12\), ne \(\mathbb E s_0²=7\epsilon²/3\); unutarnji rad je pozitivan već u početku u maloj zoni. To je konkretan razlog zašto sirovi znak krila ne označava kočenje deformacije.

**Egzaktna ograda konačnog odstupanja.** \(|\sin z-z|\le|z|³/6,\ \|X(t)\|\le e^\Lambda\|X_0\|\) daju u rotiranim koordinatama \(\|X-X_{\rm lin}\|\le\|X_0\|³ e^\Lambda(e^{2\Lambda}-1)/12\). Tlačni rad po volumenu iz \(-u\cdot\nabla p=A³\sin x\sin y(\cos x+\cos y)\) razlikuje se od linearnog \(A³(r²-s²)\) najviše \((5/12)A³\|X\|^4\); ukupna pogreška u normiranom radu najviše
\[
E(t)=(7/12) A³\epsilon² (1+2²)^2e^{4\Lambda}.
\]
Za konačnu \(\epsilon=.005,a=1,\nu=.02\) na t=.347 gornji rub roditelja <−.00059995, na t=.349 donji >.00172796. Za krila t=.4875 gornji <−.00214752, t=.4903 donji >.00239358. Provjereno usmjerenim racionalnim fixed-point računom \(10^{20}\), eksponencijalni red do 32 s repom ≤dvostruki sljedeći član (argument ≤4). Stoga egzaktno postoje obrat roditelja u [0.347,0.349] i obrat krila u [0.4875,0.4903]; ne tvrdimo jedinstvenost svih korijena iz ovog argumenta.

NUMERIČKI na eps=.01, dt=.0025, 32² materijalna markera po zoni, pri t=.25 (svi ukupni radovi podijeljeni eps⁴, po jediničnoj duljini z):
- jezgra sirovo/relativno +1.36377;
- krila sirovo −3.42254, svako centrirano pa zbrojeno +1.96134, središnji dio −5.38388;
- roditelj sirovo −2.05876; zbroj relativnih lokalnih radova +3.32512; središnja korekcija −5.38388, isti globalni saldo;
- zajednički rub jezgra→krila u zajedničkom tlaku referiranom na p(t,0): −2.27679 u račun jezgre, +2.27679 u račun krila. Točno poništenje istog ruba, vanjski rubovi ostaju. Sirovi ukupni neto rad jest volumenski \(-u\cdot\nabla p\).
- konačna kontrola eps=.005, dt=.00125, 48²: korijeni po uzorcima 0.347875 i 0.488971, rubni kvadraturni defekt do .005809 u normiranoj jedinici na t≤1; pri t=.25 do .000889. Ova numerika nije puni certifikat zatvaranja viskozne kinetičke bilance. Viskozni stres zadržan je u analitičkoj jednakosti, nije neovisno reproduciran na ovim markerima.

Isti tlak koči gibanje središta krila dok napaja njihovu unutarnju deformaciju. Nema zaključka da je to nužni uzrok globalnog obrata Z.

## 9. Duži interval: stvarni materijalni invariant i egzaktni endpoint

U koordinatama \(X=(x+y)/2,Y=(x-y)/2\) vrijedi \(X'=A\sin X\cos Y,\ Y'=-A\cos X\sin Y\). Stoga je \(\sin X\sin Y\) egzaktno očuvan duž svake materijalne horizontalne putanje. U kvadrantu \(|X|,|Y|<\pi/2\), \(d_t\log(|\sin X|/|\sin Y|)=2A\cos X\cos Y\). Rad tlaka je \(2A³(\sin²X-\sin²Y)\cos X\cos Y\); geometrija, nelinearni tok i faza zajedno određuju trenutak. Ne mora postojati isti redoslijed obrata u različitim zonama.

Najvažnije, **vrijedi kroz cijelu nelinearnu povijest**, ne samo malu zonu:
\[
\int_s^t e^{2\nu r}P_{\rm raw}(r)dr=e^{2\nu s}\int_{\Omega(s)}p-e^{2\nu t}\int_{\Omega(t)}p,
\]
jer \(p_t=-2\nu p\) za taj stvarni 2D3C donor. Zato \(|\int_s^t P_{\rm raw}|\le2a²m e^{-2\nu s}\); neovisno o broju potpisanih povrata. U istom donorovom horizontalnom polju \(\Delta u_h=-u_h\), pa \(U_h'=-G_h-\nu U_h\). Stoga \(P_{\rm rel}=P_{\rm raw}-\frac m2(|U_h|²)'-\nu m|U_h|²\), a točan ponderirani integral relativnog rada je razlika iste funkcije
\[
\boxed{\mathcal F_\Omega(t)=e^{2\nu t}\left[\int_{\Omega(t)}p+\frac m2 |U_h(t)|²\right],\quad \int_s^t e^{2\nu r}P_{\rm rel}(r)dr=\mathcal F_\Omega(s)-\mathcal F_\Omega(t).}
\tag{M1}
\]
Nije korišten mirujući Bernoulli niti pretpostavljeno konstantno stanje. Ovo vrijedi jer baš taj stvarni tlak ima jedan vremenski eksponent; ne može se automatski prenijeti na opći tlak.

Numerički T=6, eps=.05, dt=.005 i 24² markera po zoni: neto roditeljski tlak prelazi nulu približno 0.34840 i 4.86699; krila približno 0.48989 i 4.86734. Promjena eps na .025 daje drugi roditeljski obrat oko 5.63659. Na eps=.05, normirani ponderirani raw integral 1496.37555 vs egzaktni numerički endpoint 1496.37528; zbrojeni centrirani integral 1500.86596 vs endpoint 1500.86565, maksimalni kroz povijest kvadraturni defekti .004583/.004545. Na dt=.01 i 16² markera defekti .018363/.018212. Rubna prostorna kvadratura izduženih zona ostaje REFINE (najveći defekt 6.21 u normiranoj jedinici, ne prešućivati); interni zajednički rub se poništava do nule. Ovo je reprodukcija potpisane tlačne povijesti, ne puna 3D globalna simulacija/intervalna potvrda kasnih korijena. [Dugi rezultati](parallel_ab_material_preparation/long_results.json).

## 10. Što ostaje

- **DOKAZANO** na glatkim prefiksima: A1 algebrajska redukcija, CORE geometrijska ortogonalnost; B1, B2, B3, AB1 sa stvarnom poviješću; materijalni stres i centered Hessian identitet. 
- **UVJETNO** pod A: A2 i strogi logΦ jaz iz Codexa. Pod navedenim blokovskim petim momentom B dobiva isti donji jaz. Za posebnu stvarnu 2D3C klasu dokazani su M1, geometrijsko intervalno predviđanje i zakon očuvanja na materijalnoj putanji.
- **OPOVRGNUTO** automatski trenutni predznak recentne obnove iz istog pozitivnog J i tlaka; univerzalna fiksna projekcijska frakcija; identifikacija sirovog rada zone s unutarnjom deformacijom.
- **NUMERIČKI** konačna priprema i puni tlak, jedno udvostručenje, materijalna raspodjela, duži interval. Kasni korijeni i površinska kvadratura REFINE.
- **OPEN** opća gornja ograda zajedničkog potpisanog recentnog rada umanjenog za izvorni kvadrat, posebno \(p_t\) / razvoj Hessiana i nove visoke trijade sa stvarnim prijenosima između zona. U B također neograničeni prosječni/adaptivni sat i rijetke skupe iznimke. Geometrijski i logΦ testovi imaju različite numeratore/nazivnike: ne zbrajaju se kao nezavisni troškovi. Ne postoji dokaz globalne regularnosti.

Sve izvedeno bez trošenja ¾D₃. Nijedan konačni periodički test nije dokaz za proizvoljan R³.
