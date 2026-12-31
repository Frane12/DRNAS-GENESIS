# DRNAS — Opća regeneracija tlaka, sferni režimi i adjungirani materijalni krug

31.12.2026. **GLOBAL REGULARITY — OPEN; A i B OPEN; ¾D₃ netaknuto.** Nastavak [paralelnog A/B napada](MIDDLE_CORE_AB_PREPARATION_PRESSURE_AND_MATERIAL_CIRCUIT.md) i [logΦ](MIDDLE_CORE_PRESSURE_LOG_JOINT_WORK_AUDIT.md). Cilj je prenijeti potpisanu cijelu povijest iz materijalne 2D3C kontrole na proizvoljnu punu 3DNS. Ne pretpostavlja se pasivni tlak.

## 1. Puni tlak i njegova samostalna regeneracija

Radimo na glatkom neforsiranom prefiksu, \(\operatorname{div}u=0\). \(b=\nabla p,\ \mathcal R_{ij}=\partial_i\partial_j(-\Delta)^{-1}\), \(p=\mathcal R_{ij}(u_i u_j)\) je kanonski Poissonov tlak. \(p_t\) nije slobodna ulazna varijabla. Iz jednadžbe brzine,
\[
(\partial_t-\nu\Delta)p=\mathcal R_{ij}\left[-\partial_k(u_k u_i u_j)-u_i\partial_jp-u_j\partial_ip-2\nu\partial_ku_i\partial_ku_j\right].
\]
Budući da \(\sum_j\mathcal R_{ij}\partial_j=-\partial_i\), prepisivanjem tlačnih produkata dobiva se
\[
(\partial_t-\nu\Delta)p=2u\cdot\nabla p-\mathcal R_{ij}\partial_k(u_k u_i u_j)+2\mathcal R_{ij}(pS_{ij})-2\nu\mathcal R_{ij}(\partial_ku_i\partial_ku_j).
\tag{1}
\]
Puni materijalni oblik, \(D_t=\partial_t+u\cdot\nabla\):
\[
\boxed{(D_t-\nu\Delta)p=2u\cdot\nabla p+\mathcal C,\quad
\mathcal C=-[\mathcal R_{ij},u\cdot\nabla](u_i u_j)+2\mathcal R_{ij}(pS_{ij})-2\nu\mathcal R_{ij}(\partial_ku_i\partial_ku_j).}
\tag{2}
\]
Tri različita mehanizma u \(\mathcal C\) ostaju vezana istim tlakom i istom dinamikom. Ne dopušta se promjena gauge tlaka nakon diferenciranja; koristi se kanonski. Za oštru materijalnu zonu \(D\), raw tlak \(P_D=-\int_Du\cdot b\) daje
\[
2P_D=-\frac d{dt}\int_Dp+\nu\int_D\Delta p+\int_D\mathcal C.
\tag{3}
\]
Za \(m=|D|,\ U=\fint_Du\), \(P_{\rm rel}=P_D+mU\cdot\fint_Db\), \(U'=-\fint_Db+\nu\fint_D\Delta u\), pa
\[
2P_{\rm rel}=-\frac d{dt}\left(\int_Dp+m|U|²\right)+\nu\int_D\Delta p+2\nu U\cdot\int_D\Delta u+\int_D\mathcal C.
\]
Točni viskozni rubovi ostaju. U posebnoj klasi u prethodnom izvještaju tlak ima jedan vremenski eksponent; ovdje \(\mathcal C\) općenito nije nula. Ne može se jednostavno izbaciti niti zaključiti iz predznaka samoga tlaka.

### Egzaktni 3D kontratest: tlak nastaje iz nule

Na torusu uz \(u_0=(\sin z,\sin x,\sin y)\), \(\nu>0\). Puni tlak \(p_0=0\) (nema uzajamnog para u \(\operatorname{tr}[(\nabla u)^2]\)). Stvarni \(u_t(0)=-(\sin y\cos z,\sin z\cos x,\sin x\cos y)-\nu u_0\) je solenoidalan. Zato
\[
q_p'(0)=2\operatorname{tr}(\nabla u_0\nabla u_t(0))=-6\cos x\cos y\cos z,\quad
p_t(0)=-2\cos x\cos y\cos z.
\tag{4}
\]
Nema preskriptiranog tlaka niti umjetne sile. Polje ovisi o sve tri koordinate. Slijedi potpisani nascentni rad \(g=-u_0\cdot\nabla p_t\) čiji svi modovi imaju \(|k|²=6\). Dvije sferne materijalne zone u t=0 središta \(c_+=(\pi/4,\pi/4,\pi/4)\), \(c_-=(\pi/4,-\pi/4,\pi/4)\), radijusa \(r=1/2\) ne preklapaju se. \(g(c_+)=-3/2,\ g(c_-)=1/2\). Kako je b(0)=0, svi derivirani rubovi i centroidi koji množe b(0) iščezavaju, pa po volumenu
\[
P_D'(0)/m=g(c)M(\sqrt6 r),\quad
P_{\rm rel}'(0)/m=g(c)[M(\sqrt6 r)-M(r)M(\sqrt3 r)],
\qquad M(s)=3(\sin s-s\cos s)/s³.
\]
Nijedna afina aproksimacija, stvarni konačni volumen. M je ball-average Fourierov multiplikator. Eksaktni racionalni alternirajući red \(M(s)=\sum_{n\ge0}(-1)^n 3 s^{2n}/[(2n+1)!(2n+3)]\); za \(s²\le1.5\) redovi 9 i 8 omeđuju. Razlika \(-0.0461964306220256\ldots<0\), potvrđena racionalnim brojnicima i nazivnicima, [rezultat](general_pressure_regeneration_zones/results.json).

| Zona, po volumenu | raw izvod | relativni izvod |
|---|---:|---:|
| \(c_+\) | −1.28672439188 | +0.06929464593 |
| \(c_-\) | +0.42890813063 | −0.02309821531 |

Dakle i u jednom punom 3D polju s početno nultim p, tlačna regeneracija odmah daje suprotne reakcije, a središnje gibanje preokreće fizikalno tumačenje unutarnje deformacije. Strogi znakovi traju kratko po glatkoći. Ne tvrdi se da su to Z rekordi.

Prijenos strogih deriviranih znakova na R³: uzmi periodički konačni vektorski potencijal \(\mathcal A\), legalni \(u_\mathcal R=\nabla\times[\chi(x/\mathcal R)\mathcal A]\) s platoom oko obiju kugli. Za svaki fiksni broj derivacija pogreška u odnosu na \(\chi_\mathcal R u_0\) je \(O(\mathcal R^{-1})\) u ponderiranom Fourier L¹ (svaki spori derivirani omotač nosi taj faktor). Isto \(c_\mathcal R=\chi_\mathcal R^2 c_0+O(\mathcal R^{-1})\), gdje je \(c_0=u_0\cdot\nabla u_0\) solenoidalan i bez srednjeg moda. Lerayev simbol glatko se mijenja oko svakog nenultog fiksnog moda, a daleki Fourierov rep omotača je brz; komutator \(O(\mathcal R^{-1})\) u tim normama. Stoga \(b_\mathcal R(0)=O(\mathcal R^{-1})\) i \(u_{t,\mathcal R}=\nu\chi_\mathcal R\Delta u_0-\chi_\mathcal R^2c_0+O(\mathcal R^{-1})\). Puni \(b_{t,\mathcal R}=-(I-\Pi)[u_t\cdot\nabla u+u\cdot\nabla u_t]\): vodeći parovi imaju omotače \(\chi^2,\chi^3\), oba periodička izvora bez srednjeg moda po solenoidalnosti; viskozni par ne daje gradijent jer \(\Delta u_0=-u_0\). Na platou \(b_{t,\mathcal R}\to\nabla p_t(0)\) u C^k. U konačnim materijalnim kuglama svi ostali članovi derivacije s b(0) nestaju u limesu, pa strogi znakovi ostaju pri dovoljno velikom konačnom \(\mathcal R\). U R³ početni tlak može biti malen, ne tvrdimo da je egzaktno nula. Svako polje ima jedan stvarni kanonski tlak i stvarni lokalni NS razvoj.

## 2. Prostorni modovi: točno uklonjen dipol, ne cijeli tlak

Za kuglu \(B_r(x_*)\) u bilo kojem trenutku i \(u_r(n)=u(x_*+rn)\cdot n\), \(\int_{S²}u_r\,d\Omega=0\). Iz divergencije \(x_i u\) slijedi
\[
U_i=\fint_{B_r}u_i=\frac3{4\pi}\int_{S²}n_i u_r\,d\Omega .
\]
Dakle \(\ell=1\) ortogonalna projekcija radijalne brzine jest upravo \(U\cdot n\). Tlačni rad u okviru središta, s istim kanonskim p,
\[
\boxed{P_{\rm rel}(B_r)=-r²\int_{S²}p(u_r-U\cdot n)\,d\Omega=-r²\sum_{\ell\ge2,m}p_{\ell m}\overline{(u_r)_{\ell m}}.}
\tag{5}
\]
Ovo je egzaktna kutna projekcija, ne zanemarivanje okolnih zona. Nulti mod ne nosi neto protok, prvi mod je tlak na gibanje središta, ostali nose relativni rad. Kugla je trenutni prostorni test; ne pretpostavlja se da se materijalna kugla održava sfernom.

Za stvarni Poissonov izvor \(q_p=-\Delta p\), modovi (za realne ili kompleksne ortonormirane sferne harmonike) 
\[
p_{\ell m}(r)=\frac{r^{-\ell-1}\int_0^r s^{\ell+2}(q_p)_{\ell m}(s)\,ds+r^\ell\int_r^\infty s^{1-\ell}(q_p)_{\ell m}(s)\,ds}{2\ell+1}.
\]
Za \(\ell\ge2\) vanjski odziv je jače prigušen. Egzaktno, rastavi stvarni tlak prema stresu \(u\otimes u\) u središnjem \(B_{\kappa r}\), srednjem prstenu i dalekom izvan \(B_{Lr}\), \(0<\kappa\le1/2,L\ge2\); to nije novi fluid ni novi tlak za svaki donor. Za kanonski kernel \(K_{ij}=\partial_i\partial_j(4\pi|x|)^{-1}\), izvan reza \(|D^2 K|\lesssim |x|^{-5}\). Taylorovim uklanjanjem konstante i linearnog dijela na sferi,
\[
\|(p_{\rm outer})_{\ell\ge2}\|_{L²(S²)}\lesssim r² \int_{|y-x_*|>Lr}|u(y)|²/|y-x_*|^5\,dy,
\]
\[
\|(p_{\rm inner})_{\ell\ge2}\|_2\lesssim r^{-3}\int_{B_{\kappa r}}|u|².
\tag{6}
\]
Za srednji prsten nema pretpostavljenog znaka. Uz postojeću A ogradu \(\|u\|_{L^{3,\infty}}\lesssim_M\nu\), stvarna lokalna energija \(\int_{B_\rho}|u|²\lesssim_M \nu²\rho\). Stoga (6) daje \(C_M(\kappa+L^{-4})\nu²/r²\). Na prirodnoj r~ν²/R_j i aktivnom A prozoru \(|u|\lesssim_M\nu/r\), \(|I_j|\lesssim_M r²/\nu\); integrirani relativni rad izvan srednjeg prstena najviše \(C_M(\kappa+L^{-4})\nu²r\). Na B zadržavaju se stvarne lokalne energije svake ljuske u (6), ne prenosi se A prefaktor.

Dodatno: srednji tlak vezan je uz okolnu anizotropiju. Za \(T_{ij}=\mathcal R_{ij}1_{B_r}\), Newtonov potencijal kugle daje
\[
T=-I/3\ (|x-x_*|<r),\qquad T=\frac{r³}{3|x-x_*|³}(3nn^T-I)\ (|x-x_*|>r).
\]
Zato \(\int_B p+\frac13\int_B |u|²=\int_{\rm outer}T:u\otimes u\). Po radijalnoj derivaciji \(\bar p(r)=-\overline{u_r²}(r)+\int_r^\infty \overline{3u_r²-|u|²}(\rho)\,d\rho/\rho\). To je sferni mean, nije Bernoullijeva kovarijanca. U (1) sparivanje s kuglom eliminira sav **unutarnji** \(pS:T\) (trace S=0) i volumenski unutarnji kubični član \(\partial T\); ostaju stvarni vanjski kvadrupol, kubični rub \(\int_{\partial B}u_r³\) iz skoka T, viskozni rub i obična gradijentna cijena. Oštri rub ne smije se izgubiti. Ovo ne daje automatski gornju ogradu (5). Ako se izvede ista jednakost iz lokalne kinetičke bilance, ne može se zbrajati kao nova rezerva.

## 3. Puni fluid s viskoznim adjungiranim zonama: točna kinetička bilanca

Ne mijenjamo početni podatak niti jednadžbu fluida. Za jedan fiksni terminalni T uzmi nenegativnu konačnu/prebrojivu particiju \(\phi_i(T,x)\), \(\sum_i\phi_i(T)=1\), pojedine konačne mase. Vuci maske unatrag iz stvarnog drifta:
\[
(\partial_t+u\cdot\nabla+\nu\Delta)\phi_i=0,\quad
\sum_i\phi_i=1,\quad \phi_i\ge0,\quad m_i=\int\phi_i=\text{const}.
\]
To su **difuzijske adjungirane zone**, ne oštre materijalne granice. Prirodni transport-difuzija, srodno stochastic-Lagrangian prikazima [Constantin–Iyer](https://arxiv.org/abs/math/0511067); ovdje se koristi obična skalarska adjungirana jednadžba s istim driftom punog zadatka. U R³ može se uzeti prebrojiva terminalna particija kompaktnih maski; pozitivnost, masa, zbroj i integrabilni članovi slijede iz Markovljeva propagatora, monotonog zbrajanja i Cauchyja.

Definiraj \(U_i=m_i^{-1}\int\phi_i u,\ G_i=m_i^{-1}\int\phi_i b,\ E_{c,i}=m_i|U_i|²/2,\ K_i=\int\phi_i|u|²/2\). Adjungiranje **oba** viskozna člana daje
\[
m_i U_i'=-m_iG_i,\qquad K_i'=-\int\phi_i u\cdot b-\nu\int\phi_i|\nabla u|².
\]
Dakle unutarnja varijanca energije \(K_i-E_{c,i}\) ima točno \((K_i-E_{c,i})'=P_{{\rm rel},i}-\nu\int\phi_i|\nabla u|²\), gdje \(P_{{\rm rel},i}=-\int\phi_i(u-U_i)\cdot(b-G_i)\). Zbrajanjem, uz jedan puni tlak i \(\int u\cdot b=0\),
\[
\boxed{\sum_i P_{{\rm rel},i}=-E_c',\quad E_c=\sum_i E_{c,i}\in[0,E(t)] .}
\tag{7}
\]
Zato \(|\int_a^b\sum_iP_{{\rm rel},i}|\le E(a)\) za proizvoljan broj zona, cijelo vrijeme i sve povratke. Na R³ zbroj sparivanja apsolutno konvergira na glatkom prefiksu jer \(\sum m_i|U_i|²\le\|u\|_2²,\ \sum m_i|G_i|²\le\|b\|_2²\). Za nenegativnu opadajuću vremensku težinu w gornji cap je \(w(a)E(a)\) iz integracije po dijelovima. To nije ograda zbroja pozitivnih individualnih radova. Nema trošenja pojačane disipacije. Kod ponovnoga izbora particije, međuetapni rub \(E_{c,new}-E_{c,old}\) mora ostati; nije dopušteno resetirati zone bez cijene.

**Pritisak i anizotropija jedne adjungirane zone.** Iz (2) dobivamo točno
\[
2 P_{{\rm rel},i}=-\frac d{dt}(\int\phi_i p+m_i|U_i|²)+\int\phi_i\mathcal C .
\tag{8}
\]
Stavi \(T^{0}_{ij}=\mathcal R_{ij}\phi_i+\phi_i I_{ij}/3\) (ovdje i u sljedećoj rečenici indeks zone je fiksan, indeksi tenzora se zbrajaju). Trag je nula i \((D_t+\nu\Delta)T^0=[u\cdot\nabla,\mathcal R]\phi_i\). Sparivanje regeneracije s maskom:
\[
\int\phi_i\mathcal C=\int (u\otimes u):[u\cdot\nabla,\mathcal R]\phi_i+2\int pS:T^0-2\nu\int(\partial u\partial u):T^0+\frac{2\nu}3\int\phi_i|\nabla u|².
\]
To je točan prijenos prijašnje sferne strukture na deformirane i difuzijske maske. Njihova anizotropija nastaje iz stvarnog komutatora, ne izvana. Izotropni viskozni dio je već obična energija. Za preostala tri zajednička člana nema dokazane opće potpisane gornje ograde.

## 4. Prijenos prema otvorenom logΦ radu: uklonjen cijeli kubični rad središta

Ostaje presudan razlikovni moment, jer (7) kontrolira obični kinetički rad a Codexov \(J=-\int |u|²u\cdot b\). Postavi \(\Psi(v)=|v|^4/4,\ q(v)=|v|²v\), \(C_\Psi=\sum_i m_i\Psi(U_i)\le L_4\). Tada \(C_\Psi'=-\sum_i m_i q(U_i)\cdot G_i\). Za \(\Phi=L_4+4(\beta-d)\nu² Z\) s **istim** Codexovim kvadratom,
\[
\boxed{(\Phi-C_\Psi)'+\nu(\mathcal D+\ell G)=J_\star-d\nu\|v\|_2²,\qquad
J_\star=-\sum_i\int\phi_i[q(u)-q(U_i)]\cdot b.}
\tag{9}
\]
Ovdje G, v, d, ℓ, Dcal su Codexove oznake. Nema novog troška. \(\Phi-C_\Psi>0\) za nenulti u, pod A \(\Phi-C_\Psi\asymp_M\nu² R_j\) na cijelom kasnom intervalu (uključujući padove), uniformno po particiji. Na rastućem bloku N s jednom zajedničkom terminalnom particijom:
\[
\frac1N\int\frac{J_\star-d\nu\|v\|_2²}{\Phi-C_\Psi}\,dt\ge \log2-O_M(1/N)+\frac\ell N\int\nu G/\Phi.
\]
Stoga i nakon uklanjanja **cijelog** kubičnog rada središta isti strogi nužni jaz \(\log2+\delta_M\) iz Codexa u A ostaje. Ovo nije gornja ograda. Za B mogu se koristiti adaptivne gornje Φ i donje Z ograde prethodnog izvještaja; bez usporedivosti ne proglašavati isti strogi jaz nagađanjem.

Fizički preostala \(\sum\int\phi_i[q(u)-q(U_i)]\cdot b\) nije obična relativna kinetička kovarijanca. Neka \(w_i=u-U_i,\ Q_i=\fint_{\phi_i}q(u)\). Tada \(J_\star=-\sum[\int\phi_i(q(u)-Q_i)\cdot(b-G_i)+m_i(Q_i-q(U_i))\cdot G_i]\). Drugi je stvarni nelinearni Jensenov defekt. Linearni dio egzaktno se veže uz deformacijski tenzor \(T_i=\int\phi_i w_i\otimes w_i\), \(M_U=|U|²I+2U\otimes U\):
\[
T_i'=-\int\phi_i[w_i\otimes(b-G_i)+(b-G_i)\otimes w_i]-2\nu\int\phi_i\sum_k\partial_ku\otimes\partial_ku .
\]
Relativni linearni tlak \(-\int\phi_i M_Uw_i\cdot b=\frac12M_U:T_i'+\nu M_U:\int\phi_i\sum_k\partial_ku\otimes\partial_ku\); \(M_U'\) se mora sačuvati. Budući da \(q(U+w)=q(U)+M_U w+2(U\cdot w)w+|w|²U+|w|²w\), srednji kvadrat međudjelovanja i \(-\frac12 M_U':T_i\) se u točnom ravnotežnom računu međusobno poništavaju. Ostaju stvarni viši centralni momenti; proširenje sve do četvrtog momenta bez novih ograničenja samo vraća izvornu L4 bilancu. Nije dozvoljeno od nje izvesti gornju ogradu kružno.

**Nova nužna fluktuacija pod A.** Neka \(E_{\rm int}=E-E_c=\frac12\sum_i\int\phi_i|u-U_i|²\). \(\|u\|_\infty\lesssim R_j/\nu,\ \|b\|_2\lesssim R_j^{3/2}/\nu\) daju
\[
|J_\star|\lesssim R_j^{7/2}\nu^{-3}\sqrt{E_{\rm int}} .
\]
Uz \(\Phi-C_\Psi\gtrsim_M\nu²R_j\) i prirodni sat \(|I_j|\lesssim_M\nu³/R_j²\), 
\[
\int_{I_j}\frac{|J_\star|}{\Phi-C_\Psi}\le C_M\sqrt{\mathcal V_j},
\qquad \mathcal V_j=\frac{R_j³}{\nu^7}\int_{I_j}E_{\rm int}(t)dt.
\]
Zato iz (9) na svakom dovoljno dugom A bloku \(\sum \mathcal V_j\gtrsim_M N\). Ne može se usitnjavanjem zona proizvoljno ukloniti relativna kinetička fluktuacija potrebna za kritični rad. U fizičkim jedinicama potrebna je razina reda ν⁴/R_j kroz prirodni vremenski prozor, što je kompatibilno s običnom energijom i nije kontradikcija.

Za kontinuumsko terminalno označavanje kernelom (limit sve finijih terminalnih particija) \(E_c(t)=\frac12\|U(T,t)u(t)\|²\) za stvarni pasivni propagator, \(E_{\rm int}(t)=\nu\int_t^T\|\nabla U(s,t)u(t)\|²ds\). To je pasivna, ne dodatna stvarna disipacija. Na kratkom A prozoru duljine \(\epsilon\nu³/R_j²\) gradijentna pasivna energija daje \(E_{\rm int}\lesssim C_M\epsilon\nu⁴/R_j\) (pravi \(\nabla u\) kroz prozor je omeđen), ali novi terminalni rez na svakom mikroprozoru stvara reset \(C_\Psi\): pod Jensenom točno je razlika kvartičnog pasivnog funkcionala plus rub. Nije dozvoljeno zbrajati (9) s nuliranim resetom. Ta činjenica sprječava lažno zatvaranje infinitesimalnim prozorima.

## 5. NEMESIS: zajednički signed budžet kroz t=6

Kontrolna periodička 2D3C putanja iz prethodnog rada: \(u_h=e^{-\nu t}(\sin y,\sin x), p=e^{-2\nu t}\cos x\cos y, \nu=.02\). Vertikalni w ima nultu sredinu i parnu inverzijsku simetriju iz \(3\cos x\). Terminalne maske \(\phi_1(6)=1/2+0.15\sin x+0.1\cos x\sin y,\ \phi_2=1-\phi_1\) u cijelom polju; točne PDE maske ostaju nenegativne, numerika koristi Galerkinovu projekciju. Maske imaju neparni oscilatorni dio, pa vertikalni centroid nula i lokalni raw tlak nula (u·b paran, nulti srednjak); relativni tlak zbog središta nije nula. Stvarni backward scalar advection-diffusion integriran s punim horizontalnim driftom, tlak egzaktan. Četiri kontrole do T=6; N20 ± modovi po osi, dt=.0025, uzorkovanje .01:

- \(E_c(0)\approx0.00063284243235\), \(E_c(6)\approx0.0088495634370\).
- Puni potpisani relativni rad, trapezi: −0.00821665681535; endpoint iz (7) −0.00821672100465; maksimalni defekt kroz cijelo vrijeme \(6.419\,10^{-8}\).
- 222 pozitivna i 378 negativnih uzoraka od 600; nema odsijecanja povrataka. N20 vanjski spremljeni sloj mase maske \(7.65\,10^{-12}\); N12 \(4.31\,10^{-7}\), N16 \(2.86\,10^{-9}\); čuvani svi rezultati.
- [Kod i sve kontrole](general_pressure_regeneration_zones/adjoint_pressure_replay.js), [rezultati](general_pressure_regeneration_zones/results.json). Ova kontrola nije intervalna kontinuumska verifikacija; egzaktna (7) dokazana je neovisno o njoj.

## 6. Status i sljedeći napad

DOKAZANO: (1)–(9), puni početni 3D tlak i konačni sferni relativni znak, prostorna multipolarna odstrana i stvarna signed adjungirana bilanca obične energije. UVJETNO: A centralni logΦ jaz nakon uklanjanja središta, radijusna srednja ljuska i nužna varijanca, stvarna B lokalna energija nije pretpostavljena. OPOVRGNUTO: tlak se može smatrati pasivnim ili predznak sirovog rada određuje deformaciju; kontratest iz punih 3D podataka. NUMERIČKI: T=6 kontrola (7) s cijelim povratima.

**OPEN:** prenijeti konačan zajednički budžet (7) na *isti* kubični rad (9) ili neovisno ograditi \(\mathcal C\) kroz anizotropiju i stvarni dinamički Jensenov/viši centralni odziv. Posebno dokazati koliko često se bliska prostorna ljuska može nanovo uskladiti na prirodnim rekordnim skalama. U B nije pokriven neograničen lokalni sat. Nema općeg predznaka \(\mathcal C\) niti dokaza globalne regularnosti. ¾D₃ netaknuto.
