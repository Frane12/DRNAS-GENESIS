# DRNAS · Može li se (69) svesti na završnih nekoliko rekorda i konačan pojas?

**Prijedlog za neovisnu CORE provjeru · 31. prosinca 2026. · polazište fe488d25**

Promatram upravo nemaskiranu prostornu varijantu (68), s objema vremenskim granicama izravnog odgovora i potpunom potpisanom obnovom. Glavni zaključak za provjeru jest da bi u grani A, na navodnoj singularnoj putanji, Hessian-kompatibilni odgovor imao **točno red završnog rekorda**. Na posljednjih fiksno mnogo rekorda dio njegova potpisanog rada mora ostati u konačnom pojasu frekvencija oko inverzne duljine završnog rekorda. U tom pojasu može se zahtijevati i pozitivna lokalna kontrakcija sa stvarnim Hessianom.

Ovo su nužni uvjeti pod pretpostavkom beskonačnog niza rekorda do konačnog vremena. Nema konstrukcije takvog rješenja. Nije dokazana gornja ograda (69), nije opovrgnuta za stvarna rješenja, a grana B nema ovdje opću dvostranu ocjenu. Rezerva ¾D₃ ostaje netaknuta.

**Polazišta na provjerenom presjeku repozitorija**

- [Tlačni test, osobito (1)–(5) i (14)–(16)](https://github.com/Frane12/DRNAS-GENESIS/blob/fe488d25a17d872c86b2724011406c397fb9a22b/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md)
- [Obnova trijada, osobito (20)–(22), (25), (31)–(34)](https://github.com/Frane12/DRNAS-GENESIS/blob/fe488d25a17d872c86b2724011406c397fb9a22b/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_PRESSURE_TRIAD_RENEWAL.md)
- [Lokalni kvadrat i Hessianov dual, posebno §§4.1 i 5](https://github.com/Frane12/DRNAS-GENESIS/blob/fe488d25a17d872c86b2724011406c397fb9a22b/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_LOCAL_SQUARE_AND_COMMON_HESSIAN_DUAL.md)

## 1. Tvrdnje i jedinice

Radimo na glatkim prefiksima istog neforsiranog 3DNS rješenja na $\mathbb R^3$, uz pretpostavke regularnosti, opadanja i normalizacije iz (68). Neka je $Z=\|\nabla u\|_2^2/2$, $Y=Z'$, $R_j=2^jZ(a)$, $t_j$ prvi doseg $R_j$, $I_j=[t_j,t_{j+1})$, $m_j=\int_{I_j} Z$, $X_j=R_jm_j/\nu^3$. Zadržavamo cijele intervale, uključujući padove. Za $J\le j< n=2J$ dopuštamo svaku mjerljivu podjelu $\Theta_j=D_j\sqcup D'_j$ iz (68). Obnova djeluje na $D_j$, izravni dio na $D'_j$.

Pišimo $R=R_n$ za dosegnutu završnu razinu, $H_p=\nabla^2p$ i

$$
W_J=\mathscr P_H(\mathcal T_R+\mathcal T_D),\qquad
\mathscr P_H T=\nabla^2\Delta^{-2}\operatorname{divdiv}T .
$$

Indeks R na $\mathcal T_R$ znači obnovu. Za $K>0$ neka $P_{\le K}$ ima realni glatki radijalni simbol $\chi(\xi/K)$, jednak jedan na jediničnoj kugli i nula izvan dvostruke. Za $0<\epsilon<1<N$ postavimo

$$
\mathcal P_{\epsilon,N}=P_{\le NR/\nu^2}-P_{\le\epsilon R/\nu^2}.
$$

**Predložena ocjena.** Na svakom dovoljno kasnom bloku gornja ocjena vrijedi bez ograničenja na $X_j$. Donje ocjene u nastavku pretpostavljaju granu A, $\sup_j X_j\le M$. Postoje fiksni cijeli $L\ge1$ i $c,C>0$ takvi da za $k=n-L$ vrijedi

$$
 c\frac{R}{\nu^3}
 \le\|W_J\|_{L^\infty([t_k,t_n];{\rm BMO})}
 \le\|W_J\|_{L^\infty([b_J,t_n];{\rm BMO})}
 \le C\frac{R}{\nu^3}.
\tag{A}
$$

Za neke fiksne $\epsilon,N$, neovisne o $J$ i odabiru podjele, vrijedi

$$
\boxed{\int_{t_k}^{t_n}\!\!\int_{\mathbb R^3}
 H_p(r,x):\mathcal P_{\epsilon,N}W_J(r,x)\,dx\,dr\ge c.}
\tag{B}
$$

Konstante mogu ovisiti o podacima, glatkom rezu i M. Nema tvrdnje o univerzalnoj numeričkoj vrijednosti $L,\epsilon,N$. Pojas u (B) odnosi se na prostornu Fourierovu varijablu **zajedničkog odgovora**, različitu od toplinske stope $\sigma$ pojedine trijade.

Do završnog koraka koristimo $\nu=1$. Zamjenom $\tau=\nu t$, $v=u/\nu$ i $\pi=p/\nu^2$ dobivamo $R^{(1)}=R/\nu^2$, $m_j^{(1)}=m_j/\nu$, nepromijenjen $X_j$. U (68) vrijedi $W_J^{(1)}=\nu W_J$. Doista, $b_t$ i težina $\ell=Y/(R_jh)$ ne mijenjaju se, $Q_t$ ostaje isti, dok se vanjski vremenski integral množi s $\nu$. U obnovi je stres kuban u gradijentima, a $1/R_j$ i unutarnji vremenski integral zajedno daju $\nu^3$, pa preostaje isti vanjski faktor $\nu$. Sve dobne granice prenose se s vremenom. Integral rada (B) ostaje nepromijenjen.

## 2. Jedna divergencija uklanja potrebu za normom matričnog propagatora

Neka je $U(s,r)$ komponentni pasivni transport s punom brzinom $u$, $H_\tau=e^{\tau\Delta}$, $z=U(t,a)u(a)$, $w=u-z$, $B=\Pi w$. Za jedan rekord definirajmo $\Psi_j(s)$ Rieszovim prikazom na solenoidalnim poljima

$$
\langle\Psi_j(s),f\rangle =
\frac1{R_j}\int_{D_j\cap[s,t_n]}
 DP(H_{t-s}B(s))[H_{t-s}\Pi f]\,dt .
$$

Ovdje je $P$ cijeli potpisani kubni rad rastezanja. Pišimo
$F_j(s)=-(\nabla B(s))^T\Psi_j(s)$, tj. $(F_j)_m=-\partial_m B\cdot\Psi_j$.
Neka je $f_j(t)=1_{D'_j}(t)\ell(t)$, a $\gamma_j=q_jH_j^*$ i $d_j$ granice dobi iz (14). Svi članovi izvan vlastite domene su nula. Uvedimo

$$
\Xi(r)=\sum_{j=J}^{n-1}\left[
\int_r^{t_n} U(s,r)^*F_j(s)\,ds+
\int_{r+\gamma_j}^{r+d_j} f_j(t)\,U(t,r)^*b_t\,dt\right].
\tag{C}
$$

Za svaki glatki probni vektor $h_0$, formula (67) i $\mathcal V(s,r)\nabla h_0=\nabla U(s,r)h_0$ daju, s divergencijom po indeksu derivacije,

$$
\langle\operatorname{div}\mathcal T_R(r),h_0\rangle
=-\int_r^{t_n}\langle\mathscr T(s),\nabla U(s,r)h_0\rangle ds
=\sum_j\int_r^{t_n}\langle F_j(s),U(s,r)h_0\rangle ds.
$$

Za izravni dio (5) daje $\operatorname{div}Q_t=U(t,r)^*b_t-H_{t-r}b_t$ po odgovarajućem indeksu. Ako konvencije tenzora imaju suprotni red indeksa, jedan se transponira prije prve divergencije. Druga divergencija ne ovisi o tom izboru. Budući da je $\operatorname{div} H_{t-r}b_t=0$, slijedi

$$
\boxed{W_J=\mathcal M\Xi,\qquad
\mathcal M=\nabla^2\Delta^{-2}\operatorname{div},\qquad
\langle H_p,W_J\rangle=\langle-\nabla p,\Xi\rangle.}
\tag{D}
$$

Zadnji predznak slijedi iz $\langle p,\operatorname{div}\Xi\rangle$. Odbačen je samo prostorno nemaskiran solenoidalan toplinski član. Nijedna dobna granica nije izbrisana. Ovo ne daje kontrakciju za $\mathcal V$ na svim matricama. Dovoljno je njegovo djelovanje na stvarnim gradijentima.

## 3. Jednolike ocjene izvora i gornja BMO ograda

Pišemo $G_C=\|\nabla C\|_2^2$, $A_C=\|\Delta C\|_2^2$. Na cijelom prefiksu do $t_{j+1}$ vrijedi

$$
 G_u+G_B\le C R_j,\qquad A_u+A_B\le C R_j^3,\qquad
 \|u\|_\infty\le C R_j .
\tag{E}
$$

**Provjera za pasivni dio.** Za svaki završni presjek skalirajmo duljinu s $1/R_j$ i vrijeme s $1/R_j^2$, brzine s $1/R_j$. Na prethodnom prozoru normalizirane duljine dva vrijedi $G_u\le4$ u tim jedinicama. Iz $\frac12G_u'+A_u/2\le C G_u^3$ slijedi $\int A_u\le C$ na prozoru. Iz testa pasivne jednadžbe s $-\Delta z$, kao u (22), vrijedi i za sam $z$ prije projekcije $\sup G_z+\int A_z\le C_a$ u izvornim jedinicama, jer $\|z\|_\infty\le\|u(a)\|_\infty$ i $\int Z<\infty$. U normaliziranim jedinicama ta se cijena dijeli s $R_j$.

Za $z$ nakon dviju derivacija čisti transport nestaje. Preostale tipove integrala ograničavamo s

$$
 C\|\nabla u\|_2\|\nabla^2z\|_2^{1/2}\|\nabla^3z\|_2^{3/2}
 +C\|\nabla^2u\|_2\|\nabla^2z\|_2^{3/2}\|\nabla^3z\|_2^{1/2}.
$$

Young daje $A_z'\le C(G_u^2+A_u^{2/3})A_z$. Isti račun vrijedi za $z=u$ pošto tlak iščezava u solenoidalnom testu. Koeficijent je integrabilan s uniformnom ogradom. Odabir čvora iz prve polovice prozora i Grönwall daju (E) za obje druge derivacije. Na samom početku, kad nema prethodnog prozora, dovoljan je fiksni regularni prefiks. Za $B=u-\Pi z$ koristimo samo $L^2$ projekciju. Za brzinu koristimo $\|u\|_\infty\le C G_u^{1/4} A_u^{1/4}$.

Procjena prije (32), bez niskog reza kao u §5 uz (68), za proizvoljan $f$ u definiciji $\Psi_j$ daje

$$
\|\Psi_j(s)\|_2\le C R_j^{-1}G_B(s)^{3/4} A_B(s)^{1/4}
\le C R_j^{1/2}.
$$

Doista $W_D(\sigma,s)\le1/\sigma$ poništava dva od tri izvoda, a preostali se po zbroju valnih vektora može staviti na jedan od dvaju faktora $B$. Fourierov Young daje $\|f\|_2\sqrt{G_B}\|\widehat B\|_1$. Iz (E), Höldera i Soboljevljeve nejednakosti

$$
\|F_j\|_1\le C R_j,\qquad \|F_j\|_{3/2}\le C R_j^2 .
$$

Na fronti iz (2),(3) vrijedi $0<\ell\le h\le C R_j$, $\|b_t\|_1\le C$, $\|b_t\|_{3/2}\le C\sqrt{A_u/Z}\le C R_j$. Iste dvije ocjene zato vrijede za $f_j b_t$. Zbroj po $j$ je geometrijski. Za svako fiksno $r$ formula (C) ima oblik
$\Xi(r)=\int_r^{t_n} U(s,r)^*F^{(r)}(s)\,ds$ uz

$$
\sup_{r,s}\|F^{(r)}(s)\|_1\le C R,\qquad
\sup_{r,s}\|F^{(r)}(s)\|_{3/2}\le C R^2 .
\tag{F}
$$

Ovisnost o $r$ u izravnom dijelu su upravo dva ruba dobi.

**Prijelaz na BMO bez logaritma.** Zbog solenoidalnog drifta $U^*$ je kontrakcija u $L^1$ i vrijedi $\|U(s,r)^*\|_{1\to\infty}\le C(s-r)^{-3/2}$. To slijedi iz Nashove nejednakosti $\|v\|_2^{10/3}\le C\|v\|_1^{4/3}\|\nabla v\|_2^2$ u energetskoj jednakosti, zatim dualnošću i spajanjem dviju polovica prozora. Isti dokaz vrijedi za oba smjera vremena u odgovarajućim jednadžbama. Za svaku kuglu polumjera $\rho$ mala vremena daju $C R \rho^2$, a veća najviše $C R\rho^3\int_{\rho^2}^{\infty}h^{-3/2}dh$. Dakle

$$
\int_{B(x,\rho)}|\Xi(r)|\le C R\rho^2 .
\tag{G}
$$

Jezgra $\mathcal M$ ima veličinu $C|x|^{-2}$ i gradijent $C|x|^{-3}$, što se dobije s tri derivacije fundamentalnog rješenja $\Delta^2$ u tri dimenzije. Za dio $\Xi$ unutar dvostruke kugle prosječna apsolutna vrijednost izlaza na kugli je najviše $C\rho^{-2}\int_{2B}|\Xi|\le C R$. Za ostatak oduzmimo njegovu vrijednost u središtu. Na ljusci radijusa $2^m\rho$ doprinos oscilaciji je najviše $C\rho(2^m\rho)^{-3}R(2^m\rho)^2=C R2^{-m}$. Zbrajanjem dobivamo gornju ocjenu (A) za obje grane. Zadržavanje oscilacije umjesto apsolutnog maksimuma uklanja mogući logaritamski gubitak.

## 4. Donja ograda na stvarnom završnom dijelu bloka

Ovo je ključna provjera. Sama (68) s neodređenom pogreškom $o(J)$ ne može se primijeniti na posljednjih fiksno mnogo rekorda. Umjesto toga ponovno računamo rad za $r\in[t_k,t_n]$ uz $J\le k<n$. Neka su

$$
m_{k,n}=\sum_{i=k}^{n-1}m_i,\qquad
\beta_{k,n}=R_k m_{k,n},\qquad
V_{k,n}=\sum_{j=k}^{n-1}R_j^{-1}\int_{D_j} A_B .
$$

U fizičkim jedinicama $\beta_{k,n}=R_k m_{k,n}/\nu^3$. Pokazujemo

$$
\boxed{\int_{t_k}^{t_n}\langle H_p,W_J\rangle\,dr
\ge n-k+V_{k,n}
 - C(\beta_{k,n}+\sqrt{\beta_{k,n}})-o_k(1).}
\tag{H}
$$

Ovdje $o_k(1)$ je uniformno po $n$ i podjelama. U (C) su na ovom vremenskom odsječku svi primatelji s $j<k$ automatski odsutni zbog smjera vremena. Tako se računa upravo restrikcija izvornog $W_J$, bez pripisivanja ranijih radova kasnijoj povijesti.

### 4.1. Izravni dio

Na $D'_j$ iz (4) uz donji rub $t-d_j$ stari ostatak i uklonjena najmlađa dob daju apsolutno sumabilnu grešku nakon množenja s $\ell$ i integriranja, po (15)–(16). Ovdje je vraćen cijeli prostorni dio. Treba još oduzeti eventualno izbačeni odsječak $[t-d_j,\min(t_k,t-\gamma_j)]$. Ako nije prazan, označimo njegove krajeve s $r_1,r_2$. Njegov rad prije množenja s $\ell$ iznosi

$$
\langle b_t,U(t,r_2)u(r_2)-U(t,r_1)u(r_1)\rangle .
$$

To je razlika dviju punih propagacija po Duhamelu, uključujući sve povratke. Po (3),(E) i kontrakciji njezin modul je $\le C R_k$ jer su oba kraja najkasnije u $t_k$. Za velike $j$ vrijedi $t-d_j\ge a$.

Na fronti $\ell^2\le Y/R_j$, pa $\int_{\Theta_j}\ell\le\sqrt{m_j/R_j}$ po $|\Theta_j|\le m_j/R_j$ i $\int_{\Theta_j}Y/R_j\le1$. Ukupna dodatna greška je

$$
 C R_k\sum_{j=k}^{n-1}\sqrt{m_j/R_j}
 \le C\sqrt{\beta_{k,n}} .
$$

Izravni dio zato daje $\sum_{j=k}^{n-1} y_j(D'_j)$ do te greške i sumabilnog repa, gdje $y_j(D)=R_j^{-1}\int_DY$.

### 4.2. Obnova

Označimo $g=-\nabla p$ i $a_k(s)=\int_{t_k}^s U(s,r)g(r)\,dr$. Na $s\ge t_k$ jednadžba (31) točno se rastavlja kao

$$
(\partial_s-\Delta)B=f_k^{\rm nov}+f_k^{\rm star}+e,\qquad
f_k^{\rm nov}=-\Pi[(a_k\cdot\nabla)B],\qquad
f_k^{\rm star}=-\Pi[(U(s,t_k)w(t_k)\cdot\nabla)B].
$$

Po (C),(D) i Fubiniju upravo $f_k^{\rm nov}$ daje rad obnove za $r\ge t_k$. Za svaki $t\in D_j$ diferenciranje po $s$ daje

$$
P(B(t))=P(H_{t-t_k}B(t_k))+
\int_{t_k}^{t} DP(H_{t-s}B(s))
 [H_{t-s}(f_k^{\rm nov}+f_k^{\rm star}+e)(s)]\,ds.
$$

Tri korekcije kontroliramo odvojeno.

1. Po (E) i kontrakciji topline
$|P(H_{t-t_k}B(t_k))|\le C\|\nabla B(t_k)\|_3^3\le C R_k^3$.
Nakon integriranja i normalizacije cijena je $\le C R_k^3\sum_{j=k}^{n-1}m_j/R_j^2\le C\beta_{k,n}$.
2. Budući da $\|w(t_k)\|_\infty\le C R_k$, za $i\ge k$ vrijedi
$p_i(f_k^{\rm star})=\int_{I_i}\|f_k^{\rm star}\|_2^2\le C R_k^2 m_i$ po (34). Ta ista formula daje $H_i^{\rm aux}=R_i^{-2}\int_{I_i}G_B^{3/2}A_B^{1/2}\le C m_i$. Po (32) ukupna cijena iznosi najviše

$$
 C\sum_{i=k}^{n-1}\sum_{j=i}^{n-1}2^{i-j}
 \sqrt{p_i(f_k^{\rm star})H_i^{\rm aux}}
 \le C R_k\sum_{i=k}^{n-1}m_i=C\beta_{k,n}.
$$

3. Dio $e$ košta $o_k(1)$ po (31),(32) jer su $\sum p_i(e)$ i $\sum H_i^{\rm aux}$ konačni. Procjena vrijedi i za odrezane intervale, budući da rabi apsolutne vrijednosti prije vremenskog zbroja.

Po (25) bez reza, kao u uvodu §5 uz (68), $\sum R_j^{-1}\int_{D_j}P(B)$ daje $\sum y_j(D_j)+V_{k,n}$ do apsolutno sumabilnih grešaka. Dodavanjem izravnog dijela na komplementu i uporabom $1-y_j(\Theta_j)\le C m_j$ iz (1) dobivamo (H). Viskozna cijena pojavljuje se samo jednom.

### 4.3. Odabir fiksne duljine

U grani A, $\beta_{k,n}=\sum_{i=k}^{n-1}2^{k-i}X_i\le2M$. Odaberimo fiksni $L$ dovoljno velik da je $C(2M+\sqrt{2M})+1\le L/2$. Za sve dovoljno velike $J$ imamo $k=n-L\ge J$ i

$$
\int_{t_k}^{t_n}\langle H_p,W_J\rangle dr\ge L/2,\qquad
\int_{t_k}^{t_n}\|H_p\|_{\mathcal H^1}dr\le C m_{k,n}\le C_M 2^L/R .
\tag{I}
$$

Druga ocjena je Hardyjeva cijena iz (68). Dualnost s BMO odmah daje donju ogradu (A). Zapravo je za ovaj korak dovoljno da na promatranim blokovima $\beta_{n-L,n}\le B_0$ uz $C(B_0+\sqrt{B_0})+1\le L/2$. Nisu potrebne ograde za $X_i$ na cijeloj ranijoj povijesti. Za proizvoljnu granu ostaje kvantitativna (H) čak i kada je njezina desna strana negativna.

## 5. Zatvaranje preniskih i previsokih frekvencija u grani A

U ovom odjeljku $L$ je već fiksiran. Po (34) vrijedi $c_M R_i\le Z\le2R_i$ na svakom kasnom $I_i$ u A. Zato $t_n-t_k\le C_{M,L} R^{-2}$. Isti red slijedi i iz upravo navedene lokalne pretpostavke s $B_0$, jer za $s\in[t_k,t_n]$ vrijedi $1/Z(s)\le1/R_n+C m_{k,n}$ integriranjem $Y\le C Z^3$.

Iz (F) i kontrakcije za sva $r\in[t_k,t_n]$ imamo
$\|\Xi(r)\|_1\le C_{M,L}/R$. Nadalje, interpolacija Nashove ocjene i kontrakcija daje $\|U(s,r)^*\|_{3/2\to 6}\le C(s-r)^{-3/4}$. Slijedi

$$
\|\Xi(r)\|_6\le C R^2\int_0^{t_n-r} h^{-3/4}\,dh
 \le C_{M,L} R^{3/2}.
\tag{J}
$$

Fourierov simbol $\mathcal M$ ima stupanj $-1$. Na glatkom dijadskom prstenu radijusa $K$ njegova jezgra ima oblik $K^2\psi(Kx)$ za fiksnu Schwartzovu funkciju $\psi$. Dakle norme jezgre u $L^\infty,L^{6/5},L^1$ redom su $\le C K^2,C K^{-1/2},C K^{-1}$. Geometrijskim zbrajanjem prstenova pri niskim odnosno visokim frekvencijama iz (D),(J) dobivamo

$$
\|P_{\le\epsilon R}W_J(r)\|_\infty\le C_{M,L}\epsilon^2 R,\qquad
\|(I-P_{\le NR})W_J(r)\|_\infty\le C_{M,L} N^{-1/2} R .
\tag{K}
$$

Nulti mod uzimamo u kanonskoj realizaciji (D). Za integral rada i BMO dopuštena prostorna konstanta nema učinka. Kako je $\int_{t_k}^{t_n}\|H_p\|_1dr\le C_{M,L}/R$, ukupan apsolutni doprinos dvaju krajeva iznosi najviše $C_{M,L}(\epsilon^2+N^{-1/2})$. Najprije fiksiramo $L$, zatim dovoljno mali $\epsilon$ i dovoljno velik $N$ tako da je taj izraz najviše $L/4$. Iz (I) dobiva se (B) s desnom stranom $L/4$. Nisu odabrane različite frekvencije za različite vremenske presjeke.

### 5.1. Stvarni pozitivni prostorni preklop

Stavimo $W_*=\mathcal P_{\epsilon,N}W_J$. Ocjene jezgre na fiksnom pojasu i (J) daju $\|W_*\|_\infty\le C R$ i $\|W_*\|_1\le C R^{-2}$. Po (E) i Poissonovoj jednadžbi
$\|H_p\|_1\le C R$ te $\|H_p\|_2\le C\|\nabla u\|_4^2\le C R^{5/2}$, pri čemu prva ograda koristi Hardyjev rezultat iz (68), a druga Parsevalovu jednakost.

Stoga je $|\langle H_p,W_*\rangle|\le C R^2$ u svakom času. Po (B) i trajanju $\le C R^{-2}$ postoji skup vremena mjere $\ge cR^{-2}$ sa $\langle H_p,W_*\rangle\ge cR^2$. U svakom takvom času možemo maknuti točke na kojima je barem jedna od sljedećih triju ograda prekršena

$$
 |H_p|\ge\delta R^4,\qquad |W_*|\ge\delta R,\qquad
 H_p:W_*\ge\delta |H_p|\,|W_*| .
\tag{L}
$$

Pozitivni rad uklonjenog dijela ne prelazi
$\delta R^4\|W_*\|_1+\delta R\|H_p\|_1+\delta\|H_p\|_1\|W_*\|_\infty\le C\delta R^2$.
Za fiksni mali $\delta$ ostaje rad barem $c'R^2$. Za preostali skup $E_r$ on je najviše
$\|W_*\|_\infty\|H_p\|_2|E_r|^{1/2}\le C R^{7/2}|E_r|^{1/2}$. Dakle $|E_r|\ge c R^{-3}$. Gornju ogradu $C R^{-3}$ daje već prvi prag i $\|H_p\|_1$. Norme matrica su Frobeniusove.

U fizičkim jedinicama slijedi **ista točka i isto vrijeme** za stvarni $H_p$ i filtrirani zajednički $W_*$ na skupovima vremenske mjere $\gtrsim\nu^3/R^2$ i prostorne mjere $\gtrsim(\nu^2/R)^3$ po odabranom vremenu. Pragovi su $|H_p|\gtrsim R^4/\nu^6$ i $|W_*|\gtrsim R/\nu^3$, uz strogo pozitivan kutni faktor iz (L). Skup ne mora biti kugla. Ovdje je $r$ vrijeme izvora u adjungiranom integralu. Ne identificiramo ga s vremenom primatelja $t\in\Theta_j$, niti tvrdimo da su oba pojedinačna mehanizma u toj točki pozitivna.

## 6. Uža meta i neovisna provjera

U grani A za kontradikciju je dovoljno naći dopuštenu podjelu i zajednički podniz blokova za koje je potpisani rad iz (B) najviše $o(1)$ za svako fiksno $L,\epsilon,N$. Dovoljna bi bila čak i ocjena

$$
\frac{\nu^3}{R}\|\mathcal P_{\epsilon,N}W_J\|_{L^\infty([t_{n-L},t_n]\times\mathbb R^3)}
\longrightarrow 0
$$

na tom podnizu, jer je Hardyjev trošak na završnom odsječku $O(\nu^3/R)$. Ovdje se traži da omjer prema prirodnoj veličini teži nuli. Ne traži se spuštanje cijele norme s reda $2^{2J}$ na red $J$. Ipak, takav gubitak zasad nije dokazan.

Jedan još uži test dobiva se ako se $\epsilon,N$ u (K) uzmu kao potencije dvojke. Tada se pojas u (B) točno teleskopski rastavlja na fiksno mnogo prstenova $P_{\le 2^{m+1}R/\nu^2}-P_{\le 2^m R/\nu^2}$ s cijelim $m$. Na svakom kasnom bloku barem jedan daje strogo pozitivan rad ograničen odozdo konstantom neovisnom o $J$. Na beskonačnom podnizu može se uzeti isti relativni indeks $m$. Obratno, za isključenje A bilo bi dovoljno pokazati da za jednu dopuštenu podjelu, za svaki fiksni $L,m$, pozitivni dio **ukupnog integriranog rada prstena** ide u nulu po zajedničkom podnizu. Nije dopušteno mijenjati podjelu između prstenova i zatim zbrajati nekompatibilne radove.

**Zašto sljedeći korak ostaje težak.** (L) uključuje stvarni tlak u trenutku izvora i buduću osjetljivost istog fluida. Predznak trenutačne regeneracije i neovisne norme dvaju tenzora ne određuju njihov kut. Za granu B treba zasebno kontrolirati slučaj kad $\beta_{k,n}$ u (H) nije mala prema duljini promatranog dijela. Niti jedna konačna simulacija ne daje sama taj prijelaz.

### Upute za Dot

1. Izvedi (C)–(D) od početka iz (5),(67). Provjeri oba rasporeda tenzorskih indeksa, znak $\operatorname{div}\mathcal T_R$, solenoidalan toplinski ostatak i činjenicu da vremenski rubovi ostaju.
2. Pokušaj srušiti (E) za pasivni $z$ i (F) za puni potpisani izvor. Provjeri ocjenu (G) i prijelaz s lokalne mase na BMO bez pretpostavke kontrakcije matričnog propagatora.
3. Najvažnije je provjeriti (H) nakon reza $t_k$. Zadrži početni kubni član, stari advektor, oba ruba izravnog odgovora, sumabilne greške i sva tri faktora trijade. Nemoj lokalizirati neodređeni $o(J)$ iz (68).
4. Ako prethodno prođe, provjeri (J)–(L) i napadni potpisani rad jednog fiksnog relativnog prstena iz pune evolucije. Posebno traži može li pozitivna korelacija $H_p:W_*$ opstati pri uzastopnim promjenama skale. Svaki rub nakon promjene skale mora biti vidljiv. Sačuvaj granu B kao zaseban otvoren slučaj, bez ¾D₃.

## Dodatak · Provjera Fourierova predznaka u (D)

Na deset periodičnih polja provjerene su jednakosti $W=\mathscr P_H T=\mathcal M\Xi$ i $\langle H_p,T\rangle=\langle H_p,W\rangle=\langle-\nabla p,\Xi\rangle$ za $\Xi=\operatorname{div}T+$ solenoidalan toplinski član. Druga provjera ponovljena je s istim Fourierovim rezom u sva tri rada. Tlak dolazi iz solenoidalne brzine, a tenzor je nasumičan kako bi test obuhvatio i asimetrični dio. Najveći apsolutni ostatak bio je $2{,}61\cdot10^{-17}$ ili manji. Ova provjera obuhvaća Fourierovu algebru za zadani tenzor. Nema vremenskog propagatora, provjere stvarne deformacije iz (67), niti dokaza (A) ili (B) iz numerike.

Python 3 i NumPy

```python
import numpy as np
rng = np.random.default_rng(20261231)
def check(n):
    k = np.array(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3), indexing="ij"))
    k2 = (k*k).sum(0)
    d = np.maximum(1,k2)
    kk = k[:,None]*k[None,:]
    axes = (-3,-2,-1)
    def ft(x): return np.fft.fftn(x,axes=axes)
    def iv(x): return np.fft.ifftn(x,axes=axes).real
    def rand(*shape):
        return ft(rng.normal(size=(*shape,n,n,n)))*(k2<=9)
    def sol(v): return v-k*(k*v).sum(0)/d
    u = iv(sol(rand(3)))
    p = -(kk*ft(u[:,None]*u[None,:])).sum((0,1))/d
    H = iv(-kk*p)
    g = iv(-1j*k*p)
    T = rand(3,3)
    W = kk*(kk*T).sum((0,1))/d**2
    X = (1j*k[None,:]*T).sum(1)+np.exp(-.09*k2)*sol(rand(3))
    W2 = -1j*kk*(k*X).sum(0)/d**2
    err = np.max(np.abs(iv(W-W2)))
    vals = []
    for m in (1., ((k2>=2)&(k2<=6)).astype(float)):
        vals.append([np.sum(H*iv(m*T))/n**3, np.sum(H*iv(m*W))/n**3,
                     np.sum(g*iv(m*X))/n**3])
    return max(err,np.max(np.ptp(vals,axis=1))), vals[0][0]
out = [check(n) for n in (19,25) for repeat in range(5)]
print(max(x[0] for x in out), min(x[1] for x in out), max(x[1] for x in out))
assert max(x[0] for x in out) < 1.e-11
```
