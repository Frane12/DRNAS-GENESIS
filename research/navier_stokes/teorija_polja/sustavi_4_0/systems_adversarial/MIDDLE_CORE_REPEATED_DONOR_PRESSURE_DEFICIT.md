# DRNAS — može li isti donor plaćati sva sljedeća udvostručenja?

**GLOBAL REGULARITY — OPEN.** Nastavak [§8.3, jednadžbe (18) i (19)](MIDDLE_CORE_ABSOLUTE_RECORD_SOURCE_AUDIT.md), uz [lokalni helički Gram](MIDDLE_CORE_FRONT_LOCAL_HELICAL_GRAM_AND_RELATIVE_ZONE_AUDIT.md) s maina a14329e2. [Proračun i kontratestovi](donor_reuse/README.md).

**Glavni rezultat.** Jedan vremenski odsječak stvarnog tlaka ima konačan zajednički kvadratni učinak na sve kasnije rekorde, neovisno o broju zona koje posreduju prijenos. Vrijedi i ocjena za sve odsječke zajedno s geometrijski opadajućim križnim članovima. Potencijalni slom zahtijeva barem linearan rast zbroja kvadrata normaliziranih novih tlačnih impulsa. Čak i tada njihovi stvarni predznaci i deformacija moraju proći dodatni test. Ne dobivamo univerzalnu divergenciju deficita.

## 1. Što se mora dokazati neovisno o identitetu

Radimo na proizvoljnom glatkom prefiksu stvarnog neforsiranog rješenja na $\mathbb R^3$, $\nu>0$, uz dovoljno regularnosti i propadanja za navedene operacije. Početak $a$ je regularno vrijeme, $Z_0>0$. Neka su
$$
 E=\|u\|_2^2/2,\quad Z=\|\omega\|_2^2/2,\quad A=\|\nabla\omega\|_2^2,\quad
 Y=Z'=P-\nu A,\quad P=\int\omega\cdot(\omega\cdot\nabla)u .
$$
$R_j=2^jZ_0$, $t_j$ su prvi dosezi, $I_j=[t_j,t_{j+1})$, $m_j=\int_{I_j}Z$. Na $\mathcal F=\{Z=\max_{[a,t]}Z,\ Y>0\}$ vrijedi $dR=Y\,dt$. Koristimo $\Theta_j$ iz §8.3 ili uži $\Theta_j^{\rm new}$ iz lokalnog Grama. Pišimo
$$
 D_j^{\rm rec}=\frac1{R_j}\int_{\Theta_j}(\mathcal T_j-\mathcal N_j)\,dt,\qquad
 y_j=\frac1{R_j}\int_{\Theta_j} Y\,dt .
$$
Prethodni izvod daje
$$
 0\le y_j\le1,\qquad |D_j^{\rm rec}-y_j|+1-y_j\le C m_j,\quad
 \sum_{j<n}m_j=\frac{E(a)-E(t_n)}{2\nu}.                    \tag{1}
$$
Na dovršenim intervalima $\int_{I_j\setminus\mathcal F}Y=0$ uz sve padove i povratke. Na nedovršenom je točno $Z(t)-R(t)$ ako se kreće iz $t_j$. Ni u jednoj procjeni ne zamjenjujemo integral apsolutnih stopa izvan fronte nulom.

Zato bi tvrdnja $\sum_j(1-D_j^{\rm rec})_+=\infty$ na hipotetskom beskonačnom nizu već bila kontradikcija. Tražimo nezavisnu gornju procjenu iz PDE. U nastavku odvojeno dokazujemo što se može platiti, a gdje bi takvu procjenu tek trebalo dobiti. Uvodimo test **ukupnog** polja na tim istim vremenima, bez preslagivanja disipacije po ćelijama.

## 2. Solenoidalni test uklanja izravni tlak, ali ostavlja njegovu povijest

Stavimo
$$
 B=-(\omega\cdot\nabla)\omega,\qquad
 b_t=\frac{\Pi B(t)}{\sqrt{2Z(t)A(t)}},\qquad h(t)=\langle b_t,u(t)\rangle,\qquad
 x(t)=\nu\sqrt{A(t)/(2Z(t))}.
$$
Indeks $t$ označava završni presjek, ne izvod. Kod nultog polja nema napredovanja. Iz $\operatorname{div}\omega=0$ i $\Pi u=u$ dobiva se
$$
 h=P/\sqrt{2ZA},\qquad
 Y=\frac{2Z}{\nu}x(h-x)=\frac{Z}{2\nu}\big[h^2-(h-2x)^2\big].       \tag{2}
$$
Na fronti $h>x>0$ i $Y/R_j\le h^2/\nu$. Zadržan je cijeli viskozni gubitak. Podaci za $B$ i za $\Pi B$ imaju isti globalni rad na $u$, ali nemaju isti rad na gradijentu tlaka.

Dvije važne ograde ne zahtijevaju nikakvu pretpostavku o broju zona
$$
 \|b_t\|_1\le C,\qquad \|b_t\|_{3/2}\le C\sqrt{A/Z}.        \tag{3}
$$
Prva se ne smije izvesti iz lažne jake $L^1$ omeđenosti Lerayeve projekcije. Po teoremu Coifman–Lions–Meyer–Semmes o div–curl produktu, svaka $\omega\cdot\nabla\omega_i$ ima normu realnog Hardyjeva prostora $\mathcal H^1$ najviše $C\|\omega\|_2\|\nabla\omega_i\|_2$. Rieszovi operatori drugoga reda preslikavaju $\mathcal H^1$ u $L^1$. Vidi [prethodni argument za brzinu](MIDDLE_CORE_ALL_MATERIAL_ZONES_HARDY_HEAT_LEDGER.md), ovdje primijenjen na vrtložnost. Druga slijedi iz $\|\omega\|_6\le C\sqrt A$ i $L^{3/2}$ omeđenosti $\Pi$.

Neka $U(t,s)$ bude **skalarni** propagator $\partial_t+u(t)\cdot\nabla-\nu\Delta$ primijenjen na svaku komponentu, s punim stvarnim driftom $u$. Neka $H_\tau=e^{\nu\tau\Delta}$. Za $s<t$ definiramo
$$
 b_{t,s}=U(t,s)^* b_t,\qquad K(t,s)=b_{t,s}-H_{t-s} b_t,\qquad
 g(s)=\|\nabla p(s)\|_{3/2},\qquad p=\mathcal R_i\mathcal R_k(u_i u_k).
$$
Brzina zadovoljava $u(t)=U(t,r)u(r)-\int_r^t U(t,s)\nabla p(s)\,ds$ za **svaki** $r\in[a,t]$. Budući da je $H_{t-s}b_t$ solenoidalan, točno vrijedi
$$
 h(t)=\langle b_t,U(t,r)u(r)\rangle
       -\int_r^t\langle\nabla p(s),K(t,s)\rangle\,ds .        \tag{4}
$$
Izostavljeni čisti toplinski član ima rad nula u svakom času nakon zbrajanja prostora. Za pojedini marker $\chi$ rad $-\langle\chi\nabla p,H b_t\rangle$ općenito je $\int p\,H b_t\cdot\nabla\chi$, s plusom. Za stvarni lokalni tlak taj se član mora vratiti. Ovdje dijelimo već kompenzirani **globalni** izraz po zonama.

Točan unutarnji mehanizam slijedi iz obratnog Duhamelova zakona
$$
 K(t,s)=\int_s^t H_{v-s}\operatorname{div}(b_{t,v}\otimes u(v))\,dv,\qquad
 \operatorname{div}(b\otimes u)_i=\partial_k(b_i u_k).       \tag{5}
$$
Stoga je negativna kontrakcija u (4) integral $\int_s^t\int (b_{t,v})_i u_k(v)\partial_{ki}H_{v-s}p(s)\,dx\,dv$. Redoslijed je stvarni tlak u $s$, prijenos u $v$, presjek u $t$. Ne zamjenjujemo nijedan od njih neovisnim maksimumom u identitetu. Ekvivalentno, $d(s)=\operatorname{div} b_{t,s}$ zadovoljava
$$
 -\partial_s d=(u\cdot\nabla+\nu\Delta)d+
                 \partial_i u_k\,\partial_k(b_{t,s})_i,\qquad d(t)=0 .
$$
Zato radi samo dio za koji drift stvori divergenciju adjungiranog testa. Homogena translacija u prostoru sama je ne stvara. U (5) nema derivacije pokretnog indikatora. Svaka ranija epizoda, uključujući onu izvan $\mathcal F$, ulazi u $U$ i tlak.

## 3. Jedan impuls kroz sve buduće zone i vremena

Prvo vrijedi $g\le C Z$ iz $\nabla p=-(I-\Pi)((u\cdot\nabla)u)$, Höldera i Soboljeva. Skalarni propagator i adjungirani propagator su kontrakcije u $L^p$ za $1\le p\le\infty$, do fiksnog vektorskog faktora. Test s potencijama koristi $\operatorname{div}u=0$. Nashova nejednakost i $L^2$ disipacija skalarnog testa daju $1\to2$ ogradu $C(\nu\tau)^{-3/4}$, dualnost i dijeljenje vremena $1\to\infty$ ogradu $C(\nu\tau)^{-3/2}$. Interpolacija daje sve $p\to q$, $p\le q$. Konstante su neovisne o veličini drifta. Ovo je ocjena linearnog propagatora, ne nova disipacija NS brzine.

Iz (3) tako slijedi $\|K(t,s)\|_3\le C/(\nu(t-s))$. Za kratke dobi važna je **razlika** u (5). Ako je $t\in\mathcal F\cap I_j$, vrijedi $A(t)\le C Z(t)^3/\nu^4$ iz $P>\nu A$ i $P\le C Z^{3/4} A^{3/4}$. Korištenjem $\|u(v)\|_6\le C\sqrt{R_j}$ za svaki $v\le t$ i $\|b_{t,v}\|_3\le C(\nu(t-v))^{-1/2}\|b_t\|_{3/2}$ dobivamo
$$
 \begin{aligned}
 \|K(t,s)\|_3
 &\le C \sqrt{R_j}\|b_t\|_{3/2}
 \int_s^t[\nu(v-s)]^{-3/4}[\nu(t-v)]^{-1/2}\,dv\\
 &\le C\sqrt{R_j}\sqrt{A(t)/Z(t)}\ \nu^{-5/4}(t-s)^{-1/4}.
 \end{aligned}                                                    \tag{6}
$$
Prvi eksponent je gradijent topline iz $L^2$ u $L^3$. Integral daje faktor $\mathrm B(1/4,1/2)$. Bez uklanjanja čistog gradijenta procjena istog tipa s $(t-s)^{-1/2}$ ne bi bila kvadratno integrabilna kod nule.

**Važna promjena indeksa.** Za izvorni čas $s\in I_i$ uvedimo $H_i^*=\nu^3/R_i^2$ s jedinicom vremena. Postoji apsolutna konstanta $C$ takva da za **sva** buduća vremena fronte, bez obzira na broj prijelaza, vrijedi
$$
 \|K(t,s)\|_3\le C k_i(t-s),\qquad
 k_i(\tau)=\frac{1_{\tau>0}}{\nu H_i^*}
 \min\{(\tau/H_i^*)^{-1/4},(\tau/H_i^*)^{-1}\}.                \tag{7}
$$
Za $j=i,i+1$ to je (6) i duga ocjena uz $R_j\le2R_i$. Za $j\ge i+2$ prošao je barem čitav $I_{i+1}$. Iz $Y\le C Z^3/\nu^3$ integracijom $d(-Z^{-2})$ slijedi $|I_{i+1}|\ge c H_i^*$. Dakle na tom području duga ocjena već daje (7) uz fiksni faktor. Negativni $Y$ nisu izbrisani pri izvođenju donje ograde trajanja.

Za dva izvora $s\in I_i$, $r\in I_l$, različitih ili jednakih vremena, vrijedi
$$
 \int_{\mathbb R}k_i(t-s) k_l(t-r)\,dt
 \le \frac{C\,2^{-|i-l|/2}}{\nu^2\sqrt{H_i^* H_l^*}}.          \tag{8}
$$
Za nenegativne padajuće jezgre na polupravcu pomicanje početaka može samo smanjiti preklop u odnosu na poravnate početke. Uz $h\le H$ dva trajanja, nakon množenja s $\nu^2\sqrt{h H}$ tri integrala po $(0,h),(h,H),(H,\infty)$ redom su
$2(h/H)^{1/4}$, $4[(h/H)^{1/4}-(h/H)^{1/2}]$ i $(h/H)^{1/2}$.
Omjer $h/H=4^{-|i-l|}$. To je kontrola svih križnih članova, bez pretpostavke ortogonalnosti različitih zona.

**Zajednička ocjena.** Neka $f_i(s,x)$ bude bilo koji dio $\nabla p$ iz $I_i$ i $\mathcal A_n=\bigcup_{j<n}\Theta_j$. Pišimo
$$
 J_i(t)=-\int_{I_i\cap[a,t]}\langle f_i(s),K(t,s)\rangle\,ds,\qquad
 c_i=\frac{R_i}{\nu^3}\int_{I_i}\|f_i(s)\|_{3/2}\,ds .
$$
Iz (7)–(8), Tonellija na majoranti i Youngove nejednakosti za nizove slijedi
$$
 \boxed{\quad
 \frac1\nu\int_{\mathcal A_n}\left(\sum_{i<n}|J_i(t)|\right)^2dt
 \le C\sum_{i,l<n}2^{-|i-l|/2}c_ic_l
 \le C'\sum_{i<n} c_i^2 .\quad}                               \tag{9}
$$
Ista ocjena vrijedi i za dodatne vremenske prozore koji samo ograničavaju integraciju po $s$ za dani $t$. Za raspodjelu $\sum_\alpha\chi_\alpha(s,x)=1$, $\chi_\alpha\ge0$, čak i uz apsolutne vrijednosti pojedinih kompenziranih kanala najprije koristimo $\sum_\alpha|\int\chi_\alpha f_i\cdot K|\le\int |f_i|\,|K|$. Dalje ide samo jedna norma cijelog $f_i$. Identično se može raspodijeliti primatelj ako se particija umetne u taj isti prostorni integral. Za druge definicije fizičkih prijenosa ne slijedi takva apsolutna ograda bez dokazivanja njihovih sučelja. Fiksni prostorni izvor koji se stalno obnavlja u novim vremenima pripada novim $I_i$. Promjena imena zone mu ne dodaje novu energiju.

## 4. Koliko se stvarno mora obnoviti?

Na $\Theta_j$ definirajmo $\ell(t)=Y/(R_j h)$, drugdje nula. Tada iz (2)
$$
 \int_{\Theta_j}\ell^2\,dt\le y_j/\nu\le1/\nu .
$$
Ovo je normiranje **egzaktnog** potpisanog rada, a u nastavku dajemo i gornji test koji u svojoj integracijskoj funkciji ne koristi $Y$. Označimo s $h_a(t)=\langle b_t,U(t,a)u(a)\rangle$ preživjeli početni podatak. U (4) uzmimo $r=a$, $f_i=\nabla p$ na $I_i$. Iz (1), (3), (9) i Cauchyja slijedi
$$
 n-C\sum_{j<n}m_j
 \le \sum_{j<n}y_j
 =\int_{\mathcal A_n}\ell(t)\Big(h_a(t)+\sum_{i<n}J_i(t)\Big)\,dt
 \le \sqrt n\left(C\|u(a)\|_\infty\sqrt{\frac{t_n-a}{\nu}}+
 C'\sqrt{\sum_{i<n}c_i^2}\right).                            \tag{10}
$$
Na beskonačnom nizu s konačnim graničnim vremenom nužno je
$$
 \liminf_{n\to\infty}\frac1n\sum_{i<n}
 \left(\frac{R_i}{\nu^3}\int_{I_i}\|\nabla p(s)\|_{3/2}\,ds\right)^2>0.      \tag{11}
$$
Štoviše, fiksni konačni skup izvornih intervala ima doprinos $o(\sqrt n)$ u (10) jer pripadna funkcija pripada $L^2$ na svim budućim frontama. To se vidi razdvajanjem konačnog početka i proizvoljno malog $L^2$ repa. Isto vrijedi za $h_a$. Prijenos kroz druge zone i povratak u izvornu zonu obuhvaćeni su istim $U$. Tvrdnja nije da jedna materijalna oznaka više nikad ne stvara tlak.

**Jedna neovisna, jača provjera linearnog troška.** Neka $M(t)=\max_{a\le s\le t}\|u(s)\|_\infty$. Na udvostručenju brzine od $V$ do $2V$ s prvim vremenima $s_V,s_{2V}$, za sve dovoljno velike $V$ postoji kugla radijusa $c\nu/V$ na kojoj je u završnom času projekcija brzine na smjer maksimuma barem $3V/2$.

Za potpunost, na $[s_{2V}-\delta\nu/V^2,s_{2V}]$ brzina je najviše $2V$. Interval je za velika $V$ unutar povijesti. Iz mild formule, $\|\nabla H_r\Pi\|_{L^\infty\to L^\infty}\le C/\sqrt{\nu r}$ za derivaciju toplinskog Lerayeva operatora (integrabilna Oseenova jezgra, također iz $\nabla^3\int_{\nu r}^\infty e^{w\Delta}\,dw$), dobiva se za $N=\sup_{0<r\le\delta\nu/V^2}\sqrt{\nu r}\|\nabla u(s_{2V}-\delta\nu/V^2+r)\|_\infty$
$$
 N\le C V+C\sqrt\delta\,N .
$$
U konvoluciji ostavili smo $u\cdot\nabla u$ i koristili $\int_0^r[(r-v)v]^{-1/2}dv=\pi$. Odabirom $\delta$ dobivamo $\|\nabla u(s_{2V})\|_\infty\le C V^2/\nu$, što daje kuglu. Soboljev tada daje $2V\le C Z(s_{2V})/\nu$. Primijenjeno na bilo koji dovoljno visoki dostignuti maksimum to daje $M(s)\le C R(s)/\nu$ na kasnom repu.

Na spomenutoj kugli uzmimo nenegativnu gustoću $\psi$ jednolike mase jedan, a $e$ smjer vršne brzine. Iz punog propagatora bez uklanjanja topline, na svakom **disjunktnom** intervalu brzine nužno je
$$
 -\int_{s_V}^{s_{2V}}\!\!\langle\nabla p(s),e\,U(s_{2V},s)^*\psi\rangle\,ds
 \ge V/2,\qquad
 \int_{s_V}^{s_{2V}}g(s)\,ds\ge c\nu^2/V.                    \tag{12}
$$
Stara brzina daje najviše $V$ po principu maksimuma, a $\|U^*\psi\|_3\le\|\psi\|_3\le C(V/\nu)^2$. Smjer i mjesto kugle mogu se promijeniti pri svakom dosegu. Promjena predznaka tlaka unutar intervala ostaje u prvom integralu. Ovo nije solenoidalni test iz (4).

S druge strane $P\le\|u\|_\infty\sqrt{2ZA}$, dakle na $I_{n-1}$ vrijedi $R_{n-1}\le M(t_n)^2 m_{n-1}/(2\nu)$. Iz konačne energije do $t_n$ moralo je biti barem $n/2-C_{\rm data}$ udvostručenja brzine. Kako je $M\ge V$ tijekom svakog pripadnog intervala, (12) daje nužnost
$$
 \boxed{\quad c n-C_{\rm data}\ \le\
 \frac1{\nu^2}\int_a^{t_n}M(s)\|\nabla p(s)\|_{3/2}\,ds
 \ \le C_{\rm data}+ C\sum_{i<n} c_i .\quad}                \tag{13}
$$
Rani dio do fiksnog visokog maksimuma kontrolira se s $\int g\le C\int Z$. (13) ograničava i prvi moment, pa preko Cauchyja daje (11). Razlog za zasebni (9) jest da kontrolira izabrane dijelove sile, vremenske udaljenosti, geometriju i ponovno korištenje u stvarnom radu, što (13) samo po sebi ne radi. Dvije procjene nisu dvije stavke za zbrajanje.

**Mjesto neuspjeha grube ograde.** Iz $g\le C Z$ slijedi $c_i\le C R_i m_i/\nu^3$. Sama $\sum m_i<\infty$ ne daje $\sum_{i<n}c_i=o(n)$. Već minimalno trajanje rasta daje $m_i\ge c\nu^3/R_i$ integracijom $d(-1/Z)$. U (13) ista prepreka je korelacija velikih brzina i stvarnih impulsa tlaka. Disjunktnost uklanja dvostruko računanje, ali ne smanjuje tu korelaciju po automatizmu.

## 5. Uži potpisani ostatak iz §8.3

Sljedeća redukcija zadržava točan koeficijent jedan. Na $\Theta_j$ neka su, uz fiksno vrijeme $d_0>0$ i brzinu $V_0>0$,
$$
 q_j=(1+j)^{-2},\qquad
 d_j=d_0\,2^{-2j/3}(1+j),\qquad
 V_j^*=V_0\,2^{j/2}(1+j)^{-1}.
$$
Za dovoljno veliki $j$ vrijedi $q_j H_j^*<d_j<t-a$. Za rani dio uvijek režemo na $a$ i možemo zadržati čitav integral u (4). Izdvojimo
$$
 \mathcal L_j(t)=\{s\ge a:q_jH_j^*\le t-s\le d_j\},\qquad
 L_j=\log(d_j/(q_j H_j^*)),
$$
$$
 \mathcal P_j(t)=-\int_{\mathcal L_j(t)}\int_{
 |\nabla p(s,z)|> V_j^*/[(1+L_j)(t-s)]}
 \nabla p(s,z)\cdot K(t,s,z)\,dz\,ds .                     \tag{14}
$$
To je selekcija unutar već kompenzirane kontrakcije. Ne projiciramo maskirani gradijent kao da je gradijent. U (14) ne odbacujemo negativne dijelove zadržanog rada. Tvrdimo da
$$
 h(t)=\mathcal P_j(t)+r_j(t)+e_j(t),\qquad
 |r_j|\le C q_j^{3/4}h(t),\qquad
 |e_j|\le C\left[\sqrt{E(a)}(\nu d_j)^{-3/4}+V_j^*\right]. \tag{15}
$$

* Za staro stanje izravno koristimo (4) s $r=t-d_j$, Nash $2\to\infty$ i (3). To uključuje i sve ranije utjecaje tlaka.
* Za najnovije dobi $\tau<q_jH_j^*$ koristimo (6) prije zamjene $A(t)$ rekordnom ogradom, uz $g(s)\le C R_j$. Dobivamo $C R_j^{3/2}\sqrt{A/Z}\,\nu^{-5/4}(q_j\nu^3/R_j^2)^{3/4}\le C q_j^{3/4}x(t)$. Na fronti $x<h$.
* U srednjem rasponu komplement praga u (14) doprinosi najviše $C V_j^*$ jer je $\|K(t,s)\|_1\le C$ i $\int_{\mathcal L_j(t)}ds/(t-s)=L_j$.

Dakle
$$
 \sum_j\int_{\Theta_j}|\ell r_j|\,dt\le C\sum_j q_j^{3/4}<\infty,
$$
$$
 \sum_j\int_{\Theta_j}|\ell e_j|\,dt
 \le C_{\rm data}\sum_j\sqrt{m_j}\big[(1+j)^{-3/4}+(1+j)^{-1}\big]<\infty .
$$
Koristili smo $|\Theta_j|\le m_j/R_j$, pa jedan Cauchy i (1). Za konačno mnogo ranih $j$ možemo uzeti punu (4) s početnom pohranom. Slijedi
$$
 \boxed{\quad\sum_j\left|D_j^{\rm rec}-
             \int_{\Theta_j}\ell(t)\mathcal P_j(t)\,dt\right|<\infty.\quad}  \tag{16}
$$
U (16) oznaka $\ell$ sadrži $Y$. Stoga je ovo potpisani prijenos i točno ograničenje odbačenih doprinosa, a ne neovisno zatvaranje. Za bilo koji fiksni završeni odsječak izvora (14) se uopće više ne vraća na njega kad je $t_j$ dovoljno blizu $T_*$.

### Test bez faktora Y u integrandu

Iz (2), (15) i $h>0$ na $\Theta_j$ dobivamo za dovoljno velike $j$,
$$
 \sqrt{y_j}\le
 \frac{\displaystyle
 \left(\int_{\Theta_j}\frac{Z}{2\nu R_j}(\mathcal P_j)_+^2\,dt\right)^{1/2}
       +C_{\rm data}\sqrt{m_j}\big[(1+j)^{-3/4}+(1+j)^{-1}\big]}
 {1-Cq_j^{3/4}} .                                               \tag{17}
$$
Pozitivni dio pojavljuje se samo u gornjoj ogradi. Nazovimo integral u brojniku bez korijena $B_j^p$. Iz (1), $\sqrt{y_j}\ge y_j$ i sumabilnosti grešaka slijedi
$$
 \sum_j(1-\sqrt{B_j^p})_+<\infty
 \quad\text{na svakom beskonačnom nizu rekorda}.                \tag{18}
$$
**Neovisna dovoljna lema** bila bi divergencija lijeve strane iz kontrole stvarnog tlaka i adjungiranog drifta. Posebno je dovoljna beskonačna pojava $B_j^p\le1-\delta$ uz fiksni $\delta>0$. Za test bez vremenske selekcije može se u gornjoj ogradi proširiti područje integracije $B_j^p$ na cijeli $I_j$ uz istu točkastu definiciju (14) i $b_t$ gdje je definiran. To je jači zahtjev.

### Što se još može ukloniti prije tog testa

Izvor iz $I_i$ može u (14) sudjelovati samo gdje
$$
 |\nabla p(s,z)|>\inf_{\substack{j\ge i\\j\ {\rm dovoljno\ velik}}}
 \frac{V_j^*}{(1+L_j)d_j} \ \gtrsim_{\rm data}\ \frac{2^{7i/6}}{(1+i)^3}
$$
za kasne $i$. Označimo dobiveni slabiji rez u prostoru izvora s $G_i$. Uvrstimo $f_i=1_{G_i}\nabla p$ u (9), s dodatnim ograničenjima iz (14). Dokaz (9) vrijedi i za ta prostorna ograničenja ovisna o $t$ jer se apsolutna vrijednost uzima prije prostornog Höldera. Tada je $\sum_{j<n}B_j^p\le C_{\rm data}+C\sum_{i<n} c_i(G_i)^2$. Prema (18) na neograničenim rekordima nužno je
$$
 \liminf_{n\to\infty}\frac{1}{n}\sum_{i<n}
 \left[\frac{R_i}{\nu^3}\int_{I_i}\|1_{G_i}\nabla p\|_{3/2}\,ds\right]^2>0.   \tag{19}
$$
Prestane li rast te srednje cijene u smislu nultog limesa inferiora, slijedi nastavak, makar se izvan odabranih izvora tlak neograničeno često vraćao. Sâm veliki gradijent tlaka ne jamči pozitivan predznak u (14). Uporaba iste vremenske cijene za svaki par zona zasebno uništila bi (19).

### 5.1. Tlak i trajanje faze na istom dijelu fronte

Na mainu 8be171ec dodana je [analiza potpunih trijada](MIDDLE_CORE_RESONANCE_TRIAD_PHASE_AND_REGENERATION.md). Dvije dobre integralne ocjene na cijelom intervalu mogu prikriti to da su se njihovi veliki doprinosi dogodili u različitim vremenima. To se može provjeriti bez diferenciranja vremenskih oznaka.

Za mjerljiv $D\subset\Theta_j$ definirajmo $\tau_D$ kao omjer $\iint|\int_D T\,dt|$ i $\int_D\iint|T|$ za cijeli simetrizirani visoki ciklus $T$ iz tog rada, uz vrijednost nula za nulti nazivnik. Na fiksnom rezu $v$ pišimo $G=\|\nabla v\|_2^2$, $A_v=\|\Delta v\|_2^2$. Neka su $\beta$ i $a_0$ normalizirani ortogonalni ostaci $Lv$ prema $\{v,\operatorname{curl}v\}$ i $\operatorname{curl}v$ prema $v$ iz [visokog Grama](MIDDLE_CORE_HIGH_SELF_RECORD_HELICAL_GRAM_GATE.md). Za $B_j^p(D)$ uzimamo integral iz (17) ograničen na $D$. Stavimo
$$
 C_j^{\rm phase}(D)=
 \frac{27 C_A^4\tau_D^4}{256\nu^3R_j}\int_D(\beta a_0)^4G^3\,dt .
$$
Ovo je test vremenske koherencije bez pretpostavke pozitivnog zajedničkog predznaka. Doista $\int_D P(v)\le\tau_D\int_D\iint|T|$, gdje je $\iint|T|\le C_A\beta a_0 G^{3/4} A_v^{3/4}$ po obje neutralnosti potpunog ciklusa, Fourierovu Youngu i Agmonu. Optimizacija jedne razlike $c A_v^{3/4}-\nu A_v$ daje $27c^4/(256\nu^3)$. Uz $|Y-Q_v|\le C R_j Z$ dobivamo $y_j(D)=\int_D Y/R_j\le C_j^{\rm phase}(D)+C m_j$.

Na komplementu $D'=\Theta_j\setminus D$ jednadžba (17) vrijedi za $\sqrt{y_j(D')}$. Ako je $B_j^p(D')\ge1$, neposredno je $y_j(D')\le B_j^p(D')$. Inače razlika kvadrata daje $y_j(D')\le B_j^p(D')+C_{\rm data}[q_j^{3/4}+\sqrt{m_j}((1+j)^{-3/4}+(1+j)^{-1})]$ jer su oba korijena najviše jedan. Pogreška je sumabilna neovisno o izboru podskupa. Stoga je nužno
$$
 \boxed{\quad\sum_j\left(1-
 \inf_{D\subset\Theta_j}\left[C_j^{\rm phase}(D)+B_j^p(\Theta_j\setminus D)\right]
 \right)_+<\infty .\quad}                                    \tag{19a}
$$
Infimum je po mjerljivim dijelovima. Nikakva kompaktnost optimalnih podskupova nije potrebna. Može se testirati i samo određena familija vremenskih podskupova. Uzimanjem praznog ili punog dijela dobivaju se pojedinačni testovi. Razdvajanje je ovdje samo po **primateljskim** vremenima. Cijela izvorna povijest u (14) ostaje, a u vremenskom integralu trijade smiju se vraćati proizvoljno često. Nema ponovnog trošenja disipacije. Dokaz divergencije lijeve strane (19a) iz pune evolucije faze i tlaka ostaje otvoren.

## 6. Kontratest na stvarnim R³ putanjama kroz proizvoljno mnogo konačnih udvostručenja

**Propozicija.** Fiksirajmo $\nu>0$, $E_*>0$, $K_0>0$ i parametre osnovnih testova u §8.3, uključujući fiksni lokalni Gram test po želji. Za bilo koji konačan $N\ge1$ i $0<\varepsilon<1$ postoje glatki brzo opadajući solenoidalni početni podaci na $\mathbb R^3$ energije točno $E_*$ i stvarno glatko neforsirano 3DNS rješenje barem do $t_N$ s
$$
 \sum_{j<N}|1-D_j^{\rm rec}|<\varepsilon,\qquad
 \sum_{j<N}\left|1-\frac1{R_j}\int_{I_j}Q_v\,dt\right|<\varepsilon,
 \qquad
 \frac{\|P_{\le K_0}u(0)\|_2^2}{2E_*}>1-\varepsilon .       \tag{20}
$$
Čak se može postići
$$
 \frac1\nu\int_0^{t_N}\left\|u(t)-U(t,0)u(0)\right\|_\infty^2dt<\varepsilon. \tag{21}
$$
To je mali **novi** impuls u pasivnom prikazu brzine. Sama konvekcija i deformacija u tim putanjama ostaju velike. Tako se može održati konačna serija s već postojećim smicanjem koje neprestano stvara nove gradijente. Nije riječ o točno invarijantnom periodičkom donoru u konačnoj energiji na R³. Ovdje se podaci mijenjaju s $N$ i $\varepsilon$, a posebno se ne fiksira početni $Z_0$.

### 6.1. Polazni profil i prijelaz na pozitivnu viskoznost

Koristimo brze periodičke koordinate $x,y,z$ samo za konstrukciju profila i sporu koordinatu $X\in\mathbb R^3$. Neka je $a=a(X)$ nenulta glatka kompaktno podržana amplituda. Za svaki fiksni $X$ uzmimo
$$
 V^0(t,x,y;X)=(a\sin y,\ 0,\ a\sin(x-a t\sin y)).
$$
Pritisak je konstantan, $V^0$ je točno Eulerovo smicanje s pasivnom trećom komponentom. Periodički prosjek po brzim koordinatama je
$$
 \left\langle|\nabla_{\rm fast} V^0|^2\right\rangle
 = a^2+\tfrac14 a^4 t^2 .
$$
Odaberimo konačno $T$ tako da integral ovog prosjeka u $X$ na kraju strogo nadmaši $2^N$ početnih integrala s pozitivnom marginom. Za malu pozitivnu viskoznost $\delta$ zamijenimo prvi član s $b=a e^{-\delta t}\sin y$, a treći s točnim rješenjem
$$
 w_t+b\partial_x w=\delta\Delta_{\rm fast}w,\qquad w(0)=a\sin x .
$$
$V^\delta=(b,0,w)$ zadovoljava pune periodičke NS s konstantnim tlakom. Konvergencija na $[0,T]$ pri $\delta\downarrow0$ u svakom fiksnom glatkom redu slijedi iz jednadžbe za razliku s izvorom $\delta\Delta w^0+(a\sin y-b)\partial_x w^0$ i diferenciranih energetskih procjena. Koeficijenti i njihove potrebne derivacije su jednoliko ograničeni na fiksnom $[0,T]$. Parametarske derivacije po $X$ dobivaju se indukcijom s istim glavnim operatorom. Odaberemo jednu $\delta>0$ koja čuva strogu marginu. Nakon toga ne koristimo uniformnost pri $\delta\downarrow0$.

### 6.2. Konačna energija i stabilnost stvarne jednadžbe

Rješenje $w$ ima nultu sredinu u $x$ jer mu $x$-ovisnost ostaje u modovima $\pm1$. Zato je
$$
 C=(0,\partial_x^{-1}w,-a e^{-\delta t}\cos y),\qquad
 \operatorname{curl}_{\rm fast}C=V^\delta .
$$
Za $L\to\infty$ uzmimo ukupni curl $v_L(t,\mathbf x)=\operatorname{curl}_{\mathbf x} C(t,\mathbf x,\mathbf x/L)$, uključujući sve spore derivacije. To je solenoidalno glatko kompaktno podržano polje u prostoru. Rezidual prije Lerayeve projekcije
$$
 r_L=\partial_t v_L+(v_L\cdot\nabla)v_L-\delta\Delta v_L
$$
ima u svakom članu barem jedan faktor $L^{-1}$ jer se brzi članovi točno poništavaju. Za fiksni $T,\delta$ uvedimo normu
$$
 \|f\|_{X_L}=\|(1+|k|)^2\widehat f\|_1+L^{-3/2}\|f\|_{H^2}.
$$
Vrijedi $\sup_{t\le T}\|v_L\|_{X_L}\le C$, $\sup_{t\le T}\|r_L\|_{X_L}\le C/L$. Doista, za glatki profil $\sum_m e^{im\cdot\mathbf x}f_m(\mathbf x/L)$ prvi dio norme je ograničen s $C\sum_m(1+|m|)^2\|(1+|k|)^2\widehat f_m\|_1$, a drugi analogno s $L^2$ normama Fourierovih koeficijenata. Obje sume konvergiraju po glatkoći i kompaktnoj sporoj potpori. Produkt je omeđen neovisno o $L\ge1$ iz Fourierove konvolucije i Leibnizova pravila. Projektor $\Pi$ je omeđen u toj normi, a $H_\tau^\delta\Pi\operatorname{div}$ ima normu najviše $C/\sqrt{\delta\tau}$.

Za potpunost, stvarno rješenje $u_L$ viskoznosti $\delta$ s početkom $v_L(0)$ zadovoljava za razliku $d=u_L-v_L$ na podintervalu duljine $\lambda$ mild ocjenu
$$
 \sup\|d\|_{X_L}\le \|d_{\rm in}\|_{X_L}+C\lambda/L+
 C\sqrt{\lambda/\delta}\big(2\sup\|v_L\|_{X_L}+\sup\|d\|_{X_L}\big)\sup\|d\|_{X_L}.
$$
Odaberemo $\lambda$ da je posljednji koeficijent ispod $1/2$ dok je razlika najviše jedan. Na konačno mnogo intervala standardna kontrakcija za mild jednadžbu i nastavak daju $\sup_{[0,T]}\|d\|_{X_L}\le C(T,\delta,a)/L$ za dovoljno veliki $L$. Za svaki fiksni $L$ to kontrolira $H^2$ pa je opravdan i glatki nastavak. Nije upotrijebljena globalna regularnost. Budući da je $(I-\Pi)r_L=(I-\Pi)((v_L\cdot\nabla)v_L)$, isti argument u Fourierovoj $L^1$ normi za razliku konvekcija daje $\sup_{[0,T]}\|\nabla p_{u_L}\|_\infty\le C/L$. Riječ je o punom nelokalnom tlaku stvarne putanje.

Periodičkim usrednjavanjem (ili član po član u gornjem Fourierovu razvoju)
$$
 L^{-3}\|\nabla u_L(t)\|_2^2\ \longrightarrow\
 \int\left\langle|\nabla_{\rm fast}V^\delta(t;X)|^2\right\rangle dX
$$
na oba kraja. Prema tome stvarno rješenje prelazi željeni omjer. Promjena $w_*(t,x)=M u_L(Mt,x)$ uz $M=\nu/\delta$ daje viskoznost $\nu$ i isti omjer do $T_*=T/M$. Tlak se množi s $M^2$. Iz (4) prije kontrakcije i principa maksimuma, lijeva strana (21) do $T_*$ najviše je $T_*^3\sup\|\nabla p_{w_*}\|_\infty^2/(3\nu)$, pa se $L$ može odabrati da bude strogo ispod željene tolerancije.

### 6.3. Aktivni rez, fiksna energija i kontrola ovisnosti konstanti

Neka je $b_0$ realno solenoidalno Schwartzovo polje s Fourierovom potporom u $0<|k|<K_0/2$ i energijom $E_*$. Za veliki $s$ zadajmo
$$
 u_s(0,x)=s w_*(0,sx)+c_s b_0(x).
$$
Prvi član ima energiju $E(w_*(0))/s$. Kvadratna jednadžba za ukupnu energiju ima pozitivan korijen $c_s\to1$. Zato L² energija ispod reza teži $E_*$, dok enstrofija raste kao $s Z(w_*(0))$. Za stvarnu putanju u koordinatama osnovnog rješenja početni dodatak je $c_s s^{-1} b_0(\cdot/s)$. Mali je u normi
$$
 \|f\|_{\mathcal X}=\|(1+|k|)^2\widehat f\|_1+\|\nabla f\|_{H^1}
$$
reda $O(s^{-1/2})$, premda njegova sama $L^2$ norma u tim koordinatama može biti velika. Produkt je omeđen u $\mathcal X$ Leibnizovim pravilom, a Fourierova $L^1$ komponenta kontrolira $W^{2,\infty}$. Isti mild postupak na fiksnom osnovnom intervalu sada uz $r=0$ daje blizinu $O(s^{-1/2})$ u $\mathcal X$ punom osnovnom rješenju i blizinu gradijenta tlaka u $L^\infty$. Za svaki $s$ zasebno je $L^2$ konačan i kontroliran energijom. Dakle ovaj korak nije pretpostavka stabilnosti u blizini singularnog vremena.

Povratak standardnim NS skaliranjem na $[0,T_*/s^2]$ čuva integral (21) po promjeni $t\mapsto s^2 t$ i istoj transformaciji pasivnog propagatora. Stroga margina udvostručenja ostaje, a $\sum_{j<N}m_j=O(s^{-1})$. Za svaki od fiksnih $N$ intervala na fronti vrijedi $R_j\asymp s$, $A\le C s^3$, dok $K_j=K_0 2^{2j/5}$ ne ovisi o $s$. Zato je u procjeni $|Y-Q_v|\le C R_j Z$ koeficijent ograničen neovisno o $s$ po eksplicitnoj procjeni [visokog rada, §1](MIDDLE_CORE_HIGH_SELF_RECORD_HELICAL_GRAM_GATE.md). Ostali troškovi ispuštanja vremena u §8.1 i lokalnom Gramu imaju fiksne koeficijente. U §8.2 omjer vanjskog i unutarnjeg radijusa na fronti je najviše $C(1+s)^{5/3}$, jer je $\xi_j=O(s)$, $b_j=O(s^{-1/3})$, a $\nu^2/[R_j(1+\xi_j)]\gtrsim s^{-2}$. Tako slabi donor daje najviše još faktor $C(1+\log s)$, bez uniformne pretpostavke na podatkovnu konstantu iz (1). Preostale apsolutne ograde §8.2 te pozitivni jeftini dio imaju iste fiksne konstante. Dakle zbrojevi u (20) ograničeni su s $C_N(1+\log s)/s$. Time je propozicija dokazana.

**Doseg kontratesta.** Ne postoji pozitivan univerzalni donji trošak deficita nakon unaprijed određenog broja udvostručenja samo iz $E_*,\nu,K_0$ i tih testova. Kontratest ne drži fiksnim početnu enstrofiju, vršnu brzinu ni cijelu geometriju. Ne opovrgava podatkovno ovisnu divergenciju na jednoj hipotetskoj beskonačnoj putanji. Za konačne primjere početni član u (10) se mora sačuvati. Mali novi impuls ne znači da su tlak ili konvekcija izbačeni iz PDE.


### 6.4. Izričit test s 20 udvostručenja na torusu, pola energije ispod reza

Ovo je zasebna **analitička** provjera što može isti donor. Nije primjena konstanti s $\mathbb R^3$ na torus. Prostorni integrali ovdje su srednje vrijednosti na $[0,2\pi]^3$. Uzmimo
$$
 m=256,\qquad \delta=10^{-14},\qquad \nu=\delta/m,\qquad K_0=1,\qquad T=4096.
$$
S $\tau=mt$, $X=mx$, $Y=my$ neka je
$$
 u(t)=(e^{-\delta\tau}\sin Y,0,w(\tau,X,Y)+\sqrt{2}e^{-\nu t}\sin y),\qquad
 w_\tau+e^{-\delta\tau}\sin Y\, w_X=\delta\Delta_{X,Y}w,\quad w(0)=\sin X .
$$
Jednadžba za $w$ je točna redukcija neforsirane 3DNS za taj solenoidalni podatak. Tlak je konstantan jer je divergencija konvekcije nula. Vertikalni niski mod ne prenosi brzinu konvekcijom i ne prima nelinearni rad, a oba druga člana ostaju u frekvencijama $\ge m$. Smicanje u prvoj komponenti stalno napaja nove gradijente treće komponente. Niski mod ima točno polovicu početne kinetičke energije, $Z_{\rm low}(0)=1/2$, $Z(0)=(m^2+1)/2$.

Za $w^0=\sin(X-\tau\sin Y)$ vrijedi $\|\nabla w^0(T)\|_2^2=d=1/2+T^2/4$, $\|\Delta w^0(\tau)\|_2\le1+\tau+\tau^2$. Test jednadžbe razlike u $L^2$ uz $1-e^{-\delta\tau}\le\delta\tau$ daje
$$
 \|w(T)-w^0(T)\|_2\le e=\delta(T+T^2+T^3/3).
$$
Uparivanje sa $-\Delta w^0(T)$, uz pozitivan brojnik, stoga daje
$$
 \frac{Z(T/m)}{Z(0)}\ \ge\
 \frac{m^2}{m^2+1}\frac{[d-e(1+T+T^2)]^2}{d}
 >4\,186\,550>2^{20}.
$$
Dakle svih 20 prvih dosega postoji do $t=16$. Za $0\le j<20$ vrijedi $1\le K_j=2^{2j/5}<256$. Visoki dio je točno isto smicanje sa svojom pasivnom komponentom. Nema greške vremenske kvadrature, a za **puni interval** vrijedi
$$
 S_j=\frac1{R_j}\int_{I_j}Q_v\,dt
 =1+\frac{Z_{\rm low}(t_j)-Z_{\rm low}(t_{j+1})}{R_j}>1,\qquad
 \sum_{j<20}|1-S_j|\le\frac{2\delta T}{m^2(m^2+1)}<2\cdot10^{-20}.
$$
Pozitivni dijelovi deficita $(1-S_j)_+$ su svi nula. Isto polje je globalno regularno po svojoj reduciranoj jednadžbi. Točno su provjerene racionalne ograde u [audit.py](donor_reuse/audit.py). Ovaj $S_j$ je globalni visoki samoizvor na torusu. Za odgovarajući zajednički $D_j^{\rm rec}$ na $\mathbb R^3$ služi odvojeni argument (20), bez prijenosa periodičkog zaključka.

## 7. Preostala prepreka

**DOKAZANO** u navedenim klasama su ocjena svih vremenskih preklopa (9), stvarni disjunktni trošak povećanja brzine (12)–(13), sumabilni prijenos (16), te nužni testovi (18)–(19a). **KONTRATEST** (20)–(21) isključuje uniformnu konačnu verziju. **UVJETNO** je isključenje singularnosti pri divergentnom manjku (18) ili nultom limesu inferiora u (19).

**OTVORENO.** Čak kad je (19) veliko, nedostaje gornja ograda za potpisanu kontrakciju punog tlačnog gradijenta s $U(t,s)^*b_t-H_{t-s}b_t$ u (14), na istim vremenima koja prolaze §8.3. U točnom obliku ostaje njezin rad uz $\ell$ iz (16). U dovoljnom testu (17) nedostaje dovoljno čest pad ispod jedinice. Operator prati proizvoljno mnogo povrataka kroz stvarnu brzinu. Sama procjena normi ne određuje ni predznak ni obnovu zajedničke orijentacije. Za ovu redukciju nije potrebna niti korištena ranija rezerva ¾D₃.
