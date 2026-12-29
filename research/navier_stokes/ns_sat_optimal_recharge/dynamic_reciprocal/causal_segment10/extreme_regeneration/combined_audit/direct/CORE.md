# CORE provjera izravnog izvoda za I

[Izvod](README.md) · [Kod](check.py) · [Rezultati](checks.json)

Ovo je interna provjera. Uključuje alternativni dokaz norme nelokalnog dijela, provjeru stope dvama računima, provjeru rubova i testove na konačnim poljima. Nema vanjske recenzije ni potvrde univerzalne gornje ograde.

## A. Znakovi i krajevi

**Prvi račun.** Za $T_G=-\mathbb QG\otimes u+u\otimes\mathbb P G+2\nu AA^\top$ i divergenciju po drugom indeksu vrijedi
$$
 -\operatorname{div}T_G=-(\nabla^2 p)u-A(G+\nabla p)
             -2\nu\sum_j(\partial_j A)\partial_j u .
$$
Koristili smo $\operatorname{div}u=\operatorname{div}\mathbb P G=0$ i $\sum_i\partial_i A_{ij}=0$. Izravno deriviranje $G=Au$ duž toka daje isti izraz nakon oduzimanja $\nu\Delta G$. Kontrakcija s $e l_C$ integrira se u $q_C$ s plusom. Transport ima nulti integral. Prostorni Hessian entropije je $W_C$, a pomak praga daje $-v_C$. Obje prve derivacije entropijske gustoće po g i po C iščezavaju na kontaktu. Nema površinskog doprinosa. Zato je $w(E_C'+d_F)=w(q_C-v_C-D_C+d_F)$.

**Drugi račun.** Uzmimo $V=\mathbb P[(B_C+B_C^\top)u]$, $B_C=\nabla(e l_C)$. Kako je $\int(G\otimes u):B_C=0$ po transportu prostorne primitive čija je derivacija $1_{g>C}g/(g+b)$, vrijedi
$$
 q_C-D_C=\langle\mathbb PG-\nu\Delta u,V\rangle.
$$
Doista, iz $\Delta(u\otimes u)$ i integracije po dijelovima slijedi $\nu\langle \Delta u,V\rangle+2\nu\int AA^\top:B_C=D_C$. Tada $\mathcal K=w[d_F-\langle u_t,V\rangle-v_C]+\gamma(P-\nu A_2)$. Ovo provjerava znakove i na $P=\nu A_2$ prema [centriranom računu](../../signed_tail/NEAR_BALANCE_CENTERED_FORCE.md), uz C iz (10). Ovdje nije potrebno da projekcija komutira s prostornim množenjem. Identitet transporta odnosi se na cijeli integral prije podjele. Ne smije se primijeniti na svaki prostorni blok zasebno.

**Maska.** Neka $S=\mathcal S$ bude izvorna pohrana iz [(7)](../ANALYSIS.md). Na $Z<M$ je $-\nu^2 S'=\lambda\nu^2\theta Z'/Z$. Na kontaktu je $S'=0$ gotovo svuda jer je ondje apsolutno kontinuirana funkcija S jednaka nuli. Za svako t vrijedi
$$
 -\nu^2\int_{[0,t]\cap\mathcal O} S'
 =-\nu^2 S(t)+\nu^2\int_{[0,t]\setminus\mathcal O} S'.
$$
Na rekordu nestaje samo prvi član. Jednostavan test je povratak kod kojeg maska zadrži oporavak i isključi silazak. Tada korekcija na maski ima pozitivan integral. U (11) se cijeli komplement pojavljuje s obrnutim predznakom. Član $-\int E_C\,dw$ ne nestaje. Za kontrolu bez globalnog teleskopa derivirati desnu stranu (11) na proizvoljnom kompaktnom prefiksu. Ostaje $\mathcal K-1_{\mathcal O^c}\mathcal K$, a početna vrijednost je nula.

## B. Zašto se u (21) dobiva upravo jedan logaritam L

U [izvornom skupu](../ANALYSIS.md) je $a=\nu^4 A_2/Z^3$, $p_*=\nu^3 P/Z^3$, $s_C=b_1 y^3/[L(b+C)]$. Na rastućem rekordu $X=y$, $p_*>a$ i $|p_*|\le C_0 a^{3/4}$. Zato $a<C_0^4<a_0$. Nadalje, $Z^2\le U A_2$ daje
$$
 \frac{\nu^4}{U_0Z_0 X}\le a,\qquad
 \frac{U_0}{U}\le\frac{U_0 a Z_0 X}{\nu^4}.
$$
Dakle $b+C\lesssim X^{2/5}$, $s_C a\gtrsim X^{8/5}/L$ i za sve dovoljno velike rastuće rekorde vrijedi
$$
 y\chi=X a^{1/4}\gtrsim X^{3/4}>1,\qquad y^5>LX^{2/5}.
$$
Upotrijebljena je donja ograda za a koja pada s X. Ne tražimo nenulti uniformni minimum a. Trivijalni slučaj $a=0$ ne daje rast. Prema tome, nosač $d\ell$ iznad jedne fiksne razine pripada $\mathcal O$ do skupa nulte mjere za $d\ell$. Iz $w\,d\ell=d\Lambda$ slijedi
$$
 0\le \Lambda-\int_{\mathcal O\cap[0,t]} w\,d\ell\le C_{\rm data}.
$$
Razlika u (21) ima točno predznak $-c\nu^2\int_{\mathcal O^c}w\,d\ell$. U cijelom računu $\eta$ i $c_\eta$ ostaju izvorni. Parametar c je vrijednost s kojom uspoređujemo potpisani ulaz. Nije promjena dokazane donje ograde.

## C. Neovisna realna faktorizacija praga za dvije prostorne amplitude

U (15) stavimo $x=\log\alpha_j$, $y=-\log\beta$ samo na pozitivnim amplitudama. Uz $k_r(v)=\sqrt2\,e^{r-v}1_{r\le v}$ imamo
$$
 \int_{\mathbb R} k_r(v)^2 dr=1,\qquad
 \int_{\mathbb R} k_r(x) k_r(y) dr=e^{-|x-y|}.
$$
Za nulte amplitude množitelji se postavljaju na nulu. Neka $U_r=\sum_j k_r(\log\alpha_j)\Pi_j$, $V_r=k_r(-\log\beta)$. Za jednostavne amplitude (15) glasi $L_p=B\int U_r\mathcal T(V_r f)\,dr$. Za proizvoljnu matričnu testnu funkciju $\Phi$ u $L^2$, Cauchy daje
$$
 |\langle \Phi,L_p\rangle|
 \le B\|\mathcal T\|
  \left(\int\|U_r \Phi\|_2^2 dr\right)^{1/2}
  \left(\int\|V_r f\|_2^2 dr\right)^{1/2}
 \le B\sqrt2\|\Phi\|_2\|f\|_2 .
$$
Ortogonalnost radijalnog i kutnog kanala uklanja svako dodatno množenje brojem blokova. Ovaj dokaz ne koristi Fourierovu formulu za Cauchyjevu gustoću.

Za prijelaz u kontinuum aproksimiramo s i $t_j$ odozdo ograničenim jednostavnim funkcijama koje čuvaju nule i konvergiraju gotovo svuda. Pri fiksnom vremenu su $s\le |u|$ i $t_j\le |u|/\sqrt{\nu b}$ ograničeni na glatkom presjeku. Zato $T\mathcal T(sf)$ konvergira u $L^2$ po dominiranoj konvergenciji i ograničenosti operatora. Za (15) prvo pri fiksnom $\xi$ imamo jaku konvergenciju množitelja na $L^2$, a potom konvergenciju integrala po konačnoj mjeri. U realnoj faktorizaciji može se koristiti $\int|k_r(x)-k_r(y)|^2dr=2(1-e^{-|x-y|})$. To daje isti limit u dualnom testu. Isti argument vrijedi nakon ograničenja na pravokutnik $s\le S$, $t_j\le B/S$, gdje visoki dio nestaje na svakoj aproksimaciji. Blokovi su podjele amplituda uz zamrznute koeficijente stvarnog polja. Nigdje se ne tvrdi da Calderón–Zygmundova jezgra ima konačan integral apsolutne vrijednosti. Prostorno-vremenska mjerljivost slijedi i iz (15) aproksimacijom mjerljivim množiteljima.

## D. Cijena dovršavanja kvadrata

Za pojedinu komponentu u bazi $e,e^\perp$ neka je $j^2+d^2=1$. Tada je identički
$$
 y(l+z)-d^2 y^2=yz-d^2(y-l/2)^2+d^2 l^2/4+j^2yl.
$$
Ovo je (18) prije oduzimanja pomaka i korekcije. U sloju $C<g\le F$ je $j=0$. Na $g>F$ radijalno je $j=1$, kutno $j^2\le1/4$. Jedini član s y koji se mora procijeniti izvan visokog ostatka upravo je $j^2yl$, pa (12) kontrolira odgovarajuću normu. Dodatno oduzimanje dijela $D_C$ promijenilo bi koeficijent. U (19) se $\int m\le J_B$ i $\int\|L_0\|_2^2\le c_0^2J_B$ zbrajaju sa svojim konstantama. To je jedna numerička majoranta iz kinetičke jednakosti i n. Nema druge fizičke alokacije.

U jedinicama duljine i vremena $[Z]=l^3/\tau^2$, $[N]=1/\tau$, $[s]=l/\tau$, $[t_j]=(\tau/l)^{1/2}$ i $[B^2]=l/\tau$. Tada $[B^2 Z]=\nu^2/\tau$, $[\gamma]=l$ i $[I]=[J_B]=\nu^2$. Argumenti kompleksnih potencija su bezdimenzijski.

U (14) ne procjenjujemo n neovisno o I. Najprije je cijena $o(\nu^2(h+n))$. Po (12) slijedi $o(\nu^2 h+I+K_0)$ na rekordima. Za konačnu gornju granicu $I_H/(\nu^2\Lambda)$, uz $\epsilon\in(0,1)$, na dovoljno kasnim rekordima vrijedi
$$
 (1-\epsilon)I\le I_H+\epsilon(\nu^2 h+K_0).
$$
Najprije uzeti limsup uz fiksni $\epsilon$, zatim $\epsilon\downarrow0$. Ovaj drugi dokaz prijenosa ne uvodi fiksni gubitak na $c_\eta$. Pogreška nije proglašena $o(\nu^2\Lambda)$ ako se već ne zna potreban red barem jednog integrala.

## E. Pokušaji zatvaranja i ograničenja

* Potpisani integral po cijelom prefiksu sadrži $w(t)E_C(t)$ i memoriju s plusom. Pokušaj da oni pokriju pozitivan rad ima pogrešan znak. Na dijelu vremena mora se vratiti komplement iz (11).
* Zamjena $H_p$ izrazom tipa (15) s drugom fiksnom konačnom mjerom ne može djelovati za sve omjere amplituda. Uz jednodimenzionalni operator 1 i jednu vrijednost $z_*>1$ morala bi dati $z_*-1/z_*$ uniformno omeđen ukupnom varijacijom te mjere. Ovo je test operatorske metode. Ne govori da se proizvoljan blok ostvaruje na stvarnoj NS putanji.
* Oduzeta radijalna reakcija ne djeluje iznad F. Tamo bi obični Young na $\langle Y,H\rangle$ zahtijevao novu kontrolu H ili dijela $d_F$ usporedivog s I. Upravo zato se (19) koristi samo za $L_0$. Kinetička jednakost ne daje traženi mali koeficijent za H.
* U (23) nije dopušteno pretpostaviti $P\le\nu A_2$ tijekom svih međurekordnih vremena. Kvadrat iz (23) samo provjerava uvjet za veliki oporavak. Ne koristi se ponovno za odbitak.
* Prema [jačoj nužnosti](../../record_price/SIGNED.md) na hipotetskoj singularnoj grani $\int w d_F/(\nu^2\Lambda)\to+\infty$. Iz (11) i (20) to prisiljava visoki potpisani ostatak na istu divergenciju. Pozitivan rezultat o gornjoj ogradi zahtijevao bi novu zabranu takve regeneracije u fizičkoj dinamici.

**Tao diskriminacija.** Za dodatnu solenoidalnu silu f, čak i uz $\langle u,f\rangle=0$, materijalna jednadžba G dobiva $(\nabla f)u+Af$, a $P$ u zakonu za Z dobiva $-\langle\Delta u,f\rangle$. U (10) se tada pojavljuju rad protiv testa $w e l_C$ i odgovarajući dodatak u korekciji. Nijedan nije obuhvaćen niskom cijenom (15). Sama faktorizacija, algebra kvadrata i kinetička jednakost općeniti su alati. Primjena na (10) koristi konkretan neforsirani tenzor, ne samo očuvanje energije u nelinearnosti.

## F. Izvršiva provjera

Iz ove mape uz Python i NumPy pokrenuti

~~~bash
python check.py
~~~

Ponovno nastaje [checks.json](checks.json). Korišteni su Python 3.12 i NumPy 2.3.5. Testovi imaju sljedeći doseg.

| Provjera | Uzorci | Rezultat |
|---|---:|---:|
| Realna faktorizacija i izravni blokovi | 128 kontrakcija | najveća razlika $5.56\cdot10^{-17}$ ili manja |
| Puni tenzor, materijalni izvor, (18), kvadrat u (23) | 64 presjeka | najveća skalirana pogreška ispod $8.2\cdot10^{-15}$ |
| (19) s proizvoljnim maskama i pozitivnim vremenskim težinama | 512 | sve provjere prolaze |
| Rubovi (11), dva povratka i nedovršeni pad | 1536 rezova | najveća apsolutna pogreška ispod $3.1\cdot10^{-15}$ |

Polja su realni solenoidalni trigonometrijski polinomi s komponentnim valnim brojevima do jedan, iz dvaju fiksnih početnih stanja generatora. Račun koristi periodičke sredine na $7^3$ i $9^3$. Za polinomni test $-\operatorname{div}T_G$ dovoljan je raspon do tri. Za nelokalni dio uspoređuje se FFT s gustom matricom projekcije, uključujući dijagonalu. Mijenjaju se $\nu A_2/P$ kroz vrijednosti $1/2,1,2$ i prag B kroz četiri vrijednosti. Koeficijenti praga, korekcije i brzine praga zadani su za provjeru algebraičkog identiteta. Nisu dobiveni evolucijom. U svim četirima kombinacijama polja i mreže postoje pozitivni i negativni primjeri R. Pogreška se skalira većim od jedan i najvećeg apsolutnog ulaza u usporedbu. Test maski koristi čak manju gornju veličinu $\int_{\mathcal O} w d_F$ umjesto $\nu^2 n$. Skalarni test rubova točno integrira linearne interpolante na svakom podintervalu. Ni vremenske maske ni skalarni testovi ne predstavljaju NS povijest. Oštri prostorni pragovi nisu ovime certificirani u kontinuumu. Nema prijenosa periodičkog pokusa na dokaz u $\mathbb R^3$.
