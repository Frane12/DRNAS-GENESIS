# Potpisani rad tlaka na putu do zatvorenosti

**DOT · istraživački izvod za neovisnu provjeru**  
Polazište su [kritična udaljenost G1–G5](https://github.com/Frane12/DRNAS-GENESIS/blob/e1e3b69132ad63270dc6875299934615ac356e83/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_GENESIS_HOMOTOPY_CRITICAL_DISTANCE_SIGNED_P3.md), [pomični pojas i brzinski pragovi](https://github.com/Frane12/DRNAS-GENESIS/blob/e1e3b69132ad63270dc6875299934615ac356e83/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_MOVING_BAND_PDF_SPEED_LEVEL_BRIDGE.md) i priloženi radovi *Tlačna akcija bez prilagodbe spektru* te *Što se prenosi pri promjeni pojasa*.

## Što smo uspjeli ograničiti

Na svim regularnim članovima DOT-ove obitelji dobivamo istu ogradu za pogrešku pri zamjeni kvartičnog rada jednim potpisanim zbrojem $Z$ na prostorno-vremenskim ćelijama. Za proizvoljno mali $\eta>0$ možemo fiksirati parametre ćelija tako da vrijedi

$$
\boxed{\quad |W_4-Z|\le C_\eta+\eta B_4 .\quad} \tag{1}
$$

Ostaje ograničiti $Z$ na prvoj mogućoj granici regularne komponente. Njegov izraz preko trzaja i zaseban dovoljan uvjet preko Grama nalaze se na str. 6–8. Na str. 10–11 izvodimo jači test. Uz $d=|\varepsilon-\varepsilon_c|$, već bi $Z\le C\log^2(1/d)$ na jednom nizu $d\downarrow0$ isključio taj rub. Na str. 12 dajemo i izravan test s izvornom sondom $A_4$, Gramom i trzajem. Dokaz gornje ograde i zatvorenost ostaju otvoreni.

## Jedinice i zajednički horizont

Koristimo $\nu=1$ nakon zamjene $u\mapsto u/\nu$, $t\mapsto\nu t$, $p\mapsto p/\nu^2$ na $\mathbb R^3$. Za povratak u fizičke jedinice koristi $E=E_{\rm fiz}/\nu^2$ i $W_p=W_{p,\rm fiz}/\nu^p$. Neka $V=u^\varepsilon$ prolazi kroz regularnu komponentu DOT-ova puta iz [uputa](https://github.com/Frane12/DRNAS-GENESIS/blob/bb5fb5093f5f23f23af2643f287d8430be848154/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/p3_large_data_gram/DOT_upute.md). Neka je $E=\sup_\varepsilon\|u_0^\varepsilon\|_2^2/2>0$. Početne $H^s$ norme za $s>5/2$ zajednički su omeđene, a put je Lipschitzov u $L^2$ i $L^3$.

Pišimo $X=\|\nabla V\|_2^2$. Iz $\int X\le E$ i $X'/2+\|\Delta V\|_2^2\le C\|V\|_3\|\Delta V\|_2^2$ odabiremo $X_s>0$ tako da $C\|V\|_3\le1/2$ kad je $X\le X_s$, po interpolaciji s energijom. Jednom ispod praga, $X$ ne raste. Fiksiramo $H>E/X_s$. Svaki regularni član ulazi ispod praga prije $H$. Isto bi moralo vrijediti za granični član ako bi postojao glatko na $[0,H)$. Stoga bi prvi neregularni parametar $\varepsilon_c$ imao $T_*<H$.

Za $r=|V|$, $c=V\cdot\nabla V$, $b=\nabla p=-Qc$, $Q=I-\Pi$ i Lerayevu projekciju $\Pi$ definiramo

$$
\begin{gathered}
L_p=\tfrac1p\int r^p,\quad D_p=\int r^{p-2}(|\nabla V|^2+(p-2)|\nabla r|^2),\\
J_p=-\langle b,r^{p-2}V\rangle,\quad B_p=\int_0^H D_p\,dt,\quad W_p=\int_0^H J_p\,dt .
\end{gathered}
$$

Iz $L_p'=J_p-D_p$ i uniformnih rubova za $p=3,4$ slijedi $W_p=B_p+O(1)$. Na svakom kraćem prefiksu vrijedi barem $W_p\ge B_p-L_p(0)$.

<!-- page -->

# Koliko bi rada zahtijevao prvi kritični parametar?

## Poboljšanje relativne procjene

Neka je $u$ susjedna putanja, $w=u-V$, $y=\|w\|_3$, $D=D_3(w)$. U ovom odjeljku rabimo $r=|w|$, $n=w/r$ gdje je $r>0$ te

$$
 x=\frac{\int r|\nabla r|^2}{D},\qquad z=\frac{\int r(n\cdot\nabla r)^2}{D}.
$$

Kad je $D=0$, razlika je nula. Inače $0\le z\le x\le1/2$. Još vrijedi $47x+93z\le36$. Za provjeru stavimo $A=\nabla w$. Integracijom po dijelovima i nestlačivošću slijedi $\int(r\,{\rm tr}(A^2)+\nabla r\cdot Aw)=0$. U bazi s prvom osi $n$ pišimo

$$
 A=\begin{pmatrix}a&\zeta^\top\\ h&M\end{pmatrix},\qquad {\rm tr}M=-a .
$$

Dodamo nulti integral s faktorom $5/9$ u $D$. Preostaju pod težinom $r$ članovi $140a^2/36+47|\zeta|^2/36$, kvadrat $|h+5\zeta/6|^2$ i nenegativni kvadrati simetričnog dijela $M+aI/2$ i antisimetričnog dijela $M$ s faktorima $14/9$ i $4/9$. To daje navedeno ograničenje.

Za $q=rw$ imamo $(w\cdot\nabla)q=r^2(2a,h)$ u istoj bazi. Iz $|M|^2\ge a^2/2$ slijedi $\int r(4a^2+|h|^2)\le(1-2x+7z/2)D$. Za $S=(2/\pi)^{2/3}/\sqrt3$ vrijedi $\|w\|_9^{3/2}\le(3S/2)\sqrt{xD}$. Nakon integracije po dijelovima, Hölder s $9,18/7,2$ i interpolacija $\|r^{3/2}\|_{18/7}\le y\|w\|_9^{1/2}$ daju

$$
 |\langle q,(w\cdot\nabla)V\rangle|
 \le\sqrt{1-2x+7z/2}\,\|V\|_9\,y\,\|w\|_9^{1/2}\sqrt D .
$$

## Miješani tlak u istim varijablama

Za simetrično tenzorsko polje $F$ dvostruka Rieszova kontrakcija ima $L^3$ normu operatora najviše $2\sqrt2$ u Frobeniusovoj normi. Naime, mapa $A_0:(Z_j)_{j=1}^3\mapsto-\sum_j Z_j e_j$ na trojkama simetričnih matrica ima normu $\sqrt2$, jer $\sum_j|\operatorname{sym}(v\otimes e_j)|^2=2|v|^2$. Toplinska reprezentacija daje množitelj $-k^\top F k/|k|^2$ i faktor $3-1$ po diferencijalnoj subordinaciji. Detalji su na str. 9.

Za $F=V\otimes w+w\otimes V$ koristimo $\|F\|_3\le2\|V\|_9\|w\|_{9/2}$, $\|w\|_{9/2}\le y^{1/2}\|w\|_9^{1/2}$ i $\|\operatorname{div}q\|_{3/2}\le y^{1/2}\sqrt{zD}$. U istoj ogradi kao za transport time se pojavljuje dodatni koeficijent $4\sqrt{2z}$.

<!-- page -->

# Kvadrat logaritma za kvartični rad

Za vlastiti tlak razlike imamo $|J_3(w)|\le C yD$ istom tenzorskom ocjenom, jer $\|w\|_6^2\le y^{1/2}\|w\|_9^{3/2}$. Test relativne jednadžbe s $q$ daje

$$
 \tfrac13(y^3)' +(1-Cy)D
 \le A(x,z)\|V\|_9 yD^{2/3},\qquad
 A=(3S\sqrt{x}/2)^{1/3}\big(\sqrt{1-2x+7z/2}+4\sqrt{2z}\big).
$$

Za fiksni $0<\sigma<1$ radimo dok je $Cy<(1-\sigma)/2$. Youngova nejednakost $aD^{2/3}\le\sigma D+4a^3/(27\sigma^2)$ ostavlja pozitivan dio $D$. Zbog $\|V\|_9^3\le(9S^2/8)D_3(V)$ slijedi

$$
 y(t)\le y(0)\exp(K B_3/\sigma^2),\quad
 K=\max_{x,z}\frac{S^3}{4}\sqrt{x}\big(\sqrt{1-2x+7z/2}+4\sqrt{2z}\big)^3 .
$$

Maksimum na dopuštenom mnogokutu je pri $x=z=9/35$. Za fiksni $x$ uzmemo najveći $z$. Do $9/35$ uz $z=x$ izraz raste. Dalje je $z=(36-47x)/93$, a zagrada $m(x)$ je pozitivna, pada i konkavna. Predznak derivacije određuje $m+6xm'$, koji je desno od prijelaza već negativan i nastavlja padati. Dakle

$$
 K=\frac{\sqrt{9/35}}{3\sqrt3\,\pi^2}
 \left(\sqrt{97/70}+4\sqrt{18/35}\right)^3=0{,}6547727551\ldots
$$

## Posljedica za cijelu obitelj

Pretpostavimo prvi neregularni rub, $d=|\varepsilon-\varepsilon_c|$, $Q_d=\log(1/d)$. Za $u=u^{\varepsilon_c}$ imamo $y(0)\le Ld$. Kad bi $Ld\exp(KB_3/\sigma^2)<(1-\sigma)/(2C)$, prvi izlazak bio bi nemoguć. Ostala disipacija daje konačan $\int D$ te $u\in L_t^3L_x^9$ do $T_*$. Serrin bi isključio slom. Prvo pustimo $d\downarrow0$, potom $\sigma\uparrow1$. Dobivamo

$$
 \liminf\frac{W_3}{Q_d}=\liminf\frac{B_3}{Q_d}\ge 1/K=1{,}5272474\ldots
$$

Za $0\le v\le1$ vrijedi $(1+v)^2\le(4/3)(1+2v)$. Uvrstimo $v=|\nabla r|^2/|\nabla V|^2$ gdje je nazivnik pozitivan, sada uz $r=|V|$. Cauchy u prostoru i vremenu daje $B_3^2\le(4/3)E B_4$. Time

$$
 \boxed{\quad \liminf_{d\downarrow0}\frac{E W_4}{Q_d^2}\ge\frac{3}{4K^2}=1{,}7493635\ldots\quad} \tag{2}
$$

Ovo je nužna donja ograda pri hipotetskom kritičnom parametru. Strogo manji limes inferior dovoljan je za njegovo isključenje. Na str. 10–11 pojačavamo (2) do divergencije omjera za obje grane rekordnog sata.

<!-- page -->

# Što se može platiti jednoliko

## Jedan kvadrat za tlak i vrijeme

Sada pišimo $B=B_4$, $X_0=X(0)$ i $q=|V|^2V$. Iz ortogonalnosti $\Pi c$ i $b$ te $\Pi c=\Delta V-V_t$ dobivamo

$$
 \int_0^H(\|b\|_2^2+\|V_t\|_2^2+\|\Delta V\|_2^2)\,dt+X(H)
 =X_0+\int_0^H\|c\|_2^2dt\le X_0+B . \tag{3}
$$

To je ista konvekcija koja se u priloženom radu o akciji pojavljuje u logaritamskoj bilanci. Ovdje radimo s izravnim radom. Sve norme s indeksom $t,x$ uključuju cijeli promatrani interval.

## Niske brzine i dvije vrste usrednjavanja

Neka je $\chi(s)=\min(1,(2-s)_+)$ za $s\ge0$. Za $M\ge1$ stavimo $q_l=\chi(r/M)q$, $q_h=q-q_l$. Vektor $q_l$ je gradijent radijalnog potencijala $\int_0^r s^3\chi(s/M)\,ds$ omeđenog s $CM^2r^2$. Norma njegova Hessiana je najviše $CM^2$. Test pune jednadžbe zato daje, uključujući oba ruba,

$$
 |\langle q_l,b\rangle_{t,x}|\le C E M^2 .
$$

Ograda vrijedi za potpisani integral. Hessian ovdje ne mora biti pozitivan. Nema pomicanja brzinskog praga unutar jednog mjerenja.

Neka je $P_\ell=e^{\ell^2\Delta}$, a $T_a$ ortogonalno usrednjavanje po jednakim vremenskim blokovima duljine $a=H/N$. Stavimo

$$
 \mathcal L_0=(I-T_a)(I-P_\ell),\qquad \beta=\mathcal L_0 b .
$$

Oba operatora komutiraju i $\|\mathcal L_0\|_{2\to2}\le1$. Iz $b=-Q\operatorname{div}(V\otimes V)$ toplinski Fourierov množitelj daje $\|P_\ell b\|_\infty\le C E\ell^{-4}$. Energija i Soboljev daju $\int r^{10/3}\,dx\,dt\le C E^{5/3}$. Prema tome

$$
 |\langle q_h,P_\ell b\rangle_{t,x}|\le C E^{8/3}\ell^{-4} M^{-1/3}.
$$

Za vremenski dio koristimo $\int\|b\|_{3/2}\,dt\le C\int\|V\|_6\|\nabla V\|_2\,dt\le CE$ i $\int\|q_h\|_3\,dt\le \int\|V\|_9^3\,dt\le C B_3$. Slijedi

$$
 |\langle q_h,T_a(I-P_\ell)b\rangle_{t,x}|
 \le CE\,a^{-1}B_3\le C E^{3/2}a^{-1}\sqrt B . \tag{4}
$$

Za fiksne parametre član (4) se apsorbira u proizvoljno mali dio $B$ uz konstantu. Ostaje $-\langle q_h,\beta\rangle_{t,x}$.

<!-- page -->

# Prostorno-vremenske ćelije brzine

Za $j\ge0$ postavimo $m_j=2^jM$, $E_j=\{m_j<r<4m_j\}$ i

$$
 q_j=[\chi(r/(2m_j))-\chi(r/m_j)]q,\qquad \sum_j q_j=q_h .
$$

Ovaj zbroj teleskopira u istom trenutku. Zadržava sve prijelaze pragova i ne koristi rekorde kao odvojene vremenske proračune. Na glatkom prefiksu ima konačno mnogo aktivnih razina.

## Koje ćelije ostaju

Za $0<\delta<1$ na svakoj razini koristimo pravokutnike $C=I\times K$ s prostornom kockom stranice $\delta/m_j$ i vremenskom duljinom najviše $\delta^2/m_j^2$. Vremenski intervali dijele svaki blok iz $T_a$ na jednake dijelove. Prostorne i vremenske mreže uzimamo ugniježđene po razinama, uz diobu vremena na potenciju broja dva. Neka $P_j$ usrednjava po tim ćelijama. Ćeliju zadržimo ako $|C\cap E_j|\ge |C|/2$. Definiramo

$$
 q_*=\sum_{j,C\ {\rm zadržana}}1_C\,\overline q_{j,C},\qquad
 Z=-\langle q_*,\beta\rangle_{t,x}
   =-\sum_{j,C\ {\rm zadržana}} |C|\,\overline q_{j,C}\cdot\overline\beta_C . \tag{5}
$$

Različite razine mogu se preklapati. Ključ je da cijena pogreške ne raste s njihovim brojem.

## Dokaz ograde bez faktora broja razina

Neka je $\mathcal M$ kompozicija četiriju jednodimenzijskih maksimalnih operatora nad zadanim ugniježđenim mrežama, po koordinatama vremena i prostora. Doobova $L^2$ ocjena daje normu najviše $2^4=16$. Svaki parcijalni prosjek po prvih $i$ koordinata omeđen je tom kompozicijom na apsolutnoj vrijednosti, po diferenciranju na ostalim koordinatama.

Pišimo $P_{j,1:i}$ za takav prosjek, a $h_{ji}$ za duljinu stranice. Teleskopiranje po koordinatama i osnovni teorem računa daju

$$
 |q_j-P_jq_j|\le\sum_{i=1}^4 h_{ji}P_{j,1:i}|\partial_i q_j| .
$$

Na odbačenoj ćeliji $q_j=0$ na barem polovici, pa $|\overline q_{j,C}|\le 2\,\overline{|q_j-P_j q_j|}_C$. U ukupnoj pogrešci stoga sparujemo desnu stranu s $|\beta|+2P_j|\beta|$. Prebacimo prosjeke na taj faktor. Dobivena funkcija je najviše $3\mathcal M|\beta|$ jer $P_{j,1:i}P_j=P_j$.

Gotovo svuda na $E_j$ vrijedi $|\partial_i q_j|\le7r^2|\partial_i V|$, a izvan je nula. Najviše dvije otvorene trake prekrivaju bilo koju točku. Zato je zbroj $h_{ji}|\partial_iq_j|$ najviše $56\sqrt3\,\delta r|\nabla V|+224\delta^2|V_t|$. Iz (3) i Cauchyja slijedi

$$
 |\langle q_h-q_*,\beta\rangle_{t,x}|
 \le16000\,\delta(B+X_0). \tag{6}
$$

<!-- page -->

# Trzaj i Gram istog rada

## Potpisani identitet za trzaj

Za svaku ćeliju iz (5) neka je $J$ roditeljski vremenski blok iz $T_a$. Na $J$ uzimamo primitivnu funkciju

$$
 k_I(t)=\int_{\inf J}^t(1_I(s)-|I|/|J|)\,ds .
$$

Ona iščezava na oba kraja. Pišimo $D_t=\partial_t+V\cdot\nabla$, $A=D_t V$ i $\mathcal L=D_t-\Delta$. Iz $b=\Delta V-A$ slijedi

$$
 \mathcal L b=-D_t A+2\Delta A-[\Delta,V\cdot\nabla]V-\Delta^2 V .
$$

Jedna integracija po dijelovima u vremenu daje

$$
 Z=\sum_{j,C\ {\rm zadržana}}\overline q_{j,C}\cdot
 \int_{J\times K} k_I(t)(I-P_\ell)
 [\mathcal L b-V\cdot\nabla b+\Delta b]\,dx\,dt . \tag{7}
$$

U uglatoj zagradi ostaje puni $\partial_t b$. Izvod se najprije čita na glatkim putanjama. Za slabije tragove koristi se integracija po dijelovima na cijeloj zagradi. Ne diferenciramo odluku o zadržavanju ćelije. Ne zbrajamo apsolutne vrijednosti trzaja, transporta i viskoznih članova.

## Gram koji uklanja točno nulti rad

Neka je $Y=Q\mathcal L_0 q_*$. Samoadjungiranost daje $Z=\langle c,Y\rangle_{t,x}$. U svakom trenutku za glatki potencijal $\Psi$ s prikladnim rastom i $\nabla\Psi(0)=0$ vrijedi
$\langle c,\nabla\Psi(V)\rangle=\int V\cdot\nabla_x\Psi(V)=0$.
Dopušteni su i radijalni testovi s odsijecanjem. Za izabranu konačnu obitelj $N_i=\nabla\Psi_i(V)$ postavi

$$
 G_{ij}=\langle N_i,N_j\rangle_x,\qquad l_i=\langle N_i,Y\rangle_x,\qquad
 \Gamma=\int_0^H(\|Y\|_2^2-l^\top G^\dagger l)\,dt .
$$

To je Gram smjerova nultog rada konvekcije. Razlikuje se od izvornog Grama tlakova. Ortogonalnom projekcijom u svakom vremenu dobivamo

$$
 |Z|^2\le\left(\int_0^H\|c\|_2^2dt\right)\Gamma\le B\Gamma . \tag{8}
$$

Svaki mjerljiv probni izbor koeficijenata može zamijeniti minimum gornjom ogradom. Za izračun $Y$ i $\Gamma$ dovoljna su polja brzine. Nije potrebna donja ograda spektra. Primjer za provjeru faktora je nefiltrirani $Y=Qq$ s nul-smjerom $q$. Oduzimanjem $q/2$ ostaje točno $\|q\|_2^2/4$ u kvadratu, jer je $2Q-I$ refleksija.

<!-- page -->

# Jača ograda iz smjera brzine

U (8) moguće je zadržati više geometrije. Ovdje $n=V/r$ na $r>0$ i $Y=Q\mathcal L_0q_*$ kao prije. Na $r=0$ konvekcija iščezava pa to područje izostavljamo iz sljedećih kvadrata. Za $0\le\lambda\le3/4$ definiramo

$$
 |Z_0|_{n,\lambda}^2=
 \frac{2}{7(1+\lambda)}|n\cdot Z_0|^2+
 \frac{3}{3-4\lambda^2}|Z_0-(n\cdot Z_0)n|^2 .
$$

## Dokaz faktora $2/7$

U ortonormiranoj bazi s prvom osi $n$ zapišimo $\nabla V$ u blokovima $a,\zeta,h,M$ kao na str. 2. Integracijom po dijelovima i nestlačivošću slijedi

$$
 0=\int r^2\big[3a^2+4\zeta\cdot h+\operatorname{tr}(M^2)\big]\,dx .
$$

Naime, u integralu $r^2\operatorname{tr}((\nabla V)^2)$ derivacija prebačena na težinu daje $-2r^2(a^2+\zeta\cdot h)$. Dodajmo $\lambda$ puta nulti integral u $D_4$. Iz $\operatorname{tr}M=-a$ i dovršavanja kvadrata slijedi

$$
 D_4\ge\int r^2\left[\tfrac72(1+\lambda)a^2+
 (1-4\lambda^2/3)|h|^2\right]dx .
$$

Ostali članovi su $3|\zeta+2\lambda h/3|^2$, $(1+\lambda)|\operatorname{sym}M+aI/2|^2$ i $(1-\lambda)|\operatorname{skew}M|^2$ pod istom težinom. Kako je $c=r(a,h)$, za svaki izabrani nul-smjer $N$ sa str. 6 vrijedi

$$
 |\langle c,Y\rangle_x|^2\le D_4\int_{r>0}|Y-N|_{n,\lambda}^2\,dx .
$$

Primijeni Gram sa str. 6 s ovim skalarnim produktom, minimiziraj i po $\lambda$ u svakom vremenu, pa integriraj najmanji kvadrat. Dobiveni broj označi $\Gamma_\angle$. Mjerljivost slijedi uzimanjem infimuma po racionalnim koeficijentima i racionalnim $\lambda$ u intervalu. Cauchy u vremenu daje $|Z|^2\le B\Gamma_\angle$. Izbor $\lambda=0$ daje $\Gamma_\angle\le\Gamma$.

## Izričit test bez inverza

Možemo odabrati sve radijalne nul-smjerove $N=n\psi(t,r)$. Za glatke $\psi$ s potporom dalje od nule radi se o gradijentima radijalnih potencijala. Zatvaranje u $L^2$ slijedi gustoćom na trakama $1/k<r<k$, pa puštanjem $k\to\infty$. U paralelnom kvadratu ostaje samo

$$
 n\cdot Y-\mathbb E_x[n\cdot Y\mid r] .
$$

Srednjak se računa na istim razinama brzine u svakom vremenu, uz Lebesgueovu mjeru na navedenim trakama. Okomiti dio ostaje cijeli. Dodatne polinomske sonde mogu se ortogonalizirati prema tom prostoru prije formiranja Grama.

<!-- page -->

# Što bi sada bilo dovoljno za DOT

## Uniformna procjena s jednim otvorenim članom

Kombinacijom (4)–(6) s niskim brzinama dobivamo za sve regularne članove, s istom apsolutnom konstantom $C$,

$$
 \boxed{\begin{aligned}
 |W_4-Z|\le{}&16000\,\delta(B+X_0)+C E M^2\\
 &+C E^{8/3}\ell^{-4}M^{-1/3}+C E^{3/2}a^{-1}\sqrt B .
 \end{aligned}} \tag{9}
$$

Uz fiksne $M,\ell,a$ uzmi $16000\delta<\eta/2$ i primijeni Youngovu nejednakost na zadnji član. Time slijedi (1). Ako za iste parametre na regularnoj komponenti vrijedi makar jedna od ograda

$$
 Z\le(1-\eta-\gamma)B+C_*,\qquad
 \Gamma\le (1-\eta-\gamma)^2 B+C_*
 \quad (0<\gamma<1-\eta),
$$

dobiva se uniformna ograda za $B$ iz $B\le W_4+L_4(0)$ i (8). Izravno je $B_3^2\le(4/3)EB$, pa je $\int_0^H\|V\|_9^3$ uniformno ograničen. Kontinuirana ovisnost na svakom kraćem regularnom prefiksu graničnog rješenja prenosi tu ogradu. Serrin isključuje slom prije roka $H$.

Sve tvrdnje na ovoj stranici vrijede i za manji $\Gamma_\angle$ sa str. 7, uz isti izbor nul-smjerova.

## Još uži test pri prvom kritičnom parametru

Za svaku regularnu putanju blizu hipotetskog ruba stavimo $Q_d=\log(1/d)$, u fiksnim jedinicama,

$$
 M=Q_d^{9/10},\qquad \ell=Q_d^{-1/2},\qquad
 a=H/\lceil\sqrt{Q_d}\rceil,\qquad \delta=Q_d^{-1/4}.
$$

Iz (2) je $B\gtrsim Q_d^2$. Desno u (9) redom dobivamo $o(B)$, $O(Q_d^{9/5})$, $O(Q_d^{17/10})$ i $O(\sqrt{Q_d B})$. Zato $Z/B\to1$ i $\liminf\Gamma/B\ge1$. Posljedično su nužne obje ograde

$$
 \liminf\frac{E Z}{Q_d^2}\ge\frac{3}{4K^2},\qquad
 \liminf\frac{E\Gamma}{Q_d^2}\ge\frac{3}{4K^2}. \tag{10}
$$

Strogo manji limes inferior za bilo koju od tih dviju veličina na jednom približavajućem nizu isključio bi taj rub. Jači test na str. 11 dopušta bilo koju konačnu vrijednost limesa inferiora.

**Otvoreno.** Nismo dokazali gornju ogradu za preostalu potpisanu korelaciju (5) ili za $\Gamma$ koja bi dala traženi strogi razmak. Nema pretpostavke o grani A, periodičnosti, sporoj trećoj koordinati ni uniformnosti terminalnog spektra. Rezerva $\tfrac34D_3$ ne koristi se kao dodatni izvor.

<!-- page -->

# Računske provjere i daljnje suženje

## Provjera množitelja sa str. 2

Za Schwartzovo simetrično tenzorsko polje $F$ neka je $P_s=e^{s\Delta/2}$ i $M_t=P_{R-t}F(x+W_t)$ uz Brownovo gibanje $W$. Integrand je $\nabla P_{R-t}F$. Martingal s početkom nula i integrandom $A_0\nabla P_{R-t}F$ diferencijalno je subordiniran $\sqrt2 M$ jer je $\sum_j|\operatorname{sym}(v\otimes e_j)|^2=(3+1)|v|^2/2$. Wangova nejednakost za Hilbertove martingale daje faktor $2\sqrt2$ u $L^3$. Integriramo i po $x$. Sparivanje sa skalarnim testom $h(x+W_R)$ daje po Itôovoj izometriji

$$
 \int_0^R\int A_0\nabla P_s F\cdot\nabla P_s h\,dx\,ds .
$$

Fourierov simbol je $-(1-e^{-R|k|^2})k^\top F k/|k|^2$. Limes $R\to\infty$ u sparivanju i gustoća daju ocjenu. Referenca je G. Wang, *Differential subordination and strong differential subordination for continuous-time martingales and related sharp inequalities*, Annals of Probability 23 (1995), 522–551.

## Dvije dodatne vrste ćelija mogu se odbaciti

U (5) vrijedi $|\overline q_{j,C}|\le64m_j^3$. Ćelije s $|\overline\beta_C|\le m_j^{1/3}$ ukupno koštaju najviše $256\int r^{10/3}\le C E^{5/3}$ jer zauzimaju barem polovicu ćelije u pripadnoj traci, a trake se preklapaju najviše dvaput.

Za $|\overline\beta_C|\ge L m_j^3$ plaćamo najviše $(64/L)\sum |C|\,|\overline\beta_C|^2$. Na zadržanim ćelijama taj zbroj ne prelazi $4\int(\mathcal M|\beta|)^2\le1024 B$ po istom preklapanju i $\|b\|_{L^2_{t,x}}^2\le B$. Zato s $L\to\infty$ pri $d\to0$ i nakon obje eliminacije ostaje prva nužna ograda (10). Za Gram u drugoj ogradi treba ponovno formirati $q_*$ od preostalih članova.

## Računska kontrola

Skripta **provjera.py** provjerava simetričnu kontrakciju, predznak derivacije, racionalne ograde konstanti i prijelaz s $D_3$ na $D_4$. Na periodičkom nestlačivom probnom polju računa tlak projekcijom stvarne konvekcije u svakom uzorku. Uspoređuje izravni $Z$ s diskretnom sumacijom po dijelovima i provjerava Gram nultih smjerova.

| Mreža i broj vremena | $W_4$ | $Z$ | Razlika dvaju računa $Z$ |
|---:|---:|---:|---:|
| $16^3$, 16 | 0,040384 | 0,030196 | $<10^{-12}$ |
| $32^3$, 32 | 0,040291 | 0,028846 | $<10^{-12}$ |

Na mreži $32^3$ obični Gram daje 0,307655, a probni izbor iz str. 7 daje 0,209745. Zadržani su isti probni koeficijenti i biran najbolji od šest parametara $\lambda$. To je gornja ograda diskretnog minimuma. Ovo je kinematička provjera na torusu, bez tvrdnje da probno polje rješava 3DNS. Reprodukcija s NumPyjem i SymPyjem bez opcije optimizacije, naredbom `OPENBLAS_NUM_THREADS=1 python provjera.py`. Rezultati su u datoteci **kontrole.json**.

<!-- page -->

# Jači prag iz disjunktnih vremenskih intervala

Na str. 3 svaki je član platio rad cijelom početnom energijom. Sad biramo intervale na **jednom** hipotetskom graničnom rješenju $U=u^{\varepsilon_c}$. Dovoljno je da početni put bude Lipschitzov u $L^2$ i $L^3$, što za put iz uputa na $[\varepsilon_0,1]$ slijedi deriviranjem glatkih profila i omeđenošću Lerayeve projekcije. Isti dokaz radi uz Hölderov uvjet u $L^2$ s prilagođenim eksponentom.

## Obrnuta usporedba do zadanog trenutka

Stavimo $s=\log(1/d)$, $V_s=u^{\varepsilon_c-\exp(-s)}$ i

$$
 F(t)=\frac{8}{9S^2}\int_0^t\|U\|_9^3\,d\tau,\qquad t<T_* .
$$

Po Serrinu $F(t)\to\infty$ kad $t\uparrow T_*$. Za $R=2^n$ neka je $t_n$ prvi trenutak s $F(t_n)=R$ i $I_n=[t_{n-1},t_n]$. Intervali imaju disjunktne unutrašnjosti. Za **svaki** $R\le s\le2R$ uzimamo $U$ za referencu na $[0,t_n]$ te $w=V_s-U$, $y=\|w\|_3$. U dokazu sa str. 3 zadržimo $\|U\|_9^3$ u eksponentu prije zamjene s $D_3(U)$. Uz $\sigma=9/10$ dobivamo

$$
 \sup_{t\le t_n}y(t)\le L e^{-s+K R/\sigma^2}\le L e^{-R/6} . \tag{11}
$$

Doista $K/\sigma^2<5/6$. Za velike $n$ desna strana sprječava prvi izlazak iz $Cy<(1-\sigma)/2$. Integriramo li istu diferencijalnu nejednakost uz zadržani dio $D_3(w)$, slijedi

$$
 \int_0^{t_n}D_3(w)\,dt\le C\big(y(0)^3+R\sup y^3\big)
 \le C(1+R)e^{-R/2}.
$$

## Energija pogreške i donja ograda na istom intervalu

Test razlike s $w$ uklanja tlak i transport s $V_s$. Ostaje

$$
 \tfrac12(\|w\|_2^2)' +\|\nabla w\|_2^2
 \le S y\|\nabla w\|_2\|\nabla U\|_2 .
$$

Stoga $\int_0^{t_n}\|\nabla w\|_2^2\le \|w(0)\|_2^2+S^2 E\sup y^2\le C e^{-R/3}$. Neka je $e_n=\int_{I_n}\|\nabla U\|_2^2$, pa je $\sum_n e_n\le E$. Za susjedni član vrijedi

$$
 \int_{I_n}\|\nabla V_s\|_2^2\le 2 e_n+C e^{-R/3},\qquad
 \int_{I_n}D_3(V_s)\,dt\ge R/4. \tag{12}
$$

Za drugu ogradu primijeni trokut u $L^3(I_n;L^9)$ s faktorom $(8/(9S^2))^{1/3}$. Norma $U$ s tim faktorom je $(R/2)^{1/3}$, a norma $w$ najviše $(\int_{I_n}D_3(w))^{1/3}=o(1)$. Sve ocjene vrijede jednoliko na cijelom intervalu parametara. Ne pretpostavljamo postojanje $U$ u trenutku $T_*$.

<!-- page -->

# Test za DOT koji dopušta neograničen rast

## Nužna sumabilnost pri prvom neregularnom rubu

Cauchy sa str. 3 primijenjen samo na $I_n$ i (12) daju za $2^n=R\le s\le2R$

$$
 \frac{R^2}{16}\le\frac43(2e_n+C e^{-R/3})\int_{I_n}D_4(V_s)\,dt .
$$

Zato je $\sum_{n\gg1}\sup_{2^n\le s\le2^{n+1}}s^2/B_4(V_s)<\infty$. Uzimanje supremuma prethodi zbrajanju jer su $I_n$ i $e_n$ isti za sve te $s$. Za $W_4$ vrijedi $W_4\ge B_4-L_4(0)$ i početni je član uniformno omeđen. Također $Z/B_4\to1$ uz parametre sa str. 8 i $\Gamma_\angle\ge Z^2/B_4$. Prema tome za svaku od veličina $A(s)=W_4(V_s), Z(V_s), \Gamma_\angle(V_s)$ vrijedi

$$
 \boxed{\displaystyle
 \sum_{n\ge n_0}\ \sup_{2^n\le s\le2^{n+1}}
 \frac{s^2}{A(s)}<\infty,\qquad
 \lim_{s\to\infty}\frac{A(s)}{s^2}=+\infty .} \tag{13}
$$

Svi su nazivnici pozitivni za dovoljno velik $n_0$. Za $Z$ i Gram možemo čak **fiksirati** parametre iz (1) uz $0<\eta<1$, jer tada $Z\ge(1-\eta)B_4-O(1)$. Isto vrijedi za (13) s radom $W_4$ skraćenim na bilo koji završetak između $t_n$ i $H$. Za taj korak dovoljna je jednostrana bilanca od početka do završetka. Rad samo na $I_n$ imao bi dodatni početni član $L_4(t_{n-1})$.

## Kako upotrijebiti rezultat

Za isključenje kandidata $\varepsilon_c$ dovoljna je bilo koja od ovih dviju ocjena za jednu od triju veličina u (13), s konstantom neovisnom o približavanju.

- Na **jednom nizu** $s_k\to\infty$ vrijedi $A(s_k)\le C s_k^2$.
- U **svakom dovoljno kasnom** intervalu $[2^n,2^{n+1}]$ postoji jedan $s_n$ s $A(s_n)\le C s_n^2\log s_n$. Tada red u (13) dominira divergentni harmonijski red.

Ako takav test vrijedi na svakom mogućem prvom neregularnom rubu, komponenta doseže cilj. Kompaktnost puta i jaka kontinuirana ovisnost do $H$ tada daju uniformnu ogradu rada i na svim kraćim intervalima. Za izravnu primjenu na $Z$ treba zadržati predznake iz (5) ili (7).

**Veza s novim radom na glavnoj grani.** [Združeni kanal tlaka i povijesti](https://github.com/Frane12/DRNAS-GENESIS/blob/e6605ae22274920bc39efc3035320c967c5cefae/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_GENESIS_JOINT_RECENT_HIGH_SPEED_PRESSURE_CHANNEL.md) koristi susjedne rekorde enstrofije. Ovdje vremenske intervale bira $F$ na graničnom rješenju. Oba argumenta koriste istu kinetičku energiju. Njihove se cijene ne zbrajaju. **Otvoreno ostaje** dokazati jednu od gornjih ograda iz same dinamike.

<!-- page -->

# Jedan test s izvornom sondom, Gramom i trzajem

Koristimo oznake iz priloženog rada *Tlačna akcija bez prilagodbe spektru*, uz $\nu=1$. Fiksiraj bilo koji regularni završetak $T\le H$. Za pasivni prijenos $K_t=U(T,t)$ s istom brzinom $V$ uzmi

$$
\begin{aligned}
 a&=K_t V,\quad C_4=\|a\|_4^4/4,\quad R_4=L_4-C_4,\quad F_T=R_4+(1519/150)X,\\
 A_4&=Q[q(V)-K_t^*q(a)],\quad q(v)=|v|^2v,\quad G=F_T\|A_4\|_2^2,\\
 j_4&=-\langle b,A_4\rangle=\langle c,A_4\rangle=J_4-C_4'.
\end{aligned}
$$

Ovdje je $G$ dijagonalni element izvornog Grama. Iz kontrakcije $K_t$ i $K_T=I$ imamo $R_4\ge0$, $R_4(T)=0$. Dakle $\int_0^T j_4=B_4(T)-R_4(0)$, gdje je $B_4(T)=\int_0^T D_4$. Razlika od $B_4(T)$ jednoliko je omeđena za sve završetke.

## Istodobno uklanjanje dviju skupina vremena

Neka je $g_\angle(t)$ infimum kvadrata sa str. 7 za **$Y=A_4$** u pojedinom vremenu. Zbog $|j_4|^2\le D_4 g_\angle$ i $|j_4|\le\sqrt G\,\|V\|_\infty/\sqrt{1519/150}$ zadržimo za $\tau>0$, $0\le\theta<1$ samo

$$
 \Omega=\{G>\tau,\quad g_\angle>\theta^2D_4\},\qquad
 \mathcal J=\int_{\Omega}j_4(t)\,dt .
$$

Za $Y_2=\|\Delta V\|_2^2$ podijelimo $X'+Y_2\le CX^3$ s $(1+X)^2$ i integriramo. Dobivamo $\int_0^T Y_2/(1+X)^2\le 1+CE$. Agmon i Hölder daju $\int_0^T\|V\|_\infty\le C(H+E)^{3/4}(1+CE)^{1/4}$. Na $G\le\tau$ trošimo tu ogradu, a u ostatku izvan $\Omega$ najviše $\theta D_4$. Zato

$$
 \boxed{\left|B_4(T)-R_4(0)-\mathcal J\right|
 \le C(E,H)\sqrt\tau+\theta B_4(T).} \tag{14}
$$

## Što neposredno treba DOT-u

Za glatke putanje, $m(t)=|\Omega\cap[0,t]|$ i $j_4(T)=0$ integracija po dijelovima daje

$$
 \mathcal J=\int_0^T m(t)\,[C_4''(t)-J_4'(t)]\,dt,\qquad
 a'=-K_t b,\quad a''=-K_t\mathcal L b .
$$

Tu je $\mathcal L b$ iz (7). Ostaju svi predznaci unutar $\Omega$ bez deriviranja njegova indikatora. Za $T=H$, $s=\log(1/d)$, $\tau=s^4$ i primjerice $\theta=1/2$, iz (13)–(14) slijedi $\mathcal J/s^2\to+\infty$ na hipotetskom rubu. Dovoljno bi bilo dokazati $\mathcal J\le C s^2$ na jednom nizu. Ista se tvrdnja dobiva ako se u testu za $g_\angle$ rabi samo jedan dopušteni probni izbor. Ta gornja ograda ostaje otvorena.

Skripta sa str. 9 provjerava i eksponent u (11) te diskretnu sumaciju po dijelovima na skalarnom primjeru s promjenama predznaka u (14). To je kontrola algebre, bez simulacije putanje blizu ruba.
