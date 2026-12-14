# VORTEX-DECAY08 · Zašto bilance nisu dovoljne i što pokazuje 3D pokus

[Glavna lema](VORTEX-DECAY08.md) · [Izvori i podaci](../evidence/VORTEX-DECAY08/) · 14. prosinca 2026.

## 1. Isti zakoni za dva integrala, suprotna lokalna dinamika

Sljedeća konstrukcija je **protuprimjer zaključivanju samo iz dviju bilanci**. Ne rješava Navier–Stokesove jednadžbe. Služi za otkrivanje mogućeg kružnog zaključivanja u dokazu.

Uzmimo glatko bezdivergentno polje iz [DECAY06](VORTEX-DECAY06.md) s obrnutim predznakom. Za $r^2=x^2+y^2$ pišimo

$$
v=e^{-r^2-z^2}\left(y+x(1-2z^2)/4,\ -x+y(1-2z^2)/4,\ -z(1-r^2)/2\right).
$$

Neka su $e,y_0,x_0,p$ redom $E[v],Y[v],X[v],P[v]$. Integracija Gaussovih momenata daje $(e,y_0,x_0)=(\pi/2)^{3/2}(71/256,383/128,2933/128)$ i $p=(\pi/3)^{3/2}/54>0$. Za putanju $u(x,t)=A(t)L(t)v(L(t)x)$ s pozitivnim parametrima vrijedi

$$
E=eA^2/L,\qquad Y=y_0A^2L,\qquad X=x_0A^2L^3,\qquad P=p A^3 L^3.
$$

Definirajmo $D=\nu y_0/e$, $A_*=\nu(x_0+y_0^2/(2e))/p$ i $g=p(A-A_*)/y_0$. Odaberimo $A(0)>A_*$ i $L(0)>0$ te zadajmo

$$
A'/A=gL^2/2,\qquad L'/L=(g+D)L^2.
$$

Uvrštavanjem se dobiva **točno** $E'=-\nu Y$ i $Y'/2=P-\nu X$. Dijeljenjem jednadžbi slijedi

$$
L=C A^2\left(\frac{A-A_*}{A}\right)^{2D y_0/(p A_*)}.
$$

Zato je $L\sim CA^2$ i $A'$ asimptotski pozitivna konstanta puta $A^6$. U konačnom vremenu $A\to\infty$, $Y\to\infty$ i $E\to e/C>0$. Kritična norma $\|u\|_3=A\|v\|_3$ također divergira. Profil $\Phi_0$ iz glavne leme konstantan je, $\eta=p/(y_0x_0)^{3/4}>0$ konstantan je i $d_\nu\to0$. Stoga je i $\Delta\tau_j$ za kasna udvostručenja omeđen. Bila bi to izravna kontradikcija glavnoj lemi kad bi putanja zadovoljavala punu jednadžbu.

Provjerimo ishodište. Vrijedi $v(0)=0$, $\omega_v(0)=-2e_z$, $\partial_zv_z(0)=-1/2$ i $\Delta\omega_v(0)=20e_z$. Putanja zahtijeva

$$
\partial_t\log|\omega(0,t)|=(5g/2+2D)L^2>0,
$$

dok lokalna jednadžba vrtložnosti u istoj točki zahtijeva

$$
\partial_t\log|\omega(0,t)|=-(A/2+10\nu)L^2<0.
$$

Pogreška se vidi već u početnom trenutku i tlak je ne može ukloniti jer je rotacija gradijenta tlaka nula. [Simbolički račun](../evidence/VORTEX-DECAY08/balance08.py) neovisno računa momente, predznake u ishodištu, dvije bilance i skaliranje. [Rezultat](../evidence/VORTEX-DECAY08/balance08.json) izričito označava da nije riječ o rješenju.

## 2. Druga dovoljna ograda iz raspodjele frekvencija

Ova je procjena neovisna o dokazu koji prati označeni dio fluida. Objašnjava zašto je u [DECAY07](VORTEX-DECAY07.md) važna širina spektra u sva tri smjera. Koristimo unitarnu Fourierovu transformaciju na $\mathbb R^3$. Za torus duljine $2\pi$ koristimo prostorne sredine, Fourierove koeficijente srednje vrijednosti te sume umjesto integrala, bez faktora $(2\pi)^{-3/2}$.

Stavimo $c_0=4/\sqrt6$ i

$$
A_R=(2\pi)^{-3/2}\int_{|\xi|\le R}|\widehat S(\xi)|\,d\xi,\qquad
d\mu=2|\widehat S(\xi)|^2\,d\xi,\qquad
B_F=\frac2Y\sup_{R>0}\frac{[A_R-\nu R^2/c_0]_+^2}{R^2}.
$$

Ovdje je $A_R$ majoranta amplitude filtriranog tenzora deformacije. Na torusu $A_R=\sum_{0<|k|\le R}|\widehat S_k|$ i $\mu_k=2|\widehat S_k|^2$. Mjera ima masu $Y$ i drugi moment $X$.

**Integriranje po razinama.** Za svaki prag $s>0$ izdvojimo frekvencije s $A_{|\xi|}\le s$. One čine početni dio radijalnog spektra čija je ukupna Fourierova amplituda najviše $s$. U diskretnom slučaju zadržava se samo posljednja cijela ljuska koja još stane ispod praga. Tada iz trokuta i Plancherela

$$
\int (|S|-s)_+^2\,dx\le\int_{\{A_{|\xi|}>s\}}|\widehat S|^2\,d\xi,\qquad
\int |S|^3\,dx\le3\int A_{|\xi|}|\widehat S|^2\,d\xi .
$$

Po identitetu $P=-4\int\det S$ i $P\le4\int|S|^3/(3\sqrt6)$ slijedi

$$
Y'\le\int(c_0 A_{|\xi|}-2\nu|\xi|^2)\,d\mu,\qquad
\frac{d\log Y}{dt}\le\sup_{R>0}(c_0 A_R-2\nu R^2)
\le \frac{B_F Y}{3\nu}.
$$

Zadnji korak maksimizira $c_0R\sqrt{B_FY/2}-\nu R^2$. Na torusu u numerici srednju vrijednost uspoređujemo s maksimumom preko postojećih ljusaka, što je dovoljno za tu usporedbu. Ekvivalent za glatko Galerkinovo polje slijedi iz ortogonalnosti projekcije i njezina komutiranja s Laplaceovim operatorom. Izvod koristi fizički integral kubnog polinoma ili njegovu točnu periodičku sredinu.

Neka je $M_Y(t)=\max_{s\le t}Y(s)$ od početka računanja. Na rastućim rekordima $M_Y=Y$ gotovo svuda gdje je $M_Y'>0$. Za svako udvostručenje rekorda slijedi

$$
\int_{[t_j,t_{j+1}]\cap\{M_Y'>0\}} B_F\,\nu Y\,dt\ge3\nu^2\log2.
$$

Stoga bi $B_F\le B_*[1+\log(Y/Y(0))]$ samo na rastućim rekordima bilo dovoljno za nastavak. Integriramo derivaciju $\log(1+\log(M_Y/Y(0)))$ prema konačnom gubitku energije. Nije dokazano da takva ograda vrijedi za svako polje.

**Primjer sloja s promjenjivim smjerom.** Na svakom $R$ možemo izabrati skup $D_R$ unutar kugle takav da je doprinos komplementa u $A_R$ najviše $\nu R^2/c_0$. Tada po Cauchy–Schwarzu $B_F\le\sup_R |D_R|/((2\pi)^3 R^2)$. Ako je $D_R$ unutar sloja $|\xi\cdot n_R|\le w(t)$ s jediničnim $n_R$, njegov volumen je najviše $2\pi w(t)R^2$. Slijedi $B_F\le w(t)/(4\pi^2)$. Dakle, dovoljno je da na rastućim rekordima postoji takav sloj s $w(t)\le C[1+\log(Y/Y(0))]$. Smjer se smije mijenjati s vremenom i rezom. Uvjet na doprinos izvan sloja bitan je i nije posljedica toga što većina enstrofije leži unutar sloja. Na torusu umjesto volumena treba brojati točke rešetke.

Za podlogu o deformaciji vidi E. Miller, [korolar 4.6](https://arxiv.org/abs/1710.05569). Za ranije kriterije po frekvencijama vidi [Frequency localized regularity criteria for the 3D Navier–Stokes equations](https://arxiv.org/abs/1501.01043). Ovdje su konstante i kriterij izvedeni izravno.

## 3. Pokus s četiri udvostručenja na torusu

Na kocki stranice $2\pi$ bez vanjske sile uzeli smo $\nu=0{,}00075$ i $u_0=(\sin y,0{,}001\sin z,\sin x)$. Amplituda smetnje mala je i izabrana namjerno za provjeru slučaja bliskog smicanju. Izračunate su sve tri komponente, sa svim interakcijama u strogom Galerkinovu rezu $3|k_i|<n_i$. Početna neparnost pod zajedničkom inverzijom sačuvana je jednadžbama. Integrator je RK4 s projekcijom na bezdivergentna polja. Ovdje su $Y,X,P,E$ prostorne sredine. Vrijednosti $a,\eta,\tau$ dobivene iz sredina služe za usporedbu na istoj domeni. Konstante iz procjene na cijelom prostoru ne prenosimo na mrežu. Slabija normalizirana proizvodnja znači manji omjer $P/(YX)^{3/4}$. Sama vrijednost $P$ može pritom rasti.

U tablici je mreža 48 × 192 × 48, korak 0,025. Granica intervala je prvi spremljeni uzorak na ili iznad $2^jY(0)$. Prosjek koristi mjeru $d\tau=a\,dt$. Gubitak je razlika energija krajeva svakog pojedinog intervala.

| Razina | Vrijeme | $Y$ | Gubitak energije | $\Delta\tau$ | Prosjek $\eta$ | Prosjek $d_\nu$ | $\Phi_0$ na kraju |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2,025 | 2,01173 | 0,002032 | 3,691 | 0,095442 | 0,000742 | 1,969 |
| 4 | 3,525 | 4,01336 | 0,003295 | 10,191 | 0,034571 | 0,000686 | 3,414 |
| 8 | 5,525 | 8,02340 | 0,008871 | 38,269 | 0,009658 | 0,000607 | 5,600 |
| 16 | 9,000 | 16,03095 | 0,031566 | 189,265 | 0,002362 | 0,000533 | 9,750 |

Četvrti interval gubi 15,54 puta više energije od prvoga i traje 51,28 puta dulje u $\tau$. Prosječna normalizirana proizvodnja smanjila se za faktor 40,41. Ukupni gubitak do tog uzorka je 9,15 % početne energije. U prvom intervalu postoji vrlo kratak početni pad. Same brojke ne govore da će omjeri nastaviti padati ili da je $\Phi_0$ neomeđen. Na kraju računanja u $t=12$ dobivamo $Y=19{,}74486$, pa četvrti prijelaz nije maksimum.

**Kontrole.** Do $t=9$ najveća razlika u $Y$ između mreža 36 × 144 × 30 i 48 × 192 × 48 je $1{,}04\cdot10^{-8}$ ili manja. Na prvoj od tih mreža prepolovljeni korak mijenja $Y$ na zajedničkim vremenima za manje od $5{,}62\cdot10^{-8}$. Četvrti prijelaz tada je prvi put uzorkovan u 8,9875. Razlika u $\Phi_0$ između mreža je manja od $4{,}90\cdot10^{-5}$ do $t=9$, a kod visokog dijela $\Phi_1$ s oštrim pragom doseže 0,01936. Na finijoj mreži najveći ostatak integrirane logaritamske bilance preko četiri intervala je ispod $6{,}53\cdot10^{-9}$, a energetske ispod $2{,}75\cdot10^{-11}$. Razlike pod profinjenjem nisu certificirane ograde pogreške.

Za $t=9$ najmanje poluširine koordinatnih slojeva koje zadovoljavaju gornji test komplementa za svaki radijus na obje finije mreže iznose 5, 22 i 2. U $t=12$ one se razlikuju između mreža, pa ne izvodimo zaključak o konačnoj širini. Spektralna ograda u četvrtom intervalu daje 49,63 za integrirani gornji izraz prije uzimanja supremuma, dok je stvarni logaritamski prirast oko 0,6922. Ograda je vrlo široka. Kontrolno smicanje bez ovisnosti o $z$ također doseže četiri razine, pa sama četiri prijelaza ne dokazuju bitno trodimenzionalan mehanizam.

**Reprodukcija.** Iz [direktorija pokusa](../evidence/VORTEX-DECAY08/) u radnoj kopiji pokrenuti `bash reproduce08.sh`. Korišteni su Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 i SymPy 1.14.0. Potreban je [solver DECAY07](../evidence/VORTEX-DECAY07/flow07.py). Skripta ponovno generira sve radne serije, računa sve rezove te uključuje grubu mrežu, polovljeni korak i smičnu kontrolu. Datoteka CSV radi veličine prikazuje svaki drugi korak, a rezultati audita koriste sve korake. Numerička provjera ne dokazuje asimptotske tvrdnje o slomu ili odsutnosti sloma.

[Brojčani izvještaj](../evidence/VORTEX-DECAY08/audit08.json) · [Vremenska serija](../evidence/VORTEX-DECAY08/records08.csv) · [Analitička lema](VORTEX-DECAY08.md)
