# Ograda za proizvodnju enstrofije uz povratno djelovanje tlaka

Za kontrolnu obitelj periodičnih polja s tri komponente koje ovise o dvije koordinate izvedena je vremenski uniformna ograda enstrofije. Na dva potpuno trodimenzionalna paketa izmjeren je predznak i iznos utjecaja tlaka. Za njih je ispitan jedan kandidat za Grönwallovu nejednakost. Za opće 3D podatke uniformna procjena njegova koeficijenta ostaje otvorena.

## Tlak ulazi u derivaciju rada

Na torusu stranice $2\pi$ pišemo $\langle f\rangle$ za prostorni prosjek. Na $\mathbb R^3$ iste bilance koriste integral za glatka dovoljno opadajuća polja. Promatramo nestlačivo strujanje bez vanjske sile uz jediničnu gustoću, $\nu>0$, $S=(\nabla u+(\nabla u)^T)/2$ i $\omega=\nabla\times u$. Definiramo

$$
E=\langle|u|^2\rangle/2,\quad Z=\langle|\omega|^2\rangle/2,\quad Q=\langle|\nabla\omega|^2\rangle,\quad W=\langle\omega^T S\omega\rangle.
$$

Tada vrijedi $E'=-2\nu Z$, $Z'=W-\nu Q$. Tlak ulazi u sljedeću bilancu kroz Hessovu matricu, matricu drugih prostornih derivacija,

$$
W'=B-P+\nu V,\quad B=\langle|S\omega|^2\rangle,\quad
P=\langle\omega^T(\nabla^2p)\omega\rangle,\quad
V=2\langle\Delta\omega\cdot S\omega\rangle+\langle\omega^T(\Delta S)\omega\rangle .
$$

Identitet slijedi deriviranjem $\omega^TS\omega$ uz česticu fluida. Važe $D_t\omega=S\omega+\nu\Delta\omega$ i $D_t S=-S^2-\Omega^2-\nabla^2p+\nu\Delta S$, gdje je $\Omega$ antisimetrični dio gradijenta i $\Omega\omega=0$. Integral transportnog člana iščezava. Tlak zadovoljava $-\Delta p=\operatorname{tr}[(\nabla u)^2]$. Član $-P$ mijenja proizvodnju $W$ i može imati oba predznaka. Član $\nu V$ u bilanci za $W$ također traži procjenu. [Buaria i Pumir, JFM 2023, jednadžba (2.3)](https://doi.org/10.1017/jfm.2023.786)

## Egzaktan kontrolni primjer i ograda za sva vremena

Uzmimo glatki periodični početni podatak $u_0=(a\sin y,b\sin x,w_0(x,y))$. Horizontalno polje točno je $v=e^{-\nu t}(a\sin y,b\sin x)$. Tlak je $p=ab e^{-2\nu t}\cos x\cos y$, do aditivne konstante. Treća komponenta zadovoljava $w_t+v\cdot\nabla w=\nu\Delta w$. Budući da nema ovisnosti o $z$, treća komponenta ovdje ne mijenja horizontalni tok.

Za $w_0=c\cos x+d\cos y$ vrijedi $\omega_0=(-d\sin y,c\sin x,b\cos x-a\cos y)$. Izravna integracija daje

$$
B(0)=\frac{a^2c^2+b^2d^2}{4},\quad P(0)=-\frac{abcd}{2},\quad W(0)=0,\quad
W'(0)=\frac{(ac+bd)^2}{4}.
$$

Sve su komponente početnog polja u istom Fourierovu pojasu pa je $V(0)=-3W(0)=0$. Za $a=c=d=1$ i $b=\pm1$ početne vrijednosti $E,Z,Q,B$ jednake su. Kod $b=1$ tlak pridonosi $+1/2$ i ukupno je $W'(0)=1$. Kod $b=-1$ tlak pridonosi $-1/2$ i ukupno je $W'(0)=0$. Ove vrijednosti određuju promjenu *proizvodnje*, dok je $Z'(0)=-\nu Q(0)$ u oba slučaja.

Uniformna ograda vrijedi za svaki glatki $w_0(x,y)$. Neka je $Z_w=\langle|\nabla w|^2\rangle/2$ i $K=|a|+|b|$. Gradijentnu bilancu za $w$ daje parcijalna integracija. Okomita komponenta vrtložnosti, $\partial_x v_y-\partial_y v_x$, prigušuje se s $e^{-\nu t}$. Zbrajanjem njihovih bilanci slijedi

$$
W=-\langle(\nabla w)^T S_v\nabla w\rangle\le 2\|S_v\|_{\rm op,\infty} Z_w\le K e^{-\nu t}Z_w\le K Z.
$$

Integriramo $Z'+\nu Q\le K Z$ i primijenimo $2\nu\int_0^t Z\,ds=E(0)-E(t)$. Time dobivamo

$$
\boxed{Z(t)+\nu\int_0^t Q(s)\,ds\le Z(0)+\frac{K E(0)}{2\nu}.}
$$

To je provjera traženog mehanizma na posebnoj geometriji. Ujedno funkcija $F_0=1+Z/Z(0)$ za $Z(0)>0$ zadovoljava $F_0'+\nu Q/Z(0)\le [K/Z(0)]Z F_0$. U općem trodimenzionalnom toku vertikalna i horizontalna deformacija uzajamno se mijenjaju. Tada iz ove izvedbe više ne slijedi uniformno $W\le KZ$.

## Kandidat za opći trodimenzionalni tok

Za $Z_0>0$ i fiksnu početnu vremensku skalu $\tau>0$ uvodimo funkciju

$$
\mathcal F=1+(Z/Z_0)^2+(\tau W_+/Z_0)^2,\qquad W_+=\max(W,0).
$$

Ona prati enstrofiju i rad koji je može hraniti, a $Z\le Z_0\sqrt{\mathcal F}$. Tlak u procjenu ulazi točno kroz derivaciju tog rada. Za $\mathcal D=2\nu ZQ/Z_0^2\ge0$ vrijedi

$$
\frac{Z_0^2}{2}(\mathcal F'+\mathcal D)= Z W+\tau^2 W_+(B-P+\nu V).
$$

Za dokaz iz slike dostajala bi gornja ograda za

$$
C_{\rm potrebni}(t)=\frac{2[Z W+\tau^2 W_+(B-P+\nu V)]}{Z[Z_0^2+Z^2+\tau^2 W_+^2]}
$$

pomoću konačnog $C(u_0,\nu)$, neovisnog o približavanju mogućem vremenu prekida. Tada $\mathcal F(t)\le\mathcal F(0)\exp[C(u_0,\nu) E(0)/(2\nu)]$ i slijedi nastavak glatkog rješenja. Točna derivacija funkcije i kontrola $Z$ jesu izvedene. Opća gornja ograda još nije izvedena. Čak ni odabir $C=C_{\rm potrebni}(0)$ ne vrijedi općenito. U gornjem primjeru s $a=b=c=d=1$ taj broj je nula, a $W'(0)=1$ povlači $C_{\rm potrebni}(t)>0$ za dovoljno malo $t>0$.

## Što pokazuju dva potpuno trodimenzionalna paketa

Riječ je o prethodnom [paru istoga modalnog spektra](../core_record_phase01/). Polja imaju istu početnu kinetičku energiju, enstrofiju i palinstrofiju. Zadali smo $\nu=0{,}02$ i $\tau=Z_0/(\nu Q_0)=0{,}584829\ldots$ za oba. Rezultati na mreži $96^3$ slijede u tablici. Pozitivan omjer $P/B$ znači da tlak umanjuje geometrijski doprinos rastu rada.

| $t$ | $P/B$, izvorno | $P/B$, promijenjene faze | $C_{\rm potrebni}$, izvorno | $C_{\rm potrebni}$, promijenjene faze |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 4,74 % | 3,30 % | 1,00038 | 0,78501 |
| 0,001 | 4,89 % | 3,40 % | 0,78802 | 0,65068 |
| 0,003 | 5,01 % | 3,56 % | 0,53200 | 0,47142 |
| 0,006 | 4,29 % | 3,33 % | 0,33894 | 0,31992 |

Koeficijenti se odnose na prostorne prosjeke u kocki stranice $2\pi$. Na $64^3$ i $96^3$ dobivena je ista tendencija. Kod izvornog polja $\mathcal F$ istodobno raste s približno 107 na 564. Pad potrebnog koeficijenta na četiri vremenska presjeka dopušta daljnje ispitivanje, a ne daje uniformnu konstantu za sve podatke. Za svaki smo numerički presjek izračunali kontinuiranu desnu stranu jednadžbe na pripadnom Fourierovu polinomu. Množenja su izvedena na proširenoj mreži koja razlučuje produkte, a zbroj $B-P+\nu V$ provjeren je neovisnim izračunom derivacije rada iz projicirane jednadžbe brzine.

## Reprodukcija i doseg provjera

[Izlazne tablice i certifikati](results/) uključuju simboličke rezultate i četiri provjere algebarskih implikacija u DRNAS Coreu. Simbolička integracija obuhvaća četiri proizvoljna realna parametra. Core provjerava bilancu ograničene klase i daje protuprimjere ako se izostavi potrebna pretpostavka. Ograda horizontalne deformacije dokazana je iznad. Racionalni protuprimjeri Corea odnose se na skalarne implikacije. Periodična polja s oba predznaka tlačnog djelovanja eksplicitna su rješenja početnog problema lokalno u vremenu.

Iz korijena repozitorija, sa znanstvenim Python paketima repozitorija, provjere se mogu ponoviti ovako.

```bash
p=research/evidence/core_pressure_feedback01
export PYTHONPATH=research/evidence/core_record_geometry01
mkdir -p evidence
git show 2ac13e7cf8f7245db5d61a085c19ae18f0e845e0:research/evidence/core_vortex_axis01/run.py > evidence/source.py
python "$p/check.py" . research/evidence/core_return_end01/proof.py evidence/certifikati
python "$p/budget.py" research/evidence/core_return_end01/evolve.py evidence/source.py evidence/packet.csv --grid 96 --phase 1
```

Promjenom argumenta faze na `-1` ponavlja se drugi paket. Opcija `--control` provjerava eksplicitno polje za zadani predznak.
