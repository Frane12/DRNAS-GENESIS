# VORTEX-DECAY06 · Mora li jača koncentracija dati prednost viskoznosti?

14. 12. 2026. · [Prethodni izvod](VORTEX-DECAY05.md) · [Podaci i kod](../evidence/VORTEX-DECAY06/) · [Ponoviti račun](../evidence/VORTEX-DECAY06/reproduce06.sh)

**Kratak odgovor.** Pri proizvoljno velikoj koncentraciji i istoj ukupnoj energiji moguće je početno pojačanje ili slabljenje. Konstruiramo oba slučaja iz glatkih podataka na $\mathbb R^3$ s identičnim početnim iznosom vrtložnosti u svakoj točki. Svaka promjena traje barem neko kratko vrijeme. To isključuje argument da sama koncentracija mora odmah zaustaviti rast.

U periodičkom pokusu na dva presjeka s gotovo jednakim aktivnim volumenom bilanca se doista preokrene. Glavni doprinos tom preokretu daje porast viskozne stope. Izvod za opće podatke zato spaja predznak rastezanja, geometriju svih visokih razina i vrijeme u kojem ukupna enstrofija doseže nove rekorde.

![Tri evolucije istog početnog polja od 0,64 do 0,80](../evidence/VORTEX-DECAY06/DECAY06.svg)

## 1. Što se mjeri

Neka je $u$ glatko rješenje nestlačivih 3D Navier–Stokesovih jednadžbi bez vanjske sile, $\nu>0$. Pišemo

$$
\omega=\nabla\times u,\quad \rho=|\omega|,\quad \xi=\omega/\rho,\quad
S=(\nabla u+\nabla u^\top)/2,\quad \alpha=\xi^\top S\xi .
$$

Članove sa smjerom računamo na $\rho>0$. Iz rotacije jednadžbe količine gibanja slijedi

$$
(\partial_t+u\cdot\nabla)\rho
=\rho\alpha-\nu\rho|\nabla\xi|^2+\nu\Delta\rho .
$$

Za fiksan osnovni prag $k$ iz [DECAY05](VORTEX-DECAY05.md) koristimo

$$
F_k=\sup_{h>k}(h-k)\int(\rho-h)_+\,dx .
$$

Mjeru određuju i iznos prekoračenja i dio fluida na kojem se ono javlja. Za maksimizirajući $H$, $m=H-k$, $v=|\{\rho>H\}|$ vrijedi $F_k=m^2v$. Neka su

$$
M=\int_{\rho>H}\rho,\quad P=\int_{\rho>H}\rho\alpha,\quad
A=\int_{\rho>H}\rho|\nabla\xi|^2,\quad Q=-\int_{\rho>H}\Delta\rho .
$$

Gotovo svuda na $F_k>0$ imamo $F_k'=m[P-\nu(A+Q)]$. Za regularan prag $Q=\int_{\rho=H}|\nabla\rho|\,dS_x$. Kad je $A+Q>0$, u zadanom stanju definiramo

$$
\nu_*=\frac{P}{A+Q}.
$$

Tada znak stope na odabranoj razini određuje $\nu_*-\nu$. Ako više razina daje isti maksimum, za desnu derivaciju treba uzeti najveću od njihovih stopa. Vrijednost $\nu_*$ mijenja se evolucijom polja i izborom praga.

## 2. Kontrolirani ponovni start iz istog stanja

Koristimo periodičko polje iz DECAY05 na $[0,2\pi]^3$, s početnom brzinom $(0{,}12\cos(3y+2z),\sin(7x),2\cos(5x+5y))$ i $\nu=0{,}01$ do $t_0=0{,}64$. Sačuvani vektor brzine u tom trenutku označimo s $u_*$. Nakon toga zasebno rješavamo jednadžbe za tri viskoznosti i jednu kontrolu s obrnutom brzinom. Izvornu evoluciju na najfinijem rezu ponovno koristimo kao referencu. Svaka grana ima konstantnu pozitivnu viskoznost od ponovnog starta. Promjena $u_*\mapsto-u_*$ zadaje novi početni uvjet.

Tablica daje uzorkovane maksimume na $[0{,}64,0{,}80]$ za fizički rez kao na 256³, u faznoj kvadraturi 128³. Integrali u periodičkom pokusu podijeljeni su volumenom domene. U svim granama $F_{20}(t_0)=1{,}892\cdot10^{-6}$ i $\rho_{\max}(t_0)=20{,}37316$.

| Početak | $\nu$ | Maksimalni $10^6 F_{20}$ | Vrijeme maksimuma $F_{20}$ | Najveća vrtložnost | Prvi uzorak bez prekoračenja 20 |
|---|---:|---:|---:|---:|---:|
| $u_*$ | 0,0090 | 30,274 | 0,715 | 20,8280 | do 0,80 ga nema |
| $u_*$ | 0,0100 | 4,940 | 0,680 | 20,4899 | 0,765 |
| $u_*$ | 0,0115 | 1,892 | 0,640 | 20,3732 | 0,700 |
| $-u_*$ | 0,0100 | 1,892 | 0,640 | 20,3732 | 0,645 |

Na gušćoj kvadraturi 256³ za $u_*$ dobivamo $\nu_*\simeq0{,}010967$ pri ponovnom startu. Početni predznaci slažu se s izvodom. Pri obrtanju brzine površine, $A$, $Q$ i energija ostaju isti, a $P$ mijenja predznak. Izostanak prekoračenja 20 u uzorku označava pad ispod praga. Vrtložnost je i dalje prisutna.

Smanjenje viskoznosti za 10 % dalo je 6,13 puta veći maksimum $F_{20}$ i 1,65 % veći maksimum $\rho$. Velika relativna promjena $F_{20}$ osjetljiva je na blizinu odabranog praga vrhu. Iz toga se ne može zaključiti da je vrtlog šest puta jači.

### Usporedba prije i poslije vrha

Kako bi se odvojila veličina aktivnog dijela fluida, uspoređujemo stope $P/M$ i $\nu(A+Q)/M$. Njihova razlika određuje predznak $F_{20}'$ uz pozitivan faktor $mM$. U ovoj tablici koristimo referentno polje s $\nu=0{,}01$, rez 256 i gušću faznu kvadraturu 256³.

| $t$ | Aktivni udio iznad $H$ | $P/M$ | $\nu(A+Q)/M$ | Razlika |
|---|---:|---:|---:|---:|
| 0,64 | 0,01660 % | 3,308 | 3,016 | +0,292 |
| 0,66 | 0,02303 % | 3,285 | 3,140 | +0,145 |
| 0,68 | 0,02527 % | 3,264 | 3,267 | −0,002 |
| 0,70 | 0,02318 % | 3,245 | 3,393 | −0,148 |
| 0,72 | 0,01689 % | 3,228 | 3,522 | −0,294 |

U $t=0{,}66$ i $0{,}70$ volumeni se relativno razlikuju samo 0,67 %. Stopa rastezanja pala je 1,20 %, a viskozna stopa porasla 8,06 %. Od ukupnog pomaka razlike tih stopa 86,6 % pripada porastu viskozne stope, ostalo smanjenju rastezanja. To je aritmetički rastav promjene između dva presjeka. Na rezu 192 uz kvadraturu 192³ udio je također oko 86,6 %. U blizini samog maksimuma rez i kvadratura mogu promijeniti predznak vrlo male razlike.

Ranija usporedba prosječnih **nenormiranih** članova $mP$ i $m\nu(A+Q)$ na jednako dugim intervalima dala je −2,85 % i +7,97 % za intervale duljine 0,08 s obje strane 0,68. Kad duljinu mijenjamo od 0,02 do 0,12, smjer tih promjena ostaje isti, a iznosi na rezu 256 variraju od −1,12 % do −2,85 % i od +3,26 % do +7,97 %. Dvije usporedbe odgovaraju na različita pitanja.

### Numeričke provjere

- Fizički rez je $\max_i|q_i|<N/3$ za valni vektor $q$ na invarijantnoj rešetki početnog polja iz [DECAY02](../evidence/VORTEX-DECAY02/lattice02.py). Derivacije su spektralne, a dinamika koristi projekciju na solenoidalni dio i RK4. Gušća fazna kvadratura ne dodaje dinamičke modove.
- Obrađene su četiri grane na rezovima 192 i 256 s korakom 0,005. Na 192 sve četiri ponovljene su s korakom 0,0025 nakon ponovnog starta, uz izlaz svakih 0,005. Najveća apsolutna promjena $F_{20}$ u zajedničkim uzorcima pri prepolovljenju koraka manja je od $8{,}8\cdot10^{-13}$. Razlika uzorkovanih maksimuma $F_{20}$ između rezova iznosi do 0,43 %. To su provjere osjetljivosti, bez certificirane pogreške kontinuuma.
- [Sažetak i raspodjela pogrešaka](../evidence/VORTEX-DECAY06/audit06.json) · [Svih 396 redaka](../evidence/VORTEX-DECAY06/restart06.csv) · [Simbolički račun](../evidence/VORTEX-DECAY06/gauss06.py).

## 3. Egzaktan par glatkih početnih polja na cijelom prostoru

Odavde koristimo $\mathbb R^3$, fizičke prostorne integrale i nedimenzionalizirane varijable. Definiramo $s=x^2+y^2$, $q=s+z^2$ i

$$
U=e^{-q}\left(-y-\tfrac14 x(1-2z^2),\
x-\tfrac14 y(1-2z^2),\
\tfrac12 z(1-s)\right).
$$

To je glatko, brzo opadajuće osnosimetrično polje s kružnom komponentom. Izravno je $\operatorname{div}U=0$. Za $\Omega=\nabla\times U$ dobivamo

$$
\frac{|\Omega|^2}{4}=e^{-2q}
\left[(1-s)^2+sz^2\left(1+\frac{(7-2q)^2}{16}\right)\right].
$$

Maksimum iznosi točno 2 i postiže se samo u ishodištu. Naime $(1-s)^2+sz^2=1-2s+sq\le1+q^2$, $sz^2\le q^2/4$, a $(7-2q)^2\le49+4q^2$. Zagrada je stoga najviše $1+(113/64)q^2+q^4/16$, strogo manje od $e^{2q}$ za $q>0$ usporedbom Taylorovih koeficijenata.

Za $\sigma=\pm1$ i $\lambda>0$ zadajmo početna polja

$$
u_0^{\sigma,\lambda}(x)=\sigma\lambda^{3/2} U(\lambda x).
$$

Ovo je promjena početnih podataka uz fiksnu energiju, različita od uobičajenog skaliranja već riješene NS putanje. Oba predznaka imaju istu točkastu veličinu brzine, vrtložnosti i gradijenata vrtložnosti, iste površine svih razina i istu disipaciju energije. Pritom je $E=\frac12\int |u|^2$ neovisan o $\lambda$.

### Točna stopa vrha

U ishodištu je $U=0$, $\Omega=2e_3$, $\Delta\Omega=-20e_3$, $\partial_z U_3=1/2$. Za desnu derivaciju najveće vrtložnosti na početku vrijedi

$$
\boxed{
\left.\frac{d}{dt}\log\|\omega(t)\|_\infty\right|_{0+}
=\sigma\frac{\lambda^{5/2}}{2}-10\nu\lambda^2 .
}
$$

To slijedi iz jednadžbe za $\rho$ u jedinstvenom maksimumu. Glatkoća i opadanje osiguravaju da se kratkovremeni maksimumi zadržavaju u kompaktnom susjedstvu početnog. Za $\sqrt\lambda>20\nu$ pozitivna grana raste i negativna pada. Viskozna stopa može biti proizvoljno velika, a omjer pozitivnog rastezanja i viskoznog gubitka u središtu iznosi $\sqrt\lambda/(20\nu)$.

### Raste li istodobno ukupna enstrofija?

Pišimo $Y=\int|\omega|^2$, $X=\int|\nabla\omega|^2$, $\Pi=\int\omega^\top S\omega$. Za temeljno polje $U$ točno je

$$
E_U=\frac{71}{256}(\pi/2)^{3/2},\qquad
Y_U=\frac{383}{128}(\pi/2)^{3/2},\qquad
X_U=\frac{2933}{128}(\pi/2)^{3/2},\qquad
\Pi_U=-\frac1{54}(\pi/3)^{3/2}.
$$

Sve su vrijednosti izračunane širenjem polinoma i integracijom Gaussovih momenata te neovisno provjerene Gauss–Hermiteovom kvadraturom. [Koeficijenti i kontrole](../evidence/VORTEX-DECAY06/gauss06.json).

Budući da je $\tfrac12Y'=\Pi-\nu X$, na početku vrijedi

$$
\tfrac12Y'(0)=\sigma\lambda^{9/2}\Pi_U-\nu\lambda^4 X_U .
$$

Za $\nu=0{,}01$ i $\lambda=1024$ dobivamo sljedeće znakove.

| Polje | Najveća vrtložnost | Ukupna enstrofija | Kinetička energija |
|---|---|---|---|
| $+\lambda^{3/2}U(\lambda x)$ | raste | pada | pada |
| $-\lambda^{3/2}U(\lambda x)$ | pada | raste | pada |

Na negativnoj grani početni $Y'$ pozitivan je već za $\lambda>(\nu X_U/|\Pi_U|)^2\simeq516{,}73$ pri navedenoj viskoznosti. Početna geometrija iznosa vrtložnosti sama ne određuje čak ni predznak dviju promatranih stopa.

### Rezultat vrijedi na kratkom intervalu i za koncentraciju

Preciznije, za dovoljno visok **relativni** osnovni prag $k_*<2$ postoje $s_0,c_0>0$ neovisni o dovoljno velikom $\lambda$ takvi da za $k_\lambda=\lambda^{5/2}k_*$ i $0\le t\le s_0\lambda^{-5/2}$ vrijedi

$$
\sigma\log\frac{F_{k_\lambda}(t)}{F_{k_\lambda}(0)}
\ge c_0\lambda^{5/2} t.
$$

**Dokaz.** Pišemo $u(x,t)=\lambda^{3/2}v(\lambda x,\tau)$, $\tau=\lambda^{5/2}t$. Tada $v$ rješava NS iz podataka $\sigma U$ s efektivnom viskoznošću $\mu=\nu/\sqrt\lambda$. Za $0<\mu\le1/40$ postoji zajednički interval glatkoće s uniformnom ogradom u $H^7$. Zaista, deriviramo do sedmog reda, testiramo istim derivacijama i koristimo nestlačivost za vodeći transport i tlak. Standardna procjena komutatora daje

$$
\tfrac12(\|v\|_{H^7}^2)' +\mu\|\nabla v\|_{H^7}^2
\le C\|\nabla v\|_\infty\|v\|_{H^7}^2\le C'\|v\|_{H^7}^3.
$$

To daje zajedničko lokalno vrijeme po lokalnoj teoriji. Projektirana jednadžba ujedno jednoliko ograničava $\partial_\tau v$ u $H^5$. Stoga je $v$ jednoliko blizu $\sigma U$ u $C^3$ za dovoljno malo $\tau$.

Neka je $r=|\nabla\times v|$. U ishodištu na početku vrijedi $\sigma\partial_\tau r=1-20\sigma\mu\ge1/2$. Iz eksplicitne jednadžbe za $r$ i uniformne blizine u $C^3$ dobivamo $\sigma\partial_\tau r\ge c>0$ u jednoj maloj kugli za obje grane. Zbog strogog maksimuma i opadanja možemo izabrati $k_*<2$ toliko blizu 2 da $\{r>k_*\}$ ostane u toj kugli. Smanjimo zajedničko vrijeme tako da je taj skup neprazan i $\|r\|_\infty\le3$.

Za unutarnji maksimizator $H$ koncentracije u skaliranim koordinatama imamo $\sigma\partial_\tau D(H,\tau)\ge c|\{r>H\}|$. Kako je $D=(H-k_*)|\{r>H\}|$, dobivamo gotovo svuda $\sigma\partial_\tau\log F_{k_*}\ge c/(H-k_*)\ge c/3$. Integracija i $F_{k_\lambda}[u]=\lambda^2 F_{k_*}[v]$ daju tvrdnju.

Na istom intervalu gubitak energije je

$$
E(0)-E(s_0\lambda^{-5/2})
=\nu\lambda^{-1/2}\int_0^{s_0}\|\nabla\times v(\tau)\|_2^2\,d\tau
=O(\nu\lambda^{-1/2}).
$$

Dakle može se ostvariti fiksna relativna promjena koncentracije uz proizvoljno malen trošak energije u obitelji različitih glatkih rješenja. Interval se skraćuje. Ovaj rezultat ne gradi beskonačan niz takvih događaja unutar jednog rješenja i ne dokazuje singularnost.

## 4. Kako uvesti geometriju svih visokih razina u vremensku nejednakost

Radimo na $\mathbb R^3$ s glatkim brzo opadajućim početnim podacima, bez sile. Neka je $E_0=E(0)>0$, $Y>0$. Za bilo koji trenutačni prag $k>0$ definirajmo

$$
f=(\rho-k)_+,\quad Y_k=\int f^2,\quad
X_{*,k}=\int|\nabla f^\#|^2,\quad \chi_k=\frac{X_{*,k}}{X}.
$$

Ovdje je $f^\#$ radijalno padajuće preslagivanje istih volumena razina na $\mathbb R^3$. Zbog Pólya–Szegőove nejednakosti i $|\nabla\rho|\le|\nabla\omega|$ vrijedi $0\le\chi_k\le1$. Uvodimo potpisano rastezanje visokog dijela kroz omjer

$$
\beta_k=\frac{[\int f^2\alpha]_+}{\sqrt{Y/3}\,(\int f^4)^{1/2}}\in[0,1].
$$

Kad je nazivnik nula uzimamo $\beta_k=0$. Gornja ograda slijedi iz $|\alpha|\le\sqrt{2/3}|S|$ za simetričnu matricu traga nula i $\|S\|_2^2=Y/2$. Ova težina $f^2$ razlikuje se od $f\rho$ u DECAY05.

**Procjena koja zadržava geometriju.** Za radijalni $g=f^\#$ iz Cauchyjeve nejednakosti na $[r,\infty)$ s težinom $4\pi s^2$ dobivamo $g(r)^2\le X_{*,k}/(4\pi r)$. Ujedno integriranjem divergencije $x/|x|$ slijedi

$$
\int\frac{g^2}{|x|}=-\int g\,\frac{x}{|x|}\cdot\nabla g
\le\sqrt{Y_kX_{*,k}}.
$$

Prijelaz na $H^1$ slijedi aproksimacijom. Množenje prve ocjene s $g^2$ i integriranje daju

$$
\int f^4=\int g^4\le\frac{\sqrt{Y_k}\,X_{*,k}^{3/2}}{4\pi}.
$$

Iz $0\le\rho^2-f^2\le2k\rho$ i bilance enstrofije dolazi

$$
\tfrac12Y'\le\frac{2k}{\sqrt3}Y+
\frac{\beta_k}{\sqrt{12\pi}}Y^{1/2}Y_k^{1/4}\chi_k^{3/4}X^{3/4}-\nu X .
$$

Za $r=X/Y$ koristimo $\max_{r\ge0}(br^{3/4}-\nu r)=27b^4/(256\nu^3)$. Prema tome

$$
\boxed{(\log Y)'\le\frac{4k}{\sqrt3}
+\frac{3}{2048\pi^2}\,\beta_k^4\chi_k^3
\frac{Y\,Y_k}{\nu^3}.}
$$

To je procjena iz pune 3D jednadžbe. Parametar $k$ smije ovisiti o vremenu jer se ovdje derivira samo ukupni $Y$.

### Gdje točno ulazi površina?

Neka su za regularne razine $h>k$

$$
V_h=|\{\rho>h\}|,\quad J_h=\int_{\rho=h}1\,dS_x,\quad
I_h=\int_{\rho=h}|\nabla\rho|^{-1}\,dS_x,\quad
Q_h=\int_{\rho=h}|\nabla\rho|\,dS_x.
$$

Zapišimo $c=(36\pi)^{1/3}$ i $R_h=J_h/(c V_h^{2/3})\ge1$ za neprazne razine. Tada

$$
\boxed{
\chi_k=\frac1X\int_{k}^{\|\rho\|_\infty}\frac{c^2 V_h^{4/3}}{I_h}\,dh
\le \frac1X\int_{k}^{\|\rho\|_\infty}\frac{Q_h}{R_h^2}\,dh\le1 .}
$$

Na regularnoj razini vrijedi $-V_h'=I_h$ i ista raspodjela vrijedi za radijalno preslagivanje uz pomak $k$. Na presloženoj sferi gradijent je konstantnog iznosa, pa je koarealni doprinos upravo kvadrat površine sfere podijeljen s $I_h$. Regularne pozitivne razine dovoljne su gotovo svuda po Sardovu teoremu i koarealnoj formuli. Na originalnoj razini $J_h^2\le I_hQ_h$. Posljednja nejednakost slijedi iz $\int Q_h\,dh\le X$.

Time se izbjegava zaključivanje o svim razinama iz jedne velike površine. Primjerice, ako na danoj razini svaki povezani dio nadpragovnog skupa ima najviše $1/N$ ukupnog volumena te razine, zbroj izoperimetrijskih ograda za dijelove daje $R_h\ge N^{1/3}$. Ako takva ograda vrijedi na gotovo svim razinama iznad $k$, onda je $\chi_k^3\le N^{-2}$. U općem slučaju relevantan je ponderirani integral. Za taj zaključak ne pretpostavljamo da je broj dijelova u stvarnom toku velik.

## 5. Dovoljan uvjet samo u trenucima rekorda

Izaberimo $k(t)=\nu Y(t)/E_0$, $Y_*=\nu^4/E_0$ i $\sigma(t)=(E_0-E(t))/E_0$. Bilanca energije daje $d\sigma/dt=\nu Y/E_0=k$ i $0\le\sigma\le1$. Prag ima jedinicu stope, a $Y_*$ istu dimenziju kao $Y$. Sada je

$$
\frac{d\log Y}{d\sigma}\le\frac4{\sqrt3}
+\frac3{2048\pi^2}\,
\underbrace{\beta_k^4\chi_k^3\frac{Y_k}{Y_*}}_{\mathcal B(t)}.
$$

**Uvjet za nastavak.** Na konačnom vremenskom intervalu bilo bi dovoljno pokazati da postoji konačan $C$ takav da gotovo svuda kada $Y$ raste na dotad najvećoj vrijednosti i $Y\ge Y_*$ vrijedi

$$
\boxed{
\mathcal B(t)\le C\big[1+\log(Y(t)/Y_*)\big].}
$$

Za dokaz stavimo $W(t)=1+\log(\max(Y_*,\max_{0\le r\le t}Y(r))/Y_*)$. Na svakom kompaktnom podintervalu $W$ je apsolutno neprekidna. Derivacija je nula osim kada rastući $Y$ dostiže tekući maksimum iznad $Y_*$. Na tom dijelu $W'\le(4/\sqrt3+3C/(2048\pi^2))W\,\sigma'$. Gronwall i $\sigma\le1$ daju uniformno omeđen $W$, zatim omeđen $Y$ i nastavak po lokalnoj teoriji u $H^1$.

Prema tome mogući slom zahtijeva neomeđen omjer $\mathcal B/(1+\log(Y/Y_*))$ tijekom stvarnog rasta rekorda. U dokaz se može umjesto $\chi_k$ umetnuti njegova gornja ograda pomoću površina. Isti dokaz dopušta općenitiju desnu stranu $C\Phi(W)$ kada je $\Phi$ pozitivna, neopadajuća, $\Phi\ge1$ i $\int_1^\infty dw/\Phi(w)=\infty$.

**Otvoreno.** Nismo dokazali prikazanu ogradu duž proizvoljnog rješenja. Energija ograničava ukupno trajanje u varijabli $\sigma$, ali ne daje traženu kontrolu $\mathcal B$. Kratki rast u odjeljku 3 pokazuje zašto treba kontrolirati opetovane rekordne intervale jedne putanje. Usporedba dvaju presjeka na torusu ne procjenjuje integral po svim razinama u $\mathbb R^3$.

[Odvojena analiza spektralnih pojaseva](SHELL-CONSERVATION01.md) također ispituje ograničenja trenutačnih procjena. Njezinu radijalnu varijancu u Fourierovu prostoru ne poistovjećujemo s radijalnim preslagivanjem iznosa vrtložnosti u fizičkom prostoru.

**Matematička podloga.** A. Burchard, [A Short Course on Rearrangement Inequalities](https://www.math.toronto.edu/almut/rearrange.pdf), za preslagivanje, izoperimetriju i koarealnu formulu. T. Tao, [Localisation and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/abs/1108.1165), za okvir lokalne teorije i nastavka. Primjer i procjene izloženi su radi provjere, bez tvrdnje o bibliografskom prvenstvu ili neovisnoj recenziji.
