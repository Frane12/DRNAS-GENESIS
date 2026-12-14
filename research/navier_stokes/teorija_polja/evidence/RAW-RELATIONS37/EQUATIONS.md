# DRNAS CORE · Jednadžbe i relacije

**Pitanje.** Što se može izračunati iz ukupne energije, što traži podatak o obliku toka, a što se može ograničiti i kada poznajemo samo približnu putanju?

Sve točne relacije vrijede na glatkom intervalu nestlačivog toka bez vanjske sile, uz konstantnu $\nu>0$. Na torusu $[0,2\pi]^3$ koristimo nultu sredinu i prostorni prosjek. Na $\mathbb R^3$ tražimo dovoljan pad i konačnost upotrijebljenih normi. Posebne brojčane ograde u [drugom dijelu](BOUNDS.md) odnose se na normirani torus.

## 1. Iznos brzine i oblik polja

Neka su $C=\operatorname{curl}$, $A=C^2=-\Delta$ na solenoidalnim poljima i $\mathbb P$ Lerayeva projekcija. Iz $u_t+(u\cdot\nabla)u=-\nabla p+\nu\Delta u$, $\nabla\cdot u=0$ dobivamo

$$
u_t=N(u)-\nu Au,\qquad
N(u)=\mathbb P(u\times Cu)=-\mathbb P((u\cdot\nabla)u).
$$

Tlak je sadržan u projekciji. Lokalno je $-\Delta p=\operatorname{tr}((\nabla u)^2)$. Za $\omega=Cu$ i $S=\operatorname{sym}\nabla u$ vrijedi $D_t\omega=S\omega+\nu\Delta\omega$. Stoga je $P=\langle Au,N(u)\rangle=\int\omega^\top S\omega$ proizvodnja enstrofije istezanjem vrtloga, s predznakom.

Za $m=\|u\|_2^2>0$ definirajmo $w=u/\sqrt m$ i $\rho=\langle w,Aw\rangle$. Vrijedi $\|w\|_2=1$. Iz $\langle u,N(u)\rangle=0$ i kvadratnosti $N$ odmah slijedi ekvivalentni sustav

$$
\boxed{\dot m=-2\nu\rho m,\qquad
\partial_t w=\sqrt m\,N(w)-\nu(A-\rho I)w.}
$$

Prva jednadžba odvaja opadanje iznosa. Druga zadržava smjerove, faze i prostornu strukturu. Njezina je desna strana okomita na $w$ pa čuva jediničnu normu. Obratno, deriviranjem $u=\sqrt m\,w$ dobivamo punu jednadžbu. Nulto polje je zasebno rješenje. Ovdje je $w$ i dalje vektorsko polje s beskonačno mnogo stupnjeva slobode.

### Jedna relacija za sve homogene veličine

Neka je $F$ diferencijabilan funkcional homogen stupnja $d$, s fiksnim parametrima. Tada vrijedi

$$
\frac{d}{dt}\left[m^{d/2}F(w)\right]
=m^{d/2}\left(\sqrt m\,DF(w)[N(w)]-\nu DF(w)[Aw]\right).
$$

U derivaciji $F(w)$ pojavljuje se još $d\nu\rho F(w)$ jer je $DF(w)[w]=dF(w)$. Taj član se poništava s derivacijom faktora $m^{d/2}$. To objašnjava zašto redovi veličina rastu za jedan u nelinearnom dijelu.

| Veličina uz fiksni rez ili filtar | Stupanj | Stupanj nelinearnog doprinosa |
|---|---:|---:|
| Energija, enstrofija, helicnost, kvadratna mjera paketa | 2 | 3 |
| Proizvodnja P | 3 | 4 |
| Gramova determinanta drugog reda | 4 | 5 |
| Potpisani izvor Gramove determinante | 5 | 6 |

Stupanj nelinearnog doprinosa označava strukturu prije mogućeg poništavanja. Kod energije i ukupne helicnosti taj doprinos iščezava.

## 2. Jedna bilanca za svaku spektralnu težinu

Za fiksan samoadjungiran množitelj $B=f(C)$ definirajmo $\mu_B=\langle w,Bw\rangle$. Deriviranjem dobivamo

$$
\frac12\dot\mu_B=\sqrt m\,\langle Bw,N(w)\rangle
-\nu\left(\langle Bw,Aw\rangle-\mu_B\rho\right).
$$

Za $U_B=m\mu_B/2$ to je $U_B'=\langle Bu,N(u)\rangle-\nu\langle Bu,Au\rangle$. Izbor $I$ daje energiju, $A$ enstrofiju, $C$ polovicu helicnosti, $A(A+K^2I)^{-1}$ filtriranu energiju, $A^{3/2}(A+K^2I)^{-1}$ kritičnu mjeru, a ortogonalni spektralni projektor energiju paketa. Pri promjenjivom filtru treba dodati $\langle w,\dot B w\rangle/2$ na desnu stranu prve jednadžbe kad derivacija postoji.

Neka su

$$
E=m/2,\quad Z=\|\omega\|_2^2/2,\quad J=\|Au\|_2^2,\quad
\rho=Z/E,\quad W=J/m-\rho^2=\|(A-\rho I)w\|_2^2.
$$

Veličina $\rho$ je energijom ponderirana sredina $|k|^2$, dok je $W$ varijanca tih vrijednosti. Vrijede tri povezane bilance

$$
\boxed{E'=-2\nu Z,\qquad Z'=P-\nu J,\qquad
\rho'=2(P/m-\nu W).}
$$

Dakle, $\rho$ raste kada $P>\nu mW$. Za rast $Z$ potreban je viši prag $P>\nu m(W+\rho^2)$. Razlika pragova iznosi $\nu m\rho^2$. Jednakost na svakom pragu daje nultu odgovarajuću derivaciju.

| Trenutačni položaj proizvodnje | Smjer srednjeg kvadrata valnog broja | Smjer enstrofije |
|---|---|---|
| $P<\nu mW$ | Pada | Pada |
| $\nu mW<P<\nu J$ | Raste | Pada |
| $P>\nu J$ | Raste | Raste |

Pri $\rho$ koja raste, energijski prosjek prelazi prema višim kvadratima valnog broja. Iz toga se ne čita smjer rada svakog pojedinog paketa. Na nenultom toku u našim uvjetima energija pada u sva tri slučaja.

## 3. Što još treba znati o fazama

Na torusu uzmimo

$$
u_\varepsilon(x,y,z)=
(\sin z,\ \sin x,\ \sin y-\varepsilon\sin(x+y)),\qquad \varepsilon=\pm1.
$$

Oba su polja solenoidalna. Razlikuju se za predznak jednog vala. U oba je $E=1$, $Z=5/4$, $J=7/2$, $\rho=5/4$, $W=3/16$, helicnost je nula, a $\|N(u)\|_2^2=7/6$. Svaka Fourierova energija se podudara.

Samo val na $k=(1,1,0)$ ima $|k|^2=2$. Zato je $P=\langle(A-I)u,N(u)\rangle$. Treća komponenta konvekcije sadrži $\sin x\cos y$, čiji dio na tom valu ima amplitudu $1/2$. Negativni predznak u $N$ i prosjek kvadrata sinusa daju **$P=\varepsilon/4$**.

| Viskoznost | Predznak ε | P | Z′ | ρ′ |
|---|---:|---:|---:|---:|
| 1/4 | +1 | 1/4 | −5/8 | 5/32 |
| 1/4 | −1 | −1/4 | −9/8 | −11/32 |
| 1/16 | +1 | 1/4 | 1/32 | 29/128 |
| 1/16 | −1 | −1/4 | −15/32 | −35/128 |

Ovaj primjer isključuje zatvaranje koje bi iz samih modalnih energija, helicnosti i norme nelinearne sile jednoznačno odredilo smjer promjene $\rho$. Predznake određuje i međusobna faza valova.

Kad je $Au_0=s_0u_0$, istodobno su $P=W=\rho'=0$. Tada $W'=0$ i $\rho''=2P'/m$ u početnom trenutku. Iz $P=\langle(A-s_0I)u,N(u)\rangle$ dobivamo $P'(0)=\langle(A-s_0I)N(u_0),N(u_0)\rangle$. Ponovljena dva primjera na ljusci $s_0=5$ daju $P'(0)=-2039/336$ i $30217/336$. Ista logika o smjeru sada djeluje na idućoj derivaciji.

## 4. Gramova projekcija određuje dostupni dio sile

Za cijelo polje stavimo $\eta=\langle w,Cw\rangle$, $U=\rho-\eta^2$, $B_c=\langle Cw,Aw\rangle-\eta\rho$. Iz $\langle Cu,N(u)\rangle=0$ slijedi

$$
\eta'=-2\nu B_c,\qquad U'=\rho'+4\nu\eta B_c.
$$

Za $z=(C-\eta I)u$, $R=(A-\rho I)u$ uzimamo $\beta=B_c/U$ kad je $U>0$ i $\beta=0$ kad je $U=0$. Tada $y=R-\beta z$ zadovoljava $y\perp u,Cu$, $\|y\|^2=m(W-\beta B_c)$ i $P=\langle y,N(u)\rangle$. Kad $U=0$ imamo $Cu=\eta u$, pa je $N(u)=0$.

Dovršenje kvadrata daje egzaktni oblik iste bilance

$$
2\nu m\rho'=\|N(u)\|_2^2-\|N(u)-2\nu y\|_2^2-4\nu^2m\beta B_c.
$$

Vidi se i orijentacija sile prema $y$ i nenegativni gubitak $4\nu^2m\beta B_c$. Ova formula ima istu informaciju kao bilanca za $\rho'$.

### Rez uvodi razmjenu

Za fiksni visoki sektor $v=\Pi_{>L}u$ sada pišemo $M=\|v\|^2$, $H=\langle v,Cv\rangle$, $D=\|Cv\|^2$, $Y=MD-H^2$, $G=(MA-2HC+DI)v$. Tada

$$
\frac12Y'+\nu(D^2+M\|Av\|^2-2H\langle Cv,Av\rangle)
=\langle G,N(u)\rangle.
$$

Desna strana jednaka je $M\langle Av,N(v)\rangle+\langle G,N(u)-N(v)\rangle$. Prvi član opisuje unutarnju proizvodnju, drugi razmjenu s preostalim poljem. Kad je $M=0$, polinomski oblik i dalje vrijedi.

### Veza s vremenskom integracijom izvora

Za homogeni izvor petog stupnja $F$ iz [GRAM-SIGNED-CLOCK35](https://github.com/Frane12/DRNAS-GENESIS/blob/7184676c6f05021d16bbe95ba7a9d076a93add79/research/navier_stokes/teorija_polja/findings/RAW-GRAM-SIGNED-CLOCK35.md) uz fiksne rezove definirajmo $H_a=e^{-\nu aA}$ i $\Phi_\ell(w)=\int_0^\ell F(H_a w)\,da$ za fiksni $\ell$. Primjenom pravila iz prvog dijela dobivamo

$$
\frac{d}{dt}\left[m^{5/2}\Phi_\ell(w)\right]
=m^{5/2}\big[F(H_\ell w)-F(w)\big]+m^3D\Phi_\ell(w)[N(w)] .
$$

Član s $5\nu\rho$ točno se poništava. U šestom stupnju ostaje derivacija po punoj nelinearnoj sili. Ovo je analitička veza s odvojenom granom. Univerzalna ograda te derivacije ostaje otvorena.

## Što je provjereno izračunom

[identities.py](identities.py) uspoređuje uređenu konvoluciju konvekcije i zasebno $u\times Cu$ nakon projekcije, koristeći racionalne koeficijente i sve izlazne modove. Uključuje 12 početnih polja HOLDOUT33, 12 testnih perturbacija, četiri slučaja iz tablice, dva polja na jednoj ljusci i jedno Beltramijevo polje. Perturbacije su zasebna testna stanja. Na njima se ne tvrdi vremenska točnost. Provjereni su i odziv filtra, Gramova bilanca s razmjenom i dovršenje kvadrata. Relacija s toplinskim polugrupama prikazana je izvodom. U ovom pokusu nema novog numeričkog testa na $\mathbb R^3$.
