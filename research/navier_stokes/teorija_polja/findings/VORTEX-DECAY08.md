# VORTEX-DECAY08 · Mogu li se brza udvostručenja enstrofije održati?

14. prosinca 2026. · [DECAY07](VORTEX-DECAY07.md) · [Bilance, spektralna procjena i 3D pokus](VORTEX-DECAY08-CHECKS.md) · [Reprodukcija](../evidence/VORTEX-DECAY08/)

**Rezultat za stručnu provjeru.** Iz lokalne jednadžbe vrtložnosti izvodimo koliko volumena mora ostati iznad nižeg praga nakon određenog vremena. Iz toga i Sereginova teorema slijedi uvjetna lema za jednu putanju na cijelom prostoru. Uvjet dopušta da raspodjela vrtložnosti mijenja oblik, da se jezgre pomiču i da između rekorda postoje padovi. Nije dokazana bezuvjetna globalna regularnost.

## 1. Tvrdnja

Radimo na $\mathbb R^3$ bez vanjske sile, uz $\nu>0$, s netrivijalnim bezdivergentnim početnim podacima iz $C_c^\infty$. Uzimamo glatko rješenje do mogućeg prvog konačnog singularnog vremena $T$, u okviru energetskog rješenja. Pišimo

$$
\omega=\nabla\times u,\quad \rho=|\omega|,\quad S=\tfrac12(\nabla u+\nabla u^\top),\quad
E=\tfrac12\int |u|^2,\quad Y=\int\rho^2,\quad X=\int|\nabla\omega|^2,\quad P=\int\omega\cdot S\omega.
$$

Uvedimo stopu $a$, vrijeme $\tau$ i dvije bezdimenzijske veličine $\eta,d_\nu$,

$$
a=(X^3/Y)^{1/4},\qquad \tau(t)=\int_0^t a(r)\,dr,\qquad
\eta=\frac{P}{Ya},\qquad d_\nu=\frac{\nu X}{Ya}.
$$

Veličina $a$ ima jedinicu inverznog vremena. Ako je $\ell=\sqrt{Y/X}$, tada $a^2=Y/\ell^3$. Dakle, $a$ je jakost vrtložnosti koju bi imala jednolika raspodjela cijele enstrofije na volumenu $\ell^3$. Veličina $\eta$ mjeri proizvodnju s predznakom prema skali $(YX)^{3/4}$. To nije omjer $P/(\nu X)$.

Za fiksan prag $h\ge0$ pratimo jedan moment raspodjele

$$
F_h(t)=\int_{\{\rho>h\}}\rho^{6/5}\,dx,\qquad
\Phi_h(t)=\frac{a(t)^{4/5}}{Y(t)}F_h(t).
$$

Moment $\Phi_0$ ostaje nepromijenjen kad se isto prostorno polje samo jednoliko pojača i prostorno skalira. U odnosu na $Y$, moment reda $6/5$ osjetljiviji je na veći volumen slabije vrtložnosti. Prag $h$ dopušta zanemarivanje dijela slabog pozadinskog polja.

**Lema o uzastopnim rekordima.** Za $t_j$ uzmimo prvo vrijeme dostizanja $Y(t_j)=2^jY(0)$ i označimo $\Delta\tau_j=\int_{t_j}^{t_{j+1}} a\,dt$. Ako postoji prvi konačni slom u $T$, tada za svaki fiksan $h\ge0$ vrijedi barem jedna mogućnost

$$
\boxed{\limsup_{t\uparrow T}\Phi_h(t)=\infty
\quad\text{ili}\quad
\limsup_{j\to\infty}\Delta\tau_j=\infty.}
$$

Ako je $\Phi_h$ omeđen pri kraju intervala, na nekom podnizu udvostručenja vrijedi i

$$
\frac1{\Delta\tau_j}\int_{\tau(t_j)}^{\tau(t_{j+1})}\eta\,d\tau\longrightarrow0.
$$

Točno značenje je usporavanje u vremenu $\tau$. Fizičko vrijeme između rekorda može se skraćivati. Ako je $\Phi_h$ neomeđen, zaključak o usporavanju ne slijedi iz ove leme.

**Jači oblik.** Uz omeđen $\Phi_h$ i pretpostavljeni konačni slom ne postoje konstante $c>0$, $B\ge0$ takve da na svim dovoljno kasnim intervalima vrijedi

$$
\int_{\tau(s)}^{\tau(t)}\eta\,d\tau
\ \ge\ c\,[\tau(t)-\tau(s)]-B. \tag{1}
$$

Fiksni $B$ dopušta kratke prekide. U posebnom slučaju isključena je trajna donja ograda $P\ge c(YX)^{3/4}$ uz omeđen $\Phi_h$.

## 2. Što ostaje od ranijeg naleta

**Lokalna procjena.** Neka je $G$ bilo koji mjerljiv skup volumena $0<V<\infty$ na kojem je u trenutku $s$ vrijedilo $\rho(s)\ge A>0$. Za $t>s$ definirajmo

$$
J=\frac1{\sqrt{2V}}\int_s^t\sqrt{Y(r)}\,dr,\qquad
H=\frac{\nu}{b^2 V}\int_s^t X(r)\,dr .
$$

Za bilo koju unaprijed izabranu granicu $J_*\ge0$ stavimo

$$
\delta=\frac1{8(1+J_*)},\qquad b=Ae^{-1/(2\delta)}.
$$

Tada vrijedi

$$
\boxed{J\le J_*,\quad H\le\tfrac18\quad\Longrightarrow\quad
|\{x:\rho(x,t)\ge b\}|\ge V/3.} \tag{2}
$$

Prag $b$ može biti vrlo nizak. Prednost je što ne ovisi o broju kasnijih vrhova ako su obje integrirane veličine pod kontrolom.

**Dokaz.** Definirajmo oznaku fluida s difuzijom, rješenje skalarne jednadžbe

$$
(\partial_r+u\cdot\nabla)\theta=\nu\Delta\theta,\qquad
\theta(s)=\mathbf1_G .
$$

Maksimalni princip, očuvanje integrala i množenje s $\theta$ daju $0\le\theta\le1$, $\int\theta=V$, $\|\theta\|_2^2\le V$ i $\nu\int_s^t\|\nabla\theta\|_2^2\,dr\le V/2$. Radimo na kompaktnom glatkom vremenskom intervalu. Indikator se može aproksimirati glatkim podacima u $L^1\cap L^2$ s vrijednostima u $[0,1]$. Integracije po dijelovima na cijelom prostoru opravdavaju se odsijecanjem i prolazom na limes. Oznaka je raspršena viskoznošću, pa zaključak ne tvrdi da ista vrtložna linija preživljava.

Uzmimo glatku funkciju na vektorima

$$
f(z)=1-(1+|z|^2/b^2)^{-\delta}.
$$

Vrijedi $0\le f\le1$, $|Df(z)|\,|z|\le2\delta$, $|Df|\le\delta/b$ i $D^2f\preceq(2\delta/b^2)I$. Posljednja je ograda jednostrana, jer je drugi član u Hessianu negativno semidefinitan. Iz

$$
(\partial_r+u\cdot\nabla)\omega=S\omega+\nu\Delta\omega
$$

i pravila za složenu funkciju slijedi

$$
\frac{d}{dr}\int\theta f(\omega)
=\int\theta Df(\omega)\cdot S\omega
-\nu\sum_i\int\theta D^2f(\omega)[\partial_i\omega,\partial_i\omega]
-2\nu\int\nabla\theta\cdot\nabla f(\omega).
$$

Oba difuzijska člana moraju ostati. Nakon integriranja i dijeljenja s $V$, gubici su redom najviše $2\delta J$, $2\delta H$ i $\sqrt2\delta\sqrt H$. Za prvi koristimo $\|S\|_2^2=Y/2$, za zadnji Cauchy–Schwarz u prostoru i vremenu s gornjom ogradom za $\nabla\theta$. U početku je $f\ge1-e^{-1}$ na $G$, a na završnom dijelu $\rho<b$ vrijedi $f\le\delta\log2$. Stoga

$$
\frac1V\int_{\{\rho(t)\ge b\}}\theta(t)
\ge 1-e^{-1}-\delta(2J+2H+\sqrt{2H}+\log2)
>\frac35-\frac14>\frac13.
$$

Kako je $\theta\le1$, slijedi (2). Ova procjena vrijedi i bez pretpostavki o budućim rekordima.

## 3. Posljedice pretpostavljenog sloma uz omeđen profil

Pretpostavimo radi kontradikcije prvi konačni slom i $\Phi_h\le M$ za sva dovoljno kasna vremena, uz $M\ge1$. Izravne bilance daju

$$
E'=-\nu Y,\qquad \tfrac12Y'=P-\nu X,\qquad
\frac{d\log Y}{d\tau}=2(\eta-d_\nu).
\tag{3}
$$

Po lokalnoj teoriji u $H^1$ vrijedi $Y(t)\to\infty$ kad $t\uparrow T$. Hölder, Soboljevljeva nejednakost i interpolacija daju $|P|\le\|S\|_2\|\omega\|_4^2\le C(YX)^{3/4}$. Dakle je $|\eta|\le C$ i $\tau(t)\to\infty$.

**Slaba pozadina.** Iz jednadžbe vrtložnosti i konveksne regularizacije $\sqrt{\rho^2+\varepsilon^2}-\varepsilon$ dobivamo

$$
\|\omega(t)\|_1\le\|\omega(0)\|_1+\int_0^t\|S\|_2\|\omega\|_2\,dr
\le\|\omega(0)\|_1+\frac{E(0)}{\sqrt2\,\nu}=C_1.
$$

Za fiksni $\varepsilon$ regularizacija je integrabilna po ogradi s $\rho^2/(2\varepsilon)$, a konveksnost daje povoljan predznak difuzije. Zatim pustimo $\varepsilon\downarrow0$.

**Zašto je gubitak po jedinici vremena $\tau$ malen.** Koristimo Sereginov teorem 1.1 za navedene podatke na $\mathbb R^3$. Prvi konačni slom zahtijeva $\|u(t)\|_3\to\infty$ po svim vremenima koja mu se približavaju. Iz Biot–Savartova zakona i Soboljevljeve nejednakosti slijedi $\|u\|_3\le C\|\omega\|_{3/2}$. Podijelimo integral na dvije razine i primijenimo Hölderovu nejednakost,

$$
\int\rho^{3/2}\le\sqrt h\,C_1+F_h^{5/8}Y^{3/8}
\le\sqrt h\,C_1+M^{5/8}Y a^{-1/2}.
$$

Zato je $Y/\sqrt a\to\infty$ i slijedi

$$
d_\nu=\nu(a/Y^2)^{1/3}\longrightarrow0. \tag{4}
$$

Ovo je jedini korak koji koristi Sereginov rezultat. Za rješenja za koja je (4) već zasebno poznato argument ga ne treba.

**Početni volumen.** Uvedimo $Q=a/Y^{5/4}=(X/Y^2)^{3/4}$. Iz $Y^2\le2EX$ dobivamo $Q\ge(2E(0))^{-3/4}>0$ i $a\to\infty$. Odaberimo $\gamma=(4M)^{-5/4}$. Za dovoljno kasne trenutke

$$
\int_{\rho<\gamma a}\rho^2
\le h C_1+(\gamma a)^{4/5} F_h\le Y/2.
$$

Skup $G_r=\{\rho(r)\ge\gamma a(r)\}$ nosi barem polovinu $Y$. Po Hölderu i Soboljevu $\int_{G_r}\rho^2\le |G_r|^{2/3}\|\omega\|_6^2\le C|G_r|^{2/3}X$. Postoji $\kappa>0$ takav da

$$
V_r=|G_r|\ge\kappa(Y/X)^{3/2}=\kappa Y(r)/a(r)^2. \tag{5}
$$

Svi su ti volumeni konačni po Čebiševljevoj nejednakosti.

## 4. Zašto je trajan pozitivan prosjek iz (1) nemoguć

Pretpostavimo sada i (1). U nastavku su $s,r,t$ fizička vremena, a za trajanje pišemo $\tau(t)-\tau(r)$. Iz (3), (4) i (1), nakon pomicanja početka tako da je $d_\nu\le c/2$, za svaka dva dovoljno kasna trenutka vrijedi

$$
c[\tau(t)-\tau(r)]-2B\ \le\
\log \frac{Y(t)}{Y(r)}
\ \le\ L[\tau(t)-\tau(r)],\qquad L=2\sup|\eta|. \tag{6}
$$

**Izbor početka.** Postoje proizvoljno kasni $s$ s $Q(t)\ge Q(s)/2$ za svaki $t\ge s$, $t<T$. Naime, na svakom kasnom poluotvorenom intervalu odaberemo točku s vrijednošću manjom od dvostrukog infimuma koji je strogo pozitivan. Ne zahtijevamo monotonost $Q$.

Promatramo blok $0\le\tau(t)-\tau(s)\le D$, gdje će konačan $D$ biti odabran na kraju. Za kasniji početak $r$ u tom bloku procjena (5) daje

$$
\begin{aligned}
J(r,t)
&\le \frac{a(r)}{\sqrt{2\kappa Y(r)}}\int_{\tau(r)}^{\tau(t)}
 \frac{\sqrt Y}{a}\,d\tau\\
&\le \frac{2 Q(r)}{\sqrt{2\kappa}\,Q(s)}
\int_0^\infty \exp(3B/2-3c z/4)\,dz
=J_0\,\frac{Q(r)}{Q(s)} .
\end{aligned} \tag{7}
$$

Ovdje je $\sqrt Y/a=Y^{-3/4}/Q$ i $J_0$ ne ovisi o $s$ ni o $D$. Za svaki fiksan $\beta>0$ uz $b=\beta a(r)$, iz (4)–(6) također slijedi

$$
H(r,t)=\frac{\int_{\tau(r)}^{\tau(t)} d_\nu\,Y\,d\tau}{b^2V_r}
\le\frac{D e^{LD}}{\kappa\beta^2}\sup_{v\ge s,\ v<T}d_\nu(v)
\longrightarrow0. \tag{8}
$$

Limes vrijedi uniformno za sve podintervale bloka fiksne duljine. Ne uzimamo limes po $D$ u toj ocjeni.

**Prva primjena (2).** Za $r=s$ koristimo $J_*=J_0$ i $\beta_0=\gamma\exp[-4(1+J_0)]$. Za dovoljno kasni $s$ je $H\le1/8$ i $\beta_0a(s)>h$. Za svaki $t$ u bloku (2) daje

$$
M Q(t)^{-4/5}\ge F_h(t)
\ge (\beta_0a(s))^{6/5}V_s/3
\ge C_0 Q(s)^{-4/5},\qquad C_0=\kappa\beta_0^{6/5}/3.
$$

Koristili smo $Y/a^{4/5}=Q^{-4/5}$. Zato kroz cijeli blok vrijedi

$$
Q(s)/2\le Q(t)\le KQ(s),\qquad K=\max\{1,(M/C_0)^{5/4}\}. \tag{9}
$$

**Druga primjena (2).** Sada (7) daje $J\le KJ_0$ za bilo koju početnu točku bloka. Postavimo $\beta_1=\gamma\exp[-4(1+KJ_0)]$. Po (8) možemo osigurati uvjet za $H$ istodobno za obje vrijednosti $\beta$. Iz (2) za svaki $r$ u bloku i kraj bloka $t_*$ slijedi

$$
|\{\rho(t_*)\ge \beta_1 a(r)\}|
\ge \kappa Y(r)/(3a(r)^2). \tag{10}
$$

Sve konstante $\kappa,J_0,\beta_0,K,\beta_1$ određene su prije odabira duljine bloka. Ne dobivaju lošije vrijednosti kad povećavamo taj unaprijed zadani konačni broj.

**Zbrajanje bez ponavljanja istog doprinosa.** Izaberimo $\Delta>0$ dovoljno velik da je $(2K)^{-1}\exp[5(c\Delta-2B)/4]\ge2$. Neka je $D=n\Delta$, $\tau(r_i)=\tau(s)+i\Delta$ za $0\le i<n$ i $\tau(t_*)=\tau(s)+D$. Po (6) i (9) pragovi $b_i=\beta_1a(r_i)$ zadovoljavaju $b_{i+1}\ge2 b_i$. Za dovoljno kasni $s$ svi su $b_i/2>h$. Za $p=6/5$ intervali $(b_i/2,b_i)$ međusobno su disjunktni. Integracijom po razinama na istom završnom polju dobivamo

$$
\begin{aligned}
F_h(t_*)&\ge\sum_{i=0}^{n-1}\int_{b_i/2}^{b_i}
 p z^{p-1}|\{\rho(t_*)>z\}|\,dz\\
&\ge(1-2^{-p})\sum_{i=0}^{n-1} b_i^p\,|\{\rho(t_*)\ge b_i\}|\\
&\ge n\,\frac{(1-2^{-p})\kappa\beta_1^p}{3K^{4/5}}\,Q(s)^{-4/5}.
\end{aligned}
$$

Istodobno je $F_h(t_*)\le M2^{4/5}Q(s)^{-4/5}$ po (9). Odaberemo konačan $n$ za koji je donja ograda strogo veća od gornje. Potom fiksiramo $D=n\Delta$ i tek tada biramo dovoljno kasni $s$ iz opisanog niza. Takav blok uvijek stane prije $T$ jer $\tau\to\infty$. Dobivamo kontradikciju. Time je dokazan jači oblik.

## 5. Povratak na udvostručenja iz DECAY07

Kad bi za sve dovoljno velike $j$ bilo $\Delta\tau_j\le D_0<\infty$, iz (3) i (4) slijedi da $\log Y$ ima omeđenu apsolutnu derivaciju po $\tau$ na kasnim vremenima, recimo s granicom $L_1$. Svaki potpuni interval između rekorda pridonosi točno $\log2$. Od proizvoljnog kasnog intervala odbacimo početni i završni nepotpuni dio ukupne duljine najviše $2D_0$. Preostaje barem $(\tau(t)-\tau(s))/D_0-2$ potpunih intervala. Stoga

$$
\log\frac{Y(t)}{Y(s)}
\ge \frac{\log2}{D_0}(\tau(t)-\tau(s))-2\log2-2L_1D_0 .
$$

Po $d_\nu\ge0$ i (3) to povlači (1), što smo isključili. Za podniz s $\Delta\tau_j\to\infty$ vrijedi točno

$$
\frac1{\Delta\tau_j}\int_{\tau(t_j)}^{\tau(t_{j+1})}\eta\,d\tau
=\frac{\log2}{2\Delta\tau_j}
+\frac1{\Delta\tau_j}\int_{\tau(t_j)}^{\tau(t_{j+1})} d_\nu\,d\tau
\longrightarrow0.
$$

Podniz se odnosi na jedno te isto rješenje. Nijedan podatak nije ponovno zadan između dva rekorda.

## 6. Granica dokaza

Jednostavan fizički slučaj koji lema isključuje jest stalno ponavljanje istog reskaliranog prostornog profila uz pozitivan donji prosjek normalizirane proizvodnje na svim dovoljno dugim intervalima u $\tau$. Proizvoljan oblik može se mijenjati s vremenom sve dok vrijedi ista ograda za $\Phi_h$. [Primjer s dvjema bilancama](VORTEX-DECAY08-CHECKS.md) pokazuje zašto je lokalna jednadžba u koraku (2) bitna.

Otvoreno je što isključuje slom ako $\Phi_h$ postane neomeđen za sve fiksne pragove ili ako se udvostručenja dovoljno uspore u $\tau$. Iz $\Delta\tau_j\to\infty$ na podnizu ne slijedi divergencija ukupnog fizičkog vremena $\int a^{-1}d\tau$. Također ne slijedi tražena divergencija $\sum 2^{-j}/\bar G_j$ iz DECAY07. U tom opsegu izvorna lema ostaje otvorena.

**Literatura.** G. Seregin, [A certain necessary condition of potential blow up for Navier-Stokes equations](https://arxiv.org/abs/1104.3615), teorem 1.1. T. Tao, [Localisation and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/abs/1108.1165), za lokalnu teoriju. P. Constantin, [Navier–Stokes equations and area of interfaces](https://collaborate.princeton.edu/en/publications/navier-stokes-equations-and-area-of-interfaces/), za pozadinu procjene u $L^1$. Izvod o oznaci fluida i zbrajanju razina ovdje je dan u cijelosti radi provjere. Ne tvrdi se bibliografsko prvenstvo ili neovisna recenzija.
