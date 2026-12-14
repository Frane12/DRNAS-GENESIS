# VORTEX-DECAY04 · Gasi li se isti dio fluida koji se ponovno pojača?

14. 12. 2026. · [Prethodni izvod](VORTEX-DECAY03.md) · [Podaci i kod](../evidence/VORTEX-DECAY04/) · [Ponoviti račun](../evidence/VORTEX-DECAY04/reproduce04.sh)

**Rezultat pokusa.** Između dva odabrana trenutka u istom periodičkom polju jedna skupina čestica gubi približno polovicu vrtložnosti, dok se drugoj vrtložnost poveća za oko tri četvrtine. U obje skupine rastezanje u tom intervalu u prosjeku pridonosi rastu. Razlika je u tome gdje i koliko dugo nadjačava viskoznost.

**Rezultat izvoda.** Vrh vrtložnosti može rasti dok se u istom trenutku smanjuje volumen iznad svakog fiksnog regularnog praga unutar raspona. Za nastavak na $\mathbb R^3$ izvodimo dovoljan uvjet na vremenski integral viška rastezanja. Ostaje dokazati njegovu konačnost za proizvoljne podatke.

![Dvije skupine prije i nakon odabira](../evidence/VORTEX-DECAY04/DECAY04.svg)

## 1. Ista čestica i isti prag mjere različite stvari

Za glatko nestlačivo polje bez vanjske sile upotrijebimo

$$
\partial_t u+(u\cdot\nabla)u=-\nabla p+\nu\Delta u,\qquad
\omega=\nabla\times u,\quad \rho=|\omega|,\quad \xi=\omega/\rho,\quad
\alpha=\xi^\top S\xi,\quad S=\tfrac12(\nabla u+\nabla u^\top).
$$

Na čestici $\dot X=u(X,t)$, dok je $\rho>0$, rotacija jednadžbe daje

$$
\frac{d}{dt}\log\rho(X,t)
=\alpha+\nu\frac{\xi\cdot\Delta\omega}{\rho}
=\alpha-\nu|\nabla\xi|^2+\nu\frac{\Delta\rho}{\rho}.
$$

Zadnji član može imati oba predznaka. Čak i pri $\alpha>0$ vrtložnost pada ako je $\nu(|\nabla\xi|^2-\Delta\rho/\rho)>\alpha$. Na intervalu vrijedi ista usporedba integrala, uz logaritam omjera krajnjih iznosa na lijevoj strani. Tlak utječe na evoluciju polja brzine i rastezanja, iako mu rotacija gradijenta iščezava.

Za isti skup početnih oznaka $A$ vrijedi $|X(A,t)|=|A|$. Volumen $V_h(t)=|\{x:\rho(x,t)>h\}|$ ovisi o tome koje su čestice trenutačno iznad praga. Na regularnoj razini, uz periodičnost ili dovoljno opadanje na beskonačnosti, vrijedi

$$
\frac{dV_h}{dt}
=\int_{\rho=h}\frac{\rho\alpha+\nu\xi\cdot\Delta\omega}{|\nabla\rho|}\,dS_x .
$$

Član prijenosa nestaje integracijom zbog $\operatorname{div}u=0$. Iznos normale u nazivniku pokazuje zašto vrlo brza promjena volumena može nastati i zbog plitkog profila na razini.

## 2. Egzaktan 3D primjer s rastom vrha i padom volumena

Na torusu stranice $2\pi$ uzmimo $\epsilon=1/10$, $\nu=1/100$ i početno polje iz [VORTEX-DECAY02](VORTEX-DECAY02.md),

$$
u_0=(\epsilon\sin z,\ \sin x,\ \sin(y-x)).
$$

Pišimo $a=\cos x$, $c=\cos(y-x)$ i $d=\cos z$. Tada je $\omega_0=(c,c+\epsilon d,a)$. U ishodištu je $\rho_0^2=3{,}21$, najveća moguća vrijednost. Ondje je $u_0=0$ i

$$
\left.\partial_t\log\rho(0,t)\right|_{t=0}
=\frac{1+3\epsilon-\nu[3+(1+\epsilon)(2+\epsilon)]}{2+(1+\epsilon)^2}
=\frac{12469}{32100}>0 .
$$

Stoga je vrh za sve dovoljno male pozitivne trenutke viši od početnog. Za ovo nije potrebna jedinstvenost točke maksimuma.

Istodobno translacija $(x,y,z)\mapsto(x+\pi,y,z+\pi)$ mijenja predznak $u_0$, $\omega_0$ i $S_0$. Čuva $\rho_0$ i $|\nabla\rho_0|$ pa se integral rastezanja u formuli za $V_h'(0)$ poništava. Nadalje,

$$
-\omega_0\cdot\Delta\omega_0
=4c^2+3\epsilon cd+\epsilon^2d^2+a^2
=(2c+3\epsilon d/4)^2+7\epsilon^2 d^2/16+a^2 .
$$

Izraz je strogo pozitivan za $\rho_0>0$. Kao kvadratna forma u $c,c+\epsilon d,a$ ima najmanju svojstvenu vrijednost $\kappa=(3-\sqrt2)/2$. Za svaki fiksni regularni $0<h<\sqrt{3{,}21}$ izlazi

$$
\boxed{V_h'(0)\le\nu\kappa h\,\partial_hV_h(0)<0.}
$$

To je tvrdnja o početnoj derivaciji. Ne traži jedan zajednički vremenski interval smanjivanja za sve pragove. Rastući vrh otvara i razine koje su u početku bile prazne. Primjer isključuje zaključak da sam pad volumena na fiksnim razinama povlači pad vrha.

## 3. Koliko viška rastezanja mora ostati kroz vrijeme

Ovdje je domena $\mathbb R^3$, a volumeni su fizički, bez normiranja. Pretpostavimo glatko rješenje na $[0,T)$, $T<\infty$, iz glatkih brzo opadajućih solenoidalnih podataka, s $\nu>0$. Sve diferencijacije prvo su na kompaktnim podintervalima prije $T$. Definirajmo

$$
D(h,t)=\int(\rho-h)_+\,dx,\quad
M(h,t)=\int_{\rho>h}\rho\,dx=D+hV_h,\quad
B_h(t)=\frac{\int_{\rho>h}\rho(\alpha-\nu|\nabla\xi|^2)\,dx}{M(h,t)} .
$$

$M$ je ovdje ukupna vrtložnost po iznosu iznad praga, različita od glatko skraćene mjere u DECAY03. Za proizvoljnu fiksnu stopu $h_0>0$ stavimo

$$
c=(36\pi)^{1/3},\qquad \gamma=\frac{2c^2}{9}=5{,}197036\ldots,\qquad
G(t)=\sup_{\substack{h\ge h_0\\ V_h(t)>0}}
\left[B_h(t)-\frac{\gamma\nu}{V_h(t)^{2/3}}\right]_+ .
$$

Prazan supremum definiramo kao nulu. Za supremum je dovoljno uzeti gust prebrojiv skup pragova zbog desne neprekidnosti. Količina $G$ ima jedinicu inverznog vremena.

**Dovoljan uvjet za nastavak.** Ako $\int_0^T G(t)\,dt<\infty$, glatko rješenje može se nastaviti preko $T$. Slijedi i obrat u smislu nužnog uvjeta za slom. Pri konačnom vremenu sloma taj bi integral morao divergirati za svaki fiksni $h_0$. Ovo nije dokaz da je integral uvijek konačan.

Fizički, $V_h^{1/3}$ je duljina kocke istog volumena. Viskozna stopa u procjeni raste kao $\nu/V_h^{2/3}$. Konstanta proizlazi iz izoperimetrije i izbora praga. Procjena ispod izvodi se na pragu koji maksimizira određenu funkciju, pa se ta stopa ne smije automatski oduzeti u bilanci bilo koje čestice ili proizvoljnog unaprijed fiksiranog praga.

### Dokaz vremenske nejednakosti

**Odabir praga.** Uzmimo $w(h)=2+\log(h/h_0)$ i

$$
F(t)=\max_{h\ge h_0}\frac{\sqrt h\,w(h)D(h,t)}{\nu^{3/2}} .
$$

Rub $h=h_0$ jednoliko je kontroliran. Doista $\partial_t D(h,t)\le\int\rho|S|$ u integriranom smislu, po konveksnoj aproksimaciji pozitivnog dijela i viskoznosti. Nadalje $\int\rho|S|\le\|\omega\|_2^2/\sqrt2$ i $\nu\int_0^T\|\omega\|_2^2\,dt\le E(0)$, gdje je $E=\frac12\int |u|^2$. Zato je za sve $h\ge h_0$

$$
D(h,t)\le D_0:=D(h_0,0)+E(0)/(\nu\sqrt2).
$$

Na svakom kompaktnom vremenskom podintervalu $\rho$ je omeđena pa su za pozitivan maksimum dovoljni pragovi u kompaktnom intervalu. Lokalna Lipschitzova neprekidnost u vremenu je jednolika po $h\ge h_0$ za $D$ jer se razlika integrira samo na uniji dvaju nadpragovnih skupova, čije mjere kontrolira $\|\omega\|_2^2/h_0^2$, a $\partial_t\omega$ je lokalno u vremenu omeđena u $L^2$. Zato je i $F$ lokalno Lipschitzova.

U trenutku diferencijabilnosti s $F(t)>2\sqrt{h_0}D_0/\nu^{3/2}$ odaberimo bilo koji maksimizirajući $H$. Tada je $H>h_0$. Funkcija $D(h,t)$ je konveksna u $h$ i odozgo je dodiruje

$$
L(h)=\frac{\nu^{3/2}F(t)}{\sqrt h\,w(h)} .
$$

Lijeva i desna derivacija stoga su jednake. Razina $\{\rho=H\}$ ima mjeru nula. Označimo $v=V_H(t)$, $b=1/2+1/w(H)$ i $p=1+b+(b-1/2)^2/b$. Iz prve i druge derivacije funkcije $L$ dobivamo

$$
v=-L'(H)=bD(H,t)/H,\qquad L''(H)=p\,v/H,\qquad M(H,t)=(1+b)D(H,t).
$$

Ne pretpostavljamo da je $H$ regularna vrijednost polja.

**Gubitak na rubu.** Uzmimo $\delta<H/2$ i

$$
K_\delta(r)=\frac{(\delta-|r-H|)_+}{\delta^2},
\qquad g_\delta(r)=\int_{-\infty}^r K_\delta(s)\,ds .
$$

Pišimo $I_\delta=\int K_\delta(\rho)$, $J_\delta=\int K_\delta(\rho)|\nabla\rho|$ i $Q_\delta=\int K_\delta(\rho)|\nabla\rho|^2$. Tada

$$
I_\delta=\frac{D(H-\delta,t)-2D(H,t)+D(H+\delta,t)}{\delta^2}
\le p v/H+o(1).
$$

Po koarealnoj formuli i izoperimetriji na $\mathbb R^3$ vrijedi $J_\delta\ge c\int K_\delta(r)V_r^{2/3}\,dr=c v^{2/3}+o(1)$ kao donja ograda. Ovdje koristimo neprekidnost volumena u $H$. Cauchyjeva nejednakost $J_\delta^2\le I_\delta Q_\delta$ daje

$$
\liminf_{\delta\downarrow0} Q_\delta\ge\frac{c^2}{p}H v^{1/3}.
$$

Pomnožimo materijalnu jednadžbu za $\rho$ s $g_\delta(\rho)$ i integrirajmo. Transport se poništi, a $\nu\Delta\rho$ daje $-\nu Q_\delta$. Kako razina $H$ ima mjeru nula i $H>0$, ostali članovi konvergiraju pod integralom, uključujući $\int g_\delta(\rho)\partial_t\rho\to\partial_t D(H,t)$ pri fiksnom pragu. Time je

$$
\partial_t D(H,t)\le M(H,t)B_H(t)-\frac{\nu c^2}{p}H v^{1/3}.
$$

**Integracija u vremenu.** Vrijednost za fiksirani $H$ dodiruje $F$ odozdo u danom trenutku. Kad su obje derivacije po vremenu definirane, jednake su. Prema tome

$$
\frac{d}{dt}\log F(t)
\le (1+b)\left[B_H(t)-\frac{c^2 b}{(1+b)p}\frac{\nu}{v^{2/3}}\right]\le 2G(t).
$$

Zadnji korak koristi $1/2<b\le1$ i točan identitet

$$
9b^2-2b(1+b)p=\tfrac12(1-b)(2b-1)(4b+1)\ge0.
$$

Stavimo $F_*=\max(1,2\sqrt{h_0}D_0/\nu^{3/2})$. Integracijom derivacije $\log\max(F,F_*)$ gotovo svuda slijedi

$$
\boxed{F(t)\le\max(F(s),F_*)\exp\left(2\int_s^tG(r)\,dr\right),\qquad 0\le s\le t<T.}
$$

**Nastavak.** Omeđenost $F$ daje iz $D(h/2,t)\ge (h/2)V_h(t)$

$$
\sup_{t<T}\frac{h^{3/2}V_h(t)}{\nu^{3/2}}
\le\frac{2\sqrt2\sup_{t<T} F(t)}{2+\log(h/(2h_0))}\longrightarrow0 .
$$

Podsjetnik na zadnji korak iz [DECAY03, odjeljak 4](VORTEX-DECAY03.md). Za $f=\rho\,{\bf1}_{\rho>K}$ i $W=\sup_{z>0}z|\{f>z\}|^{2/3}$ gornja granica daje $\sup_{t<T}W\to0$ za $K\to\infty$. Preslagivanje i Hardyjeva nejednakost daju $\int f|A|^2\le C W\|\nabla A\|_2^2$ s $C=4(4\pi/3)^{-2/3}$. U bilanci enstrofije visoki dio $\int_{\rho>K}\rho^2\alpha$ zato je najviše $CW\|\nabla\omega\|_2^2/\sqrt3$ primjenom procjene na $\omega,S$, uz $|\alpha|\le\sqrt{2/3}|S|$ i $\|\nabla S\|_2^2=\|\nabla\omega\|_2^2/2$. Niski dio ograničen je s $K\|\omega\|_2^2$. Biramo fiksni veliki $K$ i apsorbiramo visoki dio viskoznošću. Gronwall daje jednoliku $H^1$ ogradu brzine i lokalna teorija omogućuje nastavak.

## 4. Isti uvjet rasta izražen preko gibanja u aktivnom području

Na istom unutarnjem pragu $H$ definirajmo

$$
U_H(t)=\inf_{a\in\mathbb R^3}\sup_{\rho(x,t)\ge H}|u(x,t)-a|,\qquad
R=\frac{U_H v^{1/3}}{\nu}.
$$

Jednoliko gibanje cijelog područja ne mijenja $U_H$. Za fiksni vektor $a$ stavimo $U_\delta=\sup_{\rho\ge H-\delta}|u-a|$. Integracija po dijelovima uz $\nabla\cdot\omega=0$ daje

$$
\int g_\delta\rho\alpha
=-\int g_\delta\rho(u-a)\cdot(\xi\cdot\nabla)\xi
-\int K_\delta\rho[(u-a)\cdot\xi](\xi\cdot\nabla\rho).
$$

Prvi član umanjen za $\nu\int g_\delta\rho|\nabla\xi|^2$ najviše je $U_\delta^2\int g_\delta\rho/(4\nu)$ dovršenjem kvadrata. Drugi je najviše $(H+\delta)U_\delta J_\delta$. Prema prethodnoj bilanci $Q_\delta$ je omeđen za taj fiksni trenutak, pa je i $J_\delta$ omeđen. Uzmimo podniz s $J_\delta\to j v^{2/3}$, $j\ge c$. Zbog kompaktnosti zatvorenih skupova s pozitivnim pragom $U_\delta\to\sup_{\rho\ge H}|u-a|$. Nakon limita uzimamo infimum po $a$. Iz $Q_\delta I_\delta\ge J_\delta^2$ slijedi

$$
\frac{d}{dt}\log F
\le\frac{\nu b}{v^{2/3}}
\left[\frac{1+1/b}{4}R^2+Rj-\frac{j^2}{p}\right].
$$

Pri rastu $F$ zagrada mora biti pozitivna. Za $H\to\infty$ vrijedi $b\to1/2$, $p\to3/2$. Dijeljenje s $j^2$ i pozitivni korijen kvadratne jednadžbe daju nužnu donju granicu duž takvih rastućih trenutaka

$$
\liminf R\ \ge\ \frac{2}{3}(\sqrt3-1)(36\pi)^{1/3}=2{,}360120\ldots
$$

Kad bi nastavak bio nemoguć, $F$ bi bio neomeđen. Lokalna apsolutna neprekidnost tada daje trenutke pozitivne derivacije s proizvoljno velikim $F$, a ograda $D\le D_0$ prisiljava $H\to\infty$ duž takvog niza. Dakle strogo manja jednolika gornja granica za $U_hV_h^{1/3}/\nu$ pri visokim nepraznim pragovima također je dovoljan uvjet za nastavak. Nije nužno da svaki rast pojedinačnog vrtloga zadovoljava tu donju granicu. Konstanta se odnosi na opisani odabir visokih pragova u $\mathbb R^3$.

## 5. Periodički pokus s dva naleta

Polazno polje iz DECAY03 na $[0,2\pi]^3$ je

$$
u_0=(0{,}12\cos(3y+2z),\ \sin(7x),\ 2\cos(5x+5y)),\qquad \nu=0{,}01.
$$

Ovo polje razlikuje se od analitičkog primjera u odjeljku 2. Uzeli smo sva dostupna fazna čvorišta s $\rho>20$ na odabranoj mreži u $t=0{,}68$ i pratili ih u oba smjera. U $t=0{,}26$ uzeli smo ravnomjeran slučajni uzorak bez ponavljanja od 8.192 čvorišta iznad 20 na mreži $96^3$ uz sjeme 1404. Na najfinijem rezu bilo je 41.848 kandidata u tom ranom odabiru. Vrijeme je podijeljeno u prozore $[0,0{,}50]$ i $[0{,}50,0{,}80]$ prema razmaku identificiranom u DECAY03.

| Fizički rez kao na mreži | Kasni uzorak | Njegov maksimum u ranom prozoru | Rani uzorak | Njegov maksimum u kasnom prozoru |
|---|---:|---:|---:|---:|
| 128³ | 2.711 | 18,20930 | 8.192 | 17,88792 |
| 192³ | 7.087 | 18,20454 | 8.192 | 17,87318 |
| 256³ | 7.105 | 18,20375 | 8.192 | 17,87202 |

Nijedna praćena čestica nije imala uzorkovanu vrijednost iznad 20 u drugom prozoru u odnosu na onaj iz kojeg je odabrana. Pri nižem pragu 18 već 2.459 od 7.105 čestica kasne skupine prelazi taj prag u ranom prozoru na najfinijem rezu. Sam odabir skupina i dalje je napravljen na 20. Rezultat se odnosi na ta dva presjeka i uzorkovana vremena. Iz njega ne slijedi da nema prijenosa između područja niti da smo obuhvatili sve čestice koje su ikad prešle prag.

### Što je pojačalo ili oslabilo svaku skupinu?

Za svaku putanju izračunani su $A=\int\alpha\,dt$ i $L=\int\nu\,\xi\cdot\Delta\omega/\rho\,dt$. U tablici su aritmetičke sredine po odabranim česticama na najfinijem rezu. Neovisno iz krajnjih stanja računamo $g=\log(\rho_{\rm kraj}/\rho_{\rm početak})$. Faktor $e^{\bar g}$ je geometrijska sredina pojedinačnih omjera.

| Skupina | Interval | $\bar A$ | $\bar L$ | Izmjereno $\bar g$ | Faktor | Broj koji je ojačao |
|---|---|---:|---:|---:|---:|---:|
| Rana | 0,26 → 0,68 | +0,51292 | −1,18231 | −0,66940 | 0,5120 | 0 / 8.192 |
| Kasna | 0,26 → 0,68 | +1,32492 | −0,76576 | +0,55915 | 1,7492 | 7.105 / 7.105 |
| Kasna | 0,68 → 0,80 | +0,37675 | −0,43081 | −0,05407 | 0,9474 | 0 / 7.105 |

Za obje skupine na intervalu 0,26 → 0,68 svaka praćena putanja ima pozitivan $A$. Isto vrijedi za kasnu skupinu u sljedećem intervalu. Rastezanje se održalo i pri slabljenju. Na prvoj skupini u $t=0{,}26$ i $0{,}68$ medijani su 20,97 i 10,85. Na drugoj su 11,63 i 20,18. U istom vremenu ukupna kinetička energija po jedinici volumena opada s 0,93176 na 0,46038.

**Ograničenje usporedbe.** Skupine su odabrane prema jakoj vrtložnosti u dva poznata trenutka. Smjer promjene među tim trenucima djelomično je uvjetovan samim odabirom. Neovisna informacija je raspodjela doprinosa rastezanja i viskoznosti, zajedno s povijesti kroz cijeli drugi prozor. To su dijagnostike određenog polja, bez zaključka o univerzalnom slijedu gašenja po valnim brojevima ili o identitetu cijele vrtložne cijevi.

### Reprodukcija i pogreške

- [Spektralni integrator](../evidence/VORTEX-DECAY02/lattice02.py) koristi zatvorenu Fourierovu rešetku početnog polja s fizičkim rezom $\max_i|k_i|<N/3$, projekciju na solenoidalni dio i RK4 s korakom 0,005. Pri $N=256$ dinamička mreža u faznim koordinatama ima $128^3$ čvorova. Uzorkovanje početnih oznaka kasne skupine na $192^3,256^3,256^3$ ne dodaje modove.
- [Putanje](../evidence/VORTEX-DECAY04/material04.py) rješavaju $\dot\theta=B u$ u fazama $\theta=(3y+2z-\pi/2,7x,5x+5y-\pi/2)$ uz $B=\nabla_x\theta$. Jedna fazna oznaka predstavlja simetrijski ekvivalentne fizičke položaje. Korišteni su RK4, kubična Hermiteova interpolacija Fourierovih koeficijenata u vremenu i [Lagrangeova interpolacija](../evidence/VORTEX-DECAY04/interp04.cpp) na 8 ili 10 čvorova po osi.
- [Izravna provjera](../evidence/VORTEX-DECAY04/refine04.json) obuhvaća u svakoj skupini 12 putanja s najvećim vrhom u drugom prozoru i 12 nasumičnih preostalih. Izravno Fourierovo zbrajanje bez prostorne interpolacije i korak čestica 0,0025 daju odstupanje iznosa vrtložnosti manje od $4{,}2\cdot10^{-8}$ u zajedničkim trenucima. Najveći povratni otklon faze manji je od $8\cdot10^{-13}$ radijana. Kontrola koristi ista NS polja i ne daje ogradu pogreške NS rješenja u kontinuumu.
- [Bilanca](../evidence/VORTEX-DECAY04/work04.py) računa prostorne derivacije spektralno, a vremenske integrale Simpsonovom formulom. Najveći $|g-A-L|$ na pojedinačnim putanjama kroz pet vremenskih prozora po skupini pada s $2{,}68\cdot10^{-3}$ na rezu 192³ na $5{,}29\cdot10^{-5}$ na 256³. Ostatak može uključivati Galerkinov rez, vremensku diskretizaciju, interpolaciju i kvadraturu. [Sažetak](../evidence/VORTEX-DECAY04/audit04.json) i [svih deset bilanci za 256³](../evidence/VORTEX-DECAY04/work04-256.json) sadrže pojedinosti. Velika međupolja i putanje ponovno se generiraju skriptom.
- Numerička provjera odnosi se na materijalnu jednadžbu i dva odabira čestica. Konstanta $\gamma$ iz dokaza na $\mathbb R^3$ nije primijenjena na torus. Nije provedena provjera opće regularnosti simulacijom.

## 6. Što ostaje otvoreno

Za idući korak dovoljno je procijeniti pozitivni dio izraza u vremenskoj nejednakosti samo u trenucima rasta $F$ iznad $F_*$. Tada je u dokazu već raspoloživa veza $HV_H=bD$. Procjena na svim pragovima s pomoću $G$ jednostavnija je za iskaz, ali može biti stroža nego što je potrebno. Posebno je važno zadržati predznak rubnog člana iz odjeljka 4, koji se gubi pri zamjeni brzine njezinom najvećom razlikom od konstantnog vektora. Energija zasad kontrolira $D_0$, a ne ukupni pozitivni višak u vremenu.

[RAW-SHELL-NS07](RAW-SHELL-NS07.md) prati potpisani rad na Fourierovim skalama. Ovdje je $h$ fizički prag iznosa vrtložnosti. Ne uvodi se jednakost između $h$ i valnog broja. Rezultati se mogu uspoređivati tek na istom polju i istom vremenskom intervalu.

**Matematička podloga.** A. Burchard, [A Short Course on Rearrangement Inequalities](https://www.math.toronto.edu/almut/rearrange.pdf), za koarealnu formulu, izoperimetriju i preslagivanje. T. Tao, [Localisation and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/abs/1108.1165), za okvir lokalne teorije i nastavka u $H^1$. Izvod s težinom $2+\log(h/h_0)$ ovdje je dan eksplicitno. Bibliografsko prvenstvo i neovisna recenzija nisu utvrđeni.
