# Koji se dotok može ponoviti

Neforsirani inkompresibilni 3DNS na torusu stranice $2\pi$, glatki podaci, $\nu>0$. Sve norme i integrali po prostoru koriste prostornu sredinu. Konstantnu srednju brzinu uklanjamo Galilejevom translacijom. Pišemo $L=-\Delta$, $N=-\Pi[(u\cdot\nabla)u]$, $f=N-\nu Lu$, $\omega=\nabla\times u$ i $M_{ij}=\partial_j u_i$. Dok putanja postoji glatko vrijedi

$$
E=\|u\|_2^2/2,\quad Z=\|\omega\|_2^2/2,\quad E'=-2\nu Z,\quad
Y=Z'=P-D,\quad P=\langle Lu,N\rangle=\langle\omega,M\omega\rangle,\quad D=\nu\|Lu\|_2^2.
$$

Ova Z je polovica pune Z u dijelu repozitorija. Cijeli račun je na istoj putanji. Zaštićenih ¾D₃ ostaje netaknuto.

## 1. DOKAZANO · kontrole i prava 3D okolina

**2D.** Translacija u z i jedinstvenost čuvaju neovisnost o z. Uz nultu treću komponentu ostaje samo skalarna vrtložnost koja zadovoljava transport i difuziju. Stoga je $P=0$, $Y=-D$ i nema reaktivacije ukupne Z. Pojedini pojas i dalje može rasti. Kontrola Z daje nastavak.

**2D3C.** Za $u=(v(x,y),\theta(x,y))$ tlak je neovisan o z jer u Poissonovu izvoru otpadaju sve kontrakcije s derivacijom u z. Horizontalni v rješava autonomni 2DNS, a $\theta_t+v\cdot\nabla\theta=\nu\Delta\theta$. Vertikalna vrtložnost je $\zeta=\partial_xv_2-\partial_yv_1$, horizontalna je $(\theta_y,-\theta_x)$. Za $Z_v=\|\zeta\|_2^2/2$ i $Z_\theta=\|\nabla\theta\|_2^2/2$ vrijedi

$$
Z_v'=-\nu\|\nabla\zeta\|_2^2,\qquad
Z_\theta'=-\langle\nabla\theta,S_v\nabla\theta\rangle-\nu\|\Delta\theta\|_2^2.
$$

Pozitivni rad može se obnoviti. No $\int_0^T\|S_v\|_\infty\,dt<\infty$ za svaki konačan T iz glatke 2D teorije. Grönwall ograničava $Z_\theta$ na svakom takvom intervalu. To uključuje referentno smicanje za $\varepsilon=0$. Dva udvostručenja ukupne Z mogu nastati i u ovoj globalno sigurnoj klasi.

**Beltrami.** Ako je $\nabla\times u_0=\lambda u_0$ s jednom konstantom, tada $u_0\times\omega_0=0$ i $Lu_0=\lambda^2u_0$. Potencijalni dio advekcije uravnotežuje $p=-|u|^2/2$ do prostorne konstante. Točno rješenje je $u=e^{-\nu\lambda^2t}u_0$. Za $\lambda=0$ ostaje konstanta. Ista tvrdnja vrijedi za proizvoljne superpozicije unutar tog svojstvenog prostora. Miješanje dviju svojstvenih vrijednosti može vratiti projiciranu advekciju.

**Otvorena okolina u prostoru pravih 3D početnih polja.** Neka je v bilo koje od tih glatkih rješenja, $w=u-v$, $x=\|\nabla w\|_2^2$, $A_w=\|Lw\|_2^2$. Neka $C$ zadovoljava $\|w\|_6\|\nabla w\|_3\le C\sqrt x\sqrt{A_w}$ na ovom torusu (Soboljev i Poincaré). Za $K_v=\|v\|_\infty+\|\nabla v\|_\infty$ testiranje razlike s $Lw$ daje

$$
x'/2\le-\nu A_w+K_v\sqrt{xA_w}+C\sqrt x A_w .
$$

Ovdje je zadržana samointerakcija razlike. Stavimo $r=\nu/(4C)$. Dok je $\sqrt x\le r$, Youngova nejednakost daje $x'\le-\nu A_w+2K_v^2x/\nu$. Odaberi konačan T na kojem $\|\nabla v(T)\|_2<r/2$ iz $\int_0^\infty\|\nabla v\|_2^2<\infty$. Dovoljan početni uvjet je

$$
\|\nabla(u_0-v_0)\|_2\,\exp\left(\nu^{-1}\int_0^T K_v^2\,dt\right)<r/2 .
$$

Kontinuitet tada čuva $\sqrt x<r/2$ do T i sprečava raniji slom po kriteriju nastavka u $H^1$. U T vrijedi $\|\nabla u(T)\|_2<r$ pa ista procjena s referencom nula daje nastavak zauvijek. Za smicanje prema bazi $\varepsilon=0$ lijeva početna norma iznosi $\sqrt{3/2}|\varepsilon|$. To dokazuje neprazan interval općih 3D perturbacija za svaku fiksnu viskoznost. Njegova širina ovdje nije numerički certificirana za 0,06 ili više. To je zaseban dokaz stabilnosti, bez zbrajanja s troškom rekorda.

## 2. DOKAZANO · dva kontraprimjera iz pune lokalne dinamike

Uzmimo glatku solenoidalnu obitelj

$$
a=\cos(x-y-z),\quad b=\cos(y+z),\quad r=s\cos(x-y),\quad d=\sin(x-2y-2z)/10,
$$
$$
u_s=(-a+\cos y-2r,\ -2a-b-2r-d,\ a+b+2r+d).
$$

Svi modovi imaju $|k|<4$. Oznaka $F_1$ znači $\langle u_{[2,4)},N(u)\rangle$. U svakoj formuli projekcija je $I-kk^T/|k|^2$ na nenultom modu. [Točna konvolucija](exact.py) i [racionalni rezultati](exact.json) koriste $j=DN(u)f-\nu Lf$ i $k_3=DN(u)j+2N(f)-\nu Lj$. Tada

$$
Y'=\langle Lf,f\rangle+\langle Lu,j\rangle,\qquad
Y''=3\langle Lf,j\rangle+\langle Lu,k_3\rangle.
$$

Nema reza konvolucije. Za posljednju kontrakciju dovoljno je izračunati koeficijente $k_3$ na nosaču $Lu$. Račun daje

$$
Y(0)=7/20-\nu(24s^2+3231/100),\quad F_1(0)=1/20,\quad
Y_{|k|\ge4}'(0)=(13s^2+11)/200 .
$$

**Ukupna Z pada, visoki dio raste.** Za NEMESIS± uz $s=\pm1$ i $\nu=35/5631$ u oba slučaja $Y(0)=0$. Za minus je $Y'(0)=-2366137105547/1509308463600<0$, za plus $Y'(0)=11217639066853/1509308463600>0$. U oba vrijedi $Y_H'(0)=3/25$. To su polovice vrijednosti za punu Z gdje je primjenjivo. Na minus putanji za sva dovoljno mala pozitivna vremena vrijedi $Y<0<Y_H$.

Štoviše, uz $h=P_{\ge4}u$, $g=P_{\ge4}N(u_0)\ne0$ imamo $h=tg+O(t^2)$ u glatkim normama. Stoga je $P(h)=O(t^3)$, $D_h=\nu t^2\|Lg\|_2^2+O(t^3)$, dok $Y_H=t\|\nabla g\|_2^2+O(t^2)$. Dakle **vlastiti rad visokog polja ne pokriva njegovu disipaciju, a ukupni visoki rad je pozitivan**. Vodeći je član prijenos iz niskih modova. To dokazuje fenomen koji se u [reviziji 64³](../../../systems_adversarial/ARCHIVE_SHEAR64_SIGNED_SUBTRACTION_AUDIT.md) opaža na drugom rezu i drugom polju.

**Cijeli povratak bez promjene donora.** Stavimo $\nu_*(s)=(7/20)/(24s^2+3231/100)$ tako da je $Y(0)=0$. Na $[-3/4,-7/10]$ racionalni polinomi iz exact.json daju za $p(s)=Y'(0;s,\nu_*(s))$ suprotne znakove na rubovima, $p'(s)>0$ i $q(s)=Y''(0;s,\nu_*(s))<0$. Skripta provjerava znakove i nula korijena brojnika i nazivnika na intervalu egzaktnim brojanjem. Interpolacija u ν iz četiri racionalne vrijednosti je točna jer su stupnjevi Y, Y′ i Y″ najviše 1, 2 i 3.

Postoji jedinstven $s_*\simeq -0,70758915$ u tom intervalu s $p(s_*)=0$. Piši $A=-q(s_*)>0$. Preslikavanje $(s,\nu)\mapsto(Y(0),Y'(0))$ ima nesingularnu derivaciju jer je $\partial_\nu Y<0$ i $p'>0$. Za svako dovoljno malo $\delta>0$ teorem o implicitnoj funkciji daje jedan par početnog podatka i **konstantne** viskoznosti s

$$
Y(0)=-\delta^2/(4A),\qquad Y'(0)=\delta .
$$

Lokalna glatka teorija za kompaktno parametriziranu obitelj trigonometrijskih podataka i $\nu$ odvojenu od nule daje zajednički kratki interval i uniformne Taylorove ostatke. Za $t=\delta x/A$, $0\le x\le3$, slijedi u $C^1$ po x

$$
A Y(t)/\delta^2\to -1/4+x-x^2/2,\qquad
A^2[Z(t)-Z(0)]/\delta^3\to -x/4+x^2/2-x^3/6 .
$$

Prvi polinom mijenja znak u $1\pm1/\sqrt2$. Drugi je u $x=1$ jednak $1/12>0$. Dakle postoji pad, ponovno pokretanje rasta, nadoknada prethodnog gubitka i novi pad. Između dvaju prijelaza je maksimum Y. Tijekom cijelog prozora $F_1>0$ po kontinuitetu, čak i $Y_1>0$ jer je $Y_1(0)=9/20-0,81\nu$. Nema prethodnog obrata donora tog pojasa. Amplituda oporavka je reda $\delta^3$, bez tvrdnje o udvostručenju ili beskonačnom ponavljanju. Dokaz je za obitelj, a numeričke vrijednosti za dva fiksna člana provjeravaju se zasebno.

## 3. DOKAZANO · ista početna kvadratna mjerenja

Neka je $u_b=(\sin y+0{,}12\cos z,\quad 0{,}12\sin z,\quad\cos x+0{,}12\cos y+b\sin x\sin y)$ za $b=\pm1/2$. Za oba su $E=10841/20000$, $Z=5733/10000$, $D=3179/625000$ uz $\nu=1/250$, a $P=b/4$. Polja $u_{1/2}, -u_{1/2}$ imaju suprotni P i isti spektar, helicitet i sve kvadratne momente. Promjena samo predznaka b također čuva sve navedene dijagonalne spektralne veličine. Precizno, $u_{-1/2}(x)=-u_{1/2}(x+(\pi,\pi,\pi))$. Stoga dva negativna primjera predstavljaju translacije iste putanje i nisu nezavisni svjedoci. NEMESIS± idu korak dalje jer imaju čak i isti početni Y uz suprotni Y′.

Za ogradu ponavljanja vidi [potpisani saldo na cijeloj povijesti](POVRATCI.md).
