# Srednji par, povratni rad i cijena obnove H

**GLOBAL REGULARITY — OPEN.** [Polazna matrica f3cfd75a](MIDDLE_CORE_MULTILEVEL_SPACE_SPECTRUM_TIME_TENSOR.md), [zonski tenzor](MIDDLE_CORE_ZONAL_TENSOR_PARABOLIC_BALANCE.md), [transport u prostoru brzina](MIDDLE_CORE_VELOCITY_SPACE_CIRCULATION_ZONAL_RESIDUAL.md), [blokovi H](H_SIGNED_BLOCK_SOURCE_AUDIT.md). Analiza prati isti fluid. Ne troši ¾D₃.

Visoki pojas označimo s V kako bi H ostao $Z'/(2Z^2)$. Razlikujemo primitak iz stare zone A u okolnu B, ukupni lokalni rast u B, ciklus triju položaja M,M,V u globalnoj proizvodnji te odziv sile u kasnijim rekordnim blokovima. Za svaki od tih brojeva treba drugi test iste matrice.

## 1. NEMESIS · ponovna kontrakcija arhiviranih podataka

**NUMERIČKI / REFINE_REQUIRED.** [Skripta](spatial_zone_replay/mm_cycle_audit.py) čita sve 324 uređene ćelije za svaku od četiri matrice CZ, CE, CPZ, CPE po uzorku, zatim pohranu, viskoznost i promjenu oznake za oba primateljska indeksa. Izvor su postojeći TG zapisi, $\nu=0.002$, $M=[4,16)$, $V=[16,\infty)$. Obrada ne ponavlja integraciju polja od početnih podataka. Pet dijelova na 128³ rekonstruira točan SHA-256 izvornog JSON-a. Ista tri čvora iz zasebne serije slažu se s gustom serijom. Za dvije pomoćne skripte zone_vector.py i zone_adjoint.py manifest se reproducira s jednim dodatnim završnim LF. Izvorne datoteke ostavljene su neizmijenjene.

![Tri razine potpisanog rada](spatial_zone_replay/mm_cycle.png)

### Koji udio iznosi 94 %?

Na prozoru $[35.0953855,38.9353855]$ na 128³, isti trapezni račun nad 17 uzoraka daje za dijagonalnog primatelja V,V u B

| Brojnik | Nazivnik | Udio |
|---|---|---:|
| A→B, samo M,M | A→B, svih 9 parova | 94,434 % |
| A→B, samo M,M | oba izvora → B, svih 9 parova | 42,417 % |
| oba izvora → B, samo M,M | oba izvora → B, svih 9 parova | 78,852 % |

Prvi omjer je $0.0017444264/0.0018472446$. Simpson na 17 uzoraka daje 94,409 %, a trapezi na 9, 5 i 3 čvora daju 94,510 %, 94,666 % i 95,364 %. To je osjetljivost na stanjivanje istog zapisa. U 17 od 17 uzoraka M,M je pozitivan i najveći po modulu za A→B. Na 96³ i 160³ dostupna su po tri potpuna tenzora. Kasni predznak je isti. Sam tlačni dio tog para na 128³ pozitivan je na 9 od 17 presjeka. Već je sadržan u CZ.

### Što je pokrilo rast B?

U jedinicama $10^{-6}$ integriranog rada za B,V,V, s izvornim minmod oznakama, isti prozor i 65 uzoraka **ukupnih kanala** po mreži daju sljedeće. Ti zapisi ne razdvajaju devet parova između čvorova punih tenzora.

| mreža | A→B | B→B | viskozni rad | prethodna tri zajedno | promjena oznake | integral pune stope | izravni prirast |
|---|---:|---:|---:|---:|---:|---:|---:|
| 96³ | 3263,36 | 2785,11 | −5582,48 | +465,99 | +445,45 | +911,44 | +911,49 |
| 128³ | 1850,25 | 2261,61 | −4127,59 | **−15,72** | +359,55 | +343,83 | +343,80 |
| 160³ | 1820,09 | 2487,89 | −4169,90 | **+138,08** | +199,60 | +337,68 | +337,71 |

Na 128³ sa 129 upwind uzoraka odgovarajući međuzbroj $C+V_{\mathrm{visc}}$ iznosi −15,46. Na 128³ i 160³ konačni prirasti su bliski, ali predznak ovog međuzbroja nije prostorno stabilan. Član promjene oznake jest član derivacije lokalizirane pohrane. Nema zasebne sile ni dodatnog izvora ukupne energije. Isključivanje člana iz računa na izmjerenoj putanji nije pokus sa zamrznutom zonom.

Na 128³ u B za **sve različite primateljske pojaseve** $r\ne s$ integrali iz 17 presjeka u istim jedinicama su
$$
-4171.7590+3250.7139+1501.6263=+580.5812 .
$$
Nelinearni križni dio je negativan 17/17. Puna križna derivacija pozitivna je prvih 12, negativna zadnjih 5. Promjena je između 37,73539 i 37,97539. Dijagonalna visoka stopa u B pozitivna je 15/17. Ukupna lokalna stopa gradijentne pohrane u B i globalni H su negativni **17/17**. Iz tih uzoraka ne tvrdimo da su uhvaćene sve nule između presjeka. Ovaj prozor sam ne svjedoči aktivnoj fronti globalnog H.

## 2. CORE · povrat koji mora pratiti srednji par

Za analitiku na $\mathbb R^3$ pišimo $L=-\Delta$, $F_{pq}=-\Pi[(u_p\cdot\nabla)u_q]$. Prvi indeks prenosi drugi. Zbrojimo izvorne i primateljske zone prije primjene spektralne ortogonalnosti. Tada su $C_{r;pq}=\langle Lu_r,F_{pq}\rangle$ i $K_{r;pq}=\langle u_r,F_{pq}\rangle$. Potpuna grupa s dva M i jednim V ima samo tri različita položaja
$$
T=C_{V;MM}+C_{M;MV}+C_{M;VM}. \tag{1}
$$
Na globalnoj razini, zbog solenoidalnosti,
$$
K_{V;MM}=-K_{M;MV},\qquad K_{M;VM}=0 .
$$
Stoga se u sva tri mjesta u (1) može istodobno zamijeniti $L$ s $L-cI$ za isti proizvoljan stvarni c. Lokalno ostaju advekcijski i tlačni članovi granice iz (2)–(3) izvornog rada. Taj pomak ne vrijedi unutar jedne ćelije A→B. Lerayev tlak u poljima i jednadžbi uvijek ostaje.

**Numerički rezultat.** Koristeći diskretni operator izvornih podataka i prostorni zbroj na 128³, integrali tri člana (1) su

| mjesto | integral | u odnosu na prvi |
|---|---:|---:|
| M prenosi M u V | +0,0070987634 | 100 % |
| M prenosi V u M | −0,0040771091 | −57,434 % |
| V prenosi M u M | +0,0000451848 | +0,637 % |
| cijela grupa | **+0,0030668391** | **43,202 %** |

Kinetički primici na prva dva mjesta su $+2.29155916\cdot10^{-5}$ i njegov negativ, treći je nula do zaokruživanja. T je pozitivan na svih 17 presjeka. Za normalizirani rast dobivamo iz iste putanje
$$
\int H\,dt \simeq
\underbrace{0.20809103}_{T/(2Z^2)}
\underbrace{-1.52069680}_{\text{ostali parovi i puna viskoznost}}
=-1.31260577 .
$$
Izravno $1/(2Z(t_0))-1/(2Z(t_1))=-1.31234893$. Razlika −0,00025683 je ostatak uzorkovanog računa. Taj potpisani integral nije $\overline L_{H,J}$. Sličnost brojeva 42,417 % i 43,202 % nema algebarski razlog.

## 3. KONTRATEST · ista snaga ulaza, suprotni ukupni predznaci

Na $[0,2\pi]^3$ sa srednjom vrijednošću uzmimo
$$
p=(3,0,0),\quad q=(1,3,0),\quad h=p+q=(4,3,0),\qquad
u=a\cos(p\cdot x)+b\cos(q\cdot x)+c\sin(h\cdot x),
$$
$$
a=(0,1,i),\quad b=(-3,1,j),\quad c=(-3,4,0).
$$
Ovdje slova $i$ i $j$ označavaju stvarne amplitude. Svaki koeficijent je okomit na svoj valni vektor. Za $M=[1,4)$ i $V=[4,\infty)$ prva dva moda su M, treći je V. Iste odnose prema arhiviranim rezovima dobivamo množenjem valnih vektora s 4 uz odgovarajuće faktoriranje derivacija. Iz $a\cdot q=3$, $b\cdot p=-9$, $c\cdot q=9$, $a\cdot b=1+ij$ slijedi
$$
4(C_{V;MM}, C_{M;MV}, C_{M;VM})=(75,-66,-9(1+ij)).
$$
Drugih rezonantnih trojki nema. Skripta neovisno množi svih šest Fourierovih koeficijenata racionalnom aritmetikom s punom projekcijom.

| $(i,j)$ | $2E$ | $2Z$ | $\|Lu\|^2$ | $C_{V;MM}$ | T | $Z'$ uz $\nu=10^{-4}$ |
|---|---:|---:|---:|---:|---:|---:|
| $(-3,3)$ | 27 | 905/2 | 18335/2 | 75/4 | +81/4 | +77333/4000 |
| $(3,3)$ | 27 | 905/2 | 18335/2 | 75/4 | −81/4 | −84667/4000 |

Tako je i puni visoki nelinearni primitak isti, a **H ima suprotan znak**. Treće mjesto, koje je malo u TG podacima, ovdje odlučuje. Ovo je kontratest univerzalnom predznaku ili univerzalnom udjelu kompenzacije iz dominantnog primitka. Nije kontratest numeričkom nalazu za TG.

**Prijenos na legalne podatke na $\mathbb R^3$.** Uzmimo nenegativnu, realnu, parnu, glatku funkciju $\phi$ s kompaktnom potporom oko nule u frekvencijskom prostoru, pozitivnu na manjoj kugli. Za svaki od šest centara k s vektorskim koeficijentom $a_k$ zadajmo
$$
\widehat u_\epsilon(\xi)=\epsilon^{-3}\sum_k \phi((\xi-k)/\epsilon)\,\Pi(\xi)a_k.
$$
Potpore su za male $\epsilon$ disjunktne, odmaknute od nule i granica pojaseva. Polje je realno, solenoidalno i Schwartzovo. U kubnom radu nakon množenja s $\epsilon^3$ preživljavaju samo rezonantne trojke. Promjenom varijabli njihovi koeficijenti teže prethodnim koeficijentima puta zajednički pozitivni faktor $(2\pi)^{-3/2}\iint\phi(x)\phi(y)\phi(-x-y)\,dx\,dy$ po dominiranoj konvergenciji. Kvadratni rad ima faktor $\int\phi^2$. Za fiksno dovoljno malo $\epsilon$ i svaku zadanu $\nu>0$ zajedničkim povećanjem amplitude kubni rad prevlada viskoznost u pozitivnom primjeru. Oba primjera stoga imaju pozitivan primljeni nelinearni rad i suprotne znakove H na kratkom intervalu stvarne lokalne 3DNS evolucije po kontinuitetu. Točna jednakost brojeva u tablici odnosi se na torus. Nema tvrdnje o trajnoj dominaciji ili singularnosti.


## 4. GENESIS · ograda širinom spektra za cijelu grupu

**DOKAZANO na $\mathbb R^3$.** Uzmimo na jednom stvarnom vremenu $v=u_M+u_V$ s disjunktnim simetričnim Fourierovim nosačima. Može se zadržati samo dio V koji može sudjelovati u globalnim trojkama. Ako je $M\subset\{|\xi|<K\}$ i V počinje na K, u (1) je dovoljno $K\le|\xi|<2K$ jer su dva preostala vala u M. To vrijedi za sva tri mjesta tek nakon punog prostornog zbroja. Množenje s oznakom zone može proširiti nosač.

Stavimo
$$
U_v=\|v\|_2^2,\quad G=\|\nabla v\|_2^2,\quad
s^2=G/U_v,\qquad
d^2=\|(L-s^2)v\|_2^2/G=\|Lv\|_2^2/G-G/U_v.
$$
Ovo d je širina s jedinicom valnog broja, različita od vektora u jednadžbi normalizirane vrtložnosti. Nulto polje ima nulti rad. Za nenulto polje iz $H^2(\mathbb R^3)$ oba broja s i d su pozitivna jer sfera ima mjeru nula. Ne dijelimo razlikom dviju svojstvenih vrijednosti. Vrijedi
$$
\boxed{\quad |T|\le G^{3/2}d^{3/2}
 \min\{(2\pi)^{-1/2},\sqrt{d/s}\} .\quad} \tag{2}
$$
Ista ograda vrijedi za cijelu proizvodnju $\langle Lu,F\rangle$ kada je $v=u$, ili za zbroj odabranih disjunktnih grupa u $v$ zatvorenih na zamjenu testnog i prenošenog moda pri istom advektoru. Svaki uređeni član mora biti odabran najviše jednom. U općoj varijanti skalarni rezovi trojki moraju sačuvati tu simetriju i realnost. Nije nužno da su pojasevi susjedni. Konstanta nije proglašena optimalnom.

### Prva ocjena

Koristimo unitarnu Fourierovu transformaciju s fazom $e^{-ix\cdot\xi}$. Pomak $L-s^2$ dopušten je po (1). Pod punim solenoidalnim testom možemo premjestiti Lerayevu projekciju na test. To ostavlja izvorno polje i tlak u evoluciji. Neka su $a(\xi)=|\widehat v(\xi)|$ i
$$
Q(r)=(r^2-s^2)^2+d^2r^2,\qquad
\int Q a^2=2d^2G,\qquad
\int_{\mathbb R^3}\frac{d\xi}{Q(|\xi|)}=\frac{2\pi^2}{d}.
$$
Za zadnju formulu supstitucija $r\mapsto s^2/r$ izjednačuje integrale $r^2/Q$ i $s^2/Q$ na pozitivnoj poluosi. Njihov zbroj je $\pi/d$ uz $y=r-s^2/r$. Tako
$$
(2\pi)^{-3/2}\|a\|_1 \le \sqrt{dG/(2\pi)} .
$$
U apsolutnoj Fourierovoj majoranti za T uklanjanje odabira trojki dopušta jednu punu konvoluciju $a*(|\cdot|a)$. Svaki uređeni par pripada najviše jednom od tri položaja. Young i Cauchy daju
$$
|T|\le \|(L-s^2)v\|_2\,(2\pi)^{-3/2}\|a\|_1\sqrt G
\le (2\pi)^{-1/2} d^{3/2}G^{3/2}.
$$
Upravo **zajednički** pomak omogućio je faktor d umjesto samog položaja pojasa.

### Druga ocjena · dodatno suženje kad je pojas tanak

Ako $d/s\ge1/(2\pi)$ prva ocjena već daje (2). Inače stavimo $b=\sqrt Q\,a$, $g(\xi)=1/Q(|\xi|)$ i $k=|\xi|$. Solenoidalnost advektora omogućuje da derivaciju na drugom ulazu zamijenimo izlaznom frekvencijom. Za odabrani doprinos sile vrijedi
$$
|\widehat F_{\mathrm{sel}}(\xi)|^2
\le (2\pi)^{-3} k^2(g*g)(\xi)(b^2*b^2)(\xi).
$$
Ovo je Cauchy u unutarnjoj frekvenciji. Maska se odbacuje tek nakon apsolutne majoracije. Za $0<k\le4s$ radijalna konvolucija i $2sr\le r^2+s^2$ daju
$$
k^2(g*g)(\xi)
\le 2\pi k\left(\int_0^\infty\frac{r\,dr}{Q(r)}\right)^2
\le \frac{\pi^3 k}{2d^2s^2}\le\frac{2\pi^3}{d^2s}.
$$
Za $k>4s$ barem jedan radijus je $\ge k/2>2s$. Tu je $1/Q(r)\le16/(9r^4)$. Obje mogućnosti zajedno daju
$$
k^2(g*g)(\xi)\le \frac{1024\pi^2}{9d k^2}
\le\frac{64\pi^2}{9d s^2}\le\frac{2\pi^3}{d^2s},
$$
gdje zadnji korak koristi $d/s<1/(2\pi)$. Za $k=0$ doprinos nestaje. Integracijom konvolucije $b^2*b^2$ dobivamo točno $(2d^2G)^2$. Zato je $\|F_{\mathrm{sel}}\|_2\le dG/\sqrt s$, a dodatnim faktorom $d\sqrt G$ slijedi druga grana (2). Za izlaze odabranih trojki ispod $2K$ iz prvog radijalnog retka vrijedi i $|T|\le \sqrt{2K}\,d^2G^{3/2}/(2s)$ bez uvjeta tankosti.

**Fizikalno značenje.** Brz pomak prema visokom s uz malu radijalnu širinu d ima dva ograničenja. Zajednički kinetički prijenos poništava središnji dio rada. Preklapanje frekvencija koje stvarno mogu zatvoriti trojku dodatno smanjuje tanki slučaj. Pojedinačni pozitivni ulaz ne mora biti mali. Za fiksni duboki pojas na torusu ne primjenjujemo integralnu konstantu iz (2) na njegovu diskretnu sumu.

**NUMERIČKA kontrola širine.** Iz spremljenih globalno zbrojenih polunormi uzimamo $s_h^2=Z_h/E_h$ i $d_h^2=-VZ_h/(2\nu Z_h)-s_h^2$, gdje je $VZ_h$ potpisani diskretni viskozni rad. Na 128³ između prvog i zadnjeg presjeka s za cijelo polje ide od 3,890 do 3,901, a d od 6,100 do 6,379. Za M i cijeli V zajedno s ide od 6,542 do 6,733, a d od 5,263 do 5,601. Ovaj prozor ima širok spektar. To su deskriptivni momenti izvornog operatora. Za rez V samo do 32 trebali bi dodatni podaci. Ovdje se ne upotrebljava druga grana (2) kao diskretni certifikat.

## 5. Kumulativni napad na H bez resetiranja

Uzmimo glatku putanju prije mogućeg konačnog $T_*$ s $Z=\|\nabla u\|^2/2>0$. Neka je
$$
\eta=G/(2Z),\quad b_*=\min\{(2\pi)^{-1/2},\sqrt{d/s}\},
\qquad \mathcal A=\eta^3 d^3 b_*^2.
$$
Za nulti odabir definiramo $\mathcal A=0$. Odabir može biti mjerljiv i drukčiji u svakom trenutku. Računa se trenutna grupa rada u **globalnoj** jednadžbi, ne derivacija pomične pohrane. Za svaku mjerljivu vremensku množinu I do kraja prefiksa vrijedi
$$
\int_I\frac{|T|}{Z}\,dt
\le 2^{3/2}\left(\int_I Z\,dt\right)^{1/2}
\left(\int_I\mathcal A\,dt\right)^{1/2}. \tag{3}
$$
Prvi integral s desne strane ima jednu običnu energetsku ogradu $E(a)/(2\nu)$. Cijena $\mathcal A$ ovisi samo o stvarnim kvadratnim momentima odabranog spektra i njegovu udjelu. Ne sadrži Y, H, tlak kao slobodan podatak ili nepoznati predznak T.

**UVJETNO.** Ako je $\int^{T_*}\mathcal A<\infty$ za cijelo $v=u$, rast $\log Z$ je omeđen po (3) i slijedi standardni jaki nastavak. Za pojedinačnu grupu neka je $R=Y-T$ uključujući **sve** ostale članove i cijelu viskoznost. Uvjet $\sup_{t<T_*}\int_a^t R/Z<\infty$ uz istu konačnost za odabranu grupu također je dovoljan. Pri tom se svi negativni povratci čuvaju. Na podklasi gdje na fronti za veliku razinu vrijedi $T\ge\delta Y$, $\delta>0$, dovoljna je konačnost $\int_{\mathcal F}\mathcal A$ na tom repu. To se ne zaključuje iz TG udjela.

**Uvjet za izvorni logaritamski cilj.** Na fronti $\mathcal F$ gdje se dosežu nove razine, $d\rho=Y\,dt/Z$ i $\rho=\log(\max_{a\le v\le t} Z(v)/Z(a))$. Ako je $T\ge\delta Y>0$, slijedi
$$
H\le \frac{\sqrt{2}}{\delta}\sqrt{\mathcal A/Z}.
$$
Stavimo $g(\rho)=(1+\rho)(1+\log(1+\rho))$. Neovisna spektralna ograda $\mathcal A\le C Zg(\rho)^2$ na tim razinama daje $L_H\le \log g(\rho)+C'$ za fiksni prag $h_0$. Na $J\log 2\le\rho\le2J\log 2$ to daje upravo $\overline L_{H,J}\le\log J+\log(1+\log J)+C''$ ako su sve dovoljno kasne nove razine pokrivene. Za cijelu proizvodnju $\delta=1$ automatski jer $Y=\langle Lu,F\rangle-\nu\|Lu\|^2$. Nisu potrebne pretpostavke o predznaku izvan fronte.

**Neovisna provjera s punom viskoznošću.** Uzmimo sada samo cijelo polje $v=u$. Budući da je $\|Lu\|^2=2Z(s^2+d^2)$, (2) daje na svakom vremenu
$$
H\le\sqrt{2/Z}\,d^{3/2} b_* -\nu(s^2+d^2)/Z .
$$
Na fronti mora vrijediti $2Z d^3 b_*^2>\nu^2(s^2+d^2)^2$. Posebno iz dviju grana minimuma slijedi
$$
\left(\frac{\nu^2 s^5}{2Z}\right)^{1/4}<d<\frac{Z}{\pi\nu^2}.
$$
Donja ograda koristi $b_*^2\le d/s$, gornja $b_*^2\le1/(2\pi)$. Kako je $s^2=Z/E$, prva je najmanje $\nu^{1/2} Z^{3/8}/(2^{1/4} E^{5/8})$. Ako energija teži nuli uvjet je stroži. To vrijedi za širinu cijelog polja na novim razinama. Primjena iste nužne donje ograde na sam lokalni M,M ulaz bila bi pogrešna. Viskoznost je ovdje zadržana u jednoj bilanci za H, bez dodavanja nove cijene u (3).

**Nužna cijena iznimaka.** Za fiksne $\delta,C>0$ neka su dobre one razine koje ispunjavaju oba upravo navedena uvjeta. Njihova mjera $\int_{\mathrm{dobre}}d\rho/g(\rho)$ je konačna jer na njima vrijedi $H\le C' g(\rho)$ i $\nu\, d\rho/H=2\nu Z\,dt$. Cijeli red $\int_0^\infty d\rho/g(\rho)$ divergira. Stoga bi na singularnom završetku za **svaki** takav C i $\delta$ morala ostati beskonačna ta mjera na uniji dvaju sektora

1. grupa s povratnim radom više ne daje udio $\delta Y$,
2. $\mathcal A>CZg(\rho)^2$, uz dostatnu širinu i spektralni udio čak i kad je s vrlo velik.

Dopušteni su proizvoljno izmiješani povratci. Za cijeli izvor preostaje samo drugi sektor. Ova ocjena ne oduzima disipaciju drugi put i ne zahtijeva novi početak pri povratu. **OPEN** ostaje ograničiti taj sektor ili cikluse koji ga zamjenjuju. U širokom spektru d može biti velik, a poznata konačnost $\int Z$ ne ograničava $\int\mathcal A$. Posebno time nismo dokazali nejednakost (4) za svježi izvor.


## 6. GENESIS · isti zonski M,M izvor u svim kasnijim prijemima

Slijedi odvojen test za (4). Ovdje nije potrebno da trenutačni T dominira. Preuzimamo [točni (G1), procjenu (G10) i oznake](H_SIGNED_BLOCK_SOURCE_AUDIT.md). Za dovršeni blok neka su $t_e=t_{2J}$, $w=w_J$ i
$$
\mathfrak D_J=9J\log(2)/4+\Delta_J+\int_{\mathcal J\cap[a,t_e]} w D_0/\mu .
$$
Jedan solenoidalni test $W_J$ zbraja sve kasnije prijeme, s težinom na kraju stvarnog toplinskog prozora. Lijeva strana (4) je $\int_a^{t_e}\langle F,W_J\rangle-\mathfrak D_J$. Na mogućoj singularnoj povijesti zato
$$
\liminf_J\mathfrak D_J^{-1}\int_a^{t_e}\langle F,W_J\rangle\ge 1. \tag{4a}
$$
Koristimo samo prethodni smjer gornje usporedbe s potpisanim svježim radom. Nema zamjene točnog brojnika svježim u identitetu. $W_J$ sadrži punu deformaciju, projekcije tlaka, komutator, oba vremenska redoslijeda izvora, rub i sve povratke.

### Zajednička projekcija u prostoru trojke brzina

Na svakom vremenu izvora r neka su $\mathbf u=(u_L,u_M,u_V)$ tri disjunktna spektralna dijela cijelog polja. Mogu ovisiti o r. Pišimo $N_{pq}=-(u_p\cdot\nabla)u_q$. Za mjerljive realne koeficijente $a_{jpq}$ modula najviše 1 i particiju $\sum_j\chi_j=1$, $\chi_j\ge0$, definirajmo
$$
X_{pq}=\Pi\left[\left(\sum_j a_{jpq}\chi_j\right)W_J\right],\qquad
I_J(a_{jpq})=\int_a^{t_e}\sum_{p,q}\langle N_{pq},X_{pq}\rangle\,dr .
$$
To je točno testiranje izvornih $\Pi(\chi_j\Pi N_{pq})$ na $W_J$. Projekcija iza množenja s oznakom ključna je za lokalni tlak. Za sve koeficijente jedan dobivamo puni rad u (4a). Za jedan koeficijent $a_{A,M,M}=1$ i ostale nula dobivamo **sve buduće prijeme** izvora A,M,M. To nije trenutačna ćelija A→B,V,V. Za određeni podskup budućih prijema prvo treba konstruirati odgovarajući dio adjungiranog testa iz istih izlaznih i primateljskih maski.

Za svaki p smijemo izabrati jedan glatki skalarni potencijal $G_p(r,z_L,z_M,z_V)$ na prostoru svih triju brzina, s opravdanom integracijom po dijelovima. Na primjer, može se uzeti kompaktno poduprt glatki potencijal s oduzetom konstantom na nuli ili kvadratna forma. Vrijedi
$$
\sum_q\langle N_{pq},\nabla_{z_q}G_p(r,\mathbf u)\rangle
=-\int u_p\cdot\nabla_x[G_p(r,\mathbf u(x))]\,dx=0. \tag{5}
$$
U izrazu s desne strane G nema dodatnu eksplicitnu x-ovisnost. Dopušteno je različito G za svakog advektora. Za $G_M=z_M\cdot z_V$ dobivamo zajedničko poništenje dvaju smjerova kinetičkog prijenosa. Potencijali s miješanim argumentima obuhvaćaju i ovisnost o relativnim orijentacijama. Ne odabiru se proizvoljno nepovezani gradijenti po q. Za prostorno različite potencijale $\sum_i\chi_iG_{ip}$ ostao bi član $\sum_i\int G_{ip}\, u_p\cdot\nabla\chi_i$ koji izostaje samo za zajednički potencijal. U (5) projekcija je već u X, poništenje je na sirovom transportu.

Stavimo $l=(\sum_{pq}|N_{pq}|^2)^{1/2}$, $m=\int l$, $d\pi=l\,dx/m$ za $m>0$ i
$$
e_J(r)^2=\int\sum_{pq}|X_{pq}-\nabla_{z_q}G_p(r,\mathbf u)|^2\,d\pi .
$$
Pri $m=0$ postavimo $e_J=0$. Po točkastom Cauchyju i spektralnoj ortogonalnosti
$$
m\le\int(\sum_p|u_p|^2)^{1/2}(\sum_q|\nabla u_q|^2)^{1/2}
\le2\sqrt{EZ},\qquad
\int_b^{t_e}m^2\le [E(b)^2-E(t_e)^2]/\nu . \tag{6}
$$
Nema faktora devet ni faktora broja zona u m. Veličina samog ostatka e može ovisiti o broju pojaseva. Za sam M,M moguće je zadržati samo $|N_{MM}|$ i gradijent funkcije $G_M(r,z_M)$. Istom jednadžbom po vremenu izvora dobivamo
$$
|I_{J,[b,t_e]}|\le\sqrt{[E(b)^2-E(t_e)^2]/\nu}\,
\|e_J\|_{L^2(b,t_e)} . \tag{7}
$$
Ovo je jedna primjena energije za unaprijed odabrani zajednički test. Ne zbrajamo devet zasebnih procjena.

### Zašto je dovoljan veliki O na podnizu

Za svaki fiksni $b<T_*$ norma $\|W_J(r)\|_2$ je uniformno omeđena za $a\le r\le b$. U dokazu (G10) rani prijemi do $b'\in(b,T_*)$ imaju fiksni kompaktni prsten i lokalnu glatkoću. Kasniji prijemi imaju za svaku ljusku $k$ ogradu $C k^{-1/2}(1+k)^{13/3}e^{-\nu k^2(b'-b)}$ i fiksnu pozitivnu donju granicu k. Kvadrati su sumabilni. Za tri spektralna dijela $N_{pq}$ su na ranom prefiksu omeđeni u $L^2$ jer $\|u_p\|_\infty\le (2\pi)^{-3/2}\|\widehat u\|_1$ i $\|\nabla u_q\|_2\le\sqrt{2Z}$. Dovoljna je lokalna glatkoća od a, ili integrabilna $H^2$ norma uz lokalno omeđenu $H^1$ normu. Zbog kontraktivnosti projekcije i oznaka stoga je i rani dio svakog takvog $I_J$ omeđen s konstantom koja može ovisiti o b.

Ako na podnizu $\|e_J\|_{L^2(a,t_e)}=O(\mathfrak D_J)$, podijelimo s $\mathfrak D_J$, prvo uzmemo limes po J pri fiksnom b, a zatim $b\uparrow T_*$. U (7) faktor energije nestaje jer E ima konačan lijevi limes, bio on nula ili pozitivan. Slijedi na tom podnizu
$$
I_J(a_{jpq})=o(\mathfrak D_J). \tag{8}
$$
Vrijedi i za infimum po dopuštenim mjerljivim potencijalima do proizvoljne aditivne jedinice. Čak i kada uvjet zakaže za cijeli izvor, (8) uklanja pojedini odabrani kanal kao nositelja nužnog reda ako za njega prolazi.

**Nužnost.** Na singularnoj povijesti infimum norme e za puni test podijeljen s $\mathfrak D_J$ mora težiti beskonačnosti. Za M,M iz A isti zaključak vrijedi ako bi taj konkretni potpisani dio imao pozitivan donji udio $\mathfrak D_J$ pri svim dovoljno kasnim J. Ako takav udio ne postoji, nije dopušteno prenijeti 94,43 % na taj dio. U cijelom računu ostatak $(I_{\rm svi}-I_{A,MM})$ zadržava stvarni predznak.

## 7. Dodatni test sa simetričnim tenzorom · moguća cijena terminalnog ruba

Ovdje se testira samo **puni izvor**. Spojimo (8) s [toplinskom matričnom bilancom](MIDDLE_CORE_ZONAL_TENSOR_PARABOLIC_BALANCE.md). Neka je $B_J$ simetričan, $m_J I\le B_J\le M_J I$, $\partial_r B_J+\nu\Delta B_J=0$ na cijelom prefiksu bez resetiranja. U prethodnom testu za sve parove stavimo $X_{pq}=\Pi(W_J-B_J u)$. Težina e sada mjeri preostali transport nakon tog oduzimanja.

Uvedimo stvarni slabi trag $u_*$ pri $T_*$ i
$$
E_*=\lim_{r\uparrow T_*}E(r),\qquad
e_* = E_*-\tfrac12\|u_*\|_2^2\ge0 .
$$
Slabi trag postoji jer je $\|u\|_2$ omeđena, $\|F\|_{3/2}\le CZ$ vremenski integrabilna, a $\Delta u$ se može upariti s glatkim testom preko u. Slijedi konvergencija na gustom skupu testova i zatim u slabom $L^2$ smislu. Ne pretpostavljamo jaku konvergenciju.

**DOKAZANO.** Ako je na podnizu $\|e_J\|_{L^2}=O(\mathfrak D_J)$ i $S=\limsup (M_J-m_J)/\mathfrak D_J<\infty$ na tom istom podnizu, tada
$$
\limsup_J \mathfrak D_J^{-1}\int_a^{t_e}\langle F,W_J\rangle
\le S e_* . \tag{9}
$$
Za dokaz najprije oduzmimo $m_J I$ od B jer je $\langle F,u\rangle=0$. U svakom $G_p$ dodamo $m_J|\sum_q z_q|^2/2$ i time e ostaje isti. Sada je $C_J=(B_J-m_J I)/\mathfrak D_J$ pozitivan i omeđen s $S+o(1)$ u smislu gornje ograde.

Rani dio testiramo na cijelom $W_J$ po (G10), bez pokušaja zasebne kontrole ranog $B_Ju$. Na kasnom dijelu $[b,t_e]$ primijenimo (7) na ostatak. Za dio s $C_J$ fiksirajmo glatki kompaktni v koji aproksimira $u_*$ u $L^2$, pa stavimo $w=u-v$. Doprinos $\int_b^{t_e}\langle F,C_Jv\rangle$ omeđen je s $C_v\int_b^{T_*}Z$, koji nestaje pri $b\uparrow T_*$. Za w vrijedi
$$
\begin{aligned}
\int_b^{t_e}\langle F,C_Jw\rangle
={}&\left[\tfrac12\int w^T C_Jw\right]_b^{t_e}
 +\nu\sum_l\int_b^{t_e}\int(\partial_l w)^TC_J(\partial_l w)\\
 &-\nu\int_b^{t_e}\langle\Delta v,C_Jw\rangle .
\end{aligned}
$$
Ovdje je $F=w_t-\nu\Delta w-\nu\Delta v$. Toplinski defekt nestaje, a donji rub u gornjoj ogradi ima povoljan predznak. Viskozni član je omeđen s $C\int_b^{T_*} Z+C_v(T_*-b)$, zadnji s $C_v(T_*-b)$. Ostaje gornji rub s limesom odozgo najviše $S(E_*-\langle u_*,v\rangle+\|v\|_2^2/2)$. Šaljemo redom J, zatim b i tek onda $v\to u_*$, čime dobivamo (9). Za grube završne toplinske oznake slijedi ista procjena regularizacijom iznutra kao u izvornom radu. Za stvarne materijalne oznake toplinski defekt općenito ostaje. Ovaj dokaz ih ne zamjenjuje u empirijskoj matrici.

**UVJETNO.** Na mogućem singularnom nizu takva aproksimacija zahtijeva $1\le S e_*$ po (4a). Dakle za ograničen raspon $M_J-m_J$ dovoljan bi bio red $O(\mathfrak D_J)$ za ostatak. Čak i uz raspon reda $\mathfrak D_J$ isti zaključak vrijedi ako je $S e_*<1$, posebno pri $E_*=0$ ili pri jakom tragu. Ako $E_*>0$ bez jakog traga, defekt se ne smije izostaviti. Ovo je ograda istog rada prema jednoj završnoj cijeni. Nikakva terminalna energija nije unaprijed isključena.

**OTVORENO.** Treba iz dinamike ograničiti širinu i vrijeme na iznimnim razinama iz §5 ili dokazati dovoljno dobru zajedničku aproksimaciju stvarnog odziva iz §6–7. Negativni povrat u M može biti snažan, slab ili promijeniti znak. Numerička dominacija jedne ćelije ne odlučuje ni o jednom od tih uvjeta.

## Ponavljanje

U direktoriju spatial_zone_replay pokrenuti naredbu `python mm_cycle_audit.py` za provjeru ili `python mm_cycle_audit.py --write` za obnovu dodatnih izvoda. Za tablice su korišteni Python 3.12.14, NumPy 2.3.5 i SciPy 1.17.0. Slika se ponavlja s matplotlibom i naredbom `python mm_cycle_plot.py`. [Potpisani uzorci](spatial_zone_replay/mm_signed_samples.csv) · [32 kontrole kvadrature ukupnih kanala](spatial_zone_replay/mm_zone_controls.csv) · [rezultati i egzaktni kontratestovi](spatial_zone_replay/mm_cycle_results.json). Skripta provjerava i radijalni integral za sedam omjera d/s. To je kontrola formule uz analitički dokaz. Nijedna tablica ne daje intervalni certifikat kontinuirane evolucije.
