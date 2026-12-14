# VORTEX-DECAY01 · Koliko mora trajati slabljenje napajanja vrtloga?

14. 12. 2026. · [Kod i mjerenja](../evidence/VORTEX-DECAY01/) · [Prethodni rezultati u Fourierovu prostoru](RAW-SHELL-NS03.md)

**Glavni rezultat.** Mjera jake vrtložnosti prepolovi se kad se nakupi $\ln 2$ relativnog gubitka. Pritom rastezanje može ostati pozitivno i može privremeno biti jače od trenja. Za pad i najjače točke ispod zadanog praga izvodimo drugu nejednakost na $\mathbb R^3$. Dovoljno trajanje slabog napajanja može se procijeniti unaprijed iz energije, viskoznosti i dvaju pragova. Još treba dokazati da sama dinamika proizvoljnog toka osigurava potrebnu kontrolu rastezanja.

![Rastezanje, viskozni gubitak i promjena jake vrtložnosti](../evidence/VORTEX-DECAY01/NS04.svg)

## 1. Što se fizički gasi

Za glatko rješenje nestlačivih Navier–Stokesovih jednadžbi bez vanjske sile neka su

$$
\omega=\nabla\times u,\qquad \rho=|\omega|,\quad \xi=\omega/\rho,\quad
S=(\nabla u+\nabla u^\top)/2,\qquad \alpha=\xi^\top S\xi .
$$

Smjer $\xi$ upotrebljavamo samo za $\rho>0$. Rotacija jednadžbe uklanja tlak iz jednadžbe za $\omega$, ali je dinamika $u$ i dalje potpuna. Iz $D_t\omega=S\omega+\nu\Delta\omega$ i $\xi\cdot\Delta\omega=\Delta\rho-\rho|\nabla\xi|^2$ slijedi

$$
(\partial_t+u\cdot\nabla-\nu\Delta)\rho
=\underbrace{(\alpha-\nu|\nabla\xi|^2)}_{\beta}\rho .
$$

Pozitivna $\alpha$ znači istezanje u smjeru vrtložnice. Promjena smjera vrtložnosti u prostoru plaća se članom $\nu|\nabla\xi|^2$. Dio $\nu\Delta\rho$ može lokalno unositi vrtložnost i kad se element fluida prestane istezati. Zato sama odsutnost vanjske sile, pa ni prestanak rastezanja u jednoj točki, ne jamči trenutačan pad u toj točki.

Odaberimo fiksni prag $h>0$ i pratimo sva područja $D_h(t)=\{x:\rho(x,t)>h\}$. Neka su

$$
q=(\rho-h)_+,\qquad Z_h(t)=\frac12\int q^2\,dx .
$$

$Z_h$ mjeri kvadrat prekoračenja praga vrtložnosti. To nije kinetička energija. Ako postoji više jezgri, mjera ih uključuje sve. Za izoliranu komponentu isti lokalni račun vrijedi dok je možemo pratiti odvojeno i rub joj je na razini $h$. Kod spajanja ili razdvajanja koristimo ukupni $Z_h$. Na torusu rabimo prostorne prosjeke, na $\mathbb R^3$ fizičke integrale.

Množenje s $q$ uklanja problem nepoznate brzine ruba jer na rubu $q=0$. Advekcija se poništava zbog $\nabla\cdot u=0$. Integracija po dijelovima daje

$$
Z_h'=P_h-L_h,\qquad
P_h=\int_{D_h}q\rho\,\alpha,\qquad
L_h=\nu\int|\nabla q|^2+\nu\int_{D_h}q\rho|\nabla\xi|^2\ge0 .
$$

Identitet se može dobiti i aproksimacijom pozitivnog dijela glatkim funkcijama. Zato ne traži fiksnu cijev ni očuvanje oblika vrtloga. $P_h$ uključuje pozitivno i negativno rastezanje. Mehanička snaga kroz granicu prostorne cijevi bila bi druga veličina, koja uključuje i rad tlaka.

## 2. Koliko dugo mora trajati manjak

Na svakom intervalu na kojem je $Z_h>0$ vrijedi egzaktno

$$
\log\frac{Z_h(s)}{Z_h(t)}
=\int_s^t\frac{L_h-P_h}{Z_h}\,d\tau.
$$

Za pad na polovicu početne vrijednosti desna strana mora dosegnuti $\ln 2$. Svaki povrat napajanja koji nadvlada gubitke oduzima dio već nakupljenog iznosa. Ako je $Z_h=0$, treba upotrijebiti izvornu bilancu bez dijeljenja.

Za $L_h>0$ definirajmo efektivnu duljinu $\ell_h^2=2\nu Z_h/L_h$. Ona opisuje gradijente iz bilance i može se razlikovati od vanjskog polumjera vrtloga. Ako tijekom cijelog promatranog dijela vrijedi $\ell_h\le\ell_*$ i $P_h\le\theta L_h$, $0\le\theta<1$, onda

$$
Z_h(t)\le Z_h(s)e^{-2(1-\theta)\nu(t-s)/\ell_*^2},\qquad
T_{1/2}\le\frac{\ell_*^2\ln 2}{2(1-\theta)\nu}.
$$

Zadnja tvrdnja pretpostavlja da uvjeti traju barem do prepolovljenja ili do navedenog roka. Kada se napajanje ugasi, $\theta=0$. Ako pokriva do 80 % gubitka, dovoljan rok postaje pet puta dulji uz istu ogradu duljine. Smanjivanje te duljine na polovicu smanjuje rok četiri puta.

**Kako izbjeći nepoznatu duljinu.** Na $\mathbb R^3$ po Faber–Krahnovoj nejednakosti za $q\in H^1_0(D_h)$ vrijedi

$$
L_h\ge 2\nu c_F |D_h|^{-2/3} Z_h,\qquad c_F=\pi^2(4\pi/3)^{2/3}.
$$

Konstanta je prva Dirichletova svojstvena vrijednost kugle jediničnog volumena. Vrijedi $q\in H^1_0(D_h)$ aproksimacijom s $(\rho-h-\epsilon)_+$ i prostornim odrezivanjem. Za $E=\frac12\|u\|_2^2$ iz $-E'=\nu\int\rho^2$ slijedi $\int_s^t|D_h|\,d\tau\le [E(s)-E(t)]/(\nu h^2)$. Konveksnost $v^{-2/3}$ zato daje, uz istu pretpostavku $P_h\le\theta L_h$ i $\Delta E=E(s)-E(t)>0$,

$$
\log\frac{Z_h(s)}{Z_h(t)}
\ge 2(1-\theta)\nu c_F(t-s)^{5/3}
\left(\frac{\nu h^2}{\Delta E}\right)^{2/3}.
$$

Za unaprijed dovoljnu ogradu smijemo zamijeniti $\Delta E$ većim $E(s)$. Izvod je za $Z_h>0$ do promatranog trenutka. Ako indeks ranije padne na nulu, već se prepolovio. Ova euklidska konstanta nije izravno primijenjena na torus.

### Dovoljan vremenski uvjet koji dopušta novo napajanje

Neka na razmatranom intervalu prije prvog prepolovljenja vrijedi

$$
\int_s^t \frac{[P_h-\theta L_h]_+}{Z_h}\,d\tau\le B .
$$

Ovo dopušta i razdoblja rasta. Razdvojimo $L_h-P_h=(1-\theta)L_h-(P_h-\theta L_h)$. Odbijanjem najviše $B$ od prethodne donje ograde dobiva se sljedeći **dovoljan rok od početka promatranja** na $\mathbb R^3$.

$$
\boxed{T_{1/2}\le\frac{1}{\nu}
\left(\frac{\ln2+B}{2(1-\theta)c_F}\right)^{3/5}
\left(\frac{E(s)}{h^2}\right)^{2/5}.}
$$

Precizno, ako rješenje i ograda za dodatni dotok vrijede do tog roka, mora postojati trenutak prepolovljenja do tada. Za provjeru bez nepoznatog nazivnika prije prvog prepolovljenja dovoljno je $\int [P_h-\theta L_h]_+\le B Z_h(s)/2$. Kod potpunog prekida pozitivnog neto rastezanja uzimamo $B=\theta=0$. Nema pretpostavke stalnog oblika ni zadanog polumjera. Ova procjena ne jamči da se nakon tog trenutka jezgra neće ponovno pojačati.

## 3. Jači zaključak za najjaču točku u cijelom prostoru

Pad integrala može sakriti uski vrh. Zato uvodimo zaseban uvjet za $\Omega(t)=\|\omega(t)\|_\infty$. Na $\mathbb R^3$ neka je $b(t)$ integrabilna gornja ograda za $\beta$ na $D_h(t)$, uz moguć negativni predznak. Ako je skup prazan, možemo staviti $b=0$. Za fiksni početak $s$ neka su

$$
I(r,t)=\int_r^t b(\tau)\,d\tau,\qquad
M(t)=\max_{s\le r\le t} I(r,t),\qquad H(t)=h\,e^{M(t)} .
$$

Maksimum uključuje $r=t$, pa je $M\ge0$. Tako se čuva posljednji val pojačanja. Duga ranija stanka ne može sakriti kasniji nalet. Iz zapisa primitivne funkcije umanjene za njezin dotadašnji minimum slijedi $H'\ge bH$ gotovo svuda. Na $\rho>H$ vrijedi $\beta\le b$. U distribucijskom smislu $z=(\rho-H)_+$ stoga zadovoljava

$$
(\partial_t+u\cdot\nabla-\nu\Delta)z\le b(t)z .
$$

Konveksna aproksimacija pozitivnog dijela daje ispravan znak na rubu. Za propagator pasivne advekcije i difuzije s istim glatkim nestlačivim poljem vrijedi $\|U(t,r)\|_{2\to\infty}\le C_N[\nu(t-r)]^{-3/4}$. Usporedba daje

$$
[\Omega(t)-H(t)]_+\le C_N e^{I(r,t)}
[\nu(t-r)]^{-3/4}\|\omega(r)\|_2 .
$$

Kvadriramo, množimo s $[\nu(t-r)]^{3/2} e^{-2I(r,t)}$ i integriramo po svim $r\in[s,t]$. Iz energetske jednakosti slijedi

$$
\Omega(t)\le H(t)+C_N\sqrt{
\frac{\Delta E}{\nu\int_s^t [\nu(t-r)]^{3/2}e^{-2I(r,t)}\,dr}
}
\le e^{M(t)}
\left(h+C_*\frac{\sqrt{\Delta E}}{[\nu(t-s)]^{5/4}}\right),
\quad C_*=\sqrt{5/2}\,C_N .
$$

Ako je $M(t)\le m$ i ciljna vrtložnost $H_*>h e^m$, dovoljan uvjet za $\Omega(t)\le H_*$ glasi

$$
t-s\ge\nu^{-1}\left(\frac{C_*\sqrt{E(s)}}{H_*e^{-m}-h}\right)^{4/5}.
$$

Ovaj put tražimo ogradu **u svim jakim točkama**, a ne samo na ukupnoj proizvodnji. U slučaju bez pozitivnog efektivnog rastezanja iznad $h$ vrijedi $m=0$. Ne dobivamo nestanak svake vrtložnosti u konačnom vremenu.

**Provjera konstante.** Za unitarni Fourier i svaki $R>0$ vrijedi $\|f\|_2^2\le R^3\|f\|_1^2/(6\pi^2)+R^{-2}\|\nabla f\|_2^2$. Prvi član postavimo na $2\|f\|_2^2/5$. Dobije se $\|\nabla f\|_2^2\ge c_N\|f\|_2^{10/3}\|f\|_1^{-4/3}$, $c_N=(3/5)(12\pi^2/5)^{2/3}$. Integracija jednadžbe za kvadrat $L^2$ norme uz $L^1$ kontrakciju daje ogradu $1\to2$ s $C_N=(3/(4c_N))^{3/4}$. Isti račun za vremenski obrnuti adjungirani problem daje dualnu ogradu $2\to\infty$. Stoga možemo uzeti $C_*\simeq0{,}384058181$. Za sigurnu decimalnu gornju ogradu uzeti 0,385.

## 4. Što bi bilo dovoljno za nastavak glatkog rješenja

Točkasti maksimum $b$ može biti pregrub. Na skupu $D_h$ definirajmo gornju vrijednost Rayleighova kvocijenta

$$
\lambda_h(t)=\sup_{0\ne\phi\in H^1_0(D_h)}
\frac{\int\beta\phi^2-\nu\int|\nabla\phi|^2}{\int\phi^2}
$$

i stavimo $\lambda_h=0$ na praznom skupu. Ovdje su dobitak rastezanja i cijena gradijenta na istom području. Kratak i vrlo uzak vrh može imati visoku $\alpha$, ali i skupu prostornu koncentraciju. Iz $q\rho=q^2+hq$ dobivamo

$$
Z_h'\le 2\lambda_h Z_h+h\int_{D_h}\beta q
\le 2\lambda_h Z_h+\frac{h}{\sqrt2\,\nu}(-E').
$$

Zadnji korak koristi $\beta\le |S|_F$, $\|S\|_2=\|\omega\|_2/\sqrt2$ i $\|q\|_2\le\|\omega\|_2$. Ako za jedan fiksni prag $h$ na konačnom intervalu vrijedi

$$
\sup_{0\le r\le t<T}\int_r^t\lambda_h(\tau)\,d\tau\le A<\infty,
$$

onda $Z_h(t)\le e^{2A}[Z_h(0)+hE(0)/(\sqrt{2}\nu)]$. Time je nastavak uvjetno osiguran. Doista, za $Y=\|\omega\|_2^2$ i $X=\|\nabla\omega\|_2^2$ dobivamo iz pune jednadžbe

$$
\tfrac12Y'+\nu X\le h\|S\|_2\|\omega\|_2+
\|q\|_2\|S\|_4\|\omega\|_4
\le \tfrac{\nu}{2}X+C(h+\nu^{-3}\|q\|_2^4)Y .
$$

Interpolacija $L^2$ i $L^6$ i Soboljevljeva nejednakost daju srednji produkt najviše $C\|q\|_2Y^{1/4}X^{3/4}$ jer $\|\nabla S\|_2\le\|\nabla\omega\|_2$. Gronwall i lokalna teorija u $H^1$ zatim daju nastavak. Pretpostavljamo glatke početne podatke konačne energije i enstrofije, bez sile.

**Otvoreno.** Potrebno je iz samog operatora dokazati ogradu za vremenske integrale $\lambda_h$. Konačna energija kontrolira izvor s faktorom $h$, ali zasad ne i navedeni eksponent. Periodički pokusi u nastavku mjere bilancu $Z_h$, a ne cijeli spektar Rayleighova kvocijenta.

Mjesto na kojem se uobičajena procjena zaustavlja vidi se izravno. Za $\|\phi\|_2=1$ vrijedi $\int\beta\phi^2\le C\|S\|_2\|\nabla\phi\|_2^{3/2}$. Nakon oduzimanja viskoznog člana i maksimiziranja po $\|\nabla\phi\|_2$ dobiva se $\lambda_h\le C\nu^{-3}\|\omega\|_2^4$. Energija ograničava integral **druge** potencije te norme. Za poboljšanje treba zadržati predznak rastezanja, smjer vrtložnosti i veličinu aktivnog područja.

## 5. Primjer točnog gašenja i pet numeričkih pokusa

**Provjera s točno poznatim vremenom.** Na torusu uzmimo

$$
u=a(t)(\sin kx\cos ky,-\cos kx\sin ky,0),\qquad
a(t)=a_0 e^{-2\nu k^2t}.
$$

Ovo polje ima zatvorene vrtložne ćelije. Konvekcija je gradijent koji poništava tlak $p=a^2(\cos 2kx+\cos 2ky)/4$. Vrtložnost je aksijalna, njezino rastezanje je nula i $\Omega=2ka(t)$ za $a_0>0$. Kod $k=4$, $\nu=0{,}01$, $a_0=3$ vrh pada s 24 na 12 u $t=\ln 2/0{,}32\simeq2{,}1661$. U tom se trenutku fluid i dalje kreće. Primjer je periodički, neovisan o trećoj koordinati.

**Pokusi s punom 3D dinamikom.** Ponovljena su polja original i reverse iz [NS03](RAW-SHELL-NS03.md) na $[0,2\pi]^3$, s $\nu=0{,}01$ i punim nelinearnim operatorom. Metoda je Fourier–Galerkin s rezom $\max |k_j|<N/3$ i RK4. Polja se nisu umjetno gasila. Mjerili smo promjenu spontanog napajanja. Ispitani pragovi su 0, 8, 12, 16, 20 i 24. Prag 12 izabran je za prikaz jake aktivnosti prisutne u oba početna polja. Vrijeme polovice je prvi prijelaz ispod polovice opaženog vrha, linearno interpoliran. Vrijeme kad nestane posljednje prekoračenje prvi je uzorak poslije posljednjeg aktivnog uzorka u simulaciji.

| Polje | N | Korak | Do t | Vrh $Z_{12}$ u t | Polovica u t | Ispod ili na 12 na svim čvorovima od t |
|---|---:|---:|---:|---:|---:|---:|
| Prvo | 72 | 0,01 | 2 | 0,25 | 0,4370 | 1,15 |
| Prvo | 72 | 0,005 | 1,2 | 0,25 | 0,4370 | 1,15 |
| Prvo | 96 | 0,01 | 2 | 0,27 | 0,4630 | 1,13 |
| Prvo | 128 | 0,01 | 0,6 | 0,26 | 0,4639 | izvan zapisa |
| Obrat | 96 | 0,01 | 2 | 0 | 0,3740 | 1,24 |

U obratu se vrh za ovaj prag nalazi na početku. Ta vremena vrijede za zadani prozor. Na $72^3$ prepolovljeni vremenski korak mijenja $Z_{12}$ na zajedničkim uzorcima najviše za $5{,}92\cdot10^{-7}$. Razlika između $96^3$ i $128^3$ kroz prvih 0,6 iznosi najviše 0,01083. Za $128^3$ vremenski je uzorak 0,02, za ostale 0,01.

Za $128^3$ između 0,30 i 0,60 dobivamo

| Veličina | Vrijednost |
|---|---:|
| $Z_{12}$ na početku i na kraju | 4,05513 i 0,88031 |
| Relativni pad | 78,29 % |
| Integral proizvodnje rastezanjem | 7,11183 |
| Integral viskoznog gubitka | 10,28880 |
| Integral popravka zbog projekcije i uzorkovanja | +0,00949 |
| Preostala razlika promjene i trapezne kvadrature | −0,00734 |
| Integral $(L-P)/Z$ | 1,52744 |
| Logaritam omjera početne i završne mjere | 1,52746 |

Na $96^3$ pad iznosi 78,27 %. Na $128^3$ svi uzorci promatranog dijela imaju $0<P_{12}<L_{12}$. Na koraku od 0,26 do 0,28 viskoznost preuzima prevagu. Pri $t=0{,}50$ je $P_{12}=18{,}99$ i $L_{12}=30{,}47$. Prigušenje ne zahtijeva prekid svakog rastezanja.

**Numerički ostatak.** Za diskretni operator $N_N$ dodatno se mjeri $R=\langle q\xi\cdot\mathrm{curl}\,N_N\rangle-P_h$. U diskretnoj bilanci vrijedi $Z'_h=P_h-L_h+R$, gdje je $L_h=-\nu\langle q\xi\cdot\Delta\omega\rangle$. Provjera preko gradijenata je zasebna i provodi se svakih 0,1. U prikazanom intervalu na $128^3$ integral $R/Z$ iznosi +0,00358, a razlika zbog vremenske kvadrature logaritma +0,00360. Bliskost brojeva 1,52744 i 1,52746 djelomično je posljedica poništenja dviju pogrešaka. Za $72^3$ integral $R$ iznosi −0,98936 pa je ta mreža preslaba za preciznu lokalnu bilancu. Na drugom polju $96^3$ integral $R$ je −0,07679 uz ukupnu promjenu −0,38392, pa je i tu potreban oprez.

## 6. Može li se vrh pojačati dok integral pada?

**Da, u ovom numeričkom primjeru.** U prvom polju $128^3$ od 0,50 do 0,60 mjera $Z_{12}$ pada s 1,61310 na 0,88031 (−45,43 %). Najveća vrtložnost na čvorovima poraste s 18,2093 na 20,0137 (+9,91 %). Mjesto maksimuma smije se promijeniti. Nismo identificirali istu česticu ni istu vrtložnu cijev.

Da bismo izdvojili učinak konačnog broja čvorova, u dvije zasebne integracije ponovno smo izračunali Fourierove koeficijente u oba vremena. Isti polinom vrednovan je na gušćoj mreži od $m^3$ čvorova. Za trilinearnu interpolaciju vektorskog polja vrijedi

$$
\max_{\rm mreža}|\omega_N|\le\|\omega_N\|_\infty
\le\max_{\rm mreža}|\omega_N|+
\frac{\pi^2}{2m^2}\sum_k |k|^2|\widehat\omega_N(k)|.
$$

U jednom smjeru pogreška linearne interpolacije je najviše $(2\pi/m)^2\|\partial_{ii}\omega_N\|_\infty/8$. Zbrajanjem po trima smjerovima koristeći kontrakciju interpolacije u supremumskoj normi i zatim Fourierovu trokutnu nejednakost dobiva se prikazana ograda.

| Mreža integracije | Korak | Mreža provjere | Gornja ograda vrha u 0,50 | Donja ograda vrha u 0,60 |
|---|---:|---:|---:|---:|
| 96³ | 0,005 | 480³ | 18,678 | 19,920 |
| 128³ | 0,01 | 512³ | 18,652 | 20,013 |

Obje se ograde odnose samo na izračunane trigonometrijske polinome. Račun je u dvostrukoj preciznosti, bez intervalne aritmetike. Gušće vrednovanje ne dodaje nove dinamičke modove. Interpolacija sama ne objašnjava opaženi porast. Pogreška vremenske integracije i odrezanog spektra u odnosu na rješenje kontinuirane jednadžbe i dalje je nepoznata.

## 7. Ponavljanje i izvori

Iz [direktorija provjere](../evidence/VORTEX-DECAY01/) uz NumPy 2 i SciPy, uz susjedne direktorije NS01, NS03 i SIGNED-WINDOW65, pokrenuti sljedeće naredbe.

~~~bash
python core04.py original 72 200
python core04.py original 72 240 --end 1.2 --stride 2 --grad 20
python core04.py original 96 200
python core04.py original 128 60 --end 0.6 --stride 2
python core04.py reverse 96 200
python review04.py core-*.json
python peak04.py 96 0.005 480
python peak04.py 128 0.01 512
python figure04.py
~~~

Za graf dodatno treba Matplotlib. [Svih pet sažetaka](../evidence/VORTEX-DECAY01/review04.json) · [Glavni vremenski niz](../evidence/VORTEX-DECAY01/core-original-128-60.json) · [Provjera 96³](../evidence/VORTEX-DECAY01/peak-96-0.005-480.json) · [Provjera 128³](../evidence/VORTEX-DECAY01/peak-128-0.01-512.json).

Standardna matematička podloga uključuje [smjer vrtložnosti i rastezanje, Constantin i Fefferman](https://iumj.s3-us-west-2.amazonaws.com/abstracts/42034_abs.pdf), [Faber–Krahnovu nejednakost, Brasco, De Philippis i Velichkov](https://arxiv.org/abs/1306.0392), [Nashovu procjenu uz nestlačivu advekciju, Ryzhik](https://math.stanford.edu/~ryzhik/STANFORD/STANF272-15/notes-272-15.pdf) i [lokalni nastavak u H¹, Tao](https://arxiv.org/abs/1108.1165). Izvodi su istraživački zapis primjene tih metoda na DRNAS. Nema tvrdnje o prvenstvu rezultata ni dokaza bezuvjetne globalne regularnosti.
