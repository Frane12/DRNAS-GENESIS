# RAW-SHELL-NS03 · Kada se sitne skale počnu gasiti?

14. 12. 2026. · [Izvedeni kod i zapisi](../evidence/RAW-SHELL-NS03/) · [Pokretanje 49376055536](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49376055536) · [NS01 i definicije](RAW-SHELL-NS01.md)

**Zaključak.** Vrh energije na sitnijoj skali može prethoditi vrhu na krupnijoj. Iz pada energije u visokofrekvencijskom repu ne može se očitati predznak nelinearnog prijenosa. U tri ispitana 3D polja na mreži 128³ od vrha do kraja promatranja viskoznost je uklonila više energije nego što je u rep neto pristiglo. Dovoljna procjena rada za proizvoljne početne podatke ostaje otvorena.

![Vrijeme vrhova i odnos dotoka i disipacije](../evidence/RAW-SHELL-NS03/NS03.svg)

## 1. Što se mjeri

Neforsirani nestlačivi Navier–Stokes s $\nu>0$ daju $u_t=N(u)+\nu\Delta u$, gdje je $N=-\Pi[(u\cdot\nabla)u]$. Uz $x=|\xi|^2$ koristimo $W_K=\mathrm{clip}_{[0,1]}((x/K^2-1)/3)$ i realne skalarne produkte. U periodičkom pokusu na $[0,2\pi]^3$ upotrebljavamo prostorne prosjeke. U dijelu o nastavku na $\mathbb R^3$ upotrebljavamo fizičke integrale i unitarni Fourier. Sve vremenske oznake pokusa su u jedinicama simulacije.

$$
A_K=\tfrac12\langle u,W_Ku\rangle,\qquad
\dot A_K=J_K-V_K,\qquad
J_K=\langle W_Ku,N(u)\rangle,\qquad
V_K=\nu\langle\nabla u,W_K\nabla u\rangle\ge0.
$$

Veći $K$ znači sitnije prostorne strukture. $A_K$ je ponderirana energija repa. Repovi se preklapaju pa ih ne treba zbrajati. $J_K>0$ znači neto dotok u ponderirani rep. Uz $0<J_K<V_K$ energija pada premda dotok traje. Za pojedini mod viskozni doprinos promjeni energije iznosi $-2\nu x$ puta energija tog moda. Vrijeme vrhunca ovisi i o nelinearnom radu.

Za lokalni smjer koristimo $S=(\nabla u+\nabla u^\top)/2$ i disipaciju po gustoći $2\nu|S|_F^2$. Za jediničnu tangentu $n$ vrijedi

$$
|S|_F^2=|Sn|^2+|S(I-nn^\top)|_F^2.
$$

Odvojeno biramo $n=u/|u|$ za strujnice i $n=\omega/|\omega|$ za vrtložnice. Kod norme do $10^{-12}$ trenutačnog prostornog maksimuma doprinos je zabilježen kao nedefiniran. Dva izbora nisu aditivna. Dijelimo deformaciju prema smjeru, ne tvrdimo da disipacija putuje duž crte. Za periodičko solenoidalno polje prostorni integrali $2|S|_F^2$ i $|\nabla u|_F^2$ jednaki su. Njihova lokalna gustoća može biti različita. Izravno praćenje toka kroz cijev tražilo bi i advekciju, tlak i viskozni rad na granici cijevi.

### Što se može zaključiti o smjeru čak i bez simulacije?

Integracijom iste jednadžbe za **bilo koji** interval $[t_0,t_1]$ dobiva se

$$
\int_{t_0}^{t_1} J_K\,dt=A_K(t_1)-A_K(t_0)+\int_{t_0}^{t_1} V_K\,dt .
$$

Kad je u početku $A_K(0)=0$, ukupni prijenos od početka do svakoga trenutka mora biti nenegativan. Dakle energija nastala u početno praznom repu i sva dotad ondje uklonjena energija morale su stići nelinearnim prijenosom. To dopušta trenutke s $J_K<0$. Ovo pravilo ne pretpostavlja oblik spektra ni pravilan redoslijed vrhova. Kod već popunjenog repa treba zadržati početni član.

Kad dotok zadovoljava $J_K\le\theta V_K$, $\theta<1$ tijekom cijelog intervala, iz $V_K\ge2\nu K^2 A_K$ slijedi

$$
A_K(t_1)\le A_K(t_0)\exp[-2(1-\theta)\nu K^2(t_1-t_0)] .
$$

Veći $K$ u toj procjeni znači kraće vrijeme prigušenja za isto $\theta$. U pravoj dinamici nisu zajamčeni ni zajednički $\theta$ ni isti početak tog intervala za sve skale. Brzo prigušenje i kasniji vrh su stoga kompatibilni.

## 2. Zašto ne smijemo množiti dva odvojena vrha kao da su istodobni

Koristimo omjer $r_K=A_K/(A_{K/2}+\nu^2/(16K))$ iz NS01. Neka $P_K(t)=r_K(t)r_{2K}(t)$. Za nenegativne funkcije vrijedi

$$
\sup_t P_K(t)\le (\sup_t r_K)(\sup_t r_{2K}).
$$

[NS02](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49370531745) završen je 3/3. Sva tri arhivska ZIP-a prošla su SHA256 i CRC. [Ponovna obrada](../evidence/RAW-SHELL-NS02/audit02.json) računa omjere iz $A,B$ i provjerava zajednički donor, energetski pad i vremenske mreže. Za $160^3$, $\Delta t=0{,}01$, na intervalu $[0,2]$ dobiveno je

| Par | Razmak vrhova omjera | Umnožak pojedinačnih maksimuma | Maksimum istodobnog umnoška | Smanjenje |
|---|---:|---:|---:|---:|
| 8 i 16 | 0,41 | 0,01924166 | 0,01549141 | 19,49 % |
| 16 i 32 | 0,22 | 0,00024448 | 0,00023723 | 2,97 % |

U NS02 vremena vrhova $A_8,A_{16},A_{32}$ iznose 0,41, 0,57 i 0,91, a vrhova omjera 0,53, 0,94 i 1,16. Sama vremenska razlika vrhova ne osigurava određeno smanjenje umnoška. Široki vrhovi mogu se snažno preklapati.

## 3. Protuprimjer obveznom redoslijedu na torusu

Ovaj dio vrijedi za posebna periodička polja s tri komponente, neovisna o $z$ (2D3C). To su rješenja punih NS jednadžbi s konstantnim tlakom. Neka je

$$
u=(0,2a(t)\sin(px),Z(x,y,t)),\quad a'=-\nu p^2 a,\quad a(0)=1.
$$

Divergencija je nula. Treća komponenta zadovoljava $Z_t+2a\sin(px)\partial_y Z=\nu\Delta Z$. Za svaki početni član $b\cos(sx+qy)$ pišemo $Z_q=\sum_{j\in\mathbb Z}z_j\cos((s+jp)x+qy)$. Sve korištene vrijednosti $q$ unutar jednog polja su različite i pozitivne. Nema križnih članova u energiji. Izravno slijedi

$$
\dot z_j=-\nu((s+jp)^2+q^2)z_j+q a(t)(z_{j+1}-z_{j-1}),\qquad z_j(0)=b\,1_{j=0}.
$$

Zato je $A_K=a^2 W_K(p^2)+\frac14\sum_{q,j}W_K((s+jp)^2+q^2)z_j^2$. Ovdje je argument filtra kvadrat radijusa.

**Primjer obrata.** $p=7$, $\nu=1/100$ i $Z_0=(12/13)\cos(3x+2y)+(5/13)\cos(7y)$. Sve početne frekvencije imaju normu manju od 8. Računalno potpomognute ograde za **sve** maksimizatore na $[0,2]$ uključuju pogrešku vanjskih modova i vrijeme između čvorova.

| Veličina | Ograda za vrijeme maksimuma | Ograda za vrijednost maksimuma |
|---|---:|---:|
| $A_{16}$ | [0,3235 – 0,3375] | [0,00202180 – 0,00202647] |
| $A_8$ | [0,5920 – 0,6245] | [0,02218998 – 0,02221873] |
| $r_{16}$ | [0,3330 – 0,3545] | [0,10387093 – 0,10452318] |
| $r_8$ | [0,8380 – 0,8850] | [0,05495802 – 0,05504142] |

Dakle $A_{16}$ doseže vrh barem 0,2545 vremenskih jedinica prije $A_8$. Vrh omjera $r_{16}$ također je raniji i veći od vrha $r_8$. Vrh apsolutne energije $A_{16}$ ostaje manji jer vrijedi točkasta ugniježđenost $A_{16}\le A_8$. To je primjer protiv obveznog vremenskog redoslijeda i pada maksimuma **omjera**.

**Primjer jakog preklapanja.** $p=4$, $\nu=3/1000$, $Z_0=\cos(x+7y)$. Ponovno nema početne energije iznad 8. Vrijedi $0{,}30522358\le\max_{[0,2]}P_8\le0{,}30908705$. Oba polja su glatka. Jedan veliki umnožak nije signal singularnosti.

### Kako se kontrolira pogreška

[Cjelobrojni provjerivač](../evidence/RAW-SHELL-NS03/cert03.py) i [izlaz](../evidence/RAW-SHELL-NS03/cert03.json) koriste $D=2000$ podintervala po jedinici vremena, $Q=10^{22}$, polinome stupnja 7 i modove $|j|\le28$. Aproksimacija je izvan njih jednaka nuli. Na koraku $\tau=D(t-t_i)\in[0,1]$ koeficijenti aproksimacije su cijeli brojevi podijeljeni s $Q$. Sljedeći korak polazi od točne sume tih koeficijenata. Početna pogreška svakog niza je najviše $1/Q$.

Neka su $\tilde a,\tilde z$ polinomi, $Lz=(z_{j+1}-z_{j-1})_j$, $X$ dijagonalna matrica kvadrata frekvencija te $R_a,R_z$ reziduali jednadžbi u koordinati $\tau$, s $\tilde a$ u rezidualu za $\tilde z$. $L$ je antisimetričan i $\|L\|_{2\to2}\le2$. Dijagonalna difuzija je disipativna. Na cijelom koraku ograde pogreške mogu se ažurirati prema

$$
e_a^+=e_a+\|R_a\|_{\infty},\qquad
e_z^+=e_z+\|R_z\|_{L^\infty_\tau\ell^2}+
\frac{2q}{D}e_a^+\|\tilde z\|_{L^\infty_\tau\ell^2}.
$$

Ovo slijedi oduzimanjem jednadžbi, s točnim $a$ u operatoru na pogrešci i članom $(a-\tilde a)L\tilde z$ u izvoru. Lijevi operator je kontraktivan čak i na beskonačnom nizu. Suma apsolutnih vrijednosti svih koeficijenata ograničava potrebne norme. U niskim stupnjevima uzima se točan ostatak cjelobrojnog dijeljenja, u višim stupnjevima apsolutne sume. Zasebno se plaćaju oba izlazna retka $j=\pm29$, jedina dva vanjska retka nenultog reziduala. Svaka pogreška se zaokružuje prema gore u jedinicama $1/Q$.

Za unutarnje modove interval polinoma nastaje sumiranjem pozitivnih i negativnih koeficijenata zasebno uz dodanu pogrešku. Izvan odrezanog niza kvadrat norme iznosi najviše $(e_z^+)^2$. Ponderi su između nule i jedinice. Svaki je interval omjera dobiven dijeljenjem pozitivnim nazivnikom. Za umnožak se koristi $P_K=A_{2K}A_K/[(A_{K/2}+c)(A_K+c/2)]$ s $c=\nu^2/(16K)$. Globalni maksimum nalazi se između najveće donje i najveće gornje ograde. Korak se izbacuje samo kada je njegova gornja ograda strogo manja od najveće donje. Ovaj je provjerivač reproduciran u CI-u s izlazom identičnim po bajtovima. Riječ je o istom programu, bez neovisne formalizacije.

## 4. Dovoljan uvjet bez pretpostavke koji vrh dolazi prvi

Pretpostavke su glatko neforsirano solenoidalno rješenje na fizičkom $\mathbb R^3$, konačan interval $[0,T)$, $\nu>0$, početni podatak u $H^s$, $s>5/2$. Odaberimo fiksni dijadički niz. Za kraći zapis neka su

$$
B=A_{K/2},\quad A=A_K,\quad C=A_{2K},\quad c=\nu^2/(16K),\quad M=B+c,
\qquad r=A/M,\quad s_*=C/(A+c/2),\quad P=r s_* .
$$

Za $y_k=kA_k/\nu^2$ vrijedi egzaktno, u istom trenutku,

$$
y_{2K}=4P\,y_{K/2}+(2P+s_*)/16 .
$$

**Dovoljno je da $P_K(t)\le1/5$ za sve dovoljno velike dijadičke $K$ i sva vremena do $T$.** Doista, za $Y_k=\sup_{t<T} y_k(t)$ dobivamo $Y_{2K}\le(4/5)Y_{K/2}+7/80$ jer $s_*\le1$. Svaki fiksni član je konačan iz energije. Iteracijom na obje parnosti $\limsup Y_k\le7/16$. Za $F_k=\|P_{\ge k}u\|_2^2/2$ i $F_{2K}\le A_K$ slijedi $\limsup k\sup_{t<T}F_k/\nu^2\le7/8$.

Za potpunost, u [izvodu NS01](RAW-SHELL-NS01.md) za $w=P_{\ge k_0}u$ i $M_*=\sup_{k\ge k_0,t<T} k F_k/\nu^2$ po dijadičkim $k$ izvedeno je $\|P_{<R}\nabla w\|_\infty\le bR^2$, gdje $b=4\nu\sqrt{31/5}\sqrt{M_*}/(3\pi)$. Ovdje primijenimo isti argument na simetrični dio $S_w$. Vrijedi $(|S_w|-b\sigma)_+\le|P_{\ge\sqrt\sigma}S_w|$. Integriranjem kvadrata po prostoru i $\sigma>0$ dobivamo $\int |S_w|^3\le3b\|\nabla S_w\|_2^2=3b\|\Delta w\|_2^2/2$.

Betchovljev identitet daje $\int\omega_w^\top S_w\omega_w=-\frac43\int\mathrm{tr}(S_w^3)$. Za glatka polja slijedi iz $\int\mathrm{tr}((\nabla w)^3)=3\int\det\nabla w=0$ jer je gradijent bez traga, determinanta je divergencija po Piolinoj formuli i vrijedi integrabilnost rubnih članova. Razvoj na simetrični i antisimetrični dio daje $\mathrm{tr}((\nabla w)^3)=\mathrm{tr}(S_w^3)+3\omega_w^\top S_w\omega_w/4$. Kako je $|\mathrm{tr}(S^3)|\le |S|_F^3/\sqrt6$ za simetrične matrice bez traga (ekstrem ima dvije jednake svojstvene vrijednosti), visoki doprinos iznosi najviše $(2b/\sqrt6)\|\Delta w\|_2^2$. Možemo uzeti $k_0$ dovoljno visok da je $M_*<1$, pa $2b/\sqrt6<\nu$. Nulti slučaj je trivijalan. Miješani članovi u jednadžbi enstrofije imaju barem jedan niski gradijent ili nisku vrtložnost s uniformnom supremumskom ogradom iz energije za fiksni $k_0$. Preostala dva faktora ograničena su u $L^2$ s konstantom puta $\|\nabla u\|_2$. Apsorpcija, Gronwall i [lokalni nastavak u H¹](https://arxiv.org/abs/1108.1165) daju nastavak. Ovo je gruba dovoljna konstanta.

### Izravna potpisana jednadžba i vrijeme prolaza

Stavimo $w_0=A/(A+c/2)$, $d=s_*(1-w_0)$ i $G=w_0 W_{2K}+d W_K-P W_{K/2}$. Pravilo za deriviranje kvocijenta daje $MP'=w_0 C'+dA'-PB'$. Vremenski ovisni koeficijenti već su rezultat deriviranja. $G$ je trenutni testni množitelj. Definiramo $q$ kao 1 za $P=0$, $1+3P/d$ za $0<P\le d$ i $4+12(P-d)/w_0$ za $P>d$. U zadnjem slučaju $w_0>0$ i $P\le w_0$. Na svakoj dionici filtra izravno vrijedi $(x-qK^2)G(x)\ge0$. Također $\langle u,Gu\rangle/2=P[c+(1-w_0)M]$. Slijedi

$$
P'=\frac{J_G}{M}-\frac{\nu}{M}\int (x-qK^2)G(x)|\widehat u|^2\,d\xi
 -2\nu qK^2P\,(c/M+1-w_0),\qquad J_G=\langle Gu,N(u)\rangle .
$$

Oba oduzeta doprinosa su nenegativna. Svi članovi imaju jedinicu inverznog vremena. Za pozitivan prolaz od $1/10$ do $1/5$ na intervalu $I$ nužno je

$$
\int_I [J_G]_+/M\,dt\ge1/10 .
$$

Kako je $P_K(0)\to0$ iz početnog $H^1$, dovoljan je strogi limsup manji od $1/10$ za taj integral ograničen na vremena kada je $1/10<P_K<1/5$. To je otvorena procjena za proizvoljne podatke. Uvjet ne zahtijeva predznak razlike vremena dvaju maksimuma.

**Koliki je najmanji odziv iz same energije?** Za $G_\infty=w_0+d-P$ vrijedi $|G-G_\infty|\le1$ i razlika nestaje iznad $4K$. Energijsko poništenje dopušta $J_G=\langle(G-G_\infty)u,N(u)\rangle$. Integracija po dijelovima i Fourierova Cauchyjeva nejednakost na kugli daju $|J_G|\le(4K)^{5/2}(2E_0)^{3/2}/(\sqrt{10}\pi)$, $E_0=\|u_0\|_2^2/2$. Zato za $E_0>0$ nužno

$$
|I|\ge \frac{\sqrt{10}\pi\,\nu^2}{160\,K(4K)^{5/2}(2E_0)^{3/2}} .
$$

To je ograda trajanja prolaza umnoška, ne razmaka vrhova. Zbroj desnih strana po dijadičkim skalama je konačan. Štoviše, vremenski intervali mogu se preklapati. Iz te ograde ne slijedi globalna regularnost. Potrebna je dodatna kontrola istodobnog potpisanog rada ili geometrije prolaza.


## 5. Puni 3D pokusi s promjenom po z

U prvom polju NS02 je $u_0=(0{,}12\cos(3y+2z),\sin(7x),2\cos(5x+5y))$, $\nu=0{,}01$. U poljima obrata i preklapanja u rješenja iz odjeljka 3 vraćena je prva komponenta $0{,}12\cos(3y+2z)$. Sva tri ulaza imaju $E(0)=1{,}2536$, bez početnih modova na $|k|\ge8$. Obrat i preklapanje odabrani su ciljanim pretraživanjem posebne obitelji rješenja. To nisu slijepi pokusi.

U 3D polju s promjenom po $z$ integrira se puni rotacijski oblik s Lerayevom projekcijom, bez redukcije na niz iz odjeljka 3. Metoda je Fourier–Galerkin s rezom $\max |k_i|<N/3$ i RK4. Neovisni advektivni oblik provjerava se na početku, sredini i kraju. Za svaku vremensku točku uspoređuje se jednadžba umnoška s izravnim izračunom preko $G$. Sve su ovo numeričke provjere, bez intervalnog zatvaranja 3D putanje.

Na prvom polju $128^3$ pri koraku 0,01 dobivamo sljedeće. Integrali se računaju od **pojedinačnog** uzorkovanog vrha do $t=2$, trapeznim pravilom. Vrijeme polovice je zadnji silazni prijelaz ispod polovice vrha uz linearnu interpolaciju.

| K | Vrh energije u t | Polovica u t | Neto prijenos u rep | Viskozni gubitak | Stvarna promjena energije repa |
|---:|---:|---:|---:|---:|---:|
| 8 | 0,41 | 0,813 | 0,156494 | 0,272644 | −0,116166 |
| 16 | 0,57 | 0,979 | 0,020534 | 0,025809 | −0,005276 |
| 32 | 0,91 | 1,235 | 0,00008051 | 0,00008895 | −0,00000844 |

Najveće odstupanje integrirane bilance je $1{,}52\cdot10^{-5}$ zbog konačne kvadrature. U ovom polju nema negativnog uzorka $J_K$ na ove tri granice. Kod $K=8$ omjer od $t=1{,}88$ do 2 ponovno naraste oko 2,54 % jer je ponderirana energija $A_8$ pala oko 12,44 %, a $A_4$ oko 14,61 %. Nema obnove apsolutne energije tog repa.

U 21 snimci prvog polja udio $\int |Sn|^2/\int |S|^2$ s prostorno-vremenskim integriranjem iznosi 33,58 % uz strujnicu i 8,42 % uz vrtložnicu. Za $72^3$ dobiveno je 33,59 % i 8,47 %. Razlika ukupne disipacije iz 21 uzorka i pada energije na $128^3$ je 0,00094. To su geometrijske projekcije, ne brzina ni smjer širenja. Udio za neurazložene točke kod prve projekcije nije premašio 0,0021 % na $128^3$.

## 6. Što se mijenja kad promijenimo polje ili mrežu

Na $128^3$ je korak 0,01 u svim pokusima. Svi maksimumi su iz vremenskih uzoraka. Zadnji stupac dijeli maksimum istodobnog umnoška umnoškom dvaju pojedinačnih maksimuma.

| Polje | $\nu$ | Vrh $A_8$ u t | Vrh $A_{16}$ u t | $\max P_8$ | Udio |
|---|---:|---:|---:|---:|---:|
| Prvo | 0,01 | 0,41 | 0,57 | 0,015492 | 80,51 % |
| Obrat | 0,01 | 1,37 | 0,33 | 0,010748 | 37,63 % |
| Preklapanje | 0,003 | 0,37 | 0,56 | 0,265296 | 96,26 % |

Polje obrata ima istu ukupnu početnu energiju i viskoznost kao prvo polje. Vrh na $K=16$ dolazi 1,04 jedinice vremena ranije od onoga na $K=8$. Na $96^3$ pri koraku 0,005 dobivamo ista vremena za taj par. Na $K=32$ u istom polju vrijeme najvišeg vrha mijenja se s 1,055 na 0,42 pri prelasku s grublje na finiju simulaciju. Redoslijed na toj granici nije pouzdan. U polju preklapanja $P_8$ prelazi 1/5. To je ograničenje pokušaja da se prag nametne već na prvoj ispitanoj skali.

**Provjera povrata energije.** Na $128^3$ nema uzorka $J_K<-10^{-10}$ ni u jednom od triju polja za $K=8,16,32$. Na $96^3$ u polju preklapanja, pri $K=32$, korak 0,005 daje negativne uzorke tijekom 0,705 – 0,825 i 0,99 – 1,08. Dodatni pokus na $96^3$ do 1,1 pri koraku 0,01 daje 0,71 – 0,82 i 0,99 – 1,08. Najniže su vrijednosti redom $-0{,}000409151$ i $-0{,}000409150$. Znak se promijenio s prostornom mrežom pri istom koraku. Rezultat ne potvrđuje fizički povrat energije. Na $96^3$ rez već ispušta osne modove od 32 nadalje i $W_{32}$ mjeri samo dio preostalih smjerova. Ni $128^3$ ne razlučuje sve smjerove do 64.

**Provjera računanja.** U svih pet 3D pokusa najveća razlika dvaju izraza za derivaciju umnoška manja je od $3\cdot10^{-15}$. Razlika advektivnog i rotacijskog oblika nakon projekcije u kontrolnim točkama manja je od $4\cdot10^{-15}$. To su provjere jednadžbi na odabranoj mreži. Pogreška rezanja spektra ostaje zasebno pitanje.

[Zapis pet simulacija](../evidence/RAW-SHELL-NS03/review03.json) · [Dodatna usporedba na istom koraku](../evidence/RAW-SHELL-NS03/matched96.json) · [Lokalne provjere](../evidence/RAW-SHELL-NS03/local_comparisons.json) · [Popis izvršavanja i kontrolni sažeci](../evidence/RAW-SHELL-NS03/registration.json)

U [pokretanju NS03](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49376055536) svih šest poslova uspješno je završilo. Provjereni su SHA-256 i CRC svih šest arhiva. Za ponavljanje iz direktorija s kodom NS03 pokrenuti `python pair03.py overlap 96 110 --end 1.1` te `python power03.py overlap-96-110.json` za dodatnu provjeru. Za glavni sažetak predati pet izvornih datoteka simulacija programu `review03.py`. Za graf predati podatke prvog polja pa polja obrata na $128^3$ programu `figure03.py`.

## 7. Smjer daljnjeg dokaza

Redoslijed vrhova ne može biti opći temelj dokaza. Za nastavak je dovoljno ograničiti koliko se pozitivnog nelinearnog rada istodobno prikupi na paru susjednih skala tijekom prolaska kroz zadani pojas. Procjena iz ukupne energije u odjeljku 4 sama to ne postiže. Otvoreno je može li se iz geometrije samog operatora $N(u)$ dobiti takva ograda jednoliko kad $K\to\infty$. Periodički pokusi i specijalna rješenja ne zatvaraju tu procjenu na $\mathbb R^3$.
