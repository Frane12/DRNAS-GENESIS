# VORTEX-DECAY07 · Koliko energije košta povratak nakon slabljenja?

14. prosinca 2026. · [Konstrukcija na cijelom prostoru](VORTEX-DECAY07-PROOF.md) · [Kod i podaci](../evidence/VORTEX-DECAY07/) · [Prethodni nalaz](VORTEX-DECAY06.md)

**Glavni nalaz.** Nakon popuštanja rastezanja enstrofija može ponovno oboriti rekord iako energija cijelo vrijeme opada. U ovdje ispitanom 3D toku za drugi su vrh odgovorne sve sitnije poprečne strukture. Iz bilance na cijelom prostoru slijedi donja ograda gubitka pri svakom zadanom relativnom rastu. Ta ograda pada obrnuto proporcionalno početnoj enstrofiji naleta. Posebna konstrukcija pokazuje zašto sami podaci o energiji i viskoznosti ne ograničavaju broj rekorda među različitim početnim poljima.

**Što se mjeri.** Enstrofija $Y$ je integral kvadrata vrtložnosti bez faktora $1/2$. Ona opisuje ukupnu jakost gradijenata u polju. Lokalni vrh $|\omega|$, jedna vrtložna linija i ukupni $Y$ tri su različite veličine. Na torusu u numerici koristimo prostorne sredine. U analitičkoj ogradi na $\mathbb R^3$ koristimo fizičke integrale.

![Rekordi i usporedba doprinosa pojedinih valova](../evidence/VORTEX-DECAY07/DECAY07.svg)

## 1. Što se u pokusu ugasilo, a što ponovno raslo?

Raniji NS03 na rezovima 192 i 256 dosegnuo je $Y=127{,}9385$ u $t=0{,}275$. Do $t=0{,}8$ kasniji lokalni vrh vrtložnosti nije obnovio taj rekord enstrofije. Na oba reza od prvog minimuma do prvog uzorka iznad početne enstrofije potrošeno je 10,946 % energije iz minimuma.

Za izravan pokus povratka uzeli smo periodičku kocku stranice $2\pi$, bez vanjske sile, $\nu=0{,}003$ i

$$
u_0=(\sin y,\ 0{,}01\sin z,\ 0{,}75\sin x+\tfrac13\sin 6x).
$$

Polje ovisi o sve tri koordinate. Birali smo podatke radi razdvajanja naleta. Ovo ne procjenjuje učestalost takvih događaja u proizvoljnim tokovima.

| Događaj na mreži 60 × 144 × 36 | Vrijeme | Enstrofija | Kinetička energija |
|---|---:|---:|---:|
| Početak | 0 | 2,781300 | 0,418428 |
| Prvi rekordni vrh | 2,175 | 4,019681 | 0,396618 |
| Minimum između vrhova | 3,825 | 3,426907 | 0,378280 |
| Prvi uzorak iznad starog rekorda | 5,375 | 4,032143 | 0,361249 |
| Drugi rekordni vrh | 7,675 | 4,787388 | 0,330077 |

Drugi je vrh **19,10 % viši** od prvog. Od minimuma do prvog uzorka iznad rekorda otišlo je 0,017031 energije, odnosno **4,502 %** energije u minimumu. Do drugog vrha otišlo je **12,743 %** od iste osnovice. Ekstremi i prvo prekoračenje određeni su iz uzoraka razmaknutih 0,025. U pokusu s uklonjenim početnim valom $k_x=1$ preostaje samo rani vrh u $t=1{,}825$. Bez vala $k_x=6$ preostaje samo kasni vrh u $t=7{,}775$. Uklanjanjem vala mijenjamo i početnu energiju.

### Smjer prijenosa u razdoblju od 3,825 do 7,675

Neka je $N=\mathbb P(u\times\omega)$ projicirani nelinearni član. Za skup Fourierovih modova $B$ mjerimo

$$
I_B=\int_s^t\sum_{k\in B}\operatorname{Re}(\overline{\hat u_k}\cdot\hat N_k)\,dr,\qquad
\Delta E_B=I_B-\nu\int_s^t Y_B\,dr.
$$

Pozitivan $I_B$ označava neto primitak energije od ostalih modova. Ukupni $I$ iščezava. Neka su $R_K=\{k:|k|<K\}$ i $D_K=\{k:|k_x|<K\}$. Budući da je $R_K\subset D_K$, razlika njihovih bilanci točno izdvaja $D_K\setminus R_K$. U toj skupini velika ukupna frekvencija zahtijeva poprečni doprinos $k_y^2+k_z^2$. Navedene promjene odnose se na cijeli interval.

| Skupina za prag 4 | Neto primitak energije $I_B$ | Promjena energije | Promjena enstrofije |
|---|---:|---:|---:|
| Ukupni valni broj ispod 4 | −0,060642 | −0,073761 | −0,904279 |
| Apsolutni x-valni broj ispod 4, ukupni barem 4 | +0,060620 | +0,028775 | **+3,053363** |
| Apsolutni x-valni broj barem 4 | +0,000023 | −0,003218 | −0,788602 |
| Cijelo polje | 0 | −0,048204 | +1,360481 |

Između minimuma i drugog vrha **energija neto prelazi prema većim ukupnim valnim brojevima**, tj. na sitnije prostorne skale. Istodobno se doprinos enstrofiji skupine s velikim $|k_x|$ smanjuje. Povećanje enstrofije u srednjoj skupini nadoknađuje oba pada. Za pragove 3, 4 i 5 dobili smo u toj skupini redom $+2{,}4790$, $+3{,}0534$ i $+3{,}5554$. Neto prijenos iz $R_K$ iznosio je redom 0,036919, 0,060642 i 0,066718. Bilanca je integralna. Ne određuje put pojedinog paketa energije ili vrtložne linije i dopušta kratkotrajnu promjenu predznaka toka.

### Tri rekorda bez prijenosa među x-valovima

U posebnom smičnom toku s tri komponente, bez ovisnosti o $z$, postavili smo $\nu=10^{-5}$, $k_i=7^i$ i $A_i=0{,}1/(1{,}5^{i/2}k_i^{1/3})$ za $i=0,1,2$. Polje je $(e^{-\nu t}\sin y,0,W(x,y,t))$ s $W(0)=\sum_i A_i\sin(k_ix)$. To je egzaktna redukcija 3D jednadžbi. Rješenje reducirane jednadžbe računali smo numerički.

| Vrijeme | Vrh $Y$ | Glavni $k_x$ | Gubitak od početne energije |
|---:|---:|---:|---:|
| 4,1 | 2,414796 | 49 | 0,0272 % |
| 15,5 | 3,393494 | 7 | 0,1491 % |
| 51,9 | 4,055170 | 1 | 0,6353 % |

Međuvrijednosti na minimumima su 2,102108 i 2,801321. Redoslijed 49, 7, 1 označava koji je početni val najviše pridonosio određenom vrhu. U ovoj klasi različiti $k_x$ evoluiraju neovisno. Svaki ima vlastitu početnu energiju koja opada, a smicanje povećava njegove gradijente po $y$. Zato sukcesija vrhova sama po sebi ne utvrđuje prijenos s visokog na niski valni broj.

## 2. Vremenska nejednakost iz izvornih jednadžbi

Neka je $u$ glatko rješenje na $\mathbb R^3$ s konačnim potrebnim normama, bez sile, $\nu>0$. Pišimo

$$
\partial_tu+(u\cdot\nabla)u=-\nabla p+\nu\Delta u,\qquad
\nabla\cdot u=0,\qquad
\omega=\nabla\times u,\qquad S=(\nabla u+\nabla u^\top)/2.
$$

Uvedimo $E=\tfrac12\int |u|^2$, $Y=\int|\omega|^2$, $X=\int|\nabla\omega|^2$ i $P=\int \omega\cdot S\omega$. Množenje jednadžbe brzine s $u$ i jednadžbe vrtložnosti s $\omega$ daje

$$
E'=-\nu Y,\qquad \tfrac12Y'=P-\nu X.
$$

U periodičkom slučaju vrijede iste bilance za sredine. Iz njih za $Y>0$ slijedi egzaktno

$$
\log\frac{Y(t)}{Y(s)}=2\int_s^t\frac{P(r)-\nu X(r)}{Y(r)}\,dr.
$$

Već je dovoljan uvjet za cijeli interval
$2\int_s^t P/Y\,dr\le (1-\eta)L$ uz $L=2\int_s^t\nu X/Y\,dr$ i $0<\eta\le1$. Tada je $Y(t)/Y(s)\le e^{-\eta L}$. U 3D pokusu između 2,625 i 3,375 dobili smo proizvodni integral 0,329787 i $L=0{,}433856$. U svakom od 31 uzorka omjer $P/(\nu X)$ bio je ispod 0,8. Za $\eta=0{,}2$ procjena iz integrala daje pad od barem **8,31 %**, a izmjeren je pad **9,88 %**. Od 3,825 do 5,375 proizvodni integral raste na 0,508867 uz gubitak 0,346227. Razlika 0,162639 nadoknađuje prethodni logaritamski pad od prvog vrha do minimuma od 0,159545. To je numerička provjera integrala kvadraturom. Pojedinačni uzorci ne dokazuju točkastu ogradu između koraka.

Ako kroz cijeli interval vrijedi $P\le(1-\eta)\nu X$ za neki $0<\eta\le1$, iz $Y^2\le2EX$ i $E(r)\le E(s)$ izravno slijedi

$$
\boxed{Y(t)\le\frac{Y(s)}{1+\eta\nu Y(s)(t-s)/E(s)}}.
$$

Na torusu s najmanjim nenultim valnim brojem $k_{\min}$ vrijedi i $Y(t)\le Y(s)e^{-2\eta\nu k_{\min}^2(t-s)}$. Uvjet opisuje trajanje oslabljenog rastezanja. Isključenje vanjske sile ostavlja unutarnje rastezanje aktivnim.

### Koliko može biti jako ponovno rastezanje?

Odavde do kraja odjeljka 3 radimo samo s integralima na $\mathbb R^3$. Za $A=\nabla u$ i $\Omega=(A-A^\top)/2$ imamo $\Omega^2=(\omega\omega^\top-|\omega|^2I)/4$. Budući da je $\operatorname{tr}A=0$, vrijedi $\operatorname{tr}A^3=3\det A$. Integral determinante gradijenta iščezava po divergencijskom obliku pomoću kofaktora, prvo za kompaktne podatke, zatim po gustoći. Razvojem traga i uporabom simetrije dobivamo Betchovljev identitet

$$
0=\int\operatorname{tr}S^3+\tfrac34P,\qquad
P=-\tfrac43\int\operatorname{tr}S^3=-4\int\det S.
$$

Vrijedi $|\operatorname{tr}S^3|\le |S|^3/\sqrt6$ za Frobeniusovu normu. Pri fiksnom zbroju kvadrata i nultom zbroju svojstvenih vrijednosti ekstrem kubnog zbroja ima dvije jednake vrijednosti, što daje konstantu uvrštavanjem $(a,a,-2a)$. Uvedimo radijalno opadajuće preslagivanje $g=|S|^{\mathrm{sym}}$ i

$$
b=\frac{\sqrt6\,[-\int\operatorname{tr}S^3]_+}{\int |S|^3},\qquad
\chi=\frac{2\|\nabla g\|_2^2}{X}.
$$

Oba broja su između nule i jedan. Omjer $0/0$ postavljamo na nulu. Za $\chi$ koristimo Pólya–Szegővu nejednakost, $|\nabla|S||\le|\nabla S|$ i Plancherelove jednakosti $\|S\|_2^2=Y/2$, $\|\nabla S\|_2^2=X/2$. Ovdje preslagujemo iznos deformacije, za razliku od iznosa vrtložnosti u prethodnom radu.

Cauchy–Schwarz na radijalnoj polupravoj daje $g(r)^2\le\|\nabla g\|_2^2/(4\pi r)$. Iz $\operatorname{div}(x/|x|)=2/|x|$ integriranjem po dijelovima slijedi $\int g^2/|x|\le\|g\|_2\|\nabla g\|_2$. Zato

$$
\int g^4\le\frac{\|g\|_2\|\nabla g\|_2^3}{4\pi},\quad
\int g^3\le\frac{\|g\|_2^{3/2}\|\nabla g\|_2^{3/2}}{2\sqrt\pi},\quad
P_+\le\frac{b\chi^{3/4}Y^{3/4}X^{3/4}}{6\sqrt{3\pi}}.
$$

Na dijelu gdje $Y'>0$ postavimo $q=P/(\nu X)>1$. Tada vrijedi

$$
\frac{\nu^3Y'}{Y^3}=\frac{2P^4}{X^3Y^3}\frac{q-1}{q^4}
\le C\,\mathcal G,\qquad C=\frac1{55296\pi^2},\qquad
\mathcal G=b^4\chi^3\,\frac{256}{27}\frac{q-1}{q^4}.
$$

Maksimum $(q-1)/q^4$ na $q>1$ iznosi $27/256$ pri $q=4/3$. Drugdje postavimo $\mathcal G=0$, pa je svuda $0\le\mathcal G\le1$. Ova konstanta u ogradi za $Y'_+$ nakon zamjene $\mathcal G\le1$ jest 81 put manja od koeficijenta dobivenog stavljanjem praga na nulu i odbacivanjem faktora geometrije u DECAY06. To je usporedba dviju naših elementarnih ograda. Optimalnost nije istražena.

## 3. Koliko vremena smije trajati prekid napajanja?

Pod napajanjem ovdje podrazumijevamo unutarnju proizvodnju enstrofije $P$. Za netrivijalno rješenje i interval $[s,t]$ označimo s $D$ vrijeme provedeno u režimu $P\le(1-\eta)\nu X$ za fiksni $0<\eta\le1$. To može biti zbroj trajanja više odvojenih epizoda. Definirajmo i srednju vrijednost faktora rasta ponderiranu disipacijom

$$
\bar G=\frac{\int_s^t\mathcal G(r)\nu Y(r)\,dr}{E(s)-E(t)}\in[0,1].
$$

Kad je proizvodnja oslabljena za navedenu marginu, vrijedi $(1/Y)'\ge\eta\nu/E(s)$. Kad $Y$ raste, vrijedi $(1/Y)'\ge-C\mathcal G\nu Y/\nu^4$. U preostalom dijelu derivacija je nenegativna. Zbrajanjem na cijelom intervalu dobivamo

$$
\boxed{\frac1{Y(t)}-\frac1{Y(s)}
\ \ge\ \frac{\eta\nu D}{E(s)}
-\frac{C}{\nu^4}\bar G\,[E(s)-E(t)].}
$$

Primjerice, ako je proizvodnja najviše polovica gubitka tijekom ukupnog vremena $D$ i do kraja se vrati barem početna enstrofija, tada $E(s)-E(t)\ge\nu^5D/(2CE(s))$. U toj tvrdnji već smo iskoristili $\bar G\le1$. Ako je $\bar G$ malen, zahtjev se dodatno pooštrava. Ako je $\bar G=0$, pozitivan pad ne može se nadoknaditi.

Uz $D=0$ kao trivijalnu donju ogradu trajanja i izravno integriranje samo na rastućim dijelovima vrijedi i

$$
E(s)-E(t)\ \ge\ \frac{\nu^4}C\int_{[s,t]\cap\{Y'>0\}}
\frac{Y'(r)}{Y(r)^2\mathcal G(r)}\,dr
\ \ge\ \frac{\nu^4}C\left[\frac1{Y(s)}-\frac1{Y(t)}\right]_+ .
$$

### Posljedice za regularnost na cijelom prostoru

1. **Dovoljan prag za nastavak.** Ako je u nekom glatkom trenutku $s$ vrijednost $\lambda=C E(s)Y(s)/\nu^4<1$, slijedi $Y(t)\le Y(s)/(1-\lambda)$ za sva kasnija vremena postojanja. Po lokalnoj teoriji u $H^1$ to daje nastavak. Za mogući konačni slom u $T$ nužno je $Y(s)[E(s)-E(T^-)]\ge\nu^4/C$ za svaki $s<T$, uzimanjem niza s $Y(t)\to\infty$.
2. **Ponovni rast s omeđene razine.** Za disjunktne intervale $[s_j,t_j]$ na kojima $Y(t_j)\ge RY(s_j)$ za fiksni $R>1$ vrijedi

$$
\sum_j \frac{(1-1/R)/Y(s_j)+\eta\nu D_j/E(s_j)}{\bar G_j}
\ \le\ \frac{CE(0)}{\nu^4}.
$$

Svaki od tih intervala ima $\bar G_j>0$. Ako je $Y(s_j)\le M$ za sve njih, njihov je broj najviše $CE(0)M/(\nu^4(1-1/R))$. Dakle, iz omeđene početne razine moguće je samo konačno mnogo takvih porasta.

3. **Udvostručavanja sve viših rekorda.** Za $Y_0=Y(0)>0$ neka $s_j$ bude vrijeme prvog dostizanja $2^jY_0$ i uzmimo $t_j=s_{j+1}$. Za beskonačan niz nužno je $\sum_j2^{-j}/\bar G_j<\infty$. Bilo bi dovoljno dokazati da za sva dovoljno velika $j$ vrijedi $\bar G_j\le A(1+j)2^{-j}$ uz konačan $A$. Tada harmonijski red daje kontradikciju. Slabija kontrola samo na podnizu također je dovoljna ako pripadni podred divergira.

**Što ostaje otvoreno.** Bez kontrole geometrije jednostavna suma $\sum_j2^{-j}$ konvergira. Nismo izveli potrebnu kontrolu $\bar G_j$ iz dinamike općeg 3D toka. Cilj je procijeniti koliko se puta na istoj putanji mogu istodobno ponoviti učinkovita deformacija, jaka koncentracija gradijenata i povoljan omjer proizvodnje i gubitka.

### Zašto ne postoji univerzalni postotak gubitka po rekordu

U [odvojenom izvodu](VORTEX-DECAY07-PROOF.md) za svaku zadanu energiju, viskoznost, pozitivan vremenski horizont i svaki **konačan** broj naleta konstruira se obitelj glatkih kompaktno podržanih početnih polja na $\mathbb R^3$. Svaki nalet prelazi sve ranije rekorde za unaprijed zadan faktor $R>1$, slijedi pad ispod zadanog udjela vrha, a ukupni relativni gubitak energije može biti proizvoljno malen. Koristi se periodički smični tok, procjena njegove pogreške nakon lokalizacije i egzaktno skaliranje.

Za sve duže nizove dopuštamo različite podatke i ne kontroliramo uniformno početni $Y$. Takva konstrukcija ne proizvodi singularnost. Ona isključuje dokaz koji bi samo iz $E_0,\nu$ i omjera vrhova i padova zahtijevao stalan pozitivan gubitak po rekordu. Matematički izvod daje se na stručnu provjeru bez tvrdnje o prvenstvu.

### Veza sa zadnjom analizom ljusaka

U [SHELL-COHERENCE02](SHELL-COHERENCE02.md) tri spremljena presjeka nisu dovoljna za pouzdanu integraciju promjene logaritamske zakrivljenosti. Ovdje su za drugi događaj dostupni svi koraci i usporedba s prepolovljenim korakom. Računamo integral ukupne proizvodnje i gubitka. On ne kontrolira preostalu radijalnu varijancu iz te analize. Posebno je važno odvojiti $|k_x|$ od $|k|$ prije nego se promjena dominantnog vala protumači kao prijenos energije između ljusaka.

## 4. Revizija pokusa i reprodukcija

- Puni periodički 3D Fourier–Galerkinov sustav s Lerayevim projektorom, simetrijom neparnosti iz podataka, strogim rezom $3|k_i|<n_i$ i vremenom RK4. Na zajedničkim uzorcima maksimalna razlika $Y$ prema mreži 60 × 144 × 36 iznosi $1{,}58\cdot10^{-5}$ za 36 × 96 × 18 i $7{,}38\cdot10^{-7}$ za 48 × 120 × 24. Polovljenje koraka s 0,025 na 0,0125 na srednjoj mreži mijenja $Y$ najviše $6{,}60\cdot10^{-6}$.
- Na finijoj mreži apsolutni ostaci integriranih bilanci energije i enstrofije iznose $4{,}92\cdot10^{-8}$ i $2{,}31\cdot10^{-6}$. U 91 presjeku srednje mreže izravna kontrola $-4\langle\det S\rangle$ slaže se sa spektralnim $P$ unutar $10^{-15}$. Za svih šest rezova, pet intervala i tri diskretizacije ostaci bilance pojedinog pojasa manji su od $8{,}2\cdot10^{-10}$ za energiju i $3{,}9\cdot10^{-8}$ za enstrofiju.
- **Nepouzdan jači poremećaj.** Kad je amplituda druge komponente 0,1, najveći udio $X$ uz rub spektralnog reza na četiri sve finije mreže iznosi 23,58 %, 22,82 %, 9,26 % i 4,55 %. Rubom smatramo modove s barem jednom koordinatom na 86 % ili više pripadnog najvećeg zadržanog broja. Zaključak o broju vrhova izostavljamo za taj slučaj.
- Za nultu drugu komponentu razlika između 3D računanja i neovisne jednadžbe smicanja iznosi najviše $7{,}27\cdot10^{-6}$ u $Y$. Za pokus s tri vrha usporedba rezova po $y$ od 640 i 960 s koracima 0,0025 i 0,00125 daje najviše $2{,}44\cdot10^{-5}$ razlike. Grubi rez 320 odstupa do 0,382. Uzorci su razmaknuti 0,1. To je provjera zajedničkog profinjenja prostora i vremena.
- U zasebnoj provjeri profila za jedan val uz $\epsilon=1/160$ izračunato je $2\epsilon^2\bar Y_1(1/\epsilon)=0{,}30773547$ prema $\Psi(1)=0{,}30774269$. Ovdje $\bar Y_1$ označava samo doprinos vala jedinične amplitude.
- Pokusi su periodički. Konvergencijske razlike i bilance služe kao numeričke provjere, bez rigorozne ograde pogreške kontinuiranog rješenja. Konstanta $C$ iz cijelog prostora nije primijenjena na sredine na torusu.

U direktoriju [VORTEX-DECAY07](../evidence/VORTEX-DECAY07/) pokrenuti `bash reproduce07.sh` iz radne kopije repozitorija. Korišteni su Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 i Matplotlib 3.10.8. Skripta obnavlja i staru kontrolu NS03 iz DECAY02 i DECAY05. Privremene velike datoteke ostaju lokalno.

[Enstrofija i energija 3D](../evidence/VORTEX-DECAY07/records07.csv) · [Tri vala](../evidence/VORTEX-DECAY07/three07.csv) · [Bilance po pojasevima](../evidence/VORTEX-DECAY07/flux07.json) · [Provjere mreža i ekstrema](../evidence/VORTEX-DECAY07/audit07.json) · [Profil](../evidence/VORTEX-DECAY07/profile07.json)

**Matematička podloga.** E. Miller, [A regularity criterion for the Navier–Stokes equation involving only the middle eigenvalue of the strain tensor](https://arxiv.org/abs/1710.05569), posebno korolar 4.6 o proizvodnji enstrofije. A. Burchard, [A Short Course on Rearrangement Inequalities](https://www.math.toronto.edu/almut/rearrange.pdf), o preslagivanju. Dodatna podloga za smicanje i lokalnu teoriju navedena je u izvodu konstrukcije.
