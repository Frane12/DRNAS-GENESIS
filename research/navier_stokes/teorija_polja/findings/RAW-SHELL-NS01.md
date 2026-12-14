# RAW-SHELL-NS01 · Kada raste udio energije na sitnijim skalama?

14. 12. 2026. · Izravni izvod iz nestlačivog NS-a. Egzaktne relacije, dovoljan uvjet za nastavak i zasebne numeričke provjere. **Univerzalna procjena ostaje otvorena.** Ovaj tekst ne tvrdi bibliografsku novost.

## 1. Revizija

[RICCATI64](SIGNED-RICCATI64.md) daje najviši dokumentirani dovoljan prag u nizu 61/63/64 za **isti** potpisani impuls $H_K$ (približno 41,900063 naspram 40,647355). Pretpostavka o samom impulsu ostaje otvorena. [WINDOW65](SIGNED-WINDOW65-result.md) nije zahvatio cijeli prozor s pozitivnim $Z$. [COMMON-MASK66](COMMON-MASK66-result.md) objašnjava zašto predznak $J_b$ na $K=32$ ovisi o rezu. Svih osam promjena predznaka nestaje usporedbom istih modova. Provjereni ZIP 16798294209 ima SHA256 881c24531256365be325c720c628e1129286c1deace901c4ac4ee150011a6eb5. Rezultat se slaže s lokalnom provjerom $J_b,f$ na zajedničkim retcima, uz najveću razliku $1,63\cdot10^{-19}$ za tri uspoređena prikaza n96fine, n128cut96 i n128fine. [H12](H12-MODAL62.md) je zaseban periodički problem. Uvjetni prefiks ostaje 69,5625 od 128 ćelija.

Ovdje je cilj izračunati što izravno povećava relativni udio sitnih skala. Za novi kriterij ne trebaju razdvajanje na $a,b$, pretpostavljeni predznak kanala, poznavanje budućeg maksimuma ni usporedba s pragom 41,900063.

## 2. Egzaktna jednadžba omjera

Promatramo glatko realno neforsirano solenoidalno rješenje na fizičkom $\mathbb R^3$ na $[0,T)$, $T<\infty$, $\nu>0$, početni podatak u $H^s$, $s>5/2$. Fourier je unitaran, a valni broj radijanski. Sve diferencijacije prvo su na kompaktnom glatkom podintervalu. Tlak nestaje nakon projekcije na solenoidalna polja.

$$
\partial_t u+(u\cdot\nabla)u=-\nabla P+\nu\Delta u,\qquad
\widehat u_t=\widehat N-\nu x\widehat u,\quad N=-\Pi[(u\cdot\nabla)u],\quad x=|\xi|^2.
$$

Neka su $W=W_K=\mathrm{clip}_{[0,1]}((x/K^2-1)/3)$, $U=W_{K/2}$ te $dE=|\widehat u|^2d\xi/2$. Definiramo $A_K=\int W\,dE$, $B=A_{K/2}$, $C=\nu^2/(16K)$, $M=B+C$, $m=C/M$ i $r=A_K/M$. Fiksni dodatak $C$ osigurava $M>0$ čak i kada u repu nema energije. Nije dodatna fizička energija. Slijedi $0\le r<1$.

Na osi $x$ uzimamo vjerojatnosnu mjeru dobivenu iz $U\,dE/M$ te dodajemo masu $m$ u nuli. Na stvarnim ljuskama stavimo $h=W$ i za $p(x)$ uzmemo energijski ponderiran prosjek veličine $\operatorname{Re}(\overline{\widehat u}\cdot\widehat N)/|\widehat u|^2$ na istoj sferi. Na nulama polja doprinos je nula. Na dodanoj masi $h=p=x=0$. Jednakost $UW=W$ daje $\mathbb E h=r$. Prosjek na ljusci je uvjetno očekivanje s obzirom na $x$, pa integriranje s radijalnim ponderom ostaje egzaktno. Na torusu se zbrajaju modovi s istim $|k|^2$. Nema vremenskog modela za $p$.

Iz $\partial_t dE=2(p-\nu x)dE$ nakon radijalnog zbrajanja i pravila za kvocijent slijedi

$$
\boxed{r'=2\,\mathrm{Cov}(h,p)-2\nu\,\mathrm{Cov}(h,x).}
$$

Funkcija $x-3K^2h$ je neopadajuća. Na stvarnim ljuskama s $h>0$ iznosi barem $K^2$. U formuli za kovarijancu preko dvaju nezavisnih uzoraka stvarni parovi daju nenegativan doprinos, a parovi s dodanom nulom daju barem $mK^2 r$. Stoga

$$
\mathrm{Cov}(h,x)\ge 3K^2\mathrm{Var}(h)+mK^2r.
$$

## 3. Jednostrana procjena iz nelinearnog rada

Za realni $c$ definiramo

$$
D_K^2=\inf_{c\in\mathbb R}\mathbb E\big[\,\big(\operatorname{sgn}(h-r)(p-c)\big)_+^2\,\big],
\qquad L_K=\frac{D_K^2}{6\nu K^2},\qquad a_K=2\nu K^2m.
$$

Iznad prosječnog pondera rast omjera potpomaže $p>c$, a ispod njega $p<c$. Uzimanje $c=\mathbb E p$ daje $D_K^2\le\mathrm{Var}(p)$. Za svaki $c$ vrijedi $\mathrm{Cov}(h,p)=\mathbb E[(h-r)(p-c)]$. Odbacivanjem nepovoljnih predznaka u gornjoj ogradi i Cauchyjevom nejednakošću slijedi $\mathrm{Cov}(h,p)\le\sqrt{\mathrm{Var}(h)}D_K$. Dovršavanje kvadrata u $2\sqrt{\mathrm{Var}(h)}D_K-6\nu K^2\mathrm{Var}(h)$ daje

$$
\boxed{r'+a_Kr\le L_K.}
$$

Ako je $B=0$ ili $\mathrm{Var}(h)=0$ izvod ostaje valjan bez dijeljenja varijancom. $p,a_K,L_K$ imaju jedinice inverznog vremena, $C$ ima jedinicu energije po gustoći na fizičkom prostoru, $m,h,r$ su bezdimenzijski. Po Cauchyju na sferama vrijedi $D_K^2\le \mathbb E p^2\le \|\sqrt U N\|_2^2/(2M)$. Zato je $L_K\le 4\|\sqrt U N\|_2^2/(3\nu^3 K)$. Sama energijska bilanca ne daje potrebnu kontrolu ove zadnje norme do mogućeg singularnog vremena.

Numerički program počinje s $c=\mathbb E p$ i dodatno traži minimum konveksne funkcije bisekcijom. Za svako isprobano $c$ izvod daje valjanu gornju procjenu u egzaktnoj aritmetici. Izlaz u pomičnom zarezu nema intervalno jamstvo. Posebno se provjeravaju radijalna rezerva, odbačeni predznak, Cauchyjeva rezerva i dovršeni kvadrat.

## 4. Što bi bilo dovoljno za regularnost na R³?

Najkraća je provjera usredotočena samo na prolaz kroz pojas. Za fiksni dijadički niz $K=2^j K_0$ definiramo

$$
I_K=\int_{\{0<t<T:\,1/8<r_K(t)<1/4\}} [L_K-a_K r_K]_+\,dt.
$$

**Dovoljno je dokazati $\limsup_{j\to\infty} I_{2^jK_0}<1/8$.** Ovo je otvorena premisa. Iz $H^1$ podatka slijedi $r_K(0)\le16K A_K(0)/\nu^2\to0$. Prvi doseg $1/4$ nakon posljednjeg prolaska kroz $1/8$ zahtijeva integral barem $1/8$ po prethodnoj nejednakosti. Zato za sve dovoljno velike dijadičke $K$ vrijedi $\sup_{t<T}r_K(t)\le1/4$. Ista logika vrijedi od svakog fiksnog glatkog trenutka. Kod singularnosti bi za proizvoljno velike skale u svakom takvom završnom intervalu morao postojati prolaz. Jedan prolaz na fiksnoj skali je dopušten.

Zasebna dovoljna provjera koristi $\sigma_K(t)=\int_0^t a_K$. Ako je limsup po skalama supremuma $\int_s^t L_K$ po **svim** intervalima s $\sigma_K(t)-\sigma_K(s)\le1$ strogo manji od $(1-e^{-1})/4$, integrirajući faktor i podjela unatrag na jedinice $\sigma_K$ daju istu granicu za $r_K$. Zadnji nepotpuni interval također se broji. To nije prozor WINDOW65 duljine $1/(\nu K^2)$.

### Izravni prijelaz od omjera do nastavka

Neka $Y_K=K\sup_{t<T}A_K(t)/\nu^2$ i $F_K=\|P_{\ge K}u\|_2^2/2$. Iz $B=A_{K/2}$ slijedi $Y_K\le Y_{K/2}/2+1/64$. Svaki fiksni član je konačan zbog energije. Iteracija daje $\limsup Y_K\le1/32$, a $F_{2K}\le A_K$ daje $\limsup K\sup F_K/\nu^2\le1/16$.

Za samostalnu grublju provjeru uzmimo visokofrekvencijski dio $w=P_{\ge k_0}u$ s dovoljno velikim dijadičkim $k_0$ i $M_*=\sup_{k\ge k_0,t<T} k F_k(t)/\nu^2$ po dijadičkim $k$. Na ljusci $[k,2k)$ Fourierova inverzija, Cauchy, $\int_{k\le|\xi|<2k}|\xi|^2d\xi=4\pi(31/5)k^5$ i $\int_{|\xi|\ge k}|\widehat u|^2\le2\nu^2 M_*/k$ daju ogradu $\nu\sqrt{31/5}\sqrt{M_*}k^2/\pi$ za supremum Frobeniusove norme gradijenta, uključujući djelomičnu ljusku. Zbrajanjem geometrijskog niza

$$
\|P_{<R}\nabla w\|_\infty\le bR^2,\qquad
b=\frac{4\sqrt{31/5}}{3\pi}\nu\sqrt{M_*}.
$$

Za $g=\nabla w$ vrijedi $(|g|-bs)_+\le|P_{\ge\sqrt{s}}g|$. Integriranjem kvadrata po prostoru i $s>0$ dobije se $\int |g|^3\le3b\|\Delta w\|_2^2$. Nulti slučaj je trivijalan. Budući da je $\sqrt{31/5}/\pi<1$, može se uzeti $k_0$ tako da $3b<\nu$. Testiranje NS-a s $-\Delta u$ i nestlačivost daju

$$
\tfrac12\partial_t\|\nabla u\|_2^2+\nu\|\Delta u\|_2^2\le\int|\nabla u|^3.
$$

Svi miješani članovi u procjeni kubne norme ograničeni su s $C(k_0,E_0)\|\nabla u\|_2^2$ jer niski gradijent ima uniformnu supremumsku ogradu iz energije, a oba dijela imaju $L^2$ normu gradijenta najviše jednaku punoj. Visoki kubni član se apsorbira. Gronwall daje uniformni $H^1$ i standardni lokalni nastavak. Vidi [Tao, Localisation and compactness properties of the Navier–Stokes global regularity problem, Cor. 5.8 i Remark 11.2](https://arxiv.org/abs/1108.1165). Jača konstanta TAIL-POOL09 ovdje nije potrebna.

**Dokazna granica.** Uvjet o $I_K$ ne slijedi iz samog identiteta. Izvod izolira jednostrani rad na prolazima. Ne isključuje mogućnost da se prolazi ponavljaju na neograničenom nizu skala. Periodički prosjeci u nastavku ne zamjenjuju fizičke norme na $\mathbb R^3$.

## 5. Izvedene provjere

[Pokretanje 49369077422](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49369077422) na [a65b1ed](https://github.com/Frane12/DRNAS-GENESIS/commit/a65b1ed0cb33bc845481a2a9d9c2d0bbfe51b7e9) završilo je uspješno. [Arhiva 16798514991](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49369077422/artifacts/16798514991) prošla je provjere CRC i SHA256. [Sažetak](../evidence/RAW-SHELL-NS01/local_summary.json) jednak je udaljenom report.json po bajtovima. Brojčani retci lokalne i udaljene obrade jednaki su. U dvije lokalne datoteke prije dodavanja slabe kontrole nije bilo oznake scale=1 za izvorne amplitude. CI ponavlja iste ulaze i kod. To nije slijepi uzorak.

- 30 001 racionalna provjera odvojenih algebarskih koraka, bez kršenja.
- FT31-J, $\nu=0{,}003$, $t=8{,}8$ do $9{,}5$. Tri po osam snimki te osam filtriranih prikaza finog polja, četiri naknadno odabrane skale, ukupno 128 redaka. Filtrirano polje nije samostalna putanja.
- Dvanaest novih kratkih periodičkih integracija do $t=0{,}625$ s punim projiciranim nelinearnim članom, Fourier–Galerkin, strogi rez $\max |k_i|<N/3$, RK4, srednje vrijednosti po volumenu. Dva slučaja sa sjemenkama 6601 i 6602, $\nu=0{,}04$ i $0{,}03$. Osam osnovnih integracija, dvije prostorne dorade drugog slučaja i dvije kontrole prvog s amplitudom podijeljenom s 32. Ukupno 762 retka po vremenskim koracima.
- U 890 redaka najveće odstupanje dvaju izračuna $r'$ iznosi $2{,}78\cdot 10^{-16}$. Na odabranim usporedbama advektivnog i rotacijskog operatora najveća je razlika $1{,}69\cdot10^{-15}$. To su provjere identiteta. Pogreška diskretizacije je zasebna.
- Za $u$ i $-u$ jednaki su energija i $Z$, a $J_b$ je $\mp1{,}5510\cdot10^{-5}$. Sam spektar energije ne određuje smjer trenutačnog prijenosa.

### Stari prozor na međuskalama

Na $K=22,23$ dobiven je po jedan puni prozor s pozitivnim interpoliranim $Z=A_K-B/16$ po putanji, kraj $t=9{,}5$. Prikazan je potpisani integral $f$ u normalizaciji WINDOW65. Korištena je linearna interpolacija između snimki. Ovo nije kontinuirano potvrđeni maksimum.

| $K$ | $96^3$, korak 0,0125 | $96^3$, korak 0,00625 | $128^3$, korak 0,00625 | Promjena s mrežom prema finom $96^3$ |
|---:|---:|---:|---:|---:|
| 22 | 758,799 | 758,433 | 1092,588 | +44,06 % |
| 23 | 477,735 | 477,430 | 774,016 | +62,12 % |

Prepolovljenjem vremenskog koraka vrijednosti se mijenjaju za svega 0,048 % i 0,064 %. Na $K=24,25$ samo izvorni $128^3$ ima pune pozitivne prozore, po dva. Arhivska prostorna konvergencija nije uspostavljena. Na zasebnom slučaju 6602 konačni integral WINDOW65 pri $K=8$ i istom koraku daje razlike 0,11373, 0,009397 i 0,000342 redom za $48\to60$, $60\to72$ i $72\to96$. Razlika pri prepolovljenju koraka na $48^3$ iznosi 0,002076. Ove razlike uključuju uzorkovanje i kvadraturu.

### Nova ograda i pokrivenost

Usporedba koristi relativnu promjenu vremenskog integrala $L_K$ prema integralu $\mathrm{Var}(p)/(6\nu K^2)$ na istom intervalu. Smanjenje iznosi 4,74–6,76 % na izvornim arhivskim serijama i 42,05–57,29 % na deset integracija bez slabljenja amplitude. Riječ je o užoj gornjoj ogradi istog člana. Nema procjene postotka dovršenosti dokaza.

Na deset integracija bez slabljenja dosegnuto je najviše $\Delta\sigma=0{,}01806$. Dvije slabe kontrole dosežu 2,2704 i 2,2705, uz najveće interpolirane integrale $3{,}41\cdot10^{-5}$ i $3{,}48\cdot10^{-5}$ na prozorima duljine najviše jedne jedinice $\sigma$. To provjerava račun prozora. Jaka polja nisu pokrila jednu cijelu jedinicu. Zato odvojeno testiramo prolaz kroz pojas, za koji trajanje prozora nije unaprijed propisano.

## 6. Naknadni pokušaj pobijanja na jednoj skali

Nakon CI provjere odabrano je polje na $[0,2\pi]^3$ s trima komponentama, bez vanjske sile,

$$
u_0=(0{,}12\cos(3y+2z),\ \sin(7x),\ 2\cos(5x+5y)),\qquad \nu=0{,}01.
$$

Divergencija je nula. Sve početne frekvencije imaju normu manju od 8. Stoga je $r_8(0)=0$. U svim četirima lokalnim provjerama do $t=0{,}6$ ukupna energija po koracima opada, a omjer prelazi $1/4$. Vremena prelaska dobivena su linearnom interpolacijom. U zadnjem je stupcu trapezna procjena integrala $[L_8-a_8 r_8]_+$ između posljednjeg uspona kroz $1/8$ i prvog dosega $1/4$.

| Mreža | Korak | $t_{1/8}$ | $t_{1/4}$ | Najveći uzorkovani $r_8$ | Integral |
|---:|---:|---:|---:|---:|---:|
| 48³ | 0,010 | 0,22611 | 0,45158 | 0,25377 | 0,45135 |
| 72³ | 0,010 | 0,22373 | 0,40524 | 0,27798 | 0,39338 |
| 72³ | 0,005 | 0,22373 | 0,40515 | 0,27799 | 0,39438 |
| 96³ | 0,010 | 0,22382 | 0,40740 | 0,27601 | 0,39795 |

Na $96^3$ energija pada s 1,2536 na 0,53326. Dokazni prag od $1/8$ odnosi se na asimptotski uvjet, pa ovaj prolaz na fiksnoj skali nije protuprimjer nastavku rješenja. Pokazuje zašto bi zahtjev da se niti na jednoj skali ne pojavi prolaz bio prejak za ove periodičke pokuse.

## 7. Sljedeće dvije skale

Lokalno su dodatno provedene tri integracije istog polja do $t=0{,}8$. Za omjere je korišten isključivo puni $N(u)$. Najveći uzorkovani omjeri su

| Mreža | Korak | $r_8$ | $r_{16}$ | $r_{32}$ |
|---:|---:|---:|---:|---:|
| 96³ | 0,010 | 0,276005 | 0,067432 | 0,000818 |
| 96³ | 0,005 | 0,276033 | 0,067432 | 0,000818 |
| 128³ | 0,010 | 0,276000 | 0,067288 | 0,001782 |

Na sve tri putanje samo $r_8$ prelazi oba praga. Na $128^3$ ukupna energija pada s 1,2536 na 0,36855. Na $K=16,32$ maksimumi su na zadnjem uzorku, pa pokus još ne locira obrat. Pri $K=32$ razlika među mrežama je velika prema samoj vrijednosti omjera. Fiksni rez ne dopušta zaključak o nestanku visokog repa. $r_K$ je omjer glatko ponderirane energije i korigiranog donora, a ne udio u ukupnoj energiji. Prelazak jednog praga nije singularnost.

**Odluka za RAW-SHELL-NS02.** Pratiti isti ulaz do $t=2$ na $128^3$ s koracima 0,01 i 0,005 te na $160^3$ s korakom 0,01. Posebno zabilježiti vrijeme prvog prijelaza i je li vrh na kraju zapisa. Usporediti samo uparene putanje. Rez ispod $N/3$ po svakoj koordinati ne razlučuje sve smjerove na radijusu 64 ni na jednoj od tih mreža. Skalu 32 zato zadržati kao dijagnostiku. [Protokol i lokalni rezultati](../evidence/RAW-SHELL-NS02/local_summary.json).

### Reprodukcija

U [NS01](../evidence/RAW-SHELL-NS01/) su izvorni kod, parametri i izvještaj. [Radni postupak](../../../../.github/workflows/core-raw-shell-ns01.yml) sadrži identifikatore triju izvornih FT31-J arhiva i pokretanje provjera. Za dodatne lokalne rezultate iz direktorija [NS02](../evidence/RAW-SHELL-NS02/) pokrenuti uz NumPy 2.3.5, SciPy 1.17.0 i jedan BLAS thread

~~~bash
python crossing02.py 48 60
python crossing02.py 72 60
python crossing02.py 72 120
python crossing02.py 96 60
python nested02.py 96 80
python nested02.py 96 160
python nested02.py 128 80
~~~

Podrazumijevano trajanje dodatnog testa je 0,8. Za produljene pokuse [NS02](../../../../.github/workflows/core-raw-shell-ns02.yml) postavlja trajanje izričito. Obje skupine rabe iste fizičke početne koeficijente. Lokalni dodatni pokusi nisu dio udaljenog pokretanja NS01. Nema nove tvrdnje o H12, FT31-I ni EXIT certifikatima.

[Produljena kampanja RAW-SHELL-NS02, pokretanje 49370531745](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49370531745) · [parametri i tri identifikatora poslova](../evidence/RAW-SHELL-NS02/registration.json). Status u trenutku upisa je u tijeku. Rezultati do 0,8 u gornjoj tablici dobiveni su zasebno prije pokretanja.
