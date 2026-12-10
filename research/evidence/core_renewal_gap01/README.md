# Ponovna pobuda nakon pada enstrofije

U prostorno periodičnom, neforsiranom 3D pokusu integrirali smo isto početno polje pri dvije viskoznosti, izmjerili koliko enstrofija izgubi nakon prvog vrha i pratili je do sljedećeg maksimuma. Iz iste smo kontrolne točke ponovili račun uz promjenu predznaka dviju različitih skupina Fourierovih modova. Povezali smo to s procjenom rada koji može potisnuti enstrofiju iznad svih prethodnih rekorda. Opća konačnost tog rada ostaje otvorena.

![Cijeli drugi uspon i učinak promjene faze](results/povrat-rekorda.svg)

## Što smo pronašli u novim podacima

[PRESSURE-BREATHING01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48590586660), [SYSTEM-RECORD01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48588587267) i [SYSTEM-PACKETS01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48583713000) sadrže pet uparenih konfiguracija. Za svaku smo otvorili sva tri arhiva. Po vremenskim točkama provjereno je slaganje energije, enstrofije, palinstrofije, prijenosa po frekvencijskim pojasevima i dvaju neovisnih izračuna rastezanja. Gusta energetska tablica označava $\|\omega\|_2^2$ slovom Z, dok paketni zapis koristi $Z=\|\omega\|_2^2/2$. Faktor dva uračunat je pri spajanju. Svi ovdje navedeni rezultati odnose se na neforsirani periodični model.

| Viskoznost | Prvi vrh | Prvo dno nakon vrha | Prvi povratak do starog rekorda | $Z(1{,}50)/H$ |
| --- | ---: | ---: | ---: | ---: |
| 0,02 | 1,110 | 1,234 | 1,292 | 1,10914 |
| 0,04 | 0,908 | 1,295 | do 1,50 nije zabilježen | 0,89197 |

Ovdje je početno polje izvorne osnovne frekvencije. Ranijih 75,2 % bilo je izmjereno na drugoj kontroli s trostrukom osnovnom frekvencijom.

Tablica koristi arhivsku mrežu $128^3$ i vremenske uzorke razmaknute za 0,001. Referentna $96^3$ također nalazi prvo ponovno dostizanje pri 1,292. Na $128^3$ u spektralnom repu $|k|\ge N/4$ pri tom povratku nalazi se 6,25 % palinstrofije. Na kraju snimke taj udio iznosi 7,04 % za manju i 0,21 % za veću viskoznost. Usporedba dviju diskretizacija daje numeričku provjeru.

Od dna do 1,50 pri manjoj viskoznosti dobiveno je 0,11170 jedinica $\log Z$ uz početni manjak od 0,00812. Pri većoj viskoznosti dobiveno je 0,04894 uz manjak od 0,16326. Udio nadoknađenog **linearnog** pada u drugom slučaju iznosi 28,28 %. Pojas $2<|k|\le4$ daje najveći pojedinačni doprinos integriranom rastezanju tijekom prve od te dvije obnove. Njegov doprinos iznosi 0,328 jedinica $\log Z$. Ostali pojasevi i viskoznost također ulaze u ukupnu bilancu. Pogreška rekonstrukcije stvarnog dobitka integriranjem svih pojaseva bila je 0,00042 odnosno 0,00013. Izračun je kvadratura na uzorcima.

[SPATIAL-ENERGY01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48594846529) daje prostorni presjek. Na $96^3$ i $128^3$, uz $\nu=0{,}02$ i $t=1{,}30$, jedan posto volumena s najvećom vrtložnošću sadržavao je približno 11,13 % enstrofije i 0,64 % kinetičke energije. Trenutačna promjena energije unutar tada fiksirane prostorne maske bila je negativna. Maska se nanovo bira na svakom presjeku. Iz tog podatka ne slijedi promjena energije istog materijalnog paketa tijekom cijelog ciklusa.

## Završen drugi uspon izvorne putanje

| Mreža | Viskoznost | Drugi vrh između vremena | Drugi vrh / prvi | Udio palinstrofije u repu pri vrhu |
| --- | ---: | --- | ---: | ---: |
| 64³ | 0,02 | 2,14000 i 2,14200 | 140,88 % | 45,22 % |
| 64³ | 0,04 | 1,84200 i 1,84400 | 94,45 % | 13,65 % |
| 96³ | 0,02 | 2,14375 i 2,14500 | 141,28 % | 20,63 % |
| 96³ | 0,04 | 1,84375 i 1,84500 | 94,45 % | 2,54 % |
| 128³ | 0,02 | 2,14400 i 2,14500 | 141,32 % | 8,27 % |
| 128³ | 0,04 | 1,84400 i 1,84500 | 94,45 % | 0,33 % |

Na 128³ pri većoj viskoznosti cijela je pobuda nadoknadila 63,14 % prethodnog pada. Pri manjoj viskoznosti povratak iznad rekorda nastupa prije 1,50. Razlike viših rezolucija i udjeli spektralnog repa iskazani su da se odvoji pouzdanost smjera promjene od preciznosti maksimuma.

Od prvog do drugog vrha preostala ukupna kinetička energija smanjila se s 82,99 % na 50,54 % početne energije pri manjoj viskoznosti i s 79,39 % na 49,13 % pri većoj. Račun koristi $E(t)=E(0)-2\nu\int_0^t Z(s)\,ds$ i trapeznu kvadraturu. Na kraju preklapanja, pri 1,50, rekonstruiranu smo vrijednost provjerili prema izravno spremljenoj energiji.

Od dna do drugog vrha integrirali smo i rad rastezanja $W/Z$ te viskozni gubitak $\nu Q/Z$. U istim jedinicama vrijedi sljedeća bilanca.

| Viskoznost na 128³ | Rad rastezanja | Viskozni gubitak | Dobiveni $\log Z$ | Manjak do prvog vrha |
| ---: | ---: | ---: | ---: | ---: |
| 0,02 | 3,50883 | 3,15482 | 0,35400 | 0,00812 |
| 0,04 | 1,52918 | 1,42305 | 0,10614 | 0,16326 |

Stari rekord premašen je kada dobitak nakon viskoznog gubitka premaši početni manjak. Ta je bilanca egzaktna za glatku putanju, a navedene vrijednosti su numeričke kvadrature.

H je prvi vrh na odgovarajućoj mreži. Vrhove i dna određuje promjena predznaka $W-\nu Q$. U [mjerama](results/measured.json) sačuvan je interval između dvaju susjednih uzoraka za svaki preokret. U budućnosti se mogu pojaviti daljnje pobude.

## Promjena faze pri istoj energiji

Vrijeme intervencije odabrano je retrospektivno nakon pregleda arhivskih podataka. Uzeli smo prvi dijagnostički termin na mreži razmaka 0,05 nakon dna, tj. 1,25 ili 1,30. Množenje svih brzinskih koeficijenata odabranog pojasa s −1 mijenja fazu za $\pi$. Na točnoj kontrolnoj točki ostaju jednaki svaka pojedinačna modalna energija te ukupni $E,Z,Q$. Slijedi slobodna NS evolucija. Ovaj je zahvat promjena početnog stanja nastavka. Označavanje pojasa ovisi o koordinatama Fourierove analize na torusu, a izmijenjena skupina modova može utjecati na cijelo prostorno polje.

| Viskoznost | Zahvat na 96³ | Početna stopa rasta $Z'/Z$ nakon zahvata | Prvi uzorak iznad prethodnog rekorda | $Z(1{,}50)/H$ |
| ---: | --- | ---: | ---: | ---: |
| 0,02 | Izvorni nastavak | 0,076 | 1,29125 | 1,10909 |
| 0,02 | Obrat predznaka u $2<\lvert k\rvert\le4$ | -1,776 | 1,35125 | 1,19917 |
| 0,02 | Obrat predznaka u $4<\lvert k\rvert\le8$ | -1,466 | 1,34500 | 1,16498 |
| 0,04 | Izvorni nastavak | 0,022 | ispod do 1,50 | 0,89197 |
| 0,04 | Obrat predznaka u $2<\lvert k\rvert\le4$ | -1,595 | ispod do 1,50 | 0,87215 |
| 0,04 | Obrat predznaka u $4<\lvert k\rvert\le8$ | -1,065 | ispod do 1,50 | 0,87361 |

Pri manjoj viskoznosti oba zahvata najprije okrenu rast u pad i odgode rušenje rekorda. Nakon toga oba daju viši završni omjer od izvornog nastavka. Pri većoj viskoznosti oba zahvata snize završni omjer. Početni predznak bruto promjene enstrofije nije dovoljan za predviđanje dobitka cijele epizode.

Iz pokusa se može odrediti učinak točno te promjene faza. Svakom se zahvatu mijenja više međusobno vezanih trojki modova. Usporedba s drugim pojasom služi kao kontrola osjetljivosti. Signali u izmijenjenim granama kraći su od produžene kontrolne putanje.

## Ograda i provjera kandidata s tlakom

Za svaki disjunktni vremenski blok od visokofrekvencijskog rada iznad viskoznosti oduzima se koliko enstrofiji na početku nedostaje do prethodnog rekorda. Dokazali smo da se zbroj pozitivnih ostataka razlikuje od ukupnog rasta $\log H$ za najviše konačan iznos kontroliran početnom energijom i viskoznošću uz fiksiran početni rez i normalizaciju. Ravnomjerna procjena tog zbroja za opće podatke otvoreni je korak. [Cijeli izvod](KRITERIJ.md)

Za dokumentirane procjene biramo $K_0=2$, pa je tijekom obiju opaženih obnova do 1,50 niski pojas $|k|\le2$. Na vremenskoj interpolaciji arhivskih podataka izravni rad viših modova nakon oduzimanja ukupnog viskoznog gubitka ostaje negativan u oba slučaja. Niski pojasevi stoga mogu sudjelovati i u pravom novom rekordu uz konačnu raspoloživu energiju. Glatko koncentrirano početno polje iz drugog pokusa, uz istu viskoznost 0,02, ipak počinje s pozitivnim visokofrekvencijskim viškom. Opća tvrdnja o njegovom stalnom trenutačnom prigušenju pada već na tom primjeru. U izvodu je i eksplicitan trigonometrijski protuprimjer. Na cijelom prostoru reskaliranje jednog istog lokalnog rješenja spušta apsolutnu energetsku cijenu fiksnog relativnog rasta proizvoljno blizu nuli. Time otpada i moguća barijera u obliku jedne obavezne količine potrošene energije po takvom porastu, neovisne o prostornoj skali.

| Viskoznost | $t$ | Usklađenost $c$ | Potrebna usklađenost $c_\nu$ | $(W_h-\nu Q)/Z$ | Prethodni $C_{\rm potrebni}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0,02 | 1,2500 | 0,0969 | 0,2130 | -1,5943 | 0,0194 |
| 0,02 | 1,3000 | 0,1057 | 0,1952 | -1,2708 | 0,0304 |
| 0,02 | 1,5000 | 0,1358 | 0,1644 | -0,5062 | 0,0424 |
| 0,04 | 1,2500 | 0,0947 | 0,4029 | -1,9986 | 0,0041 |
| 0,04 | 1,3000 | 0,1111 | 0,3712 | -1,6812 | 0,0216 |
| 0,04 | 1,5000 | 0,1749 | 0,3097 | -1,0618 | 0,0387 |

Omjer usklađenosti predstavlja normirani skalarni produkt kompatibilne deformacije i kvadratnog izvora. Na prikazanim presjecima ispod je praga. Na koncentriranom kontrolnom polju početni omjer 0,1521 prelazi prag 0,0151, što daje pozitivan visoki višak. Zato približno jednaka kutna usklađenost može proizvesti različit ishod ovisno o palinstrofiji i prostornoj koncentraciji izvora. U početnom trenutku referentnog polja točna potpora je unutar reza. Tada kut nema značenje. U sažetku je izostavljen jer zaokruživanje Fourierove transformacije može ostaviti numerički trag izvan točne potpore.

[Prethodni kandidat s povratnim djelovanjem tlaka](../core_pressure_feedback01/) koristi $\mathcal F=1+(Z/Z_0)^2+(\tau W_+/Z_0)^2$, $\tau=Z_0/(\nu Q_0)$. Za usporedbu koeficijenata koriste se prostorni prosjeci. Derivacije $W$ i pripadna tlačna bilanca izračunate su na proširenoj Fourierovoj mreži iz pripadnog prostornog polja. Za svaki je presjek provjerena i neovisna vrijednost derivacije iz jednadžbe brzine.

## Dodatak iz najnovijeg pokusa s tlakom

Tijekom izvođenja objavljen je [PRESSURE-WEIGHTED01](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7593883504). U njegovim izvornim snimkama ostatak je obuhvaćao i viskoznu kovarijancu i učinak odsijecanja modova. Na stvarnim poljima $64^3$ iz ove iteracije odvojeno smo izračunali oba člana. Neka je $a=W/(2Z)$, $\xi=\omega/|\omega|$ kad je vrtložnost različita od nule, $\alpha=\xi^T S\xi$ i $\langle f\rangle_\omega=\int |\omega|^2 f/(2Z)$. Na glatkom polju vrijedi

$$
a'=\langle D_t\alpha\rangle_\omega+2\operatorname{Var}_\omega(\alpha)
 +\frac{\nu}{Z}\int (\alpha-a)\,\omega\cdot\Delta\omega.
$$

Normalizacija integrala usklađena je s normalizacijom enstrofije. Na odsječenoj putanji dodajemo razliku između stvarne Galerkinove derivacije i derivacije kontinuumske desne strane na istom polju. Imamo pet presjeka po viskoznosti i dvije mreže za integraciju nepolinomskih podintegralnih funkcija, $96^3$ i $128^3$. To su kvadrature istog polja $64^3$. Ne tumačimo ih kao nezavisne evolucije. Na mjestima nulte vrtložnosti ponderirani doprinos je nula.

| $t=1{,}5$ | Materijalna promjena | Dvostruka varijanca | Viskozna kovarijanca | Korekcija odsječenih modova | $a'$ na Galerkinovoj putanji |
| --- | ---: | ---: | ---: | ---: | ---: |
| $\nu=0{,}02$ | −4,989 | +11,501 | −2,625 | −2,521 | +1,366 |
| $\nu=0{,}04$ | −2,360 | +5,244 | −1,895 | −0,112 | +0,876 |

U tom trenutku povećavanje težine područja jačeg rastezanja nadvladava preostale, negativne doprinose. Korekcija zbog odsječenih modova na gruboj mreži pri manjoj viskoznosti dovoljno je velika da je nužno prikazati je zasebno. Vrijednosti svih presjeka su u [tablici](results/weighted.json). Račun se ponavlja naredbom za skriptu `experiments/weighted.py` s istim argumentima za driver, izvor i izlaz kao u ostalim pokusima, uz `--nu .02` ili `--nu .04`.

Na mrežama $24^3$ i $32^3$ reproduciran je i novi periodični četveromodni primjer iz dnevnika. U našoj oznaci $Z=29$, $Q=94$, $W=4$, a tlačni doprinos $W'$ jednak je $-128/5$. Pri $\nu=1/25$ istodobno vrijedi $Z'=6/25>0$. Negativan utjecaj tlaka na promjenu rada i pozitivan rast enstrofije mogu se pojaviti istodobno. [Neovisni numerički račun](results/pressure-control.json)

## Reprodukcija

U [manifestu](results/sources.json) nalaze se identiteti i SHA-256 sažeci korištenih arhiva. Za svaki korišteni izvorni ZIP provjereni su SHA-256 i unutarnji CRC. Novi pokusi imaju vlastite zapise za [promjene faze i certifikate](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48598078704) te za [dovršene cikluse na 128³](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48599613853). [Sažetak spojenih podataka](results/upstream.json), [mjerene vrijednosti](results/measured.json), [sirove putanje](results/putanje.zip) i [native certifikati](results/core.json) uključeni su uz ovaj zapis.

Numerička jezgra potječe iz [fiksirane eksperimentalne revizije](https://github.com/Frane12/DRNAS-GENESIS/blob/2ac13e7cf8f7245db5d61a085c19ae18f0e845e0/research/evidence/core_vortex_axis01/run.py). Na $64^3$ eksperiment promjene faze ponovljen je i s upola manjim vremenskim korakom. Pokušaj na $96^3$ s korakom 0,0025 pokrenuo je postojeću CFL provjeru. Dovršeni rezultat na $96^3$ dobiven je s korakom 0,00125. Riječ je o prostorno odsječenim Fourierovim simulacijama s vremenskom integracijom RK4.

```bash
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=research/evidence/core_record_geometry01:research/evidence/core_pressure_feedback01
p=research/evidence/core_renewal_gap01
driver=research/evidence/core_return_end01/evolve.py
mkdir -p evidence
git show 2ac13e7cf8f7245db5d61a085c19ae18f0e845e0:research/evidence/core_vortex_axis01/run.py > evidence/source.py
python "$p/intervene.py" "$driver" evidence/source.py evidence/intervention96-02.csv --n 96 --nu .02 --dt .00125 --probe
python "$p/experiments/complete_cycle.py" "$driver" evidence/source.py evidence/cycle96-02.csv --n 96 --nu .02 --dt .00125
python "$p/control.py" "$driver" evidence/source.py evidence/concentrated.csv
python "$p/certify.py" . research/evidence/core_return_end01/proof.py evidence/certifikati
```

Isti pozivi s $\nu=0{,}04$ reproduciraju drugi slučaj. Uz prethodno preuzete arhive nazvane prema manifestu, `join.py ARHIVI IZLAZ.json` ponavlja spajanje. Core je provjerio četiri skalarne implikacije i za dvije prejake implikacije izdao racionalne protuprimjere. Svaki je certifikat provjeren racionalnom aritmetikom. Dodatnih 1377 racionalnih kontrola pokriva predznak usklađenosti i viskozni kvadrat. Dokaz koji koristi Fourierove projekcije nalazi se u [izvodu](KRITERIJ.md).

Za ponovno crtanje grafa raspakirajte sve CSV datoteke iz mape `simulations/` u jednu mapu, u nju dodajte `upstream.json` i pokrenite `python experiments/summarize.py MAPA` te `python experiments/figure.py MAPA` iz direktorija ovog pokusa.
