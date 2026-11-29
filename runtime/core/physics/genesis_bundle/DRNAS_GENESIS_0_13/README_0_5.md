# DRNAS GENESIS 0.5.0 — tipizirani diferencijalni i tenzorski graf

Lokalni izvršni razvojni prototip, nastavak GENESIS 0.4.0. Zadržani su prethodni CLI-jevi, katalozi, kod, rezultati i certifikati. Novi `run_field.py` služi za zajedničku pretragu algebarskih i diferencijalnih posljedica. Nema CDCL-a. Nije integriran s C++ DRNAS CORE/ATLAS/YM niti objavljen na GitHubu.

## Pokretanje

```sh
python -m pip install -r requirements.txt
python run_field.py --list
python run_field.py example_field.json --seconds 30 --budget 20000 > novi_certifikat.json
python run_field.py example_field.json --audit novi_certifikat.json
python benchmark_fields.py
python validate_fields.py
# Starije jezgre:
python run_catalog.py example_catalog.json --audit certificate_catalog.json
python run_genesis.py example.json --seconds 5 --budget 10000 > novi_legacy.json
python audit.py example.json novi_legacy.json
```

Pretraga koristi zajednički monotoni rok i broj pokušaja, ograničava veličinu izraza (240 operacija), dubinu traga (18), veličinu skupa (4000) i derivacije polja do četvrtog reda. Pojedine SymPy operacije, učitavanje kataloga i audit mogu prijeći unutarnji rok. Za nepouzdane i velike ulaze koristiti izolirani proces s vanjskim vremenskim/memorijskim ograničenjima (npr. Linux `timeout 40s ...`). Nije siguran javni servis. Ni prethodni ni novi CLI nisu sučelje za slobodan prirodni jezik.

## Katalog i tipovi

`catalog.json`: postojeće 108 veličina, 58 relacija u deset domena. `field_catalog.json`: dodatni sloj od 19 konstantnih parametara, 35 deklaracija polja (73 skalarne komponente), 39 skupina izvora. Neki su proširenja ili eksplicitno tipizirani uvozi prethodnih relacija, neki su definicije, ne 39 novih fizikalnih zakona. `build_field_catalog.py` reproducira katalog. Nisu automatski unesene fizičke konstante iz mjerenja. Novi katalog može se dostaviti s `--catalog`. `--legacy` odabire prethodni skalarni katalog za uvoze. Katalog se sastavlja i provjerava prije traženja.

- Sedam SI dimenzija; egzaktni racionalni eksponenti.
- Realni skalari, glatka polja s deklariranim ovisnostima o x, y, z, t, vektori do tri komponente i matrice/tenzori drugog reda do 3×3. Prostorni operatori koriste 3D Kartezijeve koordinate.
- Derivacije su predstavljene kanonskim višestrukim indeksima, npr. E0__xt = parcijalna derivacija komponente E[0] po x i t. Mješovite derivacije komutiraju pod deklariranom glatkoćom. Nedeklarirana ovisnost smatra se nepostojećom. Parametri su prostorno-vremenski konstantni.
- Uvoz iz starog kataloga (`legacy`, `bindings`) zahtijeva eksplicitno mapiranje svake izvorne veličine u novu tipiziranu veličinu ili derivaciju, uz sve uvjete izvornog zakona. Uvezeno osam skupina zakona iz mehanike i električnih krugova. Nema implicitnog poistovjećivanja veličina različitih sustava.
- `laws` izrijekom bira izvore; ako se izostavi, `domains` i `assumptions` određuju izbor. Ako izostane i `domains`, pretražuju se sve dostupne domene, ali samo uz izrijekom zadane uvjete. `exclude_laws` uklanja izvore. Korisnik odgovara za fizikalnu kompatibilnost pretpostavki; sustav ne dokazuje njihovu empirijsku valjanost ni globalnu konzistentnost.

### Jezik izraza

`d(expr,t)`, `grad`, `div`, `curl`, `lap`, `symgrad`, `trace`, `transpose`, `dot`, `cross`, `matmul`, `contract`, `eye(3)`. Vektori i matrice mogu se indeksirati, npr. `sigma[0][1]`. Podržani su egzaktni brojevi, zbrajanje, množenje, uvjetno dijeljenje, ograničene potencije i realne funkcije sin/cos/exp/log/sqrt. Nema proizvoljnog Python evaluiranja. Domene nazivnika i korijena moraju biti dokazano dopuštene; diferenciranje nesigurnih frakcijskih potencija odbija se. Izrazi i izvori moraju biti dimenzijski dosljedni. Tenzorska divergencija je (div T)_i = sum_j d(T_ij,x_j). `contract(A,B)` je dvostruka euklidska kontrakcija. To nije opći kovarijantni tenzorski račun.

## Zajednički istraživački postupak

1. Učitaj odabrane zakone i razvij vektorske/tenzorske relacije na komponente.
2. Samostalno generiraj parcijalne derivacije izvornih relacija do zadanog `prolongation` (0–3), samo po zadanim koordinatama `axes`.
3. Prepoznaj ciljnu veličinu ili derivaciju i sastavi graf mogućih eliminacija. Prvo pokušaj ograničeno usmjereno razvijanje definicija, zatim opću pretragu ciljne relacije. Izbor orijentacije izvora je heuristika; svaki dokaz je provjeren neovisno o redoslijedu pretrage. Primjenjuje se čuvana supstitucija ili unakrsna linearna eliminacija.
4. Izvedi izraz koji sadrži samo dopuštene `known` veličine; ciljna formula nije ulaz. `known` su simboli ili pojedine derivacije, ne nužno numeričke vrijednosti.
5. Opcionalni `observable` u istom certifikatu zadaje polinomski određeni integral ili racionalni limes. Automat prethodno izvodi integrand/izraz. Ne bira sam istraživačku veličinu ni granični režim. Ne integrira nepoznata funkcijska polja kao da su konstante.
6. Izreži dokazni DAG na nužne pretke, veži SHA256 kataloga i zadatka, ponovi korake u auditoru. `DERIVED` + `VERIFIED` označava uvjetnu matematičku posljedicu, a ne novu eksperimentalnu činjenicu. Auditor ne koristi redoslijed pretrage, ali koristi isti SymPy i zajedničke primitivne funkcije. Nije neovisni formalni dokazivač. `UNKNOWN` nije dokaz nemogućnosti.

Izvorni operatorski izraz npr. rotor je razvijen pri učitavanju, a ne zaseban automatski otkriven operator. Pretraga kombinira derivacije izvornih relacija s eliminacijama i razvijanjem izraza; još ne generira proizvoljne kompozicije svih operatora, ne uči nove primitive i ne rješava opće PDE/ODE početne/rubne probleme. Nema kompleksnih kvantnih operatora, općih koordinatnih transformacija, kovarijantnih derivacija, dinamičkog metrčkog tenzora, empirijske validacije ili literature. Očuvanje glatkoće i univerzalno točkasto važenje izvornih relacija na deklariranoj domeni su pretpostavke.

## Rezultati (stvarno izvršeno)

- Početna razvojna verzija: 23/23 (arhiva `pilot_0_5/`, s pripadajućim izvornim kodom). Poyntingov dodatni pilot ostao je UNKNOWN nakon 15 s, 2744 pokušaja. Zapis je sačuvan u `poynting_pilot.json`; potpuni izvor točne međurevizije nije arhiviran. Ne koristiti kao kontrolirani benchmark ubrzanja. Uvedena je ograničena heuristika usmjerenog razvijanja definicija jer prioritet samo manjeg broja nepoznanica može promašiti korisno privremeno proširenje izraza.
- Završna razvojna provjera: 31/31. Uključuje 25 zadataka s popisom izvora i 6 ponovljenih s izborom iz domene/pretpostavki, ne 31 međusobno neovisni fizikalni zakon. `results_0_5.json`, `run_0_5.log`. Poyntingova bilanca: 25 koraka u sažetom dokaznom DAG-u, 76 instrumentiranih pokušaja s popisom izvora ili 126 s automatskim odabirom izvora; rezultat Balance=0. Definicija Balance=d(U,t)+div(Sflux) je ulazna definicija opservabilne veličine, ne zadani rezultat nula. Nema izvora s unaprijed zadanom Poyntingovom bilancom. Testovi tlaka koriste linearizirani momentni zakon bez volumnih sila, ne gravitaciju.
- Dodatne generirane instance: 30/30; 10 spregnutih valnih relacija, 10 kvadratnih invarijanata, 10 nelinearnih transportnih relacija s novim oznakama, koeficijentima i koordinatama. Zamrznuti hashovi i generator sa sjemenom 2026112705 u `validation_0_5.json`. To su nove instance poznatih strukturnih obitelji, ne slijepi test novih fizikalnih teorija.
- 21/21 kontrola, uključujući krivotvoreni izlaz, LaTeX, hashove, izvorne zakone, derivacije, buduće roditelje dokaza, nedopuštene dimenzije, nazivnike i manjkajuće pretpostavke; izostavljen Gaussov zakon daje UNKNOWN na kontrolnom valnom zadatku. `validation_0_5.log`.
- Primjer `example_field.json` (Poynting bez ručnog izbora zakona) ima spremljen certifikat `certificate_field.json`; zasebna CLI provjera VERIFIED. Prethodni linearni primjer i prethodni skalarni kataloški certifikat ponovno provjereni VERIFIED. Nije ponovno izvršen cijeli raniji benchmark.

## Sljedeći smjer

Kompleksni Hilbertovi prostori, operatori i komutatori, kovarijantne derivacije i zakrivljena geometrija, varijacijski račun, automatski izbor promatranih veličina i graničnih režima, persistentna evaluacija strategija i povezivanje s native CORE-om. Potrebna je neovisna formalna i eksperimentalna validacija. Ne tvrdi se da je pronađen novi fizikalni zakon, univerzalan automat ili dokaz otvorenog problema.
