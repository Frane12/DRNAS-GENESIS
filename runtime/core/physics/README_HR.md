# DRNAS CORE — objedinjeni fizikalni laboratorij

Verzija **0.3.0-physics.1**, 27. studenoga 2026. Autor projekta: Frane Drnas. Ovo je izvršna nadogradnja postojeće CORE jezgre, s novim Python upravljačem. Izvorni C++ solver i njegovi algoritmi nisu prepisani. Temelj je razvojna grana `development/drnas-core`, commit `9bed67436e462e66e4fbade406ba1376186c2655`.

## Ažurirane komponente

23 paketa su evidentirana s točnom verzijom i SHA-256 sadržaja u `component_index.json`. Devet ima pregledan izvršni adapter; ostalih 14 služi kao referentni materijal i ne pokreće se proizvoljno. Izvorne arhive u `components/archives/` ostaju neizmijenjene, uključujući licence. Pokretanja koriste nove radne kopije i prvo uklanjaju očekivane stare izlaze.

```bash
python3 core/physics/lab.py --list-components
python3 core/physics/lab.py --suite components --seconds 600 --per-task 180
python3 core/physics/lab.py --suite full --seconds 1200 --per-task 240
python3 core/physics/component_tests.py
```

| Komponenta | Povezana sposobnost | Granica |
|---|---|---|
| YM123 generator | Generiranje, analiza i sinteza kvadratnih modalnih energija; rezultat prelazi u native CORE PSD provjeru | Zadani model triju masa i ograničena gramatika |
| YM124 mehanizam | Ponovljena C++ pretraga brijega/opruge i provjera rada, tolerancija i profila | Idealni model; nema gotovog proizvodnog nacrta ili fizičkog prototipa |
| ENERGY03 | Toplinsko prikupljanje: pretraga i zasebni skalarni račun | Sintetički stacionarni uvjeti i izričite pojednostavljujuće pretpostavke |
| YM118 korekcije | Dodavanje izraza iz reziduala i usrednjivanje faze | Poznati modeli jednoslojne transmisije |
| YM118 rekurzija | Adaptivni racionalni razvoj ODE i točno ponovno računanje granice pogreške | Regularne linearne ODE s polinomskim koeficijentima; dva slučaja ostaju UNKNOWN |
| YM117 prijenos | Uporaba prethodne baze izraza na poznatim ilustrativnim zadacima | 12/14 u memorijskom načinu; nije opći benchmark solvera |
| YM122 pretvorba | Grupiranje TEG modula, uključujući jaču referencu sa zaobilaženjem modula | Konstantni parametri i zadane temperature spojeva |
| YM122 povezivanje | Povezivanje generiranih potencijala i optička aproksimacija | Zadan katalog; bez laboratorijske realizacije |
| K12 | Reducibilni EW2 članovi i dosljednost konvencije masa | Naslijeđeni QCD kernel je fiksiran ulaz, nije nanovo izračunan; potpuni EW2 ostaje otvoren |

C++ komponente trebaju `g++`; adaptivna rekurzija treba Boost zaglavlja. YM124 treba pandas, dodan u requirements.txt. Testirano s pandas 2.2.3. Potpuni skup sada uključuje i energetski test i kvantnu uzročnost te nove komponente. Budžet je gornja granica, ne obećanje trajanja na svakom uređaju.

Rezultati ponovljenih izvornih pokusa označeni su `ARCHIVE_REPLAY`. Provjera poznatih sintetičkih primjera ne postaje nov slijepi test ili dokaz nove prirodne teorije. Poseban novi prijenos YM123 → racionalna matrica energije → izvorni CORE ima vlastiti zasebno provjeren certifikat. `IZVJESTAJ_KOMPONENTE.html` daje točan status završne provjere i cjelokupni katalog.

## Kvantna uzročnost

```bash
python3 core/physics/lab.py --task core/physics/examples/causality.json --seconds 120 --per-task 90 --out core/physics/my_causality
python3 core/physics/causality_tests.py
```

Zadatak `causality` provjerava 4.096 kombinacija stanja dvaju kubita i lokalnih CPTP operacija, kontrolu postselekcije te 12.096 parova priprema uz hipotetsko nelinearno pravilo. Sačuvane matrice ponovno se računaju neovisnom tenzorskom kontrakcijom. Točan racionalni primjer pokazuje da dvije pripreme iste matrice I/2 nakon granski primijenjenog nelinearnog pravila daju vjerojatnosti 1/2 i 4/5. To je uvjetni protuprimjer tom pravilu, ne nova fizikalna pojava ili dozvoljena kvantna operacija. Standardne CPTP mape već pretpostavljaju linearnost i čuvanje traga, pa njihova numerička provjera nije neovisan pokus koji dokazuje relativnost. Detalji su u `IZVJESTAJ_UZROCNOST.html` u korijenu paketa i zapisima `core/physics/causality_release/`.

## Novi energetski zadatak

```bash
python3 core/physics/lab.py --task core/physics/examples/energy_panel.json --seconds 100 --per-task 80 --out core/physics/my_energy_results
python3 core/physics/energy_tests.py
```

Opt-in modul `energy_inverse` prvo bira kandidate s oglašenim izlazom većim od označenog ulaza, zatim rekonstruira sve tokove i promjene zaliha. Pretražuje 3.774 točke u osam izričito zadanih obitelji. Od 1.266 početnih pogodaka, 12 su namjerno uključene kontrole prividne snage; ostali koriste vanjski izvor ili početnu zalihu. U ovoj pretrazi nema izlaza većeg od ukupno predane energije ni radnog viška pri obnovljenom stanju bez dodatnog izvora. To je provjera zadanih modela, ne iscrpna pretraga prirode ni eksperimentalna potvrda zakona.

Neovisni provjerivač koristi racionalnu aritmetiku i drugi postupak evolucije kvantne matrice gustoće. U kvantnom modelu jedinica energije je razmak razina, a pretpostavljen trošak upravljanja 0,01 te jedinice po četveropulsnom postupku. Taj trošak nije izmjeren ili izveden fundamentalni minimum. Promjena tog troška mijenja oglašeni omjer. Toplinska pumpa 61× označava idealni reverzibilni limit pri 300 K → 305 K, a ne uređaj s potvrđenom snagom. Svi povijesni rezultati ostaju zasebni od novog energetskog zadatka.

## Pokreni

Testirano na Linuxu x86-64, Pythonu 3, C++20, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 i mpmath 1.3.0. Za gradnju trebaju Boost zaglavlja i OpenSSL razvojne datoteke. U paketu je i ovdje izgrađena Linux izvršna datoteka; na drugoj arhitekturi ponovno izgradi CORE. Ovo nije Android APK niti razgovorni AI.

Iz korijena raspakiranog paketa:

```bash
python3 -m pip install -r core/physics/requirements.txt
bash core/build.sh
python3 core/physics/lab.py --suite full --seconds 1200 --per-task 240
```

U `core/physics/results/report.html` otvori pregled. `latest.json`, pojedinačni ulazi, dokazi i zasebni auditi ostaju uz njega. Pokretanje ne treba mrežu nakon instalacije ovisnosti. Parametar `--seconds` ograničava ukupno izvršavanje i provjere; `--per-task` ograničava jednu metodu. Svaki proces ima vanjski rok i prekida se cijela njegova grupa. Nema jamstva dovršetka svakog istraživačkog pitanja u tom vremenu.

```bash
python3 core/physics/lab.py --task core/physics/examples/relacija.json --seconds 60 --per-task 15
python3 core/physics/lab.py --task core/physics/examples/slobodna_pretraga.json --seconds 60 --per-task 15
python3 core/physics/tests.py
```

Za dulju sesiju dopušten je budžet do 86400 sekundi. To je najdulje trajanje pojedinog pokretanja, a ne obećanje da se posao nastavlja kada se računalo ugasi. Stanje i obavljeni koraci upisuju se nakon svakog završenog zadatka. Nedovršeni red nalazi se u `latest.json` pod `pending`; iz njega se može izraditi novi JSON popis zadataka. Izlazni direktoriji imaju jedinstvene oznake. Memoriju možeš zadati s `--memory /put/do/stanje.sqlite`; `--fifo` isključuje promjenu početnog redoslijeda po povijesnim troškovima.

## Što je stvarno spojeno

| Sastavnica | Izvršna povezanost | Granica |
|---|---|---|
| Izvorni CORE | Zaseban native proces, izvorni `run.py` i dodatno `operator_verify.py` | Nema CDCL fallbacka; konačni racionalni operatori, ne opći kvantni teorem |
| YM54 | Pokreće se izvorni `discover54.py`; pronađene Diracove matrice prelaze u novi audit i CORE | Zadani relativistički postulati i Paulijeva gramatika |
| YM86 | Izvorni vakuumski, rang i spektralni kod, s provjerama izlaza | Ne određuje apsolutnu energiju vakuuma |
| CARNOT01–03 | Izvornih pet skripti, uključujući provjerivače | Korelacije i ne-ciklički protokoli nisu pobijanje Carnotova ciklusa |
| DG5 | Izvorna pretraga i preciziranje, oba se stvarno izvršavaju | Ograničeni adijabatski kozmički model i približni podaci |
| K07 | Izvorni test uklanjanja ulaza i račun konstante | Broj ovisi o mjerenim ulazima; nije izvođenje konstante iz ničega |
| RC5 | Zamrznuta memorija bira i ponovno izvodi metodu na prvom poznatom testnom zadatku | Jedan arhivirani slučaj, ne novi test 60 zadataka |
| Ostale povijesne grane | Sadržajno pregledane i indeksirane | Nisu svi njihovi algoritmi pretvoreni u izvršne module |

Izvorne datoteke u `vendor/` sačuvane su neizmijenjene, s SHA-256 zapisom u `vendor_provenance.json`. Pokreću se kopije; naslijeđeni izlazi koji se očekuju ponovno generirati prvo se brišu iz kopije. Time stari rezultat ne može glumiti novo pokretanje. Ugrađene licence vanjskih izvora ostaju uz njih.

## Dopušteni potezi

- Uređivanje redoslijeda registriranih metoda prema njihovim izmjerenim troškovima. Nema tvrdnje da je ta jednostavna politika već bolja od fiksnog redoslijeda.
- Točna racionalna i simbolička algebra, generiranje kandidata iz ograničene gramatike, nulprostori, dimenzije, protuprimjeri i granice.
- Provjera izmijenjenih hipoteza. Lorentzova invarijantnost nije obavezan filtar za svaku hipotetsku teoriju: zadatak mora navesti što pretpostavlja i što provjerava.
- Usporedba različitih numeričkih formulacija i automatsko povećavanje mreže 64 → 128 → 256 kada pogreška prelazi zadani prag. Na najvećoj mreži rezultat može i dalje biti iznad praga; to se ne naziva konvergiranim rješenjem.
- Stvarni prijenos YM54 → Diracova algebra → racionalni operator → CORE certifikat. Za zadane CHSH postavke također se stvara PSD operator koji prihvaća CORE.
- Trajna memorija rezultata, pretpostavki, statusa i troškova; zapis povijesnog uspjeha nikad se ne prihvaća kao dokaz novog ulaza.
- Predlaganje dodatnog retka mjerenja koji uklanja matematičku neodređenost. Takav redak nije automatski izvediv laboratorijski pokus.

Nema neograničenog generiranja i izvođenja proizvoljnog koda, proizvoljnih novih fizičkih zakona, univerzalne obrade prirodnog jezika ni jamstva potpune pretrage. Nova metoda zahtijeva eksplicitni adapter i provjerivač. To je granica ove konkretne verzije, a ne obećanje buduće sposobnosti.

## Vlastito pitanje

Primjeri JSON ulaza nalaze se u `examples/`. Svaki ulaz ima `id` i `kind`:

| `kind` | Parametri | Što vraća |
|---|---|---|
| `hypothesis` | `variables`, `domains`, `lhs`, `rhs` | Racionalni identitet, točan protuprimjer ili UNKNOWN |
| `dimensions` | `names`, `dimensions`, `target` | Dimenzijski dopušten monom i bezdimenzijske smjerove |
| `identifiability` | `matrix`, `measurement_menu` | Rang, neodredive kombinacije i korisne hipotetske retke |
| `infer` | `train`, `holdout`, `max_degree` | Kandidat unutar jednovarijabilne polinomske gramatike |
| `schwarzschild` | racionalni `epsilon` | Test metrike f(r)=1−2M/r+epsilon·M²/r² uz vakuumsku pretpostavku |
| `evolution` | `N`, `tolerance` | Numeričku kontrolu slobodne Schrödingerove evolucije |
| `lorentz`, `dirac`, `bell`, `limits`, `measurements` | unaprijed definiran pokus | Jasno ograničen dokazni ili usporedni rezultat |
| `legacy` | `module`: ym54, ym86, carnot, dg5, k07, rc5 | Ponovno izvršen postojeći modul |

Racionalni izrazi imaju JSON operacije `add`, `mul`, `pow` i cijele eksponente od −8 do 8. Brojevi mogu biti cijeli ili stringovi poput `"3/7"`. Ne koristi se `eval`. Domena uzorkovanja je konačan zatvoreni interval cjelobrojnih vrijednosti; nije obuhvat svih realnih brojeva. Ako simbolička identitetska provjera uspije, ona vrijedi algebarski uz nenulte izvorne nazivnike. Ako u uzorkovanju nema protuprimjera, rezultat je UNKNOWN, a ne dokaz.

## Dokazni ugovor

`EXACT_CONDITIONAL` je točan rezultat unutar navedenog modela. `CORE_VERIFIED` znači prihvaćen native certifikat za konkretan konačni operator. `NUMERICAL_CHECK` je numerička kontrola; `CONDITIONAL_CANDIDATE` je kandidat dobiven iz zadanih podataka; `PUBLISHED_DATA_COMPARISON` je aritmetika nad objavljenim sažecima. `ARCHIVE_REPLAY` potvrđuje ponavljanje izvornog programa i provjere njegovih izlaza, ne neovisni formalni dokaz cijele fizike. `COUNTEREXAMPLE_IN_MODEL` pobija navedenu tvrdnju u modelu. UNKNOWN, TIMEOUT i AUDIT_LIMIT nisu uspjesi.

Provjerivači gdje je moguće koriste drugi račun: simpektičke bitove za Diracovu antikomutaciju, racionalnu eliminaciju za rang, Fourierov spektar za Crank–Nicolsonovu evoluciju, reducirane sferne formule za Riccijev tenzor te izvorni CORE-ov racionalni checker. Simboličke provjere dijele SymPy i nisu formalizacija u Lean/Coq/Isabelle.

## Provjera ove isporuke

Zamrznuto završno pokretanje je u `delivery_validation/`. Prošlo je 21/21 zadataka, od toga šest stvarnih arhivskih ponavljanja i dva izvorna CORE certifikata. Zasebno je prošlo 85/85 novih programskih kontrola, uključujući lažne dokaze, oštećen operator, pogrešan rang, preklapanje treninga i provjere, protuprimjere i vanjski prekid.

Postojeći CORE prošao je svoj test s 420 formula istinitosne tablice i ostalim kontrolama (`environment_and_native_validation.json`); 15/15 postojećih operatorskih slučajeva također je prošlo. Brojevi nisu broj novih otkrića niti usporedba brzine s drugim solverima. Neobjavljeni CI rezultati nisu pretpostavljeni. GitHub grane nisu ovim paketom objavljene niti spojene u main.
