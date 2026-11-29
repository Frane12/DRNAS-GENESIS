# Autonomni DRNAS CORE 0.41.2

Središnji ulaz je `drnas.py --file`. Pošalji jedan formalizirani zadatak ili portfelj. Za `kind: autonomous` sustav iz strukture problema gradi redoslijed primjenjivih postupaka, dijeli monotoni rok među pokušajima i zaustavlja pretragu kad NHC prihvati tvrdnju. U izlazu ostaju stvarni budžet, metoda, razlog ishoda i SHA-256 zahtjeva za svaki pokušaj.

```mermaid
flowchart TD
    T["Formalizirani zadatak"] --> P["Odabir i budžet"]
    P --> M["CORE ili GENESIS"]
    P --> R["Istraživačka reprodukcija"]
    M --> N["NEMESIS i NHC"]
    N -->|Prihvaćen certifikat| S["Tvrdnja i dokazna memorija"]
    N -->|Pokušaj bez certifikata| P
    P -->|Iscrpljeni postupci| U["Otvoren slučaj"]
    R --> E["Rezultat reprodukcije"]
```

| Izvor | Uključena funkcija | Opseg dokaza |
| --- | --- | --- |
| DRNAS-SAT CORE | `default`, `regional5`, `freedom` i izričito odabrani postojeći načini | NHC povezuje SAT modele i UNSAT dokaze s izvornim DIMACS-om |
| ATLAS18 | `core` s `mode: rup-hall` | C++ RUP checker provjerava nedostajuće mutex klauzule. Vanjski auditor provjerava disjunktne zahtjeve, pokriće i Hallovu nejednakost. Format je `drnas-rup-subset-hall-v1` |
| MATH 0.4 / AUTO 0.4 | `kind: math`, `op: congruence` ili `op: inertia` | Točni racionalni koraci kongruencije i inercija simetrične matrice |
| MATH 0.5 / AR06 | `op: ode_stability` u autonomnom načinu, s AR06 kao idućim postupkom | Lyapunovljevi certifikati, LaSalle i dopušteni protuprimjeri stabilnosti za zadanu polinomsku EDO |
| AR07 / AR08 | `kind: genesis`, `engine: ar_dynamics`, cilj `invariants` ili `reduction` | Zakoni očuvanja do zadane granice stupnja ili invarijantni graf i egzaktna rekonstrukcija |
| NS60–63 | `kind: navier_stokes`, `max_order: 3` | Vektorska Abelova ograda, vremenski uređena ograda, lokalni bootstrap i promjena reference. Dovoljni uvjeti za zadane nekomprimirane periodičke podatke |
| LYAP01–06 / NS20 / NS25 | `kind: research_replay` i točan ID modula | Izvor se provjerava SHA-256 i izvodi u radnoj mapi. Reprodukcija nosi status `RESEARCH_ONLY` |
| YM40 | `kind: ym`, `module: ym40_variational_controls` | Ponovno se izvode varijacijske i gauge kontrole na konačnom modelu. Opažanja imaju istraživački status |

## Pokretanje

```sh
python3 drnas.py --capabilities
python3 drnas.py --file runtime/developer_kit/examples/autonomous_portfolio.json --seconds 60 --out runs
python3 migration/check_task_entrypoint.py -v
python3 migration/check_navier_stokes.py -v
```

`--math` i dalje prima postojeće ulaze 0.3. Operacije `inertia`, `congruence` i `ode_stability` dostupne su i kroz taj ulaz. Za provjeru istog certifikata iz SQLite spremnika koristi `--memory` i `memory_only: true` na istom zadatku. Neovisna provjera ponavlja se pri spremanju i čitanju.

Izravni NS zadatak zadržava zadani red dva. Treći red dopušta `vector_abel`, `time_ordered`, `local_bootstrap` i `shear_switch`. Autonomni NS zadatak bez izričite granice isprobava red dva i zatim napredne metode. Svi NS certifikati odnose se na dostavljeno nestlačivo polje s konačnim brojem egzaktnih Fourierovih modova, pozitivnu viskoznost i neforsirani periodički trotorus. Certifikat AR08 za stabilnost na invarijantnom grafu nosi zaseban opseg od rezultata za puni prostor stanja.

SAT pokušaj bez certificiranog modela ili dokaza ostavlja otvoren zapis sa SHA-256 izvornog CNF-a, dimenzijama i pokušanim metodama. Referentni CDCL solveri pripadaju uparenom mjerenju. Probni rezultati YM-a i ostali istraživački izlazi ostaju dostupni za reprodukciju.

## Podrijetlo i provjera instalacije

Izvorne komponente SAT jezgre preuzete su iz revizije `9bed67436e462e66e4fbade406ba1376186c2655` u DRNAS-SAT-u. U zasebnom popisu sačuvani su SHA-256 uvezenih datoteka i arhiva te Git revizije novih adaptacija. [Izvori modula](autonomous_sources.json).

Nadogradnja ima vlastiti manifest promijenjenih datoteka iznad arhivskog manifesta 0.41.1. Instalacijska provjera obuhvaća oba manifesta. GitHubova provjera koristi hidratizirani LFS sadržaj. Testovi protokola i tamper kontrole prolaze kroz isti ulaz koji prima stvarni zadatak.
