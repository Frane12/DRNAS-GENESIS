# DRNAS — objedinjena integracija 0.32.0

Datum: 28. studenoga 2026. Baza: **GENESIS 0.31.0 Adaptive Discovery** i postojeći DRNAS CORE. Ovo je izvršivi izvorni paket; glavni ulaz je `core/integrated.py`.

## Što je povezano

- **YM1–YM139:** sve 139 oznake imaju barem jedan izvršivi postupak. Registar ima 199 stavki: 196 postupaka i 3 dodatne zbirke izvora. Različite grane istog YM broja ostaju odvojene.
- **CORE:** stvarni solver te zasebni provjerivači SAT/UNSAT, operatora i simboličkih certifikata. Nije dodan CDCL fallback.
- **GENESIS 0.31.0:** adaptivni izbor metode i prijenos provjerenih polinomskih certifikata. Zadano se uključuje za `reasoning/nonnegative`; nije opća autonomija nad svim granama fizike.
- **NEMESIS:** izvorna ograničena pretraga protuprimjera te nova egzaktna racionalna pretraga svjedoka protiv PSD/PD tvrdnji CORE-a. Nepodržani zadaci ostaju označeni `NOT_SUPPORTED`; to ne znači da su prošli adversarijalnu provjeru.
- **NHC:** svaki javni `PASS` za zadatak dolazi iz neovisne provjere konkretnog certifikata. U proširenom GENESIS-u registrirano je 12 od 30 dokaznih ruta. Ostale ne mogu objaviti dokazanu tvrdnju ovim ulazom. Svih 30 izvornih GENESIS ruta može se izvršiti i kroz `kind: genesis_research`, s izlazom u zasebnoj datoteci, javnim statusom `UNKNOWN` i bez upisa u dokaznu memoriju. To nije zaobilaženje dokaznog uvjeta za `PASS`.
- **Memorija:** dokazna memorija ponovno provjerava certifikate pri učitavanju. Povijest troškova može promijeniti redoslijed pokušaja, ali nije dokaz.
- **Stvaran prijenos YM130 → GENESIS → CORE:** ponovno izvršeni YM130 generira polinome, NHC provjerava očuvanje energije u zadanom Hamiltonijanu, zatim CORE i NHC provjeravaju konačnu Hessovu matricu u ishodištu. To nije potvrda fizikalne teorije ni globalne dinamike.

## Brzi početak (Linux)

Otvorite terminal u ovom direktoriju. Testirano s Pythonom 3.12 na Linuxu x86_64. Priprema ovisnosti treba internet ako već nisu instalirane; rad nakon pripreme je lokalni. Paket nije Android APK niti razgovorno sučelje.

```sh
sudo apt-get install g++ libboost-dev libssl-dev liblapack-dev libblas-dev
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 verify_installation.py
bash core/build.sh
python3 core/integrated.py --list
python3 core/integrated.py --task examples/genesis_research.json --out runs/legacy --seconds 60
python3 core/integrated.py --task examples/portfolio.json --out runs/portfolio --seconds 60
python3 core/integrated.py --task examples/example_adaptive.json --memory knowledge.db --out runs/adaptive --seconds 30
python3 core/integrated.py --task examples/example_adaptive_shifted.json --memory knowledge.db --out runs/transfer --seconds 30
python3 core/integrated.py --task examples/ym130_bridge.json --out runs/bridge --seconds 90
python3 core/integrated.py --replay ym139_gravitacijska_sprega --out runs/ym139 --seconds 90
```

`verify_installation.py` provjerava isporučene datoteke; ako se prije toga ponovno prevede CORE, novi binarni hash može se razlikovati. Zato za provjeru izvornog paketa izvršite provjeru prije lokalnog prevođenja. Priložene Linux binarne datoteke nisu prenosive na sve arhitekture; izvorni kod je uključen.

Za povrat izvornog sadržaja arhiva:

```sh
python3 core/integrated.py --extract DRNAS_YM130_adaptivno_istrazivanje.zip --out restored/YM130 --seconds 120
```

Naziv arhiva uzmite točno iz `YM_INVENTAR.csv` ili `--list`. Pohranjeno je 165 arhivskih izvora kroz sadržajno adresirani registar: svaki član, putanja, način pristupa i SHA-256; jednake datoteke spremljene su jednom. Sadržaj pojedinih datoteka rekonstruira se točno, ali rekonstruirani ZIP spremnik ne mora imati isti binarni hash kao originalni ZIP. Ugniježđeni ZIP-ovi ostaju izvorne datoteke. Povijest YM33–YM39 obnovljena je iz zabilježene Git revizije; ATLAS je lokalno priložen s provjerom izvornog hasha.

## Ulaz i izlaz

Ulaz je JSON, s jednim od oblika u `examples/`. `core` sadrži `source_text` (izvorni CNF, operator ili simbolički zadatak); `genesis` sadrži `engine` i `task`; `genesis_research` sadrži `engine` i `task` te izvršava izvorni program bez objave dokaza; `ym` sadrži točan `module`; `ym130_bridge` sadrži `max_shapes` od 1 do 16; `portfolio` sadrži `tasks` i `per_task_seconds`. Nepoznati vanjski ključevi se odbijaju. Najveći ulaz je 2 MB.

Svaki poziv zapisuje `request.json`, `result.json`, svježe izvode i trag izvršavanja u novi poddirektorij `--out`. `request_sha256` veže rezultat uz zahtjev. NHC-ov `task_sha256` veže certifikat uz unutarnji zadatak; to su namjerno dva različita objekta/hasha. Izlazni kod 0 znači uredan završetak protokola, ne automatski dokazanu tvrdnju. Aplikacija mora čitati `status`, `verified_claims`, `research_state`, `nemesis` i `scope`.

| Polje/vrijednost | Značenje |
|---|---|
| `PASS` + `verified_claims` | Navedeni provjerivač prihvatio je samo navedenu, ograničenu tvrdnju. |
| `UNKNOWN` | Nema prihvaćenog dokaza: nepodržano, iscrpljen budžet, greška ili odbijen kandidat. |
| `research_state: COMPLETED` | Izvorni istraživački program uredno se izvršio; glavni status ostaje `UNKNOWN`. |
| `COMPLETED` za portfolio/bridge | Složen posao je završen; dokazi se čitaju iz podrezultata. |
| `physical_validation: false` | Računalna provjera nije opažajna/eksperimentalna potvrda prirode. |

Arhivska istraživanja se izvršavaju u zasebnoj radnoj kopiji. Stari podaci mogu biti ulaz analize; sačuvani izlazi nikad se automatski ne promiču u NHC dokaz. Lokalno izdvojeni procesi i vremenski limiti nisu OS sigurnosni sandbox za nepouzdan kod. `--seconds` je zajednički monotoni budžet za pozive i vanjsko prekidanje grupe procesa; diskovni zahvati i raspoređivanje OS-a mogu malo prijeći zadanu zidnu granicu.

## Stvarno provedena validacija

| Provjera | Rezultat |
|---|---:|
| Izvršavanje pregledanih YM/CORE ruta | 196/196 dovršeno |
| Stare GENESIS istraživačke rute | 18/18 dovršeno, bez objave dokaza |
| Novi integracijski i namjerno neispravni slučajevi | 75/75 |
| NHC Deep | 436/436 |
| Proširena dokazna memorija | 196/196 |
| GENESIS Adaptive Discovery | 1084/1084 |
| Izvorni CORE | 420 formula, 484 prihvaćena izvođenja |
| Operator / simbolički testovi | 15 / 27 prolazi |
| YM130 prijenos | 2 kandidata, po 2 neovisno provjerena podrezultata |

Brojevi se ne zbrajaju u broj neovisnih eksperimenata. Ovo su razvojne regresije, poznati primjeri, namjerne mutacije i ponavljanja. Nije slijepi vanjski benchmark. Ispravljene početne greške i ponovljeni pokušaji vidljivi su u `release_evidence/attempts/`; konačna evidencija je `release_evidence/replay_final.json`.

Od 196 ruta: 113 izvršava izvorni istraživački postupak, 47 ponovno analizira arhivske podatke, 31 pokreće CORE regresiju i 5 je izričito skraćeni test. Nisu ponovljene sve povijesne dugotrajne simulacije, svi seedovi i sve konfiguracije. Detaljan opseg svakog postupka stoji u registru; 3 dodatne zbirke služe za očuvanje izvora.

```sh
python3 core/integration/tests.py
python3 replay_registry.py --jobs 4 --seconds 120 --out registry_runs
python3 core/tests.py
python3 core/operator_tests.py
python3 core/symbolic_tests.py
python3 core/physics/genesis_bundle/DRNAS_GENESIS_0_13/benchmark_adaptive_031.py
python3 core/physics/genesis_bundle/DRNAS_GENESIS_0_13/benchmark_memory_firewall.py
```

`release_evidence/` čuva rezultate ovog izdanja; povijesni izvještaji zadržani u izvornim direktorijima opisuju ranije verzije. `RELEASE_MANIFEST.json` je aktualni manifest, a `package_manifest_PRETHODNO.json` i `core/provenance.json` ostaju evidencija ranijih baza. Datoteka `core/integration/source_provenance.json` navodi baze i zakrpu. Metapodaci i logovi mogu sadržavati izvornu radnu putanju; runtime ne ovisi o njoj.

## Granica integracije

Svi pronađeni YM izvori i postupci dostupni su iz jednog izvršivog ulaza, zajedno s aktualnim GENESIS-om i CORE-om. NHC nema univerzalni provjerivač za proizvoljan simulacijski rezultat, a NEMESIS nema univerzalno pobijanje svih teorija. Time se ne tvrdi da su riješeni Yang–Millsov maseni procjep, gravitacija ili druga otvorena fizikalna pitanja. Za novo spajanje tvrdnji potrebni su eksplicitan matematički prijenos i provjerivač poput priloženog YM130 mosta.
