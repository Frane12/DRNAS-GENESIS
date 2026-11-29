# DRNAS GENESIS 0.4.0 — tipizirani fizikalni katalog i simbolički operatori

Lokalni izvršni Python prototip, nastavak 0.3.0. Postojeća linearna/paritetna jezgra sačuvana je neizmijenjena, uključujući njene prethodne rezultate i primjer. Nova kataloška jezgra je odvojeni izvršni ulaz u istom paketu; nije integrirana s native CORE/ATLAS/YM ni objavljena na GitHubu. Nema CDCL-a.

## Pokretanje

```sh
python -m pip install -r requirements.txt
python run_catalog.py --list
python run_catalog.py example_catalog.json --seconds 60 --budget 10000 > certificate_catalog.json
python run_catalog.py example_catalog.json --audit certificate_catalog.json
python run_catalog.py example_dimension.json
python benchmark_catalog.py
python transfer_catalog.py
# prethodni linearni i GF(2) ulaz ostaje dostupan:
python run_genesis.py example.json --seconds 5 --budget 10000 > certificate_legacy.json
python audit.py example.json certificate_legacy.json
```

Za nepouzdane ili zahtjevne ulaze pokretati u izoliranom procesu s vanjskim ograničenjem vremena i memorije (npr. Linux `timeout 70s ...`). Pretraga ima unutarnji monotoni rok, ograničenje broja operacija i veličine izraza/baze; pojedina SymPy operacija ili naknadni audit mogu prijeći unutarnji rok. Izravne operatorske zadaće nemaju unutarnji vremenski budžet. Ne koristiti kao javni neizolirani servis. `--seconds` ne jamči točan zidni rok.

## Katalog

`catalog.json`: 108 veličina, 58 relacija, deset domena, 7 SI dimenzija (kg,m,s,A,K,mol,cd). Dimenzije su egzaktni cijeli ili racionalni eksponenti u računu. Katalog je ručno sastavljen od standardnih relacija i definicija, nije iscrpna baza fizike ni automatski prikupljen korpus. Nisu unesene numeričke vrijednosti konstanti. Za proširenje dodaj simbole (`dimension`, `positive`, `description`) i zakone (`id`, `domain`, `lhs`, `rhs`, `conditions`) u kopiju kataloga, pa koristi `--catalog putanja.json`. Program provjerava sintaksu, dimenzije, domene i poznate oznake uvjeta, ne provjerava eksperimentalnu istinitost novih aksioma. Veličine istog imena u odabranim zakonima moraju opisivati isti sustav i isto stanje. Korisnik odgovara za međusobnu kompatibilnost uvjeta i konzistentnost izvora. Pozitivnost je deklarirana pretpostavka, ne izvedena iz mjerenja. Neki skalari predstavljaju iznos, a drugi predznačenu 1D komponentu; definicije i uvjeti važni su za pravilnu uporabu.

Primjer zadatka: `{"target":"P","known":["resistance","current"],"domains":["circuits"],"assumptions":["ohmic_resistor","instantaneous_dc_power"]}`. `known` označava dopuštene simbole u konačnom izrazu, ne nužno poznate brojeve. `exclude_laws` omogućuje namjerno izostavljanje zakona. Ciljni izraz nije ulaz. Uvjeti se daju eksplicitno: automat ne smije pretpostaviti da se odabrani zakon može primijeniti ako uvjet nedostaje. Zakoni su izvori, ne dokazi vlastite fizikalne valjanosti.

## Novi operatori

20 eksplicitnih vrsta zadaće: `diff`, `integrate`, `limit`, `series`, `expand`, `factor`, `substitute`, `gradient`, `laplacian`, `divergence`, `curl`, `jacobian`, `hessian`, `dot`, `cross`, `matmul`, `det`, `trace`, `dimensionless_basis`, `dimension_match`. To je 20 jedinstvenih operatora; u testu je 21 pozitivna instanca jer se `dimension_match` testira dvaput. Integrali su ograničeni na određene polinomske integrale, vektori i matrice najviše 4 komponente/redaka, a skalarni izrazi na deklarirani podskup sintakse. Taylorov polinom nije egzaktna globalna jednakost. Matrični račun koristi homogene dimenzije elemenata (uz nule kao posebne elemente). `dimensionless_basis` računa egzaktni nulprostor matrice dimenzija; `dimension_match` daje partikularnu kombinaciju potencija i bazu bezdimenzijskih sloboda. To su formalni kandidati, ne dokaz da postoji takav fizikalni zakon ili određena učinkovitost. Domene potencija i funkcionalna ovisnost moraju se fizički utvrditi.

U autonomnoj kataloškoj pretrazi zasad se kombiniraju samo algebarske operacije: čuvana linearna izolacija, pozitivni kvadratni korijen, supstitucija, eliminacija i rezultanta do četvrtog reda u pivotu, te kanonizacija uklanjanjem samo faktora za koje je u deklariranoj domeni dokazano da nisu nula. Kalkulus i vektorski/matrični operatori dostupni su kao zasebne strukturirane zadaće; još nisu automatski sastavljani u strategije zajedno s katalogom. Parser koristi ograničeni AST, bez `eval` ili izravnog parsiranja neprovjerenih SymPy stringova.

## Provjera i rezultati

`DERIVED` + `audit=VERIFIED` znači uvjetnu algebarsku posljedicu odabranih aksioma. Audit ponavlja korake iz certifikata, provjerava izvorne relacije, dopuštene operacije, domene, dimenzije i konačni izraz. Dijeli SymPy i primitivne operacije s pretragom: nije neovisni formalni dokazivač ni neovisna numerička simulacija. CLI certifikat veže SHA256 kataloga i zadaće. Rezultanta daje nužnu posljedicu; ne dokazuje egzistenciju ili jednoznačnost svih globalnih modela. Ne rješava konzistentnost cijelog skupa zakona. `UNKNOWN` nije dokaz da tražena relacija ne postoji. Izvedba poznatog zakona ili definicije nije otkriće novog zakona. Operator `COMPUTED` znači tipiziran simbolički račun (ne isti certifikat kao `DERIVED`).

Prvi pilot: 17/18 derivacija, 17/17 eksplicitnih operatorskih testova, 16/16 negativnih kontrola. Pao je Rg=N_A*kb jer je prioritet ciljne varijable zanemario pomoćni zakon; pilot je sačuvan s vlastitim izvornim kodom i rezultatima u `pilot/`. Korekcija: najprije inicijalne relacije, zatim broj pomoćnih simbola i dubina, te normalizacija nenultih faktora. Nakon korekcije: 18/18 derivacija, 21/21 operatorskih testova, 16/16 negativnih kontrola. Dodatne zasebne 6/6 derivacije bez nove izmjene algoritma. Stari CLI primjer ponovno auditiran VERIFIED. `results_0_4.json`, `transfer_results_0_4.json` i logovi sadrže stvarne rezultate, ulaze i hashove izvora; testovi su mali, ručno osmišljeni razvojni primjeri, ne neovisni blind holdout. Ne tvrdimo univerzalnost ni ubrzanje u odnosu na druge sustave.

Posebna ilustracija: zadatak dimenzijskog oblika snage iz c i G daje c^5/G. To je poznata Planckova skala snage, nije predviđanje stvarnog gravitacijskog zračenja ni novost. Dimenzije ne određuju bezdimenzijski faktor niti stvarni mehanizam emisije.

Sljedeće: zajednički tipizirani graf za funkcije i polja, PDE/ODE i tenzore, automatska kompozicija kalkulusa, neovisni formalni checker, memorija strategija preko kataloga, adapteri prema stvarnom native CORE/ATLAS/YM te sučelje za prirodni jezik. Trenutačno nema samostalnog pretraživanja literature ni prirodnog jezičnog ulaza.
