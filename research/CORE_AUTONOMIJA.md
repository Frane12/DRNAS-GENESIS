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

## Nastavak NS zadatka (0.41.19)

Za egzaktan račun s bilancama koristi `kind: ns_lemma`. Ulaz ima niz `premises` i jednu `conclusion`. Svaki red ima racionalne koeficijente `a`, desnu stranu `b=0` i znak `=` ili `<=`. Zaključak mora imati znak `<=`. Jedinice i izvod premisa iz PDE-a provjeravaju se zasebno. Primjer se pokreće kroz redovni ulaz.

```sh
python3 drnas.py --file runtime/developer_kit/examples/ns_lemma_transfer.json --out runs --seconds 60
```

U primjeru su a i b energije u paketu i njegovu komplementu na četiri uzastopna ruba triju vremenskih blokova. q je cjeloviti potpisani dotok u paket, uključujući članove gibanja particije, a h i d su disipacije. Zbrajanjem bilanci komplementa dobiva se q₁+q₂+q₃ = b₀−b₃−d₁−d₂−d₃ ≤ b₀. Zaključak se odnosi na neto dotok. Za kontrolu postavi drugi zaključak q₁+q₃ ≤ a₀+b₀ i zadrži iste premise. Provjerivač može vratiti egzaktan skalarni svjedok koji krši taj zaključak.

Core započinje s negacijom cilja. Homogenost omogućuje da strogo kršenje normira na barem jedan. Svaki provjereni svjedok ispituje na izvornim premisama, dodaje narušenu premisu i odmah ponavlja pokušaj. Ako je svjedok dopušten svim premisama ili ako dobije dokaz kontradikcije, NHC provjerava završni certifikat na cijelom izvornom sustavu. Ishodi su `IMPLICATION_PROVED`, `IMPLICATION_REFUTED` ili otvorena potraga. Ni jedan ishod sam po sebi ne utvrđuje regularnost na R³.

Za egzaktno zadano periodičko polje koristi `kind: autonomous`, u `problem` stavi postojeći `navier_stokes` ulaz i dodaj `continue_search: true`. `target_claim` može imenovati traženu potvrdu. Tražilica uvažava izričito ograničenje metode i reda. Bez tog ograničenja isprobava osnovnu rutu i svih 16 registriranih metoda višeg reda. Dovršene neuspješne postupke preskače pri nastavku, a nedovršene raspoređuje nakon manje isprobanih. Ako iscrpi sve podržane metode, slučaj ostaje otvoren za novu metodu.

Oba načina nastavljaju isti formalni zadatak s istim izlaznim direktorijem. Jedan radnik obrađuje zadatak, a stanje se atomski sprema nakon svakog koraka. Poslije prekida ponavlja se samo nedovršena provjera. Za prijenos potrage na drugi stroj prenesi odgovarajući poddirektorij iz `ns_lemmas/` ili `ns_periodic_search/` pod novi izlazni korijen. Certifikat se ponovno provjerava prije objave ishoda. Za širu NS lemu istraživački ciklus mora sačuvati cilj, fizičke pretpostavke i otvorenu analitičku obvezu i kad je pojedinačna pomoćna implikacija riješena ili opovrgnuta.

## Satni nastavak iste dokazne obveze (0.41.20)

`research_campaign` može primiti zajedničke homogene `premises` i uređeni popis
`obligations`. Svaki čvor ima jedinstveni `id`, mapu `after` s očekivanim
ishodima prethodnih formalnih čvorova i jedno od polja `conclusion` ili
`question`. Zaključak pokreće provjeru `ns_lemma`. Pitanje ostaje otvorena
analitička obveza. Sve formalne provjere koriste izvorne zajedničke premise.
Ishod roditelja određuje sljedeću granu. Provjereni svjedok ostaje u dosjeu.

Primjer prolazi kroz redovni ulaz:
`python drnas.py --file runtime/developer_kit/examples/ns_transfer_obligations.json --out state --seconds 240`.
Pri ponovnom pozivu s istim izlaznim direktorijem Core ponovno provjeri spremljene
certifikate i nastavlja nedovršene izračune. Svaki uspješan zakazani ciklus
postojećeg NS-SAT orkestratora na mainu pokreće ovaj nastavak. Prvo pokretanje
nakon integracije i ručni poziv na mainu koriste isti postupak. Potvrde stanja
čuvaju se u Actions artefaktu 30 dana. Ako više nema sačuvanog artefakta, Core
ponovno izvodi zadani graf. Ishod i otvoreno pitanje prikazani su u sažetku posla.

Kad običnom autonomnom zadatku zadaš `target_claim`, pomoćne certifikate možeš
naći u `autonomy.auxiliary_results`. Traženi cilj ostaje otvoren do vlastite potvrde.


## Teorija polja fluida — mreža energetskih paketa (eksperimentalno)

`python drnas.py --field-network --field-blocks 2 --out state --seconds 240`
generira formalnu kampanju za dvije regije i njihovu pozadinu. Dopuštena su dva
ili tri vremenska bloka. Nastavak s istim izlaznim direktorijem ponovno
provjerava sačuvane certifikate. Postojeći satni workflow nastavlja dvoblokovni
model uz staru kampanju. Ne mijenja se registrirani NHC auditor.

Model razlikuje energiju regije, nenegativni vanjski dotok, nenegativnu
disipaciju i antisimetrični, potpisani prijenos. Egzaktne kontrole obuhvaćaju
ukupnu bilancu u oba smjera, regionalnu energiju, neto prijenos preko reza,
te dva namjerna kandidata za opovrgavanje: ogradu pojedinačnog toka i tvrdnju
da lokalna energija ne raste bez vlastitog vanjskog izvora. Ciklička razmjena
može narušiti prvu tvrdnju, a dotok iz susjedne regije drugu.

`python migration/check_field_network.py -v` neovisno provjerava linearne
kombinacije bilanci i eksplicitne cjelobrojne protuprimjere. Oni su
protuprimjeri modela bilance, ne fizičke NS putanje. Otvorene analitičke
obveze su zatvaranje tokova iz PDE-a, geometrijski uvjet pobude i uniformna
ograda pri profinjenju. Analogije s drugim teorijama nisu premise.
