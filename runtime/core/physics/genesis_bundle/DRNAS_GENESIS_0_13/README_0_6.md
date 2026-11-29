# DRNAS GENESIS 0.6.0 — kvantni operatori, geometrija i varijacijski račun

Izvršni lokalni razvojni prototip; prethodne jezgre 0.3–0.5, katalozi i certifikati sačuvani su bez mijenjanja. Novi `advanced.py` predstavlja zajednički tipizirani graf 40 implementiranih operatorskih pravila (18 kvantnih, 13 geometrijskih, 4 varijacijska, 5 mostova). Nema CDCL-a. Nije objavljen na GitHubu niti povezan s C++ DRNAS CORE/ATLAS/YM.

## Pokretanje offline

Python 3 i SymPy 1.14.0 (`requirements.txt`). Instalacija ovisnosti može zahtijevati mrežu; izvođenje ne.

```sh
python -m pip install -r requirements.txt
python run_advanced.py --list
python run_all.py advanced examples_0_6/schwarzschild.json --seconds 30 --budget 2000 > rezultat.json
python run_all.py advanced examples_0_6/schwarzschild.json --audit rezultat.json
python run_all.py advanced examples_0_6/schrodinger.json
python run_all.py advanced examples_0_6/geodesic.json
python run_advanced.py examples_0_6/geodesic.json --exclude geodesic_from_connection
python benchmark_advanced.py
```

Jedinstveni CLI `run_all.py` bira backend (`linear`, `catalog`, `field`, `advanced`) prema izričitom argumentu korisnika; postavlja vanjski zidni limit vremena (zadani budžet + 2 s). To je zajedničko sučelje, NE jedinstvena pretraga između sve četiri jezgre. U naprednom grafu već postoje stvarni mostovi između kvantne/varijacijske i geometrijske/varijacijske domene. Ostale prethodne jezgre:

```sh
python run_all.py linear example.json --audit certificate_legacy.json
python run_all.py catalog example_catalog.json --audit certificate_catalog.json
python run_all.py field example_field.json --audit certificate_field.json
```

## Ulaz i značenje

`examples_0_6/` sadrži četiri ulazna JSON zadatka i njihove stvarno izvedene certifikate. Napredni format: `schema:1`, `goal` (naziv u katalogu), `symbols` (domene simbola), `inputs` (tipizirane matematičke vrijednosti), `conditions` (sortirane jedinstvene pretpostavke), opcionalni `exclude_rules`. Cilj je naziv veličine, ne očekivana formula. Nema eval ni slobodnog Python koda. Matrice do 8x8, metrički tenzor do 4x4. Realne, pozitivne, nenulte, kompleksne i formalno nezavisne varijable. Egzaktni racionalni izrazi, I, pi, ograničene potencije, sin/cos/exp/log/sqrt/conj. Izrazi se interpretiraju na dopuštenoj lokalnoj domeni; korisnik deklarira uvjete koji nisu dokazani iz ulaza, npr. regularnost karte i nazivnika. `fixed_endpoint_variation` kod mehanike i polja znači odgovarajuće fiksne rubne vrijednosti ili kompaktno podržane varijacije. `independent_complex_fields` znači formalno nezavisne varijacije psi i psi-bar. `no_explicit_operator_time_dependence` potreban za Heisenbergovu jednadžbu bez dodatnog eksplicitnog vremenskog člana.

Nema dimenzijske provjere u **novom** naprednom grafu: ulazi su u međusobno konzistentnim jedinicama, po potrebi prirodnim ili geometriziranim. Prijašnje skalarne i Cartesian field jezgre zadržavaju svoje dimenzijske provjere. U novom grafu metrika mora biti simetrična, realna i lokalno nedegenerirana; nema općeg dokazivanja Lorentzove signature ili globalne topologije. Kvantni modul koristi konačnodimenzionalne prostore i normirane čiste vektorske kvantne stavove; nije opći solver beskonačnodimenzionalne spektralne teorije. `robertson_gap` i `schrodinger_gap` su izračunate razlike, ne automatski opći dokaz nejednakosti. Varijacijski modul podržava prvi red Lagrangeove funkcije/gustoće, drugi red formalnih jetova i deklarirane neovisne varijable; ne rješava automatski izvedenu ODE/PDE ili rubne uvjete.

## Kako pretražuje

Katalog `advanced_catalog.json` generiran je iz registriranih pravila. Svako pravilo ima ulazne uloge, izlaznu ulogu, trošak (ručno zadan heuristički ponder, ne sekunde), domenu i uvjete. Upravljač unatrag sužava graf na pravila relevantna cilju i naprijed pretražuje dostupne skupove tipiziranih vrijednosti prema zbroju troškova. Može koristiti već izvedene međurezultate; neuspjeli pokušaji evidentiraju se i može se izabrati drugi put. Ograničen je brojem pokušaja i monotonom vremenskom granicom; pojedina SymPy operacija ili audit može premašiti interni rok, stoga se za izolirani rad koristi vanjski limit. Nema trajnog učenja troškova ili samostalnog izuma novih primitiva u ovoj verziji. Broj od 40 odnosi se na registrirana operatorska pravila, a ne 40 novih zakona.

`DERIVED` + `VERIFIED` znači izvedeni matematički rezultat pod pretpostavkama. Certifikat sadrži hash zadatka i metapodataka kataloga te sažeti slijed primijenjenih pravila i međurezultata; odvojeni način audit ponovno izračuna sve korake bez pokretanja pretrage. Audit koristi istu implementaciju pravila i SymPy, nije neovisni formalni dokazivač. Hash kataloga sam po sebi ne vezuje kod primitiva; release hashovi izvornog koda i zamrznutog testa su u `release_hashes_0_6.json` i rezultatima. `UNKNOWN` nije dokaz nemogućnosti, a `INVALID_OR_UNSUPPORTED` znači odbijen ili nepodržan ulaz. Nema empirijskog dokazivanja fizikalnih teorija.

## Stvarno izvršeni testovi

- Prvi pilot se zaustavio na Schwarzschildu: SymPy nije mogao iz deklaracije r,M>0 zaključiti realnost 1/(1-2M/r). Arhiva `pilot_0_6/` sadrži tadašnji kod i log. Uz izričitu pretpostavku lokalne domene, realnost se sada može potvrditi simbolički jednakošću s kompleksnim konjugatom. Potrebna je regularna karta r>0, r != 2M, sin(theta) != 0. Ne dokazuje se regularnost horizonta ili globalna geometrija.
- Prva završena provjera: 30/30 razvojnih, 24/24 generiranih pokretanja (samo 21 različit ulaz zbog uzorkovanja s ponavljanjem), 5/5 alternativnih putova, 21/21 negativnih kontrola; arhiva `validation_first_0_6/`.
- Završna provjera nakon dodavanja Kretschmannova invarianta i uzorkovanja bez ponavljanja: 32/32 razvojnih, 24/24 različitih novih generiranih instanci (8 skaliranih Pauli komutatora, 8 dvodimenzionalnih metrika oblika dr²+f(r)² dθ², 8 polinomskih Lagrangiana), 5/5 alternativnih ruta, 21/21 kontrola. Fiksno sjeme 2026112707 i SHA256 zamrznutih izvora prije generiranja panela. Ukupno 61 pozitivno matematičko izvođenje, 21 kontrola; alternativni putovi ponavljaju pet razvojnih ciljeva, nisu dodatni nezavisni problemi. Generirani ulazi različiti su od razvojnih, no iz poznatih strukturnih obitelji. Ovo nije neovisni slijepi benchmark, dokaz novih zakona ili dokaz općenitog rješavanja. `results_0_6.json` sadrži sve ulaze, analitičke orakule i certifikate, `run_0_6.log` zapis izvršavanja. Orakuli nisu ulaz u pretragu.
- Izvedeni poznati primjeri: Pauli komutator [sigma_x,sigma_y]=2i sigma_z; Klein–Gordon u 1+1; Schrödinger u 1+1 iz zadane kompleksne akcije; vakuumski Ricci=0 za Schwarzschildovu metriku i Kretschmann=48 M²/r⁶ (G=c=1, M je geometrizirani maseni parametar); sfera R=2/R0², hiperbolička ravnina R=-2, FLRW a(t)=t (prostorno ravna) R=6/t² i Einsteinov tenzor; polarne geodezije iz Christoffelovih simbola i iz akcije; gradijent i Hessian očekivane energije normiranog dvodimenzionalnog kvantnog stanja.
- Alternativne rute nakon isključenja izravnog pravila: očekivanje preko matrice gustoće, polarne geodezije iz varijacije akcije, skalarna zakrivljenost sfere, hiperboličke ravnine i FLRW preko punog Riemannova tenzora i Riccijeve kontrakcije. Svih 5 jednako analitičkom orakulu. To je izbor između unaprijed implementiranih matematičkih pravila, ne autonomni izum novih zakona.
- Negativne kontrole: neispravan normirani stav, nehermitsko očekivanje, nekompatibilne dimenzije matrica, negativan hbar, nedostajući uvjeti, singularna/asimetrična metrika, nedopuštena domena čak i ako se nazivnik algebarski poništava, nepodržana sintaksa, krivotvoreni izlaz, korak ili hash. Prošli svi testovi. To nije potpuni sigurnosni audit. Za vanjske nepouzdane ulaze potrebni su OS izolacija i memorijski limiti.
- Zajednički CLI ponovno je potvrdio 2 nova certifikata i 3 prethodna certifikata (field, catalog, linear), `dispatcher_0_6.log`. Nije ponovljen cjelokupni stari benchmark.

## Sljedeća razvojna prekretnica

Zajednički tipizirani dokazni jezik koji obuhvaća i starije jezgre, provjerljive novokomponirane strategije iz više domena, dimenzijska analiza kovarijantnih veličina, generiranje kandidatskih akcija uz simetrije i konzervacijske zakone, te sustavno traženje kontraprimjera i neovisna provjera. To su planovi, ne završene sposobnosti.
