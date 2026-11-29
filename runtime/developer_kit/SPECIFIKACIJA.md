# DRNAS: razgovorna aplikacija za GENESIS
Tehnička predaja programeru | Frane Drnas | 28. studenoga 2026.
Baza: DRNAS INTEGRATED 0.41.0 | Razgovorni adapter: 1.0

## 01 / Što treba napraviti
Cilj je aplikacija kojoj Frane piše kao u razgovoru s ChatGPT-jem: „provjeri ovo”, „izvedi formulu”, „zašto nije prošlo”, „amo dalje”. Aplikacija treba razumjeti kontekst, pripremiti točan zadatak za postojeći automat, pratiti izvršenje i vratiti objašnjenje, formule, grafove i datoteke kad ih konkretni zadatak proizvodi.

Postojeći automat prima strukturirane podatke. Za razgovor je potreban dodatni jezični model. U dosadašnjem radu ChatGPT obavlja jezičnu interpretaciju, formulaciju problema, pripremu poziva i objašnjavanje rezultata. Programer treba taj postupak pretvoriti u kontrolirani aplikacijski ciklus.

Ovaj paket daje integrirane zakrpe do GENESIS-a 0.41.0 i izvršivi lokalni bridge. Bridge prihvaća JSON i poziva stvarni zajednički ulaz. Jezični model, razgovorno sučelje i poslužiteljski API nisu implementirani u paketu. Primjeri poruka u JSON-u služe dokumentiranju namjere: bridge ih sam ne razumije.

Poželjno iskustvo: aplikacija automatski izvršava jasan, podržan zahtjev unutar dopuštenog budžeta. Kad nedostaje podatak, postavlja kratko pitanje. Kad metoda nije podržana, to jasno kaže. Nije potrebno tražiti potvrdu za svaki obični izračun.

Važna granica: slično razgovorno iskustvo ne znači jednaku širinu znanja ili sposobnosti kao ChatGPT. Kvaliteta ovisi o odabranom jezičnom modelu, dokumentaciji alata, kontekstu i evaluaciji na stvarnim upitima.

[ARCHITECTURE]

## 02 / Koje datoteke rođo treba dobiti
Potreban je izvorni objedinjeni paket, novi kumulativni update i ovaj dokument. Dva osnovna ZIP-a raspakirati u istu mapu; oni zajedno čine bazu. Update sam nije cijeli sustav.

| Datoteka | Namjena |
|---|---|
| DRNAS_INTEGRATED_0.32.0_DIO_1.zip | Prvi dio osnovnog paketa |
| DRNAS_INTEGRATED_0.32.0_DIO_2.zip | Drugi dio iste baze |
| DRNAS_INTEGRATED_0.41.0_UPDATE.zip | Kumulativna nadogradnja, bridge i primjeri |
| DRNAS_Za_programera_0.41.0.pdf | Ova specifikacija razgovorne aplikacije |

Update prihvaća točnu bazu 0.32.0 ili ranije integriranu 0.35.0. Putanja mape može zadržati staro ime; autoritativna je datoteka INTEGRATION_VERSION. Ne treba redom instalirati pojedinačne upstream zakrpe 0.36, 0.37 i dalje.

Iz mape raspakiranog updatea, uz prilagodbu putanje:
```sh
python3 apply_update.py ../DRNAS_INTEGRATED_0.32.0 --check-only
python3 apply_update.py ../DRNAS_INTEGRATED_0.32.0
```
Nakon instalacije, iz korijena sustava:
```sh
python3 verify_installation.py
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 developer_kit/bridge.py --capabilities
python3 developer_kit/test_bridge.py
```
Instalacija prvo provjerava manifest baze i payload. Izmijenjena ili nepotpuna baza se odbija; ne zaobilaziti provjeru prepisivanjem verzije. Koristiti čistu kopiju i sačuvati vlastite izmjene odvojeno. Update čuva kopije zamijenjenih datoteka. Uredno ponavljanje vraća ALREADY_APPLIED.

Referentno izvršavanje u ovoj predaji: Linux x86_64, Python 3.12.14. U paketu su Linux izvršne datoteke CORE-a. Android APK, Windows native build i mobilno izvođenje nisu ovime verificirani.

## 03 / Što je integrirano, a što još treba izraditi
Nova integracija zadržava CORE, njegov NEMESIS adapter, YM arhive i zajedničku dokaznu memoriju. Uvezene su promjene iz pune verzije GENESIS 0.41.0 u odnosu na 0.35.0. Integracijske grane CORE-a ponovno su spojene u nove registre i NHC provjerivač.

| Nova grana | Ugrađena namjena |
|---|---|
| 0.36 product_gauge | Ograničeni polinomski sektori i zadani Higgsov potencijal |
| 0.37 anomaly | Zadani naboji, linearni uvjeti i preostali kubni uvjet |
| 0.38 spectrum | Konačna pretraga/dodjela spektara u zadanoj mreži |
| 0.39 mass | Masene matrice i rang u specificiranom modelu |
| 0.40 rg | Jednopetljni koeficijenti i zadani formalni tok |
| 0.41 rg2 | Dvopetljni koeficijenti i granice u zadanoj kutiji |

Ukupno je 40 GENESIS ruta, od kojih 22 imaju registriranu NHC provjeru, uključujući core_native. Ostalih 18 može se izričito koristiti kao istraživanje. Postojeći YM registar ima 199 stavki: 196 izvršnih planova i tri zbirke izvora. Obuhvaćene su oznake YM1 do YM139, uz očuvane različite grane istog broja.

| Sloj | Stanje ove predaje |
|---|---|
| CORE + GENESIS + YM zajednički ulaz | Implementirano i regresijski provjereno |
| NHC + NEMESIS + dokazna memorija | Implementirano; domene imaju različit opseg |
| developer_kit/bridge.py | Implementiran lokalni JSON adapter |
| Razumijevanje hrvatskog prirodnog jezika | Programer povezuje jezični model |
| Chat, HTTP API, red poslova i računi | Projektirano u dokumentu, nije implementirano |
| Prikaz formula, grafova i mobilni pristup | Programer izrađuje prikaz i isporuku |

Broj ruta nije broj autonomnih znanstvenih otkrića. Neki YM planovi ponavljaju arhivsku analizu ili smanjeni pokus. Status treba prikazati prema konkretnoj ruti i njezinu rezultatu.

## 04 / Razgovorni ciklus: ista logika kao u našem radu
1. Korisnik pošalje poruku i eventualni privitak. Aplikacija učita relevantni kontekst razgovora: zadnji zadatak, njegove pretpostavke, rezultate i promjene parametara.
2. Jezični model utvrdi namjeru. Za obična objašnjenja može odgovoriti bez izvršavanja. Za izračun odabire dopušteni alat i učita dokumentaciju njegove domene.
3. Model predloži JSON prema proposal.schema.json. Aplikacija ga validira. Ako nedostaju podaci, vraća se kratko pitanje; ne izmišljaju se početni uvjeti.
4. Aplikacija pokrene bridge s vlastitim putanjama, budžetom i odabranom dokaznom memorijom. Parametre procesa ne uzima iz slobodnog teksta modela.
5. Automat izvrši zadatak. Dostupne NEMESIS i NHC provjere te ponovna provjera memorije određuju rezultat unutar svoje domene.
6. Poslužitelj sačuva izvorni rezultat. Jezični model dobije samo relevantne tvrdnje, opseg, pretpostavke i artefakte te napiše objašnjenje.
7. Sučelje prikazuje odgovor i nezavisnu statusnu karticu iz backenda. Korisnik može nastaviti istim razgovorom.

Za početnu implementaciju dovoljna su dva poziva istom jezičnom modelu: prvo formulacija zadatka, zatim objašnjenje izlaza. Nije obavezno imati više AI agenata. Alatima upravlja aplikacija, a model predlaže dopuštene pozive.

Priloženi PLANNER_PROMPT_HR.md i RESPONDER_PROMPT_HR.md su početne upute. Provider adapter treba imati dvije funkcije: propose(messages, capabilities, domain_docs) i explain(message, verified_result). Transport prema modelu može biti lokalni ili udaljeni. Model i ključevi nisu uključeni.

Ne treba u svaki prompt slati cijelu povijest ili sve arhive. Učitati popis sposobnosti, relevantan dio razgovora i dokumentaciju odabrane domene. Primjer zadatka pomaže pri oblikovanju JSON-a, ali ne smije se zamijeniti za korisnikove podatke.

## 05 / Stvarni ugovor: ulaz u bridge
Bridge 1.0 prihvaća jednu od dvije akcije: execute ili clarify. Sva polja u primjeru execute su obavezna. Dodatna polja na vanjskoj razini se odbijaju.

```json
{
  "schema_version": "1.0",
  "action": "execute",
  "user_message": "Provjeri ovaj CNF.",
  "summary": "Provjera zadovoljivosti dostavljenog CNF-a.",
  "assumptions": ["Koristi se točno dostavljeni DIMACS."],
  "task": {
    "kind": "core",
    "source_text": "p cnf 2 2\n1 2 0\n-1 2 0\n"
  }
}
```
Za pojašnjenje:
```json
{
  "schema_version": "1.0",
  "action": "clarify",
  "user_message": "Izvedi relativnost iz osnova.",
  "questions": ["Koje početne postulate smijem koristiti?"]
}
```
clarify ne pokreće automat i vraća AWAITING_INPUT / NOT_RUN. Tekst assumptions služi objašnjenju. Svaku pretpostavku koja mijenja račun mora odražavati stvarni unutarnji task.

| kind | Obavezni sadržaj |
|---|---|
| core | source_text; opcionalno mode i memory_only |
| genesis | engine i task; opcionalno memory_only i adaptive |
| genesis_research | engine i task; izlaz nije automatski dokaz |
| ym | Točan module identifikator iz capabilities |
| ym130_bridge | Opcionalno max_shapes, cijeli broj 1 do 16 |

Bridge namjerno prihvaća jedan zadatak po pozivu. Višekoračni razgovorni plan vodi aplikacija. Već postojeći niži Controller ima i portfolio, ali taj ulaz nije izložen u bridgeu 1.0.

## 06 / Potpuni primjer: matrica i protuprimjer
Korisnik napiše: „Provjeri je li matrica [[1,2],[2,1]] pozitivno semidefinitna.” Jezični sloj treba odrediti da se radi o CORE operator zadatku, bez dodatnih fizikalnih pretpostavki.

```json
{
  "schema_version": "1.0",
  "action": "execute",
  "user_message": "Je li [[1,2],[2,1]] PSD?",
  "summary": "Provjera pozitivne semidefinitnosti.",
  "assumptions": ["Matrica je realna i simetrična."],
  "task": {
    "kind": "core",
    "source_text": "p op psd 2\n1 2\n2 1\n"
  }
}
```
Stvarni pokretljivi primjer:
```sh
python3 developer_kit/bridge.py \
  --request developer_kit/examples/negative_matrix.json \
  --out chat_runs --memory proof.sqlite --seconds 30
```
U ovoj predaji isti je zadatak stvarno izvršen. Izlaz bridgea ima job_state=COMPLETED, verdict=VERIFIED_COUNTEREXAMPLE, raw_status=PASS i claim=COUNTEREXAMPLE. PASS ovdje potvrđuje protuprimjer; ne potvrđuje semidefinitnost matrice.

Razumljiv odgovor treba reći: „Matrica nije pozitivno semidefinitna. Postoji vektor za koji je kvadratni oblik negativan.” Za ovu matricu stvarno vraćeni svjedok v=(1,-2), za koji je v^T A v=-3. Izvorni vektor i certifikat uvijek treba uzeti iz stvarnog rezultata, jer druga pretraga može vratiti drugi valjan svjedok.

Kartica uz odgovor prikazuje: što je provjereno, konkretni protuprimjer, scope, status provjerivača i poveznicu na certifikat. Korisnik zatim može napisati „a ako dijagonalu promijenim na 3?” Aplikacija treba razjasniti odnosi li se to na oba dijagonalna člana ako kontekst nije dovoljno jasan, napraviti novi task i ponovno ga provjeriti.

## 07 / Zahtjevniji primjer: izvođenje dilatacije vremena
Poruka „izvedi formule relativnosti iz osnovnih” ne sadrži potpun matematički problem. Razgovorni sloj treba odrediti vrstu relativnosti, dopuštene postulate, geometriju i traženu formulu. Ne smije se ponašati kao da automat iz neograničenog teksta već sam bira ispravne fizikalne temelje.

U ranijem testu na integraciji 0.35.0 izravna pretraga Lorentzova slučaja nije zaključila sve ciljeve unutar zadanih granica. Uz ljudski formuliran model svjetlosnog sata katalog je izveo vremensku relaciju. To je ograničen dokaz sposobnosti pretrage u zadanom modelu, a ne dokaz potpune istraživačke samostalnosti.

Za svjetlosni sat zadane su jednadžbe c^2 T^2 = 4 L^2 + v^2 T^2 i c tau = 2 L, uz pozitivna vremena i |v|<c. Ciljni oblik je T = tau / sqrt(1-v^2/c^2). Aplikacija treba posebno pokazati koje je polazne jednadžbe postavio korisnik ili jezični model, a koje transformacije je izveo automat.

Postojeći opći catalog nema registriran NHC provjerivač za svaku simboličku derivaciju. Ugrađeni genesis_research nije ulaz za proizvoljnu putanju dodatnog kataloga. Programer ne treba zaobići tu granicu prosljeđivanjem putanje iz LLM odgovora.

Ako se kasnije doda prilagođeni katalog, treba napraviti zasebnu tipiziranu shemu, ograničiti izraze i osigurati provjerivač koraka. Dok to ne postoji, rezultat prikazati kao istraživački ili objasniti standardni izvod izvan automata uz jasnu oznaku da nije pokrenuta certificirana derivacija.

Primjer dobrog odgovora: „Mogu postaviti model svjetlosnog sata i provjeriti podržane algebarske posljedice. Pretpostavljamo konstantan c i |v|<c. Potpuni simbolički izvod u ovoj ruti još nema univerzalni NHC certifikat.” Ne prikazivati animaciju napretka kao dokaz da je nepostojeća metoda stvarno izvedena.

## 08 / Novi GENESIS primjer: RG2 i parametri
Za nove module koristiti stvarne datoteke examples/genesis_*.json. Najsigurniji početak za programera je end-to-end poziv poznatog primjera, a zatim kontrolirana promjena parametara prema dokumentaciji domene.

```sh
python3 developer_kit/bridge.py \
  --request developer_kit/examples/genesis_rg2.json \
  --out chat_runs --memory proof.sqlite --seconds 30
```
Ovaj je poziv stvarno provjeren u predaji. Unutarnji task sadrži spectrum_task, copies, epsilon, pairs i require. Primjer ima tri identične kopije, epsilon="1/100" i require="analysis". Potpuni JSON je u paketu; ne unositi ručno samo dio objekta iz dokumenta.

| Polje | Kako ga posrednik treba tretirati |
|---|---|
| spectrum_task | Potpuna tipizirana specifikacija polja i naboja |
| copies | Broj identičnih kopija; ne zaključivati broj prirodnih generacija |
| epsilon | Racionalna granica zadane kutije; nije potvrda fizikalne točnosti |
| pairs | Indeksi dopuštenih Yukawinih parova u zadanom spektru |
| require | Cilj provjere iz podržanog skupa ove domene |

Racionalne brojeve sačuvati kao točne nizove poput "1/100" gdje ih domena očekuje. Ne pretvarati ih potiho u približne float vrijednosti. Prikaz može ponuditi decimalni oblik, ali izvorna vrijednost ostaje dostupna.

Nastavak „ponovi s četiri kopije” može promijeniti samo copies ako je posljednji aktivni problem jednoznačan. Sačuvati novu reviziju zadatka i njegov hash. Ne koristiti stari certifikat za promijenjeni task. Ako korisnik kaže „nađi koji spektar radi”, to nije samo promjena broja; treba odabrati i dokumentirati zaseban plan pretrage.

Kod većeg plana aplikacija može sekvencijalno povezati podržane rute spectrum, mass i rg/rg2, ali mora provjeriti pretpostavke prijenosa. Sam redoslijed naziva modula nije dokaz da je njihov izlaz kompatibilan.

## 09 / Izlaz: odvojiti završetak posla od istinitosti
Bridge vraća dvije različite stvari: job_state opisuje rad procesa, a verdict opisuje dokazni položaj rezultata. Sučelje mora prikazivati oba kada je to korisno.

| Polje/vrijednost | Značenje |
|---|---|
| AWAITING_INPUT | Nedostaje pojašnjenje; račun nije pokrenut |
| REJECTED | Ulaz ne prolazi strukturne kontrole bridgea |
| COMPLETED | Poziv je dovršen; ne znači automatski dokaz |
| FAILED / TIMED_OUT | Pogreška izvršenja ili istekao budžet |
| VERIFIED_CLAIMS | NHC prihvatio konkretne tvrdnje |
| VERIFIED_COUNTEREXAMPLE | Prihvaćen protuprimjer ili određena prepreka |
| RESEARCH_ONLY | Dostupan istraživački izlaz bez tog dokaznog statusa |
| UNKNOWN | Potvrđena tvrdnja nije dobivena |
| NOT_RUN | Zadatak nije izvršen |

Važna izlazna polja su claims, reply_hr, reason, nemesis, memory, request_sha256, evidence, elapsed_s i integration_version. Svaka verificirana tvrdnja sadrži claim, scope, verifier i certificate. Ne svoditi cijeli zapis na jedan zeleni znak.

reply_hr u bridgeu je kratka deterministička rečenica. Za prirodniji odgovor model dobiva taj rezultat i izričitu uputu da ne mijenja zaključak, domenu ni brojčane podatke. statusne oznake u sučelju dolaze iz backenda, ne iz generiranog Markdowna.

evidence sadrži imena, veličine i SHA-256 sažetke stvarnih izlaznih datoteka. lokalni CLI također vraća local_work_directory. Poslužitelj mora tu putanju zamijeniti autoriziranim job/artifact identifikatorom; putanja nije prikladna javna URL adresa.

Za YM130 bridge završni status može biti COMPLETED, a dokazne tvrdnje su unutar pojedinačnih prijenosa. Razgovorni bridge 1.0 to konzervativno prikazuje bez općeg dokaznog zaključka. Za bogatiji prikaz dodati namjenski adapter koji izlaže pojedinačne verificirane podrezultate.

## 10 / Razgovor, kontekst i nastavci
Aplikacijska baza treba čuvati conversation_id, message_id, redoslijed poruka, izvorne privitke, task revisions i veze na job_id. To je novi razgovorni sloj; postojeća dokazna SQLite memorija nije zamjena za njega.

Preporučeni kontekst za model: zadnje relevantne poruke, sažetak starijeg razgovora, aktivni zadatak, prihvaćene pretpostavke, zadnji rezultat i otvoreno pitanje. Sažetak je pomoć modelu, a izvorne poruke ostaju dostupne radi provjere.

| Korisnik napiše | Očekivano ponašanje aplikacije |
|---|---|
| „amo” | Nastavi jedini jasno ponuđeni korak |
| „promijeni na četiri” | Promijeni jednoznačni parametar; inače kratko pitaj |
| „zašto nije prošlo?” | Objasni stvarni reason i log, bez izmišljanja uzroka |
| „probaj drugim putem” | Novi ograničeni plan s dokumentiranom metodom |
| „pokaži dokaz” | Otvori izvorni certifikat i scope |
| „nastavi sutra” | Sačuvaj kontekst; bez tvrdnje o pozadinskom radu ako ga nema |

Svaka promjena matematike stvara novi task hash. Izvorni user_message i završni JSON čuvaju se zajedno. Programer treba omogućiti prikaz „Kako je aplikacija protumačila moj zahtjev” radi ispravka pogrešne formulacije.

Kad model vrati nevaljan JSON, dopušten je ograničen broj popravaka, primjerice najviše dva, uz točan opis greške validatora. Nakon toga prikazati razumljivu grešku ili tražiti pojašnjenje. Ne vrtjeti beskonačnu petlju modela i alata.

Aplikacija mora prepoznati novu temu i ne prenositi stare fizikalne pretpostavke automatski. Kontekstualni nastavak ne smije poništiti eksplicitne nove podatke. Jezični model ne treba mijenjati budžet ili omogućiti nove izvršne ovlasti na temelju teksta privitka.

## 11 / Predloženi HTTP API i red poslova
Ovo je projektni ugovor za aplikaciju koju programer tek izrađuje. Navedeni endpointi nisu dio implementiranog CLI adaptera. Backend može biti u željenom okviru, ali izvršavanje treba ostati iza istog kontroliranog bridgea.

| Predložena ruta | Funkcija |
|---|---|
| GET /v1/capabilities | Verzionirane sposobnosti i dostupni primjeri |
| POST /v1/conversations | Novi razgovor |
| POST /v1/conversations/{id}/messages | Poruka i vezani odobreni privitci |
| GET /v1/jobs/{id} | Stanje, protumačeni zadatak i rezultat |
| GET /v1/jobs/{id}/events | Napredak, npr. SSE ili polling |
| POST /v1/jobs/{id}/cancel | Zaustavljanje cijelog posla |
| GET /v1/artifacts/{id} | Autorizirano preuzimanje pojedinog izlaza |

Poruka može odmah vratiti pitanje ili job_id. HTTP zahtjev ne treba držati otvoren tijekom dugog izračuna. Red poslova vodi stanja QUEUED, PLANNING, RUNNING, EXPLAINING i završno stanje. Nije potrebno izmišljati postotak napretka: ako engine ne izlaže korake, dovoljno je „izvršavanje traje”.

Za početak koristiti jednog worker-a i jedan aktivni posao po korisniku. Uvesti ukupni budžet razgovornog plana: npr. do pet poziva alata i 120 sekundi izvršavanja, uz zasebne granice LLM poziva. To je početni proizvodni limit, a ne izmjeren kapacitet sustava. Dugi način rada korisnik izričito bira.

Za ponovljeno slanje HTTP poruke koristiti idempotency key i vezati ga uz hash sadržaja. Isti ključ s drugim sadržajem odbiti. Klik „ponovi izračun” može namjerno stvoriti novi posao.

Prekid mora zaustaviti worker i sve njegove procese. Postojeći Linux runtime prekida svoju procesnu grupu na globalnom timeoutu. Kod poslužiteljskog Cancel ne oslanjati se samo na ubijanje HTTP handlera ili vanjskog roditelja: njegovi podprocesi mogu imati svoje grupe. Koristiti izolirani worker/kontejner i provjeriti da nema preživjelih potomaka.

## 12 / Kako treba izgledati sučelje
Glavni ekran je razgovor s velikim poljem za poruku, privitkom, gumbom Pošalji i dostupnim Zaustavi dok posao traje. Zadaci i formule ne traže ručni unos JSON-a od Frane. Tehnički JSON ostaje dostupan u sklopivoj kartici za programera i napredni pregled.

Svaki odgovor koji koristi automat treba imati kratku karticu: status, što je provjereno, korištene pretpostavke, trajanje i gumb „Dokaz i detalji”. Korisnik mora moći razlikovati objašnjenje modela od pokrenutog računa.

| Vrsta sadržaja | Pravilo prikaza |
|---|---|
| Tekst | Čitljiv hrvatski, bez sirovih logova u glavnom odgovoru |
| Formula | LaTeX prikaz i mogućnost kopiranja izvornog oblika |
| Tablica | Jedinice u zaglavlju, izvorni egzaktni brojevi dostupni |
| Graf | Osi, jedinice, domena, parametri i oznaka numeričkog rezultata |
| Dokaz | Claim, scope, verifier i datoteka certifikata |
| Datoteka | Stvarni artefakt dovršenog posla, naziv i veličina |

Za formule je prikladan renderer poput KaTeX-a. Koristiti trust=false, ograničiti makro ekspanzije i veličine, a Markdown/HTML sanitizirati. Matematički renderer nije provjerivač istinitosti. Za offline način njegove resurse uključiti u aplikaciju, bez obaveznog CDN-a.

Bridge 1.0 ne generira automatski graf za svaki zadatak i ne daje standardizirani LaTeX za sve certifikate. Potrebni su domenski formatteri. Graf treba izgraditi iz stvarnog numeričkog artefakta ili eksplicitno izračunatih točaka, uz provenijenciju. Model ne smije nacrtati uvjerljivu krivulju i nazvati je izlazom automata.

Na mobitelu prvenstveno omogućiti razgovor, čitanje formula, preuzimanje i nastavak. Prikaz sirovih velikih tablica ili certifikata može biti u posebnom pregledu. Tamni način rada, tipkanje u tijeku i animacije su dodatni UX; prvo provjeriti ispravnost cijelog toka.

## 13 / Memorija i granice povjerenja
Postoje četiri različita sadržaja koja ne treba pomiješati: razgovorna povijest, radni plan, dokazna memorija i istraživački artefakti. Razgovor i plan pomažu pri izboru idućeg koraka. Samo prihvaćeni certifikati imaju dokazni status unutar svoje domene.

Memory Firewall veže zapis uz točan zadatak i ponovno ga provjerava pri čitanju. Jezični sažetak tipa „ovo smo jučer dokazali” nije dokazni zapis. Nemoj direktno upisivati status PASS u SQLite iz razgovornog backenda.

episodes.sqlite u postojećem Controller-u pamti trošak metoda radi redoslijeda. To nije univerzalna memorija znanja ni dokaz da je sustav naučio novu fizikalnu metodu. Pri preseljenju na drugi uređaj preseliti podatke i ponovno provjeriti kompatibilnost sheme i verzija.

NEMESIS provjerava podržane protuprimjere. Njegov izostanak svjedoka nije dokaz tvrdnje. NHC je skup domenskih provjerivača, a ne jamstvo da svaka rečenica u razgovoru nikada ne može biti netočna. Kontrole matematičkih koraka dijele određene parser-e i modelne pretpostavke; ne predstavljati ih kao neovisna izvođenja cijele fizike.

Sačuvati nepromijenjeni izvorni receipt, njegov task hash, verzije i certifikate. Izvod za korisnika neka bude zaseban dokument. Za promjenu certifikata potreban je novi audit; mijenjanje samo prikaza ne smije mijenjati izvorni dokaz.

Razgovorni model ne određuje physical_validation. Trenutačni bridge izlaže false. Matematička potvrda modela nije eksperimentalno mjerenje. Nove hipoteze i prijedloge pokusa dopušteno je prikazati, ali s pripadajućim statusom i pretpostavkama.

## 14 / Izvršavanje i pakiranje aplikacije
Prvi cilj neka bude web sučelje na telefonu povezano s Python backendom na računalu ili poslužitelju. Time se može provjeriti razgovor bez istodobnog portanja cijelog sustava na Android. Ovo je projektni odabir za prvu fazu; korisnik i programer mogu poslije odabrati potpuno lokalno pakiranje.

Za offline rad moraju lokalno biti dostupni automat, njegove Python ovisnosti, CORE binarne datoteke ili lokalni build, jezični model i resursi sučelja. „Lokalni automat + udaljeni jezični model” nije potpuno offline. Model treba odabrati prema stvarnom uređaju i provjeriti hrvatski, kontekst i pouzdanost strukturiranog izlaza. U ovoj predaji nijedan takav model nije benchmarkiran.

Backend poziva bridge argumentima u listi, bez shell=True i bez sastavljanja naredbe iz korisnikova teksta. Putanje do izvršnog koda i memorije dolaze iz konfiguracije. API ključeve čuva backend ili lokalno zaštićena konfiguracija; ne stavljati ih u frontend ili ZIP.

Postojeći Python proces i parser-i nisu sigurnosni sandbox. Za nepouzdane korisnike radnik treba izolaciju datotečnog sustava, CPU/RAM/disk kvote i isključenu mrežu kad nije potrebna. Dopustiti samo očekivane ulazne formate. Ne omogućiti LLM-u proizvoljne pip instalacije, shell ili izmjenu izvornog koda.

Privitke označiti kao podatke, ograničiti veličinu, dubinu arhiva i broj članova te odbiti izlazak iz dopuštene mape pri raspakiravanju. Odvojiti korisnike, poslove i memorijske baze. Autorizirati svako čitanje artefakta po vlasništvu posla.

Za Windows treba provjeriti build i zamijeniti os.killpg/start_new_session semantiku odgovarajućim upravljanjem procesima ili koristiti Linux radni okoliš. Za izvorni Android paket treba zasebna provjera dostupnosti interpreter-a, numeričkih biblioteka i mehanizma pokretanja procesa. Postojeće testove ne prikazivati kao potvrdu mobilnog porta.

## 15 / Provjere i uvjeti prihvata
U ovoj integraciji ponovno su izvedeni donji razvojni skupovi. Brojevi su testne kontrole, mutacije i ponavljanja, ne broj međusobno neovisnih fizikalnih eksperimenata.

| Svježi skup | Prošlo / ukupno |
|---|---|
| product: izravno + integracija | 616/616 + 11/11 |
| anomaly: izravno + integracija | 1204/1204 + 12/12 |
| spectrum: izravno + integracija | 1392/1392 + 12/12 |
| mass: izravno + integracija | 2567/2567 + 12/12 |
| rg: izravno + integracija | 8804/8804 + 12/12 |
| rg2: izravno + integracija | 6753/6753 + 12/12 |
| Stara integracija | 75/75 |
| Kontrole integracije 0.35 / 0.41 | 48/48 + 48/48 |
| NHC Deep / Memory Firewall | 436/436 + 316/316 |
| Razgovorni JSON bridge | 53/53 |
| Stvarna memorija 0.35 → 0.41 | 2/2 |


Raniji skup svih 196 YM planova nije ponovno izvršen u ovoj nadogradnji; njihov registar, arhivski izvori i CORE jezgra zadržani su. Raniji rezultat 196/196 pripada integraciji 0.32.0. Sačuvani izvještaji iz upstream paketa nisu automatski novi testovi ove predaje.

Prije nego što aplikacija bude spremna za Franu, programer treba zasebno testirati razgovorni sloj:
- Parafraze i kolokvijalni hrvatski: najmanje 30 novih upita s unaprijed definiranim očekivanim zadatkom ili pitanjem.
- Nastavci: „amo”, „ponovi s četiri”, promjena teme i dvije istodobne moguće reference.
- Pogreške: nevaljani JSON, nepotpune pretpostavke, nepostojeći alat, timeout i nedostupan model.
- Dokazni prikaz: UNKNOWN nikad nije prikazan kao dokaz; verificirani protuprimjer nikad kao potvrda početne tvrdnje.
- Cijeli posao: Cancel gasi sve procese; ponovno slanje ne duplira posao; tuđi artefakti nisu dostupni.
- Numerika i formule: izvorni podaci, jedinice, scope i certifikati ostaju nepromijenjeni nakon objašnjavanja.

## 16 / Redoslijed rada za programera
Faza 1: raspakirati i ažurirati sustav, provjeriti manifest, pokrenuti CORE, matricu i RG2 primjere. U ovoj fazi napraviti jednostavan prikaz stvarnog bridge rezultata. Izlazni kriterij: isti JSON i status kao iz CLI-ja.

Faza 2: povezati jedan jezični model s propose i explain funkcijama. Za početak izložiti nekoliko dobro dokumentiranih zadataka. Uvesti validaciju, pojašnjenje, razgovorni kontekst i ograničeni popravak nevaljanog JSON-a. Izlazni kriterij: novi hrvatski upiti daju ispravan task ili opravdano pitanje.

Faza 3: dodati red poslova, prekid, statusne kartice, artefakte, formule i domenske grafikone. Za svaki novi engine pripremiti specifikaciju unutarnjeg taska iz stvarnog parsera, pozitivne i negativne primjere te test formattera. Tek zatim proširivati ponudu u modelovom katalogu alata.

Faza 4: provjeriti izolaciju i višekorisnički pristup ili zapakirati provjereni lokalni način rada. Mobilnu ili potpuno offline izvedbu prihvatiti tek nakon testiranja na ciljnom uređaju. Glatki razgovor i matematička pouzdanost provjeravaju se zasebno.

| Mjesto u paketu | Što programer tamo nalazi |
|---|---|
| core/integrated.py | Postojeći javni CLI |
| core/integration/controller.py | Izvršavanje, budžet, dokazni tok |
| core/physics/genesis_bundle/DRNAS_GENESIS_0_13/ | Enginei, domenski parseri, NHC i NEMESIS |
| developer_kit/bridge.py | Izvršivi razgovorni JSON adapter |
| developer_kit/proposal.schema.json | Vanjski podatkovni ugovor |
| developer_kit/*PROMPT_HR.md | Početne upute jezičnom sloju |
| developer_kit/examples/ | Stvarni pozivi i primjeri pojašnjenja |
| release_evidence/update_041/ | Provenijencija, novi rezultati i zapisi |

Tehničke reference za implementaciju (pregledane 28. 11. 2026.): Python subprocess, https://docs.python.org/3/library/subprocess.html ; JSON Schema 2020-12, https://json-schema.org/draft/2020-12 ; KaTeX opcije, https://katex.org/docs/options.html . One opisuju pomoćne tehnologije; izvorni kod i zapisi u paketu određuju stvarno ponašanje DRNAS-a.

Predaja je namijenjena izradi razgovorne aplikacije. Nije gotova zamjena za ChatGPT, Android APK ni tvrdnja da sustav samostalno rješava proizvoljno istraživačko pitanje. Daje provjerenu izvršnu bazu i konkretan ugovor za razgovorni sloj koji treba izraditi.
