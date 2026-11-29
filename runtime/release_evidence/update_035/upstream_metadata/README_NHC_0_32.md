# DRNAS GENESIS 0.32.0 — Autonomous Invariant Discovery

Razvojna nadogradnja GENESIS 0.31.0. Novi `invariant` ulaz povezuje egzaktno otkrivanje prvih integrala autonomnih polinomskih ODE sustava, komutirajućih matričnih operatora i provjeren prijenos kandidata između tih reprezentacija. To je ograničen matematički most, ne univerzalno fizikalno otkriće. Prethodni moduli i YM arhive ostaju sačuvani.

## Pokretanje

Iz direktorija `DRNAS_GENESIS_0_13` (postojeće Python ovisnosti):

```sh
python run_all.py invariant example_invariant_nonlinear.json --seconds 12
python run_all.py invariant example_invariant_bridge_ode.json --memory invariant.db --seconds 12
python run_all.py invariant example_invariant_bridge_operator.json --memory invariant.db --seconds 12
python run_all.py invariant example_invariant_bridge_reverse.json --memory invariant.db --seconds 12
python run_all.py invariant example_invariant_false.json --seconds 12
python benchmark_invariant_032.py
python benchmark_invariant_offdiag.py
python benchmark_nhc_deep.py
```

`invariant` automatski pokreće adaptivni portfolio; `--adaptive` je dopušten, ali nije potreban za taj ulaz. `--memory` uključuje ponovnu provjeru i prijenos; `--memory-only` samo egzaktni replay istog zadatka. `--audit` provjerava pojedinačni certifikat. `--nemesis-seconds 0` isključuje dodatno traženje svjedoka. Budžet ograničava svaku pretragu, ali nije formalno certificirana ukupna zidna granica. Raw ulaz nije NHC-ov javni dokazni izlaz.

## 1. Zajednička matematička struktura

ODE: ulaz `kind=ode`, `n` 2–4, `degree` 1–4, `field` racionalni polinomi stupnja najviše 3, najviše 128 članova po polinomu. Svaki član je `[koeficijent, eksponenti]`, a točni racionalni brojevi pišu se kao cijeli broj ili niz poput `"2/3"`. Opcionalni `candidate` određuje tvrdnju o konkretnoj nekonstantnoj invarijanti. Za autonomno polje x'=f(x), traži se nekonstantni polinom I takav da L_f I = sum_i (dI/dx_i) f_i = 0. Automat sam formira matricu koeficijenata ovog linearnog uvjeta na prostoru kandidatskih monoma i traži racionalnu jezgru. Prvo može probati linearni, zatim dijagonalni kvadratni ili puni polinomski prostor. Neuspjeh mijenja metodu. Izlaz ne tvrdi stabilnost ili globalnu egzistenciju rješenja.

Operator: ulaz `kind=operator`, `n` 2–6, `generator` racionalna realna simetrična (Hamiltonijan) ili antisimetrična (generator ortogonalne evolucije) matrica; opcionalni `candidate` je realna simetrična nesklalarna matrica. Traži se [M,G]=MG-GM=0. Metode: dijagonalna baza, polinom generatora (G za simetrični G, G² za antisimetrični G), puna simetrična baza. U kvantnoj interpretaciji ovo vrijedi za konačne posebne klase samoadjungiranih Hamiltonijana/observabli; nije općenita kompleksna operatorska algebra, QFT ni dokaz Yang–Millsova problema.

Oba problema svode se na jezgru linearnog operatora nad konačnim racionalnim prostorom kandidata. Generator koristi SymPy, a zasebni NHC auditor `audit_invariant.py` koristi vlastito racionalno množenje/deriviranje s Fraction, bez SymPy ili oslanjanja na generatorovu matricu. Dijele ograničeni parser ulaza.

## 2. Prijenos i učenje

Za simetrični M, I(x)=x^T M x. Za linearni sustav x'=Gx vrijedi dI/dt=x^T(G^T M+MG)x. Ako je G antisimetričan, izraz je x^T[M,G]x. Ovo daje precizan zajednički strukturni slučaj. Kandidatska transformacija primjenjuje se i na drukčiji ciljni sustav, no ne pretpostavlja se da vrijedi: izvorni certifikat najprije se ponovno verificira iz SQLite memorije, zatim se kandidat pretvara u ciljni oblik i samostalno verificira na cilju. Mješoviti polinomski član x_i x_j ima koeficijent 2M_ij. U obrnutom smjeru koeficijent se dijeli s dva. Nepodudarne dimenzije, nehomogeni polinomi ili skalarni operatori ne prenose se tim mostom. Do 12 novijih izvora se razmatra; nema općeg prepoznavanja koordinatnih transformacija, jedinica ili fizikalnih pretpostavki.

Trajna tablica `invariant_sources` služi samo kao indeks izvora; čak i uz ručno izmijenjen indeks, izvorni i ciljni dokaz moraju proći NHC. `invariant_methods` pamti pokušaje i uspjehe za ograničeni kontekst (vrsta, dimenzija, stupanj) i bira prioritet `(successes+1)/(attempts+2)`. Uspješnost metode nikad nije dokaz. Stari `MemoryFirewall` ponovno provjerava svaki certifikat. Ovo nije sigurnosni sandbox protiv napadača koji može mijenjati izvorni kod ili izvršnu okolinu.

## 3. NEMESIS i dokazni statusi

NEMESIS za ODE izravno evaluira gradijent i polje na ograničenom skupu egzaktnih racionalnih točaka. Za operator izračunava pojedine elemente komutatora. Ako nađe neslaganje u eksplicitno zadanoj tvrdnji, NHC provjerava svjedoka. Ako nađe neslaganje kod kandidata iz pretrage/prijenosa, kandidat se odbacuje i pretraga nastavlja. Nepronalazak svjedoka nije dokaz. NHC zasebno računa sve koeficijente ili sve elemente komutatora.

- `PASS` + `INVARIANT_CERTIFIED`: dokaz da je konkretni kandidat invarijanta zadanog sustava.
- `PASS` + `INVARIANT_REFUTED`: dokazana neistinitost eksplicitno zadane tvrdnje; PASS se odnosi na certifikat protuprimjera, ne na tvrdnju.
- `UNKNOWN`: nema provjerenog certifikata; ne tvrdi se da invarijanta ne postoji.
- `physical_validation=false`: nijedan rezultat ne predstavlja empirijsku potvrdu fizikalnog modela.

Certifikati su strogo tipizirani, vezani za hash cijelog zadatka, bez slobodnog teksta. Refutacija sadrži točnu točku ili indeks nenultog koeficijenta/elementa te točnu vrijednost. NHC pokrivenost raste s 11/29 na 12/30 registriranih ulaza; ne znači da su svi podtipovi prethodnih modula certificirani.

## 4. Izvedeni demonstracijski rezultati

- x'=y, y'=-4x: automat izvodi 4x²+y², nakon neuspjeha linearne metode.
- x'=y, y'=-x³: automat izvodi x⁴+2y², nakon neuspjeha linearne i dijagonalne metode.
- Četverodimenzionalna dva bloka rotacije: x₀²+x₁² prenosi se u operator diag(1,1,0,0) za drugi generator i natrag u treći ODE sustav. I izvor i cilj provjereni su zasebno.
- Trodimenzionalni most s mješovitim članom: (x₀+x₁)² odgovara simetričnoj matrici čiji su elementi M₀₀=M₀₁=M₁₀=M₁₁=1. Namjerno izostavljeni faktor 2 je odbijen.
- Lažna invarijanta x² kod oscilatora je opovrgnuta NEMESIS-ovim egzaktnim svjedokom. Disipativni sustav x'=-x, y'=-2y vratio je UNKNOWN za zadani prostor pretrage.

## 5. Granice nadogradnje

Ovo je razvojni test na sintetičkim, unaprijed konstruiranim obiteljima, ne vanjska slijepa validacija ili dokaz znanstvene novosti. Automat ne stvara novu teoriju izvan zadanog modela i ograničene baze, ne interpretira automatski invarijantu kao fizikalnu energiju, ne pretpostavlja dimenzijske jedinice i ne dokazuje zakon za prirodu. Puni kompleksni operatori, PDE, tenzorske jednadžbe, formalna fizička dimenzijska kontrola novih invarijanti, samostalno izvođenje novih algoritama i puna integracija svih YM/CORE modula ostaju otvoreni. Prethodni potpuni regresijski ciklusi nisu svi ponovno pokrenuti.

## 6. Izvršena validacija ove verzije

- `benchmark_invariant_032.py`: 937/937 provjera; od toga 96 egzaktnih otkrića u konstruiranim obiteljima, 48 NEMESIS refutacija, 768 namjernih krivotvorenja, 25 dodatnih CLI/domain/transfer/memory/policy/publication kontrola. Upareni podtest šest novih quartic ODE: 18 pokušaja metoda hladno, 6 uz naučenu politiku, bez ponovne uporabe prethodnog dokaza (indeks izvora obrisan između pokušaja). Svi zadaci dokazani. Nije mjerena tvrdnja o općem ubrzanju.
- `benchmark_invariant_offdiag.py`: 6/6 (mješoviti član, povratna transformacija, egzaktna provjera, negativna kontrola, dva CLI pokretanja s memorijom).
- `benchmark_nhc_deep.py`: 436/436 ponovljenih starijih kontrola.
- Ukupno: 1.379/1.379 dovršenih kontrola; uključuje ponovljene i povezane provjere, ne 1.379 neovisnih istraživačkih problema. Prvi dugi test prekoračio je limit, nakon čega je ponovljen cjelovit ciklus uz egzaktni međurezultat. Ostali raniji regresijski testovi nisu ponovno izvedeni.
- Zapisi: `invariant_032_results.json`, `invariant_032_test.log`, `invariant_offdiag_results.json`, `invariant_offdiag_test.log`, `nhc_deep_0_32_test.log`, u `DRNAS_GENESIS_0_13`. `invariant_032_math_checkpoint.json` je međurezultat, ne dodatni skup kontrola.
