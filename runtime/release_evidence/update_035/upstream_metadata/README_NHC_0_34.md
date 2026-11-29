# DRNAS GENESIS 0.34.0 — Gauge & Action Discovery

Razvojna nadogradnja iz stvarnog 0.33.0 arhiva. Stari moduli i YM arhivi su zadržani. Novi `gauge` ulaz ima zaseban racionalni NHC auditor i adaptivni postupak, NEMESIS te Memory Firewall. Pokrivenost NHC-a: 14 od 32 dispatcherska ulaza. Ostatak nije automatski certificiran.

## Pokretanje

Iz direktorija `DRNAS_GENESIS_0_13` (Python 3, SymPy):

```sh
python run_all.py gauge example_gauge_synthesize.json --seconds 15 --memory research.sqlite
python run_all.py gauge example_gauge_coupled.json --seconds 15 --memory research.sqlite
python run_all.py gauge example_gauge_broken.json --seconds 15
python run_all.py gauge example_gauge_synthesize.json --memory research.sqlite --memory-only
python benchmark_gauge_034.py direct
python benchmark_gauge_034.py integration
python benchmark_nhc_deep.py
```

`--audit FILE` ponovno provjerava certifikat iz `verified_claims[0].certificate`. `--budget` ograničava stupce generatora; `--seconds` ograničava podprocese i radne faze, ne daje certificiranu tvrdu ukupnu granicu. `--nemesis-seconds 0` isključuje pretragu svjedoka, ne NHC. Izravni `gauge_engine.py` je generator, ne certifikator. Mali ZIP raspakirati preko čiste 0.33.0 radne kopije.

## 1. Domena i zapis zadatka

Dva realna polja u 1+1 dimenzija (`family=scalar`), ili dva realna polja i Abelov baždarni potencijal (`family=u1`). Bez eksplicitnih t,x u gustoći; racionalni polinomi prvih jetova ukupnog stupnja najviše četiri, najviše 128 članova. Redoslijed eksponenata: polja, t-derivacije, x-derivacije; polja su `[u,v]` odnosno `[u,v,A_t,A_x]`. Polinomi su liste `[racionalni_koeficijent, lista_eksponenata]`. Bez floatova. 

- `mode=discover`: samo scalar, `lagrangian`; samostalno traži nenultu konstantnu matricu G (2x2), delta(u,v)=G(u,v). Ne traži opće nelinearne, lokalne ili granične simetrije.
- `mode=check`: `lagrangian`, za scalar još `generator` (matrica G). Za u1 je lokalna transformacija unaprijed definirana.
- `mode=synthesize`: `basis` — različiti eksponenti nenultih monoma stupnja 1–4; `anchors` — parovi [indeks monoma, točan koeficijent]. Bar jedan sidreni koeficijent mora biti nenulti. Za scalar još `generator`. Generator daje jedan primjer rješenja afinog sustava, ne enumerira cijelu obitelj niti dokazuje jedinstvenost. Slobodni parametri postavljaju se na nulu.

## 2. Formalni postupak

Za scalar se prvo ispituju dvije jednostavne matrice (rotacija i dijagonalno skaliranje), potom puni linearni sustav za četiri nepoznata koeficijenta G. Za sintezu se prvo pokušavaju samo monomi do stupnja 2, potom cijela zadana baza. Simetrija je stroga: pr_G L=0, ne samo divergencija. U certifikatu scalar računaju se J^t=sum_i L_{q_i,t}(Gq)_i i J^x analogno. Neovisno se provjerava D_t J^t+D_x J^x+sum_i E_i(Gq)_i=0 na prostoru drugog jeta.

Za u1 uz naboj 1: delta u=-v epsilon, delta v=u epsilon, delta A_t=epsilon_t, delta A_x=epsilon_x. Prva prolongacija uključuje derivacije epsilon do drugog reda. Svi koeficijenti epsilon, epsilon_t, epsilon_x, epsilon_tt, epsilon_tx, epsilon_xx u varijaciji gustoće moraju identički nestati. Za sintezu su stupci linearne matrice varijacije monoma; sidra su dodatne linearne jednadžbe. NHC neovisno, rijetkom Fraction aritmetikom, računa i Noether II identitet na prostoru trećeg jeta:

```
-v E_u + u E_v - D_t E_A_t - D_x E_A_x = 0.
```

Generator koristi SymPy, auditor zasebnu polinomsku aritmetiku, dijele strogi parser. NEMESIS evaluira koeficijente varijacije izravno u racionalnim točkama. Refutacija se odnosi samo na izričito zadanu strogu simetriju (ne na sve moguće divergencijske simetrije). Za generiranu akciju svjedok samo odbacuje kandidata. Nenalaženje svjedoka nije dokaz. NHC provjerava i da sintezni kandidat pripada zadanoj bazi i da sva sidra vrijede egzaktno.

## 3. Primjeri

`example_gauge_synthesize.json`: 82 monoma, pet sidara (četiri kinetičke normalizacije i Maxwellov član). Bez zadavanja koeficijenata međudjelovanja generator nalazi 15 članova, koji se mogu zapisati L=1/2 |D_t phi|^2 - 1/2 |D_x phi|^2 + 1/2 F_tx^2, phi=u+iv, D=partial-iA, F_tx=partial_t A_x-partial_x A_t. To je poznata struktura skalarne elektrodinamike u 1+1, ne novi zakon prirode. Baza, simetrija i sidra odabrani su tijekom razvoja. U sintezi nije provjeren Lorentzov zahtjev općenito, stabilnost, dimenzije, mjerenja, PDE evolucija ili fizikalna realizacija.

`example_gauge_coupled.json`: kinetika i potencijal ovise o (u+v,2v), tj. nisu zapisani u ortogonalnim poljnim koordinatama. Jednostavne matrice ne prolaze, egzaktna jezgra pronalazi G=[[-1,-5],[1,1]], do skaliranja. Izvodi i struju; NHC ponovno provjerava. `example_gauge_broken.json`: dodatak A_t^2 razbija zadanu lokalnu simetriju; NEMESIS nalazi nenulti koeficijent u varijaciji. `example_gauge_u1.json` i `example_gauge_scalar.json` su pozitivne kontrole.

## 4. Memorija, statusi, ograničenja

`gauge_policy` je SQLite statistika uspjeha u kontekstu (family,mode). Prioritet metode je (uspjesi+1)/(pokušaji+2); nije dokaz. Dokazna memorija koristi postojeći Memory Firewall i ponovno verificira cijeli certifikat pri učitavanju, s hashom izvornog zadatka. Nema automatskog prijenosa teorema iz drugih zadataka u ovom adapteru. Promjena sidara zahtijeva novu verifikaciju. Nema sandboxa protiv izmjene samog koda ili okoline.

- PASS + VARIATIONAL_SYMMETRY_CERTIFIED: egzaktni lokalni matematički identitet u zadanoj domeni.
- PASS + VARIATIONAL_SYMMETRY_REFUTED: egzaktno opovrgnuta izričito zadana stroga simetrija; PASS se odnosi na dokaz opovrgavanja.
- UNKNOWN: neprovjeren rezultat, ne dokaz nepostojanja simetrije ili akcije. Neusklađena sidra zasad ne dobivaju certifikat neizvedivosti.
- physical_validation=false: bez empirijske potvrde.

Ograničenja: lokalna Abelova simetrija je zadana, a ne samostalno otkrivena. Nema SU(2)/neabelove sinteze, 3+1 dimenzija, općeg inverznog Noetherova problema (zadani zakon očuvanja -> simetrija), numeričke dinamike novih modela ni dokaza Yang–Millsova masenog procjepa. NHC nije dokazano univerzalno imun na pogreške. YM i CORE nisu u cijelosti izvršno spojeni. Sintetičke razvojne kontrole uključuju srodne modele i mutacije, ne neovisne znanstvene eksperimente.

## 5. Izvršeni razvojni testovi

- Egzaktne kontrole: 523/523 (12 valjanih lokalnih baždarnih modela, 12 pronađenih skalarnih simetrija, 9 sinteza akcije, 24 NEMESIS refutacije, 32 pretrage valjanih kandidata bez svjedoka, 8 kontrola sidara, 426 odbijenih mutacija certifikata). To su kategorije kontrola, a ne neovisna fizikalna otkrića.
- Integracija: 23/23 (10 dispatcher, 5 memorija, 8 uparene kontrole učenja). Četiri nova zadatka dokazano u oba režima: 8 pokušaja hladno, 4 naučeno; izmjerena ukupna zidna vremena 15,2987 s i 12,7743 s. Ovaj rezultat ne jamči generalizaciju izvan iste klase zadataka.
- Ponovljeni raniji NHC Deep testovi: 436/436. Ukupno 982/982 izvršenih završnih kontrola. Nisu svi stari regresijski ciklusi ponovljeni.
- Prvi objedinjeni ciklus zaustavljen je nakon završetka egzaktnih kontrola zbog izvršnog ograničenja. Dva odvojena ciklusa potom su završila. Zapis `gauge_034_test.log` zadržava djelomični izlaz; konačni zapisi su `gauge_034_results_direct.json`, `gauge_034_results_integration.json` i pripadni logovi. `nhc_deep_0_34_test.log` i `nhc_deep_results_0_34.json` čuvaju ponovljeni regresijski test.
