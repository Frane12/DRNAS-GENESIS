# DRNAS GENESIS 0.31.0 — Adaptive Discovery & Verified Transfer

Razvojna nadogradnja stvarnog izvornog arhiva GENESIS 0.30.0 YM Integration. Svi prethodno uključeni izvorni arhivi i moduli ostaju u punom paketu. Ova verzija dodaje adaptivnu, dokazno kontroliranu pretragu u ograničenom razredu racionalnih polinoma; ne spaja u cijelosti YM110, YM118 ili YM130 u jedan izvršni algoritam. Njihov izvorni kod i rezultati su u sačuvanim paketima. Novi postupak konkretizira obrasce iz njih: promjena porodice kandidata nakon neuspjeha (YM110), analiza ostatka i dopunjavanje modela (YM118), promjena metode uz provjeru (YM130). U novom modulu ne izvršava se stari C++ ili Python kod tih modula kao dio svakog zadatka.

## 1. Pokretanje

```sh
cd DRNAS_GENESIS_0_13
python run_all.py reasoning example_adaptive.json --adaptive --seconds 15 --memory knowledge.db
python run_all.py reasoning example_adaptive_shifted.json --adaptive --seconds 15 --memory knowledge.db
python run_all.py reasoning example_adaptive_shifted.json --memory-only --memory knowledge.db
python benchmark_adaptive_031.py
```

Python + SymPy prema postojećem `requirements.txt`. `--adaptive` je opcionalan i primjenjuje se samo na `reasoning` s `kind=nonnegative`. Stari dispatcher i `--audit` rade kao prije, a `--memory-only` i dalje znači provjeru zapisa za točno isti zadatak (ne traži se ekvivalencija u tom načinu). Budžet je podijeljen po metodama; odvojeni vremenski limiti za generator, NHC i memoriju nisu jamstvo stroge ukupne zidne granice. `--nemesis-seconds 0` izričito isključuje pretragu protuprimjera; nije zadana postavka.

## 2. Automatski odabir metode

1. Učitaj strogo ograničen racionalni polinom (1–3 varijable, najviši ukupni stupanj 8, najviše 128 ulaznih članova) i pozitivno široke racionalne intervale. Odbij nepodržane ulaze kao UNKNOWN.
2. Prebaci intervale u jediničnu kutiju pomoću `x_i=l_i+(h_i-l_i)y_i`. Podijeli rezultat pozitivnim maksimumom apsolutnih nenultih koeficijenata (ili 1 za nulti polinom). Kanonski sortiraj točne racionalne koeficijente. Time se mijenja samo reprezentacija tvrdnje o predznaku, ne fizika.
3. NEMESIS pokušava naći racionalni protuprimjer na sukcesivnim dyadskim mrežama (do 32 točke u adaptivnom načinu). Ako ga nađe, NHC mora potvrditi da je točka unutar izvorne domene i da je vrijednost negativna. Nepostojanje pronađenog protuprimjera nije dokaz pozitivnosti.
4. Memory Firewall provjerava certifikat kanonskog zadatka. Pri prijenosu NHC ponovno provjerava i ciljni zadatak, uključujući samu promjenu koordinata i pozitivnu normalizaciju.
5. Ako nema provjerene memorije, portfolio raspoređuje četiri metode: nenegativni parni monomi, Bernsteinovi koeficijenti, racionalno rastavljanje kvadratnog polinoma na pozitivno ponderirane kvadrate te faktorizacija/podjela domene. Metoda za kvadratne polinome nije raspoloživa izvan tog razreda. Neuspješan pokušaj preusmjerava izvršavanje na sljedeću metodu. Generator svake metode je u odvojenom procesu. Dovoljan je samo jedan valjan dokaz ili protuprimjer; svaki prolazi NHC.
6. U SQLite tablici `adaptive_methods` čuvaju se isključivo broj pokušaja i broj uspjeha za dopuštenu metodu i grubu strukturnu skupinu. Prioritet je `(successes+1)/(attempts+2)`. To je heuristika, ne dokaz. Ručna promjena statistike može utjecati na redoslijed i dostupnost rezultata, ali ne može sama dodijeliti PASS. Neuspjeh metode nije matematičko osporavanje tvrdnje.

## 3. Novi egzaktni dokazni operatori

`{ "op":"sos", "squares":[[w1,polynomial1], ...] }` je dokaz oblika p = sum_j w_j f_j^2, s pozitivnim racionalnim težinama. Generator rabi egzaktno dovršavanje kvadrata matrice na z=(1,x_1,...,x_n), zatim šalje nastalu kompoziciju. NHC ne vjeruje generiranoj matrici: svojim racionalnim polinomskim množenjem neovisno rekonstruira svaku sumu i uspoređuje je s p. Kandidat je ispravan samo uz egzaktan identitet i pozitivne težine. Verifikator prihvaća faktore do stupnja 4, generator ove verzije samostalno konstruira SOS za stupanj do 2.

`{ "op":"affine_transfer", "proof": ... }` u korijenu dokaza znači da neovisni provjeravatelj iz ciljnog zadatka rekonstruira njegov kanonski polinom binomnim razvojem, a zatim provjerava unutarnji dokaz na [0,1]^n. Generator i auditor koriste različite postupke računanja transformacije (uzastopno rijetko množenje prema binomnom razvoju). Certifikat nije prihvaćen samo na osnovu hasha, sličnosti ili spremljenog statusa. Prijenos negativnog svjedoka ponovno izračunava ciljnu točku i rabi postojeći provjeravatelj `witness`. Ugniježđene slobodne tvrdnje i negativne/ništeće težine odbijaju se strogom shemom.

## 4. Što je novo, a što nije

- Po prvi put u ovom dispatcheru postoji verificirani prijenos između različitih ulaznih zadataka koji se svode na isti kanonski racionalni polinom, bez ponovnog traženja metode dokazivanja. Dokaz se ipak svaki put matematički provjerava.
- Naučeni prioritet može pomoći i na neekvivalentnom polinomu iste strukturne skupine, ali taj novi polinom dobiva zaseban dokaz.
- Prijašnjih 11/29 NHC ulaza ostaje 11/29; novi način radi unutar postojećeg `reasoning` ulaza, ne dodaje lažno označene adaptere. Izvorni YM moduli imaju prethodno navedeni stupanj integracije (vidi `README_NHC_0_30.md`).
- NHC sučelje ostaje verzije 0.2.0 s dva nova dokazna operatora, a Memory Firewall format baze 1.0.0; politike su zasebna tablica. Za provjeru novog operatora potrebna je verzija GENESIS 0.31.0.
- Nisu ostvareni univerzalno generiranje nepoznatih fizikalnih zakona, samostalno programiranje novih algoritama, neovisna slijepa validacija ni potpuna nehalucinacija. Nije općenit prijenos znanja između fizikalnih disciplina.

## 5. Testovi i reprodukcija

`benchmark_adaptive_031.py` generira sintetičke točne racionalne polinome fiksnim seedom, napada dokaze, provjerava ekvivalenciju na promijenjenim kutijama, uspoređuje hladnu i naučenu strategiju, izvršava zasebne CLI procese, testira NEMESIS, memoriju, krivotvorenu memoriju i iscrpljen budžet. Egzaktni veliki ciklus poziva istu matematičku kontrolu unutar procesa; integracijski testovi pozivaju NHC kroz odvojene procese. Rezultati su razvojne kontrole, a ne neovisna znanstvena potvrda. Usporedba vremena ovisi o opterećenju računala i nije dokaz općenitog ubrzanja.

### Izvršeni rezultati

- Novi ciklus: 1.084/1.084 prolaznih kontrola; 96 SOS, 96 normalizacija, 96 prijenosa, 192 negativne kontrole, 576 protivničkih mutacija, 9 integracijskih kontrola, 3 memorijske kontrole i 16 kontrola adaptivne politike.
- Osam uparenih novih kvadratnih polinoma: 24 pokušaja metoda u hladnom režimu, 8 uz naučenu strategiju; zabilježeno ukupno zidno vrijeme 53,12 s odnosno 36,03 s (mjerenja ovise o okruženju). Svi su dobili valjan dokaz u oba režima.
- Ponovljeni prethodni ciklusi: YM–NEMESIS 9.044/9.044, NHC Deep 436/436. Ukupno 10.564/10.564 kontrola u tri dovršena ciklusa. To nije broj neovisnih istraživačkih zadataka. Prvotni širi adaptivni test prekinut je zbog vremenskog limita; potpuni ciklus zatim je uspješno ponovljen. Ostali prethodni regresijski ciklusi nisu ponovno izvršeni.
- Evidencija: `DRNAS_GENESIS_0_13/adaptive_031_results.json`, `adaptive_031_test.log`, `nhc_deep_0_31_test.log`, `ym_nemesis_0_31_test.log`. Izvorne skripte za reprodukciju uključene su u paket.
