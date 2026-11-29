# DRNAS YM130 — adaptivna istraživačka politika

Zaseban C++17 nastavak YM129. Učitava stvarne prethodne rezultate (search.csv) i 14 odabranih ulaza (jobs.tsv: dva otvorena slučaja iz open_issues.csv te 12 slučajno izabranih kontrola iz robust.csv, seed 130). Izvorni YM129 kod i zapisi sačuvani su za usporedbu. Nije integriran CORE/ATLAS/YM.

## Generiranje i odluke
- Ako prethodni najbolji nominalni vršni udio E_y/H(0) ne dosegne ručno postavljeni prag 0,9, pretraga proširuje P s dva na tri monoma. Model H=(vx²+vy²+x²+w²y²)/2+kP²; P je potpisana suma triju različitih monoma stupnja 2 ili 3, prvi znak +. 140 oblika, k=0,125/0,5/1, w=0,5/1/1,5/2; ukupno 1680 modela. Nominalno x=1,y=vx=vy=0, t=0..20. Svaki model testiran RK4 na 2000 koraka. Najboljih 12 po uzorkovanom E_y/H0 ulazi u dublji test.
- C++ bira između RK4 i četvrtoredne simpektičke Yoshida kompozicije pomoću dvaju probnih koraka (1000 i 2000). Svi odabrani slučajevi favorizirali su RK4 prema zadanom kriteriju. Nakon izbora automatski udvostručuje broj koraka dok razlika krajnjeg stanja i uzorkovanog vrha na uzastopnim mrežama ne bude <2e-6 i maksimum uzorkovanog energetskog ostatka <1e-8, najviše 9 ponavljanja. Ovo je heuristička provjera konvergencije, nije rigorozna ograda globalne pogreške.
- Dva stara otvorena problema 320/332 automatski su dosegla 256000 koraka; neovisni DOP853 potvrđuje krajnje stanje i uzorkovani vrh unutar 2e-5. Nije dokaz točnosti cijele putanje ili kaosa. Na 26/26 odabranih slučajeva vanjska provjera prolazi.
- Najbolji novi kandidat 341 i zrcalni 353 imaju vršni E_y/H0 približno 0,9989986, u odnosu na 0,820449 prethodnog nominalnog YM129. Početno je polovica energije u x oscilatoru, polovica u interakciji, a ne sva u x. Energija ne nastaje, nije izvor energije ni učinkovitost generatora. Dodatnih 9 kontrolnih početnih uvjeta daje raspon 0,1485–0,9990, dakle osjetljivost je velika. Test osjetljivosti odabrao je autor. Nema fizičkog uređaja, izrade, provjere originalnosti ni laboratorijskog testa. Sve je bezdimenzijsko.
- SymPy neovisno dokazuje bilancu i Hessian za 140 oblika, Python enumerira točan skup 1680 parametrizacija. SciPy DOP853 verificira 26 odabranih slučajeva i 9 dodatnih početnih uvjeta. Neovisni audit reprodukcije triju YM129 kontrola (dvije namjerno nepotpune bilance) evidentira dvije anomalije i rekonstruira nestale članove. Nema neobjašnjene anomalije u tom skupu. Preostali modeli nisu svi neovisno integrirani.
- Prag, skup monoma, izbor metoda, metrika, granice proračuna i odabir kontrola ručno su definirani; automat bira konkretan model, metodu i rezoluciju, ne izmišlja proizvoljnu matematiku. Datoteke policy_trace.csv i verification.csv odvojeno čuvaju unutarnju odluku i vanjsku provjeru. SHA256 ponovljivost C++ generiranih datoteka potvrđena.

## Pokretanje
```
g++ -O3 -std=c++17 engine.cpp -o engine
./engine
python verify.py
sha256sum -c hashes_before.txt
```
Python zahtijeva numpy, pandas, scipy, sympy. `jobs.tsv` već sadrži ulaze. `best_trajectory.csv` i `sensitivity.csv` služe za reprodukciju grafova i analize; `anomaly_audit.csv` navodi razloge kontrolnih anomalija. `open_issues.csv` je naslijeđena arhiva, nije izbrisana nakon ponovljenog testa. `summary.json` je sažetak provjere 26 odabranih slučajeva, a `verification_log.txt` sadrži i dodatni test osjetljivosti.
