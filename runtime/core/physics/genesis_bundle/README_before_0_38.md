# DRNAS GENESIS 0.37.0 — Anomaly & Hypercharge Discovery

Nadogradnja izvornog GENESIS 0.36.0. Dodan izvršni ulaz `anomaly`, NHC adapter i NEMESIS. Ukupno 17/35 registriranih ulaza ima NHC provjeravatelj. Svi prethodni arhivi ostaju u punom paketu. Ovo nije potpuna YM/CORE integracija.

## Pokretanje

U `DRNAS_GENESIS_0_13` (Python 3, SymPy):

```
python run_all.py anomaly example_anomaly_minimal.json --seconds 10 --memory proof.sqlite
python run_all.py anomaly example_anomaly_dirac.json --seconds 10
python run_all.py anomaly example_anomaly_majorana.json --seconds 10
python run_all.py anomaly example_anomaly_anomalies_only.json --seconds 10
python run_all.py anomaly example_anomaly_alternative.json --seconds 10
python run_all.py anomaly example_anomaly_bad.json --seconds 10
python benchmark_anomaly_037.py --part direct
python benchmark_anomaly_037.py --part integration
python benchmark_product_036.py --part direct
```

Samo dispatcher daje NHC potvrdu. Sirovi `anomaly_engine.py` nije autoritativan. Manji ZIP raspakira se preko čiste 0.36.0 kopije.

## Ulaz i algoritam

`mode` je `derive` ili `check`; `neutrino` je bool; `couplings` je lista različitih oznaka `up`, `down`, `lepton`, `dirac`, `majorana` (zadnje dvije zahtijevaju neutrino). U `check` je obvezan `charges`, lista egzaktnih racionalnih brojeva u redoslijedu Q,Uc,Dc,L,Ec,[Nc],H. Sve su fermionske reprezentacije zadane u lijevom Weylovu zapisu: Q=(3,2), Uc/Dc=(dual3,1), L=(1,2), Ec/Nc=(1,1); H je skalarni (1,2). Naboji su nepoznate varijable, ne učitavaju se poznati SM naboji u generator. `majorana` znači dopušteni goli maseni član Nc Nc, ne model seesaw s dodatnim skalarima. Uvjeti su standardni lokalni koeficijenti trokutnih anomalija s nebitnim zajedničkim faktorima izostavljenim. Wittenov uvjet je zadovoljen fiksnim spektrom (četiri lijeva dubleta po generaciji uz boju); čista SU(3)^3 anomalija se poništava za zadane reprezentacije. Ovi uvjeti ne istražuju druge spektre ili globalnu strukturu grupe.

Generator izgradi homogenu linearnu matricu mješovitih anomalija i odabranih uvjeta sprege, nađe nul-prostor i uvrsti ga u kubnu anomaliju. `free_columns` (indeksi od nule) i `basis` (vektori po slobodnom parametru) opisuju SVE linearne uvjete. `cubic` je preostali homogeni polinom trećeg stupnja u slobodnim parametrima (lista [racionalni koeficijent, lista eksponenata]). Ako nije prazan, moramo dodatno zahtijevati da kubni polinom iščezne. Ako se cijeli polinom rastavi na linearne faktore, `factorization` daje [racionalni prefaktor, lista triju vektora koeficijenata], uz ponavljanje višestrukih faktora. Prazna faktorizacija ne znači da je polinom ireducibilan. `check` provjerava sve zadane uvjete; refutacija daje identifikator i nenulti egzaktni ostatak. `PASS` za refutaciju potvrđuje protuprimjer, ne kandidat.

Auditor `audit_anomaly.py` ne koristi generator ni SymPy. Iz dimenzija reprezentacija ponovno gradi koeficijente, provodi vlastitu racionalnu eliminaciju, te razvija kubni polinom umnažanjem koeficijenata. Provjerava bazu, njezinu potpunost i, kad postoji, svaki faktor. NEMESIS zasebno evaluira eksplicitne anomalijske sume i traži nenulti ostatak; NHC provjerava svjedoka. Memory Firewall ponovno provjerava svaki certifikat pri čitanju i upisu. Ovo su odvojene računske metode, ne neovisna provjera treće strane; konvencije i ulazna fizika su zajedničke.

## Matematički rezultati

- Bez Nc i uz tri nabijene Yukawine sprege: (Q,Uc,Dc,L,Ec,H)=s(1,-4,2,-3,6,3), kubni ostatak 0. Standardna normalizacija s=1/6 je vanjski odabir, ne zaključak o apsolutnoj normalizaciji. Konjugirane desne reprezentacije imaju suprotan naboj od fizikalnih desnih čestica.
- Uz Nc i Diracovu spregu: (q,-q-h,-q+h,-3q,3q+h,3q-h,h); q i h slobodni, kubni ostatak identički 0. To je razapinjanje SM hipernaboja i B-L u zadanoj obitelji. Npr. pri skaliranju 6Y i h=3, vektor (2,-5,1,-6,9,3,3) prolazi sve zadane uvjete; nije opaženi spektar. Dodatni goli Majoranin član zahtijeva Nc=0 i vraća jednodimenzionalnu obitelj.
- Bez Nc i bez Yukawinih uvjeta: slobodni parametri d= Dc, e= Ec, h=H; preostala kubna anomalija = e(e-3d)(2e+3d)/3. Tri linearne grane, s neovisnim H. Vektor (1,-2,0,-3,6,3) zadovoljava linearne anomalije, ali ima kubni ostatak 144 i biva odbijen.

Nisu izvedeni broj generacija, reprezentacije, empirijska vrijednost naboja, konstante sprege, mase, potpuna kvantna teorija niti globalna kvantizacija naboja. Realni/racionalni parametarski prostor nije zamjena za zahtjeve globalne kompaktne grupe U(1). Yukawini uvjeti i tip čestica su istraživačke pretpostavke, ne rezultat autonomnog izbora automata. Nije dodana nova politika adaptivnog učenja.

## Testovi

- 1204/1204 egzaktnih kontrola: 40 svih podskupova dopuštenih uvjeta sprege, 761 mutacija, 192 valjana racionalna primjera, 192 NEMESIS protuprimjera, 11 analitičkih kontrola, 7 nevaljanih ulaza i 1 kontrola budžeta.
- 12/12 integracijskih kontrola (dispatcher, replay, pogrešna memorija, opovrgavanje, ručni audit, budžet).
- 616/616 ponovljenih egzaktnih kontrola product_gauge iz 0.36.0. Ostali stariji regresijski ciklusi nisu ponovno pokrenuti.
- Ukupno 1832/1832; razvojne, sintetičke i povezane kontrole, ne 1832 neovisna znanstvena eksperimenta.

Referentna teorija: CERN CDS 2910436, poglavlje 8, jednadžbe 8.3.17–20; JHEP 11 (2016) 071, jednadžbe 3.1–3.3. Izvedeni omjeri su poznati, ne dokaz znanstvene novosti.
