# DRNAS GENESIS 0.38.0 — Particle Spectrum Discovery

Nadogradnja stvarnog izvornog koda GENESIS 0.37.0. Dodan je ulaz `spectrum` s egzaktnim generatorom, NHC auditorom, NEMESIS provjerom predloženih spektara i kompatibilnošću s Memory Firewallom. 18/36 registriranih ulaza ima NHC provjeravatelj. Raniji moduli i originalni arhivi ostaju sačuvani. Ovo nije potpuna YM/CORE fuzija.

## Pokretanje

U direktoriju `DRNAS_GENESIS_0_13`, Python 3 (za ostale module prema postojećem requirements.txt):

```
python run_all.py spectrum example_spectrum_search.json --seconds 10 --budget 100000
python run_all.py spectrum example_spectrum_six.json --seconds 10 --budget 100000 --memory-seconds 10 --memory proof.sqlite
python run_all.py spectrum example_spectrum_sm.json --seconds 10
python run_all.py spectrum example_spectrum_alternative.json --seconds 10
python run_all.py spectrum example_spectrum_bad.json --seconds 10
python benchmark_spectrum_038.py --part direct
python benchmark_spectrum_038.py --part integration
python benchmark_anomaly_037.py --part direct
```

Manji paket raspakirati preko čiste 0.37.0 kopije. Samo NHC dispatcher (`run_all.py`) izdaje potvrdu, ne sirovi generator. `PASS` uz `SPECTRUM_REFUTED` potvrđuje opovrgavanje, a ne spektar.

## Matematička domena i ulaz

Sva fermionska polja predstavljena su kao lijevi Weylovi multipleti. Dopuštene oznake (boja, slabi izospin): `s=(1,1)`, `l=(1,2)`, `c=(3,1)`, `q=(3,2)`, `cb=(anti-3,1)`, `qb=(anti-3,2)`. Izabrani skup reprezentacija `reps` i lista različitih cjelobrojnih naboja `charges` definiraju konačan katalog. `n` (1–6) je broj multipleta, ne broj pojedinačnih fermionskih komponenti. `higgs_charge` označava naboj skalarnog dubleta (1,2). Sve vrijednosti naboja imaju istu normalizaciju; u primjerima naboj je 6Y. Normalizacija nije izvedena. `require_color`, `require_weak`, `require_charged` zahtijevaju barem jedan obojeni multiplet, barem jedan dublet, odnosno barem jedan nenulti naboj. `chiral` isključuje svaki konjugirani par (uključujući neutralne singletne dublete u paru) i pojedinačni neutralni potpuni singlet kojemu je dopuštena gola Majoranina masa. Jedan neutralan slabi dublet sam nema takav maseni član; antisimetrična SU(2) kontrakcija nestaje za isti Weylov multiplet. Ovaj filtar je stroži od zahtjeva da spektar samo sadrži netrivijalni kiralni sektor.

`mode=search`: iscrpno enumerira multiskupove točno `n` multipleta. `mode=check` dodatno traži `spectrum` kao listu [reprezentacija, naboj] u poretku s,l,c,q,cb,qb i uzlazno po naboju unutar reprezentacije. Ponavljanja su dopuštena. Ne kvocijentiramo spektre po konjugaciji boje, globalnoj promjeni predznaka naboja ili ukupnom skaliranju.

Za c=+1 (3), -1 (anti-3) ili 0 (1), d3=3 ako c != 0, inače 1, d2=1 ili 2, z=naboj, generator zbraja šest komponenti:

- SU(3)^3: c*d2.
- SU(3)^2 U(1): d2*z ako c != 0, inače 0 (zajednički faktor 1/2 izostavljen).
- SU(2)^2 U(1): d3*z ako d2=2, inače 0 (zajednički faktor 1/2 izostavljen).
- gravitacija^2 U(1): d3*d2*z (mješovita gravitacijska anomalija).
- U(1)^3: d3*d2*z^3.
- standardna Wittenova SU(2) anomalija: d3 ako d2=2, inače 0; zbroj mora biti paran.

Prvih pet zbrojeva moraju biti nula. Domena sadrži samo slabe singlete/dublete i fundamentalne/dualno fundamentalne obojene reprezentacije. Ne provjerava sve moguće globalne anomalije, globalni kvocijent grupe ili potpunu kvantnu teoriju.

`yukawa_edges` je potpuni popis [i,j,sign] dopuštenih unutarnjih kubnih spreza dvaju različitih lijevih Weylovih multipleta s bojno neutralnim skalarnim dubletom H (`sign=+1`) ili H† (`sign=-1`), prema konjugiranosti boje, singletu iz dva slaba dubleta i uvjetu z_i+z_j+sign*h=0. Indeksi su od nule. Oznaka sprege ne tvrdi da je koeficijent nenulti, da su sve mase nenulte ili da je teorija stabilna. Za h=0 oba znaka mogu biti zapisana. NHC potvrđuje samo unutarnje reprezentacijske uvjete.

## Algoritmi i dokaz

Generator: meet-in-the-middle. Prebroji sve uređene polovice multiskupa, indeksira drugu polovicu po šest anomalijskih zbrojeva (paritet zadnje), traži komplement i zadržava jedinstveni kanonski poredak. Zatim primjenjuje filtre i izvodi sprege. Auditor: neovisna tablica anomalijskih koeficijenata; enumerira multiskupove reprezentacija, odbacuje one s čistom SU(3) anomalijom ili neparnim brojem SU(2) dubleta, te iz mješovite gravitacijske anomalije egzaktno eliminira zadnji naboj. Preostale naboje iscrpno pretražuje i uspoređuje cijeli kanonski popis, uključujući svaku spregu. Ne koristi generator ni SymPy. Dodatna mala kontrola koristi treću, naivnu enumeraciju. NEMESIS za `check` odvojeno zbraja koeficijente i izdaje nenulti ostatak za prekršeni uvjet. Memory Firewall ponovno izvršava auditor pri čitanju/upisu.

Granice: najviše 13 različitih naboja (|z|<=24), 6 reprezentacija, 6 multipleta, 100.000 kandidatskih polumultiskupova (jednake veličine broje se jednom), najviše 2.000.000 raspodjela naboja u procjeni auditorskog algoritma, 2.048 izlaznih spektara. Prekoračenje prostora ulaza, vremena ili budžeta ne daje potvrdu potpunosti. Generator ograničava pretragu vremenom i `--budget`; audit je u zasebnom procesu. Budžet broji jedinstvene pretražene polumultiskupove prema zadanoj procjeni, ne sve elementarne operacije. Ni jedan neispitani spektar nije proglašen nevaljanim.

## Rezultati

Svi šest tipova reprezentacija, `chiral`, sva tri require filtra uključena, H naboj 3. Za n=1,2,3,4,5 na mreži [-6,6] broj rješenja je 0,0,0,54,4. Za n=6 na užoj mreži [-4,4] broj je 196; 14 od 196 ima barem jednu dopuštenu Yukawinu spregu za svaki multiplet. To nisu brojevi fizički neekvivalentnih teorija. Četiri spektra n=5 jesu SM i njegove slike pod konjugacijom boje/promjenom predznaka naboja. Primjer različitog spektra n=6: (3,2) s nabojima -1,+1 i (anti-3,1) s nabojima -4,-2,+2,+4. Čista SU3 anomalija 2+2-1-1-1-1=0, Witten 6 mod 2=0, ostale sume nestaju u parovima. Higgsovi rubovi: [0,3,+1],[0,5,-1],[1,2,+1],[1,4,-1] u kanonskom poretku. Takav spektar nije empirijski potvrđen; ne tvrdimo znanstvenu novost. Mase, renormalizacijska evolucija, eksperimentalne granice i druga ograničenja nisu testirana.

## Izvršeni testovi

- 1392/1392 novih izravnih kontrola: 6 glavnih domena, 8 posebnih analitičkih kontrola, 786 mutacija certifikata, 72 usporedbe s trećim algoritmom, 254 valjane pojedinačne dodjele, 254 NEMESIS opovrgavanja, 10 nevaljanih ulaza i 2 kontrole budžeta.
- 12/12 integracijskih kontrola: dispatcher, različiti zadaci, ponovna provjera memorije, kontaminirana memorija, NEMESIS, ručni audit i mali budžet.
- 1204/1204 ponovljenih izravnih kontrola verzije 0.37 (`anomaly`).
- Ukupno 2608/2608 razvojnih kontrola. Nisu neovisni znanstveni eksperimenti. Nisu ponovljene sve starije regresije; nije dodana nova adaptivna politika.

Detaljni JSON: `spectrum_038_results.json`. Izvorna fizikalna teorija i konvencije prethodne faze: README_NHC_0_37.md. Nije izvođena pretraga literature o novosti alternativnih spektara.
