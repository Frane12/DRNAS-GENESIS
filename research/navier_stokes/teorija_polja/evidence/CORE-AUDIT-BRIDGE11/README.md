# CORE-AUDIT-BRIDGE11 — izvori i reprodukcija

Ovo je audit postojećih podataka i analitičkih izvoda, bez nove DNS. [Nalaz](../../findings/CORE-AUDIT-BRIDGE11.md) sadrži tumačenje, pretpostavke i ograničenja.

## Sadržaj

- `audit_summary.json`: presjek u 22:23 Europe/Zagreb, završni refresh LOCAL-DONOR02 u 22:26, usporedbe N/dt i novije paralelne Markdown grane.
- `job_summaries.json`: izvorni JSON sažeci iz 26 GitHub job logova. Smoke job ima dva output sažetka. U svakom zapisu su run, job i URL. To su izvorni brojači, prije korekcije.
- `concentration_completion.json`: naknadno pročitan nedostajući 192³ CONCENTRATION02 job.
- `traces/151243219061/` i `traces/151243219105/`: izvorni puni trace/summary parovi shear64 pri ν=.001 i .016 iz GitHub artefakata.
- `unified_original.py`: izvorna verzija prije ispravka, Git blob 060915138d2a8d0ebb71c1c04df54c2b31d64bf2 na head f497d53f1cfc2d3a0b051a40e57570b049316b5c.
- `audit_sign_counts.py`, `sign_audit.json`: offline AST i izvještajni replay. Ispravljeni program je u `../CORE-UNIFIED01/unified.py`.
- `dynamic36_replay.json`: rezultat ponovnog izvršavanja postojećeg racionalnog checkera RAW-DYNAMIC36, bez vremenske integracije.
- `math_audit.md`, `pdf_review.md`: ciljani neovisni pregledi, s jasno ograničenim obuhvatom.
- `manifest.json`: izvorni headovi, hashovi, artefakti i PDF provenijencija.

## Reprodukcija popravka predznaka

Iz korijena repozitorija, uz Python 3 i NumPy (početni CI koristi NumPy 2.3.5):

```bash
python research/navier_stokes/teorija_polja/evidence/CORE-AUDIT-BRIDGE11/audit_sign_counts.py \
  --original research/navier_stokes/teorija_polja/evidence/CORE-AUDIT-BRIDGE11/unified_original.py \
  --corrected research/navier_stokes/teorija_polja/evidence/CORE-UNIFIED01/unified.py \
  --trace research/navier_stokes/teorija_polja/evidence/CORE-AUDIT-BRIDGE11/traces/151243219061/trace.json \
  --trace research/navier_stokes/teorija_polja/evidence/CORE-AUDIT-BRIDGE11/traces/151243219105/trace.json \
  --output /tmp/drnas_bridge11_sign_audit.json
```

Skripta ne importira niti izvršava NS solver: parsira AST, izdvaja samo funkciju klasifikacije i blok sažetka, te ponovno obrađuje pohranjene snimke. Provjerava očuvanje svih originalnih funkcija, inicijalizacije i RK4 petlje te točnu reprodukciju svih nesignovnih stavki. Rigoroznu vremensko-prostornu grešku rješenja time ne provjerava.

Novi `schema_version=2` koristi toleranciju `1e-12+1e-10*max(abs(J),abs(d))`. Sirovi podaci i raw count ostaju. Unutar tolerancije predznak se ne određuje; ta tolerancija nije rigorozna ograda pogreške.

Za RAW-DYNAMIC36 racionalnu provjeru koristiti izvorni `../RAW-DYNAMIC36/check.py`, blob cff64b91ee201dce6c1f3344efc88cc857ce949f. Četiri prefiksa nisu proširena. Hashovi lokalnih izlaza i pinning nalaze se u manifestu.

## Status dokaza

Prolaz CI, prolaz empirijskog repa, slaganje mreža i rigorozni intervalni dokaz različite su provjere. `hstar=C(0)/4` iz UNIFIED01 nije potvrđen viskozno mali prag BRIDGE08–10. Novije lokalne tablice u RAW-LEAK-CLOCK-COMPOSITION01 ovim auditom nisu neovisno reproducirane. Nije promijenjena dokazna memorija, workflow niti raspored.


## Naknadni presjek 22:33

`donor02_update_2233.json` sadrži dva nova izvorna sažetka: job151239850457 (128³ s finijim dt) i job151239850505 (192³ s obrnutim znakom). LOCAL-DONOR02 pri ovom presjeku ima4/6 završeno; oba nova screen=false. Izvorni `job_summaries.json` ostaje raniji presjek26jobova; nova dva su u dodatku, ukupno28 različitih pregledanih jobova ovih četiriju kampanja. PDF je verzija1 sa7stranica. Nema nove DNS.
