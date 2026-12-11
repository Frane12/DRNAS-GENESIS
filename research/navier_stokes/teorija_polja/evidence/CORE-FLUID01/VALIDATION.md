# Evidencija provjere

Lokalno 11.12.2026.:

- 13/13 novih testova: egzaktna nula, nastavak bez resetiranja, skok reference, neuspješan prefiks, izmijenjeni checkpoint, nezavisni audit, nejednoličan integral, neispravni ulazi, rok, zaključavanje, identitet reference/zastoj, odbijanje nevaljanog automatiziranog ciklusa i javni ulaz.
- 17/17 postojećih Navier–Stokes testova.
- 53/53 provjere javnog bridgea i stvarnih engine poziva.
- Pet originalnih referenci ponovno generirano identično kroz JSON; šest skalarnih lanaca ponovno provjereno; tri nove pune periodičke DNS i 12 krajnjih opažanja segmenata unutar ograda. Točne brojke u `validation/summary.json`.
- Tri stupnja nastavka teškog slučaja: zatim `METHOD_STAGNATION`.
- Python sintaksa i YAML prolaze. Provjera razlika prijavljuje samo namjerno zadržan prazni završni redak izvornog SHA256-vezanog generatora. Svi hashovi integracijskog overlaya prolaze.
- Puna lokalna provjera arhivske instalacije nije potpuna: 2492 stara LFS objekta (približno 2.66 GB) u ovoj radnoj kopiji ostaju pokazivači. Njihovi očekivani hashovi nisu mijenjani. GitHub workflow zadržava `lfs: true` i punu instalacijsku provjeru.
- Široki `migration/check_task_entrypoint.py` i GitHub CI imaju vlastite izlaze; ovaj zapis ih ne proglašava uspješnima prije dovršetka.

Ovo je razvojna validacija, ne slijepi panel, usporedba brzine, intervalna validacija DNS ili neovisna PDE recenzija. Potvrde `CONDITIONAL_ENVELOPE` ne ulaze automatski u dokaznu memoriju.


## Kandidat 0.41.24

Dodani Lyapunovov izlaz nije uključen u ranije brojeve lokalne provjere iznad. U ovom integracijskom ciklusu nisu pokrenuti lokalni testovi ni puni Core proračun. Točan PR CI mora potvrditi kompatibilnost koda i dokumentacije; ni prolaz CI-ja ne potvrđuje PDE provenijenciju ni globalnu regularnost.
