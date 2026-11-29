# DRNAS GENESIS 0.16.1 — Observer Engine

Nadogradnja kumulativnog lokalnog paketa 0.15, uz postojeću geometrijsku jezgru i novu rutu `observer` u zajedničkom offline dispatcheru. Arhiva INFO16 sačuvana je kao zaseban istraživački modul; nije spojena s jezgrom. Raniji zasebni pokus 0.16 ne zamjenjujemo. Native CORE i GitHub nisu modificirani.

## Reprodukcija

Python 3, SymPy 1.14.0; postojeće jezgre imaju dodatne ovisnosti navedene u ranijim README-ovima.

```
cd DRNAS_GENESIS_0_13
python benchmark_observer.py
python run_all.py observer example_observer.json --seconds 20
python run_all.py observer example_observer.json --audit certificate_observer.json --seconds 20
```

Zajednički dispatcher nameće vanjski vremenski limit; novi engine nije sam po sebi fino ograničen brojem operacija. Ulaz je lokalna metrika, racionalna točka i racionalni ortonormirani tetrad (ili antisimetrični tenzor drugog reda). Tetrad provjerava normalizaciju, ali ga korisnik zasad mora dati. Simbolička metrika pretpostavlja se glatkom i regularnom na ispitanoj točki. Ne tvrdi se globalna regularnost.

## Rezultati

Četiri kalibracijska primjera; devet kombinacija težina parnog/neparnog broja vremenskih indeksa iz skupa {-1,0,1}. Odabran je (1,1) jer oba sektora moraju biti pozitivna. Na razvojnom panelu 14 metričkih i 14 elektromagnetskih zadataka (28 ukupno): 28/28 egzaktnih provjera, 28/28 odbijenih izmijenjenih certifikata, 16 nenultih tenzora s nultom Lorentzovom kontrakcijom. Jedna standardna kontrakcija razlikuje nultost na 12/28, pozitivna norma na 28/28. Ovo nije benchmark protiv opće relativnosti: puni tenzor je dovoljan i u standardnom postupku. Panel je sintetički, s poznatim obiteljima; neovisni slijepi benchmark nije proveden.

Norma u ortonormiranom okviru jest suma kvadrata svih komponenti. Ekvivalentno se kontrahira sa h^{ab}=g^{ab}+2u^a u^b, za potpis (-+++), c=1, g(u,u)=-1. Koordinatna promjena uz isti fizički tetrad ostavlja normu nepromijenjenom (416 -> 416); promjena fizičkog promatrača daje 416 -> 33696. To nije skalar koji ovisi samo o metrici: ovisi i o u. Ne dokazuje prijenos informacije između prostornih točaka ili fizičko uklanjanje singularnosti.

Audit koristi zaseban izraz za Riemann iz prvih i drugih derivacija metrike i izravnu kontrakciju u koordinatnom okviru; dijeli parser, SymPy i izračun okvirnih sektora. Nije formalni dokazni asistent. Pravila pretrage i kriterij pozitivnosti zadao je autor prototipa, program odabire težine. Nema tvrdnje o novom matematičkom teoremu niti autonomnom otkrivanju novih fizikalnih zakona.

## Datoteke
`observer_engine.py`, `benchmark_observer.py`, `observer_panel.json`, `observer_policy.json`, `observer_results.json`, `observer_run.log`, `observer_initial_run.log`, `observer_source_sha256.txt`, `observer_cli.log`. Prethodna jezgra i simulacije sačuvane. Katalog nepoznatoga dopunjen je jednom eksplicitnom stavkom; to nije autonomna baza znanja. Sljedeći korak: transport tetrada, kauzalna memorija i dinamika s povratnim djelovanjem.
