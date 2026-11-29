# DRNAS GENESIS 0.3.0 — adaptivni istraživački raspoređivač

Izvršni lokalni prototip, nastavak GENESIS 0.2.0; nije integriran u GitHub ili native CORE. Prima strukturirane homogene linearne relacije s konstantnim racionalnim koeficijentima i komutirajućim derivacijama, ili afine GF(2) relacije. Ne prima prirodni jezik i ne bira fizikalne zakone iz općeg kataloga. Ne provjerava fizikalne dimenzije ni opću valjanost fizičkih hipoteza.

## Naredbe

```sh
python -m pip install -r requirements.txt
python run_genesis.py example.json --seconds 60 --budget 10000 > certificate.json
python audit.py example.json certificate.json
python benchmark_adaptive.py
```

`example.json` opisuje q_t-v=0 i 3v_t+2v+5q=0. Cilj je `q`. Izvedeni rezultat je 3q_tt+2q_t+5q=0, sa zasebno provjerenim dokaznim tragom. `rows` sadrži relacije, svaka se sastoji od članova `[polje, red_t, red_x, koeficijent]`. `target` određuje dopuštene preostale varijable; `axes` je popis osi (0 vrijeme, 1 prostor), `mod` je 0 ili 2, `max_order` najviši red derivacije. Koeficijenti su cijeli brojevi ili racionalni nizovi, npr. `"3/7"`. Za GF(2) koristi `axes: []`; `1` je konstanta. CLI ograničava broj redova i članova na 32, maksimalni red na 6, sekunde na 3600. `--seconds` je unutarnji monotoni budžet, provjeren između operacija, ne jamstvo tvrdog roka; za zahtjevne ulaze koristi vanjski timeout i memorijsko ograničenje.

## Što je novo

Jedna zajednička baza relacija i redovi kandidatskih operacija C (eliminacija), A (usklađivanje derivacija i eliminacija) i D (deriviranje). Pri promjeni operatora međurezultati ostaju dostupni. Prioritet ovisi o očekivanom broju preostalih pomoćnih polja, cijeni usklađivanja, veličini relacija i malom bonusu za opaženu produktivnost te prioritetu iz politike 0.2. Bilježi broj pokušaja i produktivnih pokušaja, promjene operatora, veličinu baze i poboljšanja. Dokazi su izvorni tragovi D/C i neovisno se ponavljaju simboličkim auditorom. Politika 0.2 je zamrznuta; nova statistika vrijedi unutar pojedinog zadatka, ne zapisuje se trajno između zadataka. Operator A, kriteriji i prioriteti unaprijed su programirani; nije otkriven novi primitivni operator. Granica baze 160 (može je prijeći u posljednjoj seriji) i proračunski budžet mogu vratiti UNKNOWN. Nema CDCL-a. Nema tvrdnje o potpunosti.

## Rezultati

`benchmark_adaptive.py` generira 48 sintetičkih lanaca s 2–6 veza, različitim koeficijentima, imenima, derivacijskim osima, ometajućim nepovezanim relacijama i permutacijama. Očekivana relacija nije dostavljena pretrazi. Isti ulazi i ograničenje 3000 koraka/5 s u svakom pristupu. Rotiran redoslijed pristupa. Svi su izveli točno očekivane relacije.

| Pristup | Točno | Koraci |
|---|---:|---:|
| Obična pretraga | 48/48 | 9622 |
| Fiksno A | 48/48 | 2410 |
| GENESIS 0.2 | 48/48 | 8925 |
| Zajednička statična agenda | 48/48 | 1285 |
| GENESIS 0.3 adaptivna agenda | 48/48 | 1285 |

Broj instrumentiranih koraka nije broj svih stvarnih operacija. Mjeri pokušaje u originalnoj jezgri i novu agendu, ne sve troškove sortiranja ili simboličke provjere. Ovdje je statična agenda jednako dobra kao adaptivna; rezultat potvrđuje korist nove zajedničke pretrage na ovom panelu, ne korist adaptivnog bonusa. Vremena su jednokratna i nisu dokaz stabilnog ubrzanja. Panel je nov u odnosu na 0.2, ali generator je dizajniran uz prototip, nije neovisno zamrznut blind holdout. Posljednji ponovljeni test uključuje korekciju brojanja produktivnih akcija. `results.json` ima hashove izvora, sjemenku, sve ulaze, dokaze i statistike; `run.log` sažetak. Kontrole: nepovezane relacije UNKNOWN, iscrpljenje budžeta UNKNOWN, lažni dokaz REJECTED. Samostalni CLI certifikat `certificate.json` auditiran VERIFIED.

Sljedeće: širi nelinearni i dimenzijski tipovi, trajna statistika s odvojenom kalibracijom, adapteri prema native CORE i ATLAS te ograničeni katalog deklariranih fizikalnih zakona; sučelje koje prevodi prirodni jezik u provjerljiv strukturirani zadatak.
