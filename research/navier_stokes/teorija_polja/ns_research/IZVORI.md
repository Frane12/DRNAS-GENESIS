# Izvori, revizije i izmjene

Ovo je zaseban paket za istraživanje Navier–Stokesovih jednadžbi. Izvršne datoteke grade se lokalno. Izvorni projekti i njihova povijest ostaju na svojim mjestima. Za povezivanje je uzet podskup potrebnih datoteka.

## DRNAS CORE i DRNAS SAT

- [Razvojna osnova CORE](https://github.com/Frane12/DRNAS-SAT/tree/9bed67436e462e66e4fbade406ba1376186c2655/core) uz tri uzastopne zakrpe 01-xor-separator, 02-xor-auto i 03-dense iz DRNAS_CORE_GF2_0_1_4.zip. SHA-256 arhive je e3d5b7f357af53b79c2efe6cd02aacd1c6005c8c96faa5262cde06f35ff812e8.
- Ugrađene jezgre iz [kanonske grane](https://github.com/Frane12/DRNAS-SAT/tree/012315d0a62443667aad69fe0dd42c72dd375630/core/vendor) provjerene su prema aktivnim izvornim otiscima u vendor/core/provenance.json. Koristi se 0.1.4-dense.1 u zadanom načinu za CNF, s vanjskom provjerom i bez CDCL-a. Eksperimentalni xor-combined se ne nameće upitima. Paket ne uključuje sve ovisnosti opcionalne ne-CNF izgradnje. Koristi CNF_ONLY=1 kako to čini stroj.py.
- DRNAS_SAT16_BDD_PathVolume_2026-11-23.zip, SHA-256 5a9d26df60753d6080c97055996ecc997c1254e862d5720fe70734f4f580f134. Uključeni su čitanje CNF-a i Hornova dopuna, ekstrakcija BDD-a, propagacija i brojanje lokalnih putova.

## GENESIS i NEMESIS

- DRNAS_GENESIS_0.41.1_STRUCTURE.zip, SHA-256 072255cc0c80b17b23c659442bc52f10590951b12b1e16a4175ad6193a4ff6a8. Uključeni su izvorni genesis.py s tragačem diferencijalnih relacija, nemesis.py, reasoning_engine.py, univerzalni pomoćni modul i provjeritelji NHC za korištenu rutu. Unutarnje oznake verzija pripadaju pojedinim modulima.
- DRNAS_NEMESIS_Navier_Stokes_3D.zip, SHA-256 29895dbf863f5d4dc86899414ca3f0f234af553c42d2a822dbefcaca069bce73. Preuzet je modul ns3d.py za usporednu numeričku evoluciju.

## CAPTURE i istraživački kontekst

- [DRNAS-GENESIS, CAPTURE06, 08 i 10](https://github.com/Frane12/DRNAS-GENESIS/tree/1e2713a19bd926305da86dd1d30847c322ed452b/research/navier_stokes/teorija_polja). U CAPTURE06 dodano je polje jet s parametrom witness_d bez prešutne normalizacije. Fourierovi indeksi za masku zaokruženi su na cijele brojeve. Izvorni SHA-256 prije izmjene bio je fc7d2f53b442c5738a70ffb92b1119f5408b7fc326ef4dbb67847d987c434eb5. CAPTURE08 i 10 zadržavaju izvorne promatrače.
- [Bilješka o zapreci za ogradu samo iz energije](https://github.com/Frane12/DRNAS-GENESIS/commit/081949dd6be125285278a02eb17361e3816ca9c1) motivira ispitivanje vremenskog niza rekorda za iste podatke. Ovdje se zasebno proučava periodički problem.

Datoteke u korijenu povezuju module, izračunavaju početne derivacije, kodiraju konačne upite, provjeravaju polinomski rezidual i pripremaju izvještaj. Manifest bilježi otiske stvarno upotrijebljenih izvornih datoteka. Upute i bilješke u vendor pripadaju izvornim projektima. Za ovaj sustav mjerodavne su upute u korijenskom README.md.
