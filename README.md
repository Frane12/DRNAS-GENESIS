# DRNAS-GENESIS

[**DRNAS NS 1.0**](research/navier_stokes/teorija_polja/ns_research/README.md) povezuje CORE, SAT, GENESIS, NEMESIS i CAPTURE. Pokreni `python3 drnas.py --ns-research autonomous` za periodičku 3D kampanju s provjerom rezultata i odvojenom istraživačkom memorijom. Opća regularnost ostaje otvorena.

**Autonomni istraživački automat za računalnu matematiku i teorijsku fiziku.**

Projekt Frane Drnas · DRNAS Scientific Library

> Maksimalna sloboda istraživanja, maksimalna strogost prihvaćanja rezultata.

## Prioritet istraživanja fluida

DRNAS istražuje kako deformacija, tlak i viskoznost određuju rast vrtložnosti i razmjenu energije između materijalnih područja. Svaku novu predikciju uspoređujemo s vremenskom evolucijom pune nelinearne 3D Navier–Stokesove jednadžbe na unaprijed određenim početnim poljima. Bilježimo i promašaje, horizont prognoze te osjetljivost na mrežu, vremenski korak i domenu.

**[Spectral Energy Transfer at Enstrophy Doublings — preprint na engleskom (PDF, 12 str.)](research/navier_stokes/spectral-records/DRNAS_Spectral_Transfer.pdf)** · [LaTeX, dokazi, podaci i ponovljive provjere](research/navier_stokes/spectral-records)

Rad razmatra prijenos energije pri udvostručenju enstrofije na ℝ³. Za svaki dovoljno kasni indeks mogu se odabrati glatki početni podaci s velikim prijenosom unutar pojasa [K/2, 2K]. Ostaje otvoreno može li jedna putanja ostvariti beskonačan niz u konačnom vremenu. Rukopis još nije recenziran.

**[Teorija polja fluida 3.0 — glavni dokument (PDF, 120 stranica)](research/navier_stokes/teorija_polja/DRNAS_Teorija_polja_fluida_3_0.pdf)**

Za jedan glatki periodički početni uvjet izvodimo kada se rast energije u pojasu frekvencija mora vratiti. U 43 numeričke konfiguracije ispitujemo prijenos energije, utjecaj mreže i pouzdanost kratkoročnih prognoza. Opća globalna regularnost ostaje otvorena.

[Središte teorije](research/navier_stokes/teorija_polja/README.md) · [Nalazi i ograničenja 3.0](research/navier_stokes/teorija_polja/findings/FIELD-3-0.md) · [Kontrolna točka](research/navier_stokes/teorija_polja/STATUS.md)

**[Prijenos energije između skala](research/navier_stokes/teorija_polja/findings/FIELD-TRANSFER01.md)** · Pet istraživačkih dodataka, negativne kontrole i [dvije prognoze iz početnog stanja](research/navier_stokes/teorija_polja/transfer/README.md). Provjera iz repozitorija pokreće se s `python3 drnas.py --fluid-transfer all --seconds 180`.

[Sinteza 2.9 (PDF)](research/navier_stokes/teorija_polja/DRNAS_Sinteza_2_9_EXIT04.pdf) · [Sinteza 2.8 (PDF)](research/navier_stokes/teorija_polja/DRNAS_Sinteza_2_8_predikcije_3DNS.pdf) · [Raniji pokusi, kôd i sirovi podaci uz 2.8](research/navier_stokes/teorija_polja/DRNAS_3DNS_pokusi_i_podaci.zip) · [Polazna sinteza 2.6](research/navier_stokes/teorija_polja/DRNAS_Objedinjena_sinteza_teorije_fluida_2_6.pdf)

[Prateći registar dopune 2.7 — provjerene relacije, ACTIVE17/18 i ograničenja](research/navier_stokes/teorija_polja/DOPUNA_2_7_REGISTAR.md)

## Uvod

Istraživačko pitanje postaje računalni zadatak tek kada su jasno određeni matematički objekt, domena, pretpostavke i kriterij provjere. DRNAS povezuje strukturne metode razvijene u SAT istraživanju s operatorskom matematikom, simboličkim izvodima i fizikalnim modelima. Sustav nastoji generirati kandidate, tražiti njihove slabe točke, provjeravati certifikate i sačuvati provjereno znanje za ponovnu uporabu.

Projekt je opisan u studijskom udžbeniku *Yang–Mills i istraživački automat DRNAS — CORE / GENESIS / NEMESIS* (28. studenoga 2026.). Udžbenik vodi od matrica, operatora i baždarne zakrivljenosti do rešetkastih modela, spektralnih ograda, renormalizacije i računalnih certifikata.

## Arhitektura

```mermaid
flowchart TD
    A[Formalizirani istraživački zadatak] --> R[Research Director]
    R --> C[DRNAS CORE]
    R --> G[GENESIS]
    R --> Y[YM moduli]
    R --> N[NEMESIS]
    C --> H[NHC provjera]
    G --> H
    Y --> H
    N --> H
    H --> S[Certificirana tvrdnja ili protuprimjer]
    H --> U[UNKNOWN]
    S --> M[Memory Firewall]
    M --> R
    U --> R
```

| Komponenta | Uloga |
|---|---|
| CORE | Strukturno zaključivanje i formalne metode |
| GENESIS | Generiranje kandidata, simbolički izvodi i certifikati |
| YM | Istraživanje operatora, baždarnih polja, spektara i drugih fizikalnih modela |
| NEMESIS | Aktivno traženje protuprimjera |
| NHC | Zasebna provjera registriranih tipova certifikata |
| Memory Firewall | Ponovna provjera pohranjenog znanja |
| Research Director | Odabir i nastavak podržanih istraživačkih postupaka |

## Znanstveni pristup

- Razlikujemo egzaktan dokaz, numeričku procjenu, uvjetni rezultat i otvorenu hipotezu.
- PASS potvrđuje konkretnu tvrdnju i njezin opseg; može potvrditi i protuprimjer početnoj pretpostavci.
- UNKNOWN nije dokaz neistinitosti; konačna pretraga bez svjedoka nije univerzalan dokaz.
- Certifikat za formalni model nije potvrda fizikalne stvarnosti. U Yang–Millsovoj teoriji konačne spektralne ograde nisu same po sebi dokaz kontinuumskog masenog procjepa.

## Pokretanje integriranog CORE-a

Izdanje 0.41.3 prima formalizirane zadatke iz SAT-a, matematike i fizike kroz `drnas.py`. Autonomni način odabire podržane strategije unutar zajedničkog roka. Istraživačka kampanja generira pokuse, predlaže idući zadatak i ponovno provjerava odabrani rezultat. NHC provjerava certifikate nad izvornim ulazom.

```sh
git lfs pull
python3 -m pip install -r runtime/requirements.txt
python3 runtime/verify_installation.py
python3 drnas.py --capabilities
python3 drnas.py --file runtime/developer_kit/examples/autonomous_portfolio.json --seconds 60
```

[Arhitektura, ulazi i opseg provjera](research/CORE_AUTONOMIJA.md) · [Povijest migracije](MIGRATION.md).

[Istraživačka kampanja i povezivanje asistenta](research/ISTRAZIVACKA_KAMPANJA.md).

Povezani projekti: [DRNAS-SAT](https://github.com/Frane12/DRNAS-SAT) · [AndroidGameTest](https://github.com/Frane12/AndroidGameTest).

## English summary

DRNAS-GENESIS combines structural reasoning, candidate generation, counterexample search, certificate checking and reusable proof memory. The local task controller runs bounded portfolios of supported SAT, mathematics and physics modules with scoped NHC certificates.
