# DRNAS-GENESIS

**Autonomni istraživački automat za računalnu matematiku i teorijsku fiziku.**

Projekt Frane Drnas · DRNAS Scientific Library

> Maksimalna sloboda istraživanja, maksimalna strogost prihvaćanja rezultata.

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

## Verzije i migracija

Migracija izvornog koda je u tijeku. Ovaj repozitorij trenutačno sadrži uvod i početni primjer YM55; primjer ovisi o ostatku GENESIS paketa. Cjeloviti izvorni paket pripremljen je zasebno za Git uvoz.

| Verzija | Namjena |
|---|---|
| GENESIS 0.41.0 | Referentna samostalna verzija |
| INTEGRATED 0.41.0 | Kumulativna integracijska zakrpa na bazu 0.32.0 ili 0.35.0 |
| 0.42.0 AR01 | Eksperimentalni prototip autonomne strategije, još nije integrirana stabilna nadogradnja |

Planirane mape: `genesis/`, `integration/`, `experimental/`, `research/`, `docs/`. Pratiti [upute za migraciju](MIGRATION.md). Razgovorni LLM, frontend i produkcijski API zahtijevaju zasebnu implementaciju. Ne tvrdi se da je riješen Yang–Millsov milenijski problem niti da je sustav neograničeno autonoman.

Povezani projekti: [DRNAS-SAT](https://github.com/Frane12/DRNAS-SAT) · [AndroidGameTest](https://github.com/Frane12/AndroidGameTest).

## English summary

DRNAS-GENESIS is a research prototype that combines structural reasoning, mathematical candidate generation, counterexample search, certificate checking and reusable proof memory. It distinguishes certified claims about formal models from numerical evidence and physical validation. The project is under active development; the full source migration is not yet complete.
