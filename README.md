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
    C --> D[MATHPHY DISCOVERY 01–04]
    D --> Q[Istraživački kandidati i lokalna egzaktna provjera]
    Q --> R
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
| MATHPHY DISCOVERY | Temeljna istraživačka sposobnost CORE-a: rekonstrukcija invarijanti, adaptivna relacijska memorija, konstrukcija operatora i Liejevih algebri; bez CDCL fallbacka |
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

Izdanje 0.41.5 prima formalizirane zadatke iz SAT-a, matematike i fizike kroz `drnas.py`. Autonomni način odabire podržane strategije unutar zajedničkog roka. Istraživačka kampanja generira pokuse, predlaže idući zadatak i ponovno provjerava odabrani rezultat. NHC provjerava certifikate nad izvornim ulazom.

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

## CORE MATHPHY DISCOVERY 01–04

Discovery je zajednička istraživačka ruta u autonomnom CORE-u, ne poseban solver ili zamjena za NHC. Formalni ulaz je `kind: autonomous`, s problemom `kind: symbolic_research`. Podržava egzaktne racionalne polinomske ODE-ove, ograničene baze invarijanti i diferencijalnih operatora, te provjeru zatvorenosti i Jacobijeva identiteta. Podrijetlo metodologije: DRNAS-SAT UNIFIED3 i ATLAS24.

```sh
python3 drnas.py --file runtime/developer_kit/examples/mathphy_discovery01.json --seconds 60
python3 drnas.py --file runtime/developer_kit/examples/mathphy_discovery03.json --seconds 60
python3 drnas.py --file runtime/developer_kit/examples/mathphy_discovery04.json --seconds 60
```

Lokalna egzaktna provjera ne zamjenjuje neovisnu NHC certifikaciju: rezultati ostaju `RESEARCH_ONLY`, bez trajnog upisa dokaznog znanja ili tvrdnji o empirijskoj fizici. Neuspjeh pretrage je `UNKNOWN` unutar zadanih granica. Trenutna implementacija je Python/SymPy.

DISCOVERY-X, integriran u 0.41.5, zadržava zasebne certificirane rute. AUTO-05 proširuje istraživačku selekciju na polinomske ODE-ove i konačne kvantne Hamiltonijane; EVAP-01 je istraživački benchmark, ne samostalni projektant.

## English summary

DRNAS-GENESIS combines structural reasoning, candidate generation, counterexample search, certificate checking and reusable proof memory. The local task controller runs bounded portfolios of supported SAT, mathematics and physics modules with scoped NHC certificates.
