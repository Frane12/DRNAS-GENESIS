# DRNAS-GENESIS

**Frane Drnas · DRNAS Scientific Library · 26. prosinca 2026.**

Kako tlak, deformacija i viskoznost utječu na rast vrtložnosti? DRNAS povezuje matematičke izvode, računalne certifikate i simulacije trodimenzijskih Navier–Stokesovih jednadžbi. CORE i NEMESIS traže i polja na kojima predloženi mehanizam kočenja zakaže.

[**Rezultati i izvori**](docs/2026-12-26/README.md) · [Registar istraživanja](docs/2026-12-26/INDEX.md) · [Certifikati i provjere](docs/2026-12-26/index-01.md) · [Teorija polja (PDF)](DRNAS_Teorija_polja_2026-12-26.pdf) · [Pokretanje NS](research/navier_stokes/teorija_polja/ns_research/README.md) · [GitHub Actions](https://github.com/Frane12/DRNAS-GENESIS/actions)

## Što smo utvrdili

**Na periodičkoj putanji P4 ortogonalni doprinos pojačava izvor. Na drugoj, ekstremnoj numeričkoj putanji djelomično ga smanjuje.** Na kraju promatranog ekstremnog segmenta reakcija poništava oko 15,06 % člana ℓP. Neto stopa ostaje pozitivna. Ta razlika objašnjava zašto pratimo predznak i ukupni učinak kroz vrijeme.

| Pitanje | Rezultat | Doseg provjere |
|---|---|---|
| Dokle je potvrđen nastavak P4? | **t = 0,1975** · 38 segmenata · 1.975 mikrointervala | [Periodički kontinuum](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51966957270) |
| Gdje znamo predznak Γ? | **Γ > 0 na 1.884 od 1.884** mikrointervala do t = 0,1884 | [Profinjena racionalna provjera](research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4-FULL1884-NOC4-POSITIVE-OUTCOME.md) |
| Koliko brzo raste relativna reakcija? | **r′ ≈ +1,216545** pri t = 0,08635 | [Galerkinov tangent na pohranjenom polju](research/DRNAS_EXTREME_RELATIVE_SECOND_TANGENT_2026-12-26.md) |
| Ostaje li predznak isti pri promjeni koraka i mreže? | J i Γ su negativni na 21, 41 i 21 uzorku triju kontrola | [N384, N384 s pola koraka i N448](research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment9/EXTREME-ALL-SPACE-TIME-POST-AUDIT-OUTCOME.md) |

![Izvorna provjera dala je 557 pozitivnih i 1327 neodlučenih intervala. Nakon profinjenja svih 1884 je pozitivno.](docs/2026-12-26/gamma.svg)

Profinjenje je suzilo ograde na istim intervalima. [Izvorna rekonstrukcija](research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/P4-FULL1884-SIGNED-FINAL-OUTCOME.md) i [profinjeni izračun](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51963971461) ostaju dostupni za usporedbu. Za posljednjih 91 mikrointerval duljeg nastavka ovdje ne tvrdimo predznak.

## Nelinearno samokočenje fluida

Na sektorima gdje je ℓP > 0 pratimo omjer **r = −⟨N,R⟩/(ℓP)**. Pozitivan r označava reakciju koja smanjuje proizvodnju. Kad je 0 < r < 1, dio proizvodnje ostaje. Negativan r označava dodatno napajanje. Lokalna bilanca uključuje i prijenos tlakom pa sam predznak jedne veličine u točki ne određuje razvoj cijelog polja.

![Tri doprinosa derivaciji relativne reakcije daju malen pozitivan zbroj.](docs/2026-12-26/tangent.svg)

[Lokalna bilanca i tok tlaka](research/DRNAS_LOCAL_INTRINSIC_FEEDBACK_2026-12-26.md) · [Izvod za r i r′](research/DRNAS_RELATIVE_ORTHOGONAL_RESPONSE_DYNAMICS_2026-12-26.md) · [Podaci triju kontrola](research/DRNAS_EXTREME_RELATIVE_HISTORY_2026-12-26.json) · [Računska provjera](docs/2026-12-26/verify.py)

## Što ostaje otvoreno

**Globalna regularnost na ℝ³ ostaje otvorena.** Za jednu proizvoljnu glatku početnu konfiguraciju i pozitivnu viskoznost treba uniformno ograničiti kumulativni potpisani ostatak kroz sve epizode rasta. Rezultati za konačno vrijeme na torusu i diskretne simulacije imaju zaseban doseg. U zajedničkoj bilanci isti viskozni doprinos smije se upotrijebiti samo jednom.

[Radni rukopis](research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/DRNAS-COMPLETE-PHYSICAL-REGULARITY-WORKING-MANUSCRIPT.md) · [Ovisnosti dokaza](research/DRNAS_PROOF_DEPENDENCY_GRAPH_2026-12-26.md) · [Strojno čitljiv popis tvrdnji](research/DRNAS_PROOF_DEPENDENCY_GRAPH_2026-12-26.json) · [Potpisana dinamika (PDF)](research/navier_stokes/reports/DRNAS-SIGNED-DYNAMICS-2026-12-25.pdf)

## Publikacije i istraživački moduli

[DRNAS NS 1.0](research/navier_stokes/teorija_polja/ns_research/README.md) povezuje CORE, SAT, GENESIS, NEMESIS i CAPTURE. Za periodičku kampanju koristi `python3 drnas.py --ns-research autonomous`. [DRAGON-EYE01](research/dragon-eye01/README.md) zasebno istražuje stratifikaciju u Boussinesqovu modelu.

**[Spectral Energy Transfer at Enstrophy Doublings — preprint na engleskom (PDF, 12 str.)](research/navier_stokes/spectral-records/DRNAS_Spectral_Transfer.pdf)** · [LaTeX, dokazi, podaci i ponovljive provjere](research/navier_stokes/spectral-records)

Rad razmatra prijenos energije pri udvostručenju enstrofije na ℝ³. Za svaki dovoljno kasni indeks mogu se odabrati glatki početni podaci s velikim prijenosom unutar pojasa [K/2, 2K]. Ostaje otvoreno može li jedna putanja ostvariti beskonačan niz u konačnom vremenu. Rukopis još nije recenziran.

**[Teorija polja fluida 3.0 — glavni dokument (PDF, 120 stranica)](research/navier_stokes/teorija_polja/DRNAS_Teorija_polja_fluida_3_0.pdf)**

Za jedan glatki periodički početni uvjet izvodimo kada se rast energije u pojasu frekvencija mora vratiti. U 43 numeričke konfiguracije ispitujemo prijenos energije, utjecaj mreže i pouzdanost kratkoročnih prognoza. Opća globalna regularnost ostaje otvorena.

[Središte teorije](research/navier_stokes/teorija_polja/README.md) · [Nalazi i ograničenja 3.0](research/navier_stokes/teorija_polja/findings/FIELD-3-0.md) · [Kontrolna točka](research/navier_stokes/teorija_polja/STATUS.md)

**[Prijenos energije između skala](research/navier_stokes/teorija_polja/findings/FIELD-TRANSFER01.md)** · Pet istraživačkih dodataka, negativne kontrole i [dvije prognoze iz početnog stanja](research/navier_stokes/teorija_polja/transfer/README.md). Provjera iz repozitorija pokreće se s `python3 drnas.py --fluid-transfer all --seconds 180`.

[Sinteza 2.9 (PDF)](research/navier_stokes/teorija_polja/DRNAS_Sinteza_2_9_EXIT04.pdf) · [Sinteza 2.8 (PDF)](research/navier_stokes/teorija_polja/DRNAS_Sinteza_2_8_predikcije_3DNS.pdf) · [Raniji pokusi, kôd i sirovi podaci uz 2.8](research/navier_stokes/teorija_polja/DRNAS_3DNS_pokusi_i_podaci.zip) · [Polazna sinteza 2.6](research/navier_stokes/teorija_polja/DRNAS_Objedinjena_sinteza_teorije_fluida_2_6.pdf)

[Prateći registar dopune 2.7 — provjerene relacije, ACTIVE17/18 i ograničenja](research/navier_stokes/teorija_polja/DOPUNA_2_7_REGISTAR.md)

## Kako DRNAS provjerava rezultate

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

The periodic P4 continuation reaches t = 0.1975 across 1,975 microintervals. A separate signed refinement proves positive Γ on the first 1,884. On a different Galerkin trajectory, the relative reaction increases while net production remains positive. Global regularity on ℝ³ remains open.

DRNAS-GENESIS combines structural reasoning, candidate generation, counterexample search, certificate checking and reusable proof memory. The local task controller runs bounded portfolios of supported SAT, mathematics and physics modules with scoped NHC certificates.
