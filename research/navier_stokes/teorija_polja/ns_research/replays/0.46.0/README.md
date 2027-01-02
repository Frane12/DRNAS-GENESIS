# Arhiva SIGNED_REGENERATION_1

[Rezultati](../../REGENERATION.md) · [Izvodi](../../REGENERATION_PROOF.md) · [Grafovi](regeneration.html) · [Čvorovi](regeneration.csv) · [Križni članovi](work.json)

Iz korijena izvora ili raspakiranog prenosivog paketa pokrenite

```bash
ns=research/navier_stokes/teorija_polja/ns_research
arc="$ns/replays/0.46.0"
mkdir -p kontrola
python3 -B "$ns/regeneration_audit.py" "$arc" kontrola/audit.json
python3 -B "$ns/regeneration_report.py" "$arc" kontrola
```

- `registry.json` sadrži sažetke SHA-256 izvora i podataka. Datoteke `N96x2` znače 96³, dt = 0,005/2. Na 64³ i 96³ mjeri se od početka do 16 Z₀, na 160³ od 0,375 do 8 Z₀, uz izvorni prefiks od nule. N160x4 koristi drugi rekord N160x2 i ima samo dva kasna očitanja na 0,600 i kod 8 Z₀. Za njega se ne prikazuje cijela dionica.
- `*.json.gz` sadrže čvorove u `book.nodes`, dodatne korake na 96³ u `book.dense` i provjere interpolacije i prostorne kvadrature u `book.extra`. Svaki čvor uključuje hash izvornog polja s položajima, H, H′, E, rep i momente. U `moments` prvi redak je Z, I, N, 0. Slijede derivacije po deformaciji, rotaciji, tlaku, viskoznosti i na kraju izravni projicirani izvod. Četvrti stupac daje promjenu χ. U `local` su tri stupca bez χ. Posljednji redak tamo je materijalni izvod uz interpolaciju. `derived` sadrži šest potpisanih izvora redom iz registra, uz razliku kvadrature oznaka i polja.
- U `*.npz` ključ `local_sha` povezuje čvor s poljem oblika (6,2,2048) za B od 0,375 do trećeg rekorda. Stupci su i, m i odgovarajuće derivacije. SHA se odnosi na puni izvorni NPY svih oznaka prije izdvajanja B. Registar provjerava identičnost cijele NPZ datoteke. Indeksi i težine su u izvornom `nemesis_refine/labels.npz` u podijeljenom arhivu dyadic_escape_energy_clock. Za ponovno očitanje svih zona koriste se sirova polja.
- `steps` za nastavak i `substeps` za gušće očitanje navode početak koraka, h, E prije i nakon, te gubitak integriran iz četiri RK stadija. `ledger` čuva trapez i Simpsonovu procjenu. `lag` čuva linearnu rekonstrukciju po energiji, šest izvora, vremenski ostatak i tri prozora. `opposition` je potpisano poništavanje između tlaka i preostalih fizičkih članova izraženo kao nenegativna razlika pozitivnih dijelova. `without_pressure` je parcijalni zbroj na istoj putanji. `ratio_always_decreases` ispituje prosječni Q po dμ na R2 i R3 kad postoje obje dionice.
- `work.json` sadrži razdiobu ΔQ u `turn`, matrice 7 × 7 u `windows` i provjere skupina u `rotation`. Prve četiri komponente u `sources`, `shape`, `normalization` i `numerator` su deformacija, rotacija, tlak i viskoznost. U `rotation` podjela `fixed` koristi identifikatore N96x1, a `extra` podjelu osnovne mreže odgovarajuće putanje. `up` i `stays` razdvajaju početno nepozitivne prema završnom znaku, bez tvrdnje o usputnim prolascima. `partial` izostavlja samo rotaciju iz fizičkog zbroja.
- Neovisni audit provjerava bilance čvorova i prozore iz spremljenih opažanja. Račun s razlomcima tretira samo binarne E i Q kao egzaktne vrijednosti na linearnom interpolantu. Cjelovite provjere kontinuirane PDE, populacije svih čestica i svih frekvencija ostaju otvorene. Grafikoni se otvaraju lokalno nakon preuzimanja HTML-a.
