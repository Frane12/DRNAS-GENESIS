# DRNAS · Kritični moment i zajednički tlačni račun

Nastavak [ee461687](https://github.com/Frane12/DRNAS-GENESIS/commit/ee461687f63587959fecfe2895e49e089a764830) od 31. prosinca 2026.

Datoteka `p3.tex` sadrži cijeli analitički izvod na ℝ³. Numerička kontrola je zasebna, na periodičkom 2D3C polju s istim fiksnim terminalom T = 1. Konačan broj kontrola ne dokazuje regularnost proizvoljnih početnih podataka.

[Sažetak i kriterij](../MIDDLE_CORE_P3_LARGE_DATA_AND_GRAM.md) · [PDF](DRNAS_p3_velika_klasa_i_Gram.pdf) · [ZIP za reprodukciju](DRNAS_p3_velika_klasa_provjere.zip) · [Rezultati](convergence.csv)

## Brza provjera

Iz ove mape ili raspakiranog ZIP-a pokreni `python check.py`. Dovoljan je Python 3 sa standardnom bibliotekom. Skripta čita priložene uzorke, sastavlja Simpsonove sume, provjerava bilance, rangove, stabilnost odabranih pragova SVD-a i uspoređuje diskretizacije. Piše `convergence.csv`. Udio 1 označava 100 %. Pokreni bez opcije -O.

## Ponovni izračun

Provjereno s Pythonom 3.12, NumPyjem 2.3.5, SciPyjem 1.17.0, SymPyjem 1.14.0 i mpmathom 1.3.0. U aktivnom okruženju s tim paketima pokreni iz iste mape. Svaki izračun obnavlja svoj JSON.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python certificate.py
python block.py 8 200 20 65
python block.py 8 200 40 97
python block.py 12 400 20 97
python block.py 12 400 40 145
python block.py 12 400 80 145
python block.py 12 800 160 161
python block.py 12 1600 320 161
python block.py 16 800 160 193
python block.py 12 400 80 145 --adapt
python block.py 12 800 160 161 --adapt
python check.py
```

- `certificate.py` simbolički provjerava dovršavanje kvadrata, identitet za svojstvene vrijednosti, toplinski vrtlog, gradijentni dio i Gaussove integrale. Intervalna aritmetika provjerava konstante i pet primjera. To nije formalna verifikacija kontinuumskog dokaza.
- Argumenti `block.py K N I M` redom su Fourierov odsječak po koordinati, broj RK4 koraka, broj Simpsonovih podintervala i broj prostornih čvorova po koordinati. Račun čuva punu matricu pasivnog propagatora u odsječku. Za najveće postavke koristi više memorije i vremena.
- `block_*.json` sadrži `rows` sa svim presjecima i `summary` za cijeli interval. `summary.poly` računa neponderirani obuhvat. `summary.weighted.poly` koristi F/ν za testove u Gramu i ν/F za silu. U oba slučaja radi se o udjelu kvadrata norme. `--adapt` dodatno mijenja koeficijente u (ν/F) Pₖ(2t−1) u istoj ponderiranoj normi. Rezultati su u `adjusted_*.json`.
- Istih 49 testova čine dvije sonde p4 i 47 monoma stupnjeva 4, 6 i 8 s parnim eksponentom uz treću komponentu i pozitivnim ukupnim horizontalnim stupnjem. `block51` dodaje središnju i relativnu p3 sondu. Kod zadržava stvarni tlak, skalarni potencijal gradijentne projekcije u Fourierovu prostoru i zajednički vremenski terminal. Prostorna integracija je srednjak na torusu.
- QR kompresija djeluje na testove i silu zajedno u svakom vremenu. Nakon normalizacije redaka slijedi izravna SVD s relativnim pragovima 10⁻¹⁰ i 10⁻⁷. `work_def` provjerava isti p3 rad iz izravnog sparivanja i zbroja središnjeg i relativnog rada. `weight_pair_def` provjerava da se tlak i sve sonde recipročno skaliraju bez promjene sparivanja.
- `local_simpson` u CSV-u koristi sve presjeke, uključujući pad ranga na T. `local_midpoint` uzima neparne čvorove u sredinama dvostrukih podintervala i dijeli s odgovarajućim srednjim zbrojem akcije. Ta je usporedba važna zbog nestanka relativne sonde na terminalu. Matrične projekcije kroz cijeli blok uvijek koriste sve Simpsonove čvorove. Nijedan od tih postupaka ne daje intervalnu ogradu kontinuumske pogreške.

## Tekst i oznake

Za PDF pokreni `xelatex -halt-on-error p3.tex` dvaput. Potrebni su XeLaTeX, P052, Noto Sans i Latin Modern Math. Po potrebi prilagodi putanju do fonta P052 na početku datoteke.

U (2) je D = Dg + Dm fizička disipacija momenta p3. Rezervirani ¾D₃ ostaje netaknut. U (12) i (14) isti tlak ulazi jednom po obitelji testova. Udio obuhvata nije postotak dokaza opće regularnosti.
