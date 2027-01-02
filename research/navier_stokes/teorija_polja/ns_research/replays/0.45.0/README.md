# CORE 0.45 · arhiva potpisanih mjerenja

[Rezultat i pokretanje](../../CONCENTRATION.md) · [Analitički izvod](../../CONCENTRATION_PROOF.md) · [Grafovi](geometry.html) · [CSV](geometry.csv) · [Registar](registry.json) · [Audit](audit.json)

Otvorite preuzeti HTML lokalno. Grafovi i tablica koriste ugrađene podatke bez pristupa mreži. U CSV-u prazno polje znači da na tom međučvoru nije izveden skuplji izračun punog RHS-a.

## Neovisna provjera sažetog paketa

Python 3.12, NumPy 2.3.5, SciPy 1.17.0 i SymPy 1.14.0. Za test s izravnim izvodima i ponovnim pokretanjem trebaju g++, OpenMP te dvostruka preciznost FFTW s podrškom za niti. Iz korijena paketa ili repozitorija pokrenite

```sh
set -eu
ns=research/navier_stokes/teorija_polja/ns_research
d="$ns/replays/0.45.0"
tmp=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
python3 -B "$ns/concentration_certificate.py" "$tmp/constant.json"
python3 -B "$ns/concentration_audit.py" "$d" "$tmp/check.json"
python3 -B "$ns/concentration_report.py" "$d" "$tmp"
python3 -B "$ns/test_concentration.py" -v
```

Audit ne uvozi numerički solver. Iznova provjerava polinome, norme i konstante, pripadnost stanja, tenzorske kontrakcije, potpisane izvode, integrale, kontrole iz oba dokumenta i vremenska poravnanja. Potpunu evoluciju pokreće zaseban profil. Analitički dio koristi eksplicitno navedene premise. Nema automatskog certifikata globalne regularnosti.

## Čitanje rezultata

- Svaki `N<n>x<k>.json.gz` sadrži jednu n³ putanju s dt = .005/k, oba uzastopna prva dosega i sve redovne čvorove u razmaku .025. Slijed polja i materijalnih položaja identificira se preko `field_sha`.
- `rows.clock` bilježi C, C₂, K, H, χ, η, F, Kᵤ, A, E, Z, sve tri materijalne zone, dijadske mase i rep P. `rows.shape` daje Hₐ i H_geom. `rows.signed` čuva oba predznaka srednje svojstvene vrijednosti, b, w, w*, W i omjer φ/B_dd.
- `rows.full` sadrži prostorno proširenu kvadraturu pune jednadžbe, sve zadržane i križne tenzorske članove izvoda i usporedni projicirani RHS. `rates` navodi deformaciju, rotaciju, tlak, viskoznost, transport i odvojeni ukupni projicirani izvod. `cov` navodi deformaciju, rotaciju, tlak, viskozni izvor i zasebni difuzijski član. Na 64³ i 96³ postoje i lokalna četiri pojasa s križnim članovima iz interpolacije.
- `table` je zajednički sat svih mreža. `precise` je zasebna usporedba na 64³ i 96³ uz proširenu kvadraturu na svakom čvoru. `rows.sixth` i `rows.jerk` prate početno stanje i oba rekorda na tim mrežama s osnovnim korakom. `rows.pad160` i `rows.shape125/160` su provjere prostorne integracije istih polja 96³.
- `gross` i `square` rekonstruiraju ν² log 2 svojom razlikom. `action_endpoint` i `action_increment` dijele jedan integral FC dμ. `action_check` ga procjenjuje analitičkom derivacijom i parcijalnom integracijom. `positive_envelope` je trapezna dijagnostika za pozitivni dio, bez rigorozne kvadraturne ograde.
- `counter.json` sadrži kvadraturu vodećih koeficijenata protutesta. `nemesis.json` sadrži početne parametre i povijesti faznih kontrola. `constant.json` bilježi provjerene racionalne rubove.
- Identične početne čestice su iz izvornog arhiva `DRNAS_dijadska_globalna_akcija.zip.part*`, spojenog i provjerenog u memoriji. Zona A odgovara početnoj kocki stranice .8, B ljusci do stranice 2.4, C ostatku periodičke kutije. Ovo su stratificirane oznake, različite od kontinuiranih težina u izdanju 0.44.

## Izvorna polja

Veći zasebni ZIP-ovi sadrže sve izlazne kontrolne čvorove pojedinih putanja, uključujući sve položaje čestica. Izostavljene su isključivo točne nule izvan zadržanog Fourierova reza. Raspakiravanje provjerava SHA-256 izvornog nekraćenog stanja. Za vraćanje iz preuzetih datoteka upotrijebite

```sh
core=runtime/core/integration/fluid3d/concentration
python3 -B "$core/archive.py" unpack pokusi/ns-research/concentration controls/N*x*.zip
```

Pokretač može nastaviti iz takvih stanja ili iz praznog direktorija. Zaustavljeni RK4 nastavlja od zadnjeg cjelovitog čvora. Ako promijenite istraživački kod, odaberite novi izlazni direktorij. Stari rezultati ostaju vezani uz izvorne izvode.

## Izvori obnove

`rows.pressure` sprema izotropni i devijatorski doprinos u η′ na svakom čvoru s punim izvodima. Njihov zbroj već je sadržan u `rates`. `rows.renewal` na 64³ i 96³ sadrži Gramovu matricu, koeficijente optimalne promjene amplitude i translacije te L². `table` uz svaku vremensku kvadraturu tih kontrola sadrži i `renewal` s A, B, D, J te korekcijom i procjenom gornje ograde. U CSV-u su objavljeni i zonski potpisani doprinosi η s ostatkom čestične kvadrature.
