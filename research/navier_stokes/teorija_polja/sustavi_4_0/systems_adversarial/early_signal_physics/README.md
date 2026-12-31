# Provjera uzroka ranih signala

[Glavni izvještaj](../PHYSICS_FIRST_EARLY_SIGNAL_CAUSES.md) · [Slijed na Tayloru ν = 0,02](taylor.png) · [Izvanmrežni preglednik](presjeci.html)

Sve skripte u ovom direktoriju čitaju spremljene podatke ili obrađuju jednadžbu u jednom zadanom stanju. Nema vremenskog integratora. Za preglednik treba preuzeti HTML i otvoriti ga lokalno. Podaci su ugrađeni i nema mrežnih zahtjeva. Izbornik za Taylor u pregledniku odnosi se na ν = 0,004, a zone na kasno razdoblje pri ν = 0,002.

## Provjera iz repozitorija

Provjereno uz Python 3.12, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14, pandas 2.2.3 i Matplotlib 3.10.8. Iz ovog direktorija pokreni

```bash
./check.sh
```

Naredba provjerava otiske 46 izvornih CSV zapisa u `series/` i njihove pojaseve. Na 16 punih presjeka iz `fields/` ponavlja prostorne račune uključujući projekciju, neovisni oblik pune tangente, geometriju i svih 125 uređenih trojki po stanju. Na svih 753 retka tabličnih rezultata provjerava rastave, primatelje, promjene i osjetljivost na rez. Ponovno sažima sačuvane MAC matrice i vremenske zapise, ponovno izrađuje tablice, sliku i HTML. Potrebni su i izvorni susjedni direktoriji u repozitoriju ili priloženom ZIP-u. Otisci su na izvornim bajtovima. Razlike zadnjih znamenaka obrađenih brojeva između verzija biblioteka su moguće.

## Izvori

- Rani Taylor ν = 0,02 i izvorno smicanje. [Promjene predznaka](../../shift_feedback/turns/results.json), [maksimumi](../../shift_feedback/results.json), [prijenosi](../../global_exchange/results_public.json), [geometrija](../physics_gradient_geometry/results.json) i [tlačni članovi](../physics_geometry_dynamics/results.json). Očitanja 1,44 i 1,665 te granice događaja za koje nije objavljen sirovi redak prepisani su iz [izvornog dokumenta](../PHYSICS_FIRST_WHOLE_FLUID_EVENT_MECHANISM.md) i [analize skale](../PHYSICS_FIRST_COMMON_PRETURN_SEQUENCE_AND_SCALE_MECHANISM.md). Te vrijednosti su jasno odvojene u `original.json` i `original_gradient_sources.json`. Iz njih se ne generiraju polja.
- [Arhiv stvarnih periodičkih serija i definicije početnih polja](https://github.com/Frane12/DRNAS-GENESIS/tree/d043022d0e7d60abaee812dfbe17cd724509f147/research/navier_stokes/teorija_polja/sustavi_4_0/rekordi_3d/mac_18/returns). Skripta `histories.py --collect` služila je samo inicijalnoj usporedbi već postojećih izvornih zapisa s objavljenim zaokruženim tablicama i njihovu spremanju. Svaki broj provjeren je uz relativnu toleranciju 6e−14 i apsolutnu 2e−15. [Izvorni otisci](data/sources.csv) čuvaju SHA-256 sirovog CSV-a, tadašnjeg javnog gzip zapisa i binarne datoteke. Gzip u `series/` čuva puni izvorni CSV prije zaokruživanja, pa nakon raspakiravanja treba provjeriti `raw_csv_sha256`. Izvorne .bin datoteke polja dolaze iz istog zatečenog radnog arhiva. Svakom obrađenom presjeku pridruženi su vlastiti SHA-256 i provjera prema izvornim stopama u istom trenutku.
- Kasne zone. [Kanalne matrice](../spatial_zone_replay/channels_summary.json) i [svi tenzorski članovi](../spatial_zone_replay/multilevel_summary.json). Skripta `zones.py` čita izvorne JSON-ove, provjerava njihove otiske i spaja pet dijelova gustog 128³ zapisa. Uspoređuje kanale samo u identičnim vremenima, mrežama i oznakama. U gustom zapisu 65 uzoraka razmak je 0,06, za 129 uzoraka 0,03. Izvorni se koraci ne ponavljaju.
- Zasebna provjera jakog polja. Osam izvornih `history.csv` i dvije dodatne tablice istog 80³ zapisa te `geometry.json` i `geometry_high.json` iz [physics_singular_stress](../physics_singular_stress/) na `15e8f567` i `4cd148b4`. Skripta `stress.py` spaja objavljene geometrijske retke samo s egzaktno jednakim izvornim vremenima. Nema generiranja ni interpolacije dodatnih stanja.

## Ponovna obrada svih dostupnih izvornih polja

Veći zasebni paket `DRNAS_rani_signali_izvorna_polja.zip` ima 393026848 bajtova i SHA-256 `d2253e16e66ec4f18037c0700ac74fc0988f5e0a2160e5e19917300855458b48`. Sadrži 42 para .bin i .csv iz stvarnih serija i manifest. Još četiri `dt01` serije korištene su za skalarne kontrole, a njihovi izvorni CSV-ovi nalaze se u `series/`. Paket ne sadrži međupolja ranog Taylora pri ν = 0,02. Za ponovni račun svih 753+63 polja treba raspakirati veliki paket i postaviti `RAW` na njegov direktorij `records`.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
RAW=/putanja/do/records
CACHE=$(mktemp -d)
python fields.py --all "$RAW" --cache "$CACHE" --jobs 3
python moments.py "$RAW"
python geometry.py --all "$RAW"
python tangents.py --all "$RAW"
python extras.py "$RAW"
python compare.py
python windows.py --all "$RAW"
./check.sh
```

Presjek je uređeni niz kompleksnih FP64 brojeva little-endian oblika `(2K+1, 2K+1, K+1, 3)`. Prve dvije osi su $k_z,k_y$ od $-K$ do $K$, slijede nenegativni $k_x$ i komponente brzine. Normalizacija Fourierova reda je `norm="forward"`. U `fields/` svaki gzip sadrži točno jedan takav presjek. Izvorni rez je $K=\lfloor(N-1)/3\rfloor$. Nelinearnost i puni Poissonov tlak računaju se prije rezanja. Neovisna provjera koristi rotacijski oblik i Bernoullijev tlak uz oduzimanje kinetičkog člana. Za nepolinomne članove smjera provjereni su gušća kvadratura s više od $6K$ čvorova i pomak za (0,29, 0,37, 0,43) osnovne kvadraturne ćelije.

## Kako čitati tablice

U svim serijama koriste se prostorne sredine. Vrijeme i duljina u jedinicama simulacije. U sirovim serijama `P` znači proizvodnju enstrofije, `F0` do `F6` prijenose kinetičke energije. U obrađenim rezultatima `F` je proizvodnja enstrofije, `Etransfer` prijenos kinetičke energije, `p` na kraju simbola znači vremenski izvod, `NS` punu trenutnu tangentu i `K` tangentu izvornog Galerkinova reza. `B` u tablici `timeline` je $B_s$, dok je u zonskim tablicama B okolna zona.

| Datoteke u `data/` | Sadržaj |
|---|---|
| `controls`, `events`, `signals`, `relative` | Koraci, rep, sve razlučene promjene znaka na izvornim uzorcima, praćenje do preokreta ili zadnjeg uzorka |
| `fields`, `geometry`, `tangents`, `timeline` | Puni prostorni izračuni, odvojena projekcija i korekcija reza, intenzitet i skala vrtložnosti, oba tlačna doprinosa |
| `material`, `rate_changes` | Sastav proizvodnje iz intenziteta, orijentacije i deformacije te potpisane promjene među uzorcima |
| `all_intervals`, `field_events`, `field_changes` | Susjedni puni presjeci, prethodni par, prijelazi i njihove razlike |
| `ordered.csv.gz`, `moments`, `recipients` | Primatelj r, pojas p koji prenosi, prenošeni pojas q, tri člana izvoda, difuzija i neto stopa po primatelju |
| `quadrature`, `other_quadrature`, `window_quadrature`, `other_fields` | Kvadraturne i dodatne kontrole preostalih konfiguracija |
| `channels`, `tensor_totals`, `zone_events`, `zone_changes`, `zone_integrals` | MAC izvor, primatelj, križni članovi, gibanje oznake, kinetički tlačni tok i krajnja pohrana |
| `stress`, `stress_events`, `stress_geometry`, `stress_feedback` | Zasebne guste povijesti jakog polja i podudarni geometrijski čvorovi |
| `checks.json`, `window_checks.json` | Najveća odstupanja, uspješni i neuspješni prijenosi predznaka na punu tangentu |

`residual_rms` je RMS spektralno izostavljenog dijela pune sile u $\mathsf L/\mathsf T^2$ na istom polinomu. Ne mjeri vremensku pogrešku putanje. `poisson_rms` i `trace_rms` su defekti jednadžbe tlaka. `err_Tp_quad` mjeri neslaganje izravnog i materijalnog izvoda pri kvadraturi poprečnog člana. Predznaci se ne prenose iz jedne putanje u drugu. Nedostajući uzorak ostaje nedostajući.
