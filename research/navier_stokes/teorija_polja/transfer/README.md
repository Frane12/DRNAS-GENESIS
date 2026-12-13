# DRNAS · Prijenos energije između skala

[Matematički nalaz i svih pet radova](../findings/FIELD-TRANSFER01.md) · [Manifest](../evidence/FIELD-TRANSFER01/manifest.json) · [Registar relacija](../evidence/FIELD-TRANSFER01/relations.json)

Naredbe se pokreću iz korijena DRNAS-GENESIS. Potrebni su Python 3.12, NumPy 2.3.5 i SciPy 1.17.0 iz postojećeg okruženja. Za ove dvije naredbe nije potreban izvorni SAT solver. Provjere rade i bez mreže.

```sh
python3 drnas.py --fluid-transfer all --seconds 180
python3 drnas.py --fluid-transfer turn
python3 drnas.py --fluid-forecast research/navier_stokes/teorija_polja/transfer/density.json
python3 drnas.py --fluid-forecast research/navier_stokes/teorija_polja/transfer/shear.json --seconds 180
python3 migration/check_fluid_transfer.py -v
```

## Što radi provjera

`--fluid-transfer` prima `phase`, `density`, `turn`, `symmetry`, `shear` ili `all`. Provjerava SHA-256 manifesta, odabranog PDF-a i arhiva. Tek tada u zasebnoj privremenoj mapi izvodi izvorni provjerni program. Ovaj postupak ponavlja racionalne izračune i kontrolira spremljene putanje. Za svježe integracije ili ponovno računanje C++ tablica slijedite README iz pojedinog ZIP-a. Provjera čuva izvorne bajtove.

`--out` određuje nadređenu izlaznu mapu, zadano `runs`. Svaki valjani zahtjev dobiva zasebnu mapu `transfer-…` sa sažetkom `result.json` i dnevnikom za svaki izvedeni modul. Prognoze dodaju `forecast.json`. Rok `--seconds` dijeli se među modulima, do 600 s. Izlazni kod 0 označava uspješnu provjeru ili izračun. Status ostaje `RESEARCH_ONLY`, bez tvrdnje o općoj regularnosti, upisa u dokaznu memoriju ili neovisnog NHC prihvata. Parametar `--memory` se odbija.

## Dvije prognoze na propisanim početnim poljima

Sve su veličine bezdimenzijske. Obje prognoze koriste neforsirane periodičke jednadžbe, ν = 0,01 i oštri rez |k| ≥ 4. Promatraju različite veličine. JSON smije sadržavati samo polja prikazana u pripadnom primjeru.

**Gustoća** računa trenutačni prijenos Π₄. [Primjer ulaza](density.json) koristi moment C = −3 cos φ. Dopušteno je −3 ≤ C ≤ 3, ε ∈ {0,15, 1, 2} i 0 ≤ t ≤ 0,08. Početno je polje (2 sin y, ε cos z, 2 cos(3x+y) + cos(3x+3y+φ)). Rezultat sadrži Taylorove aproksimacije reda 1, 3 i 5 po vremenu iz racionalnih koeficijenata. Nema zajamčenog predznaka blizu nule.

**Smicanje** računa neto snagu dH₄/dt = Π₄ − D₄. [Primjer ulaza](shear.json) je namjerno blizu obrata. Za X = 3x, Y = 3y, Z = 3z, polje je

```text
u₀ = (18σ cos Y, ε sin Z, √2 [cos X cos(4Y) + cos(X − δ) cos(nY)]).
```

- `mode` je cijeli n, 1 ili 3. `sigma` je cijeli σ, −1 ili 1.
- `angle_deg` je δ od −360 do 360 stupnjeva. `epsilon` je ε od 0 do 0,30. To su granice ulaza, bez garancije točnosti za svaku kombinaciju.
- Izgradnja iz početnog polja koristi M, poznate valne brojeve i amplitude. Koeficijenti se računaju u deset vektorskih polja nad X, Y na mreži 28 × 96 kroz 512 koraka RK4. Nema učitavanja referentnih DNS putanja u prognozu.
- Sažetak daje C₈, G₁, G₃, M i rezultate po potencijama **amplitude** ε pri t = 0,12. U `forecast.json` spremljeno je svih 513 trenutaka od 0 do 0,16. Oznaka `order4_6_disagree_positive` uspoređuje odluke F > 0. Slaganje dvaju redova samo po sebi ne jamči točnost.

U graničnom primjeru četvrti red daje oko −4,55 × 10⁻⁷, a šesti +3,25 × 10⁻⁷. Gušća izravna 3D integracija daje +3,245 × 10⁻⁷. Zadržite sve redove pri usporedbi.
