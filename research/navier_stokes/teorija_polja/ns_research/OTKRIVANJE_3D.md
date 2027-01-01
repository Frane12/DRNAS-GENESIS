> Povijesni postupak iz verzije 0.41.26, commit `ada91e6`. Za aktivnu verziju i provjeru prijenosa pogledajte [Physics-First Discovery 2](PHYSICS_FIRST_DISCOVERY_2.md).

# Kako CORE bira novi pokus za 3D Navier–Stokesov sustav

**CORE 0.41.26 · DRNAS NS 1.2 · DRNAS_NS_DISCOVERY_1**

Može li jednostavan izraz iz današnjeg polja predvidjeti kako će se u sljedećem koraku promijeniti stopa rasta enstrofije? CORE bira dvije formule, traži početno polje na kojem se najviše razilaze i simulira ga. Pritom čuva znak promjene. Rast stope može se pojaviti i dok sama enstrofija opada.

Iz korijena repozitorija pokrenite jedan od [profila](README.md).

```sh
python3 drnas.py --ns-research quick --out pokusi
python3 drnas.py --ns-research autonomous --seconds 1800 --out pokusi
```

U `campaign/izvjestaj.html` pogledajte tablicu pogrešaka. U `summary.discovery` javnog izlaza i `results.json → discovery` nalaze se koeficijenti, izbor polja, opažanja i razlog zaustavljanja. `discovery_plan.json` zapisuje formule i poredak mogućih pokusa prije prve nove simulacije. Pri ponavljanju CORE ih ponovno izračunava i provjerava otisak plana, putanje i konačne rezultate. Promjena izvora ili konfiguracije razdvaja kampanje.

## Što predviđamo

Za neforsirani periodički Galerkinov sustav na T³ koristimo volumne srednjake, Z = ⟨|ω|²⟩/2, P = ⟨ω·Sω⟩, D = ν⟨|∇ω|²⟩ i Z′ = P − D. Na svakom intervalu duljine h cilj je

    Yᵢ = [(P − D)ᵢ₊₁ − (P − D)ᵢ] / [h (2Zᵢ)²].

Ulazi su poznati na lijevom rubu intervala. Na svakom sljedećem koraku model dobiva stvarno stanje. Pogreška stoga opisuje prognozu jednog koraka. Za usporedbu se čuva pogreška trenutačnog izraza Z(Hτ + 4H²)/2 = Z″/(2Z)² na lijevom rubu, pod ključem `rhs_relative_l2`. Taj izraz ne sudjeluje u izboru modela.

Neka je w = √(2Z). [Istodobna mjerenja](SIMULTANO_3D.md) daju devet bezdimenzijskih ulaza.

| Ulaz | Brojnik | Nazivnik |
|---|---|---|
| `stretch`, `middle_P`, `overlap` | P, doprinos srednje osi u P, preklapanje lokalnih srednjaka | w³ |
| `response`, `compression`, `middle_Y` | Q = ⟨|Sω|²⟩, dio Q na prvoj osi, `principal.middle_Y` | w⁴ |
| `pressure`, `mixed` | Potpisani rad tlaka, miješani viskozni rad | w⁵ |
| `helicity` | ⟨u·ω⟩ | w√(2E) |

GENESIS ispituje do 81 afini izraz. Jedan koristi pojedinačni ulaz, a kombinirani koristi umnožak dvaju različitih ulaza ili dva člana s odvojenim težinama. Standardizacija se računa na svakom odsječku za učenje. Izostavljaju se gotovo konstantni stupci i numerički ovisni parovi. U zapisu `terms` unutarnji popis označava umnožak. Svaki član množi se odgovarajućom vrijednošću iz `weights`, zatim se dodaje `intercept`.

Na prvih 60 % intervala putanje `coarse` stroj uči na prvoj polovici i provjerava na sljedećoj četvrtini, zatim uči na prve tri četvrtine i provjerava na zadnjoj. Unutar svake obitelji bira najmanju zajedničku relativnu L² pogrešku, jednom prilagodi koeficijente na cijelom tom početnom dijelu i zaključava ih. Preostalih 40 % služi za provjeru na kasnijem vremenu. Najmanje je potrebno 12 intervala za učenje i šest za provjeru.

## Izbor i granice zaključivanja

CORE razmatra Taylor–Greenovo, miješano i dva nasumična polja sa sjemenkama 17 i 18. Čuva početnu energiju, viskoznost i vremenski korak izvora. Enstrofija se može razlikovati. Prije razvoja svakog polja izračunava prognoze a i b u t = 0. Među dopuštenim poljima odabire najveće |a − b| / (RMS cilja na učenju + |a| + |b|). Preskače zanemarivo razilaženje i polja čiji je početni CFL iznad praga.

- `quick` ima 20 osnovnih intervala i jednu dodatnu putanju za prijenos. Ocjena prijenosa ostaje `UNRESOLVED`.
- `full` i novi `autonomous` imaju do četiri dodatne putanje unutar zajedničkog roka, povrh postojećih korekcija rezolucije. Prvi pokus ima deset intervala. Nakon upozorenja ili preslabog signala na prvoj putanji stroj može probati sljedeće polje. Inače slijede vremenska i prostorna kontrola. Kod vlastitih konfiguracija `probe_budget` je cijeli broj od 0 do 4, zadano 0.
- Pri provjeri NEMESIS usklađuje početne Fourierove modove i uzorkuje rezultate u zajedničkim fizičkim trenucima **prije** računanja razlika. Relativno odstupanje izmjerenog Y veće od 5 % u odnosu na osnovnu putanju daje upozorenje. Upozorenje na izvoru zaustavlja prijenos.
- Pogreška iznad 25 % ili obrnut predznak uz obje apsolutne vrijednosti iznad 10⁻¹⁰ obaraju prognozu na toj mreži. Zajednička ocjena traži suglasne rezultate na osnovnoj putanji i objema kontrolama bez upozorenja. U ostalim slučajevima ostaje `UNRESOLVED`.
- Kad model prođe na izvoru i padne na sve tri postavke novog polja, preostali korak koristi se za isto početno polje uz ν/2. Ta pojedinačna putanja ostaje preliminarna. Nema ponovnog učenja iz promašaja na testnom dijelu.

## Primjer čitanja rezultata

Za ciljanu reprodukciju bez ostalih stresnih putanja upotrijebite [skraćenu konfiguraciju](replays/core-0.41.26-discovery/config.json). Ovaj izravni poziv motora koristi vanjski rok za svaku naredbu i traži novu izlaznu mapu.

```sh
NS=research/navier_stokes/teorija_polja/ns_research
timeout 900 python3 "$NS/engine/stroj.py" run --config "$NS/replays/core-0.41.26-discovery/config.json" --out pokus-3d
timeout 900 python3 "$NS/engine/stroj.py" verify pokus-3d
```

U ciljanoj provjeri izvora d = 1, ν = 1/10, T = 0,8 na 16³ s 40 intervala odabrani su `overlap` i kombinacija `overlap` s `compression`. Od 81 mogućeg izraza 64 su prošla numeričke uvjete. Na sljedećih 16 intervala kombinirani izraz imao je relativnu L² pogrešku 8,67 %. Jednostavni je promašio predznak već na intervalu [0,50, 0,52].

Na odabranom Taylor–Greenovu polju s E(0) = 7/8 i T = 0,2 pogreška kombinacije iznosila je 75,31 % na osnovnoj postavci. Sličan rezultat dale su vremenska i prostorna kontrola. Pri ν/2 izmjereno je 74,95 % na jednoj mreži. To pokazuje ograničenje prijenosa te formule između tih konkretnih putanja. Rezultati su istraživački, bez prijenosa u dokaznu memoriju. Globalna regularnost ostaje otvorena.
