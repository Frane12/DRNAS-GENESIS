# JOJO / Miller · CORE 0.44.0

[Metoda i rezultati](../../JOJO_MILLER.md) · [Interaktivni grafovi](miller.html) · [Podaci za grafove](miller.csv) · [Registar](registry.json) · [Audit](audit.json)

Otvorite preuzeti HTML lokalno. Odaberite mrežu i pomaknite vrijeme. Podaci su ugrađeni u HTML. Sirovi zapisi u 13 datoteka JSON.GZ sadrže izvorni dnevnik RK4, tenzore na svakom čvoru, doprinose sila, Millerove matrice i odluke po zonama. Poredak zona i sila je u registru. Millerova os koristi prve četiri sile, materijalna uključuje i petu za prijenos oznake. Prazan ρ znači da uvjet strogo negativnih glavnih blokova nije ispunjen.

## Ponovna provjera

Iz korijena repozitorija ili izdvojenog paketa s Python 3.12, NumPy 2.3.5 i SciPy 1.17.0 pokrenite

```sh
set -eu
ns=research/navier_stokes/teorija_polja/ns_research
data="$ns/replays/0.44.0"
tmp=$(mktemp -d)
python3 -B "$ns/miller_audit.py" "$data" "$tmp/audit.json"
python3 -B "$ns/miller_report.py" "$data" "$tmp"
python3 -B "$ns/test_miller.py" -v
```

Test RK4 zahtijeva g++ s OpenMP i libfftw3.so.3. Audit radi bez C++ i bez uvoza simulatora. Izravno provjerava 293 tenzorska zapisa i ponovno računa vlastitu proizvodnju iz četiri polja K5 na 80³ i 112³ u .250 i .500 iz arhive 0.43.0. CI zasebno provjerava stari manifest s odgovarajućim izvornim kodom 79fc1a9. Kasniji prijelaz na obradu Hessiana u dijelovima promijenio je SHA-256 starog pokretača.

## Puni pokus

Iz korijena [DRNAS-GENESIS](https://github.com/Frane12/DRNAS-GENESIS) pokrenite

```sh
python3 -B drnas.py --ns-research jojo-miller --seconds 3600 --out pokusi
```

Istom naredbom nastavite nakon isteka proračuna. Direktorij `pokusi/ns-research/handover` može već sadržavati K5 kontrole. Na praznoj putanji izračun traje više radnih intervala na malom procesoru. Za generiranje je potrebno nekoliko GB slobodnog diska. Arhiva `controls.zip` iz isporuke sadrži 293 puna stanja i njihove `run.json` zapise. Raspakirajte je u radni direktorij za ponovnu analizu tih polja. Repozitorij sadrži sažetiji skup potreban za neovisnu provjeru. Svaka maska pojasa računa se iz odgovarajućeg čvora. Nijedna kontrola ne vraća čestice na početne položaje.

Kriterij je istraživački. PASS audita odnosi se na zatvaranje zapisa. U svim četirima obiteljima ostaje REFINE zbog rezolucije. Globalna regularnost OPEN.
