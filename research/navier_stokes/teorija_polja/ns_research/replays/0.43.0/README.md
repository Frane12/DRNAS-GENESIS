# DRNAS CORE 0.43.0 · preuzimanje rasta

[Rezultati](../../HANDOVER.md) · [izvod](../../HANDOVER_THEOREM.md) · [interaktivni grafovi](report.html) · [tablica](transfers.csv) · [registar odluka](registry.json) · [neovisna provjera](audit.json)

Interaktivni izvještaj preuzmite i otvorite lokalno. Radi bez mreže. Mrežu i fizičko vrijeme mijenjate iznad grafova. Način prikaza ne mijenja podatke.

## Provjera arhive

Iz korijena repozitorija, Python 3.12, NumPy 2.3.5 i SciPy 1.17.0, izvršite

```sh
set -eu
ns=research/navier_stokes/teorija_polja/ns_research
data="$ns/replays/0.43.0"
tmp=$(mktemp -d)
python3 -B "$ns/handover_audit.py" "$data" "$tmp/audit.json"
python3 -B "$ns/handover_report.py" "$data" "$tmp"
```

Auditor ne uvozi solver. Provjerava otiske izvora i podataka, arhivu 58677584, tenzorske i potpisane identitete, rekonstruira četiri izvorna Fourierova stanja na 80³ i 112³, provjerava prijelaze čestica, kohorte memorije i racionalnu algebru. Analitički dokaz i premise na ℝ³ čitaju se odvojeno. Četiri stanja su iz t=0,25 i t=0,50. Za regeneriranje svih međustanja služi novi pokus.

## Nova integracija i nastavak

Na Linuxu su za računanje potrebni i g++ s OpenMP te dvostruki FFTW3 (libfftw3.so.3). Na Ubuntu su to paketi g++ i libfftw3-double3. Za reproduciran rezultat upotrijebljena su četiri procesorske jezgre i 16 GiB memorije. Račun čuva radne snimke u izlaznom direktoriju. Predvidite nekoliko GiB slobodnog diska.

```sh
python3 -B "$ns/test_handover.py" -v
python3 drnas.py --ns-research handover --seconds 3600 --out pokusi
```

Ista naredba nakon prekida nastavlja od posljednjeg potpunog čvora. Dovršeni pokus prolazi provjeru bez novog DNS-a. Za potpuno neovisan početak odaberite prazan izlaz. Vanjski sat pokriva izgradnju, integracije, provjere i izvještaj. Rezultat u JSON-u navodi direktorij s auditom i grafovima. Provjera fizičkih veličina dopušta razliku zaokruživanja, a provjera spremljenih otisaka traži točne bajtove.

## Kako čitati sirove zapise

- `K*/run.json` sadrži početne uvjete, ν, mrežu, granice koraka, redoslijed i otiske svih čvorova. `ledger` su redom integrali Z, P i viskoznog gubitka. Polja u `checkpoints/*.npz` su kompaktni koeficijenti u, pasivna oznaka i, kad su računani, zapisi h. Niz x čuva položaje bez resetiranja. U Fourierovu zapisu zadnja os ima samo nenegativne modove.
- `nodes/*.json.gz` sadrži G, G′, puni rastav po osima, promjenu iznosa, zakret, produkciju, disipaciju, prijenos, projekciju i razliku kvadrature. U njihovom je zbroju `rate = radial + turn + mask + quadrature = stretch + visc + projection + mask + quadrature`. Zbroj dviju jednakih reprezentacija bio bi dvostruko računanje.
- `detail` daje puni Hessian, energiju, tlak, trzaj, P′ i Z″ na proširenoj kvadraturi u odabranim prozorima. `nearest_to_marker` je čvor najbliži čestici. Za precizni znak izvorne čestice koristite `nodes/marker`. `extra` mijenja samo kvadraturu. `pressure.links` ima osi [izvor C,N,O][prijem C,N,O][blizu,daleko][B,Q,R] prema izvodu. Tranzitna i lokalna matrica imaju različite jedinice.
- `particles` sadrži 4097 zapisa po čvoru. Nulti je izvorni marker. `lag.json.gz` čuva ID-jeve i primjere u redoslijedu težina N, tlačna promjena P, tlak u promjeni poprečnog kvadrata, P prije, P poslije, razlika poprečnog kvadrata.
- `feedback` daje [staro,svježe][C,N,O][blizu,daleko] za potpisani povratni doprinos P′. `registry.json` sadrži integrale obične i s težinom 0,50−t. Na 112³ dodatni zapisi dobiveni su rekonstrukcijom istih RK stupnjeva. Provjera uspoređuje svako polje, oznaku, čestice i integrale u `reconstruction.json.gz`. `return` je izravna kontrola adjungirane kvadrature. Na 144³ nema pasivnog zapisa h.
- `nemesis` sadrži početna polja, sirove čvorove, parametre i rezultate traženja protivnika. `phase-*-48` su provjere najviših rangova. `packet-*` su rastuće kutije. `manifest.json` veže arhivu s kodom i referentnim datotekama.

**Numerički nalazi imaju opseg uzorkovanih periodičkih evolucija. Globalna regularnost svih podataka ostaje OPEN.**
