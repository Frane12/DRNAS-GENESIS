# CORE 0.41.22 — NS podaci i potpisani vremenski proračun

Nadogradnja postojeće razvojne grane #299, iznad 0.41.21 i #298. Zajednički
ulaz ostaje `drnas.py`, vrsta zadatka `critical_bound`. Izvođenje i vanjski prekid
procesa koriste postojeći zajednički rok. Izlaz ostaje `UNKNOWN` i `RESEARCH_ONLY`.

## Dva različita puta

| Ulaz | Izračun | Što nije potvrđeno |
|---|---|---|
| Intervali koji po pretpostavci vrijede na cijelim vremenskim prozorima | Egzaktne racionalne ograde pozitivnog i potpisanog logaritamskog rasta; zaseban auditor | Da intervali doista obuhvaćaju NS rješenje |
| Diskretna mjerenja iz CSV-a | Trapezna kvadratura, reziduali bilance, promjene predznaka između uzoraka i provjera kandidata | Pogreška mjerenja, kvadrature i kontinuuma; ponašanje između uzoraka |

CSV uzorci se nikad automatski ne pretvaraju u ograde vremenskih prozora.
Prikaz prihvaćene aritmetičke provjere nije registrirani NHC dokaz, fizikalna
validacija ili upis u dokaznu memoriju. Brojevi iz CSV-a tretiraju se kao egzaktni
zapisi ispisanih decimala, a ne kao egzaktno fizikalno mjerenje.

## Potpisana bilanca

Za glatko neforsirano nestlačivo polje i odgovarajuće rubne uvjete:

\[
 Z=\frac12\langle|\omega|^2\rangle,\qquad
 P=\langle\omega_i\omega_j\partial_j u_i\rangle,\qquad
 D=\nu\langle|\nabla\omega|^2\rangle,\qquad Z'=P-D.
\]

Zagrade u novom CSV adapteru označavaju volumenski prosjek na periodičkoj kocki
stranice 2π. Uz $Z>0$, derivacija $\log Z$ jednaka je $(P-D)/Z$.
Na svakom prozoru auditor neovisno provjerava krajeve kvocijenta. Za negativni
gornji kraj brojnika koristi **gornji** kraj pozitivnog nazivnika.

`signed_log_ratio` zbraja donje i gornje doprinose uz očuvanje predznaka.
`prefix_log_upper_max` uključuje početnu nulu i najveću gornju kumulativnu vrijednost.
Kako je ograda derivacije konstantna po prozoru, najveća vrijednost njezine linearne
primitive na prozoru nalazi se na jednom od krajeva. Zato ova veličina, uvjetno na
valjane ograde svih prozora, omeđuje logaritamski rast na cijelom obuhvaćenom vremenu.
Kasniji pad ne može prikriti ranije dosegnuti maksimum. Stari konzervativni
`A_upper`, koji zbraja samo pozitivne doprinose, ostaje dostupan.

Ne zaključuje se ništa o beskonačnom nastavku iz konačnog broja prozora.

## Stvarna NS mjerenja

`runtime/core/integration/ns_observables.py:periodic_snapshot` prima realno
vektorsko polje oblika `(3,N,N,N)`, 8≤N≤128, na periodičkoj kocki 2π i pozitivnu
viskoznost. Provjerava konačnost, numeričku nestlačivost i strogo Fourierovo
odsijecanje ispod N/3. Za tako zadržani trigonometrijski polinom kubični volumenski
prosjek nema cikličko preslikavanje visokih modova u konstantni mod. Provjera
podržava malu pogrešku zaokruživanja; nije intervalni dokaz. Izvan potpore uklanja
samo dopušteni ostatak zaokruživanja i prikazuje njegov udio.

Funkcija računa `E_mean`, `Z_mean`, `P_mean`, `D_mean`, mrežni vrh vrtložnosti,
brzinu, divergenciju i udio enstrofije u visokim modovima. Provjerena je prema
analitičkom smičnom polju i odvojenoj egzaktnoj Fourierovoj algebri za puni 3D
trijadni ulaz, uključujući promjenu predznaka istezanja pod u→−u.

Minimalni CSV stupci: `t,Z_mean,P_mean,D_mean`. Dodatno se mogu uvesti `E_mean`,
`peak_grid`, `high_enstrophy_fraction`, `r50,h50,circ50,max_speed`. Lokalni stupci
`stretch,viscous` iz #296 ne prihvaćaju se kao zamjena za prostorne integrale P,D.
Prazan zapis visokih modova prikazuje se kao nedostajući podatak, ne kao nula.

Lokalni manifest sadrži 2–32 zapisa oblika:

```json
{"csv":"field_a_32.csv","id":"field_a_32","split":"train","family_id":"field_a",
 "initial_condition_sha256":"SHA256_KANONSKOG_OPISA_POCETNOG_POLJA","viscosity":"0.08"}
```

SHA-256 mora biti stvarni niz od 64 heksadecimalna znaka. Opis početnog polja
treba biti zajednički svim njegovim rezolucijama i koracima; mreža i korak ne
smiju stvarati novi fizikalni identitet. Izvorni CSV dobiva zaseban izračunati hash.

```sh
PYTHONPATH=runtime/core python -m integration.ns_trace --manifest csv_manifest.json --out ns_proposal.json
python drnas.py --file ns_proposal.json --out runs --seconds 30
```

Do 512 uzoraka po slučaju, ukupno najviše 2048. Uvoz odbija zajedničku obitelj,
početni uvjet, izvor ili jednaka normalizirana mjerenja između učenja i provjere.
Različit zapis istog broja (npr. 1 i 1.0) ne zaobilazi provjeru duplikata.
Podrijetlo predanih oznaka i hashova početnog uvjeta nije automatski potvrđeno;
provjera ne jamči statističku neovisnost svih mogućih srodnih polja.

Popis bezdimenzionalnih izraza i pragovi nastaju samo iz skupa za učenje. Ako
provjerni skup nema neku značajku, rezultat kandidata postaje neriješen, kandidat
se ne briše. Predloženi vremenski prozori za dodatno mjerenje proizlaze samo iz
učenja. Kad nedostaje rast ili pad, automat izričito traži novu neovisnu početnu
konfiguraciju s tim režimom. Ovo je dijagnostika, bez promjene aktivnog rasporeda.

## Izvršena provjera na NS putanjama

Zamrznuti reprodukcijski pokus koristi izvorni solver iz #296, commit
`6e67c7c54f9d12b87a824ffcf93231e2b15e77a0`, blob
`4ec4a2267cff3a3fb6396eaf9a02b3445e7ff084`. Kopija u
`evidence/core_ns_trace02/input/core_turn.py` identična je tom Git blobu.

Dvije unaprijed zadane početne konfiguracije, svaka na 24³ i 32³; dt=0,01,
uzorkovanje 0,02, t≤0,8. Obje rezolucije prve konfiguracije su u učenju, obje
rezolucije druge u provjeri. To je četiri pokretanja i **164 uzorka**, ali samo
dvije obitelji početnih polja. Nije benchmark univerzalnosti ili test pogreške
kontinuuma. Zamrznuti parametri, CSV-ovi i rezultati nalaze se uz kod pokusa.

U **90 od 164 uzorka** predznak lokalnog rasta vrha razlikuje se od predznaka
globalnog rasta enstrofije. Globalni rast je negativan u svim uzorcima. Zato nije
izveden prag koji razdvaja rast od pada. Najveći relativni rezidual trapezne
bilance enstrofije približno je 2,45×10⁻⁶; ovo nije certificirana pogreška putanje.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python research/evidence/core_ns_trace02/run.py --out /tmp/novi_ns_pokus
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=runtime/core \
  python -m unittest integration.test_critical_bound integration.test_polynomial_audit integration.test_ns_trace -v
python migration/check_navier_stokes.py -v
python runtime/verify_installation.py
```

## Preostali rad

Kontinuirane vremenske ograde, potvrđena prostorna pogreška, adapter za R³,
praćenje identiteta više jezgri i kontrola proizvoljnih početnih podataka ostaju
otvoreni. Uvoz obrađuje ukupne bilance na periodičkoj domeni; ne prenosi ih na R³.
Globalna regularnost nije dokazana.
