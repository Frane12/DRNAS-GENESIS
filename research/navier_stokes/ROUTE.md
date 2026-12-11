# Navier–Stokes u integriranom CORE-u

**Početak svakog istraživačkog ciklusa:** [središte teorije polja](teorija_polja/README.md) → [aktualna kontrolna točka](teorija_polja/STATUS.md) → [kronologija nalaza](teorija_polja/findings/INDEX.md).

Aktualni znanstveni prioritet je [teorija polja fluida 2.8](teorija_polja/DRNAS_Sinteza_2_8_predikcije_3DNS.pdf). Nove predikcije o trajanju i obnovi vrtložnosti uspoređuju se s punim 3D NS putanjama. [Podaci i skripte za ponavljanje](teorija_polja/DRNAS_3DNS_pokusi_i_podaci.zip).

```bash
python3 drnas.py --file runtime/developer_kit/examples/navier_stokes.json --seconds 45
python3 migration/check_navier_stokes.py -v
```

Ruta `kind: navier_stokes` prima do osam realnih sinusnih ili kosinusnih modova na 2π-periodičkom trotorusu. Mod ima cjelobrojni nenulti valni vektor `k`, `wave: sin` ili `cos` i tri točne komponente `amplitude`. `viscosity` je pozitivan cijeli broj ili racionalni niz poput `"2/3"`. Svaki mod mora zadovoljiti `k·amplitude = 0`. `max_order` određuje najviši red korekcije od 0 do 2, s dva reda kao zadanom vrijednošću. Formulacija pretpostavlja srednju vrijednost nula, nestišljivost i odsutnost vanjske sile.

- Za polja neovisna o jednoj koordinati NHC provjerava tu neovisnost. Brzina u ravnini slijedi 2D Navier–Stokes, a preostala komponenta zadovoljava linearnu advekcijsko-difuzijsku jednadžbu. Dijagnostika obuhvaća energiju, enstrofiju, početnu derivaciju enstrofije i razmjenu energije između `z` prosjeka i fluktuacije.
- Za ostala polja pretraga uspoređuje toplinsku referencu i dvije Duhamelove korekcije. `ratio_upper_ppm` je gornja ograda za omjer prema pragu jedan, pomnožena s milijun i zaokružena naviše. Stroga odluka prethodi zaokruživanju. Svaki se objavljeni certifikat ponovno izračuna u NHC procesu iz zahtjeva i recepta reference. `--memory proof.sqlite` sprema samo ponovno provjerene certifikate, a `memory_only` ponovno pokreće provjeru pri čitanju.
- `UNKNOWN` znači da omogućene korekcije i dostupni resursi nisu dali prihvaćen dovoljan uvjet. To uključuje vremensko ograničenje i granicu broja Fourierovih umnožaka. `UNKNOWN` ne daje tvrdnju o singularnosti.

## Certifikat za periodički 3D slučaj

Vrijeme i brzina skaliraju se prema `τ=νt` i `U=u/ν`. U normiranom sustavu neka je `W` referenca, `v=U−W`, `C(a,b)=−P[(a·∇)b]` i `H=∂τ−Δ`. Iz Fourierova razvoja slijedi `X′+Y ≤ XY + 2a√(XY) + f`, za `X=Σ|v̂(k)|/|k|`, `Y=Σ|k||v̂(k)|`, `a=Σ|Ŵ(k)|` i `f=Σ|[C(W,W)−HW]̂(k)|/|k|`. Konvolucija koristi sve generirane modove konačne reference.

Za `q+δ<1`, `δ=1/16` i `X≤q`, Young daje `X′+δY ≤ a²X/(1−q−δ)+f`. Ako `B` omeđuje integral `f`, a `I` integral `a²`, tada stroga racionalna provjera `B exp(I/(1−q−δ)) < q` zatvara bootstrap uz `X(0)=0`. Time se na konačnim intervalima integrira `Y`, pa i `‖∇v‖∞`, što uz glatku referencu s integrabilnim gradijentom omogućuje standardni nastavak glatkog rješenja.

Abelove sume čuvaju poništenja između padajućih eksponencijala. Faktor `1/|k|` omeđuje se odozgo s `1024 / isqrt(1024² |k|²)`. Eksponencijala se omeđuje racionalnim Taylorovim polinomom i geometrijskim ostatkom. Izračun NHC-a razvija rezidual izravno kao `C(W,W)−HW`, odvojeno od prethodno grupirane pretrage kandidata. Procjena se odnosi na konkretne početne podatke i koristi analitički kriterij nastavka. [Morosi i Pizzocchero, a posteriori analiza na torusu](https://arxiv.org/abs/1104.3832).

## Reprodukcija i provenijencija

Na postojećoj sintetskoj NS57 obitelji pri viskoznosti jedan za `j=16` arhivirani najbolji optimizirani omjer bio je približno 1,129439. Integrirana ruta dobiva gornju ogradu 1,184700 s prvom korekcijom, odnosno 0,929629 s drugom, koju je NHC ponovno izračunao i prihvatio. Za `j=15` rezultat je `UNKNOWN`. Ovi primjeri služe za uparenu provjeru algoritma na poznatoj obitelji.

| Izvor | SHA-256 |
| --- | --- |
| NS54 | `fb9776876a1da5daf96f4c4449806d21e54630677f18a2a1184a1ddbc38dc216` |
| NS55 | `a070106e4696fcfb039993623787ecc1725b890c518c92e66c202d4c0c03c4cd` |
| NS56 | `df4b71d5ba84a577cc466cfb18aa96e476bfbc9a85b4941eafc735dd364beab0` |
| NS57 | `1a58634c9394625fb0d6ccda87db7a1872147c8dc4d74995952f68a81829762b` |
