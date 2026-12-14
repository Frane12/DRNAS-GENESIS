# H12 · Projekcija deformacije i početak rada s 3 200 modova

14. prosinca 2026. · DRNAS CORE · [Izvod](DERIVATION.md) · [Pet poslova na GitHubu](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49245723888) · [Rezultati](results.json) · [Intervali](intervals.json)

**Strogi pad enstrofije sada je pokriven od vremena nula do $t=148225/73728\approx 2{,}010430$.** To je 46,3203125 od 128 ćelija ili 36,19 % zadanog prozora. Prethodna granica uz profinjenje bila je [43 ćelije](../RAW-H12-BLOCK43/README.md). Ograda pogreške novog izračuna doseže 47,0390625 ćelija. Na toj duljini trenutačni predznak više nije potpuno određen.

![Dva kontrolirana pokusa na H12](H12-45.svg)

## 1. Što se mijenja u jednadžbi

Za puni nestlačivi periodički problem bez sile i pogrešku $e=u-v$ prema kontinuiranoj kubičnoj referenci zadržavamo isti identitet

$$
e_t+\nu Ae=DN(v)[e]+N(e)-f,\qquad
A=-\Delta,\quad N(w)=-\mathbb P(w\cdot\nabla w),\quad f=v_t+\nu Av-N(v).
$$

U jednadžbi gradijenta pogreške javlja se proizvodnja $P(e)=\langle Ae,N(e)\rangle$. Svaki nenulti mod simetričnog gradijenta solenoidalnog polja ima samo dvije neovisne komponente u petodimenzionalnom prostoru simetričnih matrica bez traga. [Izvod](DERIVATION.md) koristi tu informaciju prije procjene kubičnog člana. Za $b=\|\nabla e\|_2>0$, $D=\|Ae\|_2$ dobivamo

$$
|P(e)|\le \frac{2\pi}{3\sqrt{15}} b^3\big((D/b)^2+1\big)^{3/4}.
$$

Vrijednost pri $b=0$ je nula. Uračunat je i pomak za periodičku rešetku. Nepoznata pogreška može imati beskonačan spektar. Nova procjena traži neovisnu stručnu provjeru.

## 2. Kontrolirani pokus

Isti [podatak H12](../RAW-HOLDOUT-SEGMENT33/protocol.json) ima sjeme 417150, pet početnih parova, $K=6$, $\nu=1/200$, $T=50/9$, $h=T/128$. Isti [popis 640 dodatnih parova](../RAW-H12-BLOCK43/pairs.json) uključuje se na početku ili tek nakon 20 ćelija s 1 920 modova. Svaka kombinacija koristi 16 koraka skalarne usporedbe po ćeliji, sve izlaze konvolucije reziduala i prijenos obiju ograda bez ponovnog postavljanja na nulu.

| Aktivacija 3 200 modova | Procjena | $b_{20}$ | $b_{24}$ | $b_{36}$ | $b_{43}$ | Kontrola pogreške u ćelijama | $Z'<0$ u ćelijama |
|---|---|---:|---:|---:|---:|---:|---:|
| Od 21. | LAP44 | 0,006694 | 0,009094 | 0,032339 | 0,099095 | 43,4375 | 42,9375 |
| Od 1. | LAP44 | 0,002980 | 0,005699 | 0,025266 | 0,058921 | 45,625 | 45,0625 |
| Od 21. | SELF45 | 0,006673 | 0,009037 | 0,031292 | 0,073839 | 44,6875 | 44,125 |
| Od 1. | SELF45 | **0,002976** | **0,005683** | **0,024735** | **0,053482** | **46,8125** | **46,25** |

Oznaka $b_j$ daje gornju ogradu norme gradijenta pogreške na kraju ćelije $j$. Rana aktivacija produljila je provjeru predznaka za 2,125 ćelija u obje metode. Promjena procjene donijela je dodatnih 1,1875 ćelija u oba rasporeda. Ta jednakost vrijedi na provjerenoj podjeli i jednom početnom polju.

Pri kasnoj aktivaciji, na zadnjem podkoraku 43. ćelije, izvorni član $\max(0,k(B))B^2$ iznosi 0,088346. Uz isti ulaz $B$ nova procjena daje 0,068485, smanjenje **22,48 %**. Prijenos nove ograde od početka daje 0,011741, smanjenje **86,71 %**. Učinak ranijih koraka ulazi kroz manji $B$. Promjena se odnosi na gornju ogradu samointerakcije pogreške s preostalom disipacijom. Proizvodnja samog toka ima zasebnu bilancu.

## 3. Profinjenje najbolje putanje

Od izlaza 43. ćelije s ranom aktivacijom i SELF45 povećavamo broj skalarnih podkoraka. Zadržavamo sve ograde reference i reziduala, uključujući one za $Z_v'$ na izvornim šesnaestinama. Uvijek se koriste podaci šesnaestine koja sadrži cijeli novi korak.

| Dijelova nakon 43. ćelije | Gradijent pogreške kontroliran do | Strogi pad do | Vrijeme strogog pada |
|---:|---:|---:|---:|
| 16 | 46,8125 | 46,25 | 2,007378 |
| 32 | 46,9375 | 46,28125 | 2,008735 |
| 64 | 47 | 46,3125 | 2,010091 |
| 128 | 47,0390625 | 46,3203125 | 2,010430 |

U 47. ćeliji gornja ograda $Z'$ na 41. dijelu iznosi približno −0,00047161. Na 42. dijelu iznosi +0,00083629. Taj drugi rezultat ostavlja predznak otvoren. Na njemu referentni član iznosi približno −0,131801, samointerakcija +0,068268, linearni član +0,033317, kvadratni +0,011265, viskozni miješani +0,019784 i rezidualni +0,00000252.

**Sljedeći ciljani pokus** može zajednički ograničiti linearni i viskozni miješani član. Oba su linearna u istom $e$, pa se njihovi Fourierovi koeficijenti mogu zbrojiti i solenoidalno projicirati prije uzimanja norme. Podešavanje samo vremenske podjele od 64 na 128 ovdje je donijelo još 1/128 ćelije.

## 4. Fizička bilanca na kraju 47. ćelije

Na svih 47 provjerenih krajeva vrijedi $\int_0^t P>0$, $Z(t)<Z(0)$ i $Z(t)/E(t)<Z(0)/E(0)$. Integral od početka ne nameće predznak proizvodnje u svakoj točki. Prikazani presjeci valjanih intervala zaokruženi su prema van. Obje simulacije preuzete su iz [CORE40](../RAW-H12-DISSIPATION40/README.md).

| Veličina | Interval na 47. kraju | Numerički 80³ | Numerički 96³ |
|---|---:|---:|---:|
| Energija | [0,0059011, 0,0065144] | 0,0062039084 | 0,0062039082 |
| Enstrofija | [0,200915, 0,249472] | 0,21587884 | 0,21587863 |
| $Z/E$ | [33,0045, 39,5611] | 34,797233 | 34,797199 |
| Integral proizvodnje | [0,045738, 9,987306] | — | — |

Gornja ograda integrala proizvodnje vrlo je široka. Donja ostaje pozitivna. Na 96³ u toj točki numerički dobivamo $P\approx0{,}018145$, $\nu J\approx0{,}147733$ i $Z'\approx-0{,}129588$. Sva 282 numerička očitanja za $E,Z,Z/E$ na dvije mreže nalaze se u pripadnim intervalima. To je provjera konzistentnosti.

H12 ostaje ciljani poznati primjer. HOLDOUT33 ostaje 2/12, kumulativni ciljani rezultat 6/12. Cijeli prozor H12 i opća regularnost na $\mathbb R^3$ ostaju otvoreni. Rezultat za kontinuirano rješenje uvjetovan je ispravnošću analitičkog izvoda i računalnih ograda.

## 5. Provjera i ponavljanje

Pet poslova na GitHubu računalo je [referencu i puni rezidual](cells45.py). Četiri segmenta pokrivaju rani početak od 1. do 52. ćelije. Peti računa kasni početak od 42. do 52. ćelije uz ponovnu izgradnju početnog dijela. Dvije preklopljene ćelije odgovaraju arhivi BLOCK43 i lokalnom LAP44. Za kasni početak prvih 41 ćelija preuzima prethodne ograde, a polinomi se obnavljaju za kontrolu spoja i bilancu. Uspoređeni su otisci polja na svim spojevima. Rezidual nakon spoja uključuje sve izlaze konvolucije.

Procjena SELF45, četiri putanje, profinjenja i [revizija](audit45.py) izvršeni su lokalno. Provjereni su otisci iz [arhiva](archives.json), izlazni radijusi, izvorna usporedba prije svake tangente, predznaci i 3 849 prihvaćenih podkoraka, uključujući kontrolna ponavljanja. Svaki od 188 presjeka je neprazan. [Algebarska provjera](lattice.json) obuhvaća 1 710 testova na pet baznih matrica i šest dodatnih konačnih suma na 9 260 nenultih modova.

Za ponavljanje iz ovog direktorija koristiti Python 3.12 s uključenim provjerama, g++ na 64-bitnom Linuxu s poretkom bajtova little-endian i Matplotlib za graf. Potrebna je prethodna putanja deep iz BLOCK43. Ako su dostupni izvorni izlazi, mogu se izravno koristiti nakon provjere otisaka.

~~~bash
(cd ../RAW-H12-WINDOW39 && g++ -std=c++17 -O3 -shared -fPIC kernel.cpp -o kernel.so)
(cd ../RAW-H12-TRANSFER41 && g++ -std=c++17 -O3 -shared -fPIC cube.cpp -o cube.so)
(cd ../RAW-H12-BLOCK43 && g++ -std=c++17 -O3 -shared -fPIC replay.cpp -o triads.so && python3 run43.py deep --fast && python3 lap44.py deep)
for p in a b c d e
do
  python3 cells45.py "$p"
done
python3 lattice45.py
python3 assemble.py prefix
for start in late early
do
  python3 assemble.py "$start" 0
  python3 assemble.py "$start" 1
done
for n in 16 32 64 128
do
  python3 refine45.py "$n"
done
python3 audit45.py
python3 plot45.py
~~~

Uz preuzete ZIP-ove smještene u ci45 programu audit45.py predati nadređeni direktorij za kontrolu SHA-256 i CRC. Bez tog argumenta provjeravaju se otisci sadržaja izlaza.
