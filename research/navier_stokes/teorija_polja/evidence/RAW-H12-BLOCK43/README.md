# H12 · Od 36 do 43 ćelije sa strogim padom enstrofije

14. prosinca 2026. · DRNAS CORE · [Izvod](DERIVATION.md) · [CORE43, svih pet poslova](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49241630146) · [Rezultati](results.json) · [Profinjenje](refinement.json) · [Bilanca](balance.json)

**Novi izračun pokriva $Z'<0$ od nule do $t=1075/576\approx1{,}866319$.** To je 43 od 128 ćelija zadanog periodičkog problema H12 ili 33,59 % punog prozora. Prethodna je granica bila 36 ćelija. Na istoj vremenskoj podjeli promjena reference dala je 41,5, a dodatna lokalna procjena deformacije 42,9375. Zadnji dio 43. ćelije prolazi nakon profinjenja prijenosa pogreške.

![Ograda gradijenta pogreške i kontrola predznaka u završnom dijelu 43. ćelije](H12-43.svg)

## 1. Što se dobilo ciljanim izborom modova

Isto polje [H12](../RAW-HOLDOUT-SEGMENT33/protocol.json) ima sjeme 417150, pet početnih parova, $K=6$, $\nu=1/200$, $T=50/9$ i $h=25/576$. Svaki redak kreće u vremenu nula. Na jednoj ćeliji ostaje isti stupanj kubika i 16 podkoraka skalarne usporedbe. Veličina $b_j$ označuje prenesenu gornju ogradu norme gradijenta pogreške na kraju ćelije $j$. Brojevi u zadnja dva stupca mjere trajanje od početka u jedinicama $h$.

| Referenca | $b_{20}$ | $b_{24}$ | $b_{32}$ | $b_{36}$ | Kontrola pogreške | $Z'<0$ |
|---|---:|---:|---:|---:|---:|---:|
| CORE42, 1 920 | 0,006923 | 0,013550 | 0,042453 | 0,100166 | 36,375 | 36 |
| Zamjena 64 para, 1 920 | 0,006970 | 0,012450 | 0,036123 | 0,068010 | 37,6875 | 37,25 |
| 2 560 od početka | 0,004399 | **0,008510** | 0,025360 | 0,042567 | 40,625 | 40,125 |
| 2 560 od 21. ćelije | 0,006923 | 0,010727 | 0,029038 | 0,049217 | 39,625 | 39,1875 |
| 3 200 od 21. ćelije | 0,006923 | 0,009708 | **0,023534** | **0,036927** | **42** | **41,5** |

U [ranijem testu](../RAW-H12-TRANSFER41/sensitivity.json) pretpostavljeno prepolovljavanje amplituda reziduala u ćelijama 21–24 smanjilo je $b_{24}$ za 23,70 %. Sada je [CORE43](run43.py) ponovno izračunao polje, sve konvolucije i ograde. U oba kasna pokusa svih prvih 320 podkoraka identično je osnovnoj putanji.

| Ćelija | Smanjenje ograde za normu gradijenta reziduala, 2 560 od 21. | Smanjenje iste ograde, 3 200 od 21. |
|---|---:|---:|
| 21 | 53,08 % | 70,11 % |
| 22 | 51,49 % | 66,80 % |
| 23 | 49,66 % | 63,57 % |
| 24 | 47,87 % | 60,72 % |
| Zbroj četiriju ograda | 50,32 % | 64,93 % |

Pri 3 200 modova $b_{24}$ je manji za **28,35 %**, a $b_{36}$ za **63,13 %**. Veći nosač ostaje aktivan poslije 24. ćelije pa kasniji postotak uključuje i daljnju promjenu reference. Pri 1 920 modova sama zamjena parova daje 8,12 % i 32,10 % smanjenja na istim krajevima. Sve se razlike odnose na ograde. Stvarna pogreška može biti manja.

**Zašto je rana aktivacija važna?** Kad se istih 320 dodatnih parova uključi tek u 21. ćeliji, lokalna ograda reziduala u ćelijama 21–24 niža je nego pri ranom uključivanju. Međutim, rano uključivanje smanji ulaznu ogradu $b_{20}$ za 36,45 %. Zbog prenesene pogreške prednost ostaje do kraja provjere. Zato se izbor novih parova treba vrednovati po cijeloj putanji.

## 2. Zasebna lokalna provjera LAP44

U istoj [jednadžbi pogreške](DERIVATION.md) deformacija $S_{Av}$ množi kvadrat pogreške brzine. Za 3 200 modova u 21. ćeliji njezina ograda pada s približno 407,70 na 199,64. Usporedba sad koristi manju od stare i nove valjane ograde. Zadržani su isti reziduali i isti izbori modova. Za ćelije iza arhiviranog izračuna rezidual se ponovno računa na svim izlazima.

| Referenca | Kontrola pogreške uz LAP44 | $Z'<0$ uz LAP44 |
|---|---:|---:|
| Početnih 1 920 | 37,25 | 36,8125 |
| Zamjena 64 para, 1 920 | 38,75 | 38,3125 |
| 2 560 od početka | 41,9375 | 41,4375 |
| 2 560 od 21. ćelije | 40,9375 | 40,5 |
| 3 200 od 21. ćelije | **43,4375** | **42,9375** |

U završnoj provjeri s 3 200 modova mijenja se samo broj dijelova u ćelijama 41–43. Svi polinomi reference i izvorne ograde za njihove derivacije ostaju isti.

| Dijelova po ćeliji | Najveća gornja ograda za $Z'$ u zadnje tri ćelije, približno | Pokriveno ćelija |
|---:|---:|---:|
| 16 | +0,00911131 | 42,937500 |
| 32 | +0,00309151 | 42,968750 |
| 64 | +0,00043134 | 42,984375 |
| 128 | −0,00082425 | 43 |
| 256 | −0,00143477 | 43 |

Na najfinijoj podjeli zadnji dio daje najveću gornju ogradu. Doprinosi su približno −0,14415246 iz referentne promjene, +0,00000329 iz reziduala u bilanci, +0,03382876 iz linearnog člana, +0,01138475 iz kvadratnog člana, +0,01922335 iz viskoznog miješanog člana i **+0,07827755 iz samointerakcije pogreške s preostalom disipacijom**. Posljednji doprinos čini oko 54,85 % zbroja pozitivnih članova. To su komponente gornje ograde, pa se iz njih ne smije zaključiti kolika je stvarna proizvodnja toka.

## 3. Fizička bilanca

Na svih **43 kraja ćelija** donja ograda za $\int_0^t P$ ostaje pozitivna, dok su gornje ograde za $Z$ i $Z/E$ ispod početnih vrijednosti. Dakle, istezanje vrtložnosti kumulativno doprinosi proizvodnji enstrofije, a viskoznost je u pokrivenom intervalu odvodi brže. Predznak integrala od početka sam po sebi ne određuje predznak $P$ u svakom trenutku.

Za [bilancu na 43. kraju](balance.json) koriste se ograde LAP44 pri 16 dijelova, koje za pogrešku vrijede i preko kraja te ćelije. Intervali u tablici zaokruženi su prema van. Desna dva stupca potječu iz ranijih zasebnih numeričkih simulacija CORE40.

| Veličina | Interval na $t=1075/576$ | 80³ | 96³ |
|---|---:|---:|---:|
| Energija $E$ | [0,0063268, 0,0068769] | 0,0065989445 | 0,0065989439 |
| Enstrofija $Z$ | [0,225850, 0,258300] | 0,23962388 | 0,23962371 |
| $Z/E$ | [34,8109, 38,5836] | 36,312456 | 36,312432 |
| $\int_0^t P$ | [0,044291, 0,328567] | — | — |

Na 96³ u toj točki numerički dobivamo $P\approx0{,}021326$, $\nu J\approx0{,}165468$ i $Z'\approx-0{,}144142$. Gornja ograda −0,001435 pri 256 dijelova konzervativnija je od te numeričke procjene. Za svih 43 kraja u ograde LAP44 ulazi 258 od 258 vrijednosti za $E,Z,Z/E$ na dvije mreže. To je provjera konzistentnosti s numerikom.

[Rekonstrukcija](balance44.py) iz istih kubika prije primjene LAP44 reproducira cijelu izvornu bilancu kroz 42 kraja. Ponovljena lokalna rekonstrukcija najdulje putanje iz početnog polja daje jednak SHA-256 za cijeli zapis LAP44.

## 4. Daljnji pokus i granica tvrdnje

Na sljedećem koraku ima smisla ispitati ranije uključivanje istih 640 parova naspram uključivanja u 21. ćeliji. Treba pratiti $b_{20}$, $b_{36}$ i $b_{43}$, zatim ponovno izračunati puni rezidual poslije 43. ćelije i zasebno mjeriti koliko se smanjuje član samointerakcije. Poticaj je izmjerena razlika u pokusu s 320 dodatnih parova. Dobitak pri 640 parova tek treba utvrditi.

H12 je poznat, ciljano obrađen primjer na torusu. Izvorni HOLDOUT33 ostaje 2/12, kumulativni ciljani rezultat 6/12. Cijeli prozor H12 i opća regularnost na $\mathbb R^3$ ostaju otvoreni. Rezultat za kontinuirano rješenje ovisi o ispravnosti izvoda i računalnih ograda te traži neovisnu stručnu provjeru.

## 5. Provjere i ponavljanje

[GitHub Actions](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49241630146) ponovio je izbor modova i četiri puna proračuna BLOCK43. [Revizija](audit43.py) provjerava SHA-256 i CRC [četiriju novih arhiva](archives.json) i osnovne arhive CORE42. Obuhvaća 3 141 prihvaćeni podkorak iz izvornih putanja i 3 237 podkoraka zasebnog lokalnog izračuna LAP44. Postoji 160 nepraznih zajedničkih presjeka izvornih intervala. Na 42 kraja sva 252 numerička očitanja za $E,Z,Z/E$ iz [CORE40](../RAW-H12-DISSIPATION40/README.md) upadaju u pripadajuće ograde.

[Provjera konvolucije](verify43.py) podudara se sa svim zapisima za 16 odabranih ćelija. Na svakoj su uspoređeni kubik, izlazno polje, puni rezidual sa svim izlazima na razini spremljenih ograda, momenti i ograde vremenskih derivacija. [Brža rekonstrukcija](replay.cpp) služi samo obnovi referentnog kubika. Rezidual dolazi iz punog računa. LAP44, profinjenje i bilanca provedeni su lokalno, odvojeno od pet poslova BLOCK43.

Za ponavljanje iz ovog direktorija potrebni su Python 3.12 s uključenim provjerama, g++ na 64-bitnom Linuxu s poretkom bajtova little-endian i Matplotlib za graf.

~~~bash
(cd ../RAW-H12-WINDOW39 && g++ -std=c++17 -O3 -shared -fPIC kernel.cpp -o kernel.so)
(cd ../RAW-H12-TRANSFER41 && g++ -std=c++17 -O3 -shared -fPIC cube.cpp -o cube.so)
g++ -std=c++17 -O3 -shared -fPIC replay.cpp -o triads.so
python3 ../RAW-H12-TRANSFER41/self42.py r24 --fast
python3 select43.py --fast
for key in swap early late deep
do
  python3 run43.py "$key" --fast
done
python3 verify43.py
for key in base swap early late deep
do
  python3 lap44.py "$key"
done
python3 audit43.py
python3 refine44.py
python3 balance44.py
python3 plot43.py
~~~

Uz preuzete izvorne ZIP-ove u direktorijima ci42 i ci43 programu audit43.py predati zajednički nadređeni direktorij. U svim ostalim slučajevima program provjerava otiske reproduciranih izlaza prema arhiviranim otiscima.
