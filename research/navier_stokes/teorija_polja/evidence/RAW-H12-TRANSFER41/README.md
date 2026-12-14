# H12 · Potvrđeni pad enstrofije kroz 36 od 128 ćelija

14. prosinca 2026. · DRNAS CORE · TRANSFER41 i SELF42

**Uz pretpostavke kontinuirane usporedbe, na H12 dobivamo $Z'<0$ od nule do $t=25/16=1{,}5625$.** Na prethodnom izračunu granica je bila $3725/3072\approx1{,}212565$. Vrijeme pokriveno ogradom predznaka produljeno je za 28,86 %. Isti broj modova i isti vremenski korak omogućuju odvojenu usporedbu promjena.

[Matematički izvod](DERIVATION.md) · [Rezultati iz arhiva](results.json) · [Naknadna provjera predznaka](slope.json) · [CORE41, tri posla](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49239085410) · [CORE42, dva posla](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49239493042)

![Učinak pojedinih promjena na interval pada i dijagnostika ranijih pogrešaka](H12-41-42.svg)

## 1. Što je pomaknulo granicu

Periodički nestlačivi 3D tok bez vanjske sile ima isti početni podatak [H12](../RAW-HOLDOUT-SEGMENT33/protocol.json), sjeme 417150, viskoznost 1/200 i puni prozor 50/9. Svaka referenca ima 1 920 modova i 128 osnovnih ćelija. Na svakoj se skalarna usporedba dijeli na 16 jednakih dijelova. Zadržani su svi izlazi konvolucije reziduala. Prenose se ograde brzine i gradijenta pogreške.

| Usporedba | Ograda gradijenta pogreške nakon 24 ćelije | Kontrola pogreške u ćelijama | Strogi pad u ćelijama |
|---|---:|---:|---:|
| Ponovljeni CORE40 | 0,02129075 | 28,5000 | 27,9375 |
| Samo novi izbor modova | 0,02001299 | 28,8750 | 28,2500 |
| Samo zajedničke faze | 0,01488280 | 32,1250 | 31,8750 |
| Samo lokalizacija samointerakcije | 0,02010298 | 31,0000 | 29,2500 |
| Novi modovi i faze | 0,01399951 | 32,6250 | 32,3750 |
| Novi modovi i lokalizacija | 0,01897680 | 31,3750 | 29,5625 |
| Stari modovi, faze i lokalizacija | 0,01437032 | 35,8125 | 35,1875 |
| Novi modovi, faze i lokalizacija | **0,01354974** | **36,3750** | **35,7500** |
| Uz dodatnu ogradu iz brzine na istim izlazima | **0,01354974** | **36,3750** | **36,0000** |

[Odabir](choose.py) kreće od istih 960 modova i rangira 480 dodatnih parova po ponderiranom rezidualu do 16. ili 24. ćelije. Ostaje 935 zajedničkih od 960 parova. Prema zasebnim kontrolama najveći doprinos u 24. ćeliji daje [uporaba zajedničkih faza](phase.py). Na novom nosaču ograda deformacije u toj ćeliji pada s 2,6620 na 1,3836. Prednost [lokalizacije samointerakcije](self42.py) raste kasnije, kad raste i ograda pogreške. Ukupno je na kraju 24. ćelije ograda gradijenta manja za 36,36 %. To je poboljšanje procjene pogreške. Ne tvrdi se da je stvarna pogreška pala za isti postotak.

## 2. Bilanca u posljednjoj punoj ćeliji

Na svih 36 krajeva za najbolju konfiguraciju donja ograda $\int_0^t P$ je pozitivna, dok su gornje ograde za $Z$ i $Z/E$ ispod početnih vrijednosti. Na kraju 36. ćelije ograde zaokružene prema van daju

| Veličina | Donja ograda | Gornja ograda |
|---|---:|---:|
| Enstrofija Z | 0,273440 | 0,306737 |
| Z/E | 37,5324 | 40,8346 |
| Kumulativna proizvodnja | 0,039084 | 0,321773 |

Na svakoj točki pokrivenog prozora proizvodnja je ispod viskoznog gubitka. Pozitivni integral od početka ne nameće predznak proizvodnje u svakoj točki. U [dodatnoj provjeri](slope.py) na 576. podkoraku linearni doprinos smanjen je s 0,096799 na 0,036071. Gornja ograda $Z'$ tako se spušta s +0,050732 na −0,009996. Na 577. podkoraku dobiva se +0,012084. To je prva neodlučena gornja ograda. Najveći je doprinos tada ograda samointerakcije od oko 0,115914. Rezultat ne utvrđuje obrat toka.

Kontrola gradijenta nastavlja se do $t\approx1{,}578776$ i staje na sedmom dijelu 37. ćelije. [Granica prethodne metode](../RAW-H12-DISSIPATION40/DERIVATION.md) odnosila se na tada prenesene ograde. Nove putanje polaze od vremena nula i u polovicu 29. ćelije ulaze s drukčijim ogradama.

## 3. Gdje sljedeće smanjiti pogrešku

[Test osjetljivosti](sensitivity.py) u šest zasebnih izračuna hipotetski prepolovi ograde amplituda reziduala u četiri uzastopne ćelije. Kvadratni izvori smanjeni su na četvrtinu. Na svim drugim ćelijama ostaju izvorni podaci. Učinak na ogradu gradijenta nakon 24. ćelije iznosi 0,25 %, 0,90 %, 3,25 %, 8,06 %, 15,21 % i 23,70 % redom od prve do posljednje skupine. Ti postoci nisu aditivni.

Sljedeći ciljani pokus je na istoj referenci stvarno smanjiti rezidual u ćelijama 21–24, zatim ponovno izmjeriti prenesenu ogradu na 24., 32. i 36. kraju. [Dijagnostički izračun](sensitivity.json) sam po sebi ne produljuje provjereni interval.

## 4. Revizija i ponavljanje

[Revizija](audit41.py) provjerava četiri [izvorne arhive](archives.json), SHA-256, CRC, slijed radijusa, predznake i 4 107 prihvaćenih podkoraka kroz osam putanja. Svi su izlazi identični lokalnom izračunu. Svih 140 zajedničkih intervala s više procjena ima neprazan presjek. Na 36 dostupnih krajeva svaka od prethodnih [numeričkih putanja 80³ i 96³](../RAW-H12-DISSIPATION40/README.md) ima svih 108 uspoređenih vrijednosti za E, Z i Z/E unutar pripadnih ograda. Te su simulacije iz CORE40. Dodatna numerička kontrola na 12 sredina ćelija daje najveću razliku maksimuma norme deformacije od oko 0,000000855 prema [zasebnoj transformaciji](checkgrid.json).

Za ponavljanje iz ovog direktorija upotrijebiti Python 3.12 s uključenim provjerama i g++ na 64-bitnom Linuxu. Za zasebnu numeričku provjeru potrebni su NumPy i SciPy, a za graf Matplotlib.

~~~bash
(cd ../RAW-H12-WINDOW39 && g++ -std=c++17 -O3 -fPIC -shared kernel.cpp -o kernel.so)
g++ -std=c++17 -O3 -fPIC -shared cube.cpp -o cube.so
python3 choose.py --fast
for key in r16 r24
do
  python3 transfer.py "$key" --fast
  python3 self42.py "$key" --fast
done
python3 audit41.py
python3 sensitivity.py
python3 slope.py
python3 plot41.py
python3 checkgrid.py
~~~

Za usporedbu s izvornim ZIP-ovima staviti arhive u ci41 i ci42 prema imenima u archives.json pa programu audit41.py predati zajednički nadređeni direktorij. H12 je prethodno poznat slučaj. Izvorni HOLDOUT33 ostaje 2/12, kumulativno ciljano 6/12. Rezultati traže neovisnu stručnu provjeru. Cijeli prozor H12 i opća regularnost na cijelom prostoru ostaju otvoreni.
