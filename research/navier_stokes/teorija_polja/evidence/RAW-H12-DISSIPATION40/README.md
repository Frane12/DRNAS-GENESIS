# H12 · Kako daleko vrijedi ograda pada enstrofije

14. prosinca 2026. · DRNAS CORE · [WINDOW39](../RAW-H12-WINDOW39/README.md) i DISSIPATION40

**Za H12 strogi pad enstrofije sada je pokriven do vremena 1,212565.** Prethodna provjera [LOCAL38](../RAW-LOCAL38/README.md) dosezala je 0,607639. Na pet zasebnih numeričkih proračuna pad se vidi u svim uzorkovanim trenucima do 5,555556. Za nastavak iza provjerene granice treba bolja kontrola pogreške.

[Izvod i granica metode](DERIVATION.md) · [Rezultati](results.json) · [Provjera nastavka](limit.json) · [WINDOW39, 5/5](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49236592337) · [DISSIPATION40, 5/5](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49237054642)

![Pad enstrofije i usporedba istezanja s viskoznim gubitkom na H12](H12.svg)

## 1. Isti fizički ulaz u svim pokusima

H12 iz [HOLDOUT33](../RAW-HOLDOUT-SEGMENT33/protocol.json) ima sjeme 417150, pet početnih konjugiranih parova, $K=6$, $\nu=1/200$, $T=1/(\nu K^2)=50/9$ i $h=T/128=25/576$. Promatramo puni periodički nestlačivi 3D tok bez vanjske sile. U izračunu ograda konačan je broj modova reference. Uključeni su svi izlazi konvolucije reziduala. Nepoznata pogreška može imati beskonačan spektar.

Stupci daju broj uzastopnih izvornih ćelija od mogućih 128. U obje metode u tablici **samo se skalarna usporedba dijeli na 16 dijelova**. Referentni polinom i osnovna mreža ostaju isti za svaku usporedbu na jednom nosaču.

| Modovi | Stara kontrola pogreške | Nova kontrola pogreške | Novi interval sa Z′ < 0 | Vrijeme do kojeg je Z′ < 0 |
|---:|---:|---:|---:|---:|
| 320 | 15,75 | 16,1875 | 15,875 | 0,689019 |
| 480 | 17,8125 | 18,25 | 17,9375 | 0,778537 |
| 960 | 21,625 | 23,125 | 22,625 | 0,981988 |
| 1 920 | 26 | **28,5** | **27,9375** | **1,212565** |

Bez podjele, pri 1 920 modova stara kontrola prolazi 24 ćelije, a nova 26. Uz 16 dijelova sam dualni član daje 26,4375, sama tangenta 27,0625, oba zajedno 28,5. Time se razlikuje doprinos gušće reference od doprinosa nove jednadžbe. Odabir modova prilagođen je poznatom H12. Izvorni rezultat HOLDOUT33 ostaje 2/12, a dosadašnja ciljana pokrivenost 6/12.

## 2. Što se događa u fluidu

Na 1 920 modova prvih 28 krajeva zadovoljava sva tri uvjeta $\int_0^t P>0$, $Z(t)<Z(0)$ i $Z(t)/E(t)<Z(0)/E(0)$. Na 28. kraju, u $t=175/144$, interval za integral proizvodnje zaokružen prema van je [0,033956, 0,070405], a za enstrofiju [0,342652, 0,365837]. U tom trenutku možemo zaključiti da je enstrofija manja od početne. Strogi trenutačni predznak prestaje biti potvrđen jedan šesnaesti dio ćelije ranije.

Za dodatnu provjeru [zasebni računski program](dns.cpp) integrira sve zadržane modove Fourier–Galerkinove projekcije u rotacijskom obliku, s Lerayevom projekcijom, pravilom $3\max_j|k_j|<N$ i RK4. Čita izvorno polje H12. Izostavljeni modovi numeričkog proračuna nemaju intervalnu ogradu iza potvrđenog dijela.

| Mreža i broj koraka | Završni Z | Najveći uzorkovani P/(νJ) | Podaci |
|---|---:|---:|---|
| 48³, 128 | 0,033118477 | 14,346 % | [CSV](dns-48-128.csv) |
| 64³, 128 | 0,033155252 | 15,102 % | [CSV](dns-64-128.csv) |
| 64³, 256 | 0,033155252 | 15,102 % | [CSV](dns-64-256.csv) |
| 80³, 256 | 0,033154537 | 15,139 % | [CSV](dns-80-256.csv) |
| 96³, 256 | 0,033154613 | 15,142 % | [CSV](dns-96-256.csv) |

Na 96³ enstrofija pada s 0,70521493 na 0,03315461, odnosno za 95,30 %. Omjer $Z/E$ pada s 48,002 na 11,383. Simpsonova kvadratura daje proizvodnju 0,0841787 i viskozni gubitak 0,7562390. Razlika uz promjenu enstrofije zatvara bilancu do približno $5,9\cdot10^{-9}$. Energetski i enstrofijski identiteti pri istom odsječku spektra provjeravaju algebru programa. Sami ne mjere pogrešku prostornog odsijecanja.

Na 64³ prepolovljeni korak mijenja Z na zajedničkim vremenima za najviše $1,72\cdot10^{-8}$. Između 80³ i 96³ najveća razlika Z na zajedničkim vremenima je $2,38\cdot10^{-7}$, a završna relativna razlika oko 0,000231 %. Stupci sharp i soft daju uzorkovane vrijednosti derivacije potpisanog momenta uz pripadni dodatni član $31\nu K^2/32$ puta taj moment. Njihovi negativni uzorci ne zamjenjuju traženu provjeru rada na cijelom kontinuiranom prozoru.

## 3. Što točno sprječava nastavak

Na devetom dijelu 29. ćelije nužni uvjet za jedan radijus ima lijevu stranu barem 1,1192128439, a zahtijeva vrijednost manju od jedan. [Izvod](DERIVATION.md) obuhvaća i novu tangentu. Od istog prenesenog stanja dodatno usitnjavanje može dosegnuti najviše 28,657218 ćelija s ovim pravilima. Lokalna provjera dosegla je 28,645508 za pogrešku. Stoga je korisnije smanjiti ulaznu ogradu ranije u trajektoriji. Sljedeća usporedba treba zadržati 1 920 modova i mjeriti prenesenu pogrešku na 24. i 28. kraju pri odabiru modova na kasnijem dijelu prozora.

## 4. Provjera i ponavljanje

Za osam [arhiva](archives.json) provjereni su SHA-256, CRC i jednakost s lokalnim izlazima. [Revizija](audit40.py) obuhvatila je 6 708 prihvaćenih koraka kroz sve usporedbe, uključujući ponavljanja. Svih 108 presjeka s više ograda sadrži barem jednu zajedničku vrijednost. Na 28 dostupnih krajeva svih pet numeričkih putanja daje E, Z i Z/E unutar pripadnih presjeka. To je provjera konzistentnosti uz zajednički početni podatak. Analitičke pretpostavke i računalne ograde traže neovisnu stručnu provjeru. H12 do kraja prozora i globalna regularnost na cijelom prostoru ostaju otvoreni.

Za ponavljanje iz ovog direktorija koriste se Python 3.12 s uključenim provjerama, g++ i FFTW3 za numerički dio. Obje računske skripte mogu raditi i bez opcije --fast. Priloženi CSV-ovi omogućuju ponavljanje analize bez ponovne simulacije.

~~~bash
(cd ../RAW-H12-WINDOW39 && g++ -std=c++17 -O3 -fPIC -shared kernel.cpp -o kernel.so)
python3 ../RAW-H12-WINDOW39/panel.py
for key in base320 max480 weight480 weight960
do
  python3 ../RAW-H12-WINDOW39/window.py "$key" --fast
done
python3 dissipate.py rebuild --fast
for key in base320 weight480 weight960 weight1920
do
  python3 dissipate.py "$key" --fast
done
python3 limit40.py
python3 audit40.py
g++ -O3 -std=c++17 dns.cpp -l:libfftw3.so.3 -o dns
python3 initial.py >init.txt
for grid in '48 128' '64 128' '64 256' '80 256' '96 256'
do
  set -- $grid
  ./dns "$1" "$2" <init.txt >"dns-$1-$2.csv"
done
~~~

Za provjeru izvornih ZIP arhiva spremiti ih pod imenima iz archives.json u poddirektorije ci39 i ci40 pa pokrenuti python3 audit40.py s putanjom do zajedničkog direktorija. Za graf je dostupan [plot40.py](plot40.py), uz Matplotlib.
