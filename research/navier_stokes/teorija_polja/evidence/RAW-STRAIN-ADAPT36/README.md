# DRNAS CORE · STRAIN-ADAPT36

14. prosinca 2026. · Ciljano ponavljanje H05 i H12 · Periodični 3D Navier–Stokes bez sile

**H05 prolazi na 128 i 192 moda. H12 ostaje otvoren.** Zajedno s [prethodnim rezultatima](../RAW-STRAIN-POWER35/README.md) imamo šest različitih slučajeva s potpunim prolazom na barem jednoj ciljanoj konfiguraciji. To su H01, H02, H03, H04, H05 i H07. Izvorni HOLDOUT33 ostaje 2/12. U ovom smo pokusu ponovno računali dva poznata ulaza, s više postavki na svakom. Broj 6/12 mjeri kumulativnu pokrivenost poznatog skupa.

[Izvod i granica stalnog radijusa](DERIVATION.md) · [Sedam poslova CORE](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49230274568) · [Točni rezultati i kontrolni zbrojevi](ci.json) · [Dijagnostika](diagnostics.json) · [Profinjenje H05](ranked192.json) · [Podjela koraka H12](substeps.json)

## Što se mijenja na istom polju

Brojevi označavaju koliko je uzastopnih podintervala od 128 pokriveno. Svaki red koristi jednu referencu i sve izlaze njezine konvolucije. Prvi stupac metode odgovara zajedničkoj procjeni iz STRAIN-POWER35. U drugom se stvarni i imaginarni dio svakog para procjenjuju zajedno. Treći koristi i zajedničke smjerove više parova. Četvrti primjenjuje dodatnu usporedbu za kvadrat norme gradijenta na starim vrijednostima g i H, s novom ogradom m. Posljednji spaja oba poboljšanja.

| Ulaz | Modovi | POWER35 | Parovi | Smjerovi | Kvadrat | Zajedno |
|---|---:|---:|---:|---:|---:|---:|
| H05 | 64 | 80 | 83 | 94 | 96 | 108 |
| H05 | 128 | 101 | 104 | 120 | 121 | **128** |
| H05 | 192 | 128 | 128 | 128 | 128 | **128** |
| H12 | 74 | 4 | 4 | 5 | 4 | 5 |
| H12 | 138 | 8 | 8 | 9 | 8 | 9 |
| H12 | 240 | 10 | 10 | 11 | 11 | 12 |
| H12 | 320 | 12 | 12 | 13 | 13 | 14 |

### H05 prolazi na cijelom prozoru do t = 6,25

Obje ograde potpisanog rada moraju biti strogo ispod 29/250 = 0,116. Nazivnici, početno polje, viskoznost 0,01 i vremenska mreža ostaju isti. Prikazane su zaokružene vrijednosti. Odluke koriste racionalne ograde.

| Konfiguracija | Oštra | Glatka | Vršna ograda gradijenta pogreške |
|---|---:|---:|---:|
| 128 modova, zajedno | 0,02191596 | 0,02188839 | 0,04577057 |
| 192 moda, POWER35 | 0,01025738 | 0,01024241 | 0,05652629 |
| 192 moda, zajedno | 0,00725958 | 0,00724843 | 0,01781440 |

Na 128 modova svaki pojedinačni zahvat staje prije kraja. Kombinacija prolazi. Za 192 moda dodana su 32 konjugirana para po najvećoj ogradi gradijenta izostavljenog reziduala na punih 128 podintervala prethodne reference. Integral ograde gradijenta reziduala pada s 0,01367278 na 0,00590896, za 56,78 %. Na toj je referenci i prethodna procjena dovoljna za prolaz. Dvije konfiguracije potvrđuju isti ulaz.

### H12 i mjesto gubitka kontrole

Prozor je dug 50/9, uz viskoznost 0,005. Pratimo tri odvojena učinka.

1. **Pojačanje u vremenu.** Na 138 modova faktor prijenosa početne pogreške u skalarnoj usporedbi brzine pada s približno 63 864 na 1 687. Prvih 32 od 128 podintervala još daju 85,53 % završne ograde te usporedbe. Najveći pojedinačni doprinos dolazi iz 11. podintervala. Nastavak skalarne usporedbe iza prvog neuspjeha služi za analizu metode.
2. **Prostorni rezidual.** U 11. podintervalu na 138 modova izostavljeni modovi čine više od 99,999 % zbroja kvadrata Fourierovih ograda gradijenta reziduala. To nije udio energije fluida. Na referencu s 240 modova dodano je 40 parova prema prvih osam podintervala. Do kraja zajedničkog 12. podintervala integral ograde gradijenta reziduala pada s 0,02286311 na 0,01425926, a prenesena ograda gradijenta pogreške s 0,05659114 na 0,02713702. To je pad za 52,05 % na istoj vremenskoj točki.
3. **Granica provjere.** Na 320 modova prolazi 14/128 do t = 0,60764. U 15. podintervalu nužna veličina za jedan stalni radijus bila bi manja od jedan. Donja joj je ograda 2,47836. Čak ni savršeno pretraživanje stalnih radijusa ne može riješiti taj korak uz postojeći ulaz i usporedbu.

Ista kubična putanja i iste ograde po izvornom podintervalu omogućuju jeftiniju dodatnu provjeru. Dijelimo samo korak skalarne usporedbe. Ograda brzine i gradijenta prenosi se kroz svaki dio. Brojevi ispod izraženi su u jedinicama izvorne mreže.

| Dijelova po koraku na H12, 320 modova | Podjela od 15. podintervala | Podjela od početka |
|---|---:|---:|
| 1 | 14 | 14 |
| 2 | 14 | 14,5 |
| 4 | 14,5 | 15,25 |
| 8 | 14,75 | 15,625 |
| 16 | 14,875 | **15,75** |

Najdulji lokalno provjereni prefiks završava u t = 175/256 = 0,68359375. To je 12,30 % prozora. Naknadne podjele provedene su lokalno, odvojeno od sedam osnovnih poslova. H12 nema zaključak o radu na cijelom prozoru.

**Sljedeći prioritet** je usporediti dva izbora istog broja modova na H12. Jedan koristi sadašnji najveći izostavljeni rezidual, a drugi ponderira doprinos preostalim pojačanjem do zadanog trenutka. Treba unaprijed fiksirati broj modova, vremensku mrežu i kraj usporedbe. Zatim izmjeriti prenesenu ogradu na 12. koraku i duljinu pokrivenog prefiksa. Za procjenu generalizacije potreban je novi skup početnih polja.

## Provjera i ponavljanje

Svi su poslovi na [izvršenom commitu](https://github.com/Frane12/DRNAS-GENESIS/commit/69221b6942fbb78cac06fbc5346687c025b9c935) završili uspješno. Za svih sedam preuzetih arhiva provjereni su SHA-256, CRC, sadržaj JSON-a i podudaranje sa zapisnicima. Neovisna decimalna provjera skalarnih usporedbi s 85 znamenki pokrila je 1 857 prihvaćenih koraka kroz pet metoda. Isti se podinterval može pojaviti u više metoda. Dodatno je na 12 ulaza provjeren točan miješani identitet i provedeno 288 provjera smjerova. To su računske kontrole, uz potrebu za stručnom revizijom izvoda.

Iz ovog direktorija u repozitoriju s Python 3.12 i uključenim provjerama mogu se ponoviti ključni pokusi.

~~~bash
python3 verify.py --modes
python3 adapt.py H05-128
python3 adapt.py H05-192
python3 adapt.py H12-320
python3 diagnose.py H05-128 H05-192 H12-320
python3 substeps.py H12-320
~~~

[verify.py](verify.py) ponovno gradi [odabrane modove](modes.json). [adapt.py](adapt.py) podržava svih sedam oznaka iz [ci.json](ci.json). [artifacts.py](artifacts.py) kao argument prima direktorij sa sedam izvornih ZIP arhiva. Nakon izračuna svih konfiguracija [compare.py](compare.py) daje usporedbu iz [diagnostics.json](diagnostics.json), dok su podaci dodatnog profinjenja H05 sa 192 moda zasebni.

Ovo su dovoljne provjere konačnih prozora na normiranom periodičnom torusu. Neuspjeh ograde ne dokazuje singularnost. Iz prolaza se ne izvodi globalna regularnost na cijelom prostoru.
