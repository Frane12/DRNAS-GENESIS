# DRNAS CORE · STRAIN-POWER35

14. prosinca 2026. | Periodični 3D Navier–Stokes bez vanjske sile

**Na istoj referenci i s istim pragom prolazimo 4 od 12 slučajeva.** Dodatno prostorno profinjenje H07 daje peti pokriveni slučaj. Izvorni HOLDOUT33 i dalje ima rezultat 2/12. Metoda je razvijena nakon pregleda tog skupa pa 5/12 nije rezultat na novim neviđenim podacima.

[Pokretanje svih 12 slučajeva](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49227734941) · [Izvod](DERIVATION.md) · [Točni izlazi iz zapisnika i lokalne dopune](results.json) · [Kod](focus.py)

## Što smo promijenili

Na istoj kontinuiranoj kubičnoj referenci zadržali smo sve izlaze konvolucije reziduala. Nova procjena samointerakcije pogreške koristi kubični identitet za simetrični gradijent i sumu na beskonačnoj rešetki. Zatim iz istog identiteta dobivamo užu ogradu miješanog člana. Za normu gradijenta pogreške b i normu Laplaciana pogreške D doprinos samointerakcije omeđen je s (6/7)(bD)^(3/2). Viskoznost se koristi jednom. Sve odluke u kodu temelje se na razlomcima s vanjskim zaokruživanjem.

## Koliko uzastopnih podintervala od 128 prolazi provjeru

| Ulaz | Stara procjena | Nova samointerakcija | Uz užu miješanu procjenu |
|---|---:|---:|---:|
| H01 | 128 | 128 | 128 |
| H02 | 61 | 128 | 128 |
| H03 | 55 | 128 | 128 |
| H04 | 128 | 128 | 128 |
| H05 | 30 | 67 | 80 |
| H06 | 5 | 14 | 15 |
| H07 | 35 | 77 | 93 |
| H08 | 10 | 24 | 27 |
| H09 | 5 | 15 | 16 |
| H10 | 16 | 32 | 36 |
| H11 | 8 | 17 | 19 |
| H12 | 0 | 4 | 4 |
| Zbroj | 481 | 762 | 802 |

Zbroj je dijagnostika rada provjerivača. Duljina prozora ovisi o viskoznosti i K. Sve četiri konfiguracije s 128 podintervala prolaze i oštru i glatku varijantu rada ispod 29/250. H02 i H03 prolaze već s novom samointerakcijom. Drugi korak dodatno smanjuje vršnu ogradu pogreške na H02 s 0,04888 na 0,03262 i na H03 s 0,04899 na 0,03125.

[HOLDOUT34](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49227189899) odvojeno je pokrio H02 i H03 većim brojem prostornih modova. Te iste slučajeve ne pribrajamo dva puta.

## Usporedba vremenske i prostorne pogreške

I1 je integral gornje ograde norme gradijenta reziduala. Svaka usporedba mijenja jednu vrstu diskretizacije. Kod vremenskog profinjenja isti su prostorni modovi i isti završetak. Kod prostornog profinjenja ostaje 128 podintervala, uz još 32 konjugirana para po rangu izostavljenih modova prethodnog izračuna.

| Ulaz | I1 uz 128 podintervala | I1 uz 256 podintervala | I1 nakon prostornog profinjenja | Pad zbog prostora |
|---|---:|---:|---:|---:|
| H02 | 0,0109980 | 0,0109520 | 0,0031053 | 71,76 % |
| H03 | 0,0090903 | 0,0090494 | 0,0038043 | 58,15 % |
| H12 | 0,9598548 | 0,9537843 | 0,7719256 | 19,58 % |

H12 s 74 moda pokriva 4/128, a na sitnijoj vremenskoj podjeli 10/256. Sa 138 modova pokriva 8/128. Poseban pokus s 240 modova prvo uključuje sve početne nelinearne izlaze pa dodaje rangirane parove. Ograda gradijenta reziduala prve ćelije pada s 0,107976 na 0,005505. Pokriveno je 10/128 podintervala, do vremena 0,43403 od 5,55556. Postupak staje pri prvom neuspjehu. Nema prolaza za puni prozor. Na 138 modova integral g raste s 9,28 na 11,09 i pogoršava pojačanje pogreške. Treba pratiti i lokalnu deformaciju i izostavljene modove.

## Dodatne ciljane provjere

- **H07, ν = 0,01.** Na 50, 80 i 128 modova dobivamo 93, 120 i 128 od 128 podintervala. Završne ograde rada su 0,002265864 i 0,002265350 uz prag 0,116. Vršna ograda gradijenta pogreške je 0,014781 zaokruženo prema gore. To je zaseban lokalni proračun na već poznatom slučaju.
- **H05, ν = 0,01.** Na 64 i 128 modova pokrivenost raste s 80 na 101 od 128. Sljedeći korak je rangirati izostavljene modove na punoj referenci sa 128 podintervala. Stari rang dolazi s grublje reference od 64 podintervala.
- **Provjera.** Lokalno ponovljeni H02, H03, H05, H07 i H12 podudaraju se sa zapisnicima po I1, vršnoj ogradi, broju pokrivenih ćelija i dostupnim rezultatima rada. Odvojena kontrola skalarne usporedbe na 85 decimalnih znamenki obuhvatila je 1568 pokrivenih ćelija iz 14 konfiguracija. Dodatno je 12 egzaktnih provjera na kompleksnim Fourierovim polinomima potvrdilo faktore i predznake dvaju kubičnih identiteta. Ta kontrola služi pronalaženju računalnih pogrešaka. Ne zamjenjuje dokaz nejednakosti ili neovisnu stručnu recenziju.

## Ponovljivost

U ovom direktoriju pokrenuti Python 3.12 sa standardnom bibliotekom i uključenim provjerama. Pojedinačni izlazi sadrže racionalne ograde na svakom podintervalu. Za ponavljanje svih 12 slučajeva koristi se ista radnja kao u CI, po jedan poziv za svaki H01 do H12.

```bash
python3 identity35.py
python3 focus.py --case H02
python3 audit.py power_H02.json
python3 refinement.py --case H07
python3 prefix12.py
```

[refinement.py](refinement.py) podržava H02, H03, H05, H07 i H12. [prefix12.py](prefix12.py) radi dopunski test H12. [audit.py](audit.py) služi za usporedbu skalarnih putanja. Izlaz izračuna [results.json](results.json) sadrži 12 sažetaka iz zapisnika posla, odvojene ciljane provjere i trag H12. U tom zapisu prazno polje testa znači da prethodna provjera nije omogućila odluku.

Ovo su dovoljne provjere na konačnim vremenskim intervalima normiranog torusa. Neuspjeh ograde ne dokazuje singularnost. Ni potpun prolaz ne rješava globalnu regularnost na cijelom prostoru.
