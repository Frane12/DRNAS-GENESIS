# DRNAS DRAGON-EYE01 — Zmajevo oko, Rogoznica

**Pilot 01 / 23.12.2026.** Zasebna 3D stratificirana Boussinesq dinamika; ne mijenja neforsirani NS/GENESIS dokazni put.

## Stvarna podloga

Batimetrija 2020: površina 9.904 m², najveća dubina 13,45 m, volumen 90.691,738 m³, srednja dubina 9,157 m. [Dominović 2023](https://doi.org/10.1016/j.ecss.2023.108420), [Panđa 2020](https://repozitorij.unizd.hr/en/theses/unizd%3A4202/show-file/0). Arhiv sadrži 20 izvorno vezanih podataka, šest lateralnih mjerenja (2023), pet događaja (1997/2011/2016/2020/2021) i 24 objavljena sidra iz 2019/2020. Izvorna mreža batimetrije i vremenski sinkronizirani profili/vanjsko forsiranje cijelog događaja nisu dobiveni. Analitički geometry_proxy odgovara A0,H,V, ali nije stvarna batimetrija niti domena simulacije.

[Pjevac 2015](https://doi.org/10.1128/AEM.02435-14): reproducibilno ekstrahirano 188 grafičkih vrijednosti iz vektorskih linija/oznaka Fig.1. To nisu izvorni sirovi instrumentni podaci. Na zajedničkoj dubini 0–13m, linearna jednadžba stanja daje:
- 20.6.2011. razliku gustoće dno–površina 4,132 kg/m³; srednji N² +0,003042 s⁻².
- 9.10.2011. 0,03145 kg/m³; srednji N² +0,00002315 s⁻² — približno 99,24% slabije, unutar nesigurnosti neutralnog stanja.
- 8.5.2012. 3,177 kg/m³; srednji N² +0,002339 s⁻².

Idealizirani model trenutačno homogenog sloja, s očuvanim salinitetom, daje lipanjski neutralni toplinski prag 14,55/153,73/545,62 MJ m⁻² za 2/8/13 m. Listopadski 2 i 8 m ne traže dodatno hlađenje u ovom modelu, 13 m oko 73,80 MJ m⁻². To nisu stvarni izmjereni tokovi ili vremena do prevrtanja; ne uključuju entrainment, promjenjiv volumen, vjetar, bočne tokove ni nelinearni EOS.

## Numerička jezgra i kontrola

Nelinearni 3D inkompresibilni Boussinesq MAC, stvarna diskretna projekcija tlaka, uzgon T/S, transport T,S,O₂ i pasivnog ukupnog RSS-ekvivalentnog traga, ne molekularna kemijska koncentracija H₂S. Izvodi i jednadžbe u model/README.md. Viskozna i molekularna/efektivna difuzija ilustrativne; gornja toplinska izmjena ilustrativna (500 W/m² nakon rampe), ne izmjereni meteorološki tok. Tlo i površina nepropusni i free slip, horizontalno periodični box. Bez kemijskih reakcija, pH, otplinjavanja, fotosinteze i karstne izmjene. Prirodni RSS nije H₂S; mjerenja se ne predstavljaju kao molekularna koncentracija.

**21 izvršena trajektorija**: 12 kratkih sintetičkih, 5 dugih sintetičkih (1800s), 4 kratka testa grafički izvedenih profila (120s). 12/12 regresijskih testova ponovno izvršeno. Izlazi uključuju E,Z, maksimalnu vrtložnost, P, viskoznu disipaciju D (s ν), Bω, APE, N², tlak/Hessijan, W4, magnitudnu i smjernu palinstrofiju te potpisani J u dugim i profilnim testovima. Norma tlaka je projekcijski dinamički tlak, ne cjelokupni izmjereni tlak. Centrirani enstrofijski budžet je aproksimacija, ne egzaktan diskretni identitet.

- U sintetičkom kratkom testu na 12×12×96 slabo raslojavanje uz hlađenje: N²min −5,805e−4 s⁻²; jako raslojavanje pri istom hlađenju +4,675e−4; bez hlađenja +7,014e−6. Vertikalni gradijent nije konvergirao 48→96→192; vremenska razlika pri polovljenju dt mala.
- Centrirani 30-minutni model razvija konvekcijski rast, ali proizvodi negativni trag i temperaturna/salinitetna prekoračenja raspona; rezultat nije fizikalno kvantitativno valjan. Sačuvan.
- Ograničeni konzervativni minmod + SSPRK2, isti fizički parametri, uklanja opažena prekoračenja; kvalitativni rast ostaje. Završni E 5,267e−5 m²/s² uz hlađenje, 8,20e−12 bez hlađenja; P−D≤0 u svim spremljenim točkama od 120–1800s za oba ograničena slučaja. Pozitivan neto izvor enstrofije u hlađenom slučaju dolazi od uzgona. Pri kraju P=1,843e−7, D=2,576e−7, Bω=1,490e−7 s⁻³. To je ilustrativni rezultat, ne dokaz globalne regularnosti.
- J_total može biti iznimno velik pri gašenju gotovo nulte enstrofije zbog normalizacije. Ne koristiti ga kao samostalni pokazatelj nestabilnosti. Količinski prostor nije konvergirao: centr. 12→16 na 96 z mijenja E oko 27%, vršnu ω oko 49%.
- Četiri testa s dva stvarna grafički izvedena početna profila (lipanj/listopad 2011., hlađenje/bez) koriste interpolaciju samo u 0–13m i dokumentirani mali sintetički poremećaj. Lipanjski završni E≈5,90e−11, listopadski ≈4,01e−9 m²/s²; razlika hlađenja i bez hlađenja tijekom 120s mala. Nema demonstriranog stvarnog prevrtanja. Lokalni N² znak iz digitalizacije može biti geometrijski očitan šum ili stvarni lokalni gradijent; ne zaključivati iz njega samog.

## Reprodukcija i arhivi

- DRAGON-EYE01-data-and-model.zip: izvor, kratki sintetički i graf-profilni CSV/JSON/NPZ, izvori i grafika, SHA manifest, testovi. PDF članci nisu redistribuirani; URL-ovi navedeni.
- DRAGON-EYE01-long-validation.zip: 5 dugih trajektorija, sirovi izlazi, v3/v4 izvor, grafika, svi prethodni testovi i metodologija.

Nakon raspakiravanja prvog arhiva:
```bash
cd model
python -m pip install numpy==2.3.5 scipy==1.17.0 matplotlib==3.10.8
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest -v test_model.py test_model_v3.py test_model_v4.py test_pjevac2015.py
python boussinesq_v4.py --n 8 --nz 16 --dt .15 --end 2 --sample .5 --out smoke
```

**FIZIKA FIRST:** dokazali smo numeričku konzervaciju i ilustrativnu razliku stabilnog/slabog raslojavanja, ne singularnost niti stvarno prevrtanje jezera. Validacija konkretnog događaja zahtijeva stvarni datirani atmosferski tok/vjetar, geometrijsku mrežu, profilni niz, graničnu razmjenu, nelinearni EOS i kemiju. Dulje ciljane testove tek nakon tih ulaza, ne prilagođavati parametre da bi unaprijed proizveli događaj.
