# Kontrolna točka — 11.12.2026.

**Posljednji dokumentirani slijed ove kampanje:** FIELD-INTERFACE24 ([izvor](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7613120470)). Prije izvršenja provjeri novije zapise #291, #153, aktivne PR-ove, stvarne head SHA i CI; ovo nije pretpostavka da nema novijeg rada.

Main je u međuvremenu dobio sintezu 2.8 i pokusni ZIP u commitu b680d9b0aa988ef5861c87daf86393d698e6354e. Prije izbora novog pokusa obvezno pregledati njihove nalaze, novije #291 zapise i aktivne grane. Sljedeća obveza ispod je otvorena u slijedu INTERFACE24, ne tvrdnja da ima prednost nad novijom evidencijom.

## Glavni prioritet prema aktualnoj sintezi 2.8
Iz jednadžbe predvidjeti trajanje promjene stope vrtložnosti kroz obrat i obnovu, uz zasebno praćenje tlaka, istezanja i viskoznosti (izvor: glavni README). Pročitati [registar FT27/ACTIVE17–18](DOPUNA_2_7_REGISTAR.md), pokusne podatke 2.8 i najnovije #291 zapise; usporediti što je već pokrenuto. Ne poistovjetiti slobodnoprostornu aproksimaciju s R³ dokazom.

## Otvorena obveza geometrijsko-energetskog slijeda: zajednički advectirana materijalna ploha
Na istom neforsiranom periodičkom NS restartu t=1.20, nu=.04, N96, dvije susjedne kocke stranice .6 iz INTERFACE24 (zajednička ploha kroz x[20]), pratiti istu plohu i sve vanjske plohe uz materijalne volumene. Prvo pronaći lokalni ZIP i checkpoint, provjeriti SHA256 i kod; ako nedostaju, dohvatiti odgovarajući izvorni arhiv, ne pretpostaviti dostupnost. Usporediti dt i prostornu rezoluciju neovisno, gustoću volumne i površinske kvadrature, Nansonovu transformaciju normale i površine, det F, divergenciju, energijsku stabilnost, spektralni rep i Galerkinov ostatak. Usporediti integral stopa s izravnim promjenama e_i i energije središta, recipročne sile i ukupni rad, uz negativne kontrole p+=konstanta, Galilejev pomak i egzaktno smicanje. Prije izvršenja odredi tolerancije i potvrdi da nema aktivnog duplikata.

## Razlike koje se ne smiju izgubiti
- a=tr(B²)-1/3 nije W (prostorni gradijent geometrije), niti enstrofija ili energija.
- Zatvorena materijalna bilanca ne ovisi o referentnom tlaku. Pojedinačni tlačni rad otvorene plohe može promijeniti predznak pri p+=konstanta.
- C_ij=(c_j-c_i)·F_ij je potpisana pretvorba između unutarnje energije i energije središta za par, ne samostalni jedinstveni fizički transfer.
- Lokalna obnova W pri N96 još nema kasnu uparenu N128 potvrdu. Kvadratura nije DNS rezolucija. Oznake 160/416 nisu neovisne.
- Uparene simulacije T³ nisu dokaz na R³. Neovisni audit, kumulativni globalni kriterij i potpuna klasifikacija formula ostaju otvoreni.

**Status:** prethodni zapisi imaju pojedinačne statuse; novi test deformiranih ploha NOT_RUN u ovom dokumentacijskom ciklusu. Native Core nije pokrenut ovim PR-om; main solver i dokazna memorija nisu mijenjani. Globalna regularnost UNKNOWN.

## Nastavak FT28 — 11.12.2026., audit
[FT28-AUDIT01](findings/FT28-AUDIT01.md): #353 run 48737829275, 6/6 SUCCESS, ZIP-ovi/aritmetika ponovno provjereni. #352 prvi run 48737511682 odbijen, ispravljen head 42ca802b06f79d5bf982ecf1fec49172613157ac, run 48741209432 SUCCESS, 2 uvjetne implikacije, 2 relaksirana racionalna protuprimjera, 1 otvorena PDE obveza; neovisni Fraction audit PASS. Ne duplicirati završene pokuse. Sljedeće: oštrija intervalna ograda ostatka iz početnog stanja, potom materijalni obrat uz zasebne potpisane izvore i postojeće arhive. FT28-A01 gruba konačnomrežna ograda daje 0/936 certifikata. R³ UNKNOWN. Ovaj dodatak nije potpuna zamjena PDF-a 2.8 niti admission.

## Nastavak FT28-A02 — 11.12.2026.
[FT28-A02](findings/FT28-A02.md) daje lokalnu rezidualnu ogradu ||u-p||₂ i kubnu ogradu pogreške F, ne ovisnu o budućim snimkama. Lokalno 4 racionalna računa: N24 strogo F(.145)<0 i F(.155)>0, N24/N32 F(.2)>0. Arhivske vrijednosti #353 ponovno provjerene bez nove DNS. N32 uski interval lokalno nedovršen, N48 NOT_RUN; CI predviđen za oba kraja na 24/32/48. Slučajno polje h=.1/.2 daje pregrubu plivajuću ogradu; sljedeće adaptivni restart i materijalni beta iz postojećih arhiva, zatim puni kontinuumski rezidual. Ne duplicirati #352/#353. Native novi NOT_RUN, R³ UNKNOWN.

CI dopuna FT28-A02: [48750949957](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48750949957) 6/6 SUCCESS, logovi svih šest poslova pročitani, egzaktno oba kraja na 24³/32³/48³; svaka ima barem jedan obrat u (.145,.155). Prethodni lokalni statusi iznad ostaju povijesni. Sljedeće adaptivni restart iz arhivskih checkpointa, materijalna stopa beta i puni kontinuumski rezidual. R³ UNKNOWN.

## Paralelni nastavak FT27 — ACTIVE20, 11.12.2026.
[FT27-ACTIVE20](findings/FT27-ACTIVE20.md): nesimetrični ulazi, oba predznaka K_N; odvajanje K_N i K_V obrtanjem osi. Kratki novi vremenski test poboljšava predikciju 1.217%→.149%; slabi signal nema dostatnu konvergenciju K_V. Sljedeće: N80 vremenski holdout, dt/L kontrola, četvrti član ili validirani ostatak. Ovo ne zamjenjuje FT28/FT29 ni otvorenu obvezu materijalne plohe; ne duplicirati #357. Native NOT_RUN, R³ UNKNOWN.
