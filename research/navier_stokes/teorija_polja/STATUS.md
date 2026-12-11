# Kontrolna točka — 11.12.2026.

**Posljednji dokumentirani slijed ove kampanje:** FIELD-INTERFACE24 ([izvor](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7613120470)). Prije izvršenja provjeri novije zapise #291, #153, aktivne PR-ove, stvarne head SHA i CI; ovo nije pretpostavka da nema novijeg rada.

Main je u međuvremenu dobio sintezu 2.8 i pokusni ZIP u commitu b680d9b0aa988ef5861c87daf86393d698e6354e. Prije izbora novog pokusa obvezno pregledati njihove nalaze, novije #291 zapise i aktivne grane. Sljedeća obveza ispod je otvorena u slijedu INTERFACE24, ne tvrdnja da ima prednost nad novijom evidencijom.

## Jedna sljedeća obveza: zajednički advectirana materijalna ploha
Na istom neforsiranom periodičkom NS restartu t=1.20, nu=.04, N96, dvije susjedne kocke stranice .6 iz INTERFACE24 (zajednička ploha kroz x[20]), pratiti istu plohu i sve vanjske plohe uz materijalne volumene. Prvo pronaći lokalni ZIP i checkpoint, provjeriti SHA256 i kod; ako nedostaju, dohvatiti odgovarajući izvorni arhiv, ne pretpostaviti dostupnost. Usporediti dt i prostornu rezoluciju neovisno, gustoću volumne i površinske kvadrature, Nansonovu transformaciju normale i površine, det F, divergenciju, energijsku stabilnost, spektralni rep i Galerkinov ostatak. Usporediti integral stopa s izravnim promjenama e_i i energije središta, recipročne sile i ukupni rad, uz negativne kontrole p+=konstanta, Galilejev pomak i egzaktno smicanje. Prije izvršenja odredi tolerancije i potvrdi da nema aktivnog duplikata.

## Razlike koje se ne smiju izgubiti
- a=tr(B²)-1/3 nije W (prostorni gradijent geometrije), niti enstrofija ili energija.
- Zatvorena materijalna bilanca ne ovisi o referentnom tlaku. Pojedinačni tlačni rad otvorene plohe može promijeniti predznak pri p+=konstanta.
- C_ij=(c_j-c_i)·F_ij je potpisana pretvorba između unutarnje energije i energije središta za par, ne samostalni jedinstveni fizički transfer.
- Lokalna obnova W pri N96 još nema kasnu uparenu N128 potvrdu. Kvadratura nije DNS rezolucija. Oznake 160/416 nisu neovisne.
- Uparene simulacije T³ nisu dokaz na R³. Neovisni audit, kumulativni globalni kriterij i potpuna klasifikacija formula ostaju otvoreni.

**Status:** prethodni zapisi imaju pojedinačne statuse; novi test deformiranih ploha NOT_RUN u ovom dokumentacijskom ciklusu. Native Core nije pokrenut ovim PR-om; main solver i dokazna memorija nisu mijenjani. Globalna regularnost UNKNOWN.
