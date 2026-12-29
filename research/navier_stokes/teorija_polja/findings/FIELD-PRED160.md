# FIELD-PRED160 · Od četveromodne faze do ograde prognoze

**29. 12. 2026. · DRNAS 4.1.2 · RESEARCH_ONLY · R³ OPEN**

[Rukopis, str. 1–14](../sustavi_4_0/predikcija_160/predikcija.pdf) · [Ulazi, kod i tablice](../sustavi_4_0/predikcija_160/README.md) · [Aritmetički model](../sustavi_4_0/predikcija_160/ROUNDING.md) · [Manifest s SHA-256](../sustavi_4_0/predikcija_160/manifest.json)

Početni main 8e127de, zaključani [protokol](../sustavi_4_0/predikcija_160/PROTOKOL.md) ff9a942. Ugrađeni nastavci 5ebfb3c, d2bc480 i 0f2691f. Istraživački kod i rukopis 6052230a34b99c362db9db84de8c09d84b40f381. PDF SHA-256 d7d0b295f8826ac1407327f5fd770ecf0a792dd90e76f0f625fcd9b9c2bc115b. MIX160 FP32, sjeme 1601, ν = 0,004, SHA-256 9d191c1ed6100b7e6e0b3cf72d3cf623875b337f61883dfe9a9ca06abaaa4c4a. Torus perioda 2π, prostorne sredine, puna Z = ‖∇u‖², energija U/2. Bez sile, ¾D₃ netaknuto.

## FIELD-PRED160-Q4 · Opažljivost

Na poznatom konačnom nosaču s poznatom sredinom faze do translacije određene su cijelom rešetkom relacija valnih vektora. Dokaz preko karaktera i eksplicitni protuprimjeri nalaze se na str. 2–3. Jedan četveromodni kut mijenja početni Z″ izvornog para za 18 između krajnosti. Novi par slaže se i do četvrtog reda uz različit Z‴. Racionalna advekcija, dvije formule te izravni trigonometrijski FFT 24³ i 30³, maksimalna apsolutna razlika 5,69·10⁻¹⁴. Na pet rekonstruiranih MIX160 presjeka dovoljni su odabrani tenzorski unosi reda dva i tri. Najveća relativna pogreška povrata 3,48·10⁻¹⁵, slaba otpornost nekih veza na prag.

## FIELD-PRED160-PDE · Ograda i neuspjeli prijenos na MAC

CORE i NEMESIS daju racionalni test suprotnih smjerova rasta na 0 < t ≤ 0,0003. Za susjedni par 573→574 prvo je poravnat položaj lica i primijenjen Lerayev projektor na K = 52. Puni rezidual iz početnog stanja, s vanjskim modovima i kubičnim usporednim profilom, daje ogradu Y = Z′. Pod dokumentiranim računalnim pretpostavkama Y(h) ∈ [7,259765, 7,260105]. Neovisni DFT s analitičkim ogradama za zaokruživanje dvaput je provjeren. Potrebna je vanjska revizija. RK4 daje 7,25993562. H² na K = 112 i 120 prolazi 10⁻⁶, kao i pola vremenskog koraka na 112. Tri grublja para padaju. Kod kontinuumskog izlaza na snimci 574 dobiva se 7,26424486, a razlika stanja H² prema PDE iznosi 0,00534742. Nema prijenosa ograde na MAC. Izravno ponavljanje diskretne tangente uspoređeno je s 5ebfb3c.

## FIELD-PRED160-ARC · Nasljeđivanje i prijelaz

Toplinski rastav zadržava križni član. Donja ograda akcije nakon translacija uključuje amplitudu, polarizaciju i fazne relacije. Neovisna ograda iz kuta na jediničnoj sferi koristi pad fizičke energije. Ograde iste akcije ulaze maksimumom. Na N320, ν = 10⁻⁸, kutna ograda 1528,96831 iz dvaju krajeva i 1817,30417 na 14 dijelova prema Simpsonovoj procjeni 1819,68143. Razlika dviju kvadratura za fizički višak iz d2bc480 iznosi 0,00637. Rotacijski produkt i izravna advekcija na četiri početna para modova, 15 presjeka u svakoj od tri diskretizacije, uključujući pola koraka i N352. Izvan početnog nosača na kraju je 59,67 % enstrofije. Riječ je o jednoj stvarnoj numeričkoj etapi. MIX160 nema potpuna polja na dva uzastopna točna rekorda.

Sljedeća provjera traži dva uzastopna dosega na jednoj putanji s potpunim profilima, odvojenim novim i zadržanim donorima, kontrolom pogreške mjerenja i gornjom ogradom iste kumulativne akcije. Cijena nelinearne reakcije nema status dodatne disipacije. Nova nativna kampanja NOT_RUN. Bez prijenosa u dokaznu memoriju.
