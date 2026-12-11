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

## FT29-A01 — 11.12.2026.
[FT29-A01](findings/FT29-A01.md): #356 run 48758563405 7/7 SUCCESS after syntax fix. 7 ZIP archives CRC PASS, 3752 valid samples, 7000 forecasts and 153 sampled sign changes replayed; no full field checkpoints in those archives. TG32 vs TG32fine 0/612 sign mismatches; TG32 vs TG48 61/612, spatial convergence not closed. Early TG pressure ablation result is not universal. Derived exact Galerkin residual correction and reflection-based bound for material beta/beta'; 4/4 local floating checks, max corrected defect 9.10e-12. Native Core envelope and GitHub projection replay configured separately, results pending at authoring. Previous FT28-A02 merged via #355 at bc01df9190d96d9c738daa1a850a28a0cd41dfd1 and reread. Next priority: bound g,C,q along a common path, obtain new fine resolution/checkpoint only if existing data inadequate, then apply to FT26-04/05 moments. Do not duplicate #356 or claim continuum proof. R³ UNKNOWN.


## FT29–FT30 — aktualna kontrolna točka, 11.12.2026.
FT29-A01: [CI 48761142057](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48761142057) SUCCESS, oba posla projection/core. PR #357 normalno spojen, merge commit a1c21fae7d38dbae8c294b60020279bfd0d55eb3; nalaz pročitan iz maina. Izvorni FT29 statusi iznad ostaju povijesni.
[FT30-GND01–09](findings/INDEX.md#ft30--geometrija-naprezanje-i-vremenski-odziv-11122026) čine povezani slijed geometrija → prijenos → dinamika usklađenosti → stresna bilanca → odziv → rezidual. Pojedinačni nalazi su u mainu. GND07: fiksna l>0 ograda za filtriranu vrtložnost na R³, ne uniformna prema l→0. GND08: četiri uparena kandidata intervala. GND09: osam pokretanja, 8112 uzoraka, oba adaptivna N24/32 random ν=.08 odabrala .025 segmente, 19/23 opažena odziva s kandidatom gornjeg kraja; bez resetiranja r ili z prema DNS. Plivajuća aritmetika, ne formalno certificirani intervali. Sljedeći prioritet je pooštriti ogradu putanje višerednim referentnim segmentom i usmjerenim zaokruživanjem, zatim puni kontinuumski rezidual i nove nezavisne početne uvjete, l i ν. Ne duplicirati završene pokuse bez nove dijagnostike.
Puni PDF ostaje 2.8; FT29-A3 i FT30 tekstualne dopune imaju vlastite izvore. Prije daljnjeg rada provjeriti novije paralelne zapise/PR-ove. Ne prihvaćati #347 pojedinačne Core ishode samo iz zelenog CI; #348/#347 nalazi obuhvaćeni GND01, nije nužno spajanje runtime grana. R³ UNKNOWN.

## FT30-GND09-R — 11.12.2026.
[Egzaktna racionalna dopuna](findings/FT30-GND09-full-residual-response.md): puni neodrezani T³ rezidual i pogreška filtrirane putanje daju prvi 1% relativni odziv amplitude Taylor–Green u (.075,.085), za ℓ=.3, ν=.02 i X0=(π/2,π/2,0). Zasebno od GND09 adaptivne plivajuće Galerkin kampanje. Nema novog dugog DNS. Sljedeće spojiti adaptivnu jednostranu stabilnost i pun rezidual, kontrolirati zaokruživanje i više skala. #357 je u međuvremenu spojen prema prethodnom main zapisu; njegov CI ne verificira GND09-R. Globalna regularnost R³ UNKNOWN.

GND09-R kontrolna točka: [PR #359](https://github.com/Frane12/DRNAS-GENESIS/pull/359), head 9c6f8b9086889ffd1a446c473eb767d090d82c90, [run 48770752797](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48770752797) IN_PROGRESS pri provjeri. Dva posla: egzaktna ponovna konvolucija i neovisna Core afina provjera pragova (Core ne provjerava puni PDE izvod). Pri sljedećem ciklusu očitati stvarne ishode, provjeriti head i mergeability; ne duplicirati run. PDF 2.8-GND09 i ZIP lokalno isporučeni, binarni repo prijenos nije izvršen.

## FT30-GND10 — 11.12.2026.
[Puni adaptivni rezidual](findings/FT30-GND10-full-adaptive-response.md): novi slučajni seed 20261214, ν=.08, l=.3, H=.1, η=.01; osam završenih pokusa, 4512 uzoraka. Uključivanjem odbačenih modova N16 gornje granice padaju 21/23→6/23; N24 puni 20/23, N32 puni 22/23. N16 adaptivni budžet nije prošao. Vremenska kontrola N32 daje max razliku q 6.13e-11; prostorna N24/N32 2.71e-4. Ograde plivajuće, R³ UNKNOWN. Sljedeće intervalna evaluacija i pooštravanje putanje, H^-1 rezidual s viskoznom apsorpcijom, novi neovisni uvjeti. GND09-R run 48770752797 završio exact SUCCESS, core FAILURE; #359 nije ovim ciklusom spojen niti je uzrok Core koda 1 utvrđen. Ne duplicirati uspješnu egzaktnu provjeru; prvo pregledati artifact 16516557365.

## FT30-GND11 — 11.12.2026.
[Viscozna kontrola](findings/FT30-GND11-viscous-residual.md): egzaktni komparator r<=exp(St)[sqrt(r0²+J)+A], J=integral ||R_H||_{dot H^-1}²/nu, A=integral ||R_L||₂. Šest novih evaluacija, 3024 krajnja uzorka; tri postojeća GND10 DNS traga ponovno korištena, bez nove DNS. Čista H^-1 apsorpcija daje šire r (3.424/2.650/1.872 puta za N16/24/32); minimum vraća L² rezultat 6/20/22 od 23 opažena odziva. Negativan nalaz ne generalizirati na sve tokove. Sljedeće pooštriti višerednu putanjsku ogradu i intervalno evaluirati puni rezidual, tek onda nova polja i skale. R³ UNKNOWN.

## FT30-GND12 — 11.12.2026.
[Kubična putanja](findings/FT30-GND12-cubic-path.md): četiri evaluacije istog GND10 polja, 2496 uzoraka, 0 opaženih povreda, r i arhivski q identični prethodnima. N16/24/32 broj kandidata 8/21/23 od 23; N32 pri δ=.005 medijalna putanjska ograda z smanjena 70.55x, ograda q 20.09x. Pri δ=.0025 N32 23/23, medijalna širina intervala .0025; 24. čestica bez odziva prema plivajućoj ogradi. Sljedeće intervalno certificirati puni rezidual i Hermiteovu putanju za nesimetričan primjer, potom nezavisni početni uvjeti, ν i l. Nema nove DNS ni Core provjere. R³ UNKNOWN.

## FT30-GND13 — 11.12.2026.
[Racionalni odziv pokretne čestice](findings/FT30-GND13-rational-moving-response.md): novo trodimenzionalno polje u0=(sin(y)/10+sin(2z)/30,sin(z)/15,sin(x)/20), ν=.5, ℓ=.3, X0=(π/2,0,0). Puni neodrezani rezidual i racionalne ograde putanje, q i kontinuiranog praga daju 1/80<T_1%<13/1000; 2 lokalne egzaktne evaluacije i tri odvojene DNS kontrole, 39/39 krajnjih usporedbi bez povrede. Mali amplitudni i viskozniji podatak nije GND10 slučajni primjer; nema nove zasebne CI/native Core provjere. Sljedeće egzaktna kubična putanja i jača nelinearnost, različite ν i ℓ te lokalizirani puni R³ rezidual. R³ UNKNOWN.

## FT30-GND14 — 11.12.2026.
[Amplitudno-viskozni pregled](findings/FT30-GND14-amplitude-viscosity.md): isti GND13 oblik i ℓ=.3, jedanaest racionalnih računa, 463 segmentna zapisa; 10 strogih obostranih intervala, jedan strogo bez odziva do .1. Za A16 ν=1/32 interval (.025,.028), za A8 ν=1/128 (.055,.059). Devet DNS kontrola, 495 krajnjih usporedbi bez povrede. Parametri ne daju neovisne geometrije; egzaktno amplitudno-vremensko skaliranje. Nema zasebne CI/native Core provjere. Sljedeće drugačiji početni oblik, više skala, intervalna višeredna putanja i lokalizirani puni R³ rezidual. R³ UNKNOWN.
