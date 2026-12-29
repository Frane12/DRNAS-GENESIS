# Kontrolna točka — 13.12.2026.


**Dopuna 13.12.2026. u 22:33 Europe/Zagreb:** LOCAL-DONOR02 sada 4/6; preostali pozitivni 192³ i 256³ još rade. N128 uz samo prepolovljen dt daje razliku završnog M .0201434% i ranog max P_K4 .0204691%; svi dovršeni testovi i dalje padaju empirijski tail screen. Obrnuti 192³ nije profinjenje pozitivnog N128 podatka. [Novi sažeci i usporedba](evidence/CORE-AUDIT-BRIDGE11/donor02_update_2233.json), [tumačenje](findings/CORE-AUDIT-BRIDGE11.md#dopuna-13122026-u-223318-europezagreb--local-donor02-sada-46). PDF audit ima 7 stranica; izvornik RAW_DYNAMIC36 nije mijenjan.

## 13.12.2026. · CORE-AUDIT-BRIDGE11 — aktualna revizija

[Ciljani audit](findings/CORE-AUDIT-BRIDGE11.md) · [Podaci i offline reprodukcija](evidence/CORE-AUDIT-BRIDGE11/README.md).
Presjek 22:23 Europe/Zagreb: BRIDGE07 9/9, LOCAL-DONOR01 6/6, UNIFIED01 9/9 uspješno; LOCAL-DONOR02 još 2/6 (potvrđeno i 22:26). CONCENTRATION02 sada dovršen 12/12. Uspjeh izvođenja nije prolaz tail screena: LOCAL-DONOR01 0/6 i prva dva LOCAL-DONOR02 0/2; reverse UNIFIED01 još podrazlučen u visokim derivacijama.

UNIFIED01 izvještaj sada odvojeno broji negativan, pozitivan i nerazlučen predznak uz numeričku toleranciju, čuva raw count i sve integrale. Offline replay uklanja K6 roundoff iz negativnih događaja, a zadržava svih 7 stvarnih K2 negativnih uzoraka pri ν=.001. PDE/RK4 AST i sirovi podaci ostaju identični. BRIDGE09 dopunjen je naprijed invariantnim malim kritičnim režimom C≤h; ulazak proizvoljnog podatka u taj režim nije dokazan. Glavni BRIDGE08–10 izvodi i četiri posebna RAW-DYNAMIC36 racionalna prefiksa provjereni. M≈.004 je kratki opaženi broj, ne plafon: BRIDGE07 pri τ=1 daje .0441900581. Nova DNS, rerun i promjena rasporeda NOT_RUN. Globalni R³ most ovim radom nije dokazan.


## 13.12.2026. · FIELD-TRANSFER01

[Integrirani nalaz](findings/FIELD-TRANSFER01.md) · [Naredbe](transfer/README.md) · [Izvori](evidence/FIELD-TRANSFER01/manifest.json) · [Relacije](evidence/FIELD-TRANSFER01/relations.json)

Pet istraživačkih paketa pokriva ponderirani rad, trenutni tok, obrat neto snage, faznu simetriju i smjer smicanja. Za dva para valova moment M razlikuje polja koja imaju isti C₈ i istu početnu gustoću prijenosa. U osam ciljano odabranih graničnih pokusa četvrti red po amplitudi griješi u četiri predznaka. Šesti red naknadno pokriva prve četiri točke i pogađa četiri nove. Za jednu odvojenu periodičku putanju postoje računalno potpomognute ograde do 0,048.

Sljedeća provjera treba dodati treći val neovisne faze i odvojiti promjene mreže od koraka. Zadržati izvorni MINIMAL07/08 budžet za enstrofiju. RESEARCH_ONLY, NHC i native CORE NOT_RUN, regularnost ℝ³ UNKNOWN. Nema prijenosa u dokaznu memoriju.

## 13.12.2026. · CORE-RENEWAL-4-8-16

[Ponovno napajanje repa na skalama 4, 8 i 16](findings/CORE-RENEWAL-4-8-16.md) · [podaci i provjera](evidence/CORE-RENEWAL-4-8-16/manifest.json). U osam periodičkih proračuna skalirani potpisani rad opada na oba prijelaza u svih 278 nizova s punim prozorima. Zajedno s kraćim prozorima pregledano je 5 170 preklapajućih nizova. CORE je provjerio 16 diskretnih odluka. Na R³ ispitane su samo početne ograde deformacije. Jednolika kontrola u vremenu ostaje otvorena. Sljedeća provjera treba obuhvatiti unaprijed napunjen rep.

## Teorija polja fluida 3.0

[Glavni dokument](DRNAS_Teorija_polja_fluida_3_0.pdf) · [Nalaz FIELD-3-0](findings/FIELD-3-0.md) · [Manifest](evidence/FIELD-3-0/manifest.json)

Za navedeni početni uvjet na torusu izvod daje jednu promjenu predznaka neto snage pojasa na intervalu od 0 do 0,002. Numerička nultočka oko 0,00099998 leži u izvedenom rasponu. Isti početni modalni iznosi s promijenjenom fazom daju suprotan početni predznak. Izvod čeka stručnu provjeru.

Na 43 konfiguracije provjereni su pojedini dijelovi modela. Usporedba pet završnih polja daje relativno odstupanje do 1,64 × 10⁻¹⁵. U zasebnim dnevnicima za 256³ i 384³ veličina Q raste za 64,62 %. Procjene osjetljive na visoke frekvencije traže finiju mrežu. CLOSURE22 također pokazuje promjene predznaka na pojedinačnim putanjama pri promjeni mreže.

**Daljnji rad**

1. Za iste čestice odvojiti učinak spektralnog reza od interpolacije i ponoviti usporedbu uz manji vremenski korak.
2. Za opći podatak dokazati ili opovrgnuti pretpostavku o kratkotrajnom radu na svim dovoljno finim skalama sa str. 7. Kontrola konačnog broja pojasa nije dovoljna.
3. Za trogaussovski podatak na ℝ³ izračunati intervalne ograde sa str. 15–16 i provjeriti sve premise prije odluke o nastavku.

Status opće regularnosti ostaje **OPEN**, za ℝ³ **UNKNOWN**. U ovoj dopuni izvorni Core ima status **NOT_RUN**. Dokazna memorija ostaje neizmijenjena.

## Prethodni presjek i redoslijed nastavka od 11.12.2026.

Polazište ove dopune bio je main SHA `e339c798f222d767b45ac518b64a9aa9566eb865`, s nalazima [parne deformacije](findings/FIELD-PAIR-DEFORMATION.md), [parnih obnova](findings/FIELD-PAIR-RENEWAL.md), [tlačnog istezanja](findings/FIELD-PRESSURE-STRETCH-EVOLUTION.md), [spektralnog napajanja](findings/FIELD-SCALE-FEEDING-CAPACITY.md) i [normaliziranog obrata](findings/FIELD-NORMALIZED-RATE-TURN.md). Aktualni main dodatno uključuje [prostorni doseg tlaka](findings/FIELD-PRESSURE-RADIUS.md), [kvadrupolnu koherenciju bliskog tlaka](findings/FIELD-PRESSURE-COHERENCE.md) i [promjenjivi odziv signala i prijamnika](findings/FIELD-SIGNAL-CAPTURE.md), uz otvorene prostorne i domenske provjere. [Integrirana sinteza 2.9](DRNAS_Sinteza_2_9_EXIT04.pdf) povezuje ranije nalaze s FT31-N/O, materijalnim tlakom i uvjetnim Lyapunovovim izlazom Corea; cjelovita sinteza 2.8 ostaje sačuvana iza dopune.

**Core 0.41.24-candidate:** neovisni racionalni auditor dobiva dodatni `lyapunov_energy_budget` iz već prihvaćenih punih panela. Osnovni prvi-dodirni kriterij i izlaz ostaju isti; auditor ne provjerava PDE provenijenciju panela, ne pokreće DNS i ne prihvaća teorem. Tlačno-vrtložni, parni i modalno-fazni kanali nisu u skalarnoj funkciji i uneseni su kao zasebne otvorene stavke u `roadmap.json`.

**Potvrđeno matematički važno:** tlakni član `B_p = -∫ ω·(Hess p)ω dx` može imati oba predznaka. Lokalizacija daje glatke, konačnoenergijske početne primjere na R³; to isključuje unaprijed pretpostavljen povoljan tlakni predznak, ali nije R³ simulacija ni dokaz regularnosti. Za parove vrijedi egzaktni log-identitet i budžet `C₊`, no konačan uzorak parova nije gornja ograda za `||∇u||∞`.

**Sljedeći prioriteti:** (1) neovisno recenzirati R³ lokalizaciju predznaka i PDE premise; (2) izvesti intervalno certificirani potpisani proračun `Aₛ, Bₚ, νV` i apriorno omeđiti `∫[b]₊dt`; (3) tražiti uniformnu ogradu `C₊`, ne izvoditi je iz globalne L² bilance; (4) zadržati materijalnu plohu i tlačnu linijsku kvadraturu u odvojenom ugovoru; (5) za spektralni rep omeđiti promjenu modalnih smjerova i fazne korelacije kroz vrijeme; (6) omeđiti pozitivan višak χ u viskoznom vremenu τ i jasno odvojiti q_Z=I/G od parnog q=e/ℓ². Globalna regularnost proizvoljnih glatkih podataka na R³ ostaje **UNKNOWN**. Najnoviji spektralni audit pokazuje da kapacitet trenutačnog izravnog izvora nije zatvoreno gašenje, a fazno rekonstruirana polja nisu putanje; CI-kontrolirane evolucije i uniformna ograda modalne reorganizacije i apriorni budžet ∫[χ_turn−1]₊dτ ostaju sljedeći most.

Raniji PR-ovi #372–374 su odvojeni; njihovi raniji zeleni workflowi ne zamjenjuju CI ovog točnog integracijskog heada.

## Arhivirani checkpointi i povijesni operativni zapisi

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

## FT30-GND15 — 11.12.2026.
[Mješoviti pregled](findings/FT30-GND15-mixed-geometry-scale.md): 17 racionalnih računa punog periodičkog reziduala na četiri jednostavne obitelji polja (uključujući oblique s rangom 2), 803 segmentna zapisa; 15 obostranih intervala, dva bez odziva kroz .1. Tri skale .2/.3/.45, više viskoznosti i položaja. Pet konfiguracija s tri DNS kontrole (15 pokretanja, 1140 usporedbi, bez povreda). Novi lokalizirani Gaussov solenoidalni podatak: pet periodičkih pokretanja na domenama 8/12/16, odvojene prostorne i vremenske kontrole; max razlika q na zajedničkim uzorcima pri 12→16 oko 1.96e-6, prvi uzorkovani odziv .01375 na finijem vremenskom koraku B8/N48. Izvedene egzaktne konstante R³ Gaussova filtra C0=(4πℓ²)^(-3/4), C1=C0/ℓ u operatornoj ogradi. Ovo nije pravi R³ numerički certifikat; sljedeće neperiodički puni rezidual i pogreška periodizacije, potom generičniji podatak s mješovitim fazama. Ne duplicirati završene pokuse. Nema zasebne CI/native Core provjere. R³ UNKNOWN.


## A3–A22 — paralelni paketno-kontrakcijski slijed (11.12.2026.)
[Registar A3–A22](findings/A3-A22-R3-CONTRACTION-LEDGER.md) čuva formule, numeričke statuse, promašaje, granice i hashove. A19 u ponovljenom N64 pokusu obuhvaća 59165/59165 relevantnih središta, uključujući ranijih 291; A20 prenosi kontrakciju uz dovoljnu relativnu rezidualnu ogradu; A21 dobiva uniformnu r² ogradu; [A22](findings/A22-R3-UNIFORM-GRADIENT.md) daje uvjetnu r⁴ ogradu na R³ iz kontrole chi¹(e), analitičku Gaussovu referencu i četiri nova periodička pokusa. GND11-CRITICAL #360 (odvojen od GND11-viscous u mainu) nije ovim zapisom spojen. Native Core NOT_RUN, intervalni DNS NOT_RUN, R³ UNKNOWN. Sljedeće A23: segmentni puni rezidual, viskozno prigušenje u Duhamelovoj procjeni, relativna kontrola i degeneracija u nulama referentnog gradijenta; ne preskakati aktivni GND15/GND11-CRITICAL ni njihove otvorene obveze. Ne ponavljati arhivske pokuse bez novog kriterija.

## FT30-GND16 — 11.12.2026.
[Neperiodički Gaussov odziv na R³](findings/FT30-GND16-R3-heat-reference.md): izravna relativna energetska ograda punog R³ reziduala toplinske reference, bez periodizacije, i racionalni intervali prvog filtriranog 1% odziva (.0219,.0224) za A=10^-6 te (.0204,.0241) za A=10^-5. A=.01 i A=1 nisu obostrano certificirani do .03; izvorna amplituda GND15 ostaje otvorena. Tri periodičke DNS kontrole A=10^-5, 96 usporedbi bez povrede; nisu dokaz R³. Sljedeće uključiti prvi nelinearni Duhamelov član ili lokalizirani solenoidalni polinom i pooštriti puni rezidual za veće amplitude. Zasebna CI/Core provjera nije izvršena. Globalna regularnost R³ UNKNOWN.

## FT30-GND17 — 11.12.2026.
[Prvi Duhamelov član](findings/FT30-GND17-first-picard-residual.md): R1=N(p0+d)-N(p0), puna neperiodička analitička L² ograda exp(32At+1467A²t²)(18824A³t²+247312A⁴t³). Pri H=.05 globalna ograda je oštrija od GND16 za A=.01/.1, lošija za A=1. Tri GND15 arhivske DNS putanje A=1, jedna nova A=.1; 104 uzorka. Na A1 max greška filtriranog q smanjena oko 14.94x, Picard predviđa isti uzorkovani prvi odziv kao DNS, na A=.1 smanjenje 145.33x na jednoj mreži. Periodički rezidual u evaluaciji nije puni R³ rezidual; nema egzaktne neperiodičke evaluacije d i putanje, ni novog R³ certifikata. Sljedeće pooštriti stvarne norme d/R1 i intervalno evaluirati neperiodički integral i putanju. Zasebna CI/Core provjera NOT_RUN. R³ UNKNOWN.

## FT30-GND18 — 11.12.2026.
[Pooštreni Gaussovi rezidual](findings/FT30-GND18-sharp-gaussian-residual.md): egzaktni oblik simetrične deformacije, racionalni Gaussovi integrali B0/B1/F0/F1, puni neperiodički rezidual prvog Picardova člana. Za A=1,H=.015 ograda r smanjena s 11.39792364 na .0099124273 (1149.86x); pri H=.05 na .31279871. Četiri periodička DNS pokretanja A=.5/1, N32/48, 84 uzorka, 0 opaženih prekoračenja; A=1 ponovljen zbog nove L² dijagnostike, nije dokaz R³. Na A=.5 q pogreška smanjena 29.43x. Egzaktni neperiodički Duhamelov integral i putanja još nisu intervalno evaluirani. Sljedeće zadržati poništavanja u R1, pooštriti B2–B4 i norme F(t), zatim intervalna putanja. Nema zasebne CI/Core provjere, R³ UNKNOWN.

## FT30-GND19 — 11.12.2026.
[Gradijentno poništavanje](findings/FT30-GND19-pressure-cancellation.md): 60-člani Gaussov potencijal i racionalno evaluirana norma F−∇φ na R³, egzaktni B2–B4 s međusobnim članovima. A=1,H=.015: nova r ograda .00634262214493 prema GND18 .00991242729806; pri H=.05 .18783491726738. Osam racionalnih evaluacija. Četiri arhivske dijagnostike, 84 zapisa, bez nove DNS; 80/80 nenultih zapisa ima pozitivan ukupni Gramov križni član, iako normativni jaz na kraju oko 22–23%, Leray uklanja oko 32–33% kvadrata norme zadržanog reziduala. Nije dokaz R³ projekcijskog postotka niti fizičke disipacije. Sljedeće intervalno evaluirati neperiodički filtrirani Picardov član i putanju; ne primjenjivati empirijski faktor poništavanja na puni R³. Nema zasebne CI/Core provjere, R³ UNKNOWN.

## FT30-GND20 — 11.12.2026.
[Neperiodički nelinearni integral i putanja](findings/FT30-GND20-R3-nonlinear-interval.md): curl P=curl, egzaktna prostorna Gaussova konvolucija i racionalna vremenska intervalna suma; stvarna filtrirana putanja omeđena toplinskom brzinom plus puni rezidual i Picardov član. Sedam računa, 273 segmenta. Fini certifikati na cijelom R³: A=.1 (.020,.0215), A=.25 (.017,.0215), ν=.08, ℓ=.3. Za A=.5 strogo T>.0135, A=1 T>.008, bez utvrđene gornje granice. Četiri nova periodička DNS traga, pet arhivskih, 272 usporedbe bez opaženih povreda; devet neovisnih plivajućih kontrola integranda. Nema zasebne egzaktne reimplementacije ni CI/Core. Sljedeće reducirati r za A=.5/1 višim Picardovim članom ili oštrijom filtriranom Duhamelovom normom, pooštriti projiciranu brzinu putanje; ne ponavljati iste DNS bez nove dijagnostike. Globalna regularnost R³ UNKNOWN.


## FT31 — kritični budžet koncentracije, 11.12.2026.
[FT31](findings/FT31-CRITICAL-RENEWAL-BUDGET.md): iz pune NS jednadžbe amplitudni neto izvor q; nužno napajanje svakog udvostručenja, uvjetna ograda J + CΛτ^(1/6)D^(1/3)/(ν^(5/6)L^(2/3))≥1/2. Skaliranje pokazuje da energijski trošak ne mora divergirati. Dovoljan kritični L²_t L³_x kriterij; Θ_K logaritamska ograda uvjetna, opovrgnuta verzija ovisna samo o fiksnim E0,G0,ν,K. B=C_S²||q 1_{q>a0+a1G}||_{3/2}/ν; dovoljno B≤1 a.e. ili ∫_{B>1}G²dt<∞. Ključna apriorna kontrola trajanja loših vremena otvorena. Arhiv 9 periodičkih pokretanja, 45 uzoraka, CRC i ponovni audit PASS, N64→96 početne razlike kritične norme 25.69%/43.20%; vremenska kontrola 4.685e−7. Nije R³ niti dokaz apsorpcije; pilot ne mjeri B ni razdvojeni Θ_K, konstantni nulti mod dopunjava E. Sljedeće: odgovarajuća T³ Soboljevljeva ograda, uparena N/dt/domenska konvergencija i vremenski tragovi loših intervala, zatim puni R³ rezidual i analitička kontrola. Ne duplicirati GND/A kampanje; #360 zaseban. Nema novog DNS ili native Core pokretanja ovim auditom; R³ UNKNOWN.

## CORE-FLUID01 — integracija 0.41.23 (11.12.2026.)
[Nativni kritični rezidual i nastavak](findings/CORE-FLUID01.md): racionalni uvjetni lanac, promjenjiva viskozna rezerva, neovisni skalarni auditor, checkpoint bez resetiranja pogreške, kontrola zastoja. Pet GND11 referenci, četiri potpune ograde 13–35% uže, teški slučaj ostaje otvoren. Tri nove periodičke DNS s odvojenim dt/N. Postojeći NS lemma continuation dobiva ovu rutu bez novog rasporeda. GND20 i FT31 uključeni u plan; opći R³ UNKNOWN. Nema automatskog admissiona.
## FT30-GND21 — 11.12.2026.
[Drugi Picardov član](findings/FT30-GND21-second-picard-filtered-error.md): puni neperiodički identitet za G_l*(u−p2) iz tenzora e⊗p1+p1⊗e+e⊗e, e=u−p1; analitičke Gaussove norme kernela i racionalna ograda filtrirane vrtložnosti/putanje. 12 evaluacija, 6000 podintervala. A=1,t=.015 ukupna ograda .003266139 prema .019306942 za samo polje prvog iterata; A=.5,t=.02 .000425106 prema .004080782. Četiri arhivske i dvije nove periodičke kontrole, 140 nepočetnih usporedbi bez opažene povrede; nije dokaz periodizacije. A1 N48 q greška p1→p2 .003605221→.000117780, A=.5 .000452017→.00000731166. Dodatna fina A=.5 nije završila. Sljedeće intervalno evaluirati neperiodički p2 i njegovu putanju uz puni unutarnji Leray, rep i kvadraturu; A=.5/1 još nemaju obostrani certifikat. Zasebna CI/Core NOT_RUN, R³ UNKNOWN. Ne duplicirati paralelni FT31.

## FT30-GND22 — 11.12.2026.
[Kontrolirani drugi Picardov centar](findings/FT30-GND22-R3-second-reference.md): solenoidalni Gaussov H i grad φ, racionalna ograda ||PF(0)−H||₂≤.8155999233, ||∇(PF(0)−H)||₂≤2.7530960221. Vodeći mješoviti član B=(U·∇)H+(H·∇)U s ||B||₂≤4.5370771724; puni koeficijent a_new≈19.459896 prema starom 42.318649. Egzaktno kontrolirani centar curl G*p1+A³t² curl G*B/2, ne potpuna egzaktna evaluacija p2. Presjek prvog i drugog centra i dviju putanjskih ograda. Četiri racionalna računa, 246 segmenata: A=.5 prvi certifikat (.014,.0225), pooštreni (.0145,.0205), A=1 T>.010 bez gornjeg kraja do .04. Jedna nova N48 dt=.00125 DNS A=.5 i šest arhivskih kontrola, 112 usporedbi bez povrede; uzorkovani odziv .0175. Šest nezavisnih plivajućih konvolucijskih provjera. Sljedeće smanjiti ε0/ε1 i vremenski ostatak unutarnje Leray aproksimacije za A=1, potom neovisna egzaktna revizija i novi R³ oblici. Nema zasebne CI/Core provjere, ne mijenja paralelne CORE-FLUID01/FT31. R³ UNKNOWN.


## FT31-B–G — višestruka obnova (11.12.2026.)
[Registar B–F](findings/FT31-B-F-RENEWAL-LEDGER.md): Ψ/Φ kritični budžeti, D dinamička negativna kontrola jedne kratke putanje, E spektralni Q, F helicitetni kapacitet i egzaktno potvrđena dva porasta u posebnoj T³ klasi. Opovrgnuta pretpostavka da svaka obnova nužno slabi; ne tvrdi se beskonačna obnova. [FT31-G](findings/FT31-G-MULTISCALE-RENEWAL.md): u egzaktnoj posmičnoj klasi n log γ≤|A|/ν; stroži budžet |A|/ν−2−2log(|A|/(2ν)) za |A|>2ν, inače 0. Tri odvojena porasta s 7/7 racionalnih usporedbi, certifikat ponovno izračunat identično. Četiri pune periodičke DNS, 698 spremljenih uzoraka PASS. Treća faza perturbiranog toka na N64, dt=.0125, porast ≈48.75% do t=8, obrat još nepoznat; N48→64 razlika G 7.644%, max rep G .31722, vremenska razlika .08749%. Prostorna konvergencija NIJE zatvorena. Svi lokalni ZIP-ovi B–G CRC/SHA i audit provjereni, kod FT31-G za ponavljanje u evidence/FT31G. Sljedeće: N96/128 uz zasebnu dt kontrolu, checkpoint i nastavak do obrata, zatim puni rezidual i dinamička kontrola obnova općeg R³ fluida. Ne duplicirati završene pokuse bez nove dijagnostike; GND22/CORE-FLUID01 i A kampanje očuvati. Nema novog DNS, native Core ili izmjene runtimea/rasporeda ovim dokumentacijskim ciklusom. Neovisna PDE recenzija PENDING; R³ UNKNOWN.


## FT32 — prostorno-vremenski životni ciklus energetskog impulsa (11.12.2026.)
[Objedinjeni nalaz FT32](findings/FT32-SPATIAL-ENERGY-LIFECYCLE.md) povezuje 16 arhivskih pokusa/paketa o spektralnom prijenosu, obnovi, koherenciji i materijalnim volumenima s novim T8 proračunima. [Reprodukcija i manifest](evidence/FT32-T8/). Tri završena periodička Fourier-Galerkin proračuna 48×24×24, dt=.05, 8192 materijalnih čestica, 243 vremenska zapisa, ν=.015/.03/.06. U pojasu početne uzdužne udaljenosti 2–3 silazni prijelazi F=J−D uzorkovani u (7.3,7.4) pri .03 i (4.7,4.8) pri .06; pri .015 još raste do 8. Pojas 1–2 se smiruje u sva tri slučaja, pri .015/.03 prima neto energiju u svih 81 uzoraka. Egzaktna materijalna bilanca i kumulativni tok Q_d između skupova, bez tvrdnje o jedinstvenoj predaji označene energije. Prostorna, vremenska i čestična konvergencija novog T8 pokusa otvorene; fini pokušaji nedovršeni. Sljedeće kontrola na 64×32×32, dt=.025 i odvojena kvadratura, zajednička materijalna ploha, korekcija Galerkinova ostatka. Privatni EXIT03 nije objavljen; izvorni ZIP-ovi ostaju lokalni. Native Core NOT_RUN, R³ UNKNOWN. Nema izmjene runtimea ili rasporeda.

## FIELD-PAIR-DEFORMATION — relativna energija i memorija deformacije (11.12.2026.)
[Provjereni izvod i numerički audit](findings/FIELD-PAIR-DEFORMATION.md). VISOK PRIORITET: egzaktni materijalni sustav ℓ'=σℓ, e'=−v·δ∇p+νv·δΔu, q'=P_q+V_q−2σq, σ'=2q−2σ²+P_σ+V_σ; q=e/ℓ². Dimenzije usklađene. Ispravak ranijeg tumačenja: 2q−σ²≥0 je poprečni doprinos ℓ''/ℓ, dok 2q−2σ² nema fiksan predznak; kod ispravan. F'=(∇u)F, det F=1, G=FᵀF i materijalni Laplaceov operator; W-budžet odvaja relativnu energiju od migracije parova po separacijama. Pet prethodno izvršenih punih periodičkih 3D pokusa (random N24/32/48, dt=.02/.01, ν=.03, perturbirani TG N32 ν=.015, T=.8, 288 parova); audit svih pet NPZ ponovio D i R identično. N48 defekt q .0112564%, 27/288 parova e↓ q↑, par 65 e−32.363%, ℓ−54.319%, q+224.123% uz negativne integrirane tlačne i viskozne doprinose. Na N48 107/288 završnih vrijednosti 2q−2σ² negativno. TG 9/288, samo jedna mreža. Ovo potvrđuje numeričku konzistentnost dijagnostike i pojavu koncentracije, ne zatvoren model ni novu regularnost. Prioritet: N64/96, dt/interpolacijska i čestična konvergencija, dulji životni ciklus, više ν i ulaza, log-budžet obnova te kontrola q nasuprot maksimumu gradijenta i spektralnom toku, zatim konačnoenergijski R³. ZIP/NPZ lokalni s SHA256 u nalazu. Bez novog native Core izvršavanja, bez promjene runtimea/rasporeda. R³ UNKNOWN.

## FIELD-PAIR-RENEWAL — kumulativni geometrijski budžet obnova (11.12.2026.)
[Egzaktni izvod i pet novih pokusa](findings/FIELD-PAIR-RENEWAL.md), [reprodukcijski kod i kontrolne sume](evidence/FIELD-PAIR-RENEWAL/). Logaritamski zakon q(b)/q(a)=(e(b)/e(a))(ℓ(a)/ℓ(b))². C₊=2∫(−σ)₊dt; za disjunktne obnove q(b)/q(a)≥γ i e(b)≤e(a), n log γ+Σ log(e(a)/e(b))≤C₊. Uvjetni geometrijski budžet, ne apriorna PDE ograda. Pet punih periodičkih 3D pokusa do T=4, ν=.03, 288 parova, 81 uzorak; random N32 dt=.025/.0125 i N48 dt=.025: 190 obnova, 13 parova s ≥2; TG N32/N48: 248/247 obnova, 44/43 parova s ≥2. Random par 158 i TG par 180 pokazuju rast uzastopnih vrhova q uz pad e između vrhova; TG180 dvije takve obnove na obje mreže. N48 TG vrhovi t=1.65,3.8, q omjeri 1.45393/1.33591, e .70520/.39984, ℓ .69644/.54709. N48 random/TG normirani defekti q .12227%/.34425%, log q .17329%/.92892%; pojedinačni log-defekti mogu biti veliki, ne uniformni certifikat. Potvrđena numerička pojava, ne beskonačne obnove ni singularnost. Prioritet N64/96, TG dt kontrola, različite ν i ulazi; zatim apriorna ograda C₊ i energetskog pozitivnog budžeta, usporedba s ||∇u||∞ i konačnoenergijski R³ rezidual. Sirovi podaci lokalni ZIP; kod, audit, SHA256 i nalaz na mainu. Nema novog native Core izvršavanja ni promjene runtimea/rasporeda. R³ UNKNOWN.

## FIELD-PAIR-ANGULAR-TURN — radijalni obrat i relativni kutni moment (11.12.2026.)
[Egzaktne relacije i reproducibilan audit](findings/FIELD-PAIR-ANGULAR-TURN.md). ℓ''=ℓ(2q−σ²+Pσ+Vσ), |n'|²=2q−σ²≥0; L=r×v, J=|L|²=ℓ⁴(2q−σ²), J'=2ℓ⁴(Pq−σPσ+Vq−σVσ). SI usklađene. Uvjetna geometrijska barijera ℓ≥|L|/sqrt(2e) nije univerzalna: L može opadati/nestati. Arhivska analiza pet T4 DNS (bez novog DNS): N48 random/TG ↑ 185/225, dominantni integrirani geometrijski član 148/168 (316/410), ↓ 102/142; tlačni član negativan 244/244 i dominantni negativni 241/244. Dva polja, uzorkovani bracketi, ne uzročnost ni uniformni rezultat. J normirani defekt N48 random/TG .08105%/.25526%; TG180 |L| .10013→.05869→.02058 kroz dva rasta vrhova q, tlak i viskoznost smanjuju J u drugom intervalu. Otvoreno: usmjerena Hessova forma tlaka Pσ=−∫nᵀHess(p)n i momenti, fina dijagnostika na RK4 stadijima, N64/96, više ulaza/ν, predikcija prije obrata; ne pretpostaviti zajamčeno obnavljanje ni očuvanje L. Nema izmjene Core runtimea ili automatike. R³ UNKNOWN.

## FIELD-PRESSURE-FEEDBACK — usmjerena tlačna povratna veza (11.12.2026.)
[Izvod i četiri nova DNS](findings/FIELD-PRESSURE-FEEDBACK.md), [solver](evidence/FIELD-PRESSURE-FEEDBACK/pressure_test.py). −Δp=g=|S|²−|ω|²/2, H₀=H+gI/3; Pσ=ḡ/3−nᵀH̄₀n; L'_p=−r×(H̄₀r); D_tg=−2tr A³−2S:H+νΔg−2νΣtr((∂A)²). Četiri periodička T4 DNS, dva ista početna polja, N32/48, dt=.025, ν=.03, 288 parova. N48 244 uzorkovana prijelaza u stiskanje: puni znak σ' 243/244, izotropni post-hoc 125/244; usmjereni dio čini ~60%/70% srednjeg negativnog P u random/TG. P<0 uz iso≥0 u 69/244. Split numerički L² defekt ≤2.74e−15, ne globalna točnost. J'_p split ≤7.67e−16; neovisna početna Hess kvadratura ~1–2e−5. Potvrđena važnost usmjerenog člana u tim putanjama, ne predikcija ili uzročna intervencija. Lokalni ZIP s kontrolnom sumom i kodom. Prioritet: udaljenost izvora H₀, smjerovi, D_tg i budući obrat uz holdout, RK4 stadiji i N64/96 dt kontrola, različiti ν/seed, R³. Nema native Core/runtime/automatika promjene. R³ UNKNOWN.

## FIELD-PRESSURE-RADIUS — prostorni doseg tlačnog napajanja (11.12.2026.)
[Analitička ograda i četiri završena pilot proračuna](findings/FIELD-PRESSURE-RADIUS.md), [solver](evidence/FIELD-PRESSURE-RADIUS/radius_test.py). Na glatkom konačnoenergijskom R³ bez sile, fiksni R>0: ∫₀ᵀ sup_x||H_far||op dt ≤ E0/(2πνR³), iz Newtonova Hessova kernela i energetske bilance. Uniformno za pomične točke/segmentne prosjeke. Bliski beztragovni dio ≤2∫₀ᴿ ω_g(r)dr/r, ne kontroliran iz E0. Nema globalnog dokaza. Periodički diskretni Hessov kernel podijeljen glatkim težinama R=.6/1.2/2.4, random/TG N32 T2 i N48 T1, dt=.025 ν=.03, 288 parova. N32 T2: 132 prijelaza u stiskanje, dominantni najbliži/srednji/najudaljeniji pojas 62/70/0. N32/N48 T1: 63 bracketova po mreži, ista raspodjela kategorija po poljima; normirani P defekt N48 random/TG .00976%/.02916%. Pojasevi oko točaka segmenta, ne detektirane jezgre; periodička diskretna dijagnostika, ne uzročnost ni univerzalni kritični radijus. Dulji N48/T4 pokušaji prekinuti, ne računaju se kao dovršeni. ZIP i sirovi NPZ lokalni, SHA256 u nalazu. Dalje: bliski Hess i koherencija izvora g, pomični radijus prema lokalnoj skali, N48 T2/T4 checkpoint, N64, dt i ν kontrola te neovisna kvadratura. Native Core/runtime/raspored netaknut. R³ UNKNOWN.

## FIELD-PRESSURE-COHERENCE — kvadrupolna geometrija bliskog tlaka (11.12.2026.)
[Egzaktne relacije i sedam novih DNS](findings/FIELD-PRESSURE-COHERENCE.md). H_R=∫₀ᴿ M(r)dr/r, M=⟨(3nnᵀ−I)g(x+rn)⟩; samo kutni stupanj 2, H_R=(R²/10)dev Hess g+O(R⁴). Egzaktni Fourier faktor 1−3j₁(kR)/(kR), H_R=H₀−B_R*H₀; nezavisna kvadratura 20 modova max aps. defekt 9.992e−16. Evolucija D_tH_R=K_R(−2tr A³−2S:H+2νtr(AΔA))+[u·∇,K_R]g, za pomični R dodatak (D_tR)M(R)/R. Sedam punih periodičkih proračuna random/TG N24/32/48 dt=.025 i random N32 .0125, T=.5, ν=.03, tri vremena, četiri radijusa. N48 R=.15 vodeća R² aproksimacija pogreška ~1.6%; R=.3 ~6.3%, normirani defekt evolucijske jednadžbe .02364%/.33295%. Na t=.5 nelinearna deformacija i transport povećavaju RMS kvadrat H_R, tlak i viskoznost smanjuju, ali TG t=0 tlak pozitivan i transport negativan. Nema univerzalnog znaka ni kritičnog radijusa. Sirovi JSON, kod i SHA256 lokalni ZIP; nema punih checkpointa. Prioritet: parovi kroz obrate, kutna orijentacija i adaptivni R, dugotrajna integrabilna kontrola M po skalama, N64/96 i više ulaza. Nema native Core/runtime/automatika promjene. R³ UNKNOWN.

## FIELD-PRESSURE-CANCELLATION — poništavanje izvora i ljuski (11.12.2026.)
[Egzaktne relacije i četiri nova DNS](findings/FIELD-PRESSURE-CANCELLATION.md). Parseval: ||H₀||₂²=(2/3)||g||₂². Egzaktni planarno-periodički NS primjer pokazuje nulto radijalno poništavanje za R≤π/2; nije R³ primjer. Četiri puna periodička proračuna random/TG N32/48 dt=.025 ν=.03 T=.5, sedam ljuski po R. N48 R=.3 poništavanje između deformacijskog i rotacijskog izvora ~37.6%/35.0%, među razlučenim ljuskama ~.0097%/.0108% u prostornoj srednjoj Frobeniusovoj normi. R=2.4 radijalno ~10.48%/7.95%. Defekt zbroja ljuski <3e−16 (algebra, ne NS točnost). Prioritet: evolucija korelacije |S|² i |ω|², lokalizirana bilanca g, više ulaza/ν i dulji horizont. ZIP s kodom i četiri JSON lokalno SHA256 990622868d3d972f3159fcc1f7366ec0aae3bf00607a484f78945cfe49199ab1. Nema native Core/runtime izmjena. R³ UNKNOWN.

## FIELD-PRESSURE-BALANCE-ETA — dinamika ravnoteže deformacije i rotacije (11.12.2026.)
[Egzaktne relacije i osam novih proračuna](findings/FIELD-PRESSURE-BALANCE-ETA.md). η=g/h, h=|∇u|², J=g²/h, D_t J=νΔJ+2ηR_g−η²R_h−2νh|∇η|². Apriorno ∫∫J≤E0/ν, podkritična ograda, ne kontrolira sup g/H. Egzaktni planarno-periodički NS primjer pokazuje D_tη≠0 na η=0. Osam periodičkih DNS T=.5, N24/32/48, dt=.025 i random N32 .0125; ν=.03 i dodatni seed721 ν=.015. N48 ponderirani omjer J/h random .192523→.231431, TG .360580→.304459; završni h-ponderirani defekt η' .00608%/.09511%. U oba završna stanja negativni difuzijski član J, pozitivni gradijentni izvor, neto viskoznost negativna; nema univerzalnog znaka ostalih članova. Near-away ~51–52% na oba polja. Lokalni ZIP s kodom i osam JSON, SHA256 u nalazu. Dalje: kritična kontrola koncentracije h i g na malim skalama, dulji interval, odvojena ν/seed kontrola, bez kružne pretpostavke. Native Core/runtime netaknut. R³ UNKNOWN.


## PACKET-MIN11–13 — audit 12.12.2026.
[Integrirani nalaz](findings/PACKET-MIN11-13-INTEGRATED-AUDIT.md) i [strojni audit](evidence/PACKET-MIN11-13/audit.json). MIN11 egzaktna modalna faktorizacija; MIN12 uvjetni dyadic memory criterion, kritična memorija na N96 raste kroz K4–16, amplitudna kvadratura nije certificirana; MIN13 13 silaznih/7 uzlaznih prijelaza, 13/13 silaznih s dominacijom negativne nelinearne obnove; ponovljene mreže/koraci nisu neovisni. Sljedeća meta MIN14: odvojiti advekciju, deformaciju i unutarnji Leray/ tlak, provjeriti padding i konvergenciju, ne pretpostaviti univerzalni znak. R³ UNKNOWN, native integracija NOT_RUN, PDF 2.9 neizmijenjen. Ne prepisivati druge aktualne FIELD-CLOSURE obveze (#291).


## DRNAS PHASE07–LOCAL-EVOLUTION24 — integracija 13.12.2026.
[Objedinjeni nalaz 07–24](findings/DRNAS-CASCADE07-LOCAL24-INTEGRATED.md). Spektralna i potpisana memorija, tenzorska projekcija, regeneracija, lokalna relativna energija i višeskalna tlačna ograda, zajednička dinamika E,G,d. LOCAL24 četiri periodička RK4 pilota N24/32, T=.06, 12 prozora: E pada 12/12; u jakom N24 slučaju r=2.6 G raste 3701.514→3770.153, ali velik Galerkinov ostatak +84.008 i prostorna konvergencija otvorena. Trenutna kontrakcija kritične lokalne energije po radijusu nije univerzalna (koncentrirano glatko solenoidalno polje, omjer približno 2). Dalje N48/64, kvadratura i puni viskozni intervali, vremenski odgođena lokalna kontrakcija. MEMORY19 konstanta za neovisnu provjeru; ranije maskiranje zahtijeva audit. Sirovi prilozi i PDF lokalni, bez native/runtime/automatika promjena. R³ UNKNOWN.

## TAIL-POOL09 — objedinjena kritična ograda i aktivni restart (13.12.2026.)
[Egzaktni izvod, racionalni certifikat i arhivska dijagnostika](../../fluid-theory/source/TAIL-POOL09/FINDING.md) — koristi zajedničke kapacitete repova, ne neovisne maksimume ljuski. Dovoljan uvjetni prag na R³ 119,509017 (prije 97,063755), puni potpisani klizni prozor α=1 103,335231 uz zasebnu kontrolu početnih prozora. 10 000 racionalnih intervala; 72 nove evaluacije na 24 spremljena FT31-J polja: visoki samointerakcijski neto rad ≤0 u 72/72, ali apsolutni kriterij prolazi 0/72. Kombiniran RENEWAL-ENERGY09: novi nenegativni aktivni budžet nije veći od prethodnog na istoj putanji. Glavni 120-stranični PDF i povijesni izvori nisu mijenjani; lokalni 403-stranični nasljednik HYBRID08 nije binarno učitan. R³ UNKNOWN, native Core NOT_RUN, sljedeće potpisana kutna koherencija i puni R³ rezidual EXIT69.


## LOCAL25 — kružni kanal i odgođena lokalna kontrakcija (13.12.2026.)
[Egzaktni kontrolni primjer i numerička evaluacija](findings/LOCAL25-CIRCULAR-PIPE.md). Čisti azimutalni mod prstenastog kanala: λ=10.2181133447, E/E₀=e^(−2νλt), N∞=v₀/(2πr₀νλ), E nakon n obilazaka/E₀=(1−n/N∞)². Za ν=.02 N∞≈3.11515, energija nakon 1/2/3 kruga 46.10%/12.81%/.137%. Ugniježđeni lokalni prozori daju dovoljan uvjet odgođene kontrakcije preko neto disipacije i ulaznog rada, ne apriorni dokaz. Simetričan prstenasti kanal, ne opća toroidalna DNS. R³ UNKNOWN.


## FIELD-GAUSS-SCALE01 — objedinjeni fizikalno-matematički zapis (13.12.2026.)
[Objedinjena energija, geometrija, memorija i prostor skala](findings/FIELD-GAUSS-SCALE01.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE01/audit.py). Egzaktna jednadžba Gaussove kovarijance u varijabli skale, potpisani rad filtriranih gradijenata, šest periodičkih integracija. R³ OPEN; glavni PDF i native Core neizmijenjeni.


## FIELD-GAUSS-SCALE02 — kompresija i selektivna disipacija (13.12.2026.)
[Egzaktni zakon udjela, Jensenova i vremenska ograda](findings/FIELD-GAUSS-SCALE02.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE02/audit.py). Šest periodičkih integracija, 206 povezanih snimki; obrat početnog polja mijenja znak prijenosa. Gruba vremenska ograda nije korisna u pilotu. R³ OPEN; glavni PDF i native Core neizmijenjeni.


## FIELD-GAUSS-SCALE03 — lokalna anizotropija (13.12.2026.)
[Matrična ograda kovarijance i potpisanog rada](findings/FIELD-GAUSS-SCALE03.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE03/audit.py). Devet lokalnih Galerkin integracija, 309 povezanih snimki; nova lokalna ograda ~55–56% uža u pilotima, ali ne certificira pad energije. R³ OPEN; glavni PDF i native Core neizmijenjeni.


## FIELD-GAUSS-SCALE04 — potpisano istezanje i međuskalski ostatak (13.12.2026.)
[Egzaktno razlaganje, oštrija svojstvena ograda i numerička provjera](findings/FIELD-GAUSS-SCALE04.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE04/audit.py). 12 periodičkih integracija, 222 povezane snimke; uzorkovana ograda rada manja od disipacije u 12/12 kratkih putanja, 78–90% uža od SCALE03. Nisu puni viskozni prozori, nije kontinuumski certifikat. R³ OPEN; glavni PDF i native Core neizmijenjeni.

## TAIL30 — dvostruki visoki faktor i potpisani impuls (13.12.2026.)
[Izvod i kontrolna točka](findings/TAIL30_TWO_HIGH.md) · [kod](evidence/TAIL30/check.py) · [sažetak](evidence/TAIL30/summary.json). Za v=P_{<K/4}u i w=u−v točno J(v+αw)=α²J₂+α³J₃. R³ apsolutni impuls lokaliziran visokom disipacijom; trooktavni uvjet A_K<.085029891637 za crossing λ još nije apriorno dokazan. 162 povezane početne evaluacije, najveći defekt 1.5038e−16; nema novog vremenskog DNS-a. Native NEAR38 #423 SUCCESS zasebno. Lokalni nasljednik SHARP26 (432+3=435 stranica) s dopunama SHARP28/GAMMA29/TAIL30, SHA256 29d738a70d84d34270a47f2af2890d0ab056c9947085df4ca49f6645ea4d3a64; prethodne stranice tekstualno identične i tri kontrolna rendera identična. PDF nije binarno učitan; nije objedinjena svaka paralelna grana i javni glavni PDF nije zamijenjen. Dalje: uniformna signed ograda kroz sve obnove, ne poistovjećivati malu zalihu s padom relativnog rada. R³ OPEN.



## RAW-ANGULAR-MID12 — 13.12.2026.
[Izvod](findings/RAW-ANGULAR-MID12.md) · [kumulativni audit](findings/CORE-ACTIONS-CUMULATIVE-AUDIT12.md) · [CI replay 49175873682](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49175873682). Na mainu 5db8128e5a918dc655a43387364f2d32981c0af8; 5→10/3, prag h/ν² .04785→.10767; 10.000 racionalnih fixturea, 280 band i 56 ledger replaya punog operatora. Svih 56 dovoljnih pozitivnih viškova ostaje; potpisani vremenski integral i RAW08 S_K OPEN. Zadržati 13 negativnih aktivnih BRIDGE05 rezervi i neuspjele prostorne screenove. CI SUCCESS za egzaktni checker i klasifikaciju, ne novi DNS niti native CORE. R³ OPEN.

## RAW-COMPOSITE-PROJECTION19 — 14.12.2026.
[Izvod i kontrolna točka](findings/RAW-COMPOSITE-PROJECTION19.md) · [kod](evidence/RAW-COMPOSITE-PROJECTION19/check_exact.py) · [sažetak](evidence/RAW-COMPOSITE-PROJECTION19/summary.json). Novo: potpisana projekcijska korekcija zakrivljenosti kroz adjoint/komutator, izravno ΔPρ' u RAW08 na istom polju. 18 arhivskih provjera (max defekt 8.19e−12), 10000 egzaktnih algebarskih provjera. Deset COMPOSITE-STRESS19 putanja već integrirano paralelno; ne brojati ponovno. Sve repne provjere padaju, S_K OPEN. CROSS-BLOWUP01 #427 2/2 SUCCESS, logovi pročitani, certifikati nisu neovisno replayani. EXIT68 e1/e2 i endpoint, FT31-H/I i posebni certifikati ostaju otvoreni. Lokalni PDF 493 str., izvorni 2.6 i javni PDF neizmijenjeni. R³ OPEN.

## RAW-ACTION-TUBE21 — 14.12.2026.
[Izvod i kontrolna točka](findings/RAW-ACTION-TUBE21.md) · [kod](evidence/RAW-ACTION-TUBE21/check_exact.py) · [sažetak](evidence/RAW-ACTION-TUBE21/summary.json). Egzaktno B*S_K=sup[Z_+(t)−exp(−lambda(t−s))Z_+(s)]_+, bez traženja unutarnjih nula. Uvjetni prijenos pogreške cijele putanje s pozitivnom donjom ogradom donora, puni PDE rezidual i afini Gram. 8000 racionalnih provjera+1; 627 arhivskih prozora, 13/30 serija propušta impuls starom uzorkovanom metodom; 12/12 grubih relativnih testova ne prolazi. Egzaktna T³ Beltramijeva kontrola daje dovoljnu gornju ogradu .017637. FT31-H 3/3 i J 4/4 CI audit; četiri J artefakta SHA256/CRC, 24 originalna polja, max skalarni defekt 3.64e−12, 17 native trial+4 pune implikacije neovisno racionalno replayane (samo zadane premise). Treći obrat diskretno [9.1,9.2], F' prostor 39.7164%, dt 0.58532%; nema nove integracije ili spajanja PR-ova. EXIT68 i 2.03/2.22 lanci ostaju otvoreni. Lokalni nasljednik 496 str., original 2.6 i javni PDF neizmijenjeni. Dalje: fina vremenska rekonstrukcija, skalno relativni rezidual i apriorna high-remainder ograda. R³ OPEN.

## 14.12.2026. · RAW-SPECTRAL-TUBE22
[Izvod](findings/RAW-SPECTRAL-TUBE22.md) · [reprodukcija](evidence/RAW-SPECTRAL-TUBE22/check_exact.py) · [sažetak](evidence/RAW-SPECTRAL-TUBE22/summary.json). Za e=u−v, E_U=min(a,sqrt(C_U)b/K), H=min(sqrt(c)E_U,sqrt(max(c/4,ρ C_U))b/K). Potpisana kvadratna δ ograda i interval V± na svim modovima; puni neodrezani racionalni T³ rezidual na 108 kratkih prefiksa. Stres-panel 10→34/54, 24 nova akcijska prolaza (12 pozitivnih početnih Z), 20 ne prolazi; nije holdout. Arhiv 30/30, medijan nove/stare .203907, tri nove kratke periodičke kontrole. Očuvan konkurentni REFINE20 193dd87, prostorna konvergencija 96³/128³ još nije dostignuta. Lokalni nasljednik 499 str.; original 2.6 očuvan. Dalje: puni viskozni prozori i uniformna relativna ograda visokog donora, bez resetiranja pogreške. R³ OPEN; bez novog native CORE ili admissiona.

## 14.12.2026. · RAW-HEAT-WINDOW23
[Izvod](findings/RAW-HEAT-WINDOW23.md) · [egzaktni checker](evidence/RAW-HEAT-WINDOW23/check.py) · [DNS kontrola](evidence/RAW-HEAT-WINDOW23/dns.py) · [sažetak](evidence/RAW-HEAT-WINDOW23/summary.json). Puni T³ prozor T=1/(νK²), toplinska referenca s 12 nenultih rezidualnih Fourierovih izlaza. E0=I0 exp(G), E1=(I1+H E0) exp(2G), strogo 8E1<ν. Na 216 kombinacija 76 bootstrap prolaza, oba donora 30→37 akcijskih, 7 dodatnih; 140+39 dovoljnih testova ne prolazi. Posebni podatak A=.01,h=.0001,K=k=4,ν=.02 do T=3.125, oštri S≤.041400743, ramp≤.040022661. Tri plivajuće kontrole 32³/40³, odvojeni dt/N, 48³ pokušaj istekao. Prethodni TUBE22 CI SUCCESS, log provjeren. Lokalni nasljednik 502 str.; ne mijenjati original 2.6. Dalje: jača nelinearna obitelj, višeredni rezidual i uniformna relativna ograda donora. R³ OPEN; bez novog native CORE admissiona.

## 14.12.2026. · RAW-PICARD-WINDOW24
[Izvod](findings/RAW-PICARD-WINDOW24.md) · [checker](evidence/RAW-PICARD-WINDOW24/picard24.py) · [sažetak](evidence/RAW-PICARD-WINDOW24/summary.json). Rezonantni b=t exp(νtΔ)N(u0,u0), puni neodrezani f=−N(a,b)−N(b,a)−N(b,b), 50 izlaznih modova i 7 grupa. Uparenih 216 parametara: H¹ 76→105 (unija 106), akcija 37→84, 47 novih, 36 pozitivnih početnih Z. Tri nova periodička DNS, tri arhivska završna polja, 64³ puni rezidual max defekt 9.954e−18. Nema holdouta, native CORE ili R³ certifikata. WINDOW23 CI 49196836168 SUCCESS potvrđen logom. Dalje: nerezonantne nezavisne geometrije, uniformni visoki donor; EXIT/FT31 otvoreni. Original 2.6 i proof ledger očuvani.

## 14.12.2026. · RAW-NONRESONANT-WINDOW25
[Izvod](findings/RAW-NONRESONANT-WINDOW25.md) · [reprodukcija](evidence/RAW-NONRESONANT-WINDOW25/check25.py) · [sažetak](evidence/RAW-NONRESONANT-WINDOW25/summary.json). Nerezonantni Duhamelov faktor bez dijeljenja malom razlikom, svi izlazni modovi i križni član Re<a,Vb>. Tri nova geometrijska panela, 48 parametara: 18→27 H¹, 11→25 akcijskih certifikata po donoru; 14 dodatnih, 0 izgubljenih. Šest novih T³ Galerkin kontrola, max puni FFT rezidualni defekt 4.85e−18, prostorna repna konvergencija nije zatvorena. PICARD24 CI 49202652955 SUCCESS, prethodni log potvrđen. Lokalni nasljednik 508 str. Dalje: segmentirana H¹ propagacija, potpisani križni rad i uniformna relativna ograda visokih skala. EXIT68/FT31-I otvoreni; nema native CORE ni admissiona. R³ OPEN.

## 14.12.2026. · RAW-SIGNED-SEGMENT26
[Izvod](findings/RAW-SIGNED-SEGMENT26.md) · [checker](evidence/RAW-SIGNED-SEGMENT26/check26.py) · [sažetak](evidence/RAW-SIGNED-SEGMENT26/summary.json). P_v=<Vv,N(a,a)>+<v,(λ/2+νΔ)Vv>; potpisani vremenski koeficijenti prije intervala, 32 segmenta bez resetiranja pogreške. 3072/3072 segment/filtar parova isključuju pozitivan odrezani izvor reference, ne izvornog PDE; 28 H¹ i 27 akcijskih prolaza/48 po donoru, bez izgubljenih prolaza. Medijan E1 nove/stare .722696, S .654527. Šest arhivskih završetaka unutar novih ograda, pet ranijih uzorkovanih maksimuma izvan; ciljano N56 pri istom dt vraća uzorkovane razlike unutar ograda. Očuvan paralelni RAW-TERMINAL-MEMORY26 f97df42 (drugi funkcional). Lokalni PDF 510 str., original 2.6 očuvan, bez binarnog uvoza. Native dispatch nedostupan, R³ OPEN; dalje nezavisne mnogomodne geometrije s pozitivnim potpisanim izvorom i uniformni donor.

### 2026-12-14 RAW-ERROR-HEAT32
Conditional full NS high-output error estimate; 28 inherited certified paths, 196 tail bounds, 56 action checks (54 pass unchanged), 7 archived fields, no new DNS. Relative donor/global continuation open. Parallel STRAIN32 reports 48/48 selected panel; HOLDOUT33 active run 49225169828; not independently replayed. See findings/RAW-ERROR-HEAT32.md and evidence/RAW-ERROR-HEAT32/summary.json. EXIT63 binary and historical chains pending.

### 2026-12-14 HOLDOUT33 — independent protocol outcome, negative result retained
Run 49225169828, aggregate job 151436708555, artifact 16722746421. All 12 predeclared cases executed, none missing; H¹ bootstrap and both signed action tests pass only H01 and H04 (2/12 each). By viscosity ν=.02:2/4, ν=.01:0/4, ν=.005:0/4. All other cases fail the bootstrap before action certification; CI SUCCESS means complete execution, not certificate success. Log verified, artifacts not independently replayed. Do not mix this panel with selected STRAIN32 48/48. Prioritize bootstrap loss diagnostics, preserve frozen protocol; no universal R³ claim.

### 2026-12-14 RAW-HOLDOUT34 — targeted regression, exact pending
[Audit and candidate inequalities](findings/RAW-HOLDOUT34.md), [frozen support](evidence/RAW-HOLDOUT34/support.json), [checker](evidence/RAW-HOLDOUT34/check34.py). Original artifact 16722746421 downloaded, SHA256/CRC and 12 member hashes verified, 1050 trace records structurally audited. Floating replay of 20 stages locates omitted-mode I1 fraction >.9999979; fixed-M enrichment H02 64→128, H03 74→202 candidate modes, both floating full-window passes (NOT certified). Only two new rational jobs; original HOLDOUT33 2/12 unchanged, no native solver or R³ proof. Read exact outputs before admission or new PDF.

### 2026-12-14 RAW-HOLDOUT34 — exact confirmation
[Run 49227189899](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49227189899), H02/H03 2/2 jobs SUCCESS, both donors pass all three rational comparators on 128/128 cells. Combined sharp S upper .000533280534 and .001485621131 (threshold .116); H02/H03 I1 .00310531405/.00189392583. Downloaded artifacts 16722474549/16723367657, ZIP SHA256, JSON SHA256, CRC and 768 trace records independently audited; full residual not independently re-executed. Original frozen score 2/12 preserved; cumulative targeted regression 4/12. Next H05/H07; eight remaining failures retained. No new native solver or PDF. R³ OPEN.

### 2026-12-14 RAW-HOLDOUT35 — low-viscosity refinement pending
[Audit](findings/RAW-HOLDOUT35.md), [frozen support](evidence/RAW-HOLDOUT35/support.json), [pilot](evidence/RAW-HOLDOUT35/pilot.json), [checker](evidence/RAW-HOLDOUT35/check35.py). H05/H07 nu=.01, fixed initial data, T=6.25 and threshold .116. Floating H05 65/128 with 256 modes; H07 128/128 with 178 modes (NOT exact), sharp candidate .00045788977. Exact H07 fixed; H05 bounded enrichment up to 512 modes. Original HOLDOUT33 2/12 and exact targeted 4/12 unchanged pending new results. Preserve GRAM-UV34 and all negative cases. No new DNS/native solver/PDF. R³ OPEN.

### 2026-12-14 RAW-HOLDOUT35-AUDIT36
[Finding](findings/RAW-HOLDOUT35-AUDIT36.md) and [summary](evidence/RAW-HOLDOUT35-AUDIT36/summary.json). Unique targeted H01–H05,H07 = 6/12; original frozen 2/12. H07 CI 128/128 with structural audit; H05-128 and H05-192 both pass on parallel ADAPT36, independent archived scalar replay. H12-320 exact integral reduces peak 1.89% but still 14 cells; no proof of impossibility. H06,H08–H12 unresolved. Old FIELD39 verify.py archived tables replayed, not target Gaussian data. No native solver/DNS rerun; no global R³ admission. Next: monitor 49229956128 and 49231913830, then reduce H12 accumulated gradient error. Missing EXIT63 binary, complete 2.03/2.22 and FT31-I chains remain open.


### 2026-12-14 RAW-UNIFIED-RELATIONS38
[Objedinjeni znanstveni zapis](findings/RAW-UNIFIED-RELATIONS38.md), [kod](evidence/RAW-UNIFIED-RELATIONS38/audit.py), [lokalni numerički rezultati](evidence/RAW-UNIFIED-RELATIONS38/results.json). Egzaktni most Q=Z−λE+Φ_P, Q'=P(H_ℓu)+C_P−ν(J−2λZ); nije univerzalni Lyapunov. 7 lokalnih T³ RK4 konfiguracija, 3 seeda, 327 stage/end evaluacija, max algebraic defect 3.82e−14, max integrated defect 4.09e−10. U 3 konfiguracije E,Z padaju ali ρ raste. H12 14/128 najdulji prijavljeni adaptivni prefiks; frozen 2/12 vs targeted 6/12 zadržani. MOVING-CLOCK36 6/6 execution i LOCAL38 curvature 2/2 execution, bez potpunog audita premisa. Nema izmjene PDF-a, native solvera ili dokazne memorije. R³ OPEN. Prioritet: H12 fixed-window gradient error, potpisani C_P, puni PDE rezidual, prostorna/temporalna konvergencija.

## 14.12.2026. · CORE STRAIN-POWER35 do LOCAL38

[Izvodi, provjere i rezultati](findings/CORE-STRAIN-LOCAL35-38.md). Uz pretpostavke kontinuirane usporedbe vrijedi Z′ < 0 za H05 na 192 moda do 6,25 i za H12 na 320 modova do 175/288. Kontrolni primjer Turn ima jedan maksimum u prozoru od 0 do 0,03. Ponovno je provjereno deset arhiva LOCAL38. Izvorni HOLDOUT33 ostaje 2/12, ciljano 6/12 različitih slučajeva. Otvoreni su neovisna revizija ograda, ostatak H12 i globalna regularnost na R³.

### 14.12.2026. · COMPOSITION39 / H12 CLOSURE40 / PHASE40
[Kompozicija](findings/CORE-COMPOSITION39.md) · [H12 rezultati](findings/CORE-H12-CLOSURE40.md) · [CI sažetak](evidence/CORE-H12-CLOSURE40/ci-summary40.json). COMPOSITION39 9/9 execution. PHASE40 3/3 execution; 320/128 → 15/128, 320/256 → 32/256, 480/256 → 36/256 = 18/128 (t=25/32). CLOSURE40 4/5 završeno pri zapisu: 320/128 → 14/128; 320/256 fixed i weighted → 31/256; 480/256 weighted → 35/256; 480/512 maximum još u tijeku. Najbolji potvrđeni zapis ograde pokriva 14,0625% H12 prozora, a ne puni H12. Oba završna donor praga još nisu provjerena; originalni frozen 2/12 i ciljano potpuno 6/12 ostaju. Pregledani CI logovi, bez neovisnog ponavljanja arhiviranih racionalnih tragova. Numerička 48³ putanja kroz puni prozor nije certifikat. R³ OPEN, bez izmjene glavnog PDF-a ili dokazne memorije.

### 14.12.2026. · CLOSURE40 final
CLOSURE40 5/5 CI executions completed. Last 480 modes / 512 reference cells (maximum ranking) covered 72/512 = 18/128, t=25/32, same endpoint as PHASE40 480/256. At that endpoint b=.14583076791872357 versus .07604159994762866 for the PHASE40 weighted480 reference (different reference/ranking, not an isolated phase-effect test). Both original terminal donor thresholds remain unevaluated. No new complete H12 certificate. [Final CI job](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49237643628/job/151476265110) · [SIGNED41 follow-up](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49242077740) launched on a research branch; its outcomes are not yet admitted. R³ OPEN.

### 14.12.2026. · SELF46 local scalar replay
[Research note](findings/CORE-H12-SELF46.md). SELF45 5/5 row-generation jobs; all five archive ZIP/raw hashes and CRC checked, early 52-cell endpoint chain and frozen initial hash verified. Local 64-substep rational comparison: error prefix 2933/64 of 128, negative Z′ prefix 2893/64 (t=72325/36864). Matched control without new joint tangent reaches same endpoints; new tangent chosen 241 times with slightly tighter caps. Archived reference residuals not independently recomputed. Frozen 2/12, targeted full 6/12, H12 and R³ OPEN. Local source/traces not fully copied to repository.

### 14.12.2026. · Cjelovita urednička revizija 6.1
[Izvor](FULL_REVISION_2026-12-14.md), [PDF manifest](FULL_REVISION_2026-12-14_PDF_MANIFEST.json), [zamrznuti izvorni paket CI](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49249130172) SUCCESS. Znanstveni presjek 2da4129 + naknadni FOCUS47 2d6a0d6. Lokalno 1232 stranice, 412 navigacijskih oznaka, 336 izvornih tekstualnih zapisa u arhivu i FOCUS47 dopuna; 547 roditeljskih PDF stranica očuvano. FOCUS47 lokalni uvjetni skalarni prefiks 46.8125/128, Z′ negativan 46.1875/128, ponderirana metoda ne poboljšava uparenu kontrolu; SELF45 refined zasebna prijava 47.0390625/128, ne puni certifikat. Izvorni 2/12, ciljano potpuno 6/12, H12 i R³ OPEN. Izvorni dokument i registar integrirani u main, završni PDF binarno nije uploadan. Bez promjene solvera, rasporeda ili proof ledgera.


### 14.12.2026. — GLOBAL SYNTHESIS48 / 6.3
[Derivation and audit](findings/CORE-GLOBAL-SYNTHESIS48.md) · [Dependency map](GLOBAL_SYNTHESIS.json) · [Audit summary](evidence/GLOBAL-SYNTHESIS48/summary.json) · [PDF manifest](GLOBAL_SYNTHESIS48_PDF_MANIFEST.json). Physical R³ strain projection C_R=1/(3√(30π)); conditional full-residual H¹ adapter. FOCUS47 7578 independent scalar checks on archived premises, zero violations; 54.9375/128 H¹, 54.1875/128 negative Z'. Full Fourier residual not independently recalculated. Original holdout 2/12, targeted full 6/12. Local PDF 1240 pages, 1235 preserved; binaries not uploaded. GLOBAL SYNTHESIS inventory added to existing orchestrator before/after worker; execution not yet verified. H12 and global R³ OPEN.

### 14.12.2026. · UNIFIED48 immediate manual orchestration
[CI 49262904655](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49262904655) confirmed in progress on [commit 8788a0f](https://github.com/Frane12/DRNAS-GENESIS/commit/8788a0f7a513909ef45481d242a557d3fc1674f3). FOCUS47 corrected reference, H12 same frozen input and horizon, full residual and uninterrupted comparison. Nested support 5120/6144 from cell 1 and temporal paired control 4096/32. Ranking step running; no outcomes yet. VORTEX-EXPOSURE44 already in progress, not duplicated. H12, global R³, frozen 2/12 and targeted full 6/12 unchanged. This is a run ledger update, not proof admission or a new PDF edition.

### 14.12.2026. · UNIFIED48 / PHASE FIX completed
[Research note](findings/CORE-H12-UNIFIED48.md). Initial CI 49262904655: 4096/32 prefix 881/16, negative Z′ 1737/32; expanded supports hit software count guard. Corrected CI 49265414908 3/3 success; 5120/16 prefix 471/8, negative 929/16; 6144/16 prefix 1053/16, negative 519/8. Log-derived conditional result, not independent residual/phase replay; 63.08–66.17% reduction in r1 envelope vs early 3200 reference on cells 35–46. H12, global R³ OPEN; frozen 2/12, targeted full 6/12 unchanged. Prioritize independent audit and cells 64–66. No PDF revision or proof admission.

### 14.12.2026. · GLOBAL SYNTHESIS49 / 6.4
[Izvod](findings/CORE-GLOBAL-SYNTHESIS49.md) · [reprodukcija](evidence/GLOBAL-SYNTHESIS49/check49.py) · [sažetak](evidence/GLOBAL-SYNTHESIS49/summary.json) · [PDF manifest](GLOBAL_SYNTHESIS49_PDF_MANIFEST.json). Egzaktno W=||u||₂²||∇u||₂², dovoljan R³ prag W<691200π²ν⁴; posebna trogaussovska familija pri ν=.08 |A|≤.767 (prije .608), A=.2 konzervativni χ⁻¹ ulaz t≥32 (prije 33), 20.000 racionalnih kontrola i 9 simboličkih parova. UNIFIED48 3 arhiva, 3757 strukturalnih tragova, 1053/16 H¹ prefiks, 519/8 negativni Z′; ne puni H12 certifikat. EXPOSURE44 291 uzorak, osam funkcionala max prostor .81605%, vrijeme .0000399723%, max split defekt 3.65e−14; samo sampled T³. 7 ZIP SHA/CRC provjereno; nema nove DNS/native CORE. Frozen 2/12, ciljano 6/12. R³ opća regularnost, povijesni lanci, rani EXIT, FT31-I i puni H12 otvoreni. Lokalni PDF 1245 str., 1240 roditeljskih tekstova očuvano. Binarni uvoz nije izvršen.


### 14.12.2026. · MODAL–RADIAL–HELICAL50 (znanstvena dopuna)
[Izvod](findings/RAW-MODAL-RADIAL-HELICAL50.md) · [reprodukcija](evidence/RAW-MODAL-RADIAL-HELICAL50/README.md) · [lokalni sažetak i izvorni hashovi](evidence/RAW-MODAL-RADIAL-HELICAL50/summary.json). Egzaktni modalni/radijalni ortogonalni rastav, potpisani kritični rad i helični sektori. C′+νB≤min(K_h,K_rad)/(2ν); alternativno C′+νB≤108 S₁⁴ S½⁴ C min(Z⁺,Z⁻)²/ν³. Dovoljni uvjeti nastavka, univerzalna integrabilnost otvorena. Fiksni niski R³ dio K_rad ograničen E²K⁴/(2π²). Ponovljeno 1500+2500 egzaktnih algebarskih kontrola; numerički lokalni T³ paneli do 32³; šest skripti preneseno s identičnim blob hashovima. Puni izvorni lokalni JSON i ZIP nisu uploadani; novi CI replay i njegov artefakt odvojeni su od lokalnih rezultata. Nema proof admission, native CORE ili novog PDF-a, ne mijenjati H12, EXIT i frozen holdout statuse. Prioritet: visoki dio K_rad i manjinski sektor, neovisni adversarijalni panel.


### 14.12.2026. · HELICAL51 completed / HELICAL52 deduplicated refinement
[Research ledger](evidence/RAW-HELICAL-H12-51/REFINEMENT52.md). HELICAL51 CI 11/11; H12 Kmin/Krad sampled integral .1201891734 (64³); wideA .2038199481 and wideB .03556704228 (48³). All three fail full screen, H12 only edge on coarse 48³; wide spatial and edge. Retain all nine old runs and frozen input, only three 96³ coarse-step profiles registered, temporal96 NOT_RUN. No proof admission or duplicate baseline simulations. R³ OPEN.


### 14.12.2026. · FOURIER-CLOCK53
[Izvod](findings/FOURIER-CLOCK53.md) · [racionalna reprodukcija](evidence/FOURIER-CLOCK53/check53.py) · [sažetak](evidence/FOURIER-CLOCK53/summary.json). Na R³ za točno određenu trogaussovsku obitelj A=.2, ν=.08 obnovljeni SYNTHESIS49 sat daje T≤22.654894, sigurni t≥23 (prije 32). 16000 racionalnih evaluacija, bez nove DNS. HELICAL52 4/4 success; H12 prostorno kvalificiran, temporal96 NOT_RUN; wideA/B nisu kvalificirani. H12, rani EXIT, uniformni visoki rep i opća R³ regularnost OPEN.


### 14.12.2026. · FOURIER-MOMENT54 / 6.5
[Izvod](findings/FOURIER-MOMENT54.md) · [reprodukcija](evidence/FOURIER-MOMENT54/check54.py) · [HELICAL52 audit](evidence/FOURIER-MOMENT54/replay52.py) · [sažetak](evidence/FOURIER-MOMENT54/summary.json) · [PDF manifest](FOURIER_MOMENT54_PDF_MANIFEST.json). Egzaktna R³ momentna ograda G≥(5/7)H^(-2/5)U^(7/5) iz Fourierove kape, za isti posebni trogaussovski podatak analitički T≤17.343912, sigurni t≥18 (prije 23). 1680 koraka, 3360 racionalnih korijenskih provjera. 8 HELICAL52 arhiva SHA/CRC, 158 stanja, 1422 skalarna audita, H12 prostorno prolazi, wideA/B ne; jedna 96³ dt/2 kontrola registrirana. Nema završene nove DNS pri pisanju, nema globalnog dokaza. H12, FT31-I, rani EXIT, uniformni visoki rep OPEN. Lokalni PDF 6.5: 1250 str. (1245 + 2 CLOCK53 + 3 MOMENT54), svi prethodni tekstovi očuvani, binarni upload nije izvršen.


### 14.12.2026. · HELICAL54 stvarni run / MOMENT54 CI
[Run 49293780681](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49293780681) on 2b7dc236673664ab954a0b87509953568d83cb91: rational job 151667724293 SUCCESS, same 3 exact bounds and 3360 root checks; artifact 16754146750. Refine job 151667724871 in progress at verification, input/coarse hashes passed and H12 96³ refine=2 integration started. No duplicate coarse trajectory; no proof admission. Local three scripts confirmed identical Git blobs; GLOBAL_SYNTHESIS 25 nodes, no missing dependencies or duplicate IDs. Local reproduction 19/19 SHA, binary upload NOT_RUN. Next cycle: inspect run 49293780681, do not launch the same H12 refinement again.


### 14.12.2026. · SCALE-PRODUCT55 / 6.6
[Izvod](findings/SCALE-PRODUCT55.md) · [reprodukcija](evidence/SCALE-PRODUCT55/check55.py) · [sažetak](evidence/SCALE-PRODUCT55/summary.json) · [PDF manifest](SCALE_PRODUCT55_PDF_MANIFEST.json). UVJETNO: M_{4^n k0}≤P_n[M_{k0}+2G_{0,≥2k0}/(k0ν²)], P_n→0 na obje parnosti dovoljan za nastavak. Strogo slabiji kriterij od pojedinačne uniformne kontrakcije na razini rekurzije; univerzalna premisa OPEN. 60000 racionalnih kontrola. HELICAL54 2/2 success, 4 ZIP SHA/CRC, 74 stanja i 666 skalarnih provjera; temporal 1.164552e−9 relativno, sampled H12 prostor/vrijeme/rub PASS, puni certifikat 1053/16 od 128 nepromijenjen. WideA/B ne prolaze. Lokalni PDF 1253 str., 1250 roditeljskih tekstova očuvano. Binarni upload nije izvršen. R³ OPEN.


### 14.12.2026. · SCALE-PRODUCT55 CI confirmed
[Run 49307744952](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49307744952) / job 151716674343 SUCCESS on d27dea378c5f4c1ac16eba871136c367dd14535a. Log confirms 60000 rational assertions, defect 0; GLOBAL_SYNTHESIS before/after 28 nodes, R³ OTVORENO. Artifact 16762742070, log ZIP SHA256 6f70f63d91c2edd999e2fe0245b7964099ed1705ccccb69af2a44587499bb936. Code blob equal local 35f415fe4f04d9d6c15c41cb0e8b7bcea4f0c8d5. New job is rational regression only; do not duplicate HELICAL54. Next: cumulative signed scale action for arbitrary data and H12 full-residual cells 64–66; wideA/B retain failed screens. No proof admission or binary upload.


### 14.12.2026. · QUARTER-POOL56 / H12-REPLAY56
[Izvod](findings/QUARTER-POOL56.md) · [racionalna provjera](evidence/QUARTER-POOL56/check56.py) · [replay](evidence/QUARTER-POOL56/replay56.py) · [sažetak](evidence/QUARTER-POOL56/summary.json). Uvjetni R³ kriterij na jednoj 4-adic podsekvenci C4=960π²/121; 48000 intervala, +31.04% prema C2/2. H12 3159 racionalnih kontrola, bez kršenja, s arhiviranim premisama; 256 podkoraka kroz cijelu ćeliju 66, bez resetiranja; 66/128, signed 16621/256. Puni rezidual, oba donora i opća R³ regularnost OPEN. Nova CI registracija jeftinog replaya, ne DNS. Bez duplikata HELICAL54.


### 14.12.2026. · QUARTER-POOL56 / 6.7 CI potvrđen
[Run 49313497482](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49313497482) / job 151737081572 SUCCESS on 510b73c8034e4fab27f10efbdf6f88d5376c3f81. Log reproducira 48000 intervala, 3159 skalarnih kontrola, bez kršenja, 256-part local H12 through 66/128, sign 16621/256; artefakt 16766450414, prijavljeni digest, nije neovisno preuzet u ovom koraku. GLOBAL_SYNTHESIS prije/poslije izvršen u uspješnom poslu. Tri Python blob SHA jednaka lokalno izvršenim skriptama. [PDF manifest 6.7](QUARTER_POOL56_PDF_MANIFEST.json), 1256 stranica, 433 oznake, svih 1253 roditeljskih tekstova očuvano, tri nove stranice vizualno provjerene. Reprodukcijski ZIP 11/11 hash. Binarni upload nije izvršen. R³ opća regularnost, puni H12 rezidual i donori OPEN; novi DNS/native CORE NOT_RUN. Dalje: ciljana puna rezidualna potpora, validacija faznog guarda prije povećanja broja modova.


### 14.12.2026. · H12 completion and generalization protocol / CLOSURE57
[Protocol](H12_COMPLETION_PROTOCOL.md) · [targeted worker](evidence/H12-CLOSURE57/worker57.py). Priority H12_FULL, then mechanism isolation/generalization and frozen independent tests; R³ obligations remain parallel OPEN. One fixed 6144-mode candidate, retain 1024 early pairs and rank 448 late pairs over cells 47–66; original rank and reference pinned, no repeated 96³ DNS, no guard increase or altered donor threshold. Registered CI, outcome not yet verified. No new PDF, no proof admission.


### 14.12.2026. · H12 CLOSURE57 completed / COMPOSE59 registered
[Result and protocol](findings/H12-CLOSURE57.md). CLOSURE57 CI SUCCESS, 209 conjugate pairs changed at fixed 6144 budget; log-derived 68.25/128 H1 and 67.25 signed, 69th cell substep 5 fails. COMPOSE59 registered to recheck original archive and pair SHIFT58 on new envelopes, 16/64/256 local parts. No new DNS, no full donor certification, R³ OPEN. No new PDF.


### 14.12.2026. · H12 COMPOSE59 completed / MODAL60 registered
[Result and next protocol](findings/H12-COMPOSE59.md) · [summary](evidence/H12-COMPOSE59/summary.json). CI 49327071170 SUCCESS; 3276 scalar checks, zero failures, 16/64/256 parts 68.25/68.421875/68.47265625, paired SHIFT58 yields identical endpoints. Full residual/phase and donors OPEN. MODAL60 preregistered one fixed-budget 96-pair swap on reconstructed actual 6144 reference, late data saved for reuse, no repeated 96³ DNS. Outcome pending. R³ OPEN.


### 14.12.2026. · COUPLED60 — zajednička L²–H¹ bilanca (dopuna 6.7B)
[Izvod](findings/H12-COUPLED60.md) · [sažetak](evidence/H12-COUPLED60/summary.json). 12000 lokalnih racionalnih kontrola bez kršenja; nova ponderirana U=b²+κa² ograda uz eksplicitne premise, paired replay registriran. Kanonski COMPOSE59 već integriran u 889a1f7a; aktivni MODAL60 49329793119 zadržan, novi posao ne rekonstruira modove niti ponavlja DNS. PDF 6.7B samo zasebna lokalna dopuna. H12 i R³ OPEN.


### 14.12.2026. · SIGNED-RAMP61 / 6.8
[Finding](findings/SIGNED-RAMP61.md) · [reproduction](evidence/SIGNED-RAMP61/check61.py) · [summary](evidence/SIGNED-RAMP61/summary.json). Exact smooth-donor signed split and remote coefficient epsilon_K→0, no prior uniform tail cap; conditional H_K threshold, not original S_K threshold. 23576 rational checks, 6 short periodic integrations, 24 rows, max identity defect 1.00614e−16; spatial signed P sensitivity retained. COUPLED60 completed with no gain; MODAL60 active, no duplicate. H12, near/high action H_K, EXIT_R3 and general R³ OPEN. Local 1261-page PDF from verified 6.7 and 6.7B; [manifest](SIGNED_RAMP61_PDF_MANIFEST.json), binaries not uploaded.


### 14.12.2026. · MODAL62 / SIGNED-GAP63
[MODAL62](findings/H12-MODAL62.md): CI 3327 skalarnih provjera, 0 kršenja; oba ZIP-a SHA/CRC potvrđena lokalno, 17605 strukturnih kontrola. Novi uvjetni H12 1113/16=69.5625/128, sign 547/8, bez SHIFT58 dobitka. [SIGNED-GAP63](findings/SIGNED-GAP63.md): točan radijalni gap, sufiksna memorija istog H_K; dovoljno 40.647355 umjesto 27.805692, univerzalni H_K OPEN. 122545 racionalnih provjera, 18 spremljenih punih 3DNS dijagnostika, max identitet 3.552714e-15, prostor osjetljiv. CI registriran, ne nova DNS. H12, FT31-I, EXIT_R3, globalni R³ OPEN. [Sažetak](evidence/SIGNED-GAP63/summary.json) · [indeks izvora](evidence/SIGNED-GAP63/source_index.json).


### 14.12.2026. · GAP63 independent CI SUCCESS / local 6.9R
[Run 49357548274](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49357548274), job 151895409420, artifact 16794940292: downloaded ZIP SHA/CRC verified; JSON byte-identical to local. [PDF manifest](SIGNED_GAP63_PDF_MANIFEST.json), 1263 pages, verified 6.7 parent, 7 new pages, original 6.8 bytes unavailable; PDF local only. No repeated DNS, no theorem admission. Next: all-window high-only signed H_K and independent full H12 residual/phase/donors; no further duplicate scalar replay.


## 14.12.2026. · SIGNED-RICCATI64 / širi audit
[Izvod i odluka](findings/SIGNED-RICCATI64.md), [indeks izvora](evidence/SIGNED-RICCATI64/review_index.json). GAP63 potvrđen i već integriran. Zadržani kvadratni viskozni kredit daje jači dovoljan prag za isti H_K, 41.900063 (GAP63 40.647355), uz sve stare premise. Lokalno 52001 racionalna kontrola bez kršenja; CI tek registriran. H12 69.5625/128, faza/rezidual/donori i univerzalni R3 OPEN. Nema novog DNS-a ni admissiona.


## 14.12.2026. · SIGNED-WINDOW65 — stvarno visokoskalno napajanje
[Protokol](findings/SIGNED-WINDOW65.md), 24 arhivska FT31-J stanja, puni operator, potpisani kanali i prozori; bez nove DNS. Registrirano, ishod još nije potvrđen. H12 i R³ OPEN.


## 14.12.2026. · WINDOW65 verified / COMMON-MASK66 registered
[Rezultat](findings/SIGNED-WINDOW65-result.md), [sažetak](evidence/SIGNED-WINDOW65/summary.json), [neovisna aritmetika](evidence/SIGNED-WINDOW65/audit65.py). SUCCESS, 72 rows, 594 checks, max identity 1.43e-17 and operator 1.75e-15. K32 8/8 spatial Jb sign flips, zero full positive sampled windows. [COMMON-MASK66](findings/COMMON-MASK66.md) exact polynomial missing-mode split, fixed 128 archive compared on 96 mask, registered only; H12/FT31-I/EXIT/global R³ OPEN. RICCATI64 52001 checks CI SUCCESS, conditional threshold only.


## 14.12.2026. · COMMON-MASK66 confirmed / 6.10R
[Rezultat](findings/COMMON-MASK66-result.md), [sažetak](evidence/COMMON-MASK66/summary.json), [audit](evidence/COMMON-MASK66/audit66.py). Run 49368410877 SUCCESS, 24 rows, 294 checks, identity defect 2.08e-17. All eight K32 Jb sign flips disappear on same-field common mask. Direct effect 9.31× common-field change, panel only. [Local PDF manifest](WINDOW65_MASK66_PDF_MANIFEST.json), 1264 pages, 1261 parent text matches, 3 new pages visually verified. Binary not uploaded. Parallel RAW-SHELL-NS01 49369077422 active, preserve; next audit its full-window and resolution results. H12/FT31-I/EXIT/global R³ OPEN.

## 14.12.2026. · RAW-SHELL-NS01 i NS02
[Izvod i provjere](findings/RAW-SHELL-NS01.md) · [NS01 rezultati](evidence/RAW-SHELL-NS01/local_summary.json) · [lokalni pokusi NS02](evidence/RAW-SHELL-NS02/local_summary.json). CI 49369077422 SUCCESS, 30 001 racionalna provjera, 890 dijagnostičkih redaka, 12 periodičkih integracija. Arhivski integrali za K=22,23 osjetljivi su na mrežu. Novi dovoljan uvjet zahtijeva ograničiti jednostrani rad samo pri rješavanju prolaza 1/8 do 1/4 na visokim skalama. Dodatni ulaz prolazi oba praga na K=8, ali na K=16,32 najveći je omjer na kraju t=0,8 i ispod 1/8. NS02 registriran za t=2 na 128³ i 160³. Provjeriti promjenu s korakom, prostornu osjetljivost i ostaje li maksimum na kraju. H12 i univerzalna regularnost R³ ostaju otvoreni.

## 14.12.2026. · RAW-SHELL-NS02 i NS03

[Analiza i graf](findings/RAW-SHELL-NS03.md) · [Provjere](evidence/RAW-SHELL-NS03/review03.json). NS02 3/3 i NS03 6/6 uspješno. Na torusu postoji računalno ograđen protuprimjer obveznom redoslijedu vrhova za posebnu obitelj rješenja. U punim 3D pokusima na 128³ pri jednakim E₀ i ν par vremena za K=8,16 prelazi s (0,41, 0,57) na (1,37, 0,33) promjenom početnog polja. Na K=32 povrat energije osjetljiv je na mrežu. Sljedeći cilj je uniformno ograničiti istodobni pozitivni rad pri prolazu umnoška od 1/10 do 1/5 na visokim skalama. Izvod daje dovoljan uvjet, univerzalni korak ostaje otvoren. H12 i regularnost na R³ otvoreni.


## RAW-SHELL-NS04 · 14.12.2026.
[Exact remote split and conditional passage criterion](findings/RAW-SHELL-NS04.md). 141000 local rational scalar checks, zero failures. Archived field audit and one targeted overlap crossing prefix registered. No proof admission; high-only signed work, H12 and R3 OPEN.

## VORTEX-DECAY01 · 14.12.2026.

[Izvod i graf](findings/VORTEX-DECAY01.md) · [Pet pokusa](evidence/VORTEX-DECAY01/review04.json). Za prekid i povrat napajanja izvedeni su dovoljni uvjeti za prepolovljenje jake vrtložnosti i zasebno za smanjenje vrha. Na 128³ između 0,50 i 0,60 mjera Z₁₂ pada 45,43 %, a najveća uzorkovana vrtložnost raste 9,91 %. Dvije ponovne integracije s gušćim vrednovanjem odvajaju učinak uzorkovanja od pogreške rezanja. Otvorena je jednolika ograda vremenskih integrala Rayleighova kvocijenta na području jake vrtložnosti. R³ ostaje otvoren.


## RAW-SHELL-NS05 · 14.12.2026.
[Annular signed work and NS04 audit](findings/RAW-SHELL-NS05.md). NS04 4/4 CI success, crossing audit from logs. Both very low and very high contributions vanish in normalized L¹ on R³, leaving growing annular work minus exact viscosity. 32264 exact local checks, 12 synthetic snapshot diagnostics, 24 archived field replays registered (no new DNS). H12, EXIT and universal premise OPEN.

## VORTEX-DECAY02 · 14.12.2026.

[Izvod i graf](findings/VORTEX-DECAY02.md) · [Sedam periodičkih integracija](evidence/VORTEX-DECAY02/review02.json). Uz rez kao na 256³ druga čestica raste 12,56 % dok Z₁₂ pada 52,21 %. Viskoznost sustiže rastezanje oko t=0,679. Točan 3D protuprimjer odbacuje obvezno usporavanje u svakoj fazi rasta. Dovoljan uvjet za nastavak dopušta rijetke nalete. Treba ograničiti volumen njihovih putanja iz operatora. Opća regularnost na R³ ostaje otvorena.


## NS05 rezultat / NS06 common mask
[Audit and frozen multiplier](findings/RAW-SHELL-NS06.md). NS05 success, 96 archived diagnostics; 23/32 spatial sign flips, zero temporal. NS06 exact four-term split, local 8 checks, archive-only worker registered. R³ and H12 OPEN.

## VORTEX-DECAY03 · 14.12.2026.

[Bilanca i graf](findings/VORTEX-DECAY03.md) · [Provjere](evidence/VORTEX-DECAY03/audit03.json). Pri gotovo jednakom vrhu u t=0,40 i 0,64 udio iznad 20 razlikuje se 24,65 puta. Omjer vremenskih integrala tog udjela za cijela dva naleta iznosi 230,45 na najvišem rezu, ali ovisi o pragu i početnom polju. Četiri reza i 10 kontrola. Na R³ je izvedena dovoljna procjena preko volumena i kratkih intervala rada. Jednoliko zatvaranje procjene ostaje otvoreno.


## RAW-SHELL-NS07 — 14.12.2026.
[Izvod](findings/RAW-SHELL-NS07.md): egzaktni potpuni kvadrat potpisanog rada i viskozne rezerve; 30.000 racionalnih kontrola, šest kratkih periodičkih evolucija i 90 dijagnostika, max defekt 1.28e−15. Ograda visokih skala ostaje otvorena. NS07 arhivski CI registriran, provjeriti stvarni run; ne ponavljati arhivsku evoluciju. VORTEX-DECAY03 očuvan. H12/EXIT/R³ OPEN.

NS07 završni audit: run 49385156899 SUCCESS; 48 arhivskih dijagnostika, max 1.86e−15, pozitivno 42/48. Izvodi i manifest 6.12R evidentirani. Uniformna ograda OTVORENA.


## DOUBLE-LEDGER01 · 14.12.2026.
[Joint physical and spectral dynamics](findings/DOUBLE-LEDGER01.md). Exact double telescope, separate production and viscous loss sums, positive allocation with local commutator; weighted renewal cost. 27007 local rational checks, six synthetic states, final identity 1.78e-15 and matrix 5.55e-17. Archived CI registered, no new DNS. Uniform critical premise OPEN.


## RAW-SHELL-NS08 — 14.12.2026.
[Izvod](findings/RAW-SHELL-NS08.md): vremenska projekcija i nužan budžet S≥J²/(4D), egzaktni rastav na vremensku varijancu i ortogonalni gubitak. Lokalno 80.000 Fraction kontrola prošlo; CI tri overlap arhiva registriran. Stvarni S nije dostupan iz spremljenih skalara. R³ OPEN.

## VORTEX-DECAY04 · 14.12.2026.

[Izvod i graf](findings/VORTEX-DECAY04.md) · [Provjere](evidence/VORTEX-DECAY04/audit04.json). Egzaktan periodički primjer dopušta rast vrha uz početni pad volumena na svim regularnim unutarnjim pragovima. U zasebnom pokusu između 0,26 i 0,68 rana skupina slabi za 48,8 %, kasna jača za 74,9 % po geometrijskoj sredini omjera. Nakon 0,68 svih 7.105 kasnih čestica do 0,80 slabi uz pozitivan integral rastezanja. Na R³ izvedena je vremenska nejednakost za ponderirani višak i nužna granica razlika brzine pri mogućem slomu. Opća konačnost integrala ostaje otvorena.


## DOUBLE-LEDGER01 · završni CI
27007/27007, šest sintetičkih stanja, tri FT31-J snapshot replays. ZIP SHA256/CRC potvrđeni, lokalni JSON identičan po hash-u. Neto Z' prostorno osjetljiv (−73.67%), globalna regularnost OPEN. [Izvod i audit](findings/DOUBLE-LEDGER01.md).


NS08 završni audit: run 49386887790 SUCCESS, 80000 racionalnih kontrola, vremenski dodatak donjoj ogradi 4.02–4.42%. Stvarni S nije dostupan iz scalar arhive. NS09 registriran za ciljani prefiks .52 i stvarni radijalni/međumodalni/unutarmodalni rezidual; provjeriti run. R³ OPEN.


## RAW-SHELL-NS09 · završni audit
3/3 CI SUCCESS, measured source S on matched overlap crossing. N128 radial projection cost 85.7273%, minimum 13.0699%; spatial S difference +0.3117%, dt difference -0.0206%. [Result and provenance](findings/RAW-SHELL-NS09.md). Output ZIP metadata recorded, bytes not independently rehashed. No new DNS in audit. Next reuse saved checkpoints; uniform R³ OPEN.


NS10: potpisana radijalna projekcija, 12000 racionalnih kontrola lokalno. Registriran replay 9 originalnih NS09 stanja bez DNS evolucije, s SHA256/CRC i reprodukcijom spremljenih skalara. Univerzalna ograda OPEN.

## VORTEX-DECAY05 · 14.12.2026.

[Izvod i graf](findings/VORTEX-DECAY05.md) · [Provjere](evidence/VORTEX-DECAY05/audit05.json). U 3D pokusu za osnovni prag 20 rubni član daje 99,63 % i 99,90 % integriranoga viskoznog gubitka u bilanci koncentracije. Pokretni prag može promijeniti predznak izmjerene stope. Tri fizička reza i kvadrature do 512³. Pri mogućem slomu na R³ izvedena je nužna donja ograda logaritamskog prosjeka 8π²/27 za navedeni izbor praga i pondera. Gornja ograda za opći nastavak ostaje otvorena.


## SHELL-CONSERVATION01
NS10 CI and ZIP verified. [Exact radial countercontrol](findings/SHELL-CONSERVATION01.md): no universal positive instantaneous radial variance fraction on active T³ band. 3000 local rational checks, full sparse convolution and 27 stored-scalar projections. CI registered, no new DNS. Uniform R³ OPEN.


## SHELL-BIRTH01 / 14.12.2026.
SHELL-CONSERVATION01 CI 49391068411 SUCCESS (3000+27). Novi egzaktan desni limes radijalnog troška pri aktivaciji praznih ljusaka; na istom protuprimjeru V_rad(0+)=.52546055 (58.0623% S), ne skok fizičke energije. 3000 racionalnih kontrola i 8 kratkih lokalnih punih T3 integracija, uparena N razlika 1.82e-8. Registrirana ciljana dulja kampanja bez ponavljanja NS09, uz RAW08 sampled memory. [Izvod](findings/SHELL-BIRTH01.md). Uniformni Pρ, H12, FT31-I, EXIT_R3, globalni R³ OPEN.

## VORTEX-DECAY06 · 14.12.2026.

[Izvod i graf](findings/VORTEX-DECAY06.md) · [Provjere](evidence/VORTEX-DECAY06/audit06.json). Dva glatka polja na R³ s istom energijom i geometrijom iznosa vrtložnosti daju suprotne početne promjene vrha i koncentracije. U periodičkom pokusu na dva reza snižavanje viskoznosti za 10 % od t=0,64 povećalo je maksimum F₂₀ oko 6,13 puta na finijem rezu, a vršnu vrtložnost 1,65 %. Uvjet nastavka iz geometrije svih visokih razina i smjera rastezanja pri rekordima enstrofije. Dokaz uvjeta za proizvoljne podatke ostaje otvoren.


SHELL-BIRTH01 confirmed workflow [49392424291](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49392424291), status completed; no new CI results claimed without logs. Local 6.13R PDF verified, 1276 pages, 453 bookmarks; [manifest](SHELL_BIRTH01_PDF_MANIFEST.json), binaries not uploaded. Parent 6.12R checksum matched. No competing changes overwritten.


SHELL-BIRTH01 final CI 4/4 SUCCESS. Five ZIP SHA/CRC verified; 39 independent archive checks. N96 Pmax .119513 at .10, end .00485059 at .50, no sampled .2 hit; raw signed sampled windows K8/16 nonpositive, K32 no windows. [Final audit](findings/SHELL-BIRTH01.md) · [6.13R final PDF manifest](SHELL_BIRTH01_FINAL_PDF_MANIFEST.json). Parallel DECAY06 preserved. Uniform signed source, H12, FT31-I, EXIT and R³ OPEN. Binaries local only.


## SHELL-COHERENCE02 · 14.12.2026.
[Log-shell curvature](findings/SHELL-COHERENCE02.md). Exact full-operator affine profile obstruction and conditional endpoint lower bound on radial variance; 12500 local rational checks, nine verified archived fields, no new DNS. R/V 98.8315–99.9921%; three sampled times insufficient for continuous integral. CI registered, global R³ OPEN.

## VORTEX-DECAY07 · 14.12.2026.

[Izvod i graf](findings/VORTEX-DECAY07.md) · [Konstrukcija na R³](findings/VORTEX-DECAY07-PROOF.md) · [Provjere](evidence/VORTEX-DECAY07/audit07.json). U 3D pokusu enstrofija nakon pada prelazi prvi rekord uz neto prijenos energije na sitnije skale. Na cijelom prostoru trajanje oslabljenog rastezanja ulazi u donju ogradu gubitka potrebnog za povratak. Izvedena je konstrukcija proizvoljno dugog konačnog niza rekorda pri zadanoj energiji i viskoznosti uz promjenu početnih podataka. Procjena beskonačnog niza na istoj putanji ostaje otvorena.

## VORTEX-DECAY08 · 14.12.2026.

[Uvjetna lema za jednu putanju](findings/VORTEX-DECAY08.md) · [Bilance i provjere](findings/VORTEX-DECAY08-CHECKS.md). Oznaka fluida s difuzijom daje donju ogradu preostalog volumena vrtložnosti. Uz omeđen normalizirani moment reda 6/5 mogući prvi slom zahtijeva neomeđena trajanja udvostručenja u vremenu τ na podnizu. Lokalni test odbacuje primjer iz samih dviju bilanci. Periodički 3D pokus prošao četiri udvostručenja. Neomeđen profil i pretvorba usporavanja u kontrolu fizičkog vremena ostaju otvoreni.

## VORTEX-DECAY09 · 14.12.2026.

[Procjena fizičkog vremena](findings/VORTEX-DECAY09.md) · [Primjer i pet pokusa](findings/VORTEX-DECAY09-CHECKS.md). Uz omeđen puni normalizirani moment reda 6/5, dovoljno visoki dugi blokovi po m udvostručenja imaju ponderirani trošak barem reda m log m. Uz pozitivnu preostalu energiju i niz presjeka s omeđenim profilom, prvi slom zahtijeva koncentraciju energije u točki. Pri polovljenju viskoznosti gubitak do četvrtog prijelaza pada s 9,12 % na 3,87 %. Zbrajanje trajanja bez pondera i neomeđen profil ostaju otvoreni.

## VORTEX-DECAY10 · 14.12.2026.

[Izvod](findings/VORTEX-DECAY10.md) · [Graf i provjere](findings/VORTEX-DECAY10-CHECKS.md). Ako u točki ostaje energija m, lokalni gubitak na zadnjem intervalu duljine τ mora biti barem reda ν m^(3/5) τ^(1/5). Energija mora ući kroz rub prije nego što je tlak prenese preko rastućeg praga brzine. U obrnutom periodičkom pokusu unutarnji rad tlaka mijenja predznak prvo na višem pragu, a globalni prijenos prema sitnijim skalama ostaje pozitivan za rez K=3 na svim uzorcima. Isključenje koncentracije i regularnost ostaju uvjetni.


## TAIL-GAP01 / 14.12.2026.
[Izvod](findings/TAIL-GAP01.md) — egzaktni završni rep jednak globalnom defektu E; Δ>0 ⇒ liminf S_K≥.581665136, slabiji cilj od RAW08 regularnosti .116333027. Spektralni moment spaja DECAY09 i RAW08. 20.000 lokalnih racionalnih kontrola, 9 punih T³ polja, 45 rezova, max operator 2.15e−15. COHERENCE02 CI potvrđen, 4/4 ZIP SHA/CRC; jeftin novi replay registriran. DECAY10 očuvan. H12, EXIT_R3, FT31-I, globalni R³ OPEN.


TAIL-GAP01 završni CI 49405382600 SUCCESS; izlazni ZIP SHA/CRC neovisno PASS, JSON identičan lokalnom. 6.14R PDF (1281 str., 458 oznaka), lokalno verificiran, [manifest](TAIL_GAP01_PDF_MANIFEST.json); binarni prijenos pending. R³ OPEN.


## TAIL-RATE02 / 15.12.2026.
[Izvod](findings/TAIL-RATE02.md) — egzaktne globalne nužne ograde Y≥c Δ^(9/5) E^(-6/5) τ^(-4/5) i A≥c2 Δ^(7/5) E^(-4/5) τ^(1/5). UVJETNO jaki L² trag, ne H¹ nastavak. 9000 Fraction, 4 ZIP SHA/CRC, 11520 uparenih uzorkovanih prozora, bez kršenja i novih DNS. [6.15R manifest](TAIL_RATE02_PDF_MANIFEST.json), PDF lokalni, CI registriran. R³ OPEN.


## STRESS-COV01 / 15.12.2026.
TAIL-RATE02 CI 49416909609 SUCCESS; output hash metadata, not independently rehashed. [Kutna kovarijanca sile i minimalna jezgra](findings/STRESS-COV01.md): C_new/C_old=√2/3, c_new=2.89587882…; RAW08 i NS05 primjene, 9000 Fraction i 18 sintetičkih 3D RHS provjera, max operator 5.45e−16. Arhivski replay 9 originalnih NS09 stanja registriran, bez nove evolucije. [6.16R manifest](STRESS_COV01_PDF_MANIFEST.json), binaries local only. Global R³ OPEN.


## STRESS-MEMORY02 / 15.12.2026.
STRESS-COV01 CI SUCCESS 27/27; max operator 2.155e−15. [Izvod](findings/STRESS-MEMORY02.md): stvarni vodeći niskofrekvencijski koeficijent Duhamelove memorije dan integriranim devijatorom, eksplicitna χ−1 ograda za EXIT. 6000 racionalnih kontrola, 18 R³ Gaussian RHS i 12 sintetičkih memorijskih dijagnostika, max kvadratura 6.76e−15. Nema nove DNS. [6.17R manifest](STRESS_MEMORY02_PDF_MANIFEST.json), binaries local only. CI registriran, R³ OPEN.


## STRESS-ANGULAR03 / 15.12.2026.
STRESS-MEMORY02 CI 49435240298 SUCCESS, log and output digest metadata reviewed. [Izvod](findings/STRESS-ANGULAR03.md): angular Minkowski cap 2/15 and C=.10395957; stronger terminal-defect necessary rate c=3.55238383. Explicit conditional low χ⁻¹ error adapter using L² error, residual and heat memory. 9000 Fraction, 24 full-space RHS, 36 pair and 12 prescribed memory diagnostics, max Fourier quadrature 6.073e−15, no violations. New targeted CI registered, no DNS. [6.18R PDF manifest](STRESS_ANGULAR03_PDF_MANIFEST.json), binaries local only. H12, FT31-I, EXIT_R3, uniform signed action and global R³ OPEN.


## EXIT-WINDOW01 / 15.12.2026.
STRESS-ANGULAR03 CI 49444163294 SUCCESS, log and digest metadata reviewed. [Izvod](findings/EXIT-WINDOW01.md): sharp normalized X²≤||e||₂||∇e||₂/(2π), relative error dissipation, conditional integrated small-data restart within a verified smooth window. 9000 Fraction, 15 radial R³ quadratures, max ratio defect 4.44e−16; no DNS. [6.19R manifest](EXIT_WINDOW01_PDF_MANIFEST.json), local binaries only. New CI registered; no EXIT or global proof admission. [Checkpoint](evidence/EXIT-WINDOW01/checkpoint.json).


## EXIT-WINDOW02 / 15.12.2026.
EXIT-WINDOW01 CI 49452381439 SUCCESS; 9000 Fraction, 15 radial checks. [Izvod](findings/EXIT-WINDOW02.md): squared relative energy and tensor residual, optimized Young parameter; half the preceding weighted threshold in the zero-residual case. 12000 exact checks, 36 full T³ RHS diagnostics, 16 scalar optimizer checks, max energy defect 3.6603e−16. No new DNS or R³ certificate. [6.20R PDF manifest](EXIT_WINDOW02_PDF_MANIFEST.json), binaries local only. CI registered. H12, FT31-I, EXIT_R3, uniform signed action and global R³ OPEN. [Checkpoint](evidence/EXIT-WINDOW02/checkpoint.json).

EXIT-WINDOW02 CI 49459591045 SUCCESS; independently downloaded ZIP SHA/CRC PASS, result JSON byte-identical to local, exact counts and defects unchanged. Remote worker blob differs from local, code byte identity unresolved and recorded. No further PDF version, no proof admission. R³ OPEN.


## EXIT-PRODUCT03 / 15.12.2026.
[Izvod](findings/EXIT-PRODUCT03.md): neovisna revizija SYNTHESIS48/49 i primjena Millerovog objavljenog praga; A=.2 ν=.08 trogaussovski podatak s proizvoljnim solenoidalnim H¹ perturbacijama do r=2 (oba relativna normna budžeta, .946235 praga), r=2.83 prema DRNAS produktnom pragu (.992307). Uvjetni produktni prozor iz EXIT-WINDOW02 bez Fourierova omotača aproksimacije. Devet egzaktnih Gaussian parova, dva nulta simbolička defekta, 1000+72 racionalnih provjera; no DNS. [Manifest 6.21R](EXIT_PRODUCT03_PDF_MANIFEST.json), binaries local only. CI registered, not yet verified. H12, FT31-I, historic EXIT certificates and universal R³ OPEN. [Checkpoint](evidence/EXIT-PRODUCT03/checkpoint.json).


EXIT-PRODUCT03 CI 49467712150 SUCCESS; log-reviewed 9 Gaussian pairs, zero symbolic defects, 1000+72 controls. Local source/result SHA and ZIP CRC confirmed; remote archive digest metadata only.

## RADIAL-GATE04 / 15.12.2026.
[Izvod](findings/RADIAL-GATE04.md): egzaktni optimalni kontinuirani radijalni kapacitet, uvjetni prag C_cont=137.942944 uz sve radijuse; ne zamjenjuje dyadički 119.509017. 12000 Fraction, 24 ekstremizatorske i 18 alternativnih R³ kvadratura, max defekt 1.22125e−15. Novi CI registrira 9 spremljenih NS09 polja, bez nove evolucije. Aktivni NS-SAT 49468801264: proof_chain i autonomous_research SUCCESS, AUTO aktivan pri čitanju, universal UNKNOWN. [6.22R manifest](RADIAL_GATE04_PDF_MANIFEST.json), binaries local only. H12, FT31-I, historic EXIT, uniform S_K and global R³ OPEN. [Checkpoint](evidence/RADIAL-GATE04/checkpoint.json).


## 15.12.2026. · RADIAL-GATE04 erratum 6.22R-a
Izvorni run 49476825291 neuspješan zbog transpozicije u očekivanom hashu 128-80 ZIP-a; 3/3 ponovno preuzeta arhiva potvrđene starijim TAIL-GAP01 digestima, CRC 3/3. Lokalni replay 36 redaka uspješan; ista skala P_rho razlika 7.01144% pri prostornom profinjenju nasuprot 0.00105103% pri prepolovljenom dt. Ne zaključivati konvergenciju ili S_K iz repnog kapaciteta. [Nalaz](findings/RADIAL-GATE04.md), [kontrolna točka](evidence/RADIAL-GATE04/checkpoint.json). NS-SAT AUTO 49468801264 aktivan; ne duplicirati. H12, FT31-I, R³ OPEN. Binarni 6.22R-a lokalno, manifest u repozitoriju.


## RADIAL-BUDGET05 — 15.12.2026.
[Izvod](findings/RADIAL-BUDGET05.md): radijalni layer-cake po dA, uvjetno H1 nastavak iz potpisane primitive. 6000 racionalnih kontrola, 45 uzorkovanih dijagnostika, devet kratkih T3 evolucija. 15/15 lokalnih prekoračenja apsorbirano u zbrojenoj ogradi; univerzalna primitiva otvorena. RADIAL-GATE04 popravljeni CI 49485087177 SUCCESS očuvan. Lokalni PDF 6.23R manifest, binarni prijenos nije izveden. Novi CI registriran, provjeriti run ID.


STRAIN-POLAR06: 6000 rational checks and 16 instantaneous periodic diagnostics, multimodal cap .7037–.8091 of RADIAL-BUDGET05. Coherent shear no improvement; universal premise OPEN. Previous CI 49486149710 success. New archive worker registered, not yet confirmed. PDF 6.24R manifest; binary not uploaded.


## 15.12.2026. · RECHARGE-CLOSURE10 / 6.27R
[Izvod](findings/HARMONIC-COST07.md) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json) · [PDF manifest](RECHARGE_CLOSURE10_PDF_MANIFEST.json). Run 49514082158 SUCCESS 60/72³, 1288 sampled clipped checks, max 8.591e−14, no tolerance violations, 16 uncertified block reports. 12000 local exact algebra controls, 9263 negative excess. Signed R_M retained; sufficient ∫R_M dr=O(L²) on unbounded traversed blocks, not established. Pressure renewal threshold ν³/(24 C_S³) for same common C_S. Archive spectral ledger re-read: 8541 sampled windows, 30 unresolved near-empty observations, zero continuous certificates. PR #433 not merged, workflow at 0ac05ed6; no fresh DNS, no native SAT or universal proof. Parent 6.26R intact, 6.27R local, binary upload pending. P0 existing energy-bankruptcy path only; H12, FT31-I, EXIT and global R³ OPEN.


## 15.12.2026. · RECHARGE-CLOSURE10 / 6.28R — apsorpcijska margina
[Kanonski izvod](findings/HARMONIC-COST07.md) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json) · [PDF manifest](RECHARGE_CLOSURE10_MARGIN_PDF_MANIFEST.json). BLOCK-CLOCK10 49517410416, SIGNED-CLOCK11 49520240001, margin replay 49524426473 oba SUCCESS. Kontinuirana apsorpcijska margina δ=(1−c/ν)+: egzaktna ponderirana donja cijena, uvjetna regularnost. 12000 Fraction i 1288 uzorkovanih kontrola; max pozitivni Hölder defekt 2.636e−23, multiplikativni 0, 16 necertificiranih izvještaja. Na 72³ donja ograda 6.446e−6 prema ΔE=.011101231246, prva tri praga nula. Ne promovirati slabu ogradu kao dokaz. Nema novog DNS ni native SAT. PR #433 nije spojen. Lokalni 6.28R PDF 1317 str., binarni prijenos pending; original 2.6 i 6.27R sačuvani. P0 dokazati kontrolu potpisanog izvora ili ponderirane margine; R³ OPEN.


## 15.12.2026. · RECHARGE-CLOSURE10 / 6.30R
[Kanonski izvod](findings/HARMONIC-COST07.md) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json) · [PDF manifest](RECHARGE_CLOSURE10_LOCAL_PRESSURE_PDF_MANIFEST.json). Udaljeni, spori i slabo poprečni Bernoullijevi izvori imaju konačnu akciju iz energetskog budžeta; samo lokalni visoki geometrijski izvor ostaje P0. 12000 Fraction, 36 trenutnih R³ kvadratura, 643 arhivska T³ stanja iz 49536885308 (oba ZIP SHA/CRC i tri state SHA potvrđeni); 7301 uzorkovani prozor, 27 near-empty, 0 kontinuumskih certifikata, max identitetski defekt 5.747e−17. Skalirna prepreka trenutnoj ogradi. Bez nove DNS/native SAT. 6.30R lokalni 1323 str.; binarni prijenos pending. R³ OPEN.

HARMONIC-COST07 49549386677 automatski pokrenut wildcard okidačem nakon integracije reprodukcijskog checkera; nije namjerno dispatchan. Izvedba u tijeku pri provjeri. Okidač sužen na četiri stvarne skripte evolucije, mjerenja i audita; ručni workflow_dispatch i concurrency očuvani, konfiguracijski commit [skip ci] radi izbjegavanja duplikata. Nema dostupne radnje za otkazivanje; ne brojati ponovljenu evoluciju kao neovisan znanstveni rezultat.


## 15.12.2026. · RECHARGE-CLOSURE10 / 6.31R
[Kanonski izvod](findings/HARMONIC-COST07.md) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json) · [sažetak](evidence/HARMONIC-COST07/cubic_bprime_summary.json) · [PDF manifest](RECHARGE_CLOSURE10_HARMONIC_PRESSURE_PDF_MANIFEST.json). Egzaktni harmonijski korolar potpisanog tlačnog budžeta i negativna kontrola dviju bilanci (Y~(T-t)^(-4/5), puni momentum rezidual najmanje reda 1/(T-t), NIJE NS rješenje). 4 simbolička reziduala nula, 27 zamrznutih B′ stanja max 2.22045e-16, 51 kubično stanje ×2 praga ×2 kvadrature; visoki prag neaktivan, niži oba predznaka, 3 nerazriješena aktivna čvora po kvadraturi. Nema novih kontinuumskih prozora ili nove DNS; prethodni ledger 7301 prozor,27 near-empty,0 certifikata. Run 49549386677 automatski duplikat 5/5 SUCCESS; PR #433 otvoren. 6.31R lokalni PDF 1327 str., binarni prijenos pending. Isti P0 vremenska kontrola lokalnog Π_* / Q_g; globalni R³ OPEN.


## 15.12.2026. · 6.32R RECHARGE-CLOSURE10
[Kanonski izvod](findings/HARMONIC-COST07.md) · [reprodukcija](evidence/HARMONIC-COST07/check_speed_normal_ledger.py) · [sažetak](evidence/HARMONIC-COST07/speed_normal_summary.json) · [PDF manifest](RECHARGE_CLOSURE10_SPEED_NORMAL_PDF_MANIFEST.json). Egzaktni centrirani normalni rad i stvarna lokalna R³ kontrola nastanka praznog repa, relativna stopa nije uniformna. 204 arhivske kontrole, 108 praznih, 0 pozitivnih Cauchy/variance defekata; niži prag V/A≈0,5805%, ne lokalni Π_*. RAW15 5/5 SUCCESS, 174/240 padova kandidatnog poda. P0 centrirani lokalni signed rad otvoren. 6.32R lokalni PDF 1331 str., 508 oznaka, 13 priloga; očuvano svih 1327 prethodnih tekstova, 5 rastera, 507 oznaka, 12 priloga; 4 nove stranice provjerene. PDF SHA256 1c82570691d323f4c1f6a17c899ab07f3ac1747661dc551f270036e9a2a9d618. Binarni upload nije izvršen. PR #433 otvoren. Global R³ OPEN.


## 16.12.2026. · RECHARGE-CLOSURE10 / 6.45R
[Izvod](findings/HARMONIC-COST07.md) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json). Spori potpisani/apsolutni rad o(sqrt(Dg)) na hipotetskom slomu kad Dg divergirа, inače omeđen; puna viskoznost u H_net, apsorpcijski θ dodatak ne zanemarivati. 20.000 Fraction provjera; 867 ponovljenih arhivskih skalara, 6 dosegnutih i 3 nedosegnuta bloka, max fizički rezidual .000751079, split 1.11e−16, bez kontinuumskih certifikata. GEOMETRIC23 13/14, EVENT26 11/12, NS-SAT AUTO aktivan; ne duplicirati. Novi RAW08 prozori 0, kršenja neodređena. P0 neto potpisani visoki rad i Dg ili nesumabilna cijena. Global R³ OPEN.


## 16.12.2026. · RECHARGE-CLOSURE10 / 6.46R
[Izvod](findings/HARMONIC-COST07.md) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json). Maskirani kontakt nije nužno aliasing, egzaktna komplementarna korekcija i puni/maskirani Galerkinov kvartični budžet. TG64 SLOW-HIGH32 dt 1/.5, 2 SHA/CRC arhiva, 578 čvorova, max bridge 2.493e−14, fizička korekcija −.0167220 kroz putanju; TG96/ABC64 još aktivni/queued, ne duplicirati. GEOMETRIC23 14/14, EVENT26 12/12. RAW08 novih prozora 0, kršenja neodređena. P0 isti, R³ OPEN. Lokalni 6.46R PDF, binarni prijenos pending.


## 16.12.2026. · RECHARGE-CLOSURE10 / 6.47R
[Izvod](findings/HARMONIC-COST07.md) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktno odvajanje polinomnog projekcijskog rada i amplitudnog ostatka; kubična uniformna L^p ograda, ponderirani bound 4√3 C_A√(MD)/√ν; o(√D) na istoj hipotetskoj slomnoj putanji. 54 trenutne provjere, 578 novih čvorova SLOW-HIGH32, 3468 bridge/split provjera, max 4.8941e−14; 7 dosegnutih/3 nedosegnuta bloka, max rel. energetski rezidual 7.463e−7. SLOW-HIGH32 4/6 i smoke, TG96/ABC64 dt/2 aktivni. RAW08 novih prozora 0, kršenja neodređena. P0 isti, R³ OPEN. Lokalni 6.47R PDF, binarni prijenos pending.


## 16.12.2026 · 6.48R — SLOW-HIGH32 završen, Fourierova ograda kvadrature
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Baza 7a79640e38efd711b2a73797eb04c401e887c740; konkurentni CLIPPED-QUADRATURE34 očuvan. Run 49711049700 smoke+6/6, dva nova ZIP-a SHA/CRC, 578 novih scalar čvorova, max split 4.885e−14 i relativni energetski rezidual 7.4625e−7, 7 dosegnutih/3 nedosegnuta bloka. Egzaktno za fiksni periodički Fourierov polinom: alias kvadrature ≤||B||₂ sqrt(24ζ2+2ζ4)||ΔF_m||₂/(N−3b)², ||ΔF_m||₂≤√5||∇u||₄²+2|| |u||Δu| ||₂. Na istoj kontroli N96 gornja ograda ~39.46 puta manja, još bez certifikata predznaka. 213 workflow datoteka, 25 zadnjih runova, 30 otvorenih PR-ova u prvoj stranici; PR433 otvoren. Bez novog DNS-a/dispatcha. P0 nepromijenjen, globalni neforsirani R³ OPEN; RAW08 kršenja nepoznata (novi prozori nisu provjereni). Oba 2.6 naslova pronađena u Library; T=2.355 prijavljen ali izvorni ZIP nije pronađen.


### 6.49R — 16.12.2026. — puna arhiva hold72
[Izvod](findings/HARMONIC-COST07.md), [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Artefakt 16858375545 SHA potvrđen, 41/161 stanja i 6 parnih T_ij provjera. 93 uzorkovana RAW08 prozora, 13 near-empty; 0/93 iznad uvjetnog praga, kontinuumska kršenja nepoznata. ΔE=.0236003869217, energetski rezidual 4.275e−10. P0 nepromijenjen, R³ OPEN. Novi alias bound −47.56% na istom 192³ stanju, nije certifikat predznaka. SLOW-HIGH32 završeno, PR433 otvoren/konfliktan; bez dispatcha ili nove DNS. Paralelni CORE zapisi očuvani.


### 17.12.2026. — P0 dualni trošak obnove (istraživački audit)
[RECHARGE-ANGLE08, dopuna](findings/RECHARGE-ANGLE08.md) · [globalna mapa](GLOBAL_SYNTHESIS.json). Egzaktno kvadratno dovršenje s toplinskim faktorom i terminalnim spektrom; dualna ograda 15.79–17.78x jača od osnovne kutne na dvije povezane T3 kontrole, nije kinetička disipacija. 6 uzorkovanih prijelaza, 0/6 kršenja stres-hijerarhije pri 1e-6, K1 prelazi uvjetni RAW08 prag; 41 arhivski N40 čvor, max band rezidual 5.40e-9. NHC pending, bez novog DNS/native dispatcha, 18 RAW08 prozora neprovjereno. PR433 otvoren; R3 OPEN. Novi kumulativni PDF nije proizveden bez potpunog roditelja.


### 17.12.2026. — P0 radijalno istezanje i udaljena protukontrola (research only)
[Izvod](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). Egzaktni početni R3 p_zz=-9a²/14+2b²/5 ne ovisi o radijalnoj ovojnici eksplicitne solenoidalne jezgre. Pri rastućoj središnjoj ovojnici viskoznost može lokalno povećavati istezanje. Dvije kompaktne rotirane udaljene konfiguracije s identičnim lokalnim poljem, E,Y i nu daju suprotne a'(0)=+.918553/−2.014991. Odbacuje lokalni autonomni zakon monotone redukcije, ne globalnu regularnost. Simbolika i izravna R3 kvadratura: max greške 6.66e−12 i 7.8e−15; glatki periodički FFT .000157086, kompaktni FFT nedovoljno razlučen. No new DNS or NHC/native dispatch; 18 RAW08 prozora neprovjereno, kršenja nepoznata. 50160211630/50159215125 dovršeni, 0 novih admissions, PR433 otvoren. R3 OPEN; bez novog PDF-a.


### 18.12.2026. — P0 trajnost tlačnog napajanja (numerički T3, research only)
[Izvod i ledger](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). 13 povezanih punih periodičkih Galerkin evolucija do .04/.12, 413 čvorova, N48/64/80, odvojene prostorne/dt usporedbe. Na N80 do .12 aksijalno a raste +.091785, poprečno pada -.203764; tlak integrirano +.239247/-.092496. Omega raste u oba. Aksijalni mid->low prijenos mijenja neto smjer nakon .04, a lokalni tlačni doprinos ostaje pozitivan. Max E rezidual 9.875e-8, band 6.2003e-7, 22800 uzorkovanih RAW08 prozora, bez punog q prijelaza, najveći S=.00470676; 0 kontinuumskih certifikata, 18 starih prozora neprovjereno. Gaussian overlap: E,Y nisu identični kao u egzaktnoj kompaktnoj konstrukciji. NHC pending, bez novog native dispatcha/PR merge/PDF-a. 57 očuvan; globalni R3 OPEN.

### 18.12.2026. — P0 provjera prvog obrata (NEGATIVAN numerički rezultat)
[Izvod i ledger](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). Tri T3 produžetka do .24, N48/64/80 dt=.006; N64 dt=.003 nepotpun do .15. N80 uzorkovani obrat a' u [.186,.192], N64 nema obrata do .24; u .192 N80 kontinuumski-formni zbroj +.04917739, projekcijski ostatak -.06516486, stvarni Galerkin a'=-.01598747. Odbacuje se zaključak o razlučenom obrtu. Stari parni prijenos mijenja predznak [.060,.062] uz pozitivan a'. 174 čvora, max E/pojas rezidual 1.3991e-6/2.1564e-6; 11205 uzorkovanih RAW08 prozora, bez punog q prijelaza, 0 kontinuumskih certifikata, 18 starih neprovjereno. N80 fizički gubitak 24.43017787, neto visoki dotok 5.00589828. NHC pending, bez novog native dispatcha/PDF-a. R3 OPEN.


### 18.12.2026. — P0 puni tlak na N96 (NUMERIČKI T3, research only)
[Izvod i ledger](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). Ispravak: raniji miješani tangentni rezidual s maskiranim tlakom nije čista Galerkinova projekcijska pogreška. N96 dt=.006 dovršen do .24, lokalni dt=.003 od .18 do .21; N112 djelomično do .06. Puni NS tangent na N96 polinomu +.03203220 pri .192 i -.03314018 pri .204, lokalni dt/2 potvrđuje predznake (razlike <=2.23e-8); 126³/144³ dva izraza tlaka slažu se do 3.564e-13. Tlak ostaje pozitivan ali slabi, vorticitet raste. Nema kasne N112 usporedbe ili potvrde stvarnog kontinuumskog obrata. 63 čvora, 2790 uzorkovanih RAW08 prozora, bez punog q prijelaza, 0 kontinuumskih certifikata, 18 starih neprovjereno. N96 E gubitak 24.43018073, high net 5.00584429, E/band rezidual 1.39936e-6/2.15642e-6. Lokalni ZIP s 9 checkpointova; binarni prijenos pending. 59 očuvan; 50194620391 DB11 samo T3 prefiks, 50195476214 R3 UNKNOWN; NHC pending, bez novog native dispatcha/PDF-a. R3 OPEN.

### 18.12.2026. — P0 N112 pressure turn refinement (NUMERIČKI T3, research only)
[Izvod i ledger](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). N112 dt=.006 full to .24 (41 nodes), local .003 from same .180 checkpoint to .216 (13 nodes). Pad152 full tangent signs [.198,.204], Galerkin [.204,.210]; N96/N112 agree on .192 positive and .204 negative full tangent, but difference .0194514 exceeds N112 negative margin .0136888. No spatial certificate. Pressure drop .0596183 with trace/dev parts .0195808/.0400376; pressure source-band cancellation not energy transfer. Independent pressure formula <=6.85e-13, local dt/2 tangent <=2.617e-8. E loss24.43018142, high net5.00582919, E/band residual1.39954e-6/2.15627e-6; 2460 sampled RAW08 windows, no observed full crossing, 0 continuous certificates, old18 unverified, true violations unknown. 16 local modal checkpoints, binary not uploaded. RECORD60 preserved; PR433 open, no native dispatch/NHC/PDF, R3 OPEN.


### 18.12.2026. — P0 N112 ulazni parovi tlaka (NUMERIČKI T3, research only)
[Izvod i ledger](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). Bez nove evolucije, 7 izvršenih statičkih kontrola (6 coarse, 1 linked half), pad152. U .192–.204 C_p pada .0596183; L,M doprinos -.0485456, L,H +.0267975, H,H -.0009254. T_H,M raste, a H energija raste .4005692; fizikalni gubitak 1.2540587, max band rezidual 3.385e-7, tlak 1.2721e-12, antisimetrija 2.1744e-13. Nije nova potvrda obrata niti R3 prijenos. 0 novih RAW08 prozora, 18 starih neprovjereno, kontinuumska kršenja nepoznata. Half .204 i pad160 nedovršeni zbog timeouta. PR433 oba joba success, ostaje otvoren; 61 očuvan. Bez native dispatcha/NHC/PDF-a. Sljedeće neovisno N128+ profinjenje cijele putanje ako resursi dopuštaju. R3 OPEN.


### 18.12.2026. — P0 N128 prostorno profinjenje (NUMERIČKI T3, research only)
[Izvod i ledger](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). N128 dt=.006 full do .24 (41 čvor), lokalni .003 od .18 do .216 (13 čvorova), pad172. N112/N128 puni tangent ima isti uzorkovani obrat [.198,.204], razlike .00496116/.00636424 sada manje od obiju predznačnih margina; nije stroga prostorna ograda. N128 Galerkin također mijenja predznak [.198,.204], lokalni dt/2 [.198,.201]. Tlačna potpora pozitivna ali slabi; a pada dok omega raste. Dvije formule tlaka <=2.081e-12, lokalni dt/2 puni tangent <=3.820e-8. E loss24.43018152, high net5.00582721, E/band residual1.39959e-6/2.15624e-6. Sedam parnih stanja, skew1.63425e-13; .192-.204 E loss1.25405873, high gain .40056911, pair ledger residual3.38501e-7. 2460 novih uzorkovanih RAW08 prozora, bez punog prijelaza, max S=.02371005, 0 kontinuumskih certifikata, 18 starih neprovjereno, kontinuumska kršenja nepoznata. 62 očuvan; PR433 otvoren, zadnji autonomni job 48 iteracija/0 novih admissions. NHC/native dispatch/PDF nisu izvršeni. Lokalni ZIP s modalnim poljima nije udaljeno učitan; sljedeće stvarna potpisana obnova i druga geometrija, bez dupliciranja. R3 OPEN.


### 18.12.2026. — P0 potpisani centroid N112 (NUMERIČKI T3, research only)
[Kanonski nalaz i reprodukcija](findings/DRNAS-YOYO-SIGNED-BAND-CENTROID63.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). 16 SHA-provjerenih modalnih checkpointova (9 osnovnih, 7 povezanih half, .180 zajednički), bez nove DNS. U .192-.204, lokalni tlak slabi dok m=Z_H/E_H raste 20.13757524->20.45988787, m' 25.55571322->27.99303523, ponderirani C_HH 111.27316793->140.00336793. E loss1.2540587241, Z_H gain9.1157309344, signed T_Z9.7656832328, visc .6499557246, HH dose1.5041350593 (dio T_Z). Max statički rezidual 2.274e-12, matched dt/2 m' diff8.581e-7, max Z integralni rezidual1.58802e-5 u .180-.216. Egzaktni weighted HH identitet nije fizički Biot–Savart HH niti kritični linearni rad; ne zbrajaju se. Lokalni obrat nije univerzalno slabljenje sitnih skala. 0 novih RAW08 prozora, starih18 neprovjereno, kontinuumska kršenja UNKNOWN. NHC/native dispatch/PDF nisu izvršeni; PR433 otvoren, oba joba success. N128 binarni izvor nije dostupan za ovaj replay. 63 očuvan; R3 OPEN.


### 18.12.2026. — P0 prostorna potpisana bilanca enstrofije N112 (NUMERIČKI T3, research only)
[Izvod i kumulativni ledger](findings/DRNAS-YOYO-MATERIAL-TIDAL-PRESSURE02.md) · [globalna sinteza](GLOBAL_SYNTHESIS.json). Egzaktno Z_chi'=P_chi-D_chi+J_chi za fiksnu težinu, komplementarni J se poništava, Galerkinov R zadržan. 16 arhiviranih stavki (15 jedinstvenih), pad128 i 2 provjere pad144, max identity 9.095e-13, padding 2.502e-12. Isti .192–.204: centralni/komplementarni Z rast 2.29654833/19.39853928; P 6.17532/21.19643, D .600825/5.075835, J -3.277985/+3.277985; komplement 89.41% ukupnog rasta. Oba rastu uz pad tlačne potpore i uzorkovanog maksimuma; nema dokaza premještanja maksimuma ili cjelovitog YO-YO ciklusa. E loss 1.254058724 (isti prethodni prozor, NE zbrajati); stock residual max 1.984e-6, local dt/2 max tangent difference 3.229e-6. 64 očuvan. PR433 oba loga success, +visc recovery zadržan; 220 workflows, 30 runova, 30 PR, active/queued 0. Bez nove DNS/native dispatch/NHC/PDF; RAW08 novih prozora 0, starih 18 neprovjereno, kontinuumska kršenja nepoznata. R3 OPEN.

## 29. 12. 2026. · DRNAS 4.0.1 · FIELD-SYS40

[Kanonski nalaz](findings/FIELD-SYS40.md) · [Rukopis i kod](sustavi_4_0/integracija/README.md). Devet faza, nativni profil full, RESEARCH_ONLY. Egzaktni protuprimjer zatvorenosti do trojnih korelacija uz isti spektar tlaka. Jedan prihvaćen numerički prijelaz N320/N352. MIX i H² povratka ostaju negativne kontrole. Potrebna uniformna ograda novih doprinosa na podnizu prvih dosega. Cijela rezerva ¾D₃ sačuvana. R³ OPEN.

## 29. 12. 2026. · DRNAS 4.1.2 · FIELD-PRED160

[Nalaz](findings/FIELD-PRED160.md) · [Rukopis i kod](sustavi_4_0/predikcija_160/README.md) · [Računske pretpostavke](sustavi_4_0/predikcija_160/ROUNDING.md). Novi egzaktni par slaže se do četvrtog reda uz suprotne Z‴. Na interpolantu MIX160 koraka 573 uz kontrolu zaokruživanja dobiveno je Z′(h) ∈ [7,259765, 7,260105]. Ograda se ne prenosi na izvornu MAC putanju. Na jednoj etapi N320/N352 utvrđena je promjena uloga dvaju donora. Gornja kumulativna ograda ostaje otvorena. RESEARCH_ONLY, nova nativna kampanja NOT_RUN, rezerva ¾D₃ sačuvana.
