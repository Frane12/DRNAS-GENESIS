# DRNAS — središte teorije polja fluida

[**DRNAS 4.1.2 · Koja faza mijenja prognozu?**](sustavi_4_0/predikcija_160/README.md) · [Rukopis, 14 stranica](sustavi_4_0/predikcija_160/predikcija.pdf) · [Kontrola zaokruživanja](sustavi_4_0/predikcija_160/ROUNDING.md) · MIX160 i prijenos energije na N320/N352

[**DRNAS 4.0.1 · Opažljivost, povratna veza i prijelazi između rekorda**](sustavi_4_0/integracija/README.md) · [Rukopis](sustavi_4_0/integracija/sustav.pdf) · [FIELD-SYS40](findings/FIELD-SYS40.md) · 29. 12. 2026. · R³ OPEN

[**DRNAS NS 1.0**](ns_research/README.md) povezuje CORE, SAT, GENESIS, NEMESIS i CAPTURE. Pokreni `python3 drnas.py --ns-research autonomous` za periodičku 3D kampanju s provjerom rezultata i odvojenom istraživačkom memorijom. Opća regularnost ostaje otvorena.

**[RAW-ANGULAR-MID12](findings/RAW-ANGULAR-MID12.md) · [CORE-ACTIONS-CUMULATIVE-AUDIT12](findings/CORE-ACTIONS-CUMULATIVE-AUDIT12.md)** — novi ciljani presjek 13.12.2026.; kutni koeficijent 10/3, egzaktni replay i konzervativni prostorni status. R³ OPEN. [CI](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49175873682) · [registar lokalnih PDF-ova](DOCUMENTS.md).


**Aktualni ciljani presjek, 13.12.2026.: [CORE-AUDIT-BRIDGE11](findings/CORE-AUDIT-BRIDGE11.md)** — ispravak numeričke klasifikacije predznaka, matematička dopuna malog kritičnog režima i provjereni BRIDGE07/LOCAL-DONOR/UNIFIED rezultati. [Podaci i reprodukcija](evidence/CORE-AUDIT-BRIDGE11/README.md). Raniji PDF-ovi i nalazi ispod ostaju povijesni izvori; ne poistovjetiti zelene CI ishode s prostornom razlučivošću.

Odluka Frane, 11.12.2026.: postojeća mapa research/navier_stokes/teorija_polja je jedino trajno navigacijsko i istraživačko središte za sve cikluse teorije. Prvo čitaj [STATUS.md](STATUS.md), zatim [kronologiju](findings/INDEX.md), [izvorni protokol](v2/README.md) i [registar formula](v2/formula_ledger.json). Izvor 2.0 i prethodne revizije se ne brišu.

**[Teorija polja fluida 3.0 — glavni dokument (PDF, 120 stranica)](DRNAS_Teorija_polja_fluida_3_0.pdf)**

Prvih 18 stranica povezuje obnovu energije po frekvencijskim pojasima, lokalnu bilancu i geometriju vrtložnosti s provjerama na sirovim poljima. Slijede sve 102 stranice [izdanja 2.9](DRNAS_Sinteza_2_9_EXIT04.pdf), uključujući 2.8. Izvodi i brojčani rezultati imaju zasebne oznake valjanosti. Pitanje opće regularnosti ostaje otvoreno.

**[FIELD-TRANSFER01 · Faza, gustoća prijenosa i smjer smicanja](findings/FIELD-TRANSFER01.md)** · [Pokretanje kroz drnas.py](transfer/README.md) · [Pet radova i arhivi](evidence/FIELD-TRANSFER01/manifest.json) · [Registar relacija](evidence/FIELD-TRANSFER01/relations.json). Dopuna od 13.12.2026. zadržava lokalne ograde, numeričke prognoze i protuprimjere kao zasebne rezultate.

- [Ponovno napajanje repa na skalama 4, 8 i 16](findings/CORE-RENEWAL-4-8-16.md) · [podaci i provjera](evidence/CORE-RENEWAL-4-8-16/manifest.json) · 13.12.2026.
- [Nalaz FIELD-3-0](findings/FIELD-3-0.md) i [provjerni podaci](evidence/FIELD-3-0/manifest.json) za javno izdanje od 12.12.2026.
- [Dokumenti i arhivi](DOCUMENTS.md): točne reference, verzije i dostupnost.
- [STATUS.md](STATUS.md): točno mjesto nastavka, ulazi, nedostajuće provjere, kriterij opovrgavanja.
- [FT31-N integrirani nalaz](findings/FT31-N-ENERGY-POTENTIAL-AND-DYNAMICS.md): povezuje skalarni Core budžet, materijalnu energiju, tlak i parnu geometriju.
- [FIELD-PAIR-DEFORMATION](findings/FIELD-PAIR-DEFORMATION.md), [FIELD-PAIR-RENEWAL](findings/FIELD-PAIR-RENEWAL.md) i [FIELD-PRESSURE-STRETCH-EVOLUTION](findings/FIELD-PRESSURE-STRETCH-EVOLUTION.md): glavni parni/istezni identiteti, rezultati i otvorene ograde.
- [FIELD-SCALE-FEEDING-CAPACITY](findings/FIELD-SCALE-FEEDING-CAPACITY.md): kapacitet izravnog spektralnog izvora, fazne kontrole i otvorena dinamika modalnih smjerova.
- [FIELD-NORMALIZED-RATE-TURN](findings/FIELD-NORMALIZED-RATE-TURN.md): skalno nepromjenjiv kriterij enstrofijskog obrata i njegova periodička provjera.
- [findings/](findings/INDEX.md): sačuvani zapisi #291 i integrirani nalazi za materijalnu energiju, tlak, istezanje i obnovu parova. Numerički rezultati nisu automatski prihvaćeni.
- [v2/](v2/README.md): povijesni LaTeX 2.0, izvorna inventura 333 blokova/izraza, sačuvani auditi 10–14. Inventura nije 333 potvrđene formule.
- [PROTOCOL.md](PROTOCOL.md): pravilo zapisivanja i integracije.

Dokazni ledger [#153](https://github.com/Frane12/DRNAS-GENESIS/issues/153), istraživački dnevnik [#291](https://github.com/Frane12/DRNAS-GENESIS/issues/291), sinteza [#349](https://github.com/Frane12/DRNAS-GENESIS/pull/349). Globalni R³ UNKNOWN. Nema automatskog admissiona, izmjena solverskog koda ili zaobilaženja integracijskog protokola.

## Paralelni nalazi, ista teorija

[Prateći registar dopune 2.7](DOPUNA_2_7_REGISTAR.md) čuva FT27, ACTIVE17/18 i njihove granice. Zasebna kronologija FIELD-10–24 čuva materijalnu geometriju i rubnu energiju. ID-ovi nisu međusobno zamjenjivi. Oba slijeda ostaju u ovoj mapi i moraju se razmotriti prije odabira sljedeće obveze.

## Nastavak kroz Core 0.41.24-candidate
[CORE-FLUID01](findings/CORE-FLUID01.md) povezuje GND11/A23 kritični rezidual s izvršivim nastavkom i zasebnim auditom. Lyapunovov budžet iz prihvaćenih panela, parna geometrija, tlačno istezanje i otvorene R³ obveze u [planu](evidence/CORE-FLUID01/roadmap.json).


## PACKET-MIN11–13 — dopuna 12.12.2026.
[Integrirani audit spektralnog napajanja, viskozne memorije i nelinearnog obrata](findings/PACKET-MIN11-13-INTEGRATED-AUDIT.md): egzaktni identiteti, uvjetni nastavak, 23 periodičke simulacije u tri kampanje i negativne kontrole. Nije nova PDF verzija niti dokaz regularnosti.

## BLOCK-CLOSURE01–14 — životni vijek energetskog lanca
[Sinteza lifetimea, obnove i uskog rubnog kanala](findings/BLOCK-CLOSURE01-14.md) · [izvorne skripte, rezultati i manifest](evidence/BLOCK-CLOSURE01-14/manifest.json). Globalni R³ OPEN; glavni PDF nije izmijenjen.


## FIELD-GAUSS-SCALE01 — objedinjeni fizikalno-matematički zapis (13.12.2026.)
[Objedinjena energija, geometrija, memorija i prostor skala](findings/FIELD-GAUSS-SCALE01.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE01/audit.py). Egzaktna jednadžba Gaussove kovarijance u varijabli skale, potpisani rad filtriranih gradijenata, šest periodičkih integracija. R³ OPEN; glavni PDF i native Core neizmijenjeni.


## FIELD-GAUSS-SCALE02 — kompresija i selektivna disipacija (13.12.2026.)
[Egzaktni zakon udjela, Jensenova i vremenska ograda](findings/FIELD-GAUSS-SCALE02.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE02/audit.py). Šest periodičkih integracija, 206 povezanih snimki; obrat početnog polja mijenja znak prijenosa. Gruba vremenska ograda nije korisna u pilotu. R³ OPEN; glavni PDF i native Core neizmijenjeni.


## FIELD-GAUSS-SCALE03 — lokalna anizotropija (13.12.2026.)
[Matrična ograda kovarijance i potpisanog rada](findings/FIELD-GAUSS-SCALE03.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE03/audit.py). Devet lokalnih Galerkin integracija, 309 povezanih snimki; nova lokalna ograda ~55–56% uža u pilotima, ali ne certificira pad energije. R³ OPEN; glavni PDF i native Core neizmijenjeni.


## FIELD-GAUSS-SCALE04 — potpisano istezanje i međuskalski ostatak (13.12.2026.)
[Egzaktno razlaganje, oštrija svojstvena ograda i numerička provjera](findings/FIELD-GAUSS-SCALE04.md) · [reprodukcijski kod](evidence/FIELD-GAUSS-SCALE04/audit.py). 12 periodičkih integracija, 222 povezane snimke; uzorkovana ograda rada manja od disipacije u 12/12 kratkih putanja, 78–90% uža od SCALE03. Nisu puni viskozni prozori, nije kontinuumski certifikat. R³ OPEN; glavni PDF i native Core neizmijenjeni.

## CORE-DYNAMIC-NEAR21–29 — spektralna obnova i trajanje usklađenosti (13.12.2026.)
[Objedinjeni nalaz](findings/CORE-DYNAMIC-NEAR21-29.md): egzaktni energetski ciklusi i donorski lanac; negativne kontrole univerzalnog pada učinkovitosti i koherencije. NEAR29 daje egzaktni zakon promjene kuta u Hilbertovu prostoru. Sljedeća obveza: zajednički vremenski budžet potpisanog donorskog rada i raspoložive energije, bez pretpostavljenog pada γ ili η. R³ OPEN; glavni PDF i native Core neizmijenjeni.

## NEAR35 — objedinjena sinteza i lokalna kritična disipacija (13.12.2026.)
[NEAR35](findings/CORE-DYNAMIC-NEAR35-SYNTHESIS.md) povezuje donorski lanac, kritični spektralni rad, prostornu deformaciju i viskoznu disipaciju s ograničenim certifikatima glatkoće. Četiri lokalne periodičke integracije; native CORE NOT_RUN za ovaj korak, glavni PDF nije izmijenjen, R³ OPEN.

## NEAR36–37 — tenzorska disipacija i dinamika (13.12.2026.)
[NEAR36–37](findings/CORE-DYNAMIC-NEAR36-37.md): egzaktni Sylvesterov identitet i evolucija tenzora s Hessianom tlaka i komutatorom filtriranja. NEAR37 provjerava Eulerovu derivaciju funkcionala na razlučenim periodičkim poljima, ne zatvoren kontinuumski certifikat. R³ OPEN.

## COMPOSITE43 — objedinjeni kriterij nastavka (13.12.2026.)
[CORE-COMPOSITE43](findings/CORE-COMPOSITE43.md) povezuje dinamičku teoriju i paralelne spektralne leme. Nova apsolutna i relativna dovoljna kontrola istog potpisanog impulsa, bez dijeljenja malim rezervoarom u apsolutnoj verziji. Sedam lokalnih referentnih integracija, ne native CORE; univerzalna premisa nije dokazana. R³ OPEN.

## COMPOSITE44 — vremenska koherencija i viskozna rezerva
[CORE-COMPOSITE44](findings/CORE-COMPOSITE44.md) daje egzaktno prozorsko dovršenje kvadrata, zonu pozitivne obnove i kontrolu produkta vremenske koherencije, donorske disipacije i kritične L³ norme. Replay 9964 kandidatska prozora, bez nove DNS ili native CORE provjere. R³ OPEN.

## COMPOSITE45 — integrirani viskozni kredit visokih modova
[CORE-COMPOSITE45](findings/CORE-COMPOSITE45.md) spaja SCHUR21 s prozorskom memorijom COMPOSITE44 i odvojenim potpisanim deformacijskim doprinosom. 7 kratkih lokalnih integracija, 441 kandidatski prozor; nema nove native CORE provjere, intervalne certifikacije niti univerzalne premise. R³ OPEN.

## COMPOSITE46 — modalna deformacijska ograda i pozitivna obnova
[CORE-COMPOSITE46](findings/CORE-COMPOSITE46.md) daje težinsku Schurovu ogradu i eksplicitnu kontrolu s pozitivnim visokim impulsom, uz faznu negativnu kontrolu. Sedam lokalnih referentnih integracija, ne native CORE; bez pune viskozne vremenske certifikacije. R³ OPEN.

## COMPOSITE47–52 — međuskalni tok i donorski vremenski budžet
[CORE-COMPOSITE52](findings/CORE-COMPOSITE52.md): egzaktni međuskalni most, potpisani tok i memorija, donorske zalihe i uvjetna ograda trajanja neto predaje. Šest periodičkih integracija, 19452 preklapajuća prozora, 308 punih viskoznih prozora. Univerzalna kontrola obnove donora ostaje otvorena; R³ OPEN. Glavni PDF i native CORE neizmijenjeni.

## COMPOSITE54 — vanjsko napajanje i transportni komutator
[CORE-COMPOSITE54](findings/CORE-COMPOSITE54.md): egzaktni trokanalni prijenos, dovoljna relativna kontrakcija, negativni rezultat široke norme deformacije. Šest periodičkih integracija; uniformni uvjet i R³ regularnost otvoreni.

## COMPOSITE55–56 / MINIMAL P0 — dinamika i provjera kampanja
[Objedinjeni nalaz](findings/CORE-COMPOSITE55-56-MINIMAL-P0.md): egzaktni izvodi zakrivljenosti, lokalni numerički obrat, audit svih sedam CI poslova, RAW-FRACTION33 i LIFETIME31 negativne kontrole. R³ OPEN.

## MINIMAL02–04 — minimalni sustav i potpisana geometrijska kompenzacija (13.12.2026.)
[MINIMAL02](findings/CORE-MINIMAL02.md) izdvaja visokofrekvencijsko samorastezanje; [MINIMAL03](findings/CORE-MINIMAL03.md) daje Betchovljev geometrijski identitet; [MINIMAL04](findings/CORE-MINIMAL04.md) daje evoluciju filtrirane deformacije. [Integrirana dopuna kompenzacije](findings/CORE-MINIMAL04-COMPENSATION.md) uvodi Θ_K i egzaktni vremenski ponderirani most do potpisanog HHH budžeta. Četiri periodička DNS, 12 skalnih dijagnostika, bez prostorne konvergencije i bez univerzalne premise. R³ OPEN; glavni PDF nije izmijenjen.

## MINIMAL05 — završna redukcija geometrijske ograde (13.12.2026.)
[MINIMAL05](findings/CORE-MINIMAL05.md): uvjetna apriorna H¹ ograda preko pozitivnog viška srednje deformacije nad viskoznim pragom, odnos prema poznatom kriteriju, dealiased audit četvrtog stupnja i neovisne negativne kontrole. MINIMAL04 5/5 PASS; MINIMAL05 numerički rezultati nisu još dostupni pri zapisu. R³ OPEN.



**[RAW-UNIFIED-RELATIONS38 — objedinjeni potpisani sat, Gram i nove 3DNS](findings/RAW-UNIFIED-RELATIONS38.md)** (14.12.2026.) · [reprodukcija](evidence/RAW-UNIFIED-RELATIONS38/audit.py) · [rezultati](evidence/RAW-UNIFIED-RELATIONS38/results.json). Sedam lokalnih konfiguracija, negativna kontrola pada Z uz rast ρ; uvjetni H12 ostaje otvoren. R³ OPEN; glavni PDF nije izmijenjen.

**[CORE 35–38 · Od deformacije do lokalne bilance enstrofije](findings/CORE-STRAIN-LOCAL35-38.md)** (14.12.2026.) · [Jednadžbe](evidence/RAW-RELATIONS37/EQUATIONS.md) · [Lokalne ograde i primjer Turn](evidence/RAW-LOCAL38/README.md). H05 pokriven do 6,25 i H12 do 175/288 na osnovnoj mreži. Ostatak H12 i opća regularnost na R³ ostaju otvoreni.

**[CORE COMPOSITION39 — potpisana dinamika](findings/CORE-COMPOSITION39.md)** · 9/9 CI izvršenja; objedinjene bilance, Gram, tlak, toplinski sat i rezidual. Nije novi nativni solver niti zatvorena skalarna teorija.

**[H12 CLOSURE40 / PHASE40](findings/CORE-H12-CLOSURE40.md)** · [CI sažeci i zapisi](evidence/CORE-H12-CLOSURE40/ci-summary40.json) · [kod ograde](evidence/CORE-H12-CLOSURE40/closure40.py) · [fazna ograda](evidence/CORE-H12-CLOSURE40/phase40.py). PHASE40 3/3 izvršenja; najbolji završeni prefiks 36/256 = 18/128, do 25/32, uz postojeće premise kontinuirane usporedbe. CLOSURE40 4/5 završeno pri zapisu. H12 i R³ OPEN; frozen 2/12, ciljano potpuno 6/12. Ne produljuje automatski LOCAL38 certifikat predznaka Z′.

### 14.12.2026. · CLOSURE40 final
CLOSURE40 5/5 CI executions completed. Last 480 modes / 512 reference cells (maximum ranking) covered 72/512 = 18/128, t=25/32, same endpoint as PHASE40 480/256. At that endpoint b=.14583076791872357 versus .07604159994762866 for the PHASE40 weighted480 reference (different reference/ranking, not an isolated phase-effect test). Both original terminal donor thresholds remain unevaluated. No new complete H12 certificate. [Final CI job](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49237643628/job/151476265110) · [SIGNED41 follow-up](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49242077740) launched on a research branch; its outcomes are not yet admitted. R³ OPEN.

**[H12 SELF46 — lokalna provjera zajedničke samointerakcije i disipacije](findings/CORE-H12-SELF46.md)** · SELF45 rani nosač 3200 modova, 52 arhivirane ćelije; 45,828125/128 kontrola pogreške, 45,203125/128 strogi pad Z prema lokalnom racionalnom replayu. Novi tangent nije sam produljio prefiks na istoj referenci. Neovisna revizija i puni H12 otvoreni.


**[SIGNED-GAP63 / MODAL62](findings/SIGNED-GAP63.md)** · [H12 audit](findings/H12-MODAL62.md). Egzaktni radijalni viskozni gap i jači dovoljan uvjet za isti potpisani impuls, uz otvorenu visokoskalnu premisu. H12 uvjetno 69.5625/128. R³ OPEN.

**[RECHARGE-CLOSURE10 / 6.30R — lokalni potpisani tlačni budžet](findings/HARMONIC-COST07.md)** · [reprodukcija](evidence/HARMONIC-COST07/check_local_pressure.py) · [rezultati](evidence/HARMONIC-COST07/local_pressure_summary.json). Egzaktna lokalizacija, uvjetni nastavak, R³ OPEN.
