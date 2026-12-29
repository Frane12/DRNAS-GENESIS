# Kronologija nalaza

Izvorni zapisi #291, kopirani bez mijenjanja njihova sadržaja; ne predstavljaju neovisnu revalidaciju. Prethodni auditi 10–14 u [v2/reviews](../v2/reviews).

- [FIELD-FINE15](FIELD-FINE15.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612234158)
- [FIELD-FINE16](FIELD-FINE16.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612392874)
- [FIELD-FINE17](FIELD-FINE17.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612502986)
- [FIELD-RENEWAL18](FIELD-RENEWAL18.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612592343)
- [FIELD-LIFECYCLE19](FIELD-LIFECYCLE19.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612693269)
- [FIELD-ALIGNMENT20](FIELD-ALIGNMENT20.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612754615)
- [FIELD-ORIENTATION21](FIELD-ORIENTATION21.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612824637)
- [FIELD-ENERGY22](FIELD-ENERGY22.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7612928462)
- [FIELD-BOUNDARY23](FIELD-BOUNDARY23.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7613047563)
- [FIELD-INTERFACE24](FIELD-INTERFACE24.md) — [izvor #291](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7613120470)
- [FT28-AUDIT01 / FT28-A01](FT28-AUDIT01.md) — 6 arhivskih DNS tragova, 4 egzaktna Core certifikata, otvorena PDE ograda i negativni rezultat konačnomrežne procjene; 11.12.2026.

- [FT28-A02](FT28-A02.md) — egzaktna konačnomrežna ograda iz reziduala; N24 obrat u (.145,.155), N32 obrat u (0,.2), arhivska usporedba i negativna kontrola; 11.12.2026.

- [FT29-A01 / 2.8-A3](FT29-A01.md) — materijalni obrat, 7/7 CI arhiva, 7000 rekonstruiranih predikcija, oštra egzaktna projekcijska korekcija, 4 lokalne kontrole, negativan rezultat prostorne konvergencije; 11.12.2026.


## FT30 — geometrija, naprezanje i vremenski odziv (11.12.2026.)
- [GND01](FT30-GEOMETRY-NETWORK-DYNAMICS01.md) — egzaktna ograda orijentacije i prijenosa, 4056 cijelobrojnih kontrola; #347/#348/#357, razdvojeni opsezi.
- [GND02](FT30-GND02-alignment-dynamics-pilot.md) — dinamika usklađenosti; tri kratka periodička DNS pilota; nema univerzalnog okidača obrata.
- [GND03](FT30-GND03-alignment-split.md) — rotacija i promjena oblika naprezanja; egzaktna oštra ograda; 9984 cijelobrojne kontrole, šest pokretanja.
- [GND04](FT30-GND04-stress-budget.md) — pet članova stresne bilance i projekcijska korekcija; četiri pokusa, prostor još nije konvergirao.
- [GND05](FT30-GND05-pressure-deformation-lag.md) — arhivski audit; nema stabilnog univerzalnog vremenskog pomaka tlaka.
- [GND06](FT30-GND06-dynamic-response-time.md) — odziv amplitude, uvjetna ograda vremena, protuprimjer točkastom modelu, 7126 preklapajućih prozora.
- [GND07](FT30-GND07-response-bound.md) — donja granica odziva na fiksnoj skali R³, konačnomrežna ograda M; sedam kratkih pokusa, pregruba za prognozu.
- [GND08](FT30-GND08-local-response-envelope.md) — lokalna rezidualna ograda i kontinuirani segmentni interval, 13 pokretanja; plivajući kandidati za certifikate.
- [GND09](FT30-GND09-adaptive-response.md) — jednostrana deformacija, segmentirani i adaptivni rezidual; osam pokretanja, 8112 uzoraka, 19/23 odziva na obje mreže s kandidatom gornje granice.
Svi navedeni FT30 zapisi su u mainu; brojevi uzoraka i pokretanja uključuju ponavljanja i preklapanje, ne predstavljaju neovisne eksperimente. DNS i plivajuće kontrole nisu egzaktni certifikati. Globalna regularnost R³ UNKNOWN.

- [GND09-R](FT30-GND09-full-residual-response.md) — zasebna racionalna dopuna paralelnog GND09; puni neodrezani T³ rezidual, filtrirani odziv amplitude 1% Taylor–Green u (.075,.085). Bez ponovljene DNS. R³ UNKNOWN.

- [GND10 — segmentirani puni rezidual](FT30-GND10-full-adaptive-response.md) — novi nesimetrični seed, puni i Q rezidual, osam završenih pokusa i jedan neuspjeli adaptivni N16; 22/23 kandidata na N32, plivajuće ograde, ne egzaktni certifikati.

- [GND11 — viskozna kontrola reziduala](FT30-GND11-viscous-residual.md) — egzaktna hibridna ograda, šest ponovnih evaluacija na arhivskim DNS tragovima; H^-1 slabiji na kratkim segmentima, minimum ne donosi bitno poboljšanje.

- [GND12 — kubična putanja](FT30-GND12-cubic-path.md) — Hermiteov defekt i kontinuirani prag, četiri evaluacije iz arhivskih DNS; N32 23/23 kandidata, 20.09x manja medijalna ograda, bez egzaktne intervalne aritmetike.

- [GND13 — racionalni odziv pokretne čestice](FT30-GND13-rational-moving-response.md) — puni neodrezani T³ rezidual, novi trodimenzionalni podatak s nenultom nelinearnošću; dvije egzaktne racionalne ograde, uži interval prvog 1% odziva (.0125,.013); tri DNS kontrole. Nije certifikat slučajnog GND10 polja ni R³.

- [GND14 — amplitudno-viskozni pregled](FT30-GND14-amplitude-viscosity.md) — 11 racionalnih provjera punog periodičkog reziduala na istoj obitelji polja; 10 obostranih intervala, jedan isključen odziv do .1; devet DNS pokretanja, 495 usporedbi bez povrede. Nije R³ niti proizvoljna geometrija.

- [GND15 — geometrija, viskoznost i skala](FT30-GND15-mixed-geometry-scale.md) — 17 racionalnih provjera, 15 obostranih intervala i 2 bez odziva do .1; 15 DNS kontrola (1140 krajnjih usporedbi bez povrede), 5 lokaliziranih periodičkih pokusa i analitički most na R³. Puni R³ certifikat otvoren.


## Paralelni slijed A3–A22 (11.12.2026.)
- [A3–A22: objedinjeni paketno-kontrakcijski registar](A3-A22-R3-CONTRACTION-LEDGER.md) — sačuvani numerički izvještaji, hashovi i uvjetni izvodi, bez admissiona.
- [A22: uniformna trenutna gradijentna ograda](A22-R3-UNIFORM-GRADIENT.md) — uvjetna r⁴ lokalizacija na R³, Gaussov primjer, četiri periodička 3D pokusa. Globalni R³ UNKNOWN.

- [GND16 — neperiodički Gaussov odziv na R³](FT30-GND16-R3-heat-reference.md) — puni neperiodički rezidual toplinske reference, racionalne ograde za A=10^-6 i 10^-5, dva negativna slučaja oštrine, tri periodičke DNS kontrole (96 usporedbi). Nije globalna regularnost.

- [GND17 — prvi Duhamelov član](FT30-GND17-first-picard-residual.md) — puni R³ rezidual O(A³t), uvjetna ograda brzine O(A³t²), tri arhivske periodičke kontrole i jedna nova DNS; nema novog egzaktnog R³ certifikata odziva.

- [GND18 — pooštreni Gaussovi rezidual](FT30-GND18-sharp-gaussian-residual.md) — racionalni Gaussovi integrali, oštrija stopa deformacije i neperiodički L² komparator; 8 racionalnih evaluacija, 4 periodička DNS pokretanja s novom L² dijagnostikom. Novi certifikat vremena odziva R³ nije zatvoren.

- [GND19 — gradijentno poništavanje i Gaussovi momenti](FT30-GND19-pressure-cancellation.md) — racionalni potencijal za Lerayevu ogradu, egzaktni B2–B4, osam evaluacija, četiri arhivske dijagnostike; nema dominantnog destruktivnog poništavanja triju članova u ispitanoj obitelji.

- [GND20 — neperiodički nelinearni integral i putanja](FT30-GND20-R3-nonlinear-interval.md) — sedam racionalnih evaluacija punog R³, dvije amplitude obostrano certificirane (.1 i .25), 273 segmenta; četiri nova periodička DNS pokretanja, 272 usporedbe s uključenim arhivama. A=.5/1 gornji kraj ostaje otvoren.


## FT31 — kritični budžet koncentracije (11.12.2026.)
- [FT31-CRITICAL-RENEWAL-BUDGET](FT31-CRITICAL-RENEWAL-BUDGET.md) — uvjetne skalno kritične ograde udvostručenja, L²_t L³_x kriterij, razdvojeni izvor Θ_K, negativna kontrola trenutne univerzalne logaritamske ograde pri fiksnim E/G, kritični rep i dovoljan kriterij loših vremena. Arhiv 9/9 pokretanja, 45 uzoraka, reproducibilan audit PASS, prostorna konvergencija NIJE zatvorena. Native Core NOT_RUN, R³ UNKNOWN.

- [CORE-FLUID01](CORE-FLUID01.md) — Core 0.41.23: izvršivi kritični rezidual, provjera checkpointa, nastavak i zastoj, 5 reproduciranih referenci i 3 nove DNS kontrole; uvjetni skalarni zaključci, R³ UNKNOWN.
- [GND21 — drugi Picardov član i filtrirana pogreška](FT30-GND21-second-picard-filtered-error.md) — puni neperiodički Duhamelov identitet i racionalna ograda filtrirane pogreške drugog iterata; 12 evaluacija, četiri arhivske i dvije nove periodičke kontrole. Nije novi certifikat odziva na R³.

- [GND22 — kontrolirani drugi Picardov centar](FT30-GND22-R3-second-reference.md) — racionalna solenoidalna aproksimacija unutarnjeg Leraya, pooštreni puni rezidual i dva obostrana R³ certifikata za A=.5; najbolji (.0145,.0205). Četiri evaluacije, 246 segmenata, jedna nova i šest arhivskih DNS kontrola. A=1 gornji kraj ostaje otvoren.


## FT31-B–G — ponderirani kritični budžet i višestruka obnova (11.12.2026.)
- [FT31-B–F registar](FT31-B-F-RENEWAL-LEDGER.md) — ponderirani Ψ/Φ kriteriji, dinamička negativna kontrola s fiksnom energijom, spektralna varijanca, helicitet i dva egzaktno ograđena porasta u posebnoj T³ klasi. Svi pripadni lokalni auditi ponovno PASS, bez novih DNS.
- [FT31-G](FT31-G-MULTISCALE-RENEWAL.md) — konačan budžet obnova fiksne relativne veličine u egzaktnoj posmičnoj klasi, tri porasta u kontinuiranom T³ rješenju (7/7 strogih racionalnih usporedbi; identičan ponovni izračun), četiri DNS traga/698 uzoraka, treća faza perturbiranog toka nedovršena. N64 visokofrekvencijski rep G .31722; prostorna konvergencija NIJE uspostavljena. R³ UNKNOWN.


## Integrirani nalazi — 11.12.2026.

- [FT31-N — integracija energetskog potencijala i dinamike](FT31-N-ENERGY-POTENTIAL-AND-DYNAMICS.md) — objedinjena sinteza EXIT04: racionalni Cauchy–Lyapunov budžet, FT31-N/O, materijalna energija, tlačna zakrivljenost, parna deformacija, kumulativna kompresija i spektralno napajanje. R³ UNKNOWN.
- [FIELD-PAIR-DEFORMATION](FIELD-PAIR-DEFORMATION.md) — egzaktne kinematičke relacije za relativnu energiju i usmjereni diferencijski gradijent; ispravak: `2q−2σ²` može biti negativan, periodički pilot uz ograničenja.
- [FIELD-PAIR-RENEWAL](FIELD-PAIR-RENEWAL.md) — egzaktni logaritamski budžet ponovnih kompresija, pet periodičkih 3D proračuna; konačni uzorci ne daju ogradu supremuma.
- [FIELD-PRESSURE-STRETCH-EVOLUTION](FIELD-PRESSURE-STRETCH-EVOLUTION.md) — evolucija napajanja vrtložnosti, oba egzaktna predznaka tlačnog člana, lokalizacija predznaka na glatke konačnoenergijske podatke na R³; nema R³ DNS-a ni apriorne ograde rasta.
- [CORE-FLUID01](CORE-FLUID01.md) — 0.41.24-candidate dodaje uvjetni racionalni budžet integrirane χ¹ pogreške; novi materijalni, parni, tlačno-vrtložni i spektralno-enstrofijski kanali ostaju zasebne razvojne obveze.
- [FIELD-SCALE-FEEDING-CAPACITY](FIELD-SCALE-FEEDING-CAPACITY.md) — kapacitet izravnog napajanja visokih frekvencija, modalne fazne/polarizacijske kontrole i kratke periodičke evolucije. Kapacitet nije zatvoreno gašenje; održavanje modalne korelacije ostaje otvoreno.
- [FIELD-NORMALIZED-RATE-TURN](FIELD-NORMALIZED-RATE-TURN.md) — točne evolucije G, I, P, normaliziranog istezanja qZ, spektralne frekvencije κ i relativne stope b; skalno nepromjenjivi kriterij traži apriornu ogradu viška χ_turn, a prikazani obrati su periodički/interpolirani.


## 12.12.2026. — PACKET-MIN11–13
- [Integrirani audit](PACKET-MIN11-13-INTEGRATED-AUDIT.md) — egzaktna faktorizacija i energetska bilanca, uvjetni kritični memorijski kriterij, šest članova derivacije R, 23 periodička DNS u tri kampanje, 13/7 prijelaza (silazni/uzlazni), negativne kontrole i MIN14 plan. R³ UNKNOWN.

## 12.12.2026. — Teorija polja fluida 3.0

[FIELD-3-0](FIELD-3-0.md) povezuje analitički primjer obnove na torusu, kratkotrajni rad po skalama, bilancu odrezanih modova i 43 konfiguracije periodičke simulacije. Uključuje provjeru predznaka prema finijoj mreži i ograničenja nalaza MIN i CLOSURE. [Glavni PDF](../DRNAS_Teorija_polja_fluida_3_0.pdf) · [Manifest](../evidence/FIELD-3-0/manifest.json). Opća regularnost ostaje otvorena.

- 13.12.2026. · [CORE-RENEWAL-4-8-16](CORE-RENEWAL-4-8-16.md) · Ponovno napajanje repa na skalama 4, 8 i 16. Osam periodičkih simulacija, 16 diskretnih odluka CORE-a i odvojena provjera početnih ograda na R³. [Manifest](../evidence/CORE-RENEWAL-4-8-16/manifest.json).

- 13.12.2026. · [BLOCK-CLOSURE01–14](BLOCK-CLOSURE01-14.md): životni ciklus energetskih pojaseva, negativne kontrole, potpisana obnova i uski rubni kanal. [Manifest](../evidence/BLOCK-CLOSURE01-14/manifest.json). Globalni R³ OPEN.

- 13.12.2026. · [REMOTE-COMMUTATOR14](../../../fluid-theory/source/REMOTE-COMMUTATOR14/FINDING.md) — Lipschitzov spektralni prijelaz, uvjetno iščezavanje udaljenog rada na kritičnim prozorima za Q~m^(2/3), 51/51 arhivskih evaluacija, max defekt 3.47e-18. [Kod](../../../fluid-theory/source/REMOTE-COMMUTATOR14/check.py). [Puni numerički JSON (51 redak)](../../../fluid-theory/source/REMOTE-COMMUTATOR14/combined.json), Git blob d7465f47edf093b89af9317aa9174dd637cf16b0. Lokalni PDF nasljednik LIFETIME13: 416 str., SHA256 c365dd50bbe86c387951721925b18d91f1a0348070cdd0d057596d93ed15a354; nije binarno učitan. Preostaje bliski rad J_b, R³ OPEN.

- 13.12.2026. · [CORE-SIGNED-NEAR16](CORE-SIGNED-NEAR16.md) — nepovoljni unaprijed napunjeni periodički spektar; 5 integracija, potpisani high-high rad 32,963% E0 na 64³, iznad uvjetne ograde 9%; negativna numerička kontrola konačnog reza, ne R³ dokaz. [Reprodukcija](../evidence/CORE-SIGNED-NEAR16/test.py).

- 13.12.2026. · [CORE-DYNAMIC-NEAR18](CORE-DYNAMIC-NEAR18.md) — egzaktni tangentni identitet relativne spektralne koncentracije q'=γ_b C_b+γ_a C_a−D i kovarijacijska donja ograda disipacije; N48/dt=.005 i N64/dt=.01 do T=.65, max algebraički defekt 3.89e−16; K16 prostorno nekonvergiran, native u tijeku pri zapisu. [Izvorni run](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49125362792). R³ OPEN.

- 13.12.2026. · [CORE-LOCALITY18](CORE-LOCALITY18.md) — egzaktna dinamička apsorpcija udaljenog visokog rada; PSD uvjet, uvjetni raspon [K/64,5.5K), 6 periodičkih integracija/34 stanja, 24 PSD prolaza i 5 negativnih kontrola fiksnog reza pri ν=.0001. [Reprodukcija](../evidence/CORE-LOCALITY18/check.py). R³ OPEN.

- 13.12.2026. · [CORE-DYNAMIC-NEAR19–20](CORE-DYNAMIC-NEAR20.md) — egzaktni prag fiksne amplitude, gotovo prazan rezervoar, ponderirani rad J=Bq', energetsko-vremenski budžet i K^(-1/2) integralna ograda; 10 NEAR20 Galerkin integracija, 930 uzoraka, prostorna nekonvergencija viših skala. [NEAR19 kod](../evidence/CORE-DYNAMIC-NEAR20/near19_test.py) · [NEAR20 kod](../evidence/CORE-DYNAMIC-NEAR20/near20_test.py). R³ OPEN.

- 13.12.2026. · [GAMMA-TURN21 / RAW22](CORE-GAMMA-TURN21-RAW22.md) — archive sign forecasts, exact moving threshold and direct projected NSE second/third derivative checks; 12 state-scale pairs; conditional/periodic only, R³ OPEN. [Reproduction](../evidence/CORE-GAMMA-RAW22/raw22.py).

- 13.12.2026. · [GAMMA-INTERVAL23](CORE-GAMMA-INTERVAL23.md) — egzaktna racionalna lokalna Taylorova majoranta konačnog 3D Galerkinova sustava; 4 povezana slučaja, kritični q′(0)=0, certificirani krajnji prirast na h=.001 i kontinuirani rast na h=.0001. [Reprodukcija](../evidence/CORE-GAMMA-INTERVAL23/interval23.py). Lokalni objedinjeni PDF 425 str.; R³ OPEN.

- 13.12.2026. · [GAMMA-TURN24](CORE-GAMMA-TURN24.md) — egzaktna racionalna ograda jedinstvenog lokalnog obrata q′=0, q″<0 u 124-modnom periodičkom Galerkinovu modelu; konstruirani svjedok, interval širine ~1.21e−8; [reprodukcija](../evidence/CORE-GAMMA-TURN24/turn24.py). Lokalni objedinjeni PDF 427 str.; R³ OPEN.

- 13.12.2026. · [GAMMA-PROP25](CORE-GAMMA-PROP25.md) — 20 racionalno certificiranih koraka bez resetiranja pogreške, 19 cijelih prozora pada q nakon obrata u 124-modnom modelu; puni neodrezani periodički početni q″ ima suprotan predznak. [Kod](../evidence/CORE-GAMMA-PROP25/prop25.py), [puni jet](../evidence/CORE-GAMMA-PROP25/full_jets25.py). Lokalni kumulativni PDF 430 str.; R³ OPEN.

- 13.12.2026. · [GAMMA-SUPPORT26](CORE-GAMMA-SUPPORT26.md) — egzaktna dovoljna granica spektralnog reza za početne kvadratne vremenske derivacije, šest racionalnih evaluacija, dinamička bilanca novonastalih modova; [kod](../evidence/CORE-GAMMA-SUPPORT26/support26.py). R³ OPEN.

- 13.12.2026. · [CORE-DYNAMIC-NEAR21–29](CORE-DYNAMIC-NEAR21-29.md) — dyadički budžet, potpisani prijenos, nepovratni trošak, vrijeme obnove, donorski lanac, negativna kontrola η i nova egzaktna evolucija γ. NEAR29: četiri 3D integracije, 104 snimke, usklađenost .9926 na T=.2. R³ OPEN.

- 13.12.2026. · [CORE-SHARP26](CORE-SHARP26.md) — aktivni 2D3C periodički protuprimjer: stvarni oštri donorski rad raste s m, glatki ograničen; suprotni predznaci Pρ čak uz zajednički λ. 245 egzaktnih racionalnih provjera punog početnog operatora, bez vremenske integracije. [Kod](../evidence/CORE-SHARP26/check.py). Lokalni PDF 432 str.; S_K i R³ OPEN.

- 13.12.2026. · [GAMMA-FULL27](CORE-GAMMA-FULL27.md) — eksplicitna lokalna egzistencija i puni neodrezani H¹ rezidual, racionalni certifikat kontinuiranog rasta q do t=.001 za isti TURN24/PROP25 podatak; [reprodukcija](../evidence/CORE-GAMMA-FULL27/full27.py). R³ OPEN.

- 13.12.2026. · [GAMMA-CONT28](CORE-GAMMA-CONT28.md) — tri uzastopna racionalno certificirana prozora punog periodičkog NS, obnovljena referenca, prenesena H¹ pogreška i neodrezani rezidual; strogi rast q do t=.003 za podatak TURN24; [kod](../evidence/CORE-GAMMA-CONT28/cont28.py). R³ OPEN.

- [SHARP27-DNS](SHARP27_DNS.md) — 24 puna 3D početna polja, 96 provjera, 15/24 intervala suprotnog predznaka, 13 vremenskih integracija 48³–96³; konvergencija predznaka, negativna kontrola kasne prostorne konvergencije i obnova uz opadajući E; periodički numerički rezultat, R³ OPEN; 13.12.2026.

- 13.12.2026. · [GAMMA-APOST29](CORE-GAMMA-APOST29.md) — a posteriori H¹ ograda iz pune jednadžbe razlike bez unaprijed opadajućeg analitičkog radijusa; egzaktni ponovni izračun tri CONT28 prozora, završna ograda manja 6,93 %. Bez novog DNS-a ili produljenja vremena; R³ OPEN.

- [SHARP28 — dinamički prag rasta i faze](SHARP28_DYNAMIC_THRESHOLD.md) — egzaktni drugi prag C_rast, 167 arhivskih uzoraka (5 napajanja uz pad Z), 48 faznih RHS kontrola uz fiksni spektar; periodička dijagnostika, apriorna kontrola impulsa i R³ OPEN; 13.12.2026.

- 13.12.2026. · [GAMMA-APOST30](CORE-GAMMA-APOST30.md) — simetrična deformacija, komplementarni nelinearni rad bez nepoznate norme brzine L∞, pet racionalno certificiranih prozora punog periodičkog NS do t=.005, dva nova puna neodrezana reziduala; [kod](../evidence/CORE-GAMMA-APOST30/apost30.py). R³ OPEN.

- 13.12.2026. · [CORE-DYNAMIC-NEAR35-SYNTHESIS](CORE-DYNAMIC-NEAR35-SYNTHESIS.md) — NEAR30–35, egzaktna harmonijska prostorna bilanca i donja ograda kritične disipacije, četiri lokalne 3D integracije, 20 snimki; odvojeni certifikat GAMMA-CONT28 i EXIT71. R³ OPEN.

- [GAMMA29 — dinamika usklađenosti i kapaciteta](GAMMA29_DYNAMICS.md) — egzaktni ponderirani Γ=Aχ, R³ fiksnoskalni pozitivni impuls O(√K) i repno poboljšanje o(√K), 72 fazna stanja i 37 vremenskih uzoraka na 48³–80³; kritična uniformnost OPEN; 13.12.2026.

- 13.12.2026. · [GAMMA-SPLIT31](CORE-GAMMA-SPLIT31.md) — razdvojena L² i gradijentna a posteriori ograda; svih 35 arhivskih rezidualnih normi ponovno potvrđeno, dva nova puna neodrezana prozora h=.002, strogi rast q do t=.009, racionalni checkpoint. Zaseban analitički R³ most bez numeričkog testa; [kod](../evidence/CORE-GAMMA-SPLIT31/split31.py). R³ OPEN.

- 13.12.2026. · [CORE-DYNAMIC-NEAR36–37](CORE-DYNAMIC-NEAR36-37.md) — egzaktna tenzorska disipacija i nenegativni ostatak, materijalna evolucija G/Q/S s tlakom i komutatorom, četiri kratke NEAR37 referentne integracije. R³ OPEN.

- 13.12.2026. · [GAMMA-R3-32](CORE-GAMMA-R3-32.md) — a posteriori apsorpcija nelinearne pogreške ab<2πθ²ν² na R³, puni egzaktni Gaussov rezidual, globalni dovoljni certifikat posebne obitelji A≤.23 pri ν=.08; 44 racionalne evaluacije i 15 početnih glatko-filtriranih jetova; [kod](../evidence/CORE-GAMMA-R3-32/r3_32.py). Opći R³ OPEN.

- 13.12.2026. · [GAMMA-R3-33](CORE-GAMMA-R3-33.md) — racionalna disipativna kontrola pogreške na R³, prijelaz u globalni mali podatak, 3366 prozora i 12/14 dovoljnih certifikata; toplinska referenca A=.30 i nesimetrične perturbacije, prvi Duhamelov član A=.26. [Kod](../evidence/CORE-GAMMA-R3-33/r3_33.py). Opći R³ OPEN.

- 13.12.2026. · [GAMMA-R3-34](CORE-GAMMA-R3-34.md) — egzaktna geometrijska ograda Hessijana, puni homogeni H⁻¹ rezidual i viskozna apsorpcija; 20/27 dovoljnih globalnih certifikata, 11321 racionalni prozor, osnovni Gaussov vrtlog A=.38 pri ν=.08. [Kod](../evidence/CORE-GAMMA-R3-34/r3_34.py). Opći R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE43](CORE-COMPOSITE43.md) — NEAR18–42 + SMOOTH10/NEAR11/SCHUR21/TAIL-POOL09, egzaktni potpisani impuls, apsolutni i relativni uvjet rekurzije kritičnog repa, sedam novih referentnih integracija i 36 preklapajućih punih prozora. Univerzalna R³ ograda OPEN.

- 13.12.2026. · [CORE-COMPOSITE35](CORE-COMPOSITE35.md) — R3-33/34 + BRIDGE31/32 + SIGNED30 + GAMMA29/SHARP28: geometrijski mješoviti rad, ortogonalni rezidual i dualna apsorpcija, 4013 prozora i 14/39 dovoljnih spektralnih ulaza; A=.91 pri ν=.08, zasebno 80/160 strogih donorsko-spektralnih prozora. [Kod](../evidence/CORE-COMPOSITE35/composite35.py). Opći R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE44](CORE-COMPOSITE44.md) — egzaktna vremenska koherencija i viskozna rezerva, donorska disipacija i kritična L³ norma; audit 9964 kandidatska prozora COMPOSITE43, bez novih DNS integracija. R³ OPEN.

- 13.12.2026. · [TAIL30 — dvostruka visoka interakcija](TAIL30_TWO_HIGH.md) — egzaktni nestanak linearnog kanala pri rezu K/4, R³ ograda s visokom disipacijom, uvjetna trooktavna kontrakcija, 162 periodičke početne evaluacije; [reprodukcija](../evidence/TAIL30/check.py). R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE45](CORE-COMPOSITE45.md) — apsorpcija visokih modova kroz potpisani viskozni kredit bez prethodne točkaste pozitivnosti SCHUR operatora; sedam kratkih lokalnih 3D putanja i 441 kandidatski prozor, bez punog viskoznog prozora. R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE36](CORE-COMPOSITE36.md) — dva razmaknuta Gaussova vrtloga oko okomitih osi, egzaktni križni Gaussovi momenti, puni dualni rezidual i SIGNED30 ulaz; 22 konfiguracije, 1143 racionalna prozora, 7 netrivijalnih ulaza i 2 početna prolaza. Zaseban analitički most prema COMPOSITE44/TAIL30 na certificiranom prefiksu. [Kod](../evidence/CORE-COMPOSITE36/composite36.py). Opći R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE46](CORE-COMPOSITE46.md) — modalno težinska deformacijska ograda, analitička pozitivna kontrola visokog bloka, sedam novih lokalnih 3D integracija i 768 kandidatskih prozora. R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE37](CORE-COMPOSITE37.md) — četiri egzaktna refleksijska sektora reziduala i puni križni Duhamelov član na R³; 24 konfiguracije, 1593 racionalna prozora, 14 dovoljnih ulaza; tri dodatne usporedbe roditeljske metode, opći Gaussovi momenti za pet geometrija (bez certifikata njihove pune evolucije). [Kod](../evidence/CORE-COMPOSITE37/composite37.py). Opći R³ OPEN.

- 13.12.2026. · [LIFETIME31 — krajnji kontrast i prijenos pogreške](LIFETIME31_ENDPOINT_CERT.md) — egzaktni endpoint lifetime funkcional i stabilnost pod certificiranom PDE pogreškom; racionalni periodički posmični protuprimjer konačnoskalnom pragu A_K≥.18778810, 22 arhivske serije, 4 puna 3D viskozna prozora i jedan N64 prefiks. Ne proturječi asimptotskom kriteriju fiksne putanje; R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE38](CORE-COMPOSITE38.md) — opći potpisani Gaussov Gram za 2–4 vrtloga, 18 matrica na dvije širine; dva početna dovoljna SIGNED30 kriterija za generičke geometrije, tri perturbacijska trovr­tložna vremenska ulaza u 234 racionalna prozora. [Kod](../evidence/CORE-COMPOSITE38/gram38.py). Opći R³ OPEN.

- 13.12.2026. · [CORE-COMPOSITE39](CORE-COMPOSITE39.md) — kontinuirana Bernstein–Gramova ograda šest normi izvora, 30 panela; puni generički prvi Picardov član na R³, šest konfiguracija s 120 prihvaćenih prozora do t=.1, uključujući amplitude ×1.3. Bez novog globalnog ulaza. [Kod](../evidence/CORE-COMPOSITE39/interval39.py). Opći R³ OPEN.

- 13.12.2026. [CORE-COMPOSITE52 — sinteza 47–52, potpisani tok i iscrpljivanje donora](CORE-COMPOSITE52.md): egzaktni identiteti, uvjetni vremenski budžet, šest periodičkih integracija; R³ OPEN.

- 13.12.2026. · [RAW-COMPOSITE32 — bliski/udaljeni potpisani impuls](RAW-COMPOSITE32.md) — relativna lokalizacija Q~K^(3/4), apsolutna Q~K^(2/5), hibridna rekurzija, 32 sirove dijagnostike i tri puna 3D viskozna prozora; most prema COMPOSITE52. R³ OPEN.

- 13.12.2026. · [RAW-FRACTION33 — pooled kapacitet i oštri/glatki most](RAW-FRACTION33.md) — necirkularna uvjetna indukcija za fiksni Q/K, reverse buffer za izvorni RAW08, 68 sirovih RHS dijagnostika, 11 arhivskih PWL serija i neovisni audit native T3-SIGNED-PREFIX26 (10 egzaktnih jetova, 27 kataloških kandidata, 2 holdout povrede). R³ OPEN.

- 13.12.2026. [CORE-COMPOSITE54](CORE-COMPOSITE54.md): vanjsko napajanje, komutator i uvjetna kritična kontrakcija; R³ OPEN.

- 13.12.2026. [COMPOSITE55–56 / MINIMAL P0](CORE-COMPOSITE55-56-MINIMAL-P0.md): potpisana dinamika, zakrivljenost, audit kampanja i otvorene premise.

- 13.12.2026. · [MINIMAL02–04 / COMPENSATION](CORE-MINIMAL04-COMPENSATION.md) — egzaktni filtrirani tenzor i vremenski ponderirani potpisani kubni budžet; 4/4 periodička DNS, 12 skalnih dijagnostika; Θ_K dijagnostika, R³ OPEN. [CI](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49146805904).

- 13.12.2026. · [MINIMAL05](CORE-MINIMAL05.md) — viskozni prag, kritični višak srednje deformacije i uvjetna Gronwallova ograda; novo prostorno/vremensko profinjenje i dealiased kubni budžet. R³ OPEN.

- 13.12.2026. · [MINIMAL06-RENEWAL-BUDGET](CORE-MINIMAL06-RENEWAL-BUDGET.md) — Apsolutna integralna ograda neto međuskalne obnove pri fiksnom K. R³ OPEN.
- 13.12.2026. · [MINIMAL06-HHH-NO-RETURN](CORE-MINIMAL06-HHH-NO-RETURN.md) — Uvjetni kriterij nepovratnog ulaska u disipativni režim. R³ OPEN.
- 13.12.2026. · [MINIMAL06-GEOMETRIC-NO-RETURN](CORE-MINIMAL06-GEOMETRIC-NO-RETURN.md) — Oštrija determinantalna ograda; dovoljan prag ×27. R³ OPEN.
- 13.12.2026. · [MINIMAL07-GAMMA-EVOLUTION](CORE-MINIMAL07-GAMMA-EVOLUTION.md) — Egzaktna evolucija geometrijskog koeficijenta i doprinos nulte razine. R³ OPEN.
- 13.12.2026. · [MINIMAL07-GAMMA-SIGNED-EXCESS](CORE-MINIMAL07-GAMMA-SIGNED-EXCESS.md) — Kompozitni geometrijski višak; negativna kontrola univerzalnog predznaka tlaka. R³ OPEN.
- 13.12.2026. · [MINIMAL07-SIGNED-GEOMETRY-MEMORY](CORE-MINIMAL07-SIGNED-GEOMETRY-MEMORY.md) — Potpisana memorija i prvi dugi periodički test T=7. R³ OPEN.
- 13.12.2026. · [MINIMAL08-ENERGY-CLOCK](CORE-MINIMAL08-ENERGY-CLOCK.md) — Energetski sat, geometrijski trošak γ_+^4 i uvjetna apriorna Riccatijeva ograda. R³ OPEN.

- 13.12.2026. · [RAW-ANGULAR34 — kutni kapacitet i viskozna apsorpcija visokog bliskog repa](RAW-ANGULAR34.md) — uvjetni rub 3.6K umjesto 5.5K, egzaktna negativna kontrola, 36 RHS dijagnostika, tri periodička prozora i audit 3003 MINIMAL07 arhivskih snimki; prostorna konvergencija K8 odbijena. R³ OPEN.

- 13.12.2026. · [RAW-SCHUR35 — potpisani matrični kriterij i neodrezani rep](RAW-SCHUR35.md) — egzaktna Schurova ograda vanjskog spektra, 12/14 zamrznutih racionalnih periodičkih provjera (6976 pivota po prolazu), robustna 3D perturbacija i neovisni egzaktni solenoidalni protuprimjer niske ν. Vremenski i R³ kriterij OPEN.

- 13.12.2026. · [FIELD-TRANSFER01 · Energija, gustoća, faza i smicanje](FIELD-TRANSFER01.md) — pet radova, [izvori](../evidence/FIELD-TRANSFER01/manifest.json) i [provjere iz drnas.py](../transfer/README.md). Za dvije obitelji početnih polja uspoređeni su redovi do ε⁶. Univerzalna ograda ostaje otvorena.

- 13.12.2026. · [CORE-MEMORY-CLOCK02](CORE-MEMORY-CLOCK02.md) — egzaktni četveročlani rastav napajanja, Fourierove ograde normi, dinamički Λ i energetska memorija; COMPOSITE01/02 audit, R³ OPEN.

- 13.12.2026. · [CORE-MEMORY-CLOCK03](CORE-MEMORY-CLOCK03.md) — egzaktno poništavanje J2+J3, simetrični tenzor, spektralni buffer i jednostrana dinamička ograda bez Youngova gubitka. R³ OPEN.

- 13.12.2026. · [RAW-DYNAMIC36 — rigorozni vremenski prefiksi apsorpcije](RAW-DYNAMIC36.md) — stabilnost donjeg ruba spektra, puni početni NS rezidual i eksplicitna analitička lokalna egzistencija; četiri racionalna certifikata punog T³ PDE (.000459–.004906), bez visokofrekvencijskog odrezivanja. [Reprodukcija](../evidence/RAW-DYNAMIC36/check.py). Puni viskozni prozor i R³ OPEN.

- 13.12.2026. · [CORE-MEMORY-CLOCK04](CORE-MEMORY-CLOCK04.md) — projicirana korelacija mješovitih interakcija, ljuskaste Cauchy ograde i stvarna spektralna disipacija; R³ OPEN.

- 13.12.2026. · [CORE-MEMORY-CLOCK05](CORE-MEMORY-CLOCK05.md) — sinteza modalne korelacije, predznačene vremenske memorije, punog viskoznog ostatka i energetskog sata; R³ OPEN.

- 13.12.2026. · [RAW-RESTART37 — kontinuirani racionalni restart i modalna rezerva](RAW-RESTART37.md) — 50 prihvaćenih prozora na četiri konkretne T³ putanje, puni neodrezani PDE rezidual i prijenos H¹/L² pogreške; T=.009,.015,.020,.028; frozen replay byte-identičan. [Reprodukcijski kod](../evidence/RAW-RESTART37/check.py). Puni viskozni prozor i R³ OPEN.

- 13.12.2026. · [RAW-RESTART38 — Schurov zbroj po retku i gradijentna propagacija](RAW-RESTART38.md) — 71/75 kontinuiranih racionalnih prozora na četiri T³ putanje, neodrezani operator, egzaktni rep rešetkaste embedding konstante, zamrznuti replay byte-identičan. T=.0115,.022,.030,.044. [Kod](../evidence/RAW-RESTART38/extend.py). Puni viskozni prozor i R³ OPEN.

- 13.12.2026. · [RAW-SOLENOIDAL39 — egzaktna solenoidalna embedding ograda](RAW-SOLENOIDAL39.md) — Fourierova projekcija i kubna simetrija daju faktor 2/3 u kvadratu konstante; racionalno M≤3.362636573309, H¹ prag .00475817105. Tri kandidata za replay, bez novog PDE certifikata. R³ OPEN.

- 13.12.2026. · [RAW-FEEDBACK39 — povratno slabljenje deformacije](RAW-FEEDBACK39.md) — egzaktni početni trijadni mehanizam i tri rafinirane periodičke 3D integracije; obrat uz ν=.001 u uzorkovanom intervalu (.0305,.031). R³ OPEN.

- 13.12.2026. · [RAW-FEEDBACK40 — vlastiti negativni kvadrat](RAW-FEEDBACK40.md) — egzaktni potpisani povratni identitet, uvjetna ograda trajanja pozitivnog izleta, četiri periodičke konfiguracije/16 snimki; negativna kontrola univerzalnog pada. R³ OPEN.

- 13.12.2026. · [RAW-FEEDBACK41 — donor i normalizirana povratna sprega](RAW-FEEDBACK41.md) — egzaktna bilanca filtrirane zalihe, paralelni/ortogonalni povratni kvadrat, uvjetni lifetime; 7 periodičkih integracija/29 snimki, rafinirani protuprimjer univerzalnom padu. R³ OPEN.

- 13.12.2026. · [RAW-PROJECTED42 — solenoidalni Schurov operator](RAW-PROJECTED42.md) — egzaktna kompresija na solenoidalni prostor, zajednički Cauchy po retku, 8713956 maskiranih parova i neodrezani rep; konstanta prijenosa L² pogreške 94.3372352822 → 53.146482133261. [Kod](../evidence/RAW-PROJECTED42/check.py) i [rezultati](../evidence/RAW-PROJECTED42/result.json). Bez novog vremenskog certifikata; R³ OPEN.

- 13.12.2026. · [BRIDGE-FEEDBACK-COMPOSITION01 — donorska bilanca i kritični integral](BRIDGE-FEEDBACK-COMPOSITION01.md) — egzaktna kompozicija FEEDBACK41/BRIDGE04 preko svih K, racionalna raspodjela crossing disipacije, uvjetni kritični kriterij i audit 5 stvarnih CI sažetaka. Prostorna konvergencija visokih derivacija i R³ OPEN.

- 13.12.2026. · [RAW-GEOMETRY-QUANTILE-COMPOSITION01](RAW-GEOMETRY-QUANTILE-COMPOSITION01.md) — Geometrijska kompresija i endogeni kvantil; egzaktni uvjetni ledger; numerički dio bez neovisno provjerljivog izvornog zapisa, ne koristiti kao dokaz.

- 13.12.2026. · [RAW-LEAK-CLOCK-COMPOSITION01](RAW-LEAK-CLOCK-COMPOSITION01.md) — Relativni energetski sat, normalizirani donorski kernel; raniji numerički dio nije ponovno auditiran.

- 13.12.2026. · [RAW-LEAK-CLOCK-SWEEP02](RAW-LEAK-CLOCK-SWEEP02.md) — Osam spremljenih punih periodičkih putanja, audit izvornog lokalnog JSON-a, odvojene prostorne/vremenske kontrole, preokret pri ν=.02 i negativna kontrola pri ν=.001. [Reprodukcija](../evidence/RAW-LEAK-CLOCK-SWEEP02/check.py). R³ OPEN.

- 13.12.2026. · [RAW-QUANTILE-SHAPE01 — oštra geometrijska ograda spektralne mobilnosti](RAW-QUANTILE-SHAPE01.md) — egzaktna dvostrana ograda L/(KE), 1000 racionalnih kontrola, audit svih 8 UNIFIED01 arhiva s potvrđenim SHA256 i 144 vremenska uzorka; 7 značajno negativnih RAW rezervi na niskoj ν. R³ OPEN.

- 13.12.2026. · [BRIDGE-MOVING-DONOR02 — monotona spektralna granica](BRIDGE-MOVING-DONOR02.md) — egzaktni donorski budžet iznad pomičnog kvantila, racionalna ograda 41/4 i mobilnošću uvjetovana donja ograda viskoznog troška; [verifier](../evidence/BRIDGE-MOVING-DONOR02/check.py), 500 sintetičkih radijalnih mjera. UNIFIED01 8/8, LOCAL-DONOR02 međuaudit 3/6. Obnova i R³ OPEN.


- 13.12.2026. · [CORE-AUDIT-BRIDGE11 — predznak, mali kritični režim i najnoviji CORE](CORE-AUDIT-BRIDGE11.md) — neovisna revizija BRIDGE08–10, offline ispravak roundoff brojanja uz očuvane PDE/RK4 i integrale, završni CONCENTRATION02 12/12, BRIDGE07/LOCAL-DONOR/UNIFIED audit te četiri reproducirana posebna DYNAMIC36 prefiksa. [Evidencija](../evidence/CORE-AUDIT-BRIDGE11/README.md). Nema nove DNS ni općeg R³ dokaza.

- 13.12.2026. · [BRIDGE-DONOR-JENSEN03 — konveksna viskozna rezerva](BRIDGE-DONOR-JENSEN03.md) — egzaktne Jensenove donje ograde preko B,Z i kvantilnih momenata; 1000 racionalnih kontrola i 48 završnih spektralnih usporedbi na 8 UNIFIED01 arhiva, 16 poboljšanja. Adaptivni rez još otvoren, R³ OPEN.

- 13.12.2026. · [BRIDGE-MOVING-RENEWAL03 — kumulativna obnova donora](BRIDGE-MOVING-RENEWAL03.md) — ispravljen dokaz zalihe, komutatorska ograda pune obnove i uvjet mobilnosti/KE, 1000 racionalnih radijalnih mjera i 48 periodičkih početnih RHS evaluacija; 13 pozitivnih integriranih obnova. Opći R³ OPEN.

- 13.12.2026. · [BRIDGE-DONOR-TAIL04 — uvjetni momenti visokog repa](BRIDGE-DONOR-TAIL04.md) — egzaktna redukcija crossing rezerve na dva spektralna pojasa; 1000 racionalnih kontrola, 48/48 poboljšanih arhivskih usporedbi, 8/8 pozitivnih ograda na adaptivnom rezu. [Kod](../evidence/BRIDGE-DONOR-TAIL04/audit.py). Potpisana obnova i R³ OPEN.

- 13.12.2026. · [BRIDGE-OCCUPATION04 — energetski plaćeno trajanje i ponderirana obnova](BRIDGE-OCCUPATION04.md) — uvjet malog kvantila, egzaktna ograda ∫H² kroz neprolaz dovoljnog režima i ponderirana kumulativna bilanca bez resetiranja donora; [kod](../evidence/BRIDGE-OCCUPATION04/check.py), 1000 racionalnih mjera i 26 arhivskih geometrijskih kontrola. Neponderirani kritični rad i R³ OPEN.

- 13.12.2026. · [BRIDGE-DONOR-LOWSTRAIN05 — kvantilno plaćena niska deformacija](BRIDGE-DONOR-LOWSTRAIN05.md) — uvjetna ograda neto obnove s linearnim k troškom umjesto k^(3/2), 1000 racionalnih kontrola i 48 arhivskih spektralnih provjera; neponderirani potpisani rad i R³ OPEN.

- 13.12.2026. · [BRIDGE-DONOR-LOWSTRAIN05-REFINEMENT — podijeljena kvantilna zaliha](BRIDGE-DONOR-LOWSTRAIN05-REFINEMENT.md) — zadržani pozitivni dio viskozne ograde i podjela H_low/H_z, 44.88% niža uniformna konstanta ponderirane pozitivne obnove; 4000 racionalnih konfiguracija, 28000 provjera. [Kod](../evidence/BRIDGE-DONOR-LOWSTRAIN05-REFINEMENT/check.py). Neponderirani kritični rad i R³ OPEN.

- 13.12.2026. · [BRIDGE-DONOR-RESERVE06 — zajednička viskozna rezerva i prepreka neponderiranoj obnovi](BRIDGE-DONOR-RESERVE06.md) — jača uvjetna ograda R, koeficijent 83/72, mobilnost ≤72/155, egzaktna pozitivna trijada pri proizvoljno malom H i skalirajući protuprimjer energetskom plaćanju bez težine. 4001 radijalna, 1000 racionalnih spektralnih, 48 arhivskih i 20 trijadnih provjera; R³ OPEN.

- 13.12.2026. · [BRIDGE-TRIAD-KERNEL08 — egzaktni potpisani trijadni kernel preostaloga rada](BRIDGE-TRIAD-KERNEL08.md) — zajednički rez trijade, oštra radijalna Lipschitz konstanta 7/12, 5000 racionalnih kontrola i 70 egzaktnih punih Fourierovih usporedbi na 10 početnih polja; LOCAL-DONOR02 6/6, 256³ nije prošao tail screen. [Kod](../evidence/BRIDGE-TRIAD-KERNEL08/check.py) · [rezultati](../evidence/BRIDGE-TRIAD-KERNEL08/result.json). R³ OPEN.

- 13.12.2026. · [BRIDGE-DONOR-SHAPE07 — zajednička spektralna geometrija i energetsko plaćanje](BRIDGE-DONOR-SHAPE07.md) — uvjetna ograda ∫R_+/k ≤ .565058947∫σ(−dE), 39.10% niži uniformni koeficijent; 4000 egzaktnih konfiguracija, 48 arhivskih usporedbi, LOCAL-DONOR02 6/6 završeno (visoki rep nije konvergirao). [Kod](../evidence/BRIDGE-DONOR-SHAPE07/check.py) · [CI replay](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49170379595). Neponderirani puni S_K i R³ OPEN.

- 13.12.2026. · [RAW-TRIAD-ABSORPTION09 — neponderirana trijadna apsorpcija](RAW-TRIAD-ABSORPTION09.md) — uparivanje transporta prije normi, ograda preostalog rada preko √H B_H,z, uvjetna apsorpcija svih trijada izvan niskog kvantilnog bloka i izolirani P_low; 72 početne Fourierove provjere. R³ OPEN.

- 13.12.2026. · [BRIDGE-TRIAD-TIME09 — vremenska memorija potpisanih trijada](BRIDGE-TRIAD-TIME09.md) — egzaktni kubni tangent, viskozno prigušenje s kvartičnim izvorom, 7 novih periodičkih integracija (12³–24³), 63 vremenska uzorka, 189 skalnih dijagnostika, neovisna FFT kontrola; 32³ pokušaji nedovršeni, R³ OPEN.

- 13.12.2026. · [BRIDGE-TRIAD-DYNAMICS09 — vremenska dinamika potpisanih trijada](BRIDGE-TRIAD-DYNAMICS09.md) — egzaktni pojedinačni viskozni sat, 7 novih periodičkih 3D integracija, 184 cut-time dijagnostike i 28 završnih provjera izvora/prigušenja; 32³ prolazi uzorkovani repni prag, k2 obnova raste. Lokalni reprodukcijski paket s punim završnim poljima. R³ OPEN.

- 13.12.2026. · [RAW-RESERVE09 — kvadratna viskozna rezerva i pomaknuti signed impuls](RAW-RESERVE09.md) — oba donora i filtra, egzaktni satovi 19/8 i 25/8, oštri koeficijenti 6 i 26/5, uvjetna pomaknuta kontrakcija, 6.164 točkaste + 4.000 spektralne + 3.995 tangentnih racionalnih provjera. [Kod](../evidence/RAW-RESERVE09/check.py). Puni potpisani impuls i R³ OPEN.

- 13.12.2026. · [RAW-LOWSTRAIN10 — kumulativna niska deformacija](RAW-LOWSTRAIN10.md) — sortirana trijadna ograda 25/4, frekvencijski lokalizirani viskozni višak i uvjet nastavka, 5000 racionalnih konfiguracija, 72 početne Fourierove provjere, šest novih periodičkih integracija/210 cut-time provjera; repni kriterij nije prošao. R³ OPEN.

- 13.12.2026. · [BRIDGE-TRIAD-PRIMITIVE10 — inverzno-viskozna potpisana primitiva](BRIDGE-TRIAD-PRIMITIVE10.md) — egzaktna redukcija vremenskog integrala na rubni član A i kvartični izvor; oštri kutni faktor (2−√3)/2; skalno neovisna ograda |A|≤C_A H^(3/2)/ν; 5000 racionalnih kontrola i 42 provjere sedam arhivskih završnih polja. Kvartični integral i R³ OPEN.

- 13.12.2026. · [RAW-LOW-CLOCK10 — energetski plaćen adaptivni niski sat](RAW-LOW-CLOCK10.md) — apsolutno integrabilan rad trijada ispod Q(t), kompozicija s LOWSTRAIN10 (C=0.507615105), 7 punih periodičkih integracija do 40³, 231 low i 462 RAW provjere, 168 kumulativnih replaya. Srednji sektor i R³ OPEN.

- 13.12.2026. · [BRIDGE-QUARTET-SPLIT11 — razdvajanje kvarteta i poništavanje zajedničkog transporta](BRIDGE-QUARTET-SPLIT11.md) — egzaktno nestaju tri i četiri niske noge; lokalizirana uvjetna ograda visokog kanala, 5000 racionalnih kontrola, 28 arhivskih usporedbi i neovisna enumeracija mješovitog transporta. Mješoviti kanali i R³ OPEN.

- 13.12.2026. · [RAW-MID-BAND11 — lokalizirani srednji pojas](RAW-MID-BAND11.md) — koeficijent sortirane trijade 25/4→5, jedinstveni viskozni budžet, dinamička lokalizacija pozitivnog viška, 10.000 egzaktnih geometrija, 280 band i 56 ledger replaya punog operatora. Potpisani vremenski integral i R³ OPEN.

- 13.12.2026. · [RAW-ANGULAR-MID12 — solenoidalna kutna ograda](RAW-ANGULAR-MID12.md) — κ=10/3, egzaktna Bernsteinova potvrda cijele domene, 10.000 racionalnih kontrola, 280 band i 56 ledger replaya, 33,35% uža dovoljna ograda viška. R³ OPEN.

- 13.12.2026. · [CORE-ACTIONS-CUMULATIVE-AUDIT12 — provjera dovršenih kampanja](CORE-ACTIONS-CUMULATIVE-AUDIT12.md) — zamrznuti sažeci 16 poslova, negativni RAW rezultati, 384³ recovery, odvojena klasifikacija izvršenja/repnog kriterija/PDE certifikata. R³ OPEN.

- 14.12.2026. · [RAW-MID-DYNAMICS12 — potpisani sat čistog srednjeg kanala](RAW-MID-DYNAMICS12.md) — razdvajanje niskih/mješovitih/čistih/top trijada, kompozicija s κ=10/3, egzaktna fiksnorezna primitiva i otvoreni rubni/kvartični članovi; ranija numerika označena kao neovisno neprovjerena u ovom commitu. R³ OPEN.

- 14.12.2026. · [BRIDGE-QUARTET-MIXED12 — gradijentne ograde mješovitih kvarteta](BRIDGE-QUARTET-MIXED12.md) — potpuna simetrizacija, uniformna razlika neodrezanih simbola, kontrola oba mješovita kanala preko kvantilnih momenata; 12000 geometrijskih i 9 arhivskih usporedbi s punim izlaznim spektrom. Pomični srednji kvantil i R³ OPEN.

- 14.12.2026. · [BRIDGE-MOVING-BUFFER13 — pomični kvantilni buffer i vremenska primitiva](BRIDGE-MOVING-BUFFER13.md) — C1 komplementarne maske, egzaktna korekcija gibanja rezova i mobilnosti, energetski plaćena L³ vremenska ograda normaliziranog rubnog člana, skalirajući protuprimjer uniformnoj trenutnoj ogradi iz E i h; 5000 racionalnih kontrola i 21 arhivska tangentna usporedba. Potpisani srednji integral i R³ OPEN.

- 14.12.2026. · [BRIDGE-MOVING-CLOCK14 — kritični energetski sat i ograničena primitiva](BRIDGE-MOVING-CLOCK14.md) — uniformna L⁴ vremenska ograda normaliziranog rubnog člana, spojene parcijalne korekcije mobilnosti i reza, C1 saturacija s ograničenim rubom i strogo očuvanom viskoznom rezervom pod navedenom premisom; 5000 racionalnih konfiguracija, 21 arhivska rekonstrukcija i 63 saturirane usporedbe. Vraćeni srednji rad, kvartični izvor i R³ OPEN.

- 14.12.2026. · [RAW-FIXED-HIT14 — prvi prelazak na fiksnom rezu](RAW-FIXED-HIT14.md) — nužni neto impuls ≥(1−2ε)h bez pomične mobilnosti, uvjetni H¹ nastavak i asimptotska nužnost, šest novih T³ integracija do 48³, 264 cut-time provjere, 100 uzorkovanih hitova i 5000 egzaktnih skalarnih bilanci. Srednji impuls i R³ OPEN.

- 14.12.2026. · [RAW-SIGNED-GEOMETRY15 — stroga parnost i dinamika proizvodnje vrtložnosti](RAW-SIGNED-GEOMETRY15.md) — egzaktni h' i P'=J+νK, obvezni u↔−u kontrolni par, kvartični parni izvor i potpisani viskozni kanal; 24 nove pune periodičke početne tangente, 7/12 suprotnih h', bez nove vremenske integracije. R³ OPEN.

- 14.12.2026. · [RAW-PERMUTATION-BRIDGE16 — zajednički multiplikator i potpuna polarizacija](RAW-PERMUTATION-BRIDGE16.md) — egzaktni Betchovljev most P/J/K, S3/S4 i opća polarizacija, 5000 egzaktnih trijada, 12 punih periodičkih tangenti, četiri težine; [CORE osmerostruki CI audit](../../../../.github/workflows/core-permutation-bridge16.yml) završen [8/8](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49179043138), 160000 egzaktnih trijada, 16000 generičkih polarizacija i 256 početnih punih NS tangenti; predznak J razriješen u SIGNED17. R³ OPEN.

- 14.12.2026. · [RAW-FIXED-LOG15 — logaritamski kriterij koncentracije](RAW-FIXED-LOG15.md) — uvjetni nužni rast ponderiranog kvadrata enstrofije srednjeg pojasa ≥4309.066478ν³ log(K/K0) na glatkom fiksnom početku, analitička prepreka uniformnom nestajanju impulsa za različite podatke, 10.286 egzaktnih kontrola, 96 arhivskih ledgera i četiri nova strukturirana 3D periodička testa. Jedna fiksna putanja i R³ OPEN.

- 14.12.2026. · [RAW-PRESSURE-SIGNED17 — oba predznaka kvartičnog izvora i lokalizacija na R³](RAW-PRESSURE-SIGNED17.md) — egzaktna obitelj J=−2ε(1+ε), P=K=0, dvostruki komutator transporta, analitički prijenos na glatka kompaktno podržana solenoidalna R³ polja, 41 racionalna i 91 puna periodička tangentna evaluacija (90 različitih slučajeva), 19/48 z-ovisnih perturbacija s J<0, egzaktni par istog spektra s P=K=0 i J=−4/+56. R³ regularnost OPEN.

- 14.12.2026. · [RAW-SIGNED-FIXED18 — predznačena zakrivljenost koncentracije i prvi prelazak](RAW-SIGNED-FIXED18.md) — egzaktna fiksna dinamika H,C,g,h i dvostruki vremenski integral; par jednakog spektra s oba predznaka J_W za svaki K>0 na T³; osam novih periodičkih integracija do 32³, šest rezova, prostorno i vremensko profinjenje. [Kod](../evidence/RAW-SIGNED-FIXED18/check.py). Uvjetni kriterij, R³ OPEN.

- 14.12.2026. · [RAW-SIGNED-DNS18 — vremenska validacija parova istog spektra](RAW-SIGNED-DNS18.md) — 14 punih periodičkih integracija do 48³, 98 uzorkovanih stanja, vremenska i prostorna konvergencija slabog 3D para, šest neodrezanih završnih provjera, egzaktni kubni Taylorov most faza→energija; jaki B ne prolazi repni kriterij. R³ OPEN.

- 14.12.2026. · [RAW-FIXED-OCCUPATION16 — distribucijski kriterij potpisanog rada](RAW-FIXED-OCCUPATION16.md) — stvarni F_NS i deformacijska ograda, pre-hit plafon O(K²), nužni weak-L¹ rep ≥1 i efektivni weak-L² rep ≥2154.533239ν³, 20.000 racionalnih provjera + 100 skalarnih modela, 264 arhivske bilance, 420 fiksno-Q provjera, 252 uzorkovane okupacije. CORE PERMUTATION16 log audit 8/8. R³ OPEN.

- 14.12.2026. · [RAW-HEAT-CHARACTERISTIC19 — toplinska generirajuća relacija i potpisana memorija](RAW-HEAT-CHARACTERISTIC19.md) — egzaktna karakteristika bez eksplicitne viskozne derivacije, kubni prostorni inkrementi, trokutasti integral P i kontrolirani kraći izraz J/K; 70 arhivskih usporedbi, šest ponovljenih punih NS putanja i 126 pomičnih bilanci. R³ OPEN.

- 14.12.2026. · [RAW-HEAT-TAIL20 — toplinska mješavina kritičnog repa i lokalizacija vremenske memorije](RAW-HEAT-TAIL20.md) — egzaktna veza G/C s racionalnim kritičnim filtrom, usporedba H≤Htilde≤4H/3, toplinski kompenzirani potpisani impuls, energetska ograda stare povijesti O(K⁻²δ⁻⁷/⁴), uvjetni nužni terminalni impuls pri prvom prelasku; 56×3 arhivske usporedbe, četiri nove periodičke integracije i 16 završnih bilanci. R³ OPEN.

- 14.12.2026. · [CORE-COMPOSITE-STRESS19 — težak kompozitni test faze, tlaka i projekcijskog defekta](CORE-COMPOSITE-STRESS19.md) — 10 punih periodičkih integracija do 80³, 210 cut-time i 280 trijadnih tangentnih provjera; četiri neodrezane završne rekonstrukcije do 160³, 24 egzaktna oblika projekcijskog korekcijskog ledgera (floating replay). Na 32³ J_G<0 dok J_full>0; energija gotovo konvergira, prostorni P i rep ne. R³ OPEN.

- 14.12.2026. · [RAW-COMPOSITE-PROJECTION19 — adjoint korekcija i izvor RAW08](RAW-COMPOSITE-PROJECTION19.md) — egzaktno ΔJ_W=<R,M_W> i ΔPρ'=<R,M_V>, W=I egzaktno poništavanje; 18 novih arhivskih usporedbi, 10000 egzaktnih algebarskih kontrola, bez duplikata COMPOSITE-STRESS19. CROSS-BLOWUP01 logovi 2/2 SUCCESS, scoped only. R³ OPEN.

- 14.12.2026. · [RAW-ACTION-TUBE21 — egzaktni odrezani klizni impuls i relativna ograda pogreške](RAW-ACTION-TUBE21.md) — 8000 racionalnih provjera + negativna kontrola, 627 arhivskih prozora, četiri puna afina reziduala (12/12 uniformnih relativnih testova ne prolazi), egzaktna Beltramijeva kontrola; FT31-J 24 checkpointa i 17+4 native racionalna replaya. Treći obrat [9.1,9.2] samo diskretno, F' prostorna razlika 39.7164%. R³ OPEN.

- 14.12.2026. · [CORE-COMPOSITE-REFINE20 — uparene 96³/128³ integracije, toplinski ledger i rezidual putanje](CORE-COMPOSITE-REFINE20.md) — dvije pune periodičke integracije, 42 cut-time i 56 trijadnih provjera, šest toplinskih ledgera, 18 novih + 9 kontrolnih projekcijskih usporedbi. R u H^-1 pada 0.175→0.077, ali 128³ spektralni rep ne prolazi; uvjetna ograda pogreške putanje, bez kontinuumskog certifikata. R³ OPEN.

- 14.12.2026. · [RAW-SPECTRAL-TUBE22 — spektralno odabrana ograda potpisanog impulsa](RAW-SPECTRAL-TUBE22.md) — 6000 racionalnih kontrola, 108 punih kratkih T³ PDE prefiksa, 24 dodatna akcijska prolaza na istraživačkom panelu, 30 arhivskih usporedbi i tri nove periodičke kontrole. R³ OPEN.

- 14.12.2026. · [RAW-HEAT-WINDOW23 — puni viskozni prozor](RAW-HEAT-WINDOW23.md) — egzaktna toplinska referenca s nenultim punim rezidualom, 216 parametarskih kombinacija, oba donora 76 H¹ i 37 akcijskih prolaza (30 stari, 7 dodatnih); tri nove periodičke kontrole, najdulji prihvaćeni prozor 3.125. R³ OPEN.

- 14.12.2026. · [RAW-PICARD-WINDOW24 — rezonantni prvi Duhamelov član i puni viskozni prozor](RAW-PICARD-WINDOW24.md) — 216 uparenih parametara, 105 H¹ i 84 akcijska prolaza po donoru (47 novih, 36 pozitivnih početnih Z), 3 nova periodička DNS i 3 arhivska replaya; R³ OPEN.

- 14.12.2026. · [RAW-NONRESONANT-WINDOW25 — nerezonantni Duhamelov prozor i preklapanje potpora](RAW-NONRESONANT-WINDOW25.md) — 48 parametara, 18→27 H¹ i 11→25 akcijskih prolaza po donoru, 6 novih periodičkih kontrola, puni rezidual 34–76 modova; R³ OPEN.

- 14.12.2026. · [RAW-TERMINAL-MEMORY26 — predznačena lokalizacija terminalne memorije](RAW-TERMINAL-MEMORY26.md) — egzaktna redukcija starog potpisanog impulsa na toplinske rubove, dvije energetsko-disipacijske ograde, fiksni α<4/3 i odabrani prozor o(K^−4/3) duž jedne hipotetske first-hit putanje; 10 periodičkih integracija do 48³, 3840 uzorkovanih provjera. [Kod](../evidence/RAW-TERMINAL-MEMORY26/check.py) · [sažetak](../evidence/RAW-TERMINAL-MEMORY26/summary.json). R³ OPEN.

- 14.12.2026. · [RAW-SIGNED-SEGMENT26 — potpisani Picardov izvor i segmentirana rezidualna ograda](RAW-SIGNED-SEGMENT26.md) — 48 istih parametara, 3072 racionalna segment/filtar para, A_v=0 za referencu, 27→28 H¹ i 25→27 akcijskih prolaza po donoru; 3072 plivajuće kontrole, 6 arhivskih završnih polja i jedno ciljano N56 profinjenje. Pet starih uzorkovanih putanja ne zadovoljava nove kontinuumske ograde; ne poistovjetiti Galerkin s PDE. R³ OPEN.

- 14.12.2026. · [RAW-TERMINAL-FORCE27 — predznačeni radijalni odziv i terminalna ograda nelinearne sile](RAW-TERMINAL-FORCE27.md) — egzaktni toplinski vektorski integral, optimalna skalarna jezgra, kvadratni frekvencijski budžet bez singularne vremenske jezgre i nužni prag 4νh_* pri hipotetskom first-hit završetku; 8 različitih periodičkih konfiguracija (16 izvršenih prolaza), 2352 operator provjere, 144 prozora. [Sažetak](../evidence/RAW-TERMINAL-FORCE27/summary.json). R³ OPEN.

- 14.12.2026. · [RAW-TERMINAL-TRIAD28 — lokalizacija terminalnog odziva na tri visoke frekvencije](RAW-TERMINAL-TRIAD28.md) — egzaktno odvajanje niskog ulaza i niskog izlaza, rastući rezovi L~K^(4/9), R~K^(7/12), nužni triple-high budžet ≥4νh_*; osam periodičkih integracija (sedam ponavljanja i jedno novo vremensko profinjenje), 22.032 operator i 864 prozorske provjere. [Kod](../evidence/RAW-TERMINAL-TRIAD28/check28.py) · [sažetak](../evidence/RAW-TERMINAL-TRIAD28/summary.json). R³ OPEN.

- 14.12.2026. · [RAW-TERMINAL-HELICITY29 — helična geometrija, koherentna ljuska i Gramov budžet](RAW-TERMINAL-HELICITY29.md) — egzaktni projekcijski helični kernel i uvjetna ograda s δ/R i ponderiranim deficitom koherencije; 80.000/160.000 geometrijskih provjera, 10 periodičkih integracija, 2940 točkastih i 180 prozorskih grupa. Križni članovi pojačavaju 126/144 netrivijalnih budžeta. [Kod](../evidence/RAW-TERMINAL-HELICITY29/check29.py) · [sažetak](../evidence/RAW-TERMINAL-HELICITY29/summary.json). R³ OPEN.

- 14.12.2026. · [RAW-CURL-DEFECT30 — optimalni curl deficit, dinamika helicnosti i nisko-visoka razmjena](RAW-CURL-DEFECT30.md) — egzaktna dinamika λ*, Q*, Q_H i I_LH; ograda terminalne sile preko ∫D_H Q_H, 13 periodičkih integracija, 3918 točkastih i 234 prozorske provjere. Oba predznaka I_LH; nema automatske koherencije. [Kod](../evidence/RAW-CURL-DEFECT30/check30.py) · [sažetak](../evidence/RAW-CURL-DEFECT30/summary.json). R³ OPEN.

- 14.12.2026. · [RAW-MOMENT-GRAM31 — Gramov ostatak i energetski plaćena bilanca DQ](RAW-MOMENT-GRAM31.md) — egzaktni produkti X=DQ i Y=mQ, signed curl Gram i nul-produkcija na dvije frekvencije, uvjetni kriteriji potpisanog izvora i geometrijske apsorpcije. 4000 racionalnih kontrola, 12 periodičkih integracija, 572 dinamičke evaluacije i 141 dodatna uzorkovana provjera. Negativne kontrole: početna koherencija nije trajna, χ_N nije univerzalno <1. [Kod](../evidence/RAW-MOMENT-GRAM31/check31.py) · [audit](../evidence/RAW-MOMENT-GRAM31/audit31.py) · [svih 12 sažetaka](../evidence/RAW-MOMENT-GRAM31/summary.json). R³ OPEN.

- 2026-12-14 — [RAW-ERROR-HEAT32](RAW-ERROR-HEAT32.md): full NS error Duhamel; conditional R^-3/2 tail and K^-2 absolute action; 196 rational bounds, 49 archived checks, original action 54/56 unchanged; R³ OPEN.

- 14.12.2026. · [RAW-GRAM-EXCHANGE32 — predznačena Gramova razmjena i prosječenje oštrog reza](RAW-GRAM-EXCHANGE32.md) — egzaktni G_L izvor, razdvajanje unutarnjeg i rubnog rada niskih modova, ograda 97/4 i iščezavanje kumulativnog niskog rada na odabranim rastućim rezovima. Uvjetni preostali kriterij za sve rastuće ulazne frekvencije. Osam periodičkih konfiguracija, 2000 racionalnih kontrola, 22.848 cut evaluacija, 1224 prosjeka i 92 neovisne bulk/edge provjere. [Kod](../evidence/RAW-GRAM-EXCHANGE32/check32.py) · [sažeci svih slučajeva](../evidence/RAW-GRAM-EXCHANGE32/summary.json). R³ OPEN.

- 2026-12-14 — HOLDOUT33 frozen protocol: 2/12 H¹ and signed action passes per donor; 10 bootstrap failures. [CI](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49225169828), see STATUS.md; no proof admission.

- 2026-12-14 — [RAW-HOLDOUT34](RAW-HOLDOUT34.md): verified HOLDOUT33 archive structure, 1050 cell traces, floating full-output residual localization and targeted H02/H03 support enrichment; exact rational follow-up pending. Original 2/12 preserved; R³ OPEN.

- 14.12.2026. · [RAW-GRAM-TRIAD33 — kontinuirana prosječna Gramova težina i ciklička helička poništenja](RAW-GRAM-TRIAD33.md) — egzaktni parni θ(min) filtar, Vandermondeov faktor, ograda 9pW_r kroz prijelazni pojas i uniformni nužni prosječni first-hit izvor bez naknadnog izbora reza. Osam periodičkih konfiguracija, 160.000 geometrijskih i 1.703.232 dijagnostičkih heličkih evaluacija; 816 dinamičkih panela. Rubni trijadni izvori ostaju, R³ OPEN. [Kod](../evidence/RAW-GRAM-TRIAD33/check33.py) · [sažeci svih slučajeva](../evidence/RAW-GRAM-TRIAD33/summary.json).

- 2026-12-14 — [RAW-HOLDOUT34 exact outcome](RAW-HOLDOUT34.md#exact-outcome--14122026): [CI 49227189899](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49227189899) 2/2 SUCCESS, H02/H03 each 128/128 cells and both donors, six routes, 768 trace records and both original artifact ZIP/JSON hashes verified. Original HOLDOUT33 2/12, targeted cumulative regression 4/12; eight unresolved. R³ OPEN.

- 14.12.2026. · [RAW-GRAM-UV34 — viskozna apsorpcija sve-visokih trijada i ograda najmanje noge](RAW-GRAM-UV34.md) — prije first-hit, egzaktna apsorpcija svih triju radija >K uz postojeću νR̄/2; preostali izvor ≤18 A J≤144 A m_{B/2}D_{B/2}; uvjetna integralna ograda. Devet periodičkih konfiguracija do 48³, 449 RK evaluacija, 898 panela; 32³ široki pojas ne prolazi repni screen, 2/18 konzervativnih uzorkovanih apsorpcijskih panela. [Kod](../evidence/RAW-GRAM-UV34/check34.py) · [sažetak](../evidence/RAW-GRAM-UV34/summary.json). R³ OPEN.

- 2026-12-14 — [RAW-HOLDOUT35](RAW-HOLDOUT35.md): targeted H05/H07 at nu=.01; floating full-output residual proposal, H05 65/128, H07 128/128, two rational follow-up jobs pending. Original independent 2/12 and cumulative exact 4/12 unchanged. R³ OPEN.

- 14.12.2026. · [RAW-GRAM-SIGNED-CLOCK35 — predznačeni petofaktorski viskozni sat](RAW-GRAM-SIGNED-CLOCK35.md) — egzaktna toplinska primitiva kvintičnog Gramova izvora i sekstična korekcija; nestanak početne primitive i toplinskog ostatka O(K^(-3/2)) pod first-hit premisama; terminalni rub i sekstična korekcija ostaju otvoreni. 4000 egzaktnih skalarnih provjera i pet periodičkih konfiguracija, 61 RK stadij; širokopojasni 24³ ne prolazi repni screen. [Kod](../evidence/RAW-GRAM-SIGNED-CLOCK35/check35.py) · [sažetak](../evidence/RAW-GRAM-SIGNED-CLOCK35/summary.json) · [CI replay](../../../../.github/workflows/core-gram-signed-clock35.yml). R³ OPEN.

- 14.12.2026 · [RAW-HOLDOUT35-AUDIT36](RAW-HOLDOUT35-AUDIT36.md) — H07 exact CI pass with 242 structural checks; H05-128/192 archived scalar replay; 1278 H¹ + 813 L² checks across ADAPT36 incl. H12. Exact integral H12 still fails 15th cell. Unique targeted 6/12, independent 2/12. [Summary](../evidence/RAW-HOLDOUT35-AUDIT36/summary.json). R³ OPEN.

- 14.12.2026. · [RAW-GRAM-MOVING-CLOCK36 — završni toplinski sat i spektralna ograda sekstične korekcije](RAW-GRAM-MOVING-CLOCK36.md) — egzaktna eliminacija terminalne primitive uz l=T−t, alternativni ograničeni horizont, uvjetni nužni integral samo C_l; pojasna ograda ηQ+dvije repne ograde. Šest periodičkih konfiguracija do 48³, 3000 racionalnih kontrola, 70 operator stadija, 140 provjera ograde; svi prolaze uzorkovani repni kriterij. [Kod](../evidence/RAW-GRAM-MOVING-CLOCK36/check36.py) · [sažetak](../evidence/RAW-GRAM-MOVING-CLOCK36/summary.json) · [CI replay](../../../../.github/workflows/core-gram-moving-clock36.yml). R³ OPEN.

- [RAW-UNIFIED-RELATIONS38](RAW-UNIFIED-RELATIONS38.md) — 14.12.2026: egzaktna kompozicija potpisanog toplinskog sata, fizičke i Gramove bilance; sedam neovisno izvršenih lokalnih periodičkih konfiguracija, tri seeda. Negativna kontrola: Z pada, ρ raste pri ν=.002. H12 i R³ otvoreni; native CORE NOT_RUN za novi panel. [Kod i podaci](../evidence/RAW-UNIFIED-RELATIONS38/results.json).

- 14.12.2026. · [RAW-GRAM-NONLINEAR-TAIL37 — predznačeni transportni komutatori i lokalizacija nelinearnog repa](RAW-GRAM-NONLINEAR-TAIL37.md) — egzaktna invarijantnost na zajedničku translaciju, četiri varijabilna transportna kanala i toplinski komutator, odvajanje stvarnog visokog izlaza s c−d i c/2. Tri lokalne periodičke konfiguracije, 35 stadija, 87 toplinskih čvorova, 44 repne provjere; široki pojas lokalno nije dovršen. Minimizacija translacijskog smjera daje tek .422% užu uzorkovanu ogradu u multiscale32; R³ OPEN. [Kod](../evidence/RAW-GRAM-NONLINEAR-TAIL37/check37.py) · [lokalni sažeci](../evidence/RAW-GRAM-NONLINEAR-TAIL37/summary.json) · [CORE CI](../../../../.github/workflows/core-gram-nonlinear-tail37.yml).

- [CORE 35–38 · STRAIN-POWER, STRAIN-ADAPT, RELATIONS i LOCAL](CORE-STRAIN-LOCAL35-38.md) — 14.12.2026. Ograde za proizvodnju i lokalni pad enstrofije na H05 i dijelu H12 te jedinstveni maksimum u kontrolnom primjeru Turn. [Kod i podaci](../evidence/RAW-LOCAL38/README.md).

- 14.12.2026 · [RAW-FIELD-PERTURB43](RAW-FIELD-PERTURB43.md) — egzaktna dinamika neto snage koncentracije, centralna hijerarhija, fazna i normalizirana toplinska perturbacija; lokalni threshold panel 10 konfiguracija/186 stanja i fazni panel 6 konfiguracija/12 stanja, dva od tri početna seeda mijenjaju predznak F uz očuvane modalne energije. [Kod i sažetak](../evidence/RAW-FIELD-PERTURB43/README.md). H12 TRANSFER41/SELF42 uvjetni prefiks 25/16 na zasebnoj grani; R³ OPEN.

- 14.12.2026. · [CORE-VORTEX-EXPOSURE44](CORE-VORTEX-EXPOSURE44.md) — egzaktna lokalna bilanca koncentracije i potpisani ponderirani izvor, povezan s PERTURB43 i orchestratorom #93; predeklarirano profinjenje 96³, 96³ fine dt, 128³. CI rezultati nisu još prihvaćeni; R³ OPEN.

- [CORE-GLOBAL-SYNTHESIS48](CORE-GLOBAL-SYNTHESIS48.md) — 14.12.2026., R³ projected strain, conditional H¹ adapter, FOCUS47 scalar audit. Global R³ OPEN.

- [CORE H12 UNIFIED48 / PHASE FIX](CORE-H12-UNIFIED48.md) — reported conditional H¹ prefix 1053/16 of 128, H12 and R³ open; independent full residual audit pending.

- 14.12.2026. · [GLOBAL SYNTHESIS49](CORE-GLOBAL-SYNTHESIS49.md) — R³ produktni prag i trogaussovska posebna obitelj, 20.000 racionalnih provjera; UNIFIED48 strukturalni audit 3757 tragova, EXPOSURE44 ponovna obrada 291 uzorka; [kod](../evidence/GLOBAL-SYNTHESIS49/check49.py), [sažetak](../evidence/GLOBAL-SYNTHESIS49/summary.json). R³ OPEN.


- 14.12.2026. · [RAW-MODAL-RADIAL-HELICAL50](RAW-MODAL-RADIAL-HELICAL50.md) — egzaktni modalni i radijalni rastav, potpisani kritični rad, helični cross-harmonic minimum i uvjet manjinske enstrofije. 4000 ponovljenih racionalnih kontrola, lokalni periodički paneli, šest identičnih izvornih skripti, [sažetak](../evidence/RAW-MODAL-RADIAL-HELICAL50/summary.json). R³ OPEN; native CORE NOT_RUN.

- 14.12.2026. · [HELICAL-H12-51](../evidence/RAW-HELICAL-H12-51/README.md) — exact sector-resolved bound K_pair ≤ K_h, 14641 scalar integer checks; preregistered H12 and wide-band sampled panel. CI pending, R³ OPEN.

- 14.12.2026. · [FOURIER-CLOCK53](FOURIER-CLOCK53.md) — Fourier splitting i simetrizirana nelinearnost obnavljaju produktni sat R³: t≥23 umjesto 32 za posebni podatak. [Reprodukcija](../evidence/FOURIER-CLOCK53/check53.py). HELICAL52 prostorni H12 prolaz, vremenska 96 i široki pojas otvoreni. R³ OPEN.

- 14.12.2026. · [FOURIER-MOMENT54](FOURIER-MOMENT54.md) — egzaktna momentna ograda, sigurni R³ rok 18 za posebni ulaz; neovisni HELICAL52 arhivski audit. [Kod](../evidence/FOURIER-MOMENT54/check54.py). Global R³ OPEN.

- 14.12.2026. · [SCALE-PRODUCT55](SCALE-PRODUCT55.md) — kumulativni potpisani kriterij, zajednički početni H¹ budžet, HELICAL54 vremenski prolaz H12. [Kod](../evidence/SCALE-PRODUCT55/check55.py) · [sažetak](../evidence/SCALE-PRODUCT55/summary.json). Univerzalna premisa i puni H12 OPEN.

- 14.12.2026. · [QUARTER-POOL56 / H12-REPLAY56](QUARTER-POOL56.md) — jedna podsekvenca, direktni pooled prag, 48000 racionalnih intervala; H12 uvjetni prefiks 66/128, 3159 rechecks. R³ OPEN.

- 14.12.2026. · [H12 CLOSURE57](H12-CLOSURE57.md) — CI log-derived 68.25/128 conditional; COMPOSE59 archive replay registered; R³ OPEN.

- 14.12.2026. · [H12 COMPOSE59](H12-COMPOSE59.md) — 3276 scalar checks, 68.47265625/128, SHIFT58 no paired gain. MODAL60 preregistered. R³ OPEN.

- 14.12.2026. · [COUPLED60](H12-COUPLED60.md) — weighted L²–H¹ implication, 12000 rational controls, paired replay pending; no duplication of MODAL60.

- 14.12.2026. · [SIGNED-RAMP61](SIGNED-RAMP61.md) — smooth signed donor and conditional high-only action; 6 short periodic audits. R³ OPEN.

- 14.12.2026. · [SIGNED-WINDOW65 result](SIGNED-WINDOW65-result.md) — 72 archived diagnostics, 594 arithmetic rechecks; missing high-band sign resolution, zero full positive sampled windows; R³ OPEN.
- 14.12.2026. · [COMMON-MASK66](COMMON-MASK66.md) — exact same-field missing-mode decomposition, preregistered replay; no new DNS.

- 14.12.2026. · [COMMON-MASK66 result](COMMON-MASK66-result.md) — 24 rows, 294 exported checks; all eight K32 Jb sign discrepancies vanish under same-field common mask; no convergence or R³ proof.
- 14.12.2026. · [RAW-SHELL-NS01 i NS02](RAW-SHELL-NS01.md) — izravna bilanca omjera i jednostrana procjena rada, uvjetni nastavak, prostorna osjetljivost i test prijelaza na susjedne skale.
- 14.12.2026. · [RAW-SHELL-NS03](RAW-SHELL-NS03.md) — vremena vrhova i smjer prijenosa, periodički protuprimjer, uvjetna procjena istodobnog rada te pet 3D simulacija.
- 14.12.2026. · [VORTEX-DECAY01](VORTEX-DECAY01.md) — gašenje i obnova rastezanja, vrijeme prepolovljenja, vrh i lokalna difuzija.

- 14.12.2026. · [RAW-SHELL-NS04](RAW-SHELL-NS04.md) — egzaktna udaljena ograda; CI 4/4, [audit](../evidence/RAW-SHELL-NS04/log_review04.json).
- 14.12.2026. · [RAW-SHELL-NS05](RAW-SHELL-NS05.md) — dvostrana spektralna lokalizacija istog potpisanog rada; 32264 egzaktne kontrole i 12 lokalnih dijagnostika; [kod](../evidence/RAW-SHELL-NS05/local_band05.py); preostali kriterij otvoren.
- 14.12.2026. · [VORTEX-DECAY02](VORTEX-DECAY02.md) — materijalni vrh, tlak i viskoznost, 3D protuprimjer i uvjet na volumenu putanja.

- 14.12.2026. · [RAW-SHELL-NS06](RAW-SHELL-NS06.md) — NS05 CI rezultat; zajednička maska, zamrznuti i adaptivni množitelj; 8 lokalnih provjera; 32 arhivska rastava registrirana.
- 14.12.2026. · [VORTEX-DECAY03](VORTEX-DECAY03.md) — volumen, vrijeme izloženosti, viskozni gubici i uvjetni nastavak.

- 14.12.2026. · [RAW-SHELL-NS07](RAW-SHELL-NS07.md) — egzaktni potpuni kvadrat stvarnog nelinearnog rada i viskozne rezerve, 30.000 racionalnih kontrola i 90 lokalnih 3D dijagnostika; uniformna ograda otvorena; arhivski CI registriran.

- 14.12.2026. · [RAW-SHELL-NS08](RAW-SHELL-NS08.md) — egzaktni prostorno-vremenski rastav troška prolaza, 80.000 racionalnih kontrola, arhivski CI registriran.
- 14.12.2026. · [VORTEX-DECAY04](VORTEX-DECAY04.md) — materijalne putanje, rast vrha uz smanjenje volumena i uvjet nastavka iz vremena i geometrije.

- 14.12.2026. · [RAW-SHELL-NS09](RAW-SHELL-NS09.md) — egzaktna konačnomrežna prostorna projekcija izvora; ciljana rekonstrukcija overlap prolaza registrirana.

- 14.12.2026. · [RAW-SHELL-NS10](RAW-SHELL-NS10.md) — potpisani radijalni kvadrat i varijanca između/ unutar kanala; 12000 racionalnih provjera; replay devet NS09 polja registriran.
- 14.12.2026. · [VORTEX-DECAY05](VORTEX-DECAY05.md) — pokretni prag, potpisano rastezanje, površina ruba i nužni vremenski prosjek za mogući slom.

- 14.12.2026. · [SHELL-CONSERVATION01](SHELL-CONSERVATION01.md) — egzaktan periodički protuprimjer univerzalnoj trenutnoj radijalnoj varijanci; CI potvrđen.
- 14.12.2026. · [SHELL-BIRTH01](SHELL-BIRTH01.md) — egzaktan desni limes aktivacije praznih ljusaka, 3000 racionalnih kontrola i 8 kratkih punih 3D integracija; dulji test registriran. R³ OPEN.
- 14.12.2026. · [VORTEX-DECAY06](VORTEX-DECAY06.md) — kontrolirane promjene viskoznosti i predznaka, egzaktan par polja na R³ i uvjet pri rekordima enstrofije.
- 14.12.2026. · [VORTEX-DECAY07](VORTEX-DECAY07.md) — vremenska ograda gubitka, bilanca po smjerovima i skalama, [konačni niz rekorda na R³](VORTEX-DECAY07-PROOF.md).
- 14.12.2026. · [VORTEX-DECAY08](VORTEX-DECAY08.md) — difuzija oznake fluida, uvjetna lema o udvostručenjima, [primjer i provjere](VORTEX-DECAY08-CHECKS.md).
- 14.12.2026. · [VORTEX-DECAY09](VORTEX-DECAY09.md) — zadnji prijelazi, ponderirana trajanja i koncentracija energije, [kontrole i 3D pokusi](VORTEX-DECAY09-CHECKS.md).
- 14.12.2026. · [VORTEX-DECAY10](VORTEX-DECAY10.md) — minimalni gubitak energije pri koncentraciji, vremensko razdvajanje rubnog toka i rada tlaka, [graf i provjere](VORTEX-DECAY10-CHECKS.md).

- 14.12.2026. · [TAIL-GAP01](TAIL-GAP01.md) — jaka završna L² konvergencija, spektralni defekt i nužni potpisani prag; 20.000 racionalnih + 45 arhivskih provjera, R³ OPEN.

- 15.12.2026. · [TAIL-RATE02](TAIL-RATE02.md) — globalni završni defekt i nužna brzina disipacije; 9000 egzaktnih i 11520 arhivskih usporedbi; R³ OPEN.

- 15.12.2026. · [STRESS-COV01](STRESS-COV01.md) — kutna kovarijanca Lerayeve sile, oštrija TAIL-RATE02 konstanta i minimalna globalna jezgra; 9000 racionalnih kontrola, 18 sintetičkih RHS dijagnostika, replay registriran.

- 15.12.2026. · [STRESS-MEMORY02](STRESS-MEMORY02.md) — egzaktni vodeći niskofrekvencijski koeficijent vremenski integriranog stresa; uvjetna EXIT ograda i analitičke Gaussian kontrole.

- 15.12.2026. · [STRESS-ANGULAR03](STRESS-ANGULAR03.md) — kutna Minkowskijeva ograda i uvjetni niskofrekvencijski χ⁻¹ adapter pogreške, 9000 racionalnih i 72 numeričke dijagnostike.

- 15.12.2026. · [EXIT-WINDOW01](EXIT-WINDOW01.md) — oštra interpolacija cijelog spektra, relativna energija i uvjetni EXIT na vremenskom prozoru; 9000 racionalnih i 15 radijalnih provjera.

- 15.12.2026. · [EXIT-WINDOW02](EXIT-WINDOW02.md) — kvadrat relativne energije, tenzorski rezidual i optimalni Youngov parametar; 12000 racionalnih, 36 periodičkih RHS i 16 skalarnih provjera; uvjetni EXIT.

- 15.12.2026. · [EXIT-PRODUCT03](EXIT-PRODUCT03.md) — robustna H¹ okolina specifičnog trogaussovskog podatka i uvjetni produktni restart; egzaktni momenti i racionalne provjere; R³ OPEN.

- 15.12.2026. · [RADIAL-GATE04](RADIAL-GATE04.md) — egzaktni kontinuirani radijalni kapacitet i uvjetni prag istezanja uz sve radijuse; 12000 racionalnih kontrola, 42 radijalno-kutne dijagnostike; arhivski CI registriran, R³ OPEN.

- 15.12.2026. · [RADIAL-GATE04 erratum](RADIAL-GATE04.md#ispravak-15122026--622r-a-lokalni-upareni-replay) — ispravljen digest bez slabljenja provjere, 9 pohranjenih T³ polja / 36 dijagnostika, prostor P_rho razlika 7.01144%, nova CI provjera registrirana za push; R³ OPEN.

- 15.12.2026. · [RADIAL-BUDGET05](RADIAL-BUDGET05.md) — egzaktna ponderirana radijalna ograda, uvjetna potpisana primitiva; 6000 racionalnih kontrola i 45 T3 uzoraka, univerzalni kriterij OTVOREN.

- 15.12.2026. · [STRAIN-POLAR06](STRAIN-POLAR06.md) — PSD polarizacijska kapica, ista potpisana enstrofijska primitiva; 6000 lokalnih racionalnih kontrola i 16 T3 dijagnostika; R³ OPEN.

- 15.12.2026. · [HARMONIC-COST07](HARMONIC-COST07.md) — stvarna disipacija po udvostručenju, potpisani tlak i geometrija na istim putanjama. CI 49492373463 uspješan. Kasni tlačni doprinos i univerzalna ograda ostaju otvoreni.
- 15.12.2026. · [STRAIN-TIME07](STRAIN-TIME07.md) — egzaktna vremenska bilanca polarizacije, posmični protuprimjer univerzalnoj dekoherenciji, 6 prethodnih lokalnih evolucija. R³ OPEN.
- 15.12.2026. · [RECHARGE-ANGLE08](RECHARGE-ANGLE08.md) — kutna donja ograda, pojačani toplinski trošak, jedinstveni kritični dyadički ledger; 7 lokalnih T³ integracija i 6 uparenih izvještaja prijelaza. [Sažetak](../evidence/RECHARGE-ANGLE08/local_summary.json). R³ OPEN.

- 15.12.2026. · [RECHARGE-CLOSURE10 / 6.31R](HARMONIC-COST07.md#15122026--631r--harmonijska-tlačna-obnova-i-kontrola-punog-impulsa) — harmonijski ponderirani potpisani tlak, egzaktna dvobilančna negativna kontrola i puni momentum rezidual; 27 B′ i 51 kubično zamrznuto stanje. R³ OPEN.

- 29. 12. 2026. · [FIELD-SYS40](FIELD-SYS40.md) · DRNAS 4.0.1. Egzaktni fazni par s razlikom −18, bilanca pohrane s rubom, parcijalni operator prvog dosega i neuspjela konvergencija 3D povratka. R³ OPEN.

- 29. 12. 2026. · [FIELD-PRED160](FIELD-PRED160.md) · 4.1.2. Fazni protuprimjer četvrtog reda, kontrola pogreške prognoze na interpolantu MIX160, prijenos energije i kutna donja ograda udvostručenja. R³ OPEN.
