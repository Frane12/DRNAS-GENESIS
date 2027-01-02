# DRNAS-GENESIS

**CORE 0.46.0 · DRNAS NS 2.4** · [Potpisana regeneracija i povrat zone B](research/navier_stokes/teorija_polja/ns_research/REGENERATION.md) · [Kumulativna ograda Fy](research/navier_stokes/teorija_polja/ns_research/REGENERATION_PROOF.md) · [Arhiva i grafovi](research/navier_stokes/teorija_polja/ns_research/replays/0.46.0/). Provjera iz korijena repozitorija pokreće se s `python3 drnas.py --ns-research regeneration-audit --seconds 360 --out provjera`. Prostorna konvergencija REFINE. Globalna regularnost OPEN.

**CORE 0.45.0 · DRNAS NS 2.3** · [Kritična troosna koncentracija](research/navier_stokes/teorija_polja/ns_research/CONCENTRATION.md) · [Izvodi na ℝ³](research/navier_stokes/teorija_polja/ns_research/CONCENTRATION_PROOF.md). Provjera arhive pokreće se s `python3 drnas.py --ns-research concentration-audit --seconds 360 --out pokusi`. [Kontrolni zapisi](research/navier_stokes/teorija_polja/ns_research/replays/0.45.0/) obuhvaćaju mjerenja na torusu. Globalna regularnost OPEN.

**CORE 0.44.0 · DRNAS NS 2.2** · [JOJO i Miller na istim materijalnim čvorovima](research/navier_stokes/teorija_polja/ns_research/JOJO_MILLER.md). Pokrenite `python3 drnas.py --ns-research jojo-miller --seconds 3600 --out pokusi`. [Rezultati i audit](research/navier_stokes/teorija_polja/ns_research/replays/0.44.0/) obuhvaćaju 293 čvora. Vrijeme spektralnog rekorda ostaje REFINE.

**CORE 0.43.0 · DRNAS NS 2.1** · [Preuzimanje rasta u istom fluidu](research/navier_stokes/teorija_polja/ns_research/HANDOVER.md). Profil `python3 drnas.py --ns-research handover --seconds 3600 --out pokusi` prati materijalne zone, tlačni povrat i sve smjerove na istoj evoluciji. [Sirovi podaci i provjere](research/navier_stokes/teorija_polja/ns_research/replays/0.43.0/README.md).

**CORE 0.42.0 · DRNAS NS 2.0** · [Simultaneous Physics Engine](research/navier_stokes/teorija_polja/ns_research/SIMULTANEOUS.md). Naredba `python3 drnas.py --ns-research simultaneous --seconds 1800 --out pokusi` povezuje hipotezu, traženje protivnika, puni troosni saldo, JOJO događaje, prognozu i registar. Za sljedeći otvoreni mehanizam dodajte `--ns-next`. [Analitički izvod na ℝ³](research/navier_stokes/teorija_polja/ns_research/SIMULTANEOUS_THEOREM.md) navodi uvjete i granice zaključka.

**CORE 0.41.27 · DRNAS NS 1.3** · [Physics-First Discovery 2](research/navier_stokes/teorija_polja/ns_research/PHYSICS_FIRST_DISCOVERY_2.md). Naredba `python3 drnas.py --ns-research discovery --seconds 1800 --out pokusi` provjerava korekciju egzaktne prognoze na cijelim novim obiteljima i odvojeno prati istu materiju kroz prva udvostručenja. Rezultati konačnih periodičkih pokusa ostaju istraživački.

**Frane Drnas · DRNAS Scientific Library · stanje istraživanja: 31. prosinca 2026.**

> **GLOBAL REGULARITY — OPEN**
>
> DRNAS istražuje punu dinamiku neforsiranih, inkompresibilnih trodimenzijskih Navier–Stokesovih jednadžbi na ℝ³. Projekt povezuje analitičke izvode, formalne i računalne provjere te numeričke eksperimente. **Nije objavljen dokaz globalne regularnosti svih početnih uvjeta.**

**31. 12. 2026. · Prioritet A, fizikalni refilter.** [Najnoviji objedinjeni audit](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MAIN_PHYSICAL_REFILTER_A_SPECTRAL_TERMINAL_CLOCK.md): na hipotetskoj A-putanji dokazani su prirodni frekvencijski pojas enstrofije, kontrola pune idealne bilance pri rezu (uključujući nule vrtložnosti), mali rubovi promjene reza te logaritamski most između stvarnog terminalnog C i Z sata. Donji jaz iznad log 2 ne daje nezavisnu gornju ogradu. **A OPEN; B OPEN (odgođena). ¾D₃ netaknuto.**

**DOT · Prioritet 1.** [Regeneracija visokih trojki i potpisani blokovi](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/THETA_SIGNED_REGENERATION.md). Provjerena je donja ograda za Θ s jačom konstantom 5/2. Iz pune jednadžbe izdvojen je frekvencijski pojas u kojem još treba ograničiti zajednički učinak rastezanja, tlaka i transporta. [Konačni kontratest na ℝ³](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/THETA_FINITE_COHERENT_PREFIX.md) i [numerička obnova trojki](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/theta/README.md) pokazuju ograničenje zaključivanja iz konačnog broja rekorda. **GLOBAL REGULARITY — OPEN.**

**Prioritet 1 · 31. 12. 2026.** [Obnova normaliziranog rasta H i potpisana bilanca srednjeg pojasa](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/PRIORITY_H_REGENERATION_SIGNED_BLOCKS.md). Treba dokazati logaritamsku gornju ogradu po blokovima novih rekorda iz pune 3DNS dinamike. U periodičkom pokusu na 96³ tijekom povrata energije niskom pojasu H pada za 70,1 % dok Z raste. Povrat počinje nakon drugog udvostručenja. Opća ograda ostaje otvorena. [Upute za Codex](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/PRIORITY_H_REGENERATION_SIGNED_BLOCKS.md#zadatak-za-codex).

**Analitički rezultat (30. 12.):** analitički provjereni dovoljni prag regularnosti za solenoidalne početne podatke u H¹ na ℝ³ iznosi **UZ/ν⁴ ≤ 11.038.747,60…**, oko 4,10 puta iznad Millerova citiranog praga. Preostala univerzalna kumulativna ograda još je otvorena.

**For international readers:** DRNAS-GENESIS studies the full three-dimensional Navier–Stokes dynamics through signed nonlinear work, spectral geometry, feedback and rigorous continuation criteria. The current rationally certified sufficient regularity threshold on ℝ³ is $UZ/\nu^4 \le 11{,}038{,}747.60\ldots$, where $U=\|u\|_2^2$ and $Z=\|\nabla u\|_2^2$. This is about 4.10 times the specific sufficient threshold in Miller's Proposition 2.6. Novelty and optimality across the literature have not been established. Global regularity for arbitrary initial data remains open.

**Dokazni raspored i raniji rezultat (30. 12.):** [Kanonski registar klasa i podklasa](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CANONICAL_CLASS_SUBCLASS_REGISTRY.md) je glavni dokazni raspored. [Nova vremenska W/C karika i pet obveznih rekurentnih znakova](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/PRIORITY_FIVE_CHANNEL_REGENERATION.md): omeđenost W na završnom glatkom prefiksu dovoljna je za nastavak; svako dovoljno veliko potpuno C-udvostručenje nužno doseže W³/C ≥ b/2. Nova lema izvedena je analitički iz prethodnog selektivnog praga i čeka neovisni audit. Univerzalna ograda regeneracije ostaje otvorena.

**Cjeloviti fizikalni refilter (30.12.):** [sinteza DRNAS, svjetska literatura, kritični frekvencijski i viskozni materijalni most](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/PHYSICAL_REFILTER_WORLD_LITERATURE_AND_VISCOUS_ANCESTRY.md). Jedinstvena skalna provjera postojećih cijena; korekcija radijalne formule novog PDF-a zadržava 1301,40577 po Z-rekordu. Izveden kritični materijalni Gram iz točne stohastičke reprezentacije i gate na Cheskidov–Dai kriterij. Univerzalna ograda i neovisni audit otvoreni.

**Trzaj i jojo, invariantni audit:** [stvarna termalna cijena obnove](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/INVARIANT_JERK_JOJO_THERMAL_RECURRENCE.md). Znak Eulerova trzaja može se promijeniti translacijom; ukupna zakrivljenost ostaje ista. Dokazana konačna kumulativna ponderirana cijena stvarnih obnova na disjunktnim prstenima iz obične energije, uz punu silu. Beskonačna migracija prema sve višim frekvencijama ostaje otvorena.

**Puna nelinearna cijena obnove:** [egzaktni višak iznad termalnog minimuma](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/FULL_NS_THERMAL_RENEWAL_COMPATIBILITY_GAP.md). Svaki stvarni C-rekord mora platiti strogo pozitivan dodatni mismatch iz pune Lerayeve jednadžbe, izračunljiv iz dvaju rubnih polja i trajanja. Njegova suma ima ogradu iz postojećeg budžeta, ali skalno slabljenje jaza još nije isključeno.

**Nova potpisana W-karika:** [dvije neutralne frekvencijske zone i dokazni registar](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/W_REGENERATION_TWO_NEUTRAL_SHELLS.md). Jednim egzaktnim kvadratom isplaćene su zone u kojima stvarna nelinearna sila nema dovoljnu ponderiranu kontrakciju za neograničenu W-regeneraciju. Preostala potpisana akcija mora rasti barem linearno s brojem velikih C-udvostručenja na hipotetskom singularnom repu. Gornja ograda te akcije otvorena; racionalni algebraički gate PASS.

**Spajanje energije i heliciteta:** [optimalna potpisana spektralna disperzija izvora W](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/W_HELICITY_OPTIMAL_FORCE_DISPERSION.md). Obje egzaktno neutralne kontrakcije iste nelinearne sile daju jaču zajedničku kvadratnu ogradu. Na svakom velikom udvostručenju C nužna je ili suprotna chiralna regeneracija ili rastući potpisani manjinski viskozni višak. Definirane su dodatne SAFE/UNSAT podklase; nije dokazano da pokrivaju sve evolucije. Egzaktni algebraički gate PASS.

**Selektivna helicalna visoka regeneracija:** [kritični prag visokog repa](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/SELECTIVE_HELICAL_HIGH_TAIL_CRITERION.md). Na svakom stvarnom presjeku mali kritični rep barem jedne chiralnosti daje kontrolu C do obične niske energetske cijene; prag je 6,0208ν². Na svakom velikom C-udvostručenju obje chiralnosti moraju istodobno imati visoki rep iznad praga na adaptivnoj frekvenciji. Analitički SAFE kriterij i nužna cijena za preostale putanje, bez tvrdnje univerzalne konačnosti.

**Potpune helicalne trijade:** [zajednički C/W potpis i selektivna visoka regeneracija](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/COMPLETE_HELICAL_TRIAD_C_W_TRANSFER.md). Miješana trijada daje isti kritični potpis objema chiralnostima i egzaktni W/C multiplikator; visokorepni rad se odvaja od čiste preraspodjele. Na svakom velikom C rekordu nužna je rastuća potpisana cijena svih visokih, radijalno razmaknutih miješanih trijada. Egzaktni početni Schwartz kontratest pokazuje da oba visoka repa mogu rasti dok ukupni C pada. Univerzalna ograda preostalog rada ostaje otvorena.

**Životni vijek konstruktivne trijade:** [kompleksni fazni odziv, toplinska dob i svježa supertoplinska akcija](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/HELICAL_TRIAD_THERMAL_LIFETIME.md). Iz pune sile izveden je egzaktan D′+μD=F s tri stvarna kvartična izvora. Stara fazna memorija na nužnim visokim miješanim trijadama ima sumabilnu ogradu; svaki veliki rekord traži stvarni svježi potpis reda m i pozitivni višak iznad dijela toplinskog slabljenja. Univerzalna gornja ograda svježeg izvora otvorena; nema nove rezerve.

**Kumulativno plaćanje dijela svježeg izvora:** [udaljeni F slotovi iz obične energije i konačne negativne norme sile](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/FRESH_TRIAD_REMOTE_SOURCE_CUMULATIVE_BOUND.md). Dokazana je konačna apsolutna suma odabranih svježih unosa kroz sve disjunktne rekordne intervale, uz sve preklapajuće prozore izvora. Nema novog derivata ili rezerve; stvarni usporedivi visoki izvor, mali istosmjerni u slot i preostali W ponder ostaju OTVORENI.

**Helicalno geometrijsko slabljenje:** [kumulativno zatvaranje malog istosmjernog slota](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/HELICAL_GEOMETRIC_LOW_SLOT_CLOSURE.md). Dva visoka suprotno helicalna ali skoro antiparalelna moda prisiljavaju faktor malog/velikog radijusa u svakom stvarnom F izvoru. Time su plaćene dodatne daleke C i W zone iz obične energije i konačne negativne norme sile. Usporedivi visoki izvori i W izvan dokazanog gatea ostaju otvoreni.

**Puni F donori i zajedničko nošenje:** [udaljeni unutarnji donori i mali advektor u usporedivim visokim trijadama](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/QUARTIC_DONOR_SWEEPING_CUMULATIVE_CLOSURE.md). Dodatne kumulativne cijene iz obične energije; sva tri advective slota zadržana zajedno. Glatka egzaktna particija izvorne C bilance izbjegava neplaćeni oštri rub. Usporediva četvorka i međusektor još otvoreni; W komplement se ne izostavlja.

**Usporedive četvorke i međusektor:** [izravni geometrijski kritični kriterij i pozitivni kvartični kontratest](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/COMPARABLE_QUARTIC_GEOMETRIC_CRITICAL_GATE.md). Energija i helicitet zajedno daju efektivnu ciljnu pohranu W_h≤W, te lokalne dyadičke SAFE kriterije bez višeg izvoda. Legalni plus-helicalni Fourier paketi stvaraju pozitivan usporedivi kvartični odziv dok C isprva pada: univerzalna točkasta apsorpcija F pada, kumulativna ograda ostaje otvorena.

**Zajednička chiralna cijena sile:** [stvarni harmonijski visoki rad i rekordna nužnost](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_HELICAL_HARMONIC_FORCE_COST.md). Nelinearna neutralnost heliciteta daje jednu optimiziranu zajedničku C ogradu koja zadržava stvarnu faznu poravnanost. Svaki velik C rekord mora ostvariti istodobno visoke efektivne radijuse obiju chiralnih sila; njihova konačna kumulativna ograda dovoljna je, ali još nije izvedena za proizvoljan početak.

**Prostorno-vremenska koncentracija i puni tlak:** [egzaktna lokalna dvotočkasta C bilanca](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/LOCAL_TWO_POINT_CRITICAL_CONCENTRATION.md). Puni kritični rad je longitudinalna kubična kontrakcija inkremenata. Daleki prostorni rad plativ je iz obične energije; veliki C rekord zahtijeva lokalnu koincidenciju kompresivnog potencijala i gradijentne energetske mjere. Tlak ostaje egzaktni midpoint tok, udaljeni dio ima konačnu cijenu za navedene lokalne testove. Bliski tok i univerzalna koncentracijska ograda još otvoreni.

**Bliži tlak i prostorni rub:** [centrirana lokalna kritična bilanca](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CENTERED_NEAR_PRESSURE_LOCAL_CRITICAL_FLUX.md). Egzaktni viskozni član je lokalni gradient-difference inkrement, bez pojedinačno singularnih radialnih ν rubova. Puni bliži pressure i midpoint transport imaju zajedničku ortogonalnu/centriranu lokalnu G cijenu; na navedenom brzom podnizu njihov prostorni rub može se apsorbirati u istom M₃. Unutarnji kompresivni tok i opći režim ostaju otvoreni.

**STROGI DOKAZNI REZ — trenutačna meta:** [ovisnosti dokaza, stvarno plaćeni sektori i energetski kontratest](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/STRICT_PROOF_DEPENDENCY_CUT.md). Zadržavamo originalni potpisani bliski P₁ minus νM₃ na potpunom C rekordu; ne uvodimo nove funkcionalne hijerarhije. Stvarni puni NS prefiksi s fiksnom običnom energijom i viskoznošću mogu imati proizvoljno velik neto kritični prirast (početni C varira), pa uniformna ograda samo iz obične energije nije istinita. Gornja ograda na neograničenom nizu rekorda jedne fiksne povijesti ostaje otvorena.

**Bliski potpis: afina jezgra:** [egzaktni Betchov most i lokalni kontratest](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/NEAR_CRITICAL_AFFINE_BETCHOV_CORE.md). Mali prostorni rez P₁/ρ na fiksnom glatkom presjeku teži 8P₂/(15π); ostatak je iz postojećeg M₃ spektra, ali nije uniformno malen prema hipotetskom T*. Legalna compact-curl afina jezgra može imati pozitivan lokalni radialni rad uz nultu lokalnu gradient-difference disipaciju. Kumulativni potpis, ne lokalno apsorbiran znak, i dalje je jedina prioritetna meta.

**Materijalna regeneracija:** [ograda ponavljanja stvarne kompresije](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MATERIAL_COMPRESSION_RECURRENCE_COST.md). Obična energija i standardni maksimalni Sobolev bound daju konačnu logaritamsku distorziju gotovo svakog fiksnog para stvarnih materijalnih labela. Na velikim C rekordima mjera labela koji mogu sudjelovati u kontrakciji fiksnog faktora opada. To ne zatvara kritični integral na skupovima sve manje mjere: stvarni pressure/viskozni odgovor i uniformna integrabilnost ostaju otvoreni.

**Puni tlak na materijalnim izuzecima:** [tlačni impuls i granica male mjere](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MATERIAL_PRESSURE_IMPULSE_CONCENTRATION_LIMIT.md). Obična energija daje lokalno integrabilan tlak i konačan pressure impuls gotovo svakog fiksnog materijalnog labela, uz sve manju mjeru kasnih događaja. Stvarni NS scaling kontratest pokazuje da kritični signed parovni rad ipak može ostati nenult na skupovima koji se smanjuju. Uniformna integrabilnost kritičnog rada na jednoj fiksnoj putanji ostaje otvorena.

**Domet radijalne optimizacije:** [novi prag i strogi plafon ove obitelji težina](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MILLER_RADIAL_FAMILY_OPTIMUM.md). Optimalni uniformni dodatni faktor je između 1,01248 i 1,012482 puta trijadni prag. Ovo je plafon tog pomoćnog radialnog Hölder izbora, ne opći NS plafon.

**Neovisna provjera ključnih Codexovih rezultata:** [zajednička vremensko-prostorna nužnost i puni tlak](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CORE_CODEX_JOINT_NECESSITY_AUDIT.md). Ograda izvan T_j pooštrena na m_j/2 dijeljenjem istog stvarnog force troška. Potpisani K̃ i zajednički prag 3m_j/8 uz postojeću disipaciju potvrđeni analitički. Puni normalizirani pressure/transport rub sumabilan uz navedeni bounded overlap. Codexov lokalni R³ kontratest i ostale nove formule čekaju puni paket za neovisnu provjeru; nema univerzalnog zatvaranja.

**Trzaj i jojo efekt (dostavljeni PDF):** [potpisani vremenski raspored, rubovi i kritični layer-cake](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JERK_JOJO_SIGNED_TIME_LAG_BRIDGE.md). Periodički kontratest: visoki pojas može rasti dok ukupni Z pada; negativni jerk pairing ne određuje sam predznak zakrivljenosti. Egzaktni identitet težišta vrijedi samo na stvarnim stacionarnim rubovima, a za potpuni C rekord zadržava se stvarni rubni član. Potrebna kumulativna ograda ostaje otvorena.

## Počni ovdje / Start here

| Zanima me | Otvori |
|---|---|
| Najnoviji analitički rezultat i dokaz konstanti | [CORE: radijalna optimizacija i granica](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MILLER_RADIAL_FAMILY_OPTIMUM.md) |
| Što još treba dokazati | [Puna potpisana toplinska memorija](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_THERMAL_MEMORY.md) |
| Zašto sam rast nije singularnost | [Egzaktni protivnik izvan dvaju bazena](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_ESCAPE_GRAM.md) |
| Fluid kao sustav i prognoza konfiguracija | [Normalizirani odziv](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/NORMALIZED_RESPONSE_PREDICTION.md) · [Teorija sustava](research/navier_stokes/teorija_polja/sustavi_4_0/README.md) |
| Puni numerički podaci za reprodukciju | [N320, N320 dt/2, N352 – prvi prihvaćeni rekord](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-accepted-first-doubling-52281715495) |
| Kako pokrenuti sustav | [DRNAS NS istraživački automat](research/navier_stokes/teorija_polja/ns_research/README.md) · [GitHub Actions](https://github.com/Frane12/DRNAS-GENESIS/actions) |

## 1. Aktualni dokazani rezultati na ℝ³

Oznake: $\nu>0$ je viskoznost, $U=\|u\|_2^2$ puna kvadratna L² norma brzine, $Z=\|\nabla u\|_2^2$ puna enstrofija, $Q=UZ$. Puni nelinearni operator je $N=-\Pi[(u\cdot\nabla)u]$, s Lerayevom projekcijom $\Pi$.

### Prošireni sigurni bazeni

Dovoljni pragovi regularnosti u istoj normalizaciji punih normi na ℝ³:

| Dovoljan produktni prag $Q/\nu^4$ | Približna vrijednost | Status |
|---|---:|---|
| Ranija centrirana sila DRNAS-a: $27\pi^4$ | 2.630 | [Analitički dokaz](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/ENLARGED_SIGNED_SAFE_BASIN.md) |
| Miller, Proposition 2.6: $27648\pi^4$ | 2.693.167 | [Poznati rezultat iz literature](https://arxiv.org/abs/1909.09125) |
| Determinanta deformacije + oštri Hausdorff–Young: $2^{24}\pi^2/27$ | 6.132.759 | [Izvod i audit](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CORE_MILLER_TRIAD_RADIAL_AUDIT.md) |
| Geometrija stvarnih Fourierovih trijada: $2^{28}\pi^2/243$ | 10.902.682 | [Izvod i audit](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CORE_MILLER_TRIAD_RADIAL_AUDIT.md) |
| Trijade + prva radijalna korekcija: $\frac{1009}{1000}\frac{2^{28}\pi^2}{243}$ | 11.000.806 | Interni neovisni analitički audit: PASS |
| **Optimizirana radijalna težina: $\frac{101248}{100000}\frac{2^{28}\pi^2}{243}$** | **11.038.748** | [Egzaktni racionalni certifikat](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MILLER_RADIAL_FAMILY_OPTIMUM.md) |

Za oba zadnja praga obuhvaćen je i rub jednakosti. Na rezu s $Q\le Q_{\mathrm{sig}}$ dokazano je uniformno $Q'\le -\nu\varepsilon Z^2$, sa strogom pozitivnom konstantom $\varepsilon$ (za prethodni prag eksplicitno $1/734832$; novi racionalni certifikat daje zasebnu marginu). Odatle slijede konačna vremenska integracija $Z^2$, ograda enstrofije i jaki nastavak. To je dovoljan uvjet, ne nužan uvjet niti dokaz optimalnog praga.

**Usporedba s Millerom:** 4,10 puta veći citirani dovoljni produktni prag. Ova usporedba odnosi se na navedenu propoziciju i istu normalizaciju, a ne na sve poznate kriterije regularnosti. Povijesna novost i optimalnost nisu utvrđene; rad nije vanjski recenziran.

[Potpuni audit konstanti, trijada, rubne jednakosti i kriterija nastavka](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CORE_MILLER_TRIAD_RADIAL_AUDIT.md) · [Točni racionalni koeficijenti certifikata](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/audit_triad_radial_coefficients.json)

Postoji i **komplementarni kritični bazen** $C=\|\Lambda^{1/2}u\|_2^2<2\pi^2\nu^2$, gdje je $\Lambda=\sqrt{-\Delta}$. On obuhvaća i konstruirane obitelji s proizvoljno velikim $UZ$. Ujedinjeni bazeni koriste istu kinetičku energiju, ne zbroj odvojenih disipacijskih budžeta. [Kritični bazen i zajednička bilanca](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/COMPLEMENTARY_CRITICAL_BASIN.md).

### Konačan horizont ulaska

Iz egzaktne jednakosti $(U^2)'=-4\nu Q$ slijedi da glatko preživljavanje do vremena većeg od $U_0^2/(4\nu Q_{\mathrm{sig}})$ prisiljava ulazak u produktni bazen i globalni nastavak. **Postojanje glatkoga rješenja do tog vremena za svako početno stanje još nije dokazano.**

[Graf stanja i dokazivi ulazak](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/STATE_GRAPH_SAFE_BASIN.md) · [Konačni certifikati klasa](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/EXHAUSTIVE_CERTIFICATE_COVER.md)

**Globalni rječnik početnih konfiguracija:** svaki nenulti početak egzaktno je određen normaliziranim oblikom, Reynoldsovim parametrom i fizičkom skalom. Za fiksni parametar dobiven je konačan bezdimenzijski horizont preživljavanja neovisan o obliku, te kompaktne lokalizirane familije koje dopuštaju konačne certifikate za cijelu klasu. [Formalna definicija i dokazni program](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/GLOBAL_CONFIGURATION_HISTORY_GRAMMAR.md).

**SAT/UNSAT rječnik reakcija:** egzaktni nužni zakoni na 7 potpisanih funkcionala i oznaci bazena odbacuju 4.014 od 4.374 formalnih nenultih riječi (svaka unit-kontradikcija provjerena). Ostaje 35 algebraičkih rastućih izvan bazena; početna matrica je potom potpuno provjerena analitičkim konstrukcijama (vidi sljedeći nalaz). [Matrica, kvantifikator za sve i stvarni solver](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/UNIVERSAL_RESPONSE_CLASS_SAT_MATRIX.md).

**Tranzicije na jednoj punoj putanji:** faktorizirani SAT gate provjerava 12.348.000 formalnih događajnih oznaka i isključuje 12.335.741 iz egzaktnih potrebnih vremenskih pravila. Dokazano je da predaja aktivnog vrtložnog vrha ne može dati negativan skok stope, te nužna materijalna cijena stvarnog preokreta. Na jednoj egzaktno globalnoj R³ putanji dokazano više uzastopnih klasa. [Tranzicijski izvod i solver](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/SAME_HISTORY_TRANSITION_SAT_AND_REVERSAL_COST.md).

**Hijerarhija za sve:** egzaktno definiran pre-basin i terminalni rep. Od 210 eventualno stalnih vanjskih oznaka, 209 terminalnih repova UNSAT; za izmjenjive repove sva tri sektora G6/F4/L5 moraju se nužno vraćati. Izveden je zajednički potpisani zakon Q, spektralne kompresije i κ, te konačno granajuće kompaktno proof-tree pravilo. [Strogi izvod i solver](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/GLOBAL_HIERARCHY_AND_TAIL_LIVENESS.md).

**Fizikalno sito početnih oznaka:** dokazano je svih 210 vanjskih kodova legalnim kompaktnim solenoidalnim poljima. Za 175 kodova (uključujući svih 35 rastućih) postoji stvarni globalno regularni no-swirl svjedok; 35 neutralnih swirl kodova ima lokalno dopuštene svjedoke, globalnost nije tvrđena. 150 unutarnjih algebraičkih kodova sigurni su ako su ostvareni. Početna oznaka sama ne može isključiti daljnju vanjsku dinamiku; treba kontrolirati stvarnu povijest. [Konstruktivni dokaz i racionalni audit](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/COMPLETE_OUTSIDE_INITIAL_CLASS_REALIZATION.md).

**Certificirani atlas podataka:** puna $H^5$ rezidualna cijev s egzaktnim racionalnim gateom jamči stvarni NS prefiks za cijelu početnu klasu, uključujući tlak, visoke prostorne derivate i near-max handoff candidate. Dokazana obuhvatnost svih regularnih konačnih prefiksa za glatke početke; globalna SAFE pokrivenost otvorena. Postojeći H² DNS gate nije automatski H⁵. [Izvod i aritmetički verifikator](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CERTIFIED_FULL_NS_DATA_ATLAS.md).

**Egzaktni singularni kontratest:** sintetička R³ povijest s legalnim no-swirl početkom, koja točno zadovoljava energetsku i enstrofijsku jednakost te stalno prolazi G6/L5/F4, ima dokazano nenulti puni curl rezidual i pogrešnu spektralnu stopu već od $t=0$. Nije NS rješenje. [Izvod i racionalni audit](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/SCALAR_SINGULAR_HISTORY_FULL_NS_MISMATCH.md).

**Kanonska sortirnica podklasa:** dokazna pravila SAFE/UNSAT nasljeđivanja, osam minimalnih liveness obrazaca i egzaktno povezane $\kappa'$ i $W'$ sign podklase. Od 262.440 formalnih proširenih oznaka 241.440 isključeno nužnim identitetima; preostalih 21.000 nije potvrđena stvarna PDE dinamika. [Registar i izvršni gate](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CANONICAL_CLASS_SUBCLASS_REGISTRY.md).

## 2. Puna nelinearna dinamika i preostali dokazni zadatak

Nije dovoljno dokazati da se koncentracije ponekad smanjuju. DRNAS prati može li **isti fluid** održavati njihovu regeneraciju kroz sve rekordne etape prije hipotetskog konačnog sloma.

- **Egzaktni protivnik:** na glatkom Gaussovu polju na ℝ³ mogu istodobno rasti $Q$ i $C$, iako je njegov puni NS razvoj dokazano globalno regularan. To opovrgava univerzalnu trenutnu zabranu zajedničkog rasta. [Izvod i točni momenti](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_ESCAPE_GRAM.md).
- **Zajednička sila:** dvije proizvodnje moraju koristiti istu Lerayevu silu. Gramova matrica zadržava njihovu stvarnu korelaciju i ne plaća nelinearni rad dvaput. [Gramov spoj](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_ESCAPE_GRAM.md).
- **Povratna evolucija:** iz pune jednadžbe sile egzaktno se poništavaju dva normna kvadrata s konvektivnim članom. Na navedenom rastućem polju početni pad korelacije potvrđen je racionalnim intervalima. [Povratna dinamika](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_GRAM_FEEDBACK.md).
- **Toplinska memorija:** najviši spektralni radovi eliminirani su zajedno s rubovima; miješana viskoznost ostaje u dva projicirana negativna kvadrata. [Cijela potpisana bilanca](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_THERMAL_MEMORY.md).

### Najnovija otvorena meta

Neka $V=UZ-C^2\ge0$ bude disperzija spektra. Za dovoljno velike fiksne pragove $R$, hipotetski konačni slom mora zadovoljiti divergentan selektivni integral na rastućim rezovima. Konkretno, dovoljna nova meta za isključenje sloma jest

```text
∫_{Q>R, Q′>0} Z² (V/Q)³ dt < ∞
```

[Izvod nužnog uvjeta i zajedničkog deficita](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CORE_MILLER_TRIAD_RADIAL_AUDIT.md). Alternativni potpisani cilj iz zajedničke memorije nalazi se u [JOINT_BASIN_THERMAL_MEMORY.md](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_THERMAL_MEMORY.md).

**Najnovija redukcija:** pohrana $W=C(V/Q)$ daje egzaktni toplinski trošak traženog integrala. Niske i dovoljno prigušene visoke trijade pokrivene su u jednoj bilanci; preostaje potpisani rad visokih trijada. Dovoljan je omeđen gornji podniz preostalog rada. [Neovisni audit memorije, frekvencijskih rezova i stvarnih protivnika](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/CORE_VARIANCE_REGENERATION_AUDIT.md).

Duhamelovom redukcijom može se dodatno uniformno ograničiti svaki vremenski stari toplinski faktor u preostalim visokim trijadama. Otvoren je samo zajednički svježi potpisani rad s cijelim viskoznim članom. [Jedinstvena ograda stvarne obnove](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/FRESH_DUHAMEL_REGENERATION_BOUND.md).

Dodatno je dokazana konačna negativna Sobolevljeva norma pune sile i točna kontrola toplinskog preklapanja s dobima različitima po frekvenciji. [Frekvencijski zasebna Duhamelova dob i zajednički tro-vremenski kernel](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MODEWISE_DUHAMEL_OVERLAP.md).

**Široki audit dokaznih petlji:** identificirana je skalna prepreka globalnoj negativnoj normi sile. Na potpunom lokalnom udvostručenju maksimalne vrtložnosti dobiven je nužan uvjet $a b/\nu\ge 3/4$ za očekivanu difuzijsku dob i tlačno korigiranu varijancu brzine. Prijenos na kritičnu prostornu koncentraciju još je otvoren. [Izvod i novi smjer](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/WIDE_AUDIT_LOCAL_CAUSAL_BRIDGE.md)

**Lokalni nastavak:** iz stvarnog maksimuma vrtložnosti izvedena je nužna skalno kritična cijena u pokretnoj zoni radijusa $R=\sqrt{\nu/M}$, povezana s egzaktnom potpisanom lokalnom energetskom pohranom i punim tlačnim/transportnim/viskoznim rubom. Za bliske centre različitih skala dokazana je donja cijena odvajanja. Univerzalna kontrola cijelog prijenosa među skalama nije dokazana. [Izvod i otvoreni test](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MOVING_PEAK_LOCAL_ENERGY_BRIDGE.md).

**Potpis najmanje aktivne skale:** razlikovana je difuzijska skala vrha, geometrijska zakrivljenost i stvarna spektralna donacija. Na egzaktnom R³ paru s istim cijelim spektrom dokazani su suprotni početni odgovori, a fiksni $U,Z,C$ ne daju uniformnu pozitivnu početnu skalu. Prostorna analitičnost daje konkretan primjer nedosežne konfiguracije na pozitivnom glatkom vremenu, ne dokaz univerzalnog nastavka. [Izvod](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/SIGNED_MINIMUM_ACTIVE_SCALE.md).

**Puni tlak iste lokalne zone:** dokazano je egzaktno mean-free pravilo ubrzanja i kompatibilnosti presjeka na različitim skalama. Iz obične energije slijedi sumabilno slabljenje normirane daleke tlačne reakcije, relativnog transporta i deformacije na geometrijskim rekordnim radijusima; bliski/intermedijarni potpisani rad ostaje otvoren. [Izvod](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MOVING_PEAK_PRESSURE_COMPATIBILITY.md).

**Egzaktni uzrok rasta:** na stvarnom globalno regularnom R³ Gaussovu vrhu puni tlak nadjačava negativni kvadrat rastezanja; njegov Hessian i materijalna evolucija geometrijske zakrivljenosti certificirani su racionalnim intervalima. To objašnjava dopuštenu lokalnu obnovu, ne univerzalnu singularnost ili preokret. [Izvod i reprodukcija](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/GAUSSIAN_PEAK_PRESSURE_CAUSAL_AUDIT.md).

**Nije dokazana univerzalna konačnost tog integrala niti dovoljan kumulativni deficit.** Svaka ograda mora obuhvatiti cijeli stvarni prefiks, uključujući padove, ponovne aktivacije i promjenu geometrije. Rezerva ¾D₃ ostaje netaknuta.

## 3. Numerička provjera i reproducibilnost

| Rezultat | Doseg i izvor |
|---|---|
| Prvo udvostručenje enstrofije, N320 / dt/2 / N352 | Prihvaćena konačna periodička Galerkinova provjera, ne dokaz kontinuuma R³. [Izvorni arhivi, manifest i SHA-256](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-accepted-first-doubling-52281715495) · [workflow](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52281715495). |
| Protivnici na ℝ³ | [Egzaktni analitički Gaussovi momenti](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/AXISYMMETRIC_GLOBAL_PHASE_CLASS.md), [zajednički rast](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_ESCAPE_GRAM.md), [audit korelacije](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/JOINT_BASIN_GRAM_FEEDBACK.md). Ovo nisu numeričke aproksimacije budućnosti. |
| Raniji P4 i ekstremne putanje | [Arhiv stanja 26. prosinca](docs/2026-12-26/README.md) · [Stari početni README s detaljima i poveznicama](https://github.com/Frane12/DRNAS-GENESIS/blob/214be502fbc73e1e7d2e12cdd9b7c0d666ce85ef/README.md). Numeričke i analitičke tvrdnje imaju zaseban doseg. |

Egzaktne racionalne provjere Gaussovih momenata i projekcija (Node.js, bez dodatnih paketa):

```sh
node research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/audit_axisymmetric_gaussian.mjs
node research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/audit_joint_gaussian.mjs
node research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/audit_joint_feedback_gaussian.mjs
node research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/audit_joint_thermal_current.mjs
```

Svaki PASS odnosi se samo na provjerenu tvrdnju. Neuspjeli prostorni/vremenski testovi i kontraprimjeri lemama nisu dokaz singularnosti, nego granica valjanosti određenog pristupa.

## 4. Publikacije i istraživačka knjižnica

- [Najnoviji znanstveni izvodi i auditi](research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial) / [Fluid kao sustav 4.0](research/navier_stokes/teorija_polja/sustavi_4_0/DRNAS_Fluid_kao_sustav.pdf) / [Provjere sustava](research/navier_stokes/teorija_polja/sustavi_4_0/DRNAS_Provjere_sustava.zip).
- [DRNAS-GENESIS, izvještaj 27. prosinca (PDF)](research/navier_stokes/reports/2026-12-27/DRNAS_GENESIS_2026-12-27.pdf) · [LaTeX i reprodukcija](research/navier_stokes/reports/2026-12-27).
- [Spectral Energy Transfer at Enstrophy Doublings (engleski preprint)](research/navier_stokes/spectral-records/DRNAS_Spectral_Transfer.pdf) · [izvodi, podaci i kôd](research/navier_stokes/spectral-records). Rukopis još nije recenziran.
- [Teorija polja fluida 3.0 (PDF, 120 str.)](research/navier_stokes/teorija_polja/DRNAS_Teorija_polja_fluida_3_0.pdf) · [središte teorije](research/navier_stokes/teorija_polja/README.md) · [ranije verzije i nalazi](research/navier_stokes/teorija_polja/findings/FIELD-3-0.md).
- [Registar istraživanja](docs/2026-12-26/INDEX.md) · [certifikati i provjere](docs/2026-12-26/index-01.md) · [radni rukopis](research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/DRNAS-COMPLETE-PHYSICAL-REGULARITY-WORKING-MANUSCRIPT.md) · [graf ovisnosti dokaza (26.12.)](research/DRNAS_PROOF_DEPENDENCY_GRAPH_2026-12-26.md).

## 5. Što je DRNAS i kako ga pokrenuti

DRNAS povezuje strukturne metode iz SAT istraživanja s operatorskom matematikom, fizikalnim modelima i formalnim provjerama. Sustav generira kandidate, traži slabe točke, čuva certifikate i ponavlja provjere nad izvornim ulazom. Za periodičku NS kampanju koristi `python3 drnas.py --ns-research autonomous`.

| Komponenta | Uloga |
|---|---|
| CORE / SAT | Strukturno zaključivanje, egzaktna algebra i formalne metode |
| GENESIS | Generiranje kandidata, analitički izvodi i eksperimenti |
| NEMESIS | Aktivno traženje protuprimjera i pune numeričke kontrole |
| CAPTURE | Bilježenje stanja i prijelaza |
| NHC | Zasebna provjera registriranih tipova certifikata |
| Memory Firewall | Ponovna provjera pohranjenog znanja |
| Research Director | Odabir i nastavak istraživačkih postupaka |
| YM | Operatori, baždarni modeli i spektralne ograde |

```mermaid
flowchart TD
    A[Formalizirani problem] --> G[GENESIS: kandidati i izvodi]
    A --> C[CORE: egzaktna provjera]
    A --> N[NEMESIS: protivnici i numerika]
    G --> H[NHC: audit]
    C --> H
    N --> H
    H --> P[PROVED ili COUNTEREXAMPLE TO LEMMA]
    H --> O[CONDITIONAL / NUMERICAL / OPEN]
    P --> M[Memory Firewall i novi napad]
    O --> M
```

```sh
git lfs pull
python3 -m pip install -r runtime/requirements.txt
python3 runtime/verify_installation.py
python3 drnas.py --capabilities
python3 drnas.py --file runtime/developer_kit/examples/autonomous_portfolio.json --seconds 60
```

[Arhitektura i opseg provjera](research/CORE_AUTONOMIJA.md) · [Istraživačka kampanja](research/ISTRAZIVACKA_KAMPANJA.md) · [Povijest migracije](MIGRATION.md).

Zasebne istraživačke grane: [DRNAS-SAT](https://github.com/Frane12/DRNAS-SAT) · [DRAGON-EYE01, Boussinesq model](research/dragon-eye01/README.md).

## Znanstvena disciplina / Research policy

- PROVED znači dokazanu tvrdnju unutar navedenih hipoteza; interni audit ne zamjenjuje vanjsku recenziju.
- CONDITIONAL navodi nedokazane hipoteze. NUMERICAL označava numerički doseg, odvojeno od kontinuuma.
- COUNTEREXAMPLE TO LEMMA znači protuprimjer konkretnoj tvrdnji, nikad samo po sebi protuprimjer globalnoj regularnosti.
- OPEN ostaje otvoreno. Ne izvodimo univerzalni zaključak iz konačne kampanje ili SAT relaksacije.
- FIZIKA FIRST: puni tlak, ista putanja i ista povijest. Bez nametanja preokreta i bez dvostrukog računanja disipacije.

**Global regularity on ℝ³ remains open.**
