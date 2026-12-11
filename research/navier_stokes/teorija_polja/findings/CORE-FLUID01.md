# CORE-FLUID01 — izvršivi kritični rezidual, nastavak i provjera

11.12.2026. · DRNAS Core integracija 0.41.23. Ovo je nadogradnja računanja i evidencije, **nije dovršenje teorije niti dokaz opće regularnosti**. Polazni main `3458774d50d88d0a9f904de7dd90255c68a937b9`; zasebne grane #358, #360 i #362 nisu ovom nadogradnjom spojene. Glavni PDF 2.8 ostaje povijesni dokument. Kod, ulazi, potvrde i reprodukcija u [CORE-FLUID01](../evidence/CORE-FLUID01/).

## Što je pregledano i kako mijenja Core

| Slijed | Provjereni izvor / status | Odluka za automat |
|---|---|---|
| FIELD15–24, FT28/29, sinteza 2.8, GND01–14 | Kanonski STATUS/INDEX, bilance, reziduali, odziv, projekcijske korekcije | Zadržati pune bilance i negativne rezultate; ne zaključivati globalnost iz lokalnog obrata |
| A3–A22 | Main registar i reprodukcijski paket; chi¹ pogreška i degeneracija referentnog gradijenta | Akumulirati integral pogreške; mali L² sam ne kontrolira gradijent |
| GND11-CRITICAL | #360, generator `gnd10.py` na `b032a0b531280c4fec6cc15df0a3f99d64648405`; pet referenci ponovno reproducirano | Novi nativni `ns_residual`; puni izlazni modovi konvolucije i racionalno zaokruživanje |
| A23-GAUSS | #362, `d7ac2ba2dcb1c9d1ce5a1c511c1703289a39afaf`, otvoren pri pregledu | Promjenjiva viskozna rezerva; poseban Gaussov dovoljan uvjet ostaje uvjetan i odvojen od općih podataka |
| GND15–19 | Zapisi u mainu; GND19 ZIP pregledan | Projektor i točne poništavajuće komponente dopušteni; empirijsko smanjenje norme 22–23% ne smije postati dokazna konstanta |
| GND20 | Main nalaz o nelinearnoj neperiodičkoj filtriranoj putanji; izvorni ZIP ovdje nije ponovno izvršen | Prioritet za sljedeći zasebni adapter intervala; naslijeđene premise i fiksni filtar moraju ostati vidljivi |
| GND21 | Noviji main zapis pročitan pri usklađivanju s `c11f452`; izvorni ZIP ovdje nije ponovno izvršen | Drugi Picardov član ima oštriju filtriranu ogradu; još nedostaje intervalni neperiodički centar p2/Y, pa periodički centar nije dopušten |
| FT31 | Main nalaz, izvorni pilot i audit | Negativna kontrola univerzalne trenutne ograde mora ostati; pratiti kritični rep i loša vremena, ne proglasiti energiju dovoljnim dokazom |
| ENERGY_CLOCK08 | ZIP i puni rezultati pregledani | Visok spektralni rep odbacuje unos u dokazni kanal; promjene N i dt razdvojiti |
| Kolektivni tlak / ACTIVE20 | Lokalni paket kolektivnog tlaka i #358/kanonski zapisi | Potpisani tlak i granica lokalno/udaljeno; pozitivan razmak potreban za udaljenu ogradu, lokalni dio otvoren; slobodnoprostorna dijagnostika periodičkog polja nije R³ simulacija |

Brojevi slučajeva i uzoraka nisu broj neovisnih dokaza. Stari statusi u kronologiji čuvaju se; #359 je popravljen homogenizacijom afine provjere i spojen u `0bc7469`, nije aktualni kvar Corea.

## Novi matematički ugovor

Za referencu p, pogrešku e=u−p, pune norme X=χ⁻¹(e), D=χ¹(e), M=χ⁰(p) i F=χ⁻¹(R_p), standardna kritična procjena uz odgovarajuću Fourierovu normalizaciju daje

\[
X'+\nu D\le XD+2M\sqrt{XD}+F.
\]

Ako je 0<δ<1 i X<(1−δ)ν, Youngova nejednakost daje

\[
X'+\delta\nu D\le \frac{M^2X}{(1-\delta)\nu-X}+F.
\]

**Core provjerava skalarni zaključak iz te premise.** Ne potvrđuje automatski njezin PDE izvod, funkcijske prostore, početnu dobro postavljenost, normalizaciju ili neperiodičku Fourierovu integraciju. Oznaka domene `R3` sama nije dokaz. Standardni kontekst kritičnih χ prostora: Lei–Lin, *Global Mild Solutions of Navier–Stokes Equations*, [arXiv:1203.2699](https://arxiv.org/abs/1203.2699). Dodatne reference i naš novi izvod traže zasebnu analitičku reviziju.

Na svakom podintervalu bira se barijera B<(1−δ)ν i
A=∫M²/((1−δ)ν−B), F_I=∫F. Ako je U≥exp(A)(X_in+F_I) i U<B, argument prvog dodira daje X≤U na cijelom podintervalu. A≤1 osigurava jednostavnu racionalnu gornju ogradu eksponencijale: Taylor 0…24 i geometrijski rep od člana 25, sve prema gore. Nejednakost je stroga na barijeri.

M², F i χ¹(p) predaju se kao nenegativni polinomi lokalnog vremena θ∈[0,1]. Integral svakog stvarnog podintervala računa se egzaktno; nije dopušteno podijeliti jedan ukupni integral i pretvarati ga u točkastu ogradu. X se prenosi kroz sve korake, uz eksplicitnu pogrešku promjene reference. Zbrajanjem dobivamo

\[
\int D\le J=\frac{X_0+\sum\mathrm{jump}+\sum(A_iU_i+F_i)}{\nu\min_i\delta_i},\qquad
\int\|\nabla u\|_\infty\le\int\chi^1(p)+J.
\]

To vrijedi na provjerenom konačnom vremenskom intervalu i uz premise, ne automatski do proizvoljnog T. Nema resetiranja prema budućim DNS podacima.

## Implementacija i nastavak

`ns_residual_contract.py` ograničava veličine, dopušta isključivo točne racionalne ulaze, razdvaja T³/R³/skalarne kontrole. `ns_residual.py` traži segmentaciju, δ i barijeru. Zasebni `ns_residual_audit.py` ponovno računa integrale i eksponencijalni rep bez uvoza tražilice. Svaki spremljeni lanac mora ponovno proći audit. Zaključak glasi `CONDITIONAL_ENVELOPE`, nikad SAT/UNSAT singularnosti; `verified_claims=[]`, nema automatskog upisa u dokaznu memoriju.

Postojeći workflow `NS lemma continuation` nakon svojeg izvornog grafa izvodi novi ograničeni ciklus. Zadržava se postojeći raspored. Jedan radnik i zajednički monotoni rok štite nastavak; najviše jedna nova referenca po ciklusu. Referenca se rekonstruira iz istog originalnog podatka. Identitet izvornog generatora i dopuštenih formalnih zadataka vezan je uz SHA256, odvojeno od zapisivog checkpointa. Promijenjen izvorni zadatak odbija se, a promijenjen skalarni certifikat ponovno računa.

Za sada je automatsko profinjavanje implementirano za teški GND11 slučaj, h=1/20,1/40,1/80. Dva uzastopna dobitka provjerenog vremena ≤1% daju `METHOD_STAGNATION`; novi prostorni rezidual ili neperiodički adapter ostaju jasno zadana razvojna obveza. Core sam ne izmišlja i ne verificira nedostajući PDE teorem. Ostale obveze popisane su u `roadmap.json`.

## Izmjereni rezultati

Isti puni reziduali pet originalnih slučajeva, iste početne vrijednosti i T=.2. Ovo je razvojna usporedba na poznatom panelu, nije slijepi test niti mjerenje ubrzanja.

| Slučaj | Izvorna završna ograda X | Nova ograda X | Ishod |
|---|---:|---:|---|
| 1 | 1.1042065286e−5 | 9.348268612118e−6 | Potpuni uvjetni interval |
| 2 | 2.3292633444e−5 | 1.5202208124489e−5 | Potpuni uvjetni interval |
| 3 | 9.806366888e−6 | 8.509364517374e−6 | Potpuni uvjetni interval |
| 4 | Izvorna metoda ne prolazi | Prefiks do .0564453125 | Nedovoljna ograda, ne singularnost |
| 5 | 2.8456999336e−5 | 2.4712326560254e−5 | Potpuni uvjetni interval |

Četiri uspješne završne ograde su uže približno 13.2–34.7%. Teški slučaj s finijim referencama doseže .056640625 i .056689453125; potom zastoj. Dostupni DNS ostaje malen, pa ovo upućuje na ograničenje komparatora/reference, ne na opaženu singularnost.

Dodatni parametarski slučaj iste obitelji: geometrija 2, ν=.03, a=.08, h=.025, T=.1. Nova završna ograda X=4.4755181888559e−5. Tri nove pune nelinearne periodičke RK4 simulacije: N16/dt=.0025, N16/dt=.00125, N24/dt=.00125. Završne opažene pogreške 1.93163273694e−5, 1.93163273694e−5 i 1.93163874485e−5. Vremenska i prostorna kontrola ovdje su razdvojene. Svih 12 krajnjih opažanja segmenata unutar novih ograda. Opažanja su plivajuća i ne jamče intervalnu točnost između uzoraka ili na R³. Puni strojno čitljivi rezultati u `validation/summary.json`.

## Preostale obveze

1. Neovisno pregledati PDE premise i normalizacije prije bilo kakve trajne dokazne tvrdnje.
2. Implementirati provjerljiv prijenos GND20 intervalnih Gaussovih podataka i GND21 neperiodičkog centra p2/Y i neproporcionalnih M²/F profila na isti ugovor; ne ponovno pokretati već završene DNS bez nove dijagnostike.
3. Kod zastoja pooštriti prostorni rezidual / višerednu referencu, pa novi nepodešeni panel s neovisnim N, dt i domenom.
4. Zasebno ograničiti FT31 kritični budžet loših vremena; konačna energija daje ∫G, ne potrebni ∫G² na lošim vremenima.
5. Uniformna neperiodička kontrola do proizvoljnog vremena i općih podataka ostaje otvorena. Nijedan od navedenih kratkih izračuna nije njezina zamjena.


## 0.41.24-candidate — uvjetni Lyapunovov budžet i novi otvoreni kanali

Ova dopuna je pripremljena na aktualnom mainu `e339c798f222d767b45ac518b64a9aa9566eb865`. U `runtime/core/integration/ns_residual_audit.py` dodat je izlaz `lyapunov_energy_budget` iz istih, već prihvaćenih punih normativnih panela. Za postojeću premisu
`X′+(ν−X)D ≤ 2M√(XD)+F`, uz panelne ograde `X≤Uᵢ<ν`, postavlja se `H(X)=−log(1−X/ν)`. Integriranjem `H′=1/(ν−X)` i Cauchy–Schwarz dobiva se
`J=∫D ≤ ((√B+√(B+4A))/2)²`,
gdje su `A=H(X₀)+Σ fᵢ/(ν−Uᵢ)` i `B=4ΣmᵢUᵢ/(ν−Uᵢ)²`; ukupna ograda za `χ¹` dodaje panelni `Σgᵢ`. Početna pogreška, skokovi reference i rezidualni izvor akumuliraju se bez resetiranja; racionalni korijeni zaokružuju se prema gore.

Ovo je dodatni izlaz neovisnog auditora, ne promjena prvog-dodirnog ugovora, prijelaza stanja, prihvatnih uvjeta ili dokazne memorije. Auditor ne potvrđuje PDE provenijenciju panelnih majoranti. Jači GAP-DISCOVERY rezultat s koeficijentom `K=1/2` nije preuzet: Coreova premisa zadržava samointerakcijski koeficijent 1 i miješani koeficijent 2.

Novi glavni nalazi nameću dvije dodatne obveze, bez predznakovnih prečaca: (i) parni identiteti traže zaseban dijagnostički/intervalni ugovor; konačan parni uzorak daje samo donju dijagnostičku procjenu, ne gornju ogradu `||∇u||∞`; (ii) tlakni Hessianov član `Bₚ` ima oba egzaktna predznaka, pa Core ne smije pretpostaviti da je tlak uvijek povoljan. Tlačno-vrtložni proračun `Aₛ,Bₚ,νV` i ograda `∫[b]₊dt` ostaju izvan trenutnog skalarnog auditora; vidi [plan](../evidence/CORE-FLUID01/roadmap.json).

Globalna regularnost proizvoljnih glatkih podataka na R³ ostaje **UNKNOWN**. Ova kandidatna promjena čeka CI na točnom PR headu; nijedan novi DNS/Core pokus nije izvršen u ovom integracijskom ciklusu.

Spektralni nalaz [FIELD-SCALE-FEEDING-CAPACITY](FIELD-SCALE-FEEDING-CAPACITY.md) dodatno pokazuje da trenutačni kapacitet izravnog izvora nije kriterij trajnog napajanja: nelinearni prijenos H ovisi o istom h, a fazne rekonstrukcije nisu putanje. Core ne izračunava J,H,D ni modalni smjer nₖ; nova zasebna obveza u roadmapu traži potpisanu spektralnu bilancu i vremensku ogradu reorganizacije, ne eksperimentalnu faznu korist kao dokazni faktor.

[FIELD-NORMALIZED-RATE-TURN](FIELD-NORMALIZED-RATE-TURN.md) daje točan sustav za G, I, P, q_Z=I/G, κ=P/G i b=q_Z−νκ te skalno nepromjenjiv kriterij kroz χ_turn=q_Z/(νκ), dτ=νκdt. Auditor ne izračunava te količine, ne provjerava interpolirane obrte i ne certificira integral ∫[χ_turn−1]₊dτ. Core roadmap zato vodi ovaj kanal odvojeno od parnog q=e/ℓ²; njihove dimenzije i značenja nisu ista.
Notacijska odluka: u Coreovim daljnjim specifikacijama koristimo `χ_turn` za ovaj bezdimenzijski omjer, jer `χˢ` već označava kritične funkcijske norme.