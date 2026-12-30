# DRNAS · Kada se dotok može obnoviti?

**Da, oba su zapisa korisna.** Smicanje 3D mjeri redoslijed raspodjele rada. NEMESIS pokazuje gdje bi zaključak iz tog redoslijeda bio pogrešan. Na stvarnim glatkim 3DNS putanjama ukupna enstrofija može pasti, ponovno rasti iznad početne vrijednosti i opet pasti dok pojas [2,4) neprekidno prima energiju. Dokaz koristi lokalnu obitelj početnih polja i puni tlak.

**GLOBAL REGULARITY — OPEN.** Područje je periodička kocka stranice 2π, ν > 0, bez forsiranja. Slijedimo ZA_CODEX.md iz [paketa zadt](https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadt/DRNAS_Codex_globalni_mehanizam_po_klasama.zip). Polazni main je 8f1ca541. Uključena je usporedba do aec943aa. Zaštićenih ¾D₃ ostaje netaknuto.

[Dokazi po klasama](DOKAZ.md) · [Ograda kroz sve povratke](POVRATCI.md) · [Izvori i kontrole](NUMERIKA.md) · [Matrica pokusa](matrix.csv) · [Sve putanje i ostaci](panel.json)

![Redoslijed na smicanju 96³ i povratak u obitelji NEMESIS](redoslijed.png)

## Što nose dva rekorda

Za Z koristimo polovicu prostorne sredine kvadrata vrtložnosti. Y = Z′ = P − D. F₁ je kinetički dotok u [2,4), a Y₁ je neto stopa enstrofije tog pojasa. F₁ < 0 znači da pojas predaje energiju. Y′ < 0 uz Y > 0 znači usporavanje rasta.

| Puni MAC zapis | 2Z₀ | F₁ postaje negativan | Y₁ postaje negativan | 4Z₀ | Y′ postaje negativan | Y(4) |
|---|---:|---:|---:|---:|---:|---:|
| 64³ iz korisničke poveznice | 2,07806 | 3,53262 | 3,74046 | 3,76548 | 3,95067 | +0,69032 |
| 64³, pola koraka | 2,07806 | 3,53261 | 3,74045 | 3,76548 | 3,95067 | +0,69032 |
| 96³ iz ZA_CODEX | 2,07469 | 3,52974 | 3,73832 | 3,75415 | 3,92652 | +0,69409 |

Na 96³ pri t = 4 pojas [4,8) pridonosi +0,75701 dok [2,4) daje −0,18769. Proizvodnja P još raste, ali D raste brže. U ponderiranom saldu dva tlačna doprinosa iznose +0,0712331 i −0,0713806. Njihov mali zbroj ne daje univerzalan zakon o tlaku. Na sva četiri dodatna presjeka sve do 128³ visoki dio od 16 naviše dobiva više iz ostalih interakcija nego što gubi zbog manjka vlastite proizvodnje. Prostorna konvergencija do 1 % u H² ostaje **FAIL**.

## Matrica klasa

Uvjet U u tablici označava precizni test potpisanog integrala u [odjeljcima 4 i 5](POVRATCI.md). Uključuje i sve ponovne aktivacije izvan intervala novog rekorda. Znakovi su za zadane početne podatke, a dokazi imaju samo opseg naveden u zadnjem stupcu.

| Početna klasa | Što koči i što se može obnoviti | Uvjet nastavka | Kontratest i status |
|---|---|---|---|
| Strogo 2D | Nema rastezanja. Y = −D. Ponovni rast ukupne Z isključen. | Invarijantnost i skalarna vrtložnost | Pojedini visoki pojas može primati i pri padu ukupne Z. **DOKAZANO** za cijelu klasu |
| 2D3C, uključujući ε = 0 | Gradijent treće komponente može ponovno rasti. Horizontalni tok ostaje autonoman. | Konačan integral maksimalne horizontalne deformacije na svakom konačnom intervalu | Dva Z-udvostručenja na s0 u sigurnoj klasi. **DOKAZANO** za klasu, rekordi **NUMERIČKI** |
| Jedna curl-svojstvena vrijednost | Tlak poništava gradijentni dio, projicirani transport je nula. Toplinski raspad. | Egzaktno očuvan curl-prostor | ABC ima netrivijalan tlak. Dvije različite svojstvene vrijednosti ne daju isti dokaz. **DOKAZANO** |
| Smicanje ε = 0,06 / 0,12 / 0,24 | Prijenos prema drugim pojasevima održava rast dok raste viskozna cijena. Za 0,24 F₁ opet postaje pozitivan oko 5,198. | Dokazana mala H¹ okolina baze ili U | Na 32³ kasni povrat F₁ izostaje do 5,2. Na 48³ i 64³ postoji uz upozorenje. **NUMERIČKI**, izvan podklase **OTVORENO** |
| Taylor–Green | Na 64³ Y₁ pada ispod nule pri 4,218 prije obrata F₁ pri 4,616. Ukupni Y ostaje pozitivan na kraju. | U ili druga neovisna kontrola visokog rada | Poredak F₁ i Y₁ obrnut je prema smicanju. **NUMERIČKI**, kasni rep osjetljiv, opći nastavak **OTVORENO** |
| NEMESIS± | Jednaki početni Y = 0, suprotan Y′. U minusu prevagne negativan tlačni rad, a visoki dio prima preko niskih modova. | U | Za minus je Y < 0 < Y visokih modova kratko nakon nule. **DOKAZANO lokalno**, nastavak **OTVORENO** |
| Uparene faze i suprotna brzina | Početna proizvodnja ±1/8 uz iste kvadratne spektralne podatke. U negativnoj grani prvo se vrati rast Z, zatim pojas postane donor i ponovno primatelj. | U | Skalarno zatvaranje opovrgnuto **EGZAKTNO**. Redoslijed **NUMERIČKI**. Dvije negativne kontrole su translacije. Nastavak **OTVORENO** |
| NEMESIS blizu dvostruke nule | Ravnoteža rastezanja, tlaka i viskoznih članova dopušta puni obrat bez promjene donora. | U za neograničen niz | **DOKAZANO** za lokalnu obitelj. Prva konkretna prognoza **FAIL**, druga potvrđena u prozoru. Nastavak **OTVORENO** |

## Što zaista kasni

Za smicanje uzimamo u₀ = (sin y + ε cos z, ε sin z, cos x + ε cos y). Slijede prvi prijelazi iz plusa u minus u Galerkinovu pokusu 48³. Prazno vrijeme znači da nije opaženo do kraja prozora. MAC i Galerkin su odvojene diskretizacije.

| ε | F₁ ↓ | Y₁ ↓ | Y′ ↓ | Y′ ↓ nakon F₁ ↓ | Povrat F₁ u plus | Y(5,2) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 3,5012 | 3,6944 | 3,8048 | 0,3036 | — | +0,5039 |
| 0,06 | 3,5090 | 3,7093 | 3,8391 | 0,3301 | — | +0,5060 |
| 0,12 | 3,5274 | 3,7366 | 3,9253 | 0,3979 | — | +0,5117 |
| 0,24 | 3,5514 | 3,7198 | 4,0973 | 0,5459 | 5,1986 | +0,5144 |

Pri ε = 0,24 povrat kinetičkog dotoka još nije vratio pojasnu enstrofiju u rast. Pri t = 5,2 ona i dalje pada. Na 64³ uz manji korak dobiven je povrat F₁ oko 5,1975 uz rep 1,24 %. U Taylor–Greenu na 64³ Y′ se okreće oko 4,648, a Y(6) iznosi +0,01147. U oba slučaja daljnji redoslijed ostaje neodređen.

### Dva zaključana pokušaja oko dvostruke nule

- **FAIL.** Za s = −0,7 i ν = 0,007945 predviđen je drugi prijelaz Y do 0,04. Pri 0,04 je još +0,00010267 na 48³. Pojavio se samo prvi prijelaz Y i kasniji maksimum Y. Izvorni prozor ostaje sačuvan.
- **NUMERIČKI POTVRĐENO.** Za s = −0,706 i ν = 0,007905729 do 0,01 dobiveni su redom rast od približno 0,000864, prvi prihvaćeni uzorak iznad Z₀ u 0,0019, usporavanje oko 0,003096 i novi pad od 0,005384. Maksimalni višak iznad Z₀ je oko 1,70 × 10⁻⁸. Na svim kontrolama F₁ ostaje pozitivan. [Dokaz postojanja obitelji](DOKAZ.md) ne koristi tu sitnu numeričku razliku.

## Što još treba dokazati

Rad svakog fiksnog konačnog pojasa ima konačnu apsolutnu akciju. Čak se i za pomični rez reda Z na potenciju 2/5 rad s barem jednim niskim faktorom te promjena samog reza mogu zasebno ograničiti. Kritičan ostaje **potpisani izvod visokog vlastitog rada umanjen za promjenu ukupne disipacije**, samo dok je taj vlastiti rad veći od ukupne disipacije. Visoki dio se i tada razvija pod punim tlakom i miješanim interakcijama cijelog polja.

Za hipotetske prve dosege 2ⁿ Z₀ izveden je [nužan sumacijski test](POVRATCI.md). Već jednolika gornja ograda tog integrala reda n² na neograničenom podnizu isključila bi konačni slom. Takva ograda za proizvoljno početno polje ostaje otvorena.
