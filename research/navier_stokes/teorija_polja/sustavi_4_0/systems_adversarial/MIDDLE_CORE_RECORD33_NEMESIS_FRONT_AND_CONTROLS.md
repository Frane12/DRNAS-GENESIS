# NEMESIS — (33), bliska ravnoteža, obje grane i egzaktni kontratest

[Analitički rezultat](MIDDLE_CORE_PRESSURE_RENEWAL_JOINT_MIN_AND_OVERLAP.md) · [Podaci i SHA](pressure_triad/record33_front_control_results.json) · [Reproducer](pressure_triad/record33_front_control.py) · ulazni main 43b0a7f5. **NUMERIC_FINITE_PREFIX**, ne dokaz asimptotske klase, ne potvrda kontinuirane putanje.

## 1. Stvarne spremljene putanje, bez izmišljene zamjenske veličine za W

NEMESIS je neovisno obradio svih 15 dovršenih rekorda A/B/C/half/shift iz pressure_triad. Koristimo stvarne prve dosege iz pripadnog JSON-a i Hermiteovu interpolaciju Z,Z' u arhiviranom vremenu. $m_j=\int_{t_j}^{t_{j+1}} Z$ je integral kubičnog interpolanta, ne intervalno certificirani PDE integral. Za C, ν=.0008:

| j | R_j | m_j | X_j | PPP−Dp | old/P |
|---:|---:|---:|---:|---:|---:|
|0|2.562603|3.13431855|1.56875276e10|−1.7170e−8|.999998335|
|1|5.125206|5.19747291|5.20275769e10|−9.0949e−7|.999991194|
|2|10.250412|14.71301893|2.94559582e11|−2.5700e−5|.999975004|

Kontrole A/B/half/shift reproduciraju isti rast X (pun broj u JSON-u). Svih 15 PPP−Dp je negativno, iako ukupni Y na svakom potpunom rekordu integrira na približno jedan. Raniji kontratest starog donora, negativni rezultati i FAIL rezolucije nisu uklonjeni. PPP nije X_* potpisani izvor iz (33), Dp u ovom arhivu nije opći \nu A. Budući da nedostaju $\|S_*(s)\|_2^2$, cijele norme G_B,A_B i potpuna σ-obnova na istim rekordima, $\widehat p_j,\widehat H_j,\chi_j,W_j$ za ove putanje su **NA, ne računamo ih iz proxyja**. Odvojeni cycles.json daje χ≈.0182304 na drugom testu i ne spajamo ga s ovim rekordima. X u 15 konačnih zapisa je velik; to samo po sebi nije dokaz neograničenog X u grani B.

## 2. Stvarna fronta i bliska viskozna ravnoteža (40)

Za C i half uzimamo **ukupni** $\nu A$ iz theta/<lane>.csv (D i Dp = D'). Koristimo sve realne korijene Y interpolanta i prijelaze prethodnog rekorda, ne brojimo pozitivni povrat ispod prethodnog maksimuma kao novi rast. Dijelimo i na korijenima $Y-\varepsilon D$, $Y-\eta R_j^3/\nu^3$; integral je potpisana razlika interpoliranih Z na točno tim presjecima.

C ukupni frontni rad (=1): [1.0000000000002274, .9999999999998714, 1.0000000000000058]. Prvi rekord ima ukupni pozitivni rad 1.0000083959652033 i negativni 8.39596497617e−6; stvarna fronta ne počinje na prvom Y=0, nego pri povratku na prethodni maksimum t≈.0052478420.

| C rekord | y(0<Y≤.01νA) | y(0<Y≤.1νA) | y(0<Y≤νA) | max ν³Y/R³ |
|---:|---:|---:|---:|---:|
|0|0|0|2.4445381e−9|1.6818600e−10|
|1|0|0|0|3.4476002e−11|
|2|0|0|0|5.4320471e−12|

Half reproducira iste udjele. Maksimalna razlika normaliziranih brzina rasta ≤3.64e−19. Za η=10⁻¹⁰ visokobrzinski rast je .655971255431 u j0, nula u j1,j2; za η=10⁻¹² je .999974665326,1,1. Pragovi .01,.1,1 daju nula visokobrzinskog rada. To je konkretan razlog zašto pragovi u analitičkoj A ovise o stvarnom X-bound, ne univerzalni broj. Vremenski korijeni nisu certificirani između stvarnih točaka; status NUMERIC.

## 3. Kontrolirani konačni primjer umjerenijeg X, bez tlaka

Na torusu s prostornim srednjakom ν=1, puna 2D3C posebna 3DNS konfiguracija
$$
 u=(50e^{-t}\sin y,0,50\operatorname{Im}[e^{ix}\sum_n a_n(t)e^{iny}]),
 \quad a_0(0)=1,\ a_{n\ne0}(0)=0
$$
ima konstantan stvarni tlak i točnu redukciju $a_n'=-25e^{-t}(a_{n-1}-a_{n+1})-(1+n^2)a_n$. Nije proizvoljan forsiran model: treća komponenta pasivno se prenosi i difundira u toj punoj NS klasi. NEMESIS i neovisni roditeljski JS ponovili su RK4 za |n|≤N, s točnim derivatama dijagnostika iz RHS i Hermiteovim prvim dosegom:

|N|dt|prvi 2R (R=1250)|m|X|uzorkovani vrh Z|Z(.2)|
|--:|--:|--:|--:|--:|--:|--:|
|16|.001|.05081749105|87.01870799|108773.384988|3060.15489786|771.506663|
|24|.0005|.05081748940|87.01870501|108773.381264|3060.15492095|771.506587|
|32|.00025|.05081748930|87.01870483|108773.381035|3060.15492213|771.506582|

N32: pozitivan povrat 1.00160690149, negativni .00160690149, novi front 1.0000000000000007. Udjeli za ε=.01,.1,1 su [0,0,.00009601844549852]. Maksimalna brzina ν³Y/R³=1.85217225e−5, minimalna na fronti 1.26053361e−6. U ovoj kontroli nema drugog udvostručenja do .2. Tlak i tlakovo polje B egzaktno su nula pa je p̂=χ=V=0. Ne dobivamo kontradikciju s (33): stara zamjena (25) na ovoj konačnoj etapi nije mala. Ovo nije dokaz jedne asimptotske A ili B klase, samo regulatoran kontrolirani numerički test na daleko manjem X od arhiva.

## 4. Stari egzaktni 20-rekordni kontratest zadržan

Za točan torusni model iz [countertest20_blocks.py](donor_reuse/countertest20_blocks.py), parametri m=256, δ=10⁻¹⁴, fizičko vrijeme do 16 i ν=3.90625e−17, tlak je nula. Sveukupno 20 udvostručenja je egzaktno potvrđeno prethodnim racionalnim računom. Zadržani tlakovo polje i svi izvori p̂=χ=V=0. Stvarni integrali m_j nisu numerički izmišljeni: iz jednadžbe smicanja Y≤256Z i Z≤2R_j do prvog dosezanja dobivamo
$$
R_j/256 \le m_j\le32R_j,\qquad
R_j^2/(256\nu^3)\le X_j\le32R_j^2/\nu^3.
$$
R₀=32768.5; X₀ u [7.03709e55,5.76478e59], X₁₉ u [1.93434e67,1.58461e71]. Time ne pada (52)–(54), koje vrijede na kasnom repu **hipotetske singularne** povijesti uz male pogreške (25), a ne za svaki konačan rekord. Ovaj primjer opovrgava svaki neovisni univerzalni pozitivan manjak na proizvoljnom konačnom bloku. U R³ je raniji konačni kontratest promjenjivih početnih podataka zadržan; periodički koeficijenti nisu prebačeni u R³ konstante.

**Status:** NEMESIS potvrđuje numeričke provjere i čuva sve kontratestove; nema numeričke potvrde beskonačne A/B klase ni univerzalne (33). ¾D₃ netaknuto.
