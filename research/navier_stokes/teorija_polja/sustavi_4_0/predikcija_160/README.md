# DRNAS 4.1.2 · Koja faza mijenja prognozu?

**FIELD-PRED160 · 29. 12. 2026. · istraživački dodatak**

[Rukopis, 14 stranica](predikcija.pdf) · [LaTeX](predikcija.tex) · [Protokol prije lokalne evolucije](PROTOKOL.md) · [Kontrola zaokruživanja](ROUNDING.md) · [Manifest](manifest.json)

Polazimo od pune nestlačive 3DNS bez vanjske sile na torusu perioda 2π. Sve norme koriste prostorne sredine. Z = ‖∇u‖² je puna enstrofija, Y = Z′. Izvorni MAC zapis koristi polovicu diskretne enstrofije. Zaštićenih ¾D₃ ostaje u cijelosti netaknuto. Arhiv je bio poznat prije pokusa. Izračun prediktora koraka 574 iz stanja 573 koristi samo početno polje i trajanje koraka.

## 1. Minimalno stanje ovisi o nosaču

Na konačnom nosaču s poznatom sredinom, puni tenzori korelacija do reda r određuju polje do translacije upravo kada cjelobrojne relacije valnih vektora duljine do r generiraju cijelu rešetku relacija. Na izvornom paru NEMESIS nedostaje kut θ od k₁+k₂+k₃−k₄ = 0. Vrijedi Z″(0) = 4425750980653/754654231800 + 9 cos θ. Za Z″ je uz niže redove dovoljno znati jednu kontrakciju četvrtog reda, Q₄ = 2(‖Sω‖²−⟨ω,(∇²p)ω⟩).

Novi egzaktni par ima iste korelacije do četvrtog reda, isti spektar tlaka, Z′ = 0 i Z″ ≈ 25,003642. Razlikuju se Z‴ ≈ +3,634062 i −3,640448. Obje enstrofije na početku rastu. U novom paru prva relacija koja vidi fazu ima duljinu pet. Na gustom nosaču svih pet MIX160 polja nakon rekonstrukcije dostatne su odabrane komponente drugog i trećeg reda. Najveća relativna pogreška povrata u L² je 3,48·10⁻¹⁵. Mali produkti i gubitak povezanosti pod pragom ograničavaju otpornost na šum.

[Egzaktne konvolucije](quartets.py) · [Racionalne vrijednosti i broj provjera](results/phase.json) · [Povrat stanja](reconstruct.py) · [Pragovi](results/reconstruction.json)

## 2. Prognoza iz MIX160

[Izvorni arhiv](https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798010715193-160x3-1798011006219.zip) · [Provjereni SHA-256 i svih pet vremena](results/source.json) · [Rastav polja 573](results/field573_52.json) · [Rastav polja 574](results/field574_52.json)

Za ν = 0,004, K = 52 i h ≈ 0,002610463445 na početku je Q₄ = +46,95249, a zbroj preostalih članova −55,19440. Dobivamo Z″ = −8,24191 i Z‴ = −2,59712. Promjena tlačne kontrakcije je +6,36330 iz polja tlaka i −14,71186 iz vrtložnosti. Za par (−2,−2,1) i (1,−2,1) u modu (−1,−4,2) predviđeni je kut 0,02472546 rad, izmjereni 0,02472466 rad.

| Metoda ili zapis | Y na kraju |
|---|---:|
| Kontrola bez Q₄ | 7,13737463 |
| Početni Y + h Z″ | 7,25994239 |
| Pomoćna kubična putanja | 7,25993557 |
| Lokalni RK4, K = 112, dva podkoraka | 7,25993562 |
| Kontinuumski izlaz na rekonstruiranoj snimci 574 | 7,26424486 |
| Izvorni diskretni operator MAC na 574 | 7,07887418 |

**Ograda pune PDE.** Na izvornom egzaktnom paru racionalni račun daje suprotne predznake Y za 0 < t ≤ 0,0003. Za interpolant snimke 573 račun s kontrolom pogreške DFT-a daje Y(0) ∈ [7,28145, 7,28147] i Y(h) ∈ [7,259765, 7,260105] pod [navedenim aritmetičkim pretpostavkama](ROUNDING.md). Pogreška predviđene vrijednosti 7,25994239 manja je od 0,000178. Ograda se izvodi iz reziduala pune jednadžbe do 2K i stabilnosti perturbacije. Potrebna je vanjska revizija računalnog argumenta.

**Razlika prema arhivu.** Lokalni H² prolazi prag 10⁻⁶ tek na finim rezovima. Usporedba s rekonstruiranim MAC krajem daje 0,00534742 i pada. Razlika izlaza prema linearnoj prognozi je +0,00430247. Najveći član +0,00462484 dolazi od razlike tangenti unutar reza. Na izvornom MAC operatoru linearna greška je +0,00000383. Za t ≈ 2,91 nema punog polja.

[Povratna veza](feedback.py) · [MAC i četiri doprinosa odstupanju](results/mac.json) · [RK4 i neuspjesi](results/rk_tests.json) · [Rezidual](defect.py) · [Neovisni DFT](validate.py) · [Izmjereni ulazi](results/validated_inputs.json) · [Racionalne ograde](results/certificate.json)

## 3. Što se prenosi između rekorda

Tek nakon lokalnog pokusa razmatramo cijenu nelinearne reakcije ∫‖N‖² dt. Fizički gubitak kinetičke energije je ν∫Z dt. Toplinski zapis daje naslijeđeni dio, obnovu i potpisanu interferenciju. Ograda preko amplituda, polarizacija i zatvorenih faza vrijedi i nakon minimizacije po brzinama translacije. Druga ograda koristi duljinu krivulje na jediničnoj sferi prostora brzina. Za isti interval uzimamo maksimum, a zatim zbrajamo po disjunktnim intervalima.

Na MIX160 nema dviju punih snimki uzastopnih točnih dvostrukih rekorda. Na kratkom 573→574 izmjeren je pomak zatvorene četveromodne faze 0,00241957 rad. Za cijelu etapu koristimo [ranije prihvaćeno udvostručenje N320/N352](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-accepted-first-doubling-52281715495). Tri diskretizacije opisuju **jednu** etapu. Prijenosi se računaju na spremljenim Galerkinovim stanjima. Usporedba s punom tangentom i rezidual izostavljenih modova nalaze se u [prethodnom zapisu](../integracija/results/transition.json).

Na kraju etape 32,5994 % energije i 59,6741 % enstrofije leži izvan početnog nosača. Dva para modova mijenjaju uloge između uzoraka pri t = 0,055 i 0,060. Granica izvedena iz dvaju krajeva daje 1528,97. Na 14 dijelova iste etape ona daje 1817,30 prema Simpsonovoj procjeni 1819,68. Te vrijednosti su numeričke. Gornja ograda kumulativne cijene, postojanje beskonačnog niza rekorda i opća regularnost ostaju otvoreni.

[Prijelaz](passage.py) · [MIX160](results/mobility.json) · [Udvostručenje](results/doubling.json) · [Donori i provjera toplinskog minimuma](results/donors.json) · [Izvod 4.1.1](../activation_audit/phase_feedback/HEAT_MINIMUM_PHYSICAL_GAP.md) · [Brze etape na R³](../activation_audit/phase_feedback/REVERSE_HEAT_FAST_GAP.md)

## Ponovljivost

U cjelovitom repozitoriju pokrenuti iz ove mape. Za brzu provjeru već spremljenih rezultata nisu potrebni veliki arhivi.

~~~
./reproduce.sh check
~~~

Puna reprodukcija iznova izrađuje tablice. Izvesti u radnoj kopiji. Sve faze koriste istu privremenu mapu. Skripta preuzima četiri arhiva u WORK ako ih ondje nema i provjerava SHA-256 prije očitanja polja.

~~~
export WORK=$(mktemp -d)
./reproduce.sh all
./build.sh
~~~

Mogu se pozvati pojedinačno redom phase, fields, predictor, validate, passage i check. Provjera validate gradi zaseban C++ DFT. Ponovljena izrada ovisi o platformi u zadnjim bitovima. Za test je korišten Linux, Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, g++ s C++17 i OpenMP. Za grafove i rukopis korišteni su Matplotlib 3.10.8 i pdfLaTeX. Račun je izveden u okruženju sa 16 GiB RAM-a. Za usporedbe su potrebni susjedni direktoriji integracija, activation_audit i evidence iz repozitorija.

Ovaj ciklus uključuje lokalne integracije, provjeru [neovisnog MAC rastava 4.1](../activation_audit/phase_feedback/README.md) te nove egzaktne i numeričke testove. Nova nativna kampanja nije pokrenuta. Rezultati su istraživački. Nema prijenosa u dokaznu memoriju.
