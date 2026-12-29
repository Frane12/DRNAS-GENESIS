# NEMESIS • jedan razlučeni prvi doseg

[Protokol prije obrade](PROTOCOL.md) · [Puna tablica](report.json) · [Stope](rates.csv) · [Analitičke oznake](CORE.md)

**Opseg.** U pregledanoj arhivi najdulji prihvaćeni niz uzastopnih dovršenih etapa s kontrolama i potrebnim punim poljima od istog početka ima samo **jedno udvostručenje**, $X=1\to2$. Koristimo [izvorni prolaz](../../NEMESIS_REFINED_FIRST_DOUBLING_STRICT_MATCHED.md) iz [javne objave](../../NEMESIS_REFINED_FIRST_DOUBLING_PUBLIC_RELEASE.md). Pilot do 0,065 [pao je na prostornoj kontroli](../../LOGARITHMIC_RSHARP_FIRST_RECORD_REPORT.md). [Ostali pregledani nizovi](../combined_audit/README.md) uključuju nepotpune N384 i lokalne kontrole do 0,08935, bez prihvaćenog drugog dosega $4Z_0$. Nisu spajani. Rezultati se odnose na periodički Galerkinov račun s prostornim sredinama.

Zadano je $K=10^{29}$, $\nu=10^{-8}$, $Z_0=1348.250064$, $U_0=100.010016$, $b=206.47816435042228$, $b_1=b_2=b/4$. Svi ZIP identifikatori i svih 45 SHA-256 oznaka koeficijenata provjereni su prije izračuna. Najmanji izmjereni $\|\mathbb QG\|_2$ u primarnom nizu je 115.21489. Izračunata su sva tri prostorna smjera. Na svim čvorovima je $Z=M$ do zadane tolerancije i $Z'>0$, pa $\bar F=F$, $\bar F'=F'$ i
$$
 \mathscr K=l_F(e\cdot R-3N/4)-F'(g-F)_+/(b+F).
$$
Za m koristimo upravo točkasti pozitivni dio te gustoće prije prostornog usrednjavanja, a ne pozitivni dio integralnog rada. [fields.py](fields.py) prekida postupak ako se pretpostavka kontakta ne ispuni. Za novu putanju s padovima treba uključiti puni sloj iz (1).

## 1. Prijelaz i satovi

| Putanja | $t_0$ | $t_1$ | Nativni zapisi | $B_0$ | Puni sat |
|---|---:|---:|---:|---:|---:|
| N320 | 0 | 0.06079715862989426 | 1740 | 2.0127552673278224e29 | 2.0127552673278224e29 |
| N320 pola koraka | 0 | 0.06079715862989419 | 3479 | 2.0127552673275487e29 | 2.0127552673275487e29 |
| N352 | 0 | 0.06079715862989426 | 1740 | 2.0127552673278228e29 | 2.0127552673278228e29 |

Primarni interval prvog prijelaza je $[0.06079715862154961,0.06079715862989426]$. Desni kraj prekoračuje $2Z_0$ za oko $3.7362\cdot10^{-7}$. Nativne vrijednosti Z strogo rastu. Sat izvan rekorda i njegov rad su nula **po uzorkovanoj maski**. To nije intervalno isključenje skrivenog pada. Simpsonov puni sat na 15 polja je $2.0127777700952213\cdot10^{29}$, na 438 čvorova s tangentama $2.0127552673898106\cdot10^{29}$, a trapezi na nativnim koracima daju $2.012755549153224\cdot10^{29}$.

U sve tri kontrole je $N_K(t_1)=0$ za unaprijed odabrani K. Na primarnoj putanji 438 punih tangenti daje $\int d\,d\tau=0.3465735903489345$ i raspon $d\in[4.93548\cdot10^{-32},2.25160\cdot10^{-30}]$. Prag $\log(2)/B_0=3.44377\cdot10^{-30}$ obuhvaća sve te čvorove i svih 15 punih polja. Nema miješanih intervala po toj maski. Stoga je na uzorkovanim čvorovima u $L_0$ sav sat i sav neto rad iz tablice. Ne postoji drugo razdoblje s kojim bi se taj udio mogao usporediti. Nasuprot tome $r=p_*/a$ na punim poljima ide od $6.27\cdot10^5$ do $2.96\cdot10^7$. **Nijedno od tih polja ne daje relativnu ravnotežu** $|r-1|\le1/2$. Mali apsolutni d ovdje prati iznimno mali a.

## 2. Završno sparivanje i stvarni unos

Na izvornoj Fourierovoj rešetki koristimo koeficijente s normalizacijom unaprijed i dvostruku težinu za pozitivnu zadnju frekvenciju. Za projicirani izvor u (6) uzimamo koeficijente stvarnog $\mathbb PG$ na nosaču završnog polja. Na N320 dobivamo

| Veličina | Vrijednost |
|---|---:|
| $\|\nabla o_0\|_2^2$ | 1348.250040525 |
| $\|\nabla f_0\|_2^2$ | 2543.630527961 |
| $2\langle\nabla o_0,\nabla f_0\rangle$ | −1195.380440112 |
| Zbroj, $Z(t_1)$ | 2696.500128374 |
| Nužna donja ograda iz (6) | 15.209310965 |
| Ulaz iz krajnjih polja | 37.473934332660 |
| Ulaz iz 15 čvorova, Simpson | 37.473890186270 |
| Ulaz iz 15 čvorova, trapezi | 37.425306246059 |

Razlika Simpsonova integrala prema krajevima iznosi $-4.41464\cdot10^{-5}$. Primarno polje ima **negativan** miješani član i velik pozitivan novi unos. Iz toga se ne može zaključiti učestalost takve obnove.

## 3. Dvije rekonstrukcije do istog reza i treći prostorni test

Sljedeće vrijednosti odnose se na cijelu etapu na N320, n = 480. Simpson se računa na stvarnim vremenima, uz zadnja dva kraća koraka.

| Član | Vrijednost |
|---|---:|
| $\int wq_F$ iz punog tenzora | +0.575012433364 |
| $-\int wv_F$ | −1.690575601594 |
| $-3\int wD_{a,F}/4$ | −1.53937191505e−8 |
| $\int w d_F$ | +7.24374585397e−8 |
| $\Delta(wE_F)$ | −1.336718603223 |
| $-\int E_F\,dw$ | +0.220188413967 |
| $\Delta P_m$ | +8.71863407724e−9 |
| **$\Delta\Gamma$ iz pune kontrakcije** | **−1.115563192343** |
| **$\Delta\Gamma$ iz entropije** | **−1.116530125538** |
| Razlika izvor minus entropija | +0.000966933195 |
| $\Delta I_R$ preko materijalne gustoće | −1.116512157741 |
| Materijalni račun minus entropija | +0.000017967797 |

U kontinuumu su sva tri puta jednaka na rekordu. Račun materijalnog izvora koristi tlačni Hessian iz $\nabla\mathbb QG$, deformaciju $-A\mathbb PG$ i miješanu viskoznost iz razlike $\Delta G-A\Delta u-(\nabla\Delta u)u$. U tenzorskom računu koriste se obje projekcije i $2\nu AA^\top$. Račun entropije koristi rub, memoriju, obje disipacije i isti m. Razlike sadrže kvadraturu u vremenu i prostoru te diskretizaciju evolucije. Nemamo strogu ogradu pogreške svakog uzroka. Ovo je $\Gamma$, a ne $J_F$ s dodatnim oduzimanjem niskih i srednjih donora.

| Kontrola | Ulaz (6) po Simpsonu | $\Gamma$ tenzor | $\Gamma$ entropija | Defekt |
|---|---:|---:|---:|---:|
| N320, 480 | 37.473890186270 | −1.115563192343 | −1.116530125538 | +0.000966933195 |
| N320 pola koraka, 480 | 37.473890186273 | −1.115563192344 | −1.116530125538 | +0.000966933194 |
| N352, 480 | 37.473890186270 | −1.115563192301 | −1.116530125538 | +0.000966933237 |
| N320, 432 | 37.473890186270 | −1.117023457695 | −1.116529361820 | −0.000494095875 |

Promjena koraka mijenja tenzorski integral za $-1.13\cdot10^{-12}$, promjena putanje N320 na N352 za $+4.13\cdot10^{-11}$ na zajedničkoj kvadraturi. Promjena samo kvadrature s 480 na 432 pomiče ga za $-0.001460265353$ i mijenja predznak defekta. Simpson minus trapezi je $-0.003833563183$ za tenzor i $+0.001358576977$ za entropiju. Zadržava se [raniji neuspjeh prostornog praga oštrih maski](../combined_audit/README.md). Ove brojke ne certificiraju prostornu konvergenciju.

## 4. Centrirane kontrakcije na istim vremenima

Za pomoćni C iz (11) svi čvorovi leže na grani neovisnoj o trenutnom $Z/Z_0$. Slijedi $\int\mathcal G_C=-1.833275398606$ iz tenzora. U prijenosu (12) treba oduzeti $\int w(E_C-E_F)'=-0.717712214982$ i $\Delta P_m$. Prvi je integral ovdje izračunat razlikom dviju stopa. Neovisna razlika prema rubu s memorijom iznosi $+0.009213602090$.

| Neposredni NB2 | Integral |
|---|---:|
| $(r/(1-k)-1)(D_C-T_C)$ s w | +55.847313400870 |
| Kinetički dio s w | −66.919839269656 |
| Tangencijalni donor s w | +12.933805479361 |
| Pomak s w | −3.743139150249 |
| Zbroj uključujući $\int w d_F$ | −1.881859467237 |

Izvorni NB1 daje −1.871246456857. Razlika tenzor minus NB2 razlaže se na transport +0.029680817999, Laplaceov dio +0.059370561173 i kinetičku projekciju −0.040467310542. Kod izravno računa kontrakcije s $h,L,u$ pa provjerava svaki od triju defekata integriranja po dijelovima. Formula (13) množi njihov ukupan defekt po čvoru s $\beta=(1-k)/r$. Sada je integral −1.833275398973, razlika prema tenzoru $+3.67\cdot10^{-10}$. To je bolja uvjetovanost na istoj mreži. Pri promjeni n s 480 na 432 sam $\int\mathcal G_C$ mijenja se za −0.00899403.

## 5. Dodatna provjera ranijeg unosa iz (18)–(19)

[lag.py](lag.py) koristi isti niz punih polja i novu rešetku n = 360 za kubični produkt. Na nosaču koeficijenata vrijedi $3\max |k_i|<360$, što uklanja preklapanje frekvencija za taj polinom. Za svaki par $s\le t$ u [tablici](lag.json) izravno je izmjereno $Q(s,t)$ solenoidalnim testom iz (18). Za svaki t unutarnja kvadratura završava na tom t, uz trapez na prvom dvočvornom dijelu. Vanjska integrira u vremenu s faktorom $Z'/Z$. U primarnom nizu rezultat je

| $\mathcal W(t_1)/\nu^2$ | Simpson | Trapezi |
|---|---:|---:|
| Iz $\int(a-a_{\rm in})d\ell$ | 3.12729945e−38 | 3.13370874e−38 |
| Iz dvostrukog integrala Q | 3.12845904e−38 | 3.16153098e−38 |
| Razlika | +1.15958633e−41 | +2.78222413e−40 |

Simpsonova relativna razlika prema izravnom računu je oko 0.0371 %. Pola koraka i N352 mijenjaju ugniježđeni integral po Simpsonu za manje od $2\cdot10^{-51}$ na ovim uzorcima. Mala vrijednost proizlazi iz normalizacije $\nu^4/Z^3$ u periodičkom računu. Mjeri se ukupni (18), bez odrezivanja razmaka iz (20). Iz jednog sporog udvostručenja ne određujemo konstante za brze etape na $\mathbb R^3$.

## 6. Ponavljanje

Ponovljeno s Python 3.12.14, NumPy 2.3.5 i SciPy 1.17.0. Iz ove mape pokrenuti

~~~bash
python report.py
python lag.py
python verify.py
~~~

Time se iz priloženih čvorova i [arhiviranih skalara](../combined_audit/samples.csv.gz) ponavljaju zbrojevi, neovisna kvadratura vremenskih momenata, usporedba s [ranijih 45 polja](../combined_audit/common.json), znakovi i 300 algebarskih proba projekcije. Dodatno se provjeravaju tri kubična sparivanja na periodičkom polinomu i 250 sintetskih satova s nepovezanim rekordima. Za ponovnu izgradnju čvorova iz javnih polja koristiti

~~~bash
cache="$(mktemp -d)"
python - "$cache" <<'PY'
import sys, urllib.request
from pathlib import Path
from fields import LANES
prefix="https://github.com/Frane12/DRNAS-GENESIS/releases/download/drnas-accepted-first-doubling-52281715495/refined-first-doubling-"
for lane in LANES:
    urllib.request.urlretrieve(prefix+lane+".zip",Path(sys.argv[1])/(lane+".zip"))
PY
python fields.py "$cache"
python report.py
python lag.py "$cache"
python verify.py
~~~

Izlazi su [N320](N320-primary-480.json), [pola koraka](N320-half-480.json), [N352](N352-spatial-480.json) i [druga kvadratura](N320-primary-432.json). Rutina je specifična za ovaj arhiv i ne pretpostavlja da je buduća etapa monotona.
