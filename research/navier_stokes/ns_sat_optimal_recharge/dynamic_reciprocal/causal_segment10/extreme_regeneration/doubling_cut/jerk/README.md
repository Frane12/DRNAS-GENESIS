# Povrat iz trzaja na prvom udvostručenju

[Izvod i novi rezultat na ℝ³](RECHARGE.md) · [Četiri identiteta](../JERK_FEEDBACK.md) · [Svi rezovi](prefixes.csv) · [Razlike kontrola](controls.csv) · [Graf](recharge.png)

**Na završnom rezu $T=0.06079715862989426$ zajednički povrat iz (R1) iznosi +5.120075, a negativni kvadrat −6.220947.** Sam član s J iznosi +5.867528. To je 94.32 % iznosa kvadrata. Zajedno s konvekcijom, rubom i oba učinka pomičnog praga omjer je 82.30 %. To su uzorkovane periodičke vrijednosti. Asimptotska tvrdnja iz [izvoda](RECHARGE.md) odnosi se na neograničene rekorde na $\mathbb R^3$.

![Potpisani računi na istim vremenima](recharge.png)

## Materijalni ostatak

Glavni račun koristi N320, n = 480 i Simpsona. Na svakom pozitivnom spremljenom rezu $\Gamma$ je negativna po sve tri provjere iz JF2, $G_t$ i pohrane. Najveći uzorkovani završni rub je **+0.442244 na T = 0.025**. Na posljednja tri presjeka nema aktivnih točaka za F, pa je rub nula. Njegovo ispuštanje na ranijem rezu 0.025 pomaknulo bi tamošnji rezultat JF2 za −0.442244. Nema certifikata supremuma između uzoraka.

| T | $W_0 A_F$ | $\mathcal P$ | $-\mathcal Q$ | $\Gamma$ iz JF2 | $\Gamma$ iz $G_t$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 0 | 0 |
| 0.015 | +0.321595 | +1.013147 | −1.168022 | −0.154876 | −0.156912 |
| 0.025 | +0.442244 | +2.313834 | −2.756287 | −0.442453 | −0.442364 |
| 0.030 | +0.396551 | +2.984687 | −3.604013 | −0.619326 | −0.622608 |
| 0.045 | +0.170226 | +4.634843 | −5.673467 | −1.038624 | −1.049269 |
| 0.055 | +0.032491 | +5.079221 | −6.187629 | −1.108409 | −1.115219 |
| završetak | 0 | +5.120075 | −6.220947 | −1.100872 | −1.116527 |

Rub je sadržan u $\mathcal P$. Na završetku je
$$
 \mathcal P=0+5.86752839+0.00138178+0.94174019-1.69057560,
 \qquad \mathcal D-P_m=+6.37188\cdot10^{-8}.
$$
Redoslijed odgovara rubu, trzaju, konvekciji, $M_{\rm time}$ i pomaku $-v_F$. Početni rub u alternativnoj formuli iznosi +0.01343069 uz suprotan predznak vremenskog kvadrata.

| Završni račun | 480 Simpson | 480 trapezi | 432 Simpson | 432 trapezi |
|---|---:|---:|---:|---:|
| JF2 | −1.100872 | −1.097182 | −1.110985 | −1.106779 |
| Iz $G_t$ | −1.116527 | −1.114159 | −1.116641 | −1.114261 |
| $I_R$ preko izvorne gustoće | −1.116512 | −1.114156 | −1.116551 | −1.114187 |
| Pohrana s memorijom | −1.116530 | −1.117889 | −1.116529 | −1.117888 |

Defekt JF2 prema $G_t$ je **+0.01565534** u glavnom računu. Promjena kvadrature na 432 pomiče ga na +0.00565647. Integralni defekt JF1 na završetku je +0.595456, a alternativna JF2 s početnim rubom daje −1.130553. Njihova razlika odgovara $W_0(T)$ puta defekt JF1. (R5) daje −1.100981. Izravni račun $G_t$ odstupa od entropije za +0.00000291. Račun iz punog prostornog tenzora daje −1.115563. Sve su to usporedbe istog rada.

Najveća relativna razlika za gradijent vremenske derivacije tlaka na glavnoj mreži je $9.75\cdot10^{-15}$ zaokruženo prema gore. Za $Q_r$ u $t=0.030$ glavni račun daje 5735.78621, a n = 432 daje 5681.76227. Na četiri kontrolna vremena maksimalna apsolutna promjena $Q_r$ uz pola koraka iznosi $1.36\cdot10^{-9}$ ili manje, a uz N352 najviše $6.74\cdot10^{-7}$. Točnost Poissonova testa ne prenosi se automatski na kvadraturu oštrih maski.

## Toplinski rad istog prefiksa

Vrijednosti su u jedinicama $10^{-38}\nu^2$ na kraju udvostručenja. Množitelj proizlazi iz $\nu^4/Z^3$ u periodičkoj normalizaciji.

| Član | Simpson | Trapezi |
|---|---:|---:|
| Početni rub JF4 | +0.028547 | +0.028515 |
| Gramov član | +3.635172 | +3.619280 |
| Povratna sila ukupno | −0.539554 | −0.542020 |
| Od toga s $Y_0$ | −0.715430 | −0.715632 |
| Od toga s $Y-Y_0$ | +0.175876 | +0.173612 |
| Zbroj JF4 | +3.124166 | +3.105775 |
| Integral Q iz (18) | +3.128459 | +3.161531 |
| Izravno iz $a-a_{\rm in}$ | +3.127299 | +3.133709 |
| Miješani dio iz polja | −0.686854 | −0.686149 |
| Novi kvadrat iz polja | +3.814153 | +3.819858 |

**Ukupni negativni predznak dolazi iz sparivanja s početnim poljem.** U drugom retku (R6) povrat s $Y-Y_0$ ovdje povećava Gramov član. Dva podretka povratne sile uključena su u ukupni povrat. Zadnja dva retka alternativno rastavljaju izravni rezultat. Po Simpsonu JF4 odstupa od izravnog rezultata za −0.1002 %, po trapezima za −0.8914 %. Kod JF3 na završnom t razlika prirasta Q i integrala njegove derivacije iznosi približno −377 po Simpsonu i −46483 po trapezima uz izmjereni prirast +4949948 u izvornim Fourierovim jedinicama. Zbroj iz (R6) ovisi o vremenskoj kvadraturi i nema certifikata pogreške.

## Što je izmjereno

Na [prihvaćenom periodičkom prefiksu](../PROTOCOL.md) uzeti su isti prag F, pomak b, $\nu=10^{-8}$ i prostorne sredine iz prethodnog [računa](../NEMESIS.md). U svakom uzorku vrijedi $Z=M$ do zadane tolerancije i $Z'>0$. Tada $\Gamma=I_R$, $F=\bar F$. U ovoj arhivi nema presjeka s $Z<M$. Usporedba s rezom usred pada u [izvodu](RECHARGE.md) je analitička.

Za N320 račun je ponovljen na svih 15 spremljenih vremena za n = 480 i 432. Za N320 s pola koraka i N352 ponovljen je na zajedničkom n = 480 u $t=0.015,0.030,0.045,0.055$. Te su kontrole lokalne. Nije integrirana nova putanja. Arhivski SHA-256 i identifikator svakog polja provjeravaju se prije izračuna.

- [measure.py](measure.py) koristi $v=-\mathbb P G-\nu Lu$, puni $G_t=DG(u)[v]$, $J=-\mathbb P G_t-\nu Lv$. Računa $-\nabla p_t=(I-\mathbb P)G_t$ i neovisno $-\Delta p_t=2\operatorname{tr}(\nabla v\nabla u)$. Stupac `pressure_error` je relativna $L^2$ pogreška gradijenta. Za $\langle J,V_F\rangle$ glavni račun koristi $-\langle DG(u)[J],\phi\rangle$, a `int_JV_weak` koristi prostornu derivaciju testa. Posebno je vraćena konvekcija $-2C_v$.
- Fourierova rešetka ima oblik $(n/3,n/4,n/2)$ na dopuštenoj podrešetki. Vrijedi $n>4\max |k_i|$. Time je kvadratni donor razlučen, a kubični produkt u toplinskom sparivanju s izvornim u nema preklapanja na njegovu nosaču. Član $\|B\|^2$ uključuje cijeli kvadratni donor. Viši modovi vremenskih derivacija, oštri prostorni pragovi i nelinearni testovi na kolokacijskoj mreži i dalje mogu imati pogrešku. Puna NS tangenta iz polja može se razlikovati od derivacije arhiviranog Galerkinova rješenja.
- [check.py](check.py) koristi i prethodne retke iz [480](../N320-primary-480.json) i [432](../N320-primary-432.json). Stupci `A_mat` i `A_tens` sadrže $q_F-D_r-D_a$ iz materijalne jednadžbe i iz punog tenzora. `I_R` uključuje m. `Gamma_direct` koristi $G_t$, `Gamma_storage` oba entropijska ruba i memoriju. `Gamma_JF2` i `Gamma_initial` koriste redom završni i početni rub. `Gamma_joint` koristi (R5) s trapezima za $\int W_0 h_F\,dF'$ i naznačenim pravilom za dt. Reziduali `A_defect`, `JF2_error`, `JF3_error`, `W_error` znače $A(T)-A(0)-\int A'$, JF2 minus izravni račun, $Q(t,t)-Q(0,t)-\int_0^t(\|B\|^2+\langle C,Y\rangle)ds$ i JF4 minus izravni račun. U `frozen*` test je stalno $\phi(0)$.
- Svaki integral do T koristi samo čvorove do T. Simpson i trapezi koriste stvarna vremena uključujući skraćene završne korake. U `pairs` su za $s\le t$ redom $Q(s,t),\|B\|^2,\langle C,Y\rangle,\langle C,Y_0\rangle$. Prvi je uspoređen s [lag.json](../lag.json). Vanjska mjera je $(Z'/Z)dt$. Svi kumulativni toplinski iznosi prikazani su podijeljeni s $\nu^2$. Nisu pribrojeni materijalnom radu.

## Rubna provjera odvojena od DNS-a

[jump.py](jump.py) provjerava samo lančano pravilo za zadane funkcije $G(t),F(t)$ s padom, povratkom i skokom $F'(1+)-F'(1-)=1$. Rezovi su 0.25, 0.75, 1 i 1.15. Najveći apsolutni rezidual za JF2 i obje konvencije (R5) manji je od $3\cdot10^{-16}$. Na rezu 1, uz desnu stopu bez atoma, desna minus lijeva strana iznosi −0.273316391829. To provjerava predznak u (R5). Funkcije u ovom testu nisu NS podaci.

## Ponavljanje

U ovoj mapi uz Python 3.12, NumPy 2.3.5, SciPy 1.17.0 i Matplotlib 3.10.8 pokrenuti

~~~bash
python jump.py
python check.py
python plot.py
~~~

Za ponovno računanje iz [izvornih arhiva](../../../NEMESIS_REFINED_FIRST_DOUBLING_PUBLIC_RELEASE.md) spremiti ZIP datoteke pod imenima `N320-primary.zip`, `N320-half.zip` i `N352-spatial.zip` te prije gornjih naredbi pokrenuti `python measure.py /put/do/arhiva`. Usporedba se odnosi na jedno sporo udvostručenje. Strogi prostorni integralni uvjet iz [prethodnog audita](../../combined_audit/README.md) ostaje otvoren.
