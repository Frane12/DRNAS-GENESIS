# CORE i NEMESIS · ponovljive provjere tlačne obnove

[Izvod](../MIDDLE_CORE_PRESSURE_LOG_JOINT_WORK_AUDIT.md) · [Plan zaključen prije pokusa](PLAN.md) · [SHA-256 i usporedbe](audit.json).

## Egzaktna provjera

`triad_symbolic.py` provjerava tenzorske identitete za generičku transverzalnu Fourierovu trijadu i svih šest permutacija. `pointwise_symbolic.py` neovisno provjerava kvadratne kontrakcije za opću bezdivergentnu matricu gradijenta. `material_symbolic.py` provjerava sve članove materijalnog izvoda kubičnog polja. `exact_audit.py` simbolički verificira opći kvadrat i racionalni izbor, a zatim dva puna racionalna polja s neodrezanim Fourierovim produktima. Provjerava i obje ortogonalnosti sile, Gramovu projekciju i točnu vrijednost uklonjene mase. `gram_counter.py` pohranjuje točne razlomke za četiri gotovo smična polja. Udio $(\chi-\chi_*)/\chi$ je redom 0.0141260, 0.000143972, 0.00000144000, 0.0000000144000. Analitički $O(\varepsilon^2)$ limes objašnjen je u izvodu. `saddle_symbolic.py` provjerava punu Poissonovu jednadžbu i dva horizontalna momenta 2D3C predloška. `scalar_counter.py` provjerava skalarni kontraprimjer zaključivanju bez PDE informacija. Taj model nije NS polje.

## 12 potpunih rekordnih intervala na četiri kontrole

Numerički primjeri su neforsirani Fourierov Galerkin na torusu, s istim izvornim poljem `theta/evolve.py` i $\nu=0.0008$. Početni podatak je točno rekonstruiran od istih Fourierovih koeficijenata. Rezovi su pravokutni. Tlak i potencijalni dio nisu vanjska sila, nego se računaju iz punog produkta u svakoj dijagnostici.

| Pokus | Maksimalni indeksi x,y,z | Korak | Mreža za norme do $|u|^6$ | Maksimalni puni NS rezidual |
|---|---|---:|---|---:|
| B | 12,40,5 | 0.025 | 32×243×75 | 1.39834e−3 |
| half | 12,40,5 | 0.0125 | 32×243×75 | 1.39834e−3 |
| C | 16,54,7 | 0.0125 | 45×360×100 | 3.48839e−4 |
| shift | 12,40,5 | 0.025 | 32×243×75, pomak 0.37 | 1.39834e−3 |

Na proširenoj mreži svaki je broj točaka veći od šest puta pripadnog najvećeg indeksa. Računaju se pune kubične Fourierove komponente $q$, obje Helmholtzove projekcije, puni kvadratni Poissonov tlak i svi produktni članovi u kvadratu. U vremenu se rješenje integrira na izvornom RK4 koraku, a dijagnostika sprema svakih 0.05. Krajeve prvih dosega daje Hermiteova interpolacija $Z,Z'$ na toj povijesti. Integrali se čuvaju sa svojim stvarnim predznakom na cijelom intervalu. Alternativna Simpsonova kvadratura daje dodatnu kontrolu. Uočeni početni pad $Z$ je uključen. Riječ je o konačnim necertificiranim presjecima, pa se ponašanje između njih ne proglašava dokazanim.

| C, j | $a_j$ | $b_j$ | $c_j$ | $\log[\Phi(t_{j+1})/\Phi(t_j)]$ | potpisani $\int J/(\nu^2R_j)$ |
|---:|---:|---:|---:|---:|---:|
| 0 | −0.01066083 | 0.00339710 | 0.00439400 | −0.01516546 | −0.00346048 |
| 1 | −0.01688719 | 0.00602190 | 0.00691028 | −0.02399358 | +0.61976944 |
| 2 | −0.04658548 | 0.01740374 | 0.01969546 | −0.06684769 | +0.64440590 |

Na sva tri intervala i u sve četiri kontrole $\mathscr J$ je negativan u svim spremljenim presjecima, a kubični interpolant nema nulu. To nije intervalni certifikat između njih. $\Lambda$ je na toj diskretnoj rekonstrukciji prazan. $X_j$ za C redom iznosi približno $1.57\cdot10^{10}$, $5.20\cdot10^{10}$ i $2.95\cdot10^{11}$. Ove vrijednosti ne provjeravaju mogući kasni A režim.

Rastavljanje $q$ daje na 73 spremljena vremena C omjer $\chi_*/\chi$ između 0.71517 i 0.92279. Medijan uklonjenog udjela je 14.29 %. Ove postotke ne prenosimo na druga početna polja niti na beskonačne rekorde. `geometry.py` neovisno ponovno razvija stvarnu brzinu i računa momente u i ω, a $K,B$ uzima iz pune pohranjene kubične analize. Oštra četiri puta proširena mreža dovoljna je za preostale momente četvrtog reda. Svi eigenvalue i razlike pohranjeni su u `*_geometry.csv`.

Maksimalni ostatak općeg kvadrata na C je 1.43e−14. Točkasta logaritamska jednakost uz stvarni Galerkinov ostatak zatvara do 7.89e−16. Na trećem intervalu taj je potpisani integrirani ostatak 1.17e−9. Maksimalna pogreška cijelog logaritamskog integrala na C je 9.29e−11. B prema half razlikuje se u $a_j$ najviše 2.05e−9, half prema C 1.85e−8. Pomaknuta i osnovna mreža daju razliku ispod 1e−14 u svim navedenim integralima.

Zadržani operator za samu evoluciju djeluje na konačnom spektru. Zato je puni ostatak $F_G-F_{\rm full}$ izračunan na proširenoj mreži, a u zakon za $L_4$ ulazi kao zaseban potpisani rad $\langle q,F_G-F_{\rm full}\rangle/\Phi$. Podaci pokazuju poboljšanje u prostornom profinjenju. Ne postoji intervalna ograda cijelog Fourierova repa, a rezultati na torusu nisu dokaz na $\mathbb R^3$.

## Sedlasti 2D3C protivnik

`saddle_run.py` razvija točnu horizontalnu komponentu i vertikalno Fourierovo polje na punom intervalu od $\tau=at=0$ do 1.2. Početni glatki paket koncentriran je blizu $(1/4,1/4)$. Koristi $\nu=1$ i $w$ početne amplitude $a^2$. Neforsirana jednadžba u Fourierovu prostoru ima samo pomake za jedan val, pa je reziduum u izostavljenim modovima izračunan izravno s rubnih Fourierovih koeficijenata. To je puni reziduum vertikalne NS jednadžbe, relativno prema normi njezina izračunatog vremenskog izvoda. Horizontalna jednadžba i tlak su egzaktni. Tlačni rad računa se nepreklopljenim zbrojem Fourierovih korelacija, bez aliasinga kvadrata $w$. $Z_\tau$ se mjeri iz stvarnog Galerkinova RHS-a i integrira za neovisnu provjeru svakog udvostručenja.

| Pokus | Mreža | $\Delta\tau$ | $a$ | $\int_{I_0}J/(\nu^2R_0)$ | $\int_{I_1}J/(\nu^2R_1)$ | Maks. relativni rezidual do drugog dosega |
|---|---:|---:|---:|---:|---:|---:|
| saddle128 | 128² | 0.002 | 10 000 | 40 073.05 | 47 913.26 | 1.063 |
| saddle256 | 256² | 0.002 | 10 000 | 40 073.01 | 47 485.04 | 1.640e−4 |
| saddlehalf | 256² | 0.001 | 10 000 | 40 073.01 | 47 485.04 | 1.640e−4 |
| saddle384 | 384² | 0.001 | 10 000 | 40 073.01 | 47 485.04 | 2.506e−11 |
| saddleshift | 256² | 0.002 | 10 000 | 40 073.01 | 47 485.04 | 1.640e−4 |
| saddleamplitude | 256² | 0.001 | 20 000 | 150 153.23 | 155 392.27 | 2.337e−5 |

Na 384² vremena dosega su 0.425147783 i 0.955670121 u $\tau$. Maksimalna pogreška integrirane enstrofijske bilance je 3.39e−10. Odgovarajući $X_j$ iznose $3.38\cdot10^{25}$ i $1.72\cdot10^{26}$. Time se opaža velik pozitivni tlačni rad uz velik sat. To je konačni 2D3C toruski pokus.

**FAIL prostornog reza 128².** Do drugog dosega 13.2 % gradijentne norme ulazi u vanjskih 20 % reza, a relativni puni rezidual prelazi jedan. Prije provjere korištena je i izravna kvadratura $w^2$ na istoj mreži, koja može aliasirati. Ta je inačica sačuvana u datotekama `*_pre_correction.*`. Primjerice, drugi normalizirani rad bio je 47 922.08 umjesto 47 913.26 na istoj 128² putanji. Ni jednu od tih dviju grubih vrijednosti ne proglašavamo prostorno potvrđenom. Na 256² i 384² potpisani rad na drugom intervalu razlikuje se za manje od $3\cdot10^{-11}$ relativno. Drukčija amplituda istodobno mijenja difuziju u vremenu $\tau$, pa je taj par ilustracija, a ne samostalan dokaz asimptotske potencije.

## Reprodukcija

Korišteni su Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 i SymPy 1.14.0. U ovoj mapi pokrenuti

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python triad_symbolic.py
python pointwise_symbolic.py
python material_symbolic.py
python exact_audit.py
python gram_counter.py
python saddle_symbolic.py
python scalar_counter.py
python replay.py B half C shift
python geometry.py B half C shift
python record_summary.py
python saddle_run.py
python check.py
```

`check.py` se može pokrenuti izravno nad spremljenim CSV i JSON datotekama. Provjerava racionalne konstante, Gram, sve 12 numeričkih salda, neovisnu kvadraturu, prostornu i vremensku usporedbu i pomak. Arhiv sadrži kompletne presjeke i sve predznake. Izvedeni nužni uvjeti vrijede samo uz precizne pretpostavke navedene u glavnom izvodu. **GLOBAL REGULARITY — OPEN.**
