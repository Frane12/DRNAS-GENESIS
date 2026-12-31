# NEMESIS · Tlačna povijest u sva tri mjesta potpunog ciklusa

[Analitički izvod na R³](../MIDDLE_CORE_PRESSURE_TRIAD_RENEWAL.md) · [Plan prije računanja](PLAN.md) · [Kontrole i SHA-256](audit.json).

**NUMERIČKI, bez intervalnog certifikata.** Neforsirani Fourierov Galerkin na torusu stranice $2\pi$, prostorni srednjak. Svi pokušaji koriste puni Lerayev tlak na zadržanim modovima. Vrijeme kreće od nule. Oba numerička pokusa su provjera rastava i mogućih kontraprimjera. Ne određuju konstantu u (33).

## 1. Tri stvarna prva dosega smicanja

Reproduciran je [pokus theta](../theta/evolve.py), $\nu=0.0008$, $Z(0)=2.562603$. Na istim RK4 stadijima integriramo i $w$ s početkom nula, punom advekcijom brzine $u$ i silom $g=-\nabla p$. U polju $z=u-w$ neovisno provjeravamo pasivnu jednadžbu. Brzina $u$ ne ovisi o ovoj dijagnostici. Za pomak mreže uzeti su identični izvorni Fourierovi koeficijenti. Svaka dimenzija FFT mreže je strogo veća od trostrukog zadržanog indeksa, pa kvadratni produkti ne aliasiraju u zadržane modove.

Na intervalu od prvog dosega $R_j$ do prvog dosega $2R_j$ rez je $|k|>2^{2j/5}$. Integrali su po **cijelom intervalu**, uključujući početno $Y(0)=-0.0164001648$. Koristimo kubični Hermiteov interpolant $Z,Y$ za vremena i integral kubičnog splajna za svaki kanal. Zasebna kontrola koristi kubični splajn samo iz $Z$ za krajeve i Simpsonovu kvadraturu. Na tim se uzorcima vide tri udvostručenja, uz necertificirano ponašanje između čvorova.

| Pokus | Maks. indeksi x,y,z | dt | Treći doseg | Samo tlak na trećem intervalu | Maks. puni rezidual |
|---|---|---:|---:|---:|---:|
| A | 8,28,3 | 0.025 | 2.580396501 | −6.874e−11 | 4.116e−3 |
| B | 12,40,5 | 0.025 | 2.580395973 | +2.947e−10 | 1.398e−3 |
| half | 12,40,5 | 0.0125 | 2.580395879 | +2.947e−10 | 1.398e−3 |
| C | 16,54,7 | 0.0125 | 2.580395865 | +3.687e−10 | 3.488e−4 |
| shift | 12,40,5 | 0.025 | 2.580395973 | +2.947e−10 | 1.398e−3 |

Na mreži C sve su vrijednosti u idućoj tablici podijeljene s $R_j$. Pišemo $v=P_j u$, $b=P_j\Pi w$ i $d=P_j(u-H_tu_0)$.

| j | kraj | $P(v)$ | $P(v-b)$ | miješani dio | $P(b)$ | $\nu A_v$ | ostalo |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.916637472 | 1.01465515 | 1.01465346 | 1.68911e−6 | 5.03612e−14 | 0.01475796 | 0.00010282 |
| 1 | 1.611278907 | 1.03770217 | 1.03769303 | 9.13774e−6 | 1.76333e−11 | 0.03780621 | 0.00010404 |
| 2 | 2.580395865 | 1.13070868 | 1.13068042 | 2.82632e−5 | 3.68708e−10 | 0.13081754 | 0.00010886 |

Samo se $P(v)-\nu A_v+\mathrm{ostalo}$ koristi za integrirani $Y$. Ostalo je točan ostatak cijelog polja i uključuje prijenose preko reza. Stupci old, cross, PPP rastavljaju $P(v)$. Dodatni PFF u CSV-u je simetrična polarizacija s jednim $b$ i dva $d$, izračunana kao $[P(d+b)-P(d-b)-2P(b)]/6$. Dp i Df su alternativne viskoznosti i ne dodaju se D. U JSON-u su integrali i vremena, u CSV-u trenutačni presjeci.

**FAIL na 15 od 15 mjerenja** za tvrdnju da sam $P(b)$ već na svakom dovršenom intervalu daje polovicu $P(v)$. To su tri intervala iste inicijalizacije u pet kontrola. Na trećem intervalu C stari pasivni dio prenosi 99.9975004 % rada visokog polja. Ni mali predznak PPP na trećem intervalu nije prostorno stabilan između A i B. Procjena (25) na beskonačnom repu ne zahtijeva malen rani ostatak. U starom članu ostaje puni stvarni drift koji je ovisio o tlaku.

Maksimalna razlika integriranog $Y/R_j$ od jedan je 3.58e−8. Razlika u $P(v)/R_j$ za B prema half je najviše 4.65e−8, za half prema C 2.77e−8, a B prema shift 2.23e−16. Ovdje su uspoređeni integrali. Na C se $Z$ poklapa s arhivom do 2.14e−14, a reziduali zadržanih jednadžbi brzine i pasivnog dijela su ispod 7e−15. Puni rezidual u tablici dolazi iz zasebnog proširenog produkta [theta](../theta/evolve.py) na istim vremenima. On uključuje odbačene izlaze $u$ na mreži s više od četiri puta najvećeg indeksa po osi. Nema analogne certifikacije svih odbačenih pasivnih izlaza. Stupac tail mjeri udio enstrofije u vanjskih 20 % bilo koje osi. Njegov maksimum na C je 1.34e−6. Ovo nisu intervalne H⁵ ograde.

## 2. Potpuna provjera vremenske jezgre i faza

[cycles.py](cycles.py) koristi zaseban solenoidalan 3D podatak, generator 411, kutiju najvećeg indeksa 2 po osi i $|k|>1$. Svi ulazni i izlazni modovi zadržani u toj kutiji sudjeluju u evoluciji. U testu su sve 792 neuređene trojke različitih visokih valova sa zbrojem nula, uključujući konjugate, u 10 vrijednosti $\sigma$. Ponavljanje istog vala dalo bi kolinearnu trojku i točnu nulu. U svakom koraku neovisno su uspoređeni rotacijski, advekcijski i mrežni oblik. Provjerena je i nula doprinosa krute translacije.

Primateljska su vremena $[0.2,0.5]\cup[0.8,1.2]\cup[1.4,1.6]$. Izvori ostaju na cijelom $[0,1.6]$. U svakom čvoru jezgra $W_D$ izračunana je analitički, uz trapeznu kvadraturu izvora. Za svaku stopu sačuvani su integrali direct, renewal iz $S_*$, remainder iz $e$, full iz izravne derivacije i absolute_renewal iz apsolutnih potpunih trijada prije grupiranja. Nisu korišteni novi pragovi za $f^+$ ni izdvojena fronta.

| dt | Zbroj kompleksnih pogrešaka po apsolutnoj vrijednosti | Nakon grupiranja | $\chi$ |
|---|---:|---:|---:|
| 0.025 | 3.460e−5 | 6.084e−6 | 0.01822998 |
| 0.0125 | 8.649e−6 | 1.521e−6 | 0.01823031 |
| 0.00625 | 2.162e−6 | 3.802e−7 | 0.01823040 |

Na najfinijem koraku primljeni potpisani rad iz $S_*$ iznosi −0.0003020472 uz pozitivnu masu 0.0001205666. Stvarni rad $P(b)$ je −0.0025708876. Ostatak u izvornoj reprezentaciji je −0.0022685467. Zbroj uključuje pogrešku vremenske kvadrature. Uklanjanje optimalnog krutog prijenosa smanjilo je integral kvadrata norme izvora s 0.0233212 na 0.0227999. Samo cijena može pasti, ukupna trijada krutog prijenosa nestaje do 7.71e−19. Ovo je test algebre na maloj kutiji, bez tvrdnje o prostornoj konvergenciji tog drugog podatka.

## 3. Reprodukcija

U mapi pressure_triad s Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 i SymPy 1.14.0 korištene su naredbe

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python replay.py A B half C shift
python cycles.py
python exact.py
python check.py
```

[exact.py](exact.py) je zasebna egzaktna provjera kratkog vremena iz §7. Računa sve potrebne koeficijente bez vremenskog koraka i bez konačnog reza spektra izlaza. [check.py](check.py) se može pokrenuti i nad spremljenim rezultatima. Provjerava predznake, oba načina integracije, razlaganje rada, vremensku konvergenciju jezgre, pomak, zadržane reziduale i podudaranje s arhivom. Uspješna provjera zahtijeva da svi navedeni FAIL ostanu vidljivi. Nema tvrdnje o zatvaranju globalnog dokaza.
