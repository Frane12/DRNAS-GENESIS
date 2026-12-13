# GAMMA-R3-34 — geometrijski Hessijan i dualni rezidual na cijelom R³
13.12.2026. Nastavak R3-33, isti osnovni podatak A(-y,x,0) exp(-|x|²/2) i perturbacijska obitelj iz R3-33. ν=.08, nenormirane Lebesgueove norme, unitarni Fourier. Čuva paralelni FIELD-GAUSS-BRIDGE32. Dovoljni certifikati posebne obitelji, ne opći dokaz regularnosti, bez tvrdnje o bibliografskoj novosti.

## 1. Egzaktna geometrija reference
Za u_*(x)=Jx exp(-r/2), Jx=(-y,x,0), r=|x|², h=x²+y², izravno diferenciranje daje
|∇²u_*|_F²=exp(-r)[h(r-3)²+4r]≤exp(-r)r(r²-6r+13).
Identitet provjeren i simboličkim razvijanjem svih 27 komponenata. Da bismo dokazali gornju granicu 1.8 za Frobeniusovu normu Hessijana, dovoljno je dokazati pozitivnost polinoma
P(r)=(81/25)Σ_(j=0)^6 r^j/j!−r(r²-6r+13).
Na [0,4] podjela na 400 racionalnih podintervala širine .01; pretvorba u Bernsteinovu bazu stupnja 6. Svih 2800 koeficijenata pozitivno, najmanji egzaktno 42847404720287/3000000000000000. Na r≥4 grupiranje linearno-kvadratnih i kubno-kvartičnih članova daje nenegativne skupine, ostali članovi pozitivni. Budući da exp(r)≥Taylor6(r) za r≥0, slijedi ||∇²u_*||∞,F≤1.8. Ranija ograda 4 nije bila optimalna. Za toplinsku referencu p=A w^(-5/2) Jx exp(-r/(2w)), w=1+2νt, skaliranje daje H≤1.8 A w^-3. Također s≤A/e w^-5/2≤.36788 A w^-5/2, provjereno konačnim pozitivnim Taylorovim redom za e. Obje su gornje ograde, ne točno mjereni supremumi.

## 2. Puni dualni rezidual i viskozna apsorpcija
Iz R3-32 puni projicirani rezidual toplinske reference R=P_Leray[(p·∇)p] ima ||R||₂=(π³/800)^(1/4) A² w^-15/4. Definiraj homogenu dualnu normu r_-1=||(-Δ)^(-1/2)R||₂. U unitarnom Fourieru kvadrat amplitude projiciranog Gaussa ima radijalnu težinu ρ⁴ exp(-(w/2)ρ²); faktor |ξ|^-2 zamjenjuje ρ⁴ s ρ². Omjer Gaussovih integrala je w/3. Egzaktno
r_-1²=(w/3)||R||₂²,
r_-1≤.257 A² w^-13/4.
Konstanta .257 provjerena racionalno prema .444 gornjoj ogradi R3-32. Nema periodizacije ili spektralnog odrezivanja, Leray ostaje uključen.
Za e=u−p, a=||e||₂,b=||∇e||₂, energetska razlika daje
(1/2)(a²)'≤s a²−ν b²+r_-1 b≤s a²+r_-1²/(4ν).
Stoga na cijelom koraku s gornjim konstantama s,r_-1,r0:
A0=exp(sh)(a_n+h r0),
A1=[exp(2sh)(a_n²+h r_-1²/(2ν))]^(1/2),
a(t)≤A*=min(A0,A1).
Ovo su dvije valjane, zasebne usporedbe; ne trošimo istu disipaciju dvaput u jednoj bilanci. Gradijentna bilanca R3-33 zasebno daje b'≤2sb+Ha+r1−[ν−sqrt(ab/(2π))] b³/a² pod pragom ab<2πν². Koristi se cijeloprozorski bootstrap R3-33 i konkavna tangenta za kraj koraka. Zadržava se zaseban globalni mali-podatkovni prijelaz (||p||₂+a)(||∇p||₂+b)<2πν². Ograda konačnog H¹ prefiksa i standardni kriterij nastavka daju glatkoću do prijelaza, a mali podatak zatim globalno. Ovaj argument nije dokaz da svako polje uđe u taj režim.

## 3. Izvršeni racionalni test
27 konfiguracija, 20 globalnih dovoljnih certifikata, 7 neuspjeha dovoljne ograde; 11321 prihvaćen prozor. Dualna ograda strože manja u 10429 prozora. Korak ≈.02 w, adaptivno polovičenje do deset puta, svi predznaci i pragovi racionalni. Provjereno θ<1 za sve prihvaćene prozore, omjer ukupnog polja <1 pri svakom globalnom prijelazu. Odabrani rezultati (T je kraj certificiranog prefiksa, ne vrijeme fizičkog obrata):
| A | eps | T | ishod |
|---:|---:|---:|---|
| .30 | 0 |16.3576|GLOBAL|
| .32 | 0 |18.7099|GLOBAL|
| .325 |0|19.4375|GLOBAL|
| .33 |0|20.1021|GLOBAL|
| .34 |0|21.6611|GLOBAL|
| .35 |0|23.5018|GLOBAL|
| .36 |0|25.6672|GLOBAL|
| .38 |0|33.0303|GLOBAL|
| .385 |0|10.62809765625|BOUND FAILED|
| .39 |0|7.1206650390625|BOUND FAILED|
| .40 |0|4.9404109375|BOUND FAILED|
| .30 |.02|24.3694|GLOBAL|
| .32 |.01|22.659|GLOBAL|
| .34 |.005|24.0775|GLOBAL|
| .36 |.005|30.0161|GLOBAL|
| .38 |.001|17.315897265625|BOUND FAILED|
Perturbacije su iz R3-33: glatke solenoidalne brzo opadajuće s ||δ||₂≤2.362 eps i ||∇δ||₂≤3.735 eps, uključujući prostorno pomaknut vrtlog oko druge osi. A=.38 naspram .30 predstavlja +26.67% amplitude, +60.44% E0 osnovnog vrtloga. To nije oštra granica stabilnosti. Pri .38, eps=0 omjer ukupnog polja na prijelazu ≈.9996332053, najveći omjer prozorske pogreške ≈.7633025107. Neuspjeh ne dokazuje singularnost. Geometrijska ograda sama, s H=2 i starim korakom .04 w, prolazila je .325, ali ne .33 (preliminarna racionalna provjera); kompletna usporedba mijenja i korak i dualni rezidual pa ne pripisivati sve poboljšanje samo jednom faktoru. Nije nova DNS, native Core, ni vanjska recenzija.

## 4. Reprodukcija
Iz evidence/CORE-GAMMA-R3-34 pokrenuti PYTHONPATH=../CORE-GAMMA-R3-33 python r3_34.py (ili lokalno s r3_33.py u istom direktoriju). Git blob r3_34.py a827402fecec407c722841c7aa932eefcb86d5dd, roditeljski blob 2a9ee06e4c7b5ae0a21f50c5267d089f372eec48. SHA256 izlaznog JSON e21df5d5a97c3df86e96111a2999a8c369b0301b21995dbbaccd010f38a67600. Sirovi JSON lokalno regenerabilan. Bez izmjene PDF-a. Sljedeće: primijeniti dualni rezidual na nelinearnu Duhamelovu referencu uz egzaktne/intervalne Fourierove Gramove integrale, te testirati više bitno različitih geometrija. Za opću regularnost ostaje dokaz ulaska proizvoljnog glatkog podatka u kritično mali režim bez prethodnog gubitka regularnosti. R³ OPEN.
