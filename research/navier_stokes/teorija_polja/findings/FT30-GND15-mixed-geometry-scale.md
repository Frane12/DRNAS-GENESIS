# FT30-GND15 — mješovita geometrija, viskoznost, filtar i slobodnoprostorni pilot
11.12.2026. | nastavak GND14. Lokalna racionalna evaluacija punog periodičkog reziduala + odvojene plivajuće Fourier-Galerkin kontrole. Globalna regularnost R³ UNKNOWN.

## 1. Mješoviti racionalni pregled
Koristi GND14 puni racionalni checker, kubični polinom brzine i ravnu referentnu putanju, bez spektralnog odrezivanja reziduala. Za svako polje u0=A sum_j a_j sin(k_j·x), k_j·a_j=0. Novi oblici:
- diag: k=(0,1,1),(1,0,1),(1,1,0), a=(1/10,0,0),(0,1/12,0),(0,0,1/14). Rang valnih smjerova 3.
- oblique: k=(1,1,0),(0,1,1),(1,0,-1), a=(1/10,-1/10,0),(0,1/12,-1/12),(1/14,0,1/14). Rang valnih smjerova 2; 3 komponente brzine, ali efektivna prostorna ovisnost o dvama smjerovima. Ne nazivati generičkim 3D početnim podatkom.
- mixed3d: k=(1,1,0),(0,1,2),(1,0,-1), a=(1/10,-1/10,0),(0,1/12,-1/24),(1/14,0,1/14). Rang 3 (determinanta 1).
- axis: stari GND14 oblik, A=4.
Svi novi oblici su namjerno jednostavna racionalna sinusna polja s inverzijskom simetrijom, ne generički slučajni podatak. Egzaktne kontrole solenoidalnosti, konjugirane simetrije, ne-nultog nelinearnog člana i dviju advektivno-rotacijskih konvolucija na svakom računu. X0=(π/2,0,0) osim oblique_pos X0=(0,π/2,π/2). Cilj prvi relativni amplitudni odziv od 1%, kao GND14. Vremenski korak ograde .001; H=.05 ili .1. Za svaki ℓ Gaussov filtar exp(-ℓ²|k|²/2), sve-modne C0²=sum exp(-ℓ²|k|²), C1²=sum |k|² exp(-ℓ²|k|²), racionalno omeđene sumama po jednoj osi do 30 i geometrijskim repom g^j, g=1/(1+30ℓ²), j>30. Izračunate konstante prema van; nema konačnog cutoffa u tim normama. Analitički okvir GND09-R/GND13, pod valjanošću implementiranih racionalnih normativnih ograda, primjenjiv na filtrirani odziv za zadani Leray–Hopfov periodički tok; ne dokazuje glatkoću. Neovisni audit JSON pozitivnih rezervi nije druga neovisna implementacija punog checkera.

| geometrija | A | ν | ℓ | donji kraj | gornji kraj |
|---|---:|---:|---:|---:|---:|
|diag|2|.25|.20|.020|.021|
|diag|2|.25|.30|.020|.021|
|diag|2|.25|.45|.020|.022|
|diag|2|.0625|.30|.082|.095|
|diag|2|.0078125|.30|.100|nije utvrđen|
|oblique|2|.25|.20|.019|.021|
|oblique|2|.25|.30|.019|.021|
|oblique|2|.25|.45|.019|.021|
|oblique|2|.0625|.30|.074|.088|
|oblique, drugi X0|2|.25|.30|.019|.021|
|mixed3d|2|.25|.30|.008|.009|
|mixed3d|2|.0625|.20|.031|.033|
|mixed3d|2|.0625|.30|.031|.033|
|mixed3d|2|.0625|.45|.031|.033|
|mixed3d|2|.0078125|.30|.100|nije utvrđen|
|axis|4|.03125|.20|.071|.074|
|axis|4|.03125|.45|.087|.090|

17/17 računa, 803 segmentna zapisa; 15 strogih obostranih intervala, dva bez odziva kroz H=.1 (stroga donja ograda, ne tvrdnja da događaj nikada ne nastupa). Sve rane i kasne rezerve egzaktno pozitivne. Pri A=2, ν=.0625 i ℓ=.3, interval mixed3d (.031,.033) bitno kraći od diag (.082,.095), dok oblique (.074,.088) ima rang 2. Utjecaj skaliranja ovisi o geometriji: axis pri A=4,ν=.03125 daje (.071,.074) za ℓ=.2 i (.087,.09) za ℓ=.45; stari GND14 ℓ=.3 (.075,.078). Mixed3d pri ν=.0625 daje iste intervale na tri skale unutar rezolucije ograde, ne dokazuje identična stvarna vremena. Učinak skale i smanjenja ν nije univerzalan. Uzorci nisu nezavisni statistički eksperimenti.

## 2. DNS kontrole
Pet konfiguracija, svaka N16/N24 dt=.0005 i N24 dt=.00025, puni nelinearni periodički Fourier-Galerkin RK4, strogi 2/3 rez; buduće snimke samo za evaluaciju.
| slučaj | N16 | N24 | N24 finiji dt | usporedbe krajnjih točaka |
|---|---:|---:|---:|---:|
|diag ν=.0625 ℓ=.3|.0885|.0885|.08825|285|
|oblique ν=.0625 ℓ=.3|.0805|.0805|.08025|264|
|mixed3d ν=.0625 ℓ=.3|.0325|.0325|.03225|99|
|axis ν=.03125 ℓ=.2|.0725|.0725|.07225|222|
|axis ν=.03125 ℓ=.45|.089|.089|.08875|270|
15 pokretanja, 1140 usporedbi krajnjih točaka bez opaženih povreda; nisu neovisni početni uvjeti. Nije nova potvrda prethodnog složenog slučajnog GND10 polja. Nema zasebne CI/native Core provjere.

## 3. Analitički most na R³
Za G_ℓ(x)=(2πℓ²)^(-3/2) exp(-|x|²/(2ℓ²)) i nenormiranu L² normu na R³, egzaktna konstanta C0=||G_ℓ||₂=(4πℓ²)^(-3/4). Za bilo koji jedinični smjer n, ||n×∇G_ℓ||₂²=C0²/ℓ² jer integral svake parcijalne derivacije kvadrirane iznosi C0²/(2ℓ²) i križni integrali su nula. Cauchy i supremum po n daju ||curl(G_ℓ*e)||∞≤(C0/ℓ)||e||₂. Tako na glatkom neforsiranom R³ toku i glatkoj solenoidalnoj konačnoenergetskoj referenci p s punim Lerayevim rezidualom R, integrabilnim normama i opravdanom relativnom energijom:
r'=S r+||R||₂ (gornji komparator), z'≤L z+C0 r+||Y'-G_ℓ*p(Y)||, |q_u(X)-q_p(Y)|≤C0 r/ℓ+Lw z. S≥sup λmax(-sym∇p), L≥sup λmax(sym∇G_ℓ*p), Lw≥sup||∇curl(G_ℓ*p)||. Ograde su uvjetne, bez pretpostavke normiranog periodičkog volumena; r ima dimenziju L^(5/2)/T, C0 L^(-3/2). Prostorno-amplitudno skaliranje: u_{A,B,ν}(x,t)=A u_{1,ν/(AB)}(x/B,At/B), za početni oblik A u_*(x/B), filter Bℓ i početnu poziciju BX0. T_{A,B,ν,Bℓ}=(B/A)T_{1,1,ν/(AB),ℓ}. To je poznata egzaktna simetrija PDE, ne empirijski univerzalni zakon; ograde C0 i C0/ℓ divergiraju pri ℓ→0. Puni neperiodički rezidual i pogreška putanje još nisu numerički certificirani na R³.

## 4. Lokalizirani pilot prema slobodnom prostoru
Jedan novi glatki brzo opadajući solenoidalni početni podatak na R³: u0=curl(sum_j a_j exp(-|x-c_j|²/(2σ_j²))). Parametri (σ,c,a)=(.65,(-.5,0,.2),(0,0,1)),(.75,(.4,.3,-.2),(1,0,.3)),(.85,(0,-.4,.5),(.2,1,0)). Na periodičkim kutijama stranice B koristimo analitičke Fourierove koeficijente periodizacije tog podatka, bez renormaliziranja energije po kutiji; zatim 2/3 Galerkin rez. ν=.08,ℓ=.3,X0=(.2,.1,.3),H=.05. Puni nelinearni Fourier-Galerkin RK4, fizički valni brojevi 2πk/B. Ovo nije direktna simulacija cijelog R³ niti egzaktna racionalna ograda.
|B|N|dx|dt|q0|q(.05)|prvi uzorkovani 1% odziv|udio energije u rubnom sloju (širina 1) na H|
|---:|---:|---:|---:|---:|---:|---:|---:|
|8|32|.25|.0025|2.812823696|2.710008151|.015|2.8446e-5|
|12|48|.25|.0025|2.812823608|2.710010396|.015|6.4680e-8|
|16|64|.25|.0025|2.812823730|2.710008435|.015|1.0010e-8|
|8|48|1/6|.0025|2.812823779|2.710004957|.015|4.0504e-5|
|8|48|1/6|.00125|2.812823779|2.710004957|.01375|4.0504e-5|
Pet pokretanja; max CFL≤.034, početna nenormirana energija približno 6.856227 i završna 6.634001. Maks razlika q na zajedničkim uzorcima B8→12 2.24513e-6, B12→16 1.96102e-6, prostorna N32→48 na B8 3.19384e-6, vremenska N48 1.76215e-12. Neovisna promjena domene uz dx=.25, te zasebna prostorna i vremenska kontrola. Lokalni q pada ~3.655% do .05 u svim kutijama. Prvi odziv je uzorkovan, ne egzaktno omeđen. Mali rubni udio energije ne kontrolira sam nelokalni tlak niti dokazuje slobodnoprostornu konvergenciju. Za pravi R³ certifikat treba neperiodički puni rezidual i dokaznu ogradu periodizacijske pogreške; još NOT_RUN.

## Reprodukcija i kontrolna točka
DRNAS_FT30_GND15_mix.zip, 118415 bytes, CRC PASS, SHA256 f66c0ad67cff7fd6b0a0197a2ca24437a7f5568ead462cc9b16bb1db786aef5d. Sadrži cert.py, prior_exact_tg.py, sweep.py, matrix.tsv, 17 JSON i logova, DNS kod i 5 DNS JSON-ova, audit.py/audit.json, localized.py i pet lokaliziranih JSON/LOG parova. Racionalna matrica: while read -r line; do python sweep.py $line; done < matrix.tsv; zatim python dns.py mixed_low_nu (i diag_low_nu, oblique_low_nu, axis_fine, axis_coarse); python audit.py. Lokalizirani pilot: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python localized.py 64 16 .0025 loc16_64 (ostali parovi iz tablice). Binarni ZIP lokalno isporučen, nije prenesen u GitHub. Glavni PDF/runtime nisu mijenjani. Sljedeće: dokazna kontrola periodizacijskog i punog R³ reziduala na lokaliziranom Gaussovu primjeru; ne ponavljati 17 racionalnih ili 20 DNS pokretanja bez nove dijagnostike. Jače nezavisno slučajno polje s kompleksnim fazama i nižom ν ostaje otvoreno. R³ UNKNOWN.
