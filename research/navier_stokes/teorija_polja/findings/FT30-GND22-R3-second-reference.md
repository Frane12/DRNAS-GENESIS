# FT30-GND22 — kontrolirani drugi Picardov centar i odziv na R³
11.12.2026. | nastavak GND21/GND20. Racionalna evaluacija na cijelom R³ za zadani Gaussov početni oblik, uz analitičke premise relativne energije iz prethodnih nalaza. Odvojene periodičke DNS kontrole. Globalna regularnost R³ UNKNOWN.

## 1. Pomoćna solenoidalna aproksimacija
U, ν=.08, ℓ=.3, X0=(.2,.1,.3) i u0=A U iz GND15–21. F(t)=(v·∇)v, v=e^(νtΔ)U, N(v)=P((v·∇)v), P puni Leray na R³. Konstruira se solenoidalni H kao zbroj rotora Gaussovih polinomnih vektorskih potencijala, te grad φ kao zasebno gradijentno polje. Osam Gaussovih blokova: šest iz uređenih simetriziranih parova U_i,U_j i dva šira, centrirana u ishodištu, s preciznostima 1 i 1/4. Vektorski potencijali koriste monome stupnja ≤1, skalarni potencijali ≤2. Ukupno 176 kandidatskih koeficijenata. Plivajući least-squares na 25³ točaka [-5,5]³ samo bira kandidat, koji se zaokružuje na racionalne višekratnike 10^-7. Solenoidalnost svakog H bloka provjerena simbolički. Dokazni integrali su na cijelom R³, bez ograničavanja na tu mrežu ili kutiju, uključuju sve Gaussove križne članove. Za j=0,1 vrijedi ||Λ^j(PF(0)-H)||₂ ≤ ε_j=||Λ^j(F(0)-H-∇φ)||₂, jer P∇φ=0 i PH=H. Izračunate racionalne ograde (decimalni prikazi):
|veličina|donji kraj|gornji kraj|
|---|---:|---:|
|ε0|.81559992111459|.81559992325215|
|ε1|2.75309601579391|2.75309602206962|
| ||H||₂ |2.16854765430370|2.16854765439831|
| ||∇H||₂ |7.77538579737925|7.77538579763902|
| ||ΔH||₂ |32.12571011082435|32.12571011170230|
| ||∇ΔH||₂ |150.55933862938093|150.55933863288757|
| ||B||₂, B=(U·∇)H+(H·∇)U |4.53707717186184|4.53707717239752|
ε0,ε1 su intervali normi preostatka, ne egzaktni intervali stvarne projekcijske pogreške; gornji krajevi omeđuju stvarnu pogrešku. H nije proglašen egzaktnim Lerayevim projektorom. B uključuje 24 Gaussova produktna bloka. Racionalni prostorni integrali, Machinova π ograda, Gaussovi momenti, sqrt/exp prema van na mrežu 10^-14. Uporabljene prethodne GND18/19 konstante V,G,S,D0,D1,f0,f1,K0,K1; nisu ponovno neovisno dokazane u ovom ciklusu.

## 2. Pooštreni puni rezidual prvog iterata
p0=A v, d=−A²∫_0^t e^(ν(t−s)Δ)PF(s) ds, p1=p0+d. Toplinska kontrakcija, komutacija P i ∂, te GND19 vremenske norme daju
||d+A²t H||₂ ≤ A²[ε0 t+(K0+ν||ΔH||₂)t²/2],
||∇(d+A²t H)||₂ ≤ A²[ε1 t+(K1+ν||∇ΔH||₂)t²/2].
Za M_j=(2π)^−3∫|k|^j|Û(k)|dk vrijedi ||v−U||∞≤νM2 t i ||∇(v−U)||∞,F≤νM3 t. Racionalni M3≤157.3085478473926 iz Cauchyjeva Gaussova momenta sqrt(210) Σ|a_i|/σ_i^4. Neka L0≥||B||₂. Tada iz punog R1=N(p1)−N(p0) slijedi
||R1+A³t P B||₂ ≤ A³[(a_new−L0)t+b_new t²]+A⁴(c t²+d4 t³),
a_new=L0+V ε1+G ε0,
b_new=[V(K1+ν||∇ΔH||₂)+G(K0+ν||ΔH||₂)]/2+ν(M2||∇H||₂+M3||H||₂).
c=D0 f1,d4=D0 K1/2 kao GND19. Razdvajanje je egzaktno: u mješovitom produktu zamijeni d sa −A²tH, a p0 sa A U, i omeđi oba ostatka, te zasebno d·∇d. a_new≈19.4598961880 (prije 42.3186490818), b_new≈440.8333662662 (prije 359.2749310169). Ne tvrdi se da su empirijski koeficijenti univerzalni. Relativna energija daje r_new=exp(AS t+A²D1 t²/2)[A³(a_new t²/2+b_new t³/3)+A⁴(c t³/3+d4 t⁴/4)] ≥ ||u−p1||₂. U daljnjem računu koristi se minimum starih i novih valjanih ograda. Za A=.5,t=.02 r_new=.00077315226627 prema .00134059868693 GND19; za A=1,t=.015 .00366178669590 prema .00634262214493. To su gornje ograde, ne stvarne greške.

## 3. Kontrolirani centar drugog Picardova polja
p2=p0−∫ e^(ν(t−s)Δ)N(p1) ds, egzaktno p2−p1=−∫ e^(ν(t−s)Δ) R1 ds. Ne računa se cijeli drugi nelinearni integral egzaktno. Umjesto toga, definiramo filtrirani vektorski centar W2(t,x)=curl(Gℓ*p1)(t,x)+(A³t²/2) curl(Gℓ*B)(x). Iz curl P=curl, prethodne pune ograde R1+A³t PB i toplinskog propagatora:
||curl(Gℓ*p2)−W2||∞ ≤ E_center(t)
=C1 [A³((a_new−L0)t²/2+b_new t³/3)+A⁴(c t³/3+d4 t⁴/4)] + A³ν KΔ L0 t³/6.
C1=.3^-1 C0 omeđen s 3.044, KΔ=101≥||curl ΔGℓ||_{L²→L∞} (kvadrat je (35/4) C0²/ℓ^6), ∫_0^t s(t−s)ds=t³/6. Zadnji član iz razlike toplinskog kernela i kernela na t=0, ne zanemaruje viskoznost. U GND21 blagoj formulaciji E_ω=∫[2Kω2 P1 r1+Kω1 r1²] s P1=A V+A²D0 s, Kω2=16.1,Kω1=79. Koristi se pooštreni r_new; za interval [0,t] eksponencijal se omeđuje na desnom kraju i integriraju se svi polinomni članovi egzaktno. Tako ||curl(Gℓ*u)−W2||∞ ≤ E_ω+E_center. Cijeli unutarnji Leray uključen je preko ε0/ε1 i rezidualnog ostatka. Ne tvrdi se egzaktni izračun p2 u cijelom prostoru. Za A=.5,t=.02 E_ω≈.000232580598, E_center≈.001918242579; za A=1,t=.015 .001795311607 i .008777739626. Centrirani ostatak još dominira.

Za Gaussove blokove H i curl B izračunata egzaktna prostorna konvolucija: faktor D=1+bℓ², pomaknuti normalni momenti sa sredinom (x−c)/D i varijancom ℓ²/D, prefaktor D^(-3/2) exp(−f−b|x−c|²/(2D)). Vrednovanje racionalnom intervalnom aritmetikom na 10^-14. Na kutiji X evaluira se njezino središte i dodaje Lipschitzova ograda iz L² norme H odnosno B i Gaussovih normi C1 odnosno C0/ℓ². Prvi iterat curl(Gℓ*p1) evaluiran postojećom punom neperiodičkom metodom GND20 (16 vremenskih podintervala). Stvarna filtrirana putanja X omeđena je presjekom dviju valjanih intervalnih brzina: toplinska brzina uz C0(r1+||d||₂) i toplinska brzina −A²tGℓ*H uz C0(r1+||d+A²tH||₂). Početna vanjska kutija iz energetske ograde A B0 C0 δ. Ograde brzine integriraju se komponentno na svakom koraku, bez resetiranja. Za q/A koristi se presjek dviju valjanih ograda: prvi Picardov centar ±C1 r1/A i W2/A ±(E_ω+E_center)/A; norma vektora i cijeli segment omeđeni su prema van. Dodatno se zasebno evaluira desni kraj segmenta. Ovo nije egzaktna nefiltrirana materijalna putanja. Jedinice i relativna energetska premisa kao GND20/21; vrijedi za zadano glatko rješenje dok postoji ili Leray–Hopf uz pripadne prethodne premise, ne dokazuje globalnu glatkoću.

## 4. Racionalni rezultati
T_1%=inf{t≥0: |q(t)−q(0)|≥q(0)/100}, q=|curl(Gℓ*u)(X)|. δ=.0005, H≤.04, 16 podintervala za prvi Duhamelov integral.
|A|metoda|stroga donja granica|stroga gornja granica|najbolja kasna rezerva q/A|
|---:|---|---:|---:|---:|
|.5|pooštreni prvi Picard, stara putanja|.014|.0225|+.000349995385812|
|.5|kontrolirani drugi centar i presjeci|.0145|.0205|+.000335090913180|
|1|pooštreni prvi Picard, stara putanja|.0095|nije utvrđena do .04|−.0128170398945|
|1|kontrolirani drugi centar i presjeci|.010|nije utvrđena do .04|−.0101664779061|
Četiri završena računa, 246 segmentnih zapisa. Uži A=.5 certifikat: točne rane i kasne rezerve pozitivne (približno .000469203784648 i .000335090913180); puni razlomci u JSON. Na novoj putanji prvi Picard sam nema dokaz kasnog prelaska do .0205, drugi centar daje pozitivan kasni prag. Egzaktni audit iz spremljenih razlomaka ponovno izračunava sve margine, kontinuitet segmenata i prve granične točke; nije neovisna implementacija svih normi i integrala. A=1 ostaje jednostrana ograda; negativne rezerve nisu dokaz nepostojanja odziva. Rezultat je za isti Gaussov oblik i fiksne ν,ℓ, ne univerzalni R³ certifikat.

## 5. Odvojene periodičke kontrole
Šest postojećih GND18/21 tragova, jedna nova puna nelinearna Fourier-Galerkin RK4 evolucija (A=.5, B=8,N48,dt=.00125,H=.025, strogi 2/3 rez). Na svim trima A=.5 kontrolama N32/N48 dt=.0025 i novoj finoj N48 prvi uzorkovani odziv .0175; unutar stroge neperiodičke ograde (.0145,.0205). 112 nepočetnih usporedbi na pokrivenim intervalima, 0 opaženih prekoračenja pri toleranciji 1e-10. Nije dokaz periodizacije niti točno vrijeme između DNS uzoraka. Šest zasebnih plivajućih vektorskih provjera konvolucija H i curl B na tri točke, izravnom 24³ Gauss-Hermite kvadraturom originalnih polinomnih Gaussovih blokova, maksimalna razlika od središta racionalnog intervala 1.7813e−12; svih šest kompatibilno uz toleranciju 1e−10. Nema nove geometrije/ν/ℓ, zasebne CI ili native Core provjere. Ne poistovjetiti s paralelnim CORE-FLUID01/FT31.

## Reprodukcija
DRNAS_FT30_GND22_R3_second_reference.zip, 161368 bytes, CRC PASS, SHA256 221920fa06928cb165919a1f47bcc3abe014325ff4405e9dfc004fb1e12a726b. Sadrži fit.py, leading.py, center.py, refined.py, surrogate.py, audit.py, GND20 intervalni cert.py, naslijeđene bounds/sharp, četiri racionalna rezultata, fit/leading/center JSON (točni koeficijenti i ograde), šest arhivskih i jedan novi DNS trag, logove. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python fit.py; python leading.py; python center.py; python refined.py 1/2 .0005 16 .04 (analogno 1); python surrogate.py 1/2 .0005 16 .04 (analogno 1); nova DNS: python -c "from dns import run;import json;open('dns_a05_48fine.json','w').write(json.dumps(run(48,8,.00125,.5,H=.025),indent=2))"; python audit.py. Plivajući fit može ovisiti o BLAS-u, dokaz koristi spremljene racionalne koeficijente; novi kandidat treba zasebno verificirati. Lokalni ZIP, nije binarno prenesen u GitHub. PDF/runtime nisu mijenjani. Sljedeće smanjiti ε0/ε1 boljom solenoidalnom aproksimacijom i vremenski promjenjivim H(s), ili izravnom racionalnom toplinskom integralnom reprezentacijom P; cilj A=1, bez dupliciranja postojećih DNS. Zasebna egzaktna reimplementacija i novi neovisni početni uvjeti ostaju otvoreni. Globalna regularnost R³ UNKNOWN.
