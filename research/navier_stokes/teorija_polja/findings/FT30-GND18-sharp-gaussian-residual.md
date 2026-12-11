# FT30-GND18 — pooštreni Gaussovi rezidual i deformacija na R³
11.12.2026. | nastavak GND17. Analitičke i racionalno evaluirane L² ograde punog neperiodičkog reziduala; zasebni periodički Fourier-Galerkin pokusi. Nema novog certifikata prvog odziva na R³, globalna regularnost UNKNOWN.

## 1. Analitika
U iz GND15/GND16, ν=.08, u0=A U, v=exp(νtΔ)U, p0=A v, N(p)=P((p·∇)p), d=-∫ exp(ν(t-s)Δ)N(p0(s)) ds, p=p0+d. Egzaktno R1=P((p0·∇)d+(d·∇)p0+(d·∇)d). Nenormirane L² norme na R³, puni Leray P kontraktivan u L² i na Fourierovim modovima. Nema periodizacije u analitičkoj ogradi.

Za pojedini g=exp(-|x-c|²/(2σ²)), u=∇g×a, grad u je produkt antisimetrične matrice i Hess g. Izotropni dio Hess g daje čistu antisimetriju; simetrični dio preostalog rank-one produkta ima svojstvene vrijednosti ±g |(x-c)×a||x-c|/(2σ⁴) i nulu. Zato ||sym grad u||op≤|a|/(eσ²). Vrijedi i ||u||∞≤|a|/(sqrt(e)σ), ||grad u||F≤sqrt(3)|a|/σ² (Hess g kvadratna Frobeniusova norma = σ^-4 exp(-s)[(s-1)²+2], s=|x-c|²/σ², monotono opada). Sumiranjem i toplinskom kontrakcijom: V=2.52926454323874 za ||v||∞, G=9.7590873122254 za ||grad v||∞,F, S=2.11290438253443 za ||sym grad v||∞,op. Racionalne gornje vrijednosti u bounds.json; e>8/3 korišteno prema van. Toplinska kontrakcija za simetrični gradijent zadržava S.

F(t)=(v·∇)v, B_j=||Λ^j U||₂ i M_j=(2π)^-3 ∫ |k|^j |Û(k)| dk. Izravno racionalno računanje integrala daje B0∈[3.70303311057162,3.70303311057193], B1∈[7.53936069971963,7.53936069972029], F0=||F(0)||₂∈[3.73389620126476,3.73389620126567], F1=||∇F(0)||₂∈[10.95651389032838,10.9565138903312]. Polinomno-Gaussovi članovi svih međusobnih parova (uključujući križne članove) integrirani egzaktno preko racionalnih središta, varijanci i Gaussovih momenata. Intervalni faktori π (Machin, alternirajući red), korijen i exp prema van na mrežu 10^-14. Ne koristi se DNS. B_j za j=2,3,4 iz trokutaste Gaussove Fourier-Parseval ograde; M0 iz E|Z_perp|=sqrt(π/2), M1,M2 iz Cauchy E|Z|^(2j) E|Z_perp|², Z standardni 3D Gauss. Gornje vrijednosti B2=41.179793, B3=119.870744, B4=390.227142, M0=5.176528, M1=13.801434, M2=42.594460. Za sve t≥0, ||∂t F||₂≤K0=ν(G B2+V B3), ||∂t∇F||₂≤K1=ν(2G B3+M2 B2+V B4), iz Leibnizova pravila, heat kontrakcije i Fourierove kontrole Hess v. K0≈56.404962, K1≈406.454144. Stoga ||d||₂≤A²(F0 t+K0 t²/2), ||∇d||₂≤A²(F1 t+K1 t²/2). Iz Fourierove konvolucije ||d||∞≤D0 A²t, ||∇d||∞,F≤D1 A²t, D0=M0 M1≈71.443507, D1=M1²+M0 M2≈410.970979. Sve konstante u računu koriste točne racionalne gornje krajeve, decimalni ispisi ovdje su ilustrativni.

R1 norma ≤ A³(a t+b t²)+A⁴(c t²+d4 t³), a=V F1+G F0, b=(V K1+G K0)/2, c=D0 F1, d4=D0 K1/2. Približno a=64.151341, b=789.245498, c=782.771771, d4=14519.254638. S_p≤A S+A²D1 t. Relativna energija glatkog ili Leray–Hopfova rješenja uz glatku solenoidalnu referencu (GND16/GND17) daje
r(t)=exp(A S t+A²D1 t²/2)[A³(a t²/2+b t³/3)+A⁴(c t³/3+d4 t⁴/4)] ≥ ||u-p||₂.
Jedinice nenormiranog R³ r: L^(5/2)/T. Ne tvrdi se uniformnost u skali niti glatkoća nefiltriranog rješenja. Egzaktni Duhamelov p definiran je na cijelom R³; njegov filtrirani q i putanja još nisu intervalno evaluirani.

## 2. Racionalna evaluacija i negativna granica
|A|H|stara GND17 gornja ograda / nova (približno)|nova gornja ograda|
|---:|---:|---:|---:|
|.01|.015|525.28|8.1182e-9|
|.01|.05|423.29|1.1375338e-7|
|.1|.015|551.64|8.24124026e-6|
|.1|.05|506.73|.00012048157428|
|.5|.015|723.61|.00110963653162|
|.5|.05|2063.19|.02108621254472|
|1|.015|1149.86|.00991242729806|
|1|.05|48342.72|.31279871179819|
Za A=1,H=.015 stara ograda 11.39792364149012, za H=.05 15121.539113746358. Usporedba gornjih ograda, ne stvarna izmjerena pogreška. Čak i pri .015 doprinos C1 r filtriranom q na ℓ=.3 blizu ili iznad praga 1% q0≈.02813; još nema upotrebljivog egzaktnog certifikata vremena odziva izvorne amplitude. Novi izvod ne dokazuje da je stvarna q pogreška velika, samo da ova ograda nije dovoljno uska.

## 3. Numeričke kontrole (odvojene od dokaza)
Četiri puna periodička Fourier-Galerkin RK4 pokretanja, B=8, ν=.08, ℓ=.3, X0=(.2,.1,.3), dt=.0025, H=.05, N32/N48 pri A=.5 i A=1. A=.5 novi parametar, A=1 ponovljena konfiguracija GND17 zbog nove dijagnostike L²(u-p); nema novih nezavisnih geometrija. Referenca prvi Picardov član s Simpsonovom kvadraturom u istom konačnom spektralnom prostoru, budući uzorci služe samo ocjeni. Puni neperiodički rezidual nije izračunat numerički: tablica R je Galerkin N_Q(p)-N_Q(p0). 
|A|N|max greška q heat / Picard|završna L² greška Picard|završna R_Q|prvi uzorkovani odziv DNS/Picard|
|---:|---:|---:|---:|---:|---:|
|.5|32|.01330133/.000451787|.000547461|.02175935|.0175/.0175|
|.5|48|.01330199/.000452017|.000547501|.02176112|.0175/.0175|
|1|32|.05385689/.003603593|.004374030|.17386495|.015/.015|
|1|48|.05386014/.003605221|.004374351|.17387972|.015/.015|
84 uzorka uključujući početne i ponovljene; 0 opaženih prekoračenja nove L² procjene pri plivajućoj usporedbi (tolerancija 1e-10). Nije formalna provjera periodizacijskog defekta, nije certifikat na R³ iz DNS. Na A=.5 max greška q smanjena oko 29.43x. Završna nova ograda još 38.51x odnosno 71.51x veća od izmjerene periodičke L² greške na N48 za A=.5 i A=1. Neovisna plivajuća prostorna kvadratura početnih četiriju normi na [-6,6]^3 s mrežama 64³ i 96³ potvrđuje prikazane znamenke, ali nije zaseban egzaktni dokaz. Vremenska konvergencija nije ponovljena u ovom ciklusu. Nema native Core/CI provjere.

## 4. Reprodukcija
DRNAS_FT30_GND18_sharp_gaussian_residual.zip, 17834 bytes, 14 stavki, CRC PASS, SHA256 dbafa4f60588a2323c968d3c35f7689bdd587d5491c3a012cc149b119698c3d6. Sadrži intervals.py, bounds.py/json, dns.py, četiri JSON/LOG para, audit.py/json. python bounds.py (SymPy, Fraction), OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python dns.py 48 8 .0025 .5 a05_48.json (analogno 32, A=1), python audit.py. Binarni ZIP lokalno isporučen, nije prenesen u GitHub. Glavni PDF/runtime nisu mijenjani. Sljedeće: zadržati poništavanja u samom R1, pooštriti B2–B4 i vremenske norme F(t), zatim intervalno evaluirati neperiodički Duhamelov integral i putanju; ne poistovjetiti s paralelnim kritičnim A23/#360 slijedom, ne ponavljati DNS bez nove dijagnostike. Globalna regularnost R³ UNKNOWN.
