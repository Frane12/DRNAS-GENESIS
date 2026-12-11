# FT30-GND19 — gradijentno poništavanje i pooštreni Gaussovi momenti
11.12.2026. | nastavak GND18. Racionalna evaluacija gornjih normativnih ograda na cijelom R³ i odvojena periodička dijagnostika. Novi certifikat vremena odziva nije zatvoren. Globalna regularnost R³ UNKNOWN.

## 1. Puni Leray i Gaussovi momenti
U, v=e^(νtΔ)U, p0=Av, d i p=p0+d iz GND18. F(t)=(v·∇)v. Za bilo koji glatki brzo opadajući skalarni φ, P∇φ=0 i P je L² kontrakcija, pa ||PF(0)||₂≤||F(0)-∇φ||₂ te ||∇PF(0)||₂≤||∇(F(0)-∇φ)||₂. Ne pretpostavlja se φ egzaktni tlak niti se zanemaruje nelokalni tlak. Za šest Gaussovih parova (uključujući križne članove) F(0) konstruiran je φ kao suma istih šest Gaussovih faktora puta polinomi stupnja ≤2 (10 monoma po faktoru, ukupno 60). Numerički least-squares na 25³ točaka u [-3.5,3.5]³ samo bira kandidat; koeficijenti se zaokružuju na racionalne višekratnike 10^-7. Dokazna norma računa se nakon toga izravno na cijelom R³, bez prostornog odrezivanja, sa svim križnim članovima i racionalnim Gaussovim momentima. Iz GND18 intervalskog modula: Machinova formula za π, korijen i exp zaokruženi prema van na mrežu 10^-14. Rezultat je valjana gornja ograda za svaki odabrani φ; optimalnost nije potrebna niti dokazana.
|veličina|stara gornja ograda|novi racionalni interval (decimalni ispis)|
|---|---:|---|
| ||F(0)-∇φ||₂ (gornja ograda ||PF(0)||₂) |3.73389620126567|[2.34247331831244,2.34247331937636]|
| ||∇(F(0)-∇φ)||₂ (gornja ograda ||∇PF(0)||₂) |10.9565138903312|[7.69324326953492,7.69324327241325]|
|B2=||ΔU||₂|41.179793|[18.70959426846091,18.70959426846269]|
|B3=||∇ΔU||₂|119.870744|[54.40768841669269,54.40768841669821]|
|B4=||Δ²U||₂|390.227142|[180.61947919426942,180.61947919428832]|
Prva dva retka nisu intervali stvarne projicirane norme: samo su intervali normi preostalog polja, čiji gornji krajevi omeđuju projicirane norme. B2–B4 su izravni intervali stvarnih normi U s punim međusobnim članovima. Sve norme nenormirane na R³. Toplinska kontrakcija i commutacija P s prostornim derivacijama dopuštaju primjenu GND18 procjena s novim konstantama: ||PF(t)||₂≤f0+K0 t, ||∇PF(t)||₂≤f1+K1 t, K0=ν(G B2+V B3), K1=ν(2G B3+M2 B2+V B4), f0/f1 gornji krajevi novih intervala. K0≈25.61600010 (prije 56.404962), K1≈185.25586093 (prije 406.454144). Ostale konstante V,G,S,D0,D1 iz GND18 ostaju nepromijenjene. GND18 puni R1 i r formula stoga vrijede s novim f0,f1,K0,K1. Nijedna periodička DNS vrijednost nije dokazna premisa.
|A|H|nova gornja ograda r|poboljšanje prema GND18|
|---:|---:|---:|---:|
|.01|.015|5.17373e-9|1.5691|
|.01|.05|6.827612e-8|1.6661|
|.1|.015|5.25428883e-6|1.5685|
|.1|.05|7.231890308e-5|1.6660|
|.5|.015|.00070866729561|1.5658|
|.5|.05|.01265976365965|1.6656|
|1|.015|.00634262214493|1.5628|
|1|.05|.18783491726738|1.6653|
Osam racionalnih evaluacija, ne osam nezavisnih pokusa. Ovo je kontrola ||u-p||₂, ne novi certificirani prvi odziv; treba intervalno izračunati sam Duhamelov integral i putanju na R³. Vrijedi pod relativnom energetskom nejednakošću i pretpostavkama GND18, ne daje globalnu regularnost.

## 2. Stvarno razlučivanje triju članova reziduala
Na četiri arhivske GND18 putanje A=.5/1, N32/48, B=8, dt=.0025, H=.05, ν=.08, l=.3 ponovno računata samo referenca prvog Picardova člana, ne DNS. Arhivski q tragovi i sve zajedničke referentne dijagnostike q, R, d reproducirane bez razlike (max=0). Novi članovi a=P_Q((p0·∇)d), b=P_Q((d·∇)p0), c=P_Q((d·∇)d); P_Q puni Leray na zadržanim Fourierovim modovima. Gramova matrica daje ||a+b+c||²=Σ||a_i||²+2Σ_{i<j}<a_i,a_j>. Normativni jaz J=1-||a+b+c||/(||a||+||b||+||c||) nije isto što i negativan zbroj križnih produkata. Projekcijski udio Π=1-||P_Q F_R||²/||Q F_R||², gdje F_R je neprojicirani zbroj triju advektivnih članova. Nije disipacija energije niti postotak fizikalnog rada tlaka. Pri t=.05:
|A|N| ||a|| | ||b|| | ||c|| | ||a+b+c|| | J | Π | 2Σcross/Σdiag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.5|32|.01957025|.00807808|.00024892|.02175935|.220018|.324442|.056115|
|.5|48|.01957195|.00807857|.00024937|.02176112|.220028|.324432|.056111|
|1|32|.15656202|.06462465|.00398265|.17386495|.227848|.325815|.053134|
|1|48|.15657563|.06462853|.00398992|.17387972|.227867|.325805|.053136|
84 vremenska zapisa, 80 s nenultim rezidualom; max defekt zbroja prema izravnom konačnom R_Q=1.309e-15. Na svih 80 ukupni križni skalarni produkt pozitivan. Pri A1/N48/t=.05 <a,b>=.00084748484, <a,c>=-.00007535128, <b,c>=-.00000940145. Dakle dva manja destruktivna križna člana, dominantni a,b konstruktivni; nema dominantnog međusobnog poništavanja u ovim kontrolama. Jaz oko 23% većinom znači nekolinearnost, a Leray uklanja oko 32.6% kvadrata norme zadržanog neprojiciranog reziduala. Sve je plivajuće, periodičko, ne egzaktna ograda punog R³ R1. Ne generalizirati na druga polja, niti tvrditi da se tlak disipativno ponaša. Nema nove DNS kampanje, nema zasebne CI/native Core provjere.

## 3. Reprodukcija
DRNAS_FT30_GND19_pressure_cancellation.zip, 46130 bytes, CRC PASS, SHA256 103b182feed549430eeaa0a99d0b8b62c2832201550e558b75a53b834f307c56. Sadrži sharp.py, intervals.py, GND18 bounds.json, sharp.json, diagnostic.py, četiri nova JSON/LOG dijagnostička para, audit.json i četiri arhivska GND18 DNS traga. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python sharp.py; python diagnostic.py 48 8 .0025 1 a1_48.json archive/a1_48.json (analogno 32 i A=.5, archive/a05_32.json ili archive/a05_48.json). Binarni ZIP lokalno isporučen, nije prenesen u GitHub. Nema promjena PDF-a ili runtimea. Sljedeće: zadržati projekcijski potencijal za F(t), izravno intervalno evaluirati neperiodički filtrirani Picardov član i putanju; smanjiti konzervativni zbroj normi samo uz dokazne Gramove ograde, ne primjenjivati empirijski faktor 23% na R³. Globalna regularnost UNKNOWN.
