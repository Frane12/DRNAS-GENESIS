# FT30-GND20 — neperiodički nelinearni integral i intervalna putanja
11.12.2026. | nastavak GND19. Lokalni racionalni račun na cijelom R³ za zadani Gaussov početni oblik, uz analitičke premise GND18/19. Odvojene periodičke numeričke kontrole. Globalna regularnost R³ UNKNOWN.

## 1. Analitički okvir
U je trostruki Gaussov solenoidalni podatak GND15–19, u0=A U, ν=.08, ℓ=.3, X0=(.2,.1,.3). v(s)=exp(νsΔ)U, p0=A v, F(s)=(v·∇)v, d=-A²∫_0^t exp(ν(t-s)Δ)P F(s) ds, p=p0+d. P je puni Leray na R³. Iz GND19, ||u-p||₂≤r(t), ||d||₂≤D(t)=A²(f0 t+K0 t²/2). r(t) je GND18 komparator s pooštrenim GND19 konstantama (sve nenormirane L²). Pretpostavke relativne energije: glatko rješenje dok postoji ili Leray–Hopfovo rješenje uz glatku solenoidalnu referencu i opravdano testiranje. Nema pretpostavke globalne glatkoće.
Budući da curl P F=curl F i toplinski operator i filtar komutiraju s curl, egzaktno
curl(Gℓ*p)/A = curl(Gℓ*v)(t) - A∫_0^t curl(G_{sqrt(ℓ²+2ν(t-s))}*F(s)) ds.
Ovo omogućuje lokalnu evaluaciju vrtložnosti bez eksplicitne neperiodičke Poissonove inverzije. Tlak nije uklonjen iz dinamike brzine niti rezidualne ograde.

## 2. Egzaktni Gaussov integrand
Za svaki uređeni par početnih Gaussovih vrtloga i,j, u_i(s,y)=K_i exp(-b_i |y-c_i|²/2) U_i(y), U_i=-b_i (y-c_i)×a_i, b_i=1/(σ_i²+2νs), K_i=(σ_i² b_i)^(3/2). Polinom advektivnog produkta je
F_ij(y)=-b_j [U_i(y)×a_j+ (U_i(y)·(c_i-c_j)) U_j(y)]
uz Gaussov faktor para i K_i K_j. Koristi se U_i·(y-c_i)=0. Polinom je stupnja ≤2. Za w=ℓ²+2ν(t-s), β=b_i+b_j, m=(b_i c_i+b_j c_j)/β, D=1+βw, n=(x+wβm)/D, V=w/D, konvolucija je prefaktor
K_i K_j D^(-3/2) exp(-b_i b_j |c_i-c_j|²/(2β)-β|x-m|²/(2D))
puta očekivanje F_ij(Y) za Y~N(n,V I). Za linearne U_i, U_j, očekivanje kvadratnog člana računa se preko vrijednosti na n i V Σ ∂_k(U_i·(c_i-c_j)) ∂_k U_j. Prostorni gradijent n je I/D, V ne ovisi o x. Rotor konvolucije stoga je prefaktor puta [curl očekivanog polinoma + (-β(x-m)/D)×očekivani polinom]. Sumira se svih devet uređenih parova. Integracija po cijelom R³ je analitička, samo vremenski integral koristi intervalne sume. Nema prostornih repova ili periodizacije u ovom računu.
Za svaki t interval koristi se s=tθ, θ∈[0,1], kompozitna intervalna pravokutna suma (8 ili 16 jednakih podintervala). Svaki interval uključuje sve vrijednosti integranda na tom podintervalu, ne samo uzorke. Račun prema van cjelobrojnim intervalima mreže 10^-14: zbrajanje, množenje, dijeljenje, sqrt integer isqrt; exp(-x) monotonost, redukcija x/2^n≤1/2, alternirajući Taylor 16/17 i kvadriranje prema van. π donja granica 3.14159 zasebno racionalno provjerena Machinovom formulom u auditu. Naslijeđene GND18/19 konstante iz bounds.json/sharp.json; nisu iznova neovisno izvedene ovim checkerom.

## 3. Stvarna filtrirana putanja
X'=Gℓ*u(X). Za svaki prethodno omeđeni X(t_j), iz energije ||u||₂≤A B0 i ||Gℓ||₂=C0, cijela putanja na δ leži u komponentno proširenoj kutiji X(t_j)±C0 A B0 δ. Na toj kutiji evaluiramo filtriranu toplinsku brzinu i proširujemo svaku komponentu za C0(r(t_{j+1})+D(t_{j+1})), iz GND19. Integriranje intervala brzine daje X(t_{j+1}) i užu kutiju cijelog segmenta: dodaj X(t_j) interval od min(0,δv_min) do max(0,δv_max) po komponenti. Indukcija kontrolira stvarni X, bez budućih DNS podataka i bez pretpostavke da je toplinska putanja stvarna. Na kutiji cijelog segmenta evaluiramo prethodni rotor, normu i dodajemo ±C1 r/A za q/A. C1=C0/ℓ (GND15); grubi C0<1,C1<10/3; profinjeni C0<.913,C1<3.044, racionalna nejednakost iz C0=(4πℓ²)^(-3/4) i π>3.14159. Profinjeni račun zasebno evaluira točku t_{j+1} na krajnjoj kutiji. Sve ograde za cijeli segment, ne samo čvorove.
T_1%=inf{t≥0: |q(t)-q(0)|≥q(0)/100}, q=|curl(Gℓ*u)(X)|. q0/A racionalni interval [140641188927807/50000000000000,140641188927863/50000000000000]. Rani segmenti strogo unutar praga pomoću suprotnih krajeva q0 intervala; kasni pad/upad strogo izvan praga. Kontinuitet filtriranog q daje stroge granice T. Za Leray–Hopf zaglađeno polje vremenski kontinuirano lokalno i prostorno Lipschitzovo zbog fiksnog filtra i slabe L² kontinuiranosti/energetske ograde. Nije nefiltrirana materijalna putanja. Jedinice: r nenormirani L^(5/2)/T, C0 L^(-3/2), C1 L^(-5/2), q T^-1. Rezultati uvjetovani valjanošću implementiranih intervalnih i analitičkih premisa.

## 4. Racionalni rezultati
| A | δ | θ podintervala | strogi donji kraj | strogi gornji kraj |
|---:|---:|---:|---:|---:|
|.1|.001|8|.019|.023|
|.1|.0005|16|.020|.0215|
|.25|.001|8|.016|.024|
|.25|.0005|16|.017|.0215|
|.5|.001|8|.013|nije zatvoren do .03|
|.5|.0005|16|.0135|nije zatvoren do .04|
|1|.001|8|.008|nije zatvoren do .03|
Sedam izvršavanja, 273 segmentna zapisa. Četiri obostrana intervala, ali samo dvije različite amplitude; tri jednostrane negativne kontrole oštrine, ne dokaz nepostojanja odziva. Fini A=.1 rane/kasne racionalne rezerve q/A 1513009360221/5000000000000000 i 2109874934037/5000000000000000. Fini A=.25 20752909944733/25000000000000000 i 14076073640963/25000000000000000. Sve pozitivne. Najbolja kasna rezerva za A=.5 u finom računu je približno -.00354270, za A=1 u grubom -.02315357; nema obostranog certifikata tih amplituda. Fini račun A=.25 povećava amplitudu obostrano certificiranog R³ odziva 25000x prema GND16 A=10^-5, ne znači 25000x veća složenost ili dokaz univerzalnosti. Ista geometrija, ν i ℓ.

## 5. Odvojene numeričke kontrole
Tri nova puna nelinearna periodička Fourier-Galerkin RK4 pokretanja (B=8) za A=.25 na N32/48 dt=.0025 i N48 dt=.00125; sva daju prvi uzorkovani odziv .020. Na N48 max pogreška q toplinske/Picard reference .0033043174/.00005659197 do H=.05. Dodatno A=.1 N32 dt=.0005, H=.025, prvi uzorkovani DNS i Picard odziv .021 (toplinski .023). Stari grubi GND17 A=.1 uzorci prelaze prag prvi put na .0225, prethodni uzorak .020; to je kompatibilno s finim intervalom, ne točno vrijeme odziva. Pet arhivskih tragova GND17/18 i četiri nova DNS traga korišteni za 272 usporedbe q/A s pripadnim segmentnim ogradama, 0 opaženih povreda (tolerancija 1e-10); brojevi uključuju ponavljanja. Devet neovisnih plivajućih kontrola integranda na t=0,.015,.03, s=0,t/2,t, izravnom Gauss-Hermite kvadraturom deriviranog konvolucijskog kernela; max odstupanje od sredine racionalnog intervala 4.29e-14. Nije neovisna egzaktna implementacija niti dokaz periodizacijske pogreške. Periodički DNS nije dokaz R³. Nema novog viskoznog, skalnog ili geometrijskog sweepa; zasebni Core/CI NOT_RUN.

## Reprodukcija
DRNAS_FT30_GND20_R3_nonlinear_interval.zip, 81513 bytes, CRC PASS, SHA256 fd9c134ceee2f5d5da6bcd4315d743ae831e76d1c65794c81355ba4a522a920c. cert_coarse.py A .001 8 .03 (A=1/10,1/4,1/2,1); cert.py A .0005 16 .03 (A=1/10,1/4), cert.py 1/2 .0005 16 .04. Naslijeđene bounds.json,sharp.json. DNS: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python dns.py 48 8 .00125 .25 dns_a025_48fine.json (ostali A=.25 iz tablice); A=.1: python -c "from dns import run; import json; open('dns_a01_32fine.json','w').write(json.dumps(run(32,8,.0005,.1,H=.025)))". python audit.py. Paket, sedam certifikata, četiri nova DNS traga, pet arhivskih tragova i audit lokalno isporučeni; binarni GitHub prijenos nije izvršen. Nema izmjene PDF-a/runtimea.
Sljedeće: reducirati r za A=.5/1 višim Picardovim članom ili oštrijom filtriranom Duhamelovom ograničenom normom pogreške; zasebno pooštriti brzinu putanje iz projiciranog Duhamelova člana. Ne primjenjivati empirijske faktore iz GND19. Nakon toga neovisna egzaktna revizija i novi R³ početni oblici, ν i ℓ. Globalna regularnost R³ UNKNOWN.
