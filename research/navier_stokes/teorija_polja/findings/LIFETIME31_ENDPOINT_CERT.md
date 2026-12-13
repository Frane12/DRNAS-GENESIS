# LIFETIME31 — krajnji kontrast, prijenos PDE pogreške i posmični protuprimjer
13.12.2026. Nastavak [TAIL30](TAIL30_TWO_HIGH.md), RAW08/#416, SHARP27–28, GAMMA29, COMPOSITE43–46. Egzaktne analitičke relacije, zaseban PWL replay i periodička DNS. R³ opća regularnost OPEN.

## 1. Egzaktni endpoint funkcional
Za fiksne K, ν>0 i donor iz TAIL30, Z=<u,Vu>/2, P=Z'+λZ, τ=1/(νK²), y=Z_+, T4*=sup F_{K/4}, F_r=||P_{>=r}u||²/2. Na glatkom intervalu [0,T], A_K=I_K/T4* ako T4*>0, inače 0. I_K je supremum pozitivnog dijela eksponencijalnog integrala P preko prozora duljine <=τ unutar pozitivnih izleta Z. Egzaktno ∫_s^t e^(−λ(t−r))P(r)dr=Z(t)−e^(−λ(t−s))Z(s), a
I_K=sup_{0<=s<=t<=T,t−s<=τ}[y(t)−e^(−λ(t−s))y(s)]_+.
Ako y(t)=0 doprinos je 0; ako je t pozitivan i između s,t postoji nula, zamijeni s posljednjom nulom: novi izraz y(t) nije manji i prozor je kraći. Nulu kao početak uzeti u limesu ako definicija koristi strogi Z>0. To je kontrola cijelog potpisanog izvora, ne samo bliskog dijela COMPOSITE43. Ne treba numerička kvadratura P, ali treba kontrola u.

## 2. Prijenos verificirane pogreške
Za kontinuirane solenoidalne putanje u,v i isti V, neka H=sup||P_{>=K/4}v||₂, δ=sup||P_{>=K/4}(u−v)||₂, c=||V||∞=15/16. Polarizacija daje sup|Z(u)−Z(v)|<=cδ(H+δ/2)=e_z. Pozitivni dio je 1-Lipschitz i eksponencijalna težina <=1, pa |I_K(u)−I_K(v)|<=2e_z. |sqrt(2T4*(u))−H|<=δ. Za H>0, η=δ/H<1:
max(0,A_K(v)−c(4η+2η²))/(1+η)² <= A_K(u) <= (A_K(v)+c(4η+2η²))/(1−η)².
Homogeni H¹ certifikat e_grad daje δ<=4 e_grad/K. Vrijedi na R³ s fizičkim normama; ne miješati normiranje s T³. Za prag g i A_ref<g dovoljan budžet η<2(g−A_ref)/(4c+2g+sqrt((4c+2g)^2+4(2c−g)(g−A_ref))) za g<2c. Ako H=0 ili η>=1 ne koristiti normaliziranu gornju ogradu bez zasebne donje ograde nazivnika.
Iz uzoraka je potrebna dodatna interpolacijska ograda. Ako e_Z,e_B uniformno ograđuju razliku pravog Z,F_{K/4} i interpolanata, I_interp+2e_Z<g(B_interp*−e_B), B_interp*>e_B, certificira prolaz; I_interp−2e_Z>g(B_interp*+e_B) certificira povredu. Na segmentu h, dokazan |Z''|<=M daje interpolacijsku pogrešku <=Mh²/8, dok samo |Z'|<=L daje <=Lh/2. Međumrežna razlika nije takva ograda.
PWL algoritam: umetni nule Z, formiraj y. Za fiksni t minimum e^(λs)y(s) je na čvoru ili s=max(0,t−τ), jer je derivacija po s proporcionalna m+λy(s); za m>=0 nenegativna, za m<0 eventualni unutarnji kritični trenutak je maksimum. Za fiksni čvor s maksimiziraj y(t)−e^(−λ(t−s))y(s) na svakoj dopuštenoj linearnoj dionici: krajevi i eventualna unutarnja nula m+λe^(−λ(t−s))y(s)=0. Na s=t−τ funkcija je komadno linearna u t. Obuhvaća supremum PWL interpolanta, ne PDE. Numerika obične plivajuće aritmetike.

## 3. Egzaktan konačnoskalni protuprimjer (T³, ne R³)
Na torusu [0,2π]^3 s normaliziranim prosjekom, K=8, ρ=1/16, ν=2/5, neka je u=(A exp(−νt)sin y,0,Re(exp(i9x) f(y,t))). Nestlačivost i neovisnost o z daju egzaktno rješenje punih NS s konstantnim tlakom ako f_t=−i9A exp(−νt)sin y f+ν(f_yy−81f), f(0)=1. Linearna jednadžba je globalno glatka, energija ||f||² opada. Posmik je na |k|=1<K/4=2; skalarni dio ima |k|²=81+n² i obje donorske težine U=1. T4*=1/4 egzaktno, Z(0)/T4*=5/192. Nema sile.
Odaberi A=100000 i reskaliraj r=9At, d=ν/(9A), f_r=−i e^(−dr)sin y f+d(f_yy−81f). Referenca g=e^(−ir sin y) ima normu 1. Razlika uz disipativni operator i |1−e^(−dr)|<=dr daje ||f−g||₂<=d∫_0^β(81+2r+r²)dr=d(81β+β²+β³/3) jer ||g_yy||₂<=r+r². Na β=32 to je 2726/421875=.00646162962963.
Fourierova raspodjela p_n=|g_hat(n)|² ima sumu 1, moment m2=β²/2 i m4=β²/2+3β⁴/8 po Parsevalu. Za n²>=175 vrijedi W=1. Cauchy daje sum_{n²>=175} p_n >= (m2−175)²/m4=113569/393728=.2884453226593. Budući da ||f||<=1 i ||V||∞=15/16, razlika Z(f)/T4*−Z(g)/T4* po apsolutnoj vrijednosti <=(15/8)||f−g||. Za par s=0,t=β/(9A)=1/28125<τ=5/128, endpoint funkcional iz §1 je barem
A_K >= 113569/393728 − 17/192 − (15/8)(2726/421875) = 2079490309/11073600000 > .18778810.
Ako je bilo nule Z, zadnja nula samo povećava dopušteni impuls. Za oba d0=31/32 i 19/8 pragovi TAIL30 su manji od (1−4ρ)/8=3/32=.09375. Dakle stroga povreda praga u punom periodičkom PDE, bez numeričke pretpostavke. Racionalna aritmetička kontrola:
```python
from fractions import Fraction as F
K=8; kx=9; rho=F(1,16); nu=F(2,5); A=100000; beta=32
cut=(2*K)**2-kx*kx
m2=F(beta*beta,2); m4=m2+F(3*beta**4,8)
p=(m2-cut)**2/m4
eta=nu/F(kx*A)*(kx*kx*beta+beta**2+F(beta**3,3))
W0=F(kx*kx-K*K,3*K*K)
lower=p-W0-2*(1-rho)*eta
assert m2>cut and F(beta,kx*A)<1/(nu*K*K)
assert lower==F(2079490309,11073600000) and lower>F(3,32)
```
Dokaz koristi standardni energetski estimate linearne jednadžbe i Parseval, ne SAT. Nije protuprimjer globalnoj regularnosti, R³ ekstrapolacija ni povreda limsup kriterija duž iste fiksne putanje. Posmik je namjerno vrlo velik. Ne proturječi SMOOTH10 apsolutnoj asimptotskoj kontroli udaljenog rada uz fiksni E0. A je brzina, g, A_K i η bezdimenzijski.

## 4. Numerička provjera
Arhiva SHARP27: 71 jedinstvena snimka, 11 konfiguracija, 22 serije oba donora K8. T4 nije pohranjena, pa I/E0<=A_interp<=I/max B_sharp na PWL podacima, ne na nepoznatoj punoj putanji. 22/22 gornje proxy procjene ispod svojih pragova; nijedna serija nema puni viskozni prozor. Max proxy .055080 (sharp) i .056074 (smooth); max neovisna kvadratura PWL reziduala 1.54e−17. 120 sintetičkih PWL kontrola uključuju promjene predznaka i kraće prozore: nema dense-grid vrijednosti iznad izračunatog maksimuma; max razlika .00916; sve provjere 2eps stabilnosti prolaze. Za iso64 sharp proxy .055080 relativni certifikacijski budžet η≈.000798; ilustracija, ne certifikat.
Posebna 2D3C obitelj numerički riješena preko linearnog Fourierovog ODE f_n'=−(9A exp(−νt)/2)(f_{n−1}−f_{n+1})−ν(81+n²)f_n. DOP853, M64, 401 uzorak T=.04. A=32,48,64,96,128,192: glatki A_K=.0195600,.0376304,.0575699,.0994254,.1402916,.2098545; oštri .0120404,.0299488,.0500244,.0923566,.1337907,.2044444. M96 i stroža tolerancija za A64,96: max razlika normaliziranog impulsa 8.4e−12, istodobno prostorno/vremensko pooštravanje ODE tolerancije, ne intervalni certifikat.
Puna 3D kontrola: u(0)=(A sin y,0,cos9x)+.03 u_random(seed2731), solenoidalni generator SHARP27. Početni udio z-ovisne energije visokog repa .00290219, bliska 2D3C obitelj, ali stvarna z-ovisnost. Puni neforsirani Fourier–Galerkin NS, strict 2/3, Leray, RK4, ν=.4, K8, τ=.0390625. T=.04 u četiri završene integracije; dodatni N64 A96 do .0175 oko maksimuma, jer prvi pokušaj punog N64 A96 prekoračio timeout. 76 snimki; F_{K/4} izravno mjerena. PWL rezultati:
| A | N | dt | T | sharp A_K | smooth A_K | max rel. energ. rezidual |
|---:|---:|---:|---:|---:|---:|---:|
|32|48|.000625|.04|.011857144|.019441840|4.52e−9|
|32|48|.0003125|.04|.011857091|.019441767|3.81e−10|
|32|64|.000625|.04|.011857139|.019441839|4.52e−9|
|96|48|.0003125|.04|.090838660|.097814159|2.99e−9|
|96|64|.0003125|.0175|.090838244|.097813743|2.57e−9|
A32 na kraju: relativna L² razlika dt/2 3.82e−7 (visoki rep 5.78e−5), N48→64 2.86e−5 (visoki rep .004333). Ukupna energija dominantno je niski posmik, pa navodimo zasebnu visokorepnu razliku. A96 common prefix: max |ΔZ_g|=2.38971e−5, max |ΔF4|=2.11442e−5; razlika A_K oko 4.16e−7. Oba praga prekoračena na uzorkovanoj putanji, ali A96 nema neovisno dt rafiniranje niti pun prozor na finijoj mreži. Nema kontinuumske ograde između snimaka, niti certifikata visokog repa. Opaženo Z>0 na svim snimkama ne dokazuje neprekidnu pozitivnost; §1 dopušta endpoint test bez te pretpostavke.

## 5. Provenance i sljedeći smjer
Pregledani main TAIL30, #416, SMOOTH10, NEAR11, SCHUR21, NEAR19–20, NEAR35, COMPOSITE43–46, INDEX i relevantni otvoreni PR-ovi. Početni HEAD eefef74749df853c2430f51217353756f727d9e8, provjera pred upis a47b57f4bb14fe2bd356a25b501fd2927be60a39. Lokalni DRNAS_LIFETIME31_reprodukcija.zip SHA256 7da82261edab3685e610a20de148ab3254aeebb11086857a8bd6b03dee8edd37, CRC PASS, s proof.py/json, replay.py, full_window.py, shear_exact_family.py, dns.py, arhivskim CSV, JSON snimkama i krajnjim Fourierovim poljima. ZIP nije učitan na GitHub. Reprodukcija: python proof.py; python replay.py --source archive; OPENBLAS_NUM_THREADS=1 python shear_exact_family.py; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python full_window.py --A 32 --n 48 --dt .000625 (varijante iz tablice; za zadnji red --T .0175). Prvi izlazi A32 imaju stariji naziv datoteke bez eksplicitnog A.
Novi native CORE nije pokrenut, dispatch nedostupan. Nema izmjene proof ledgera ni rasporeda. Stariji EXIT certifikati nisu ponovno auditirani u ovom ciljanom nastavku. Sljedeći prioritet: odvojiti egzaktni udaljeni impuls od bliskoga na svim skalama fiksne R³ putanje; koristiti §2 za certificirane referentne putanje, zatim apriornu ogradu. Nema dokazane univerzalne kontrakcije.