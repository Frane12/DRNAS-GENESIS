# FT31-G — višestruka obnova i konačan budžet u egzaktnoj posmičnoj klasi
11.12.2026. | Nastavak FT31-F; prethodne dopune u [registru B–F](FT31-B-F-RENEWAL-LEDGER.md). R³ UNKNOWN, native Core NOT_RUN.

## Analitički nalaz
Na T³=[0,2π]³, normalizirana prostorna mjera, neforsirani nestlačivi NS. Posebna egzaktna klasa u=(U(y,t),0,w(x,y,t)), U=A exp(−νt)sin y; w_t+U w_x=νΔ_xy w. Tlak može biti prostorno konstantan. G=||ω||₂²=||U_y||₂²+||∇w||₂²; P=||∇ω||₂². Deriviranjem jednadžbe w i integracijom transportni član nestaje, a miješani član daje G'=−2νP−2∫U_y w_x w_y. Zato (log G)'≤||U_y||∞=|A|exp(−νt) za G>0. Na n disjunktnih intervala s G(b)/G(a)≥γ>1: n log γ≤|A|/ν, pa je konačan broj obnova fiksne relativne veličine. Na torusu P≥G daje i strožu ogradu (log G)'≤|A|exp(−νt)−2ν. Integriranjem pozitivnog dijela dobiva se budžet |A|/ν−2−2log(|A|/(2ν)) za |A|>2ν, inače nula. Ne ograničava broj proizvoljno sitnih oscilacija. Posmična klasa nije netrivijalno konačnoenergetsko polje na R³. Ne generalizirati na opći 3D tok s dinamičkim povratnim napajanjem posmika.

## Tri egzaktno ograđena porasta
A=1.5, ν=.003, w0=1.45cos(x+2sin y)+.74cos(3x+2sin y)+.48cos(4x+8sin y)+.68cos(7x+.5sin y). Početni podatak odabran numeričkom pretragom i optimizacijom, ne slijepi holdout. Za svaki pozitivni x-mod k rješava se linearni beskonačni Fourierov sustav u y; realni koeficijenti početnog cos(kx+a sin y) dobivaju se iz Besselovih J_l(a). Certifikat koristi racionalne ograde početnih koeficijenata i repa, M=48, h=1/100, red 5, punu konvoluciju reziduala s rubnim modovima ±(M+1), racionalni korijeni i eksponencijalne ograde.
Za modalnu pogrešku e definirati ||e||_k²=k²||e||₂²+||∂y e||₂². Transportni član je antisimetričan, ostaje član s U_y; 2k|<e_y,U_y e>|≤||U_y||∞||e||_k². Difuzija nepozitivna. Dakle (||e||_k)'≤|A|/2 ||e||_k+||R||_k. H¹ modalna pogreška kontrolirana faktorom exp(6)<(11/4)^6 na [0,8]. Rezidual se omeđuje zbrojem apsolutnih Fourierovih koeficijenata s težinom k+|l| i apsolutnim vremenskim polinomskim koeficijentima, uz zasebnu ogradu eksponencijalne pogreške. Besselovi početni koeficijenti omeđeni alternirajućim redom s kontroliranim repom. Nema plivajućih DNS premisa.
Za osam vremena donosimo prema van zaokružene racionalne granice na 10^-8 (stvarni racionalni izlaz skripte cert.json ima veći broj znamenaka):
|t|G donja|G gornja|
|---:|---:|---:|
|0|24.17784999|24.17785001|
|.5|20.15467867|20.17343016|
|1.62|24.57767304|24.66088291|
|2.54|23.01350439|23.10750509|
|3.6|24.32903344|24.41045726|
|5.2|22.15458177|22.89586454|
|6.93|23.62761319|24.09285482|
|8|22.40400093|22.75182455|
Sedam strogih usporedbi (četiri pada, tri porasta >1%). Intervali relativnih porasta približno 21.83–22.36%, 5.29–6.07%, 3.20–8.75%. To su razlike vrijednosti na krajevima intervala, ne certifikat monotone evolucije između njih. Puna kontinuirana periodička posmična klasa, ne opći 3D ni R³.

## Numerička provjera
Četiri puna periodička nelinearna Fourier-Galerkin RK4 pokretanja do t=8; 2/3 rez, projekcija i volumenom normalizirane norme. Perturbacija ima 1% L² norme osnovnog polja i razbija posmičnu simetriju. Svih 698 spremljenih uzoraka prolazi FT31-F ograde i potpisanu enstrofijsku bilancu u numeričkim tolerancijama; uzorci iz iste putanje nisu neovisni pokusi. Tri dovršena pozitivna intervala na N48 bez perturbacije; po dva dovršena na N48/N64 s perturbacijom i treći interval rasta otvoren na kraju horizonta. Na N64 pri dt=.0125 treći uzorkovani interval rasta od t=4.6125 do 8 ima omjer G 1.487515; G(8)=35.126156. To nije dokaz da faza rasta traje dalje, ni singularnost. Na N64 vremenska razlika G do .08749% na 55 zajedničkih uzoraka. N48→64 razlika G do 7.644%; visokofrekvencijski udio G iznad N/4 doseže .31722 čak na N64 s finijim dt. Prostorna konvergencija NIJE uspostavljena; u idućem ciklusu prioritizirati N96/128 i neovisnu promjenu dt, te nastavak do stvarnog obrata uz checkpoint. Maks. defekt I 8.882e−15, divergencija u normaliziranim Fourier koeficijentima 1.645e−17. Modalni pregled odnosi se na odabrane x-valove; u perturbiranom toku i drugi modovi mogu biti značajni.

## Reprodukcija i status
Lokalni izvorni ZIP sadrži candidate.json, certify.py, cert.json/log, dns.py, dns.jsonl/log, audit.py/json, screen.py/json, refine_screen.py, optimize.py, modal_trace.npz, bench.jsonl, FINDING.md. Veličina 532275 bytes, 16 stavki, CRC PASS, SHA256 8e5ecd9672bbfb0b89115e9a0b75e44961c6b1dce7ddb621e8357b8c85f4321d. U ovom integracijskom ciklusu ponovno izvršeni audit.py (698 uzoraka, 7/7 strogih usporedbi PASS) i python certify.py 48; novi racionalni JSON bajt-za-bajt identičan izvornom cert.json, SHA256 946cfafa135dc007e65cc7a400d8d10cac9b8746957199322e117c30f2c317ad. Nema novog DNS pokretanja.
Ključni reprodukcijski izvori preneseni u evidence/FT31G (certify.py, dns.py, audit.py, candidate.json); iz te mape: python certify.py 48 > cert.json; python dns.py dns.jsonl 48,.025,8,0 48,.025,8,.01 64,.025,8,.01 64,.0125,8,.01; python audit.py. DNS program dodaje zapise u izlaznu datoteku, koristiti novu praznu datoteku. Za DNS i audit trebaju NumPy/SciPy. Za egzaktni certifikat dovoljna je Python standardna biblioteka. Pretraživački tragovi i veliki originalni ZIP ostaju lokalni; ne tvrdi se njihov binarni prijenos. Neovisna PDE recenzija PENDING, zasebna CI/Core NOT_RUN, R³ UNKNOWN.
