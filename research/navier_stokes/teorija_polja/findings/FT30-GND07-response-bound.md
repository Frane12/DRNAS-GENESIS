# FT30-GND07 — ograda brzine odziva i materijalne zakrivljenosti
11.12.2026. | nastavak FT30-GND06 (01b9df96717e8049e4df7f5d443a58070df54b64). Analitičke ograde, arhivski audit i novi kratki periodički pilot. R³ globalna regularnost UNKNOWN.

## 1. Egzaktni identitet
Za v=G_l*u, w=curl v, q=|w|>0, xi=w/q, D_v=∂t+v·grad, b=D_v w, c=D_v²w, beta=D_v log q:
D_v beta = (w·c+b^T(I-2xi xi^T)b)/q².
Refleksija ima normu 1, pa |D_v beta|<=|c|/q+|b|²/q². Razvijanjem materijalne derivacije:
b=w_t+(grad w)v,
c=w_tt+2(grad w_t)v+(Hess w)[v,v]+(grad w)(v_t+(grad v)v).
Ovo uključuje sve članove filtriranog i projekcijskog modela ako se vremenske derivacije uzmu iz njegova stvarnog RHS. q=0 je degeneracija log stope. Jedinice b T^-2, c T^-3, M T^-2.

## 2. Kontinuumska ograda brzine na fiksnoj skali
Za glatki neforsirani nestlačivi NS na R³, U0=||u(0)||₂, energija daje ||u(t)||₂<=U0. Za fiksni Gaussov filtar G_l(x)=l^-3 G_1(x/l), v=G_l*u:
w_t=-curl div(G_l*(u⊗u))+ν Δ curl(G_l*u).
Young/Cauchy daju uniformno
|D_v w| <= B_l = U0² (||curl div G_l||_{∞,op}+||G_l||₂ ||grad curl G_l||_{2,HS})+ν U0 ||Δ curl G_l||_{2,HS}.
Norme matričnih jezgri znače operator od Frobeniusova tenzora u vektor za prvi član, te L² normu Hilbert-Schmidt jezgri za preostale derivacije; mogu se rabiti veće konstante. curl div djeluje na tenzorski ulaz. Skaliranjem:
B_l = C_n U0²/l^5 + C_v ν U0/l^(9/2)
s pozitivnim konačnim konstantama jediničnog filtra iz gornjih normi. ||u⊗u||_{L¹,F}=||u||₂². |q(t+h)-q(t)|<=B_l h slijedi iz integriranja b po filtriranoj putanji i obrnute trokutne nejednakosti. Za prvi prag |log(q(t+h)/q(t))|>=η>0:
T_eta >= q(t)(1-exp(-η))/B_l
dok postoji promatrana putanja; ako nema događaja T_eta=∞. Ako B_l=0 nema promjene. Ako q(t)>0, do vremena q(t)/(2B_l) sigurno je q>=q(t)/2. Ograda ne zahtijeva gornju granicu nefiltriranih gradijenata, ali vrijedi samo za filtrirani odziv na fiksnoj l>0. Divergira kao l→0, ne isključuje singularnost. Na torusu analogno vrijedi uz periodične jezgre ili dolje navedene Fourierove sume preko svih modova. Nema neovisne brzine propagacije tlaka u nestlačivom modelu.

## 3. Konačna spektralna ograda M
Za periodički Galerkinov sustav na [0,2π]^3 s normaliziranom L² normom, retained K simetričan, G_k=exp(-l²|k|²/2), U0=||u(0)||₂, energija monotonija. Definiramo:
C_j=(sum_K |k|^(2j) G_k²)^(1/2), S_j=sum_K |k|^j G_k,
A_j=U0 C_j,
V_j=U0² S_(j+1)+ν U0 C_(j+2),
W=U0²(suma_K |k|²)^(1/2)+ν Kmax² U0,
W2=2U0 W S_2+ν W C_3.
Dokaz: Fourier koeficijent advektivne nelinearnosti u divergencijskom obliku nakon Leray projekcije ima normu <= |k| U0² (Cauchy konvolucije i nestlačivost), derivirani kvadratni član <=2|k|U0||u_t||₂. Parseval daje ||u_t||₂<=W. Stoga ||grad^j v||∞<=A_j, ||grad^j v_t||∞<=V_j, ||w_tt||∞<=W2; grad tenzori s Frobeniusovim normama, curl k× ima normu |k|. Iz materijalne formule:
B=V_1+A_2 A_0,
D=W2+2 V_2 A_0+A_3 A_0²+A_2(V_0+A_1 A_0).
|b|<=B, |c|<=D. Ako je q0=q(t)>0, za 0<=h<=H=q0/(2B):
M=2D/q0+4B²/q0² je stvarna apriorna ograda |D_v beta| na tom intervalu (B>0).
GND06 donja ograda odziva uz M se koristi kao min(H,2η/(|beta0|+sqrt(beta0²+2Mη))). B je uniforman pri uklanjanju cutoffa za fiksnu l jer se Gaussove sume konvergiraju; W i D nisu uniformni u Kmax. Floating evaluacija ovih analitičkih formula nije intervalni certifikat numeričke trajektorije. Za stvarni PDE bez Q kontinuumska ograda iz §2 ne uključuje umjetni rezidual; konačni model ovdje se kontrolira iz Q-projiciranog ODE.

## 4. Arhivski audit i novi pilot
Ponovno pročitana dva izvorna ZIP-a GND03 i GND04 (CRC PASS). Pet putanja, 2980 valjanih uzoraka, l=.30, U0=1, η=.1. Među 2213 početnih uzoraka koji imaju kasniji uzorkovani odziv u valjanoj uzastopnoj putanji, nema kršenja direktne donje ograde. Ovo je očekivana, slaba kontrola: događaji su uzorkovani, prozori se preklapaju, nema certificirane numeričke greške.
| slučaj | N | nu | B | D | medijan M | medijan direktne donje granice | medijan donje granice iz M |
|---|---:|---:|---:|---:|---:|---:|---:|
|TG|24|.02|19793.91|1.7777e7|7.7654e8|6.94e-6|1.60e-5|
|TG|32|.02|23494.21|4.4084e7|1.11996e9|5.85e-6|1.34e-5|
|random|24|.02|19793.91|1.7777e7|7.9275e8|6.87e-6|1.59e-5|
|random|24|.08|19902.11|1.8124e7|1.5002e9|4.97e-6|1.15e-5|
|random|32|.08|23609.65|4.4918e7|2.1592e9|4.18e-6|9.62e-6|
Najraniji uzorkovani događaji .15 za TG i .05 za random; ne procjenjujemo stvarni prvi međuužorački događaj. Ograde su mnogo pregrube u odnosu na promatrana vremena.

Nova kratka dijagnostika (t=0..0.2, izlaz .01), 7 izvršenih periodičkih punih nelinearnih Galerkin pokusa: TG i random isti početni uvjeti kao GND03, oba N24/.01, N32/.01, N32/.005; shear N16/.01. Nema novih neovisnih seedova. 24 čestice prate v, q>=.2, ||u0||₂=1, Gauss l=.30. Iz stvarnog ODE u_t i tangentnog u_tt računaju se b,c i D_v beta, uspoređeno s centralnom razlikom na dijagnostičkom koraku .01. Svaki 504 valjana uzorka; ukupno 3528. Shear max |beta+ν|=1.35e-16, max |D_v beta|=6.44e-17 (egzaktno 0).
| polje | N/dt | max |b| | max |c| | max |D_v beta| | MAE centralna razlika |
|---|---|---:|---:|---:|---:|
|TG|24/.01|.852775|3.56705|1.325351|8.01e-5|
|TG|32/.005|.852770|3.56705|1.325351|8.00e-5|
|random|24/.01|4.594676|17.31558|8.734697|7.82e-4|
|random|32/.005|4.594676|17.46105|8.755277|8.16e-4|
Upareni MAE D_v beta (504 uzorka): TG prostorno 5.34e-5, vremenski 8.34e-10; random prostorno .07155, vremenski 7.83e-8. Prostorna greška nije zatvorena, posebice random. Globalni M reda 1e9 nije praktična prognoza (lokalne izmjerene zakrivljenosti reda 1–9). Ne zamijeniti izmjereni maksimum certificiranim supremumom.

## 5. Sljedeći prioritet: lokalni rezidualni certifikat
Alternativa za prag q bez pregrube globalne M. Za solenoidalni polinom p(t) s neovisno certificiranim L² odstupanjem r(t)>=||u-p||₂ (FT28-A02 tip ograde), filtrirana referenca v_p=G*p i referentna putanja Y(t), z(t)>=|X-Y|. Ako Y' = v_p(Y), z'<=||grad v_p||∞ z + C0 r u smislu gornje Dini derivacije; za približnu Y dodati |Y'-v_p(Y)|. Odatle |q_u(X)-q_p(Y)|<=C1 r+||grad curl v_p||∞ z. Na fiksnoj l C0,C1 su L² norme jezgri (ili Fourier C_j). To daje interval za q iz referentne evolucije, bez točkaste ograde M; certificiranje praga zahtijeva da intervali isključuju prag na svim ranijim vremenima, ili sigurno prelaze prag u određenom trenutku. Ovo je izvedena alternativa, nije numerički certificirana u ovom ciklusu.

## Reprodukcija
DRNAS_FT30_GND07_M_bound.zip, SHA256 b90c8cef902a8b89468ee562d6c0dba76afc35cfae952b75a104ff1679a7750d, CRC PASS, 19 datoteka. audit.py prima GND04 ZIP i GND03 ZIP; pilot.py N dt nu case; pilot_results.json, pairs.json, results.json, sedam NPZ (D stupci q,beta,D_v beta,|b|,|c|), logovi. Binarni ZIP lokalno isporučen, nije prenesen u repo. Nije pokrenut zasebni Core/CI niti mijenjan glavni PDF. Sljedeće testirati lokalni rezidualni certifikat uz kontrolu putanje i više skala, nove nezavisne početne podatke, bez ponavljanja ovih pokusa bez nove dijagnostike.
