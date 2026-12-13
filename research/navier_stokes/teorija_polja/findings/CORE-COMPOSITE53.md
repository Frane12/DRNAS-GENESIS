# CORE-COMPOSITE53 — kolektivni donorski lanac i zajednički vremenski sat
13.12.2026. Nastavak [COMPOSITE52](CORE-COMPOSITE52.md), COMPOSITE43–51, TAIL30. Neforsirani nestlačivi 3D NS, ν>0. R³ OPEN. Analitički identiteti uz glatko rješenje i odgovarajuće norme; numerika periodički Fourier–Galerkin RK4, ne intervalni certifikat. Native CORE NOT_RUN.

## Egzaktni lanac
Za k_j=2^j k0 neka W_j=clip((|ξ|²/k_j²−1)/3,0,1), F_j=<u,W_j u>/2, J_j=<W_j u,N(u)>, D_j=ν<∇u,W_j∇u>, N=−P_Leray[(u·∇)u]. F_j'=J_j−D_j. Za j<l, G_(j,l)=F_j−F_l=Σ_(m=j)^(l−1)(F_m−F_(m+1))≥0. Egzaktno G'=J_j−J_l−(D_j−D_l), D_j−D_l≥2ν k_j² G, jer je potpora W_j−W_l u r≥k_j.
Na [s,t], 0<μ≤2νk_j², w(v)=exp(−μ(t−v)), A_m=∫_s^t w J_m:
A_l=A_j+w(s)G(s)−G(t)−∫_s^t w[(D_j−D_l)−μG]≤A_j+w(s)G(s)−G(t).
Unutarnji rubni prijenosi teleskopiraju samo uz isti sat. Za isti sat uzeti minimum valjanih gornjih ograda iz više rubnih skala, ne zbroj. Ovaj identitet ne tvrdi da se triadne interakcije odvijaju samo između susjednih ljuski. Na srednje-nultom 2π T³, k0≤1/2 daje W0=1 na nenultim modovima i J0=0; na R³ nema pozitivne minimalne frekvencije. Ni globalna zaliha E0 ni ovaj potpisani impuls sami ne kontroliraju kritični faktor k_l/ν². NS skaliranje u_a(x,t)=a u(ax,a²t) daje E_a=a^(-1)E, kritični C nepromijenjen.

## Izvršeni pokusi
Šest novih izvršenja istih obitelji kao 52, aktivna/obrnuta faza i mješovito seed4701, N=24/32/40; strogi 2/3 rez, puni projicirani rotacijski operator, RK4. K=.5,1,2,4,8,16; osam lanaca po putanji, prozori duljine ≤1/(ν k_l²). 20562 preklapajuća prozora, 574 puna viskozna prozora, 3905 s pozitivnim ulazom i izlazom. 14202 s pozitivnim izlazom, 4735 s pozitivnim ulazom. Maksimalni teleskopski defekt 2.7755575615628914e−17, max endpoint defekt .0007605817039006979, min uzorkovana rezerva .002034902846383765; nema opažene povrede izlazne ograde. Eksponencijalna kvadratura komadno-linearne interpolacije, ne rigorozno zaokruživanje.
|N|ν|dt|T|obitelj|prozori|puni|poz. ulaz i izlaz|max izlaz|
|---|---|---|---|---|---|---|---|---|
|32|.001|.005|.12|active|168|0|0|.0722709909272|
|32|.001|.005|.12|reverse|168|0|0|.0095075804646|
|32|.001|.0025|.12|active|168|0|0|.0722709910149|
|40|.001|.005|.12|active|168|0|0|.0721864249979|
|24|.05|.02|1.32|mixed|9945|287|1627|.0014829705842|
|32|.05|.02|1.32|mixed|9945|287|2278|.0222865999425|
N24/N32 mixed nisu prostorno konvergirani. Aktivna obitelj nema pune viskozne prozore. Brojevi nisu nezavisni pokusi. Reprodukcija: DRNAS_COMPOSITE53.py s DRNAS_COMPOSITE47.py i DRNAS_COMPOSITE51.py (lokalno isporučeni u razgovoru); kompletni JSON i skripte 47–53 ugrađeni su u lokalno izrađeni PDF 5.0 (382 str., 9 novih + 373 arhivske). Binarni PDF i prilozi nisu uploadani u main.

## Sljedeća obveza
COMPOSITE54: apriorna kontrola vanjskog ulaza A_j na kritičnoj skali, ili relativna kontrakcija kroz sve dovoljno fine prozore; prefilled rep, pune viskozne ekskurzije pri maloj ν, neovisna prostorna/vremenska rafinacija, R³ rezidual. Ne pretpostaviti univerzalni pad koherencije ili prestanak obnove. R³ OPEN.
