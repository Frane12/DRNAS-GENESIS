# FIELD — razmjena energije na materijalnim sučeljima i pretvorba srednjeg gibanja

11.12.2026. Nastavak [FIELD-PRESSURE-CURVATURE-PATH](FIELD-PRESSURE-CURVATURE-PATH.md). Egzaktan zakon za glatka nestlačiva NS polja jedinične gustoće bez sile, numerički pilot na T³. Ne tvrdi globalnu regularnost.

## Izvod

Materijalni paketi V_i konstantnog volumena m_i, U_i=mean(u), E_i=∫|u|²/2, B_i=m_i|U_i|²/2, K_i=E_i−B_i (relativna kinetička energija, ne termodinamička unutarnja energija). S=sym grad u, sigma=−p Id+2νS; D_t u=div sigma. Na zajedničkom sučelju Gamma_ij s vanjskom normalom n_i definiraj T_ij=∫sigma n_i dA i W_ij=∫u·sigma n_i dA. T_ji=−T_ij i W_ji=−W_ij. Reynoldsov transport i integracija po dijelovima daju E_i'=sum_j W_ij−D_i, m_i U_i'=sum_j T_ij, B_i'=sum_j U_i·T_ij, D_i=2ν∫S:S≥0. Definiraj Galilejevski invarijantnu simetričnu konvenciju H_ij=W_ij−(U_i+U_j)·T_ij/2 i C_ij=(U_j−U_i)·T_ij/2. Tada H_ji=−H_ij, C_ji=C_ij i

K_i'=sum_j(H_ij+C_ij)−D_i.

H je antisimetrična razmjena u ovoj odabranoj konvenciji (nije jedinstvena prostorna putanja energije), C simetrična pretvorba srednjeg i relativnog gibanja. Za potpuno materijalno popločavanje periodičke domene, K_sum'=2 sum_jedinstvena_sučelja C_ij−sum_i D_i, B_sum'=−2 sum_jedinstvena_sučelja C_ij, E_sum'=−sum_i D_i. Na R³ lokalni identitet vrijedi; globalne sume zahtijevaju konvergenciju i kontrolu vanjskog toka. Dimenzije po jediničnoj gustoći: K,B,E [L^5/T²], H,C,W,D [L^5/T³]. R_i^+=∫sum_j max(H_ij,0)dt, R_i^−=∫sum_j max(−H_ij,0)dt, A_i=∫sum_j C_ij dt, L_i=∫D_i dt. Egzaktno K_i(t)=K_i(0)+R_i^+−R_i^−+A_i−L_i. Smirivanje zahtijeva kontrolu pozitivnog napajanja i pretvorbe u vremenu, ne samo neto odljev. K nije enstrofija, kontrola K ne daje automatski kontrolu gradijenta.

## Osam izvršenih numeričkih pokusa

T³=[0,2π)^3, T=.5, Fourier-Galerkin RK4, strogi 2/3 cut, periodička kubična interpolacija, osam pomaknutih početnih materijalnih kocaka; q³ čestica po volumenu, q² po svakom od 24 jedinstvena periodička sučelja. Površinski vektor evoluira D_t n_area=−(grad u)^T n_area; vremenska trapezna kvadratura. Seed 0 miješani Taylor–Green i ABC-like početni profil, seed 17 slučajni koeficijenti na šest unaprijed odabranih Fourierovih vektora, projekcija na div-free. Bez sile; nedimenzionalne jedinice. Pogreška K je sum_i |delta K_i−integral K_i'| / sum_i |delta K_i|, ne pogreška PDE rješenja.

| N | q | dt | ν | seed | K relativna L1 pogreška | delta K_sum | delta B_sum | integral D |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|24|8|.025|.03|0|.00436413|−4.53448974|−1.46589025|5.99956203|
|32|8|.0125|.03|0|.00427820|−4.53377849|−1.46584989|5.99962684|
|32|12|.025|.03|0|.00195020|−4.52917125|−1.47067392|5.99970146|
|32|12|.0125|.03|0|.00189620|−4.52917132|−1.47067393|5.99962727|
|32|12|.0125|.03|17|.00219612|−16.86135166|−1.26358580|18.11909295|
|32|12|.0125|.001|0|.0033212|−.03592827|−.17029830|.20595462|
|32|12|.0125|.0001|0|.00337299|+.10838351|−.12927196|.02061452|
|40|16|.0125|.0001|0|.00190438|+.11387408|−.13459130|.02061465|

U N32,q12,ν=.03,seed0 integral 2sum C=1.46908274, ukupni primljeni H=ukupni predani H=6.53240958, jedan paket K raste +.36805519. Pri ν=.0001 ukupni K raste na obje mreže, tri paketa rastu. N40,q16, 32768 volumenskih i 6144 površinskih čestica: integral 2sum C=.13594110, delta Eulerovske ukupne energije=−.02061463494. Globalni relativni defekt čestične bilance prema integral D=.00497541 (0.498%), zbog malog neto gubitka. Algebarski defekt dK+dB−dE≤2.7e−15 na prikazanim pokusima; to je kontrola računovodstvenog identiteta, ne neovisna validacija PDE. Zasebna kontrola q i dt na N32, ν=.03, kombinirana N32/N40 pri ν=.0001; ne tvrdi uniformnu konvergenciju.

## Zaključak

Pozitivna viskoznost i pad ukupne kinetičke energije ne znače monoton pad relativne energije svih materijalnih paketa. Pri maloj ν pretvorba srednjeg gibanja može nadmašiti disipaciju, čak i bez vanjske sile. Ovo je numerički protuprimjer pretpostavci monotonog smirivanja, ne protuprimjer regularnosti. Prioritet: izravno rastaviti C na tlačni i viskozni doprinos, mjeriti vremenski pozitivni i negativni rad, vezati uz rastezanje vrtložnosti i geometriju sučelja; tražiti ogradu normaliziranog kumulativnog pozitivnog napajanja enstrofije. R³, dugotrajna dinamika, neovisna konvergencija i Native Core otvoreni. Bez promjene runtimea/automata.

Reprodukcijski arhiv DRNAS_FIELD_PACKET_EXCHANGE_2026-12-11.zip, SHA256 125c916b8b680ba4e370e89310810540d9b436c6075f3a8206a18d63b116fce3, CRC PASS, Python skripta + osam JSON rezultata + README. Arhiv isporučen u razgovoru, nije binarno prenesen u repozitorij. Primjer: python packet_exchange.py --N 40 --q 16 --dt .0125 --nu .0001 --T .5 --seed 0 --out test40_verylow_nu.json.
