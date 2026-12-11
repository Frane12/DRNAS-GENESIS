# FIELD-ROTATION14 — revizija rotacijskog dijela Galerkinova ostatka (11.12.2026.)
Nastavak FR13. v2.0 FT2-092/094/117–119, izvor blob 062bf75ba540a1ac6d661a71812c6ec33bc2c3f4; inventura e9956e429ea46406301d2e5e05b1867e69126447. Bez promjene maina ili zaštićenog registra.

## Izvod
Na glatkom nestlačivom neforsiranom NS prefiksu, ν>0, A_ij=∂_j u_i, B=FFᵀ/tr(FFᵀ), G_k=∂_k B, W=Σ|G_k|²; r=D_t u+∇p−νΔu. C_k=[B,G_k], C v=ax(C)×v, Frobeniusova norma.
FR14-01: za periodički Fourierov Galerkin P_N=χ_N ℙ, u=P_Nu, ∂_t u=P_N(u×ω)+νΔu, χ_N=1 za |k_j|<N/3, curl r=−(1−χ_N)curl(u×ω). Slijedi iz curl(u×ω)=Sω−u·∇ω i komutacije filtra s derivacijama. Trenutačni Galerkin RHS nije puni vremenski rezidual RK4.
FR14-02: R_rot=−2Σ ax(C_k)·∂_k curl r; N_rot+V_rot+R_rot=−2Σ ax(C_k)·∂_k D_tω, jer D_tω=Sω+νΔω+curl r. Iz FR13-01 i skew∇r=[curl r]_×/2. Simetrični i kinematički članovi Wddot ostaju.
FR14-03: |R_rot|≤sqrt(2)(b_max−b_min) sqrt(W)|∇curl r|. U svojstvenoj bazi B, (C_k)_ij=(b_i−b_j)(G_k)_ij, pa Σ|C_k|²≤(b_max−b_min)²W; |ax C|²=|C|²/2. Cauchy–Schwarz. Bez dijeljenja spektralnim razmakom. B bezdimenzionalan, W L^-2, r L T^-2, ∇curl r L^-1 T^-2, R_rot L^-2 T^-2. Za egzaktni NS r=0, rezidual nije fizikalna sila.

## Evidencija
N64 ν=.04, periodička kocka [0,2π]^3. Sedam ponovnih analiza četiri vremena, 3584 oznaka-vrijeme (512 po snimci, ponavljanja). FULL-FEEDBACK06 artifact16452387591 run48636166769, SHA256 b5717337651f4aaa9bbeaa18a0a7fdd493dfaf17796bc1b77f3d7c87d86712a0, CRC PASS. Brzinski spektri iz JOINT12: t=.30/.90 STRESS-TRANSFER01 dt=.01; t=.95/1.05 nastavak dt=.002, približno upareni s arhivskim B,G,pos, ne identična DNS putanja. N96/128 ovdje je samo padded kvadratura. Arhivska popisivanja FULL-FEEDBACK06 i DIRECT-GRADIENT04 sadrže N48/64, ne potpuno upareni N96/128 B,G i brzinske spektre.
|t|N_rot mean|V_rot mean|R_rot mean|sum|promjena znaka pri izostavljanju R_rot|R_rot/N_rot L2|
|---|---:|---:|---:|---:|---:|---:|
|.30|.079233|−.125800|−.001557|−.048124|.78125%|.37223%|
|.90|23.878118|−15.652150|20.177090|28.403059|29.10156%|36.23354%|
|.95|29.596404|−14.213726|−7.788174|7.594504|27.92969%|43.02712%|
|1.05|−121.460184|−38.144410|36.368816|−123.235778|30.85938%|43.59485%|
Tablica padded96 cubic. Pri 1.05 padded128 quintic R/N L2=44.12906%, promjena znaka 30.46875%, Qtail=10.9920% (|k|>=N/4). Kontrola padded96→128 istog reda5: R_rot rel L2 .26997%, ukupni .09851%, slaganje znakova 99.6094%. Interpolacija reda3→5 na padded96: R_rot rel L2 1.48161% pri .9 i 1.67976% pri 1.05. Kasni satelitski G defekt JOINT12 5.13%; nema novog dt ili density sweep, nema prostorne DNS konvergencije.
Zasebna FFT konstrukcija ∇D_tω iz curl stvarnog Galerkin RHS plus u·∇ω: max relativni L2 defekt 5.07e-13, kontrakcije 3.21e-13. Matrična konstrukcija skew∇r iz Leray reziduala daje R_rot s apsolutnim defektom do 2.28e-12. Višak ograde 0 na svim uzorcima. ABC i dvoharmonički egzaktni shear, N24/pad48, svaki 512 kontrolnih točaka sa sintetičkim SPD B, trace-free sim G (algebarska kontrakcija, ne stvarna geometrija). ∇curl r RMS ABC 8.24e-14, shear 0. Negativna kontrola: izostavljanje R_rot mijenja znak u 28–31% kasnih uzoraka, ne tvrdnja o fizici kontinuuma.

## Reprodukcija i status
DRNAS_FIELD_ROTATION14.zip u razgovoru, 11815215 bytes, SHA256 6d02f0f65c87d2cb763d332c9d9c55fe4ff4dafb44168ab34a5ab38a087ddde6, CRC PASS, s ulaznim spektrima, originalnim FULL_FEEDBACK06_64.zip, NPZ uzorcima, kodom, ledger_delta.json, comparison.json i manifestom. rotation14.py SHA256 bdf55d86f0c0116be9a5f08d66708c75dbc338011a32715f56f2f5564c645d61, rotation14.json 3994e73d46480caa0caccd47325151e62e57fec885a1450faf26f697c54f97b0. Raspakiraj i pokreni OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python rotation14.py. ZIP nije uploadan u repo. Prvi lokalni pokušaj nije našao put do arhiva; ispravljen. IZVEDENO / NEPOTPUNO; neovisne računske metode u istom izvršitelju, ne vanjska recenzija. Native Core NOT_RUN. R³ UNKNOWN. Nije provjerena literaturna originalnost. Sljedeće upareni fini DNS za puni simetrični i antisimetrični rezidual u Wddot, lokalna proizvodnja vrtložnosti kroz obnovu. 
