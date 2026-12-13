# CORE-DYNAMIC-NEAR36–37 — tenzorska disipacija i njezina vremenska dinamika
13.12.2026. Nastavak [NEAR35](CORE-DYNAMIC-NEAR35-SYNTHESIS.md). Egzaktni identiteti uz glatko rješenje i dovoljan raspad, ili periodički T³. Lokalni referentni Galerkin pokusi, native CORE NOT_RUN, R³ OPEN. Konvencija A_ij=∂_i U_j, A0=∇u u istoj konvenciji, S=sym A0. U=e^{-zΛ}u. G=∫AAᵀ dz, Q=A0 A0ᵀ, d=2ν∫||A_z||_F² dz, p_c=−S:G.

## NEAR36 — egzaktna tenzorska ograda
Na potpori G riješi LG+GL=Q sa simetričnim L (na jezgri G uzmi nulu; Q poništava jezgru G jer A(z)ᵀv=0 za sve z≥0). U svojstvenoj bazi G: L_ij=Q_ij/(g_i+g_j) gdje nazivnik pozitivan. Integracija po dijelovima daje ∫(A_z Aᵀ+A A_zᵀ)dz=−Q. Stoga
d=ν tr(LQ)+2ν∫||A_z+LA||_F² dz,
d_m=ν tr(LQ)=ν Σ_{i,j} |Q_ij|²/(g_i+g_j).
Skalarna Cauchy ograda d_s=ν(tr Q)²/(2 tr G)≤d_m≤d. Na nultom G definirati d_s=d_m=0. Dokaz: d_m je supremum nad simetričnim L izraza 2ν(tr LQ−tr L²G); izbor L=cI daje skalarni rezultat. Ostatak je egzaktno nenegativan, nije nova fizička sila.
Ponovno pročitan lokalni near36_matrix.json i log, pet integracija N24/N32, T=.2, dt=.01 ili .005, 25 snimki, 535040 prostorno-vremenskih evaluacija (povezani uzorci). Gauss–Legendre red 8, sedam z panela do z=18, trapezna vremenska kvadratura. Omjer integrala d_m i D_c:
|N|seed/faza|ν|dt|∫D_c|∫d_s|∫d_m|
|---|---|---|---|---|---|---|
|24|27/+|.005|.01|.03850105038|.03599471798|.03730921496|
|32|27/+|.005|.01|.03851936411|.03600703740|.03731873807|
|24|3/+|.025|.01|.17128025992|.16042857360|.16595131227|
|24|27/−|.005|.01|.03803886017|.03562454666|.03689055111|
|32|27/+|.005|.005|.03851936484|.03600703790|.03731873864|
Min uzorkovana razlika d−d_m oko 1.0571e−4, min d_m−d_s 1.9317e−5. NEAR36 kod testira nejednakosti, ne izračunava zasebno kvadratni ostatak. N32 nepovoljni ∫[p_c−.9d]_+ lokalno .1155453; s d_m .1161063; s d_s .1167114. Globalni pozitivni višak .04492784. Tenzorska ograda obuhvaća oko 97% disipacije ovih polja; ne univerzalna konstanta. Nisu intervali; prostorna konvergencija svih veličina nije dokazana.

## NEAR37 — puna materijalna evolucija
D_t=∂_t+u·∇. A0=S+Ω, Ω=antisym A0. Iz NS:
D_t A0=−A0²−∇²p+νΔA0,
D_t S=−S²−Ω²−∇²p+νΔS,
−Δp=tr(A0²).
Definiraj p_z=e^{-zΛ}p i R_z=u·∇U−e^{-zΛ}(u·∇u). Tada D_t U=−∇p_z+νΔU+R_z,
D_t A=−A0 A−∇²p_z+νΔA+∇R_z.
Zato s B_z=−∇²p_z+∇R_z vrijedi
D_t G=−A0 G−G A0ᵀ+νΔG−2ν∫Σ_k (∂_k A)(∂_k A)ᵀ dz+∫(B_z Aᵀ+A B_zᵀ)dz.
Za Q isti zakon s A=A0 i B_0=−∇²p (R_0=0). To je otvoren sustav zbog ne lokalnog tlaka i komutatora, ne zatvorena ODE. Ne pretpostavljati njihov predznak.
Za G pozitivno definitan, diferenciranje LG+GL=Q ili envelope identitet daje za bilo koju derivaciju ∂ (Eulerovu ili materijalnu):
∂d_m=2ν tr(L ∂Q−L² ∂G).
Vrijedi na glatkim područjima stalnog ranga uz odgovarajući diferencijabilni izbor L; preko promjena ranga potrebna dodatna provjera. Za lokalni potpisani višak m=p_c−θd_m:
D_t m=−(D_t S):G−S:(D_t G)−2θν tr(L D_t Q−L² D_t G).
Uvrštavanje gornjih jednadžbi izričito uključuje tlak, transport, viskoznost i komutator. Ovo nije znakovno zatvaranje. ∂_t p_c=−S_t:G−S:G_t; ∂_t d_m ista formula. Integrirani materijalni i Eulerovi izvodi jednaki zbog ∇·u=0 i rubnih uvjeta.

## Izvršeni NEAR37 referentni pokusi
Četiri 3D periodičke RK4 Galerkin integracije, strogi 2/3 rez, isti generator near27_chain.py, T=.05, dvije snimke svake, N24/dt=.01 i N32/dt=.005. Ovdje je testiran Eulerov derivacijski identitet preko RHS-a razlučenog sustava, ne zasebno svaka komponenta pune materijalne jednadžbe. G i G_t iz iste Gauss–Legendre kvadrature, centrirane razlike funkcionala u±1e−5 rhs(u), ne nezavisna vremenska integracija. 148480 prostorno-vremenskih točaka. Max apsolutni defekt d_m derivacije 1.063e−7, p_c derivacije 4.360e−8; max defekt prostornog prosjeka d_m derivacije 2.402e−11. Min svojstvena vrijednost G u uzorcima 2.3077e−4.
|N|seed/faza|ν|P_c(0)|P_c(.05)|D_c(.05)|∫∂_t d_m(.05)|∫∂_t p_c(.05)|
|---|---|---|---|---|---|---|---|
|24|27/+|.005|.02743908|.21277702|.18327187|.06710290|3.63584268|
|32|27/+|.005|.02743908|.21281595|.18327297|.06704087|3.63804413|
|24|3/+|.025|−.07205127|.09683216|.84203421|−.11604467|3.22367282|
|24|27/−|.005|−.02743908|.15882648|.18220640|.04713296|3.66649744|
Za nepovoljni N32 u t=.05 P_c>D_c i kritični moment trenutno raste; C(.05)=2.43263188 još ispod C(0)=2.43570028. Tenzorska disipacija ne reagira dovoljno brzo da trenutno poništi napajanje u tom polju. Nema univerzalnog povoljnog znaka evolucije m. Ograda za integral pozitivnog viška do mogućeg singularnog vremena ostaje otvorena.
Sljedeće: razdvojiti potpisane doprinose Hessiana tlaka i R_z u evoluciji m, kontrolirati Galerkinov ostatak neodrezanog PDE, potom intervalno provjeriti na konkretnim glatkim referencama GAMMA-CONT28. Kod i JSON NEAR37 lokalno; ova pohrana čuva matematički izvod i sažetak, ne binarne arhive niti dokazni admission. Glavni PDF neizmijenjen.

