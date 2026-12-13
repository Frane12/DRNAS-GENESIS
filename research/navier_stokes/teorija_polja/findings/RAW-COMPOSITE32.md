# RAW-COMPOSITE32 — dva mehanizma napajanja i zajednički kriterij
13.12.2026. RAW08, REMOTE14, TAIL30, LIFETIME31, COMPOSITE43–46 i COMPOSITE52. Analitika R³, zasebno periodička Fourier–Galerkin numerika. Opća regularnost OPEN. Native CORE NOT_RUN. Ne tvrdi se bibliografska novost.

## 1. Sirovi potpisani operator
U neforsiranom glatkom nestlačivom NS, fizičke norme i unitarni Fourier na R³, ν>0. K>0, ρ=1/16, x=|ξ|²/K², W=clip((x−1)/3,0,1), U=clip((4x−1)/3,0,1), V=W−ρU. F_r=||P_{≥r}u||²/2, B=<u,Uu>/2, Z=<u,Vu>/2, R=<u,(|ξ|²−19K²/16)Vu>≥0, λ=19νK²/8, τ=1/(νK²), h=1−exp(−19/8). N(u)=−P_Leray[(u·∇)u]. Za 0<Q≤K/4, a=P_{<Q}u, b=u−a, J_b=<Vu,N(b)>, J_a=<Vu,N(u)>−J_b. V a=0, V N(a)=0 po Fourierovoj potpori. Egzaktno:
Z′+λZ=J_a+J_b−νR,
J_a=−<u,[V,a·∇]u>/2−<Vu,(u·∇)a>,
J_b=−∫ bᵀ sym∇ℓ b, ℓ=(15/16−V)b.
Komutator [V,a·∇]=V(a·∇)−(a·∇)V. Nestlačivost, samoadjungiranost, ortogonalnost Leraya i nulti ukupni nelinearni rad daju identitete. J(a+αb)=α²J_a+α³J_b, R i Z skaliraju se s α². Na I=[s,t], w=exp(−λ(t−r)), vrijedi
∫_I w(J_b−νR)=Z(t)−w(s)Z(s)−∫_I wJ_a.
Endpoint LIFETIME31 za bliski dio zahtijeva oduzimanje potpisanog udaljenog impulsa. Ne koristiti isti viskozni kredit dvaput.

## 2. Relativna i apsolutna lokalizacija
L_Q=(2π)^(-3/2)∫_{|q|<Q}|q||â(q)|dq ≤ C_E Q^(5/2), C_E=√(2E0)/(√10π), E0=||u(0)||²/2.
Iz SMOOTH10: V je radijalno Lipschitz s konstantom 4/(3K). Nenulti komutatorski simbol ima |p|≤2K+Q i ulaz/izlaz u bufferu ≥K/2−Q. Youngova nejednakost i ||V||∞≤1 daju
|J_a|≤[1+(2/3)(2+Q/K)]L_Q ||P_{≥K/2−Q}u||²≤5 L_Q F_{K/4}.
T4*=sup_{r<T}F_{K/4}(r). Na svakom I duljine ≤τ:
∫_I |J_a| ≤ T4* δ_K, δ_K=5 C_E Q^(5/2)/(ν K²).
Za Q=K0^(1−α)K^α, 0<α<4/5, uz K dovoljno velik da Q≤K/4, δ_K→0; α=3/4 daje O(K^(−1/8)). Fiksni E0,ν, bez prethodne ograde kritičnog repa. Relativna, ne apsolutna kritična ograda. Oštri V nema potrebnu Lipschitz kontrolu.
Dodatno D=||∇u||², ω_D(τ)=sup_{|I|≤τ}∫_I D. Energetska bilanca daje ∫_0^T D≤E0/ν, pa ω_D(τ)→0. Budući da ||P_{≥K/2−Q}u||²≤D/(K/2−Q)²,
(K/ν²)∫_I |J_a| ≤ [5 C_E/(2ν²(1/2−Q/K)²)](Q^(5/2)/K)ω_D(τ).
Q=K0^(3/5)K^(2/5) daje o(1) uniformno po prozorima fiksne putanje, bez prethodne ograde kritičnog repa. Relativni izbor 3/4 nije istodobno opravdan tom apsolutnom procjenom. Dimenzije F,B,Z L^5/T²; J L^5/T³; L_Q T^−1; R,D L³/T²; δ i K∫J/ν² bezdimenzijski.

## 3. Hibridna rekurzija
B*=sup B≤sup F_{K/2}. I_b=sup_I [∫_I w(J_b−νR)]_+ preko pozitivnih ekskurzija Z, |I|≤τ; S_b=I_b/B* za B*>0, inače 0 (Vu=0 i R=0 kada B*=0). Ukupni memorijski impuls ≤B*S_b+T4*δ_K. Iz RAW08/LIFETIME31, geometrijski zbroj daje sup Z_+≤Z_+(0)+(B*S_b+T4*δ_K)/h. Budući da F_{2K}≤ρF_{K/2}+Z_+, za M_r=r sup F_r/ν²:
M_{2K}≤(4ρ+4S_b/h)M_{K/2}+(8δ_K/h)M_{K/4}+ε_K,
ε_K=2K Z_+(0)/ν²→0 za H¹ početni podatak.
Ako limsup S_b<(1/4−ρ)h≈0.170059783273 na dyadičkim K i δ_K→0, zbroj koeficijenata eventualno ≤q<1. Indukcija iz konačnih početnih M i ograničenog ε daje uniformnu ogradu, a limsup daje M→0. TAIL-POOL09 nastavak slijedi uz njegove pretpostavke. Dvooktavni prag bliskog izvora zadržan je uz relativno zanemariv trooktavni udaljeni član. Univerzalna ograda S_b nije izvedena. Za druge valjane ograde istog bliskog impulsa uzeti minimum, ne zbroj.

## 4. Razlučivanje prethodnog protuprimjera
U egzaktnom periodičkom LIFETIME31 posmiku, K=8, 1<Q≤2, a=(A exp(−νt)sin y,0,0), b=(0,0,Re(exp(i9x)f(y,t))). b·∇b=0, J_b=0, P_b=−νR≤0 i S_b=0. Prethodna stroga donja ograda ukupnog A_K≥.18778810 u cijelosti je udaljeni mehanizam nakon viskoznog gubitka. Ne proturječi asimptotskom rezultatu, jer je riječ o fiksnoj skali i velikom E0.

## 5. Sirove provjere i tri nove integracije
Pet spremljenih Fourierovih završnih polja LIFETIME31, pripadni rekonstruirani početni podaci, 6 novih početnih seedova 3132–3137, K=6,8, Q=K/4: 32 dijagnostike. Puni dealiased rotacijski RHS nasuprot advektivnom komutatoru i fizičkom tenzorskom sparivanju. Max |Z′+λZ−P| 8.882e−16; max |J_a−J_transport−J_deform| 5.057e−16; max |J_b−J_stress| 2.689e−17. Nema povrede lokalne periodičke buffer ograde (s točnim diskretnim L_Q), max |J_a|/cap=.06906968. Na K8, A96 N64 t=.0175, J_a=1.50337807, J_b≈1.47e−6, P≈−1.13810147; udio udaljenog rada u |J_a|+|J_b|≈99.9999%. Seed3133 helical .1968886, seed3134 aniso .1447146, seed3135 iso .01059765. Pri ν promijenjenom na 1e−5 za ista početna stanja P_b>0 za seedove 3133,3134,3136, K8: .00088670,.00193074,.00143396; ne tvrditi univerzalni znak bliskog rada.
Tri nove pune 3D periodičke Galerkin integracije, shear A40 kx7 s perturbacijom .15 seed3132, ν=.2, K6,Q1.5,T=.14>τ=.1388889. Usporedba N40/N48 dt=.0025 i N40 dt=.00125, po 29 snimaka, ukupno 87. Z pozitivno i P_b negativno na svih 87. Najveći ukupni endpoint impuls normaliziran s T4* na PWL Z, interval [0,.035]; potpisani integrali izvora na tom istom prozoru iz odvojenih PWL interpolanata.
|N|dt|I/T4*|udaljeni|J_b|−νR|PWL defekt|
|---:|---:|---:|---:|---:|---:|---:|
|40|.0025|.127982570|.180877849|.000040456|−.054685771|.001750037|
|48|.0025|.127947398|.180864854|.000040954|−.054707940|.001749529|
|40|.00125|.128584252|.181189311|.000040779|−.054843558|.002197720|
Ukupni impuls prelazi trooktavni prag .085029891637 na sve tri mreže/koraka. Prostorna razlika ukupnog normaliziranog impulsa .000035172, vremenska .000601681. Max relativni energetski rezidual pri finom dt 8.70041e−8; max defekt razdvajanja udaljenog rada kroz 87 snimaka 1.498e−15. Udio z-ovisnih modova cijelog početnog polja ≈5.13e−5; dominantni posmik, nije generički turbulentni holdout. Rubni spektralni udio relativno prema T4 doseže .251 na N40, .146 na N48: visoki rep NIJE prostorno konvergiran. Izvorna kvadratura ima defekt do .002198, pa ne tvrditi intervalnu certifikaciju ni neprekidan negativan P_b. Dovoljni asimptotski uvjet nije verificiran. Periodičke norme ne prenositi izravno na R³.

## 6. Most prema COMPOSITE52
Uz donor G=B−F_W iz CORE-COMPOSITE52, Z=(1−ρ)B−G, za isti wλ i isti prozor egzaktno:
∫ wλ(J_b−νR)=(1−ρ)[B(t)−wλ(s)B(s)]−[G(t)−wλ(s)G(s)]−∫ wλJ_a.
Bilanca donora s μ=νK²/2 ima drugi kernel; ne prenositi automatski znak D_G−μG na D_G−λG. Ne pripisivati donorovu zalihu zasebnim neovisnim budžetima. Bez dodatne kontrole neto ulaza ovaj most ne zatvara S_b.

## 7. Provenance i reprodukcija
Pregledani RAW08, TAIL30, LIFETIME31, REMOTE14, LIFETIME13, TAIL-POOL09, SMOOTH10, NEAR11, SCHUR21, COMPOSITE43–46, COMPOSITE52, INDEX i relevantni otvoreni PR-ovi. HEAD provjeren 33faa0c40e7a4a0cebd9e491a5063020ef38a167; COMPOSITE52 blob 343539c67776fa51139b4d3709171ed102bffdcc. Nema prepisivanja paralelnih nalaza.
Lokalni paket DRNAS_RAW_COMPOSITE32_reprodukcija.zip SHA256 793d7036dd64495a37b909e03d7fa895c24ddfa461e01eb6c056b630790a4f48; audit.py 05b65cd1789891bea3c14cce3fb6293697c2e3480988ccc7d14bdd5453f67030; raw_archive.csv 683fca952dcb6f034bfa62092037278599a7a7f9e00bf9e4d56f32e5fd4f49f4; prethodni DRNAS_LIFETIME31_reprodukcija.zip 7da82261edab3685e610a20de148ab3254aeebb11086857a8bd6b03dee8edd37. Python/NumPy/SciPy. Za arhivske provjere raspakirati prethodni paket i python audit.py --archive MAPA. Nove integracije: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python audit.py --n 40 --dt .0025 --A 40; varijante --n 48 --dt .0025 i --n 40 --dt .00125. Paket isporučen lokalno u razgovoru, nije tvrdnja da su binarni podaci na mainu. Stari EXIT certifikati nisu ponovno auditirani u ovom ciljanom nastavku. Nema proof-ledger admissiona niti promjene rasporeda. Dalje: preostali bliski signed impuls kroz Q≈K^(3/4), stvarna koherencija, zajednička bilanca susjednih donora i intervalna PDE pogreška.
