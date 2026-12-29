# DRNAS – egzaktni zajednički zakon X² i ρ; dva stvarna rekordna dosega

29.12.2026. **Egzaktne identitete potvrđuje neovisni CORE; numerika na T³ je dijagnostika, globalna regularnost na R³ OTVORENA.** Bez nove pohrane ili disipacije, bez ¾D₃.

Referentna pokusa:
- [45e779e7](https://github.com/Frane12/DRNAS-GENESIS/commit/45e779e7d2d652e185cf6126b174a1f84f76761a): Smicanje 3D, u₀=(sin y+.12 cos z,.12 sin z,cos x+.12 cos y), ν=.004, SSPRK3.
- [933f5dd7](https://github.com/Frane12/DRNAS-GENESIS/commit/933f5dd77a00935e592962993bbd3b786add044c): neovisni FP64 RK4 64³ dt=.02, sa spremljena tri puna referentna polja i cijelim gustim skalarnim zapisom. Izvorni verify_reference.py ponovno izvršen PASS.

## 1. STOP prije izbora M

Na cijelom stvarnom paru [s,m,t]=[t₀,t₁,t₂] koristimo A=∫||R||², R=u_t−νLu. e₀=A(s,m)/(νZ₀), e₁=A(m,t)/(νZ₁), δ=e₁+e₀/2=A/(νZ₁). Na 96³ δ≈111.67541, e₀≈124.16608, e₁≈49.59237. Izraz λ=δ(1+log(1/δ)) iz izvornog asimptotskog M_j tada je negativan (≈−414.94). Stoga originalni spori svježi pojas nije definiran za ovaj par. Ne zamjenjujemo ga pozitivnim pragom da bismo primijenili 20% lemu. Umjesto toga mjerimo X² i ρ_M na unaprijed fiksnim fizičkim ljuskama. Oni su konkretne dijagnostike, ne test uvjeta sporog niza.

Na T³ prostorni prosjek i puni integral nisu isti. Za izvornu algebraičku formulu X² koristimo puni integral (V=(2π)³), Z_m=V Z_mean, A=V A_mean. Usporedno bilježimo i verziju s prostornim sredinama (V=1). Omjer ρ=J/A, δ i e ne ovise o konstanti volumena. Međutim reskalirani Fourierov prag ovisi o Z_m pa X² nije neovisan o toj konvenciji. Nijedna periodička verzija nije automatski ℝ³ kriterij.

## 2. Egzaktni diferencijal toplinskog minimuma

Fiksiramo s<m i desni stvarni t>m (može se mijenjati), fiksni ortogonalni pojas M. U jednom Fourierovu modu λ=ν|ξ|², h=t−s, p=e^(−λh), w=2λ/(1−p²), a=u(s), y=u(t), d=a−py. Revizijski C(s,t)=w|d|², zbrojen po frekvencijama. Za λ=0 koristimo w=1/h; fizički neforsirani srednji mod je stalan.

Iz stvarne evolucije u_t−νLu=R slijedi d' = −pR, w' = −p²w². Definiramo r*_{s,t}=−pwd: to je završna vrijednost optimalnog obrnutog toplinskog reziduala s dvama zadanim krajevima. Stoga

    ∂t C(s,t) = ||R||² − ||R−r*_{s,t}||².
    J_M(t) = C_M(s,m)+C_M(m,t)−C_M(s,t).
    J'_M(t) = ||MR−r*_{s,t,M}||² − ||MR−r*_{m,t,M}||².

Prvi C_M fiksan je. U normama za pojedini pojas R mora biti projektiran na M. Točno 0≤J_M≤A_M≤A. Nije potrebno da minimizator bude NS putanja. J'_M nema univerzalan predznak; zbroj kroz cijeli prefiks daje stvarni J_M, uključujući rast i pad. Za pomični M potrebno je dodati stvarni rubni član.

Nelinearna reakcija djeluje u TOJ istoj razlici, ne kao zasebna nova sila ili kočenje. S d*=r*_{m,t,M}−r*_{s,t,M}:

    J'_M = 2 Re <R_M,d*> + ||r*_{s,t,M}||²−||r*_{m,t,M}||²
         = 2 Re <N_M,d*> −4ν Re <Lu_M,d*> + razlika referentnih kvadrata.

Na fiksnom donorskom rezu L={|k|≤4}, H=ostalo, razložimo N=N_LL+N_LH+N_HL+N_HH, N_AB=−Π div(B⊗A) odnosno −Π((A·∇)B). Tlak je pun Leray. Četiri potpisane kontrakcije plus viskozni i referentni član točno rekonstruiraju J'_M. Ne poistovjećivati sa zasebnim enstrofijskim radom; računamo ga također na istom polju.

## 3. Zajednički zakon X² i ρ bez izdvajanja iz istog računa

Za A>0, ρ=J_M/A i h=t−m:

    ρ'=(J'_M−ρ||R||²)/A.

X²=(δ/w_j) D_Λ²(u_m), w_j=ν Z_m h, k_j=Z_m/ν², H_j=Z_m² h/ν³, Λ=k_j(δ/H_j³)^{1/5}.
D_Λ²(u_m)=∫ min(1,|ξ|²/Λ²)|û_m|². Srednje polje fiksirano je, a prag se stvarno pomiče. Neka f∈[0,1] označava udio D² koji dolazi iz |ξ|<Λ.

Za Λ izvan atomskih rezova (na torusu a.e.; na R³ sfera je mjere nula),

    (log Λ)' = (A'/A−3/h)/5,
    (log D²)'=−2f (log Λ)',
    (log X²)'=(1−2f/5) A'/A + (−1+6f/5)/h.

Ishod je egzaktan zajednički produkt, s nestankom omjera ukupne akcije:

    ρ X² = J_M D_Λ² / [(νZ_m)² h].
    (ρX²)' = [D² J'_M + J_M(D²)' − J_MD²/h]/[(νZ_m)² h].

Posljednja formula vrijedi i na J_M=0, bez nedopuštenog dijeljenja. Pri fiksnom s,m,M nisu izgubljeni rubovi. Pri prelasku na drugi rekordni par s,m se mijenjaju; ne postoji dokaz teleskopa između različitih parova. Ovo je lokalna zajednička evolucija kroz sve stvarne povratke unutar para, ne globalna kontrola. CORE neovisno provjerio znak w', nulti mod, razliku optimalnih reziduala, projektiranje M, pomak Λ, produkt i ograničeni opseg. Nema dodatne alokacije D₃.

Veza s prethodnim pragom 20%: vodeći član gornje ograde ovisi o avg(√ρ y), ne zasebno o dva maksimuma. Izravno √ρ y ≤ √(ρ X²), ali ostali niski članovi i dalje traže kontrolu x, x², xy. Sama produkt-formula ne ograđuje nijednu od tih sredina; nema univerzalnog kočenja.

## 4. Numerika iz stvarnih polja i istog prefiksa

- Ponovno provjeren stvarni RK4 N64 iz 933f5dd7 (tri puna polja, 203 prihvaćena stanja). Izvorni SHA-256 ulaza u result64.json; oba odgovaraju manifestu. N64 CFL, N64 CFL/2 i N96 CFL iz 45e779e7 ponovno izračunani iz t=0, bez resetiranja; originalna audit.py provjerava polja i tlačne/nonlinearne identitete.
- U dodatnom N48 CFL/2 toku izveden je pasivni probe.cpp: ne mijenja integrator, samo čita stvarno polje u 142 uzastopna prihvaćena stanja nakon prvog rekorda, staje točno na drugom (status STOPPED jer cilj je bio 4, a test namjerno završava na Z=4Z₀). CSV uključuje obje derivacije i proizvod, te direktnu C-split provjeru. Svaka vrijednost J računa se iz stvarnog polja, ne iz interpolacije između rubova.
- Svaka neovisna advekcijska LL/LH/HL/HH rekonstrukcija slaže se s punim rotacijskim N; svaka derivacija J'_M dodatno testirana centralnom razlikom na stvarnoj PDE tangenti (nije evolucija budućeg polja). Datoteke rezultata sadrže sve brojeve i SHA otiske.

| Putanja | δ | X², puni integral | ρ, svi modovi | ρ, (1,8] | J'_all |
|---|---:|---:|---:|---:|---:|
| N64 RK4 dt=.02 | 111.675661 | 4816.843081 | .394850995 | .391409299 | .220452970 |
| N64 SSPRK3 CFL | 111.675526 | 4816.837483 | 0.394851632 | 0.391409901 | 0.220452839 |
| N64 SSPRK3 CFL/2 | 111.675398 | 4816.834927 | .394851965 | .391410257 | .220452948 |
| N96 SSPRK3 CFL | 111.675410 | 4816.835277 | .394851763 | .391410060 | .220452977 |

Na 96³ pojedini ρ: (2,8] oko 4.98%, (4,8] oko 1.039%; veliki dio stvarnog dodatka je na niskim frekvencijama (1,2], ne na univerzalnom kritičnom svježem pojasu. Puni integral daje X²≈4816.84, prostorni prosjek ≈685.62. Obje inačice daleko su od uvjeta ≤1. Ovaj par nije kontraprimjer uvjetnoj sporoj lemi.

Na N96 završnom rekordu u J'_all LL daje +.33140281, LH −.00626873, HL −.00048359, HH +.00076236, viskoznost −.00461199, referentni kvadrati −.10034789; zbroj +.22045298. Na primatelju 8<|k|≤16 LL iščezava, LH daje +.00046543, a viskoznost −.00024737; puni saldo +.000117. Ovdje je dominantni mehanizam različit po stvarnom primatelju. U svom paru X² i ρ_all oboje rastu na završetku; u cijeloj N48 seriji ρ_all raste na 142/142 uzoraka derivacije, X² ima 6 negativnih derivacija; njihov produkt raste na svih 142 uzoraka. Međutim ρ za |k|>16 opada na 10 uzoraka i produkt u 0<|k|≤1 opada na 68 uzoraka. Ne nametati univerzalnu monotonost.

N48 izravna C-split i pozitivna formula za J podudaraju se do 2.23e−16; trapezna integracija stvarne J' na 142 uzorka daje defekt −2.03e−6 za ukupni J. To nije intervalska kontrola kvadrature.

## 5. Granice konvergencije i sljedeći napad

Kvadratni moment, udjeli i potpisani izvori slažu se u konačnim, periodičkim izračunima. Neovisna H² usporedba na istim numeričkim dosezima N64 CFL, N64 CFL/2 i N96 CFL (različita adaptivna mreža i korak; vremena se također malo razlikuju) daje na drugom rekordu relativni H² 0.01563 već na zajedničkom kubičnom rezu, a izostavljeni N96 rep iznad tog reza nosi oko .02945 relativne H² norme. N64 čista vremenska kontrola CFL prema CFL/2 daje H² na trima dosezima 0, 1.25e-06, 1.78e-05. Stari strogi 10^-6 gate ne može se proglasiti PASS. Ovo je jasna razlika scalar vs full-field.

Najmanji preostali dokazni iskaz: na stvarnim sporim parovima s δ→0 i valjanim originalnim M_j, dokazati gornju kontrolu zajedničkih stvarnih srednjih kontrakcija avg(√ρ y), avg x² i avg xy, s pravim prijenosom između susjednih parova. Puna neregeneracija ili trenutna monotonost nije potrebna. Ovdje je egzaktan mehanizam izdvojen, ali gornja ograda i globalna regularnost ostaju OTVORENE.

## Reprodukcija

U mapu pokusa 45e779e7 koristi originalni reproduce.sh ili izgradi tests/run.cpp s pocketfft_hdronly.h iz tog skripta (isti SHA). Za pasivni probe.cpp koristi isti include jni/ i pinned header. Program joint.py prima putanje do C++ izlaznih direktorija ili NPZ base bez sufiksa. Za NPZ referencu 933f5dd7 koristi reference/raw/shear_64_0.02. Nema potrebe ponovno pokretati ostalih 14 integracija. Rezultati i curve.csv sadrže reprodukcijski zapis, originalni izvori nisu mijenjani.
