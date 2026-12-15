# RECHARGE-ANGLE08 — kritični trošak stvarnog prijelaza i zajednički energetski dnevnik
15.12.2026. | EGZAKTNO: geometrijska donja ograda, frekvencijski toplinski faktor, dyadički zbroj. UVJETNO: konačan kritični stres. NUMERIČKI: T³ Galerkin pilot. GLOBAL_R3 OPEN. Polazni main f24a4e4366a57ca7d22100cb58709410fa345b0a. Nastavlja RAW-REVISION08, RAW-TERMINAL-FORCE27, DOUBLE-LEDGER01 i HARMONIC-COST07; ne tvrdi se bibliografska novost.

## 1. Geometrijska ograda
Glatko realno solenoidalno neforsirano NS na fizičkom R³, ν>0, unitarni Fourier. K>0, b=P_{≥K/2}u, B=||b||²/2, W=clip((|ξ|²−K²)/(3K²),0,1), F=<b,Wb>/2, q=F/B za B>0. Za s<t, τ=t−s, h=exp(ντΔ)b(s), B_h=||h||²/2, F_h=<h,Wh>/2. Kada B(s)>0, toplinski operator je injektivan pa B_h>0. Monotonost W u x=|ξ|² i toplinsko reponderiranje exp(−2ντx) daju q_h=F_h/B_h≤q(s), jer je derivacija −2ν Cov(x,W)≤0. Izometrija J:b↦(√W b,√(1−W)b), obrnuta trokutna nejednakost za oba komponentna bloka, Q=b(t)−h:

||Q||² ≥ (√(2F(t))−√(2F_h))² + (√(2(B(t)−F(t)))−√(2(B_h−F_h)))².

Desno je 2B(t)+2B_h−4√(B(t)B_h) cos(θ(q(t))−θ(q_h)), θ(q)=arcsin√q. Ako q(s)≤ρ<r≤q(t), razlika kutova ≥δ=θ(r)−θ(ρ)>0 i ≤π/2. Minimiziranje po √(2B_h)≥0 daje **||Q||²≥2B(t)sin²δ**. Za B(s)=0, h=0 i ||Q||²=2B(t), aktivacija praznog repa, ne definirati q(s). Za B(t)=0 nema prijelaza. Za ρ=1/16, r=1/4, sin²δ=(9−3√5)/32≈.0716186271094.

## 2. Stvarni nelinearni izvor
N=−Π div(u⊗u); A(ξ,r)=Π_n Fourier(u⊗u)(ξ,r)n, n=ξ/|ξ|; Nhat=−i|ξ|A. Qhat(ξ)=−i|ξ|∫_s^t exp(−ν|ξ|²(t−r)) A(ξ,r)dr na repu. Cauchy u vremenu za svaki ξ odvojeno:
 
∫_s^t ||P_{≥K/2}A||² dr ≥ 2ν∫_{|ξ|≥K/2} |Qhat(ξ)|²/[1−exp(−2ν|ξ|²τ)] dξ ≥ 2ν||Q||² ≥ 4νB(t)sin²δ.

Inverzni oblik toplinskog faktora RAW-TERMINAL-FORCE27. Oštrina Cauchyja zahtijeva A proporcionalan toplinskom kernelu za svaki mod, ne pretpostavljati to. Za konačan τ nazivnik pooštrava. Na R³ B ima dimenziju L⁵/t², stres-akcija L⁷/t³, νB iste dimenzije; nije ΔE. T³: prostorni prosjeci i diskretna Parsevalova suma. Duhamel i energetska bilanca nisu dva neovisna potrošača energije.

## 3. Jedan kritični ledger bez prebrojavanja ugniježđenih repova
K=K0·2^j. Na svakoj fiksnoj skali odaberi vremenski disjunktne prijelaze I_{K,l} s istim ρ,r i završnim B_{K,l}; različite skale smiju se vremenski preklapati. Za svaki ξ, Σ_{K≤2|ξ|}K≤4|ξ|. Množenje prethodne ograde s K, Tonelli i disjunktnost na istoj skali daju:

**ν sin²δ Σ_{K,l} K B_{K,l} ≤ ∫∫ |ξ| |A(ξ,t)|² dξdt = ∫ ||Λ^(−1/2)N(u)||₂² dt.**

Ekvivalentno zbroj KB/ν² ≤ kritični integral/(ν³ sin²δ). Isti M² iz RAW-TERMINAL-FORCE27 kontrolira zbroj stvarnih kritičnih obnova; ne uvodi se još jedan neovisni uvjet. Konačan kritični integral isključuje beskonačno mnogo ovakvih obnova s KB/ν² omeđenim odozdo pozitivno. Ne slijedi da hipotetski slom mora proizvesti baš te prijelaze (unaprijed pun rep, q stalno visok). Isti integral daje uvjetni H^(1/2) energetski estimate: test NS s Λu, Cauchy–Young daje (||Λ^(1/2)u||²)' + ν||Λ^(3/2)u||² ≤ ν^(−1)||Λ^(−1/2)N||². Interpolacija Y²≤||Λ^(1/2)u||²||Λ^(3/2)u||² daje ∫Y²<∞; standardni H¹ estimate Y'≤Cν^(−3)Y³ i Gronwall s Y² daju nastavak. No univerzalna integrabilnost M² ne slijedi iz ∫Y<∞. M²≤C Y² je standardna Sobolevova ograda, ne zatvoren budžet. Pod NS skaliranjem u_λ=λu(λx,λ²t), B i neponderirana stres-akcija skaliraju λ^(−1), KB i kritični integral su invariantni: geometrijski niz običnih troškova ne isključuje beskonačno mnogo obnova. Ovo je eksplicitna dokazna prepreka, ne tvrdnja singularnosti.

## 4. Potpisani dnevnik
Disjunktni frekvencijski pojasevi u_i, T_ij=−<u_i,(u·∇)u_j>=−T_ji. E_i'=Σ_j T_ij−ν||∇u_i||² i E'=−νY. Bilježimo ∫T_ij,+ i ∫(−T_ij)_+, stvarnu disipaciju i rezidual; parove ne zbrajamo dvaput kao novu energiju. RAW08: Pρ=JF−ρJB−ν(DF−ρDB)+(31/32)νK²Z, Z=F−ρB. Na paru s,t egzaktni endpoint izraz integrirajućeg faktora je Z(t)−exp(−(31/32)νK²(t−s))Z(s); uzorkovani maksimum podijeljen uzorkovanim B* nije certifikat kontinuiranog S_K (nepoznati međučvorovi i pravi B*).

## 5. Izvršeni lokalni pokusi
Python/NumPy/SciPy rFFT, [0,2π]³ prosjeci, 3M<N, projicirani rotacijski RK4, neovisna advektivna dekompozicija. 3000 floating panel provjera izometrije i toplinske monotonosti, 1809 primjenjivih kutnih kontrola, bez numeričke povrede. 7 kratkih 3D integracija; 377 punih stanja, K=2,3,4,8 (1508 skalnih dijagnostika), tri disjunktna pojasa [0,2),[2,4),[4,∞). Seed801 E0=4 ν=.01 N24/32 dt=.01 i N24 dt=.005 T=.8; seed802 E0=2 ν=.04 N24 dt=.01. Prve 4 putanje nemaju uzorkovani q≥1/4 prijelaz iz q≤1/16. Ciljani 3D početak u=(2 sin(2y),.2 sin(2z),4 cos(2x)), E0=5.01, ν=.005 T=.7, N24/32 dt=.005 i N24 dt=.0025. Namjerno odabran nakon što prvi panel nije imao događaj, NIJE blind holdout. Dva prijelaza po svakoj od tri povezane mreže/koraka, 6 izvještaja (ne 6 neovisnih fizičkih događaja). 7 near-zero skalnih opažanja (B≤10⁻¹² E0) neodlučivo za q. 6384 uzorkovanih RAW08 prozora; broj strogo certificiranih kontinuiranih prozora = 0. Svi događaji su uzorkovani s,t, bez kontinuirane izolacije prvog dodira. Uzorkovani integrali trapez, dt evolucije i razmak dijagnostika nisu isti.

| K, N32 | s→t | q(s)→q(t) | B(s)→B(t) | stvarni E(s)−E(t) | ||Q||² / kutna donja | stres kvadratura / pojačana donja |
|---|---|---|---|---|---|---|
|2|.17→.38|.05993453→.26103825|4.97395325→4.91147807|.06247518|2.62509786 / .70350663|2.14104806 / 2.06047786|
|3|.42→.68|.05958356→.25296009|4.89567861→4.74904530|.14663332|3.80410612 / .68024021|2.73801083 / 2.61547515|

Oba oštra repa sadrže gotovo sav aktivni spektar; neto dotok preko donjeg reza zanemariv, rast F je preraspodjela unutar B. Zaliha B pada. Za K2 na N32, ν∫D_B≈.06247924, band rezidual 4.061e−6; K3 .14663686, rezidual 3.537e−6. Pojačana stres-ograda u svih 6 uzorkovanih događaja ima pozitivnu marginu .08057–.12254; omjer kvadrature i ograde 1.03910–1.04686. Max Duhamelov rezidual norme 2.66153e−4; operator/antisimetrija max 6.162e−15; globalna energijska kvadratura max aps. rezidual 2.571e−5; band max aps. rezidual 3.0e−4. Nema stroge kontinuumske pogreške: promjena gubitka K3 N24→N32 ≈1.03%, dok prepolovljeni dt na N24 daje gotovo istu vrijednost. K2 prostorna promjena gubitka ≈.026%, ne generalizirati na više frekvencije. Dyadički zbroj uključuje samo K2,4,8 (K3 zasebno); na N32, ∫M²≈16.69352, Σ K·stres≈4.28210, 4∫M²≈66.77408. Uzorkovani S_K na N32 K2≈.484386, iznad uvjetnog RAW08 praga .116333; nije kršenje NS ni dokaz da pravi kontinuirani S_K na svim visokim skalama prelazi prag.

## 6. Provenance i sljedeći potez
Reprodukcija: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check.py local local.json. Source SHA256 3654331e931167df86a98d9dd0c5c274e59b6702c4a24ae5af31533c2db3a28c; full JSON SHA256 cd459aa3a32e31413990610f2effd8199eb1d12c9881d4b164d772bdc8df5a06. Source Git blob odgovara lokalnom (dfe1effc00ed149be263def4e2101b932ce40705). Binarni ZIP/PDF i puni lokalni JSON nisu udaljeno učitani. [Arhivski worker](../../../../.github/workflows/core-recharge-angle08.yml) koristi HARMONIC-COST07 artefakt 16855074921, provjerava ZIP SHA i CRC i unutarnji hash states.npy, bez nove evolucije. Dva zasebna HARMONIC refinement joba 60³/72³ nastavljaju isti ε=.20, ν=.0025, dt=.0125, ne dupliciraju postojeće 36³/48³. Novi CI rezultat nije poznat pri pisanju lokalnog izvoda. Izvodi su samostalna provjera, ne stručna recenzija. H12, FT31-I, puni EXIT i univerzalni S_K/M² ostaju otvoreni. Native MATH/SAT/NHC nisu izvršeni u ovom lokalnom pokusu. Prioritet: kritična stres-akcija na jednoj fiksnoj putanji, s istim pozitivnim i povratnim transferima; HARMONIC kasni tlačni prozor traži prostornu provjeru.
