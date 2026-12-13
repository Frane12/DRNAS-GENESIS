# COMPOSITE37 — puni križni Duhamelov član i refleksijski sektori
13.12.2026. Nastavak CORE-COMPOSITE36/35, R3-33/34 i FIELD-GAUSS-SIGNED30. Main prije upisa a47b57f4bb14fe2bd356a25b501fd2927be60a39 (paralelni COMPOSITE46 sačuvan). Neforsirani puni NS na R³, ν=.08, fizičke Lebesgueove norme, unitarni Fourier. Globalni zaključci za određene podatke ovise o prethodnom analitičkom dovoljnom kriteriju SIGNED30; nema vanjske recenzije ili tvrdnje o bibliografskoj novosti. R³ opća regularnost OPEN.

## 1. Puna nelinearna referenca
Isti podatak COMPOSITE36: v1(0)=A J1(x−D e_y) exp(−|x−D e_y|²/2), v2(0)=B J2(x+D e_y) exp(−|x+D e_y|²/2), J1 x=e_z×x, J2 x=e_x×x. Razmak je 2D; v_i(t) su točne toplinske evolucije, w=1+2νt. N(a,b)=−P_Leray[(a·∇)b]. Neka v=v1+v2, n_i=N(v_i,v_i), n_c=N(v1,v2)+N(v2,v1). Tri uspoređene reference:
- parity: p=v+d1+d2, d_i=t n_i, d_c=0; zadržava puni križni izvor u rezidualu.
- hybrid: ista dva pojedinačna tangentna člana, d_c(t)=∫₀ᵗ e^(ν(t−τ)Δ)n_c(τ)dτ.
- fullpicard: d_i(t)=∫₀ᵗ e^(ν(t−τ)Δ)n_i(τ)dτ i isti d_c, tj. p=v+∫₀ᵗ e^(ν(t−τ)Δ)N(v(τ),v(τ))dτ.
To je prvi puni nelinearni Picardov član, ne egzaktna NS putanja. Za fullpicard R=p_t−νΔp−N(p,p)=−N(v,d)−N(d,v)−N(d,d), d=d1+d2+d_c. Za hybrid ostaju linearni defekti L_i=t(n_i,t−νΔn_i); za parity dodatno −n_c. U svim slučajevima Leray je puni i nema prostornog ili spektralnog odrezivanja.

## 2. Egzaktni refleksijski sektori
Za koordinatne refleksije O_x,O_z, definiraj T_O f(x)=O f(Ox). Operator je unitaran u svim skalarnim radijalnim Fourierovim kvadratnim normama, komutira s toplinom, derivacijskim radijalnim težinama i Lerayem, a N(T_O f,T_O g)=T_O N(f,g). Iz formule v_i neposredno: v1 ima vlastite znakove (−,+), v2 (+,−), pojedinačni d1,d2 i L_i (+,+), d_c (−,−). Dakle četiri sektora su međusobno ortogonalna u L², dot H¹, dot H^-1 i Fσ. Neka d_s=d1+d2. Puni rezidual se razlaže:
(++): L1+L2−N(d_s,d_s)−N(d_c,d_c);
(−,+): −N(v1,d_s)−N(d_s,v1)−N(v2,d_c)−N(d_c,v2);
(+,−): −N(v2,d_s)−N(d_s,v2)−N(v1,d_c)−N(d_c,v1);
(−,−): −N(d_s,d_c)−N(d_c,d_s), uz −n_c za parity.
Ne pretpostavlja se poništavanje unutar istog sektora. Za j=−1,0,1 vrijedi ||Λ^j R||²=Σ_s ||Λ^j R_s||². Svaki sektor omeđen je trokutom/Leibnizom i roditeljskim geometrijskim ogradama za pojedinačni v_i,d_i. Za mješovite članove u dualnoj normi koristi se ||Λ^-1 P div(f⊗g+g⊗f)||₂≤2||f||∞||g||₂; kod pojedinačnog azimutalno-poloidnog para faktor sqrt(2), jer su f,g točkasto ortogonalni. Za self N(d,d) dualna ograda ||d||∞||d||₂. Ograde nelinearnog rada u L² i gradijentu iste kao u COMPOSITE35/36, s punim sektorima. Ovo je geometrijsko suženje kvadratom zbroja sektora, nije empirijsko poništavanje tlaka.

## 3. Puni križni Duhamelov rezidual i derivacije
COMPOSITE36: za q=D²/w, F12=(v1·∇)v2+(v2·∇)v1 ima polinomski faktor (z(1−2q+2 sqrt(q)y),0,x(1−2q−2 sqrt(q)y)) u skaliranim koordinatama. Izvodimo norme do četvrtog reda:
||Λ^j F12||₂²=A²B²(π/2)^(3/2) w^(-(15+2j)/2) e^(-2q) P_j(q), j=0..4.
Polinomi (konstantni, linearni, kvadratni koeficijenti):
0: (1/2,−3/2,2);
1: (5/2,−13/2,10);
2: (35/2,−77/2,70);
3: (315/2,−567/2,630);
4: (3465/2,−4851/2,6930).
Izračun derive37.py egzaktno diferencira P(X)e^(-|X|²) operatorom ∂_i P−2 X_i P, zatim Laplaceom i gradijentom. Norme integrira Gaussovim momentima E[X_i^(2k)]=(2k−1)!!/4^k, neparni nula; za j=2,4 normu daje Laplace odnosno Laplace². Leray kontrakcija: ||Λ^j n_c||₂≤||Λ^j F12||₂. Toplinska kontrakcija daje cijeloprozorski C_j(t)≥||Λ^j d_c(t)||₂ integralom tih pet normi. Izračun kumulativno prenosi C_j, dodaje h puta dokazni supremum na svakom prihvaćenom prozoru; eksponencijal i negativne potencije prema van, konveksni polinom maksimalan na jednom kraju q-intervala. Nema resetiranja ili uzorkovanog vremenskog reziduala. Fourierova Cauchy ograda iz SPLIT31 vrijedi i za tenzorska polja:
||∇^j d_c||∞,F≤sqrt(C_(j+1) C_(j+2)/(2π)), j=0,1,2.
Zato je puni nelinearni rezidual ograđen i kad d_c sadrži nelokalne Lerayeve repove. Za strain s koristi se puna gornja norma gradijenta d_c; ne prenosi se faktor 1/2 pojedinačnog osnosimetričnog polja na d_c.

## 4. Certifikat i izvršeni audit
R3-33/34 daje razdvojenu L²/gradijentnu kontrolu a,b, dualnu viskoznu apsorpciju i disipativnu konkavnu tangentu; nijedna pogreška se ne resetira. Strogo A*B*<2πν² na svakom prozoru osigurava H¹ prefiks kroz standardni lokalni kriterij nastavka. Zbog četiri sektora i Fourierove radijalne ortogonalnosti:
Acal(p)≤π^(3/2)(A²+B²)g_*/(2ν² w³)+m_*[(D10+D20)(D11+D21)+C0 C1]/(2ν²).
BRIDGE31 transfer: (sqrt(Acal_p,upper)+sqrt(m_* ab/(2ν²)))²<294.8679 daje dovoljni SIGNED30 globalni ulaz. Ista roditeljska analitička premisa, nije neovisna recenzija.

18 osnovnih i šest dodatnih konfiguracija, ukupno 1593 prihvaćena racionalna prozora i 14 ENTRY; dodatno tri usporedbe roditeljskim COMPOSITE36 (235 prozora, 0 ENTRY). Sve 24 nove konfiguracije imaju isti tip geometrije, različite parametre/reference, ne 24 neovisna DNS. Svi prozori i ulazni pragovi ponovno provjereni točnim razlomcima. Odabrani rezultati (decimale približne):
| A | B | razmak 2D | način | T ulaza | kritična gornja ograda |
|---:|---:|---:|---|---:|---:|
| .62 | .62 | 2 | parity | .12 |294.811245805|
| .62 | .62 | 2 | hybrid | .06 |294.458424601|
| .62 | .62 | 2 | fullpicard | .06 |294.460839488|
| .62 | .62 | 4 | fullpicard | .055 |294.586212908|
| .625 | .625 | 2 | fullpicard | .12 |294.665355639|
| .63 | .63 | 4 | fullpicard | .16 |294.790797809|
| .635 | .635 | 8 | fullpicard | .22 |294.651686274|
| .70 | .55 | 8 | fullpicard | .14 |294.835465287|
Pri istom t=.06, .62+.62 razmak 2, roditeljska tangentna ograda a=.01396915005,b=.03836769578; nova fullpicard a=.00253782907,b=.01071450504, oko 5.50x i 3.58x uže. To nisu stvarne mjerene pogreške. COMPOSITE36 na .63+.63 razmak 4, .625+.625 razmak 2 i .635+.635 razmak 8 dodatno ponovno pokrenut: sva tri BOUND FAILED, najmanji gornji kritični izrazi 298.60697329,303.08016089,298.06662095. Novi .64+.64 razmak 8 ne prolazi ni h=.0025 (hybrid best 295.01919671); .65+.65 razmak 8, .635+.635 razmak 4 i .63+.63 razmak 2 također ne prolaze odabranu ogradu. Ne znači singularnost ili nemogućnost drugog certifikata.

## 5. Generalizacija Gaussovih momenata, odvojena od certifikata
Za proizvoljne racionalne osi α,β i polurazmak h (jednaka početna širina), u skaliranim koordinatama r1=X−t_s h, r2=X+t_s h, t_s=1/sqrt(w), a=α×r1,b=β×r2. Polinomski križni izvor je
F=(∇_X b)a+(∇_X a)b−b(r2·a)−a(r1·b).
Isti egzaktni Gaussovi momenti primjenjuju se na F i njegove derivacije do četvrtog reda te tenzor a⊗b+b⊗a. Vanjski kvadratni faktor e^(-2|h|²/w), w-potencije iste kao gore. general_moments37.py izvršen za pet geometrija, uključujući kose osi (0,0,1),(3/5,0,4/5) s h=(1,1,0), paralelne osi, i h=(1,2,3). Ciklička rotacija posebne geometrije reproducira svih pet polinoma i tenzor točno. Npr. kosa geometrija ima P0(t_s²)=73/50−53 t_s²/10+292 t_s⁴/25; stvarni eksponent uključuje |h|²=2. Ne pretpostavlja se sektorska ortogonalnost ili prethodna kritična spektralna ograda za te opće geometrije; N-pair norma nije puna Gramova norma zbroja više parova. Za proizvoljnu referencu treba još zadržati križne spektralne Gramove članove i rezidual svih parova, te certificirati evoluciju. To je konkretan otvoreni nastavak, ne već zatvoren opći slučaj.

## 6. Reprodukcija
Iz evidence/CORE-COMPOSITE37 uz PYTHONPATH=../CORE-COMPOSITE36:../CORE-COMPOSITE35:../CORE-GAMMA-R3-33:../CORE-GAMMA-R3-34 pokrenuti python composite37.py; python extra37.py; python derive37.py i python general_moments37.py (SymPy za zadnja dva). Lokalni ZIP sadrži roditeljske skripte i izvršene rezultate. Blobovi composite37.py 87c67061928fea1e62ef64c157563277188d6637, derive37.py 960ee648ec0d7dc9e71954c6337cda85d8b05714, general_moments37.py 9a648468c221d339f5eb2023ad7073a42c6801f5, extra37.py 59e0f363ed80fe98e8521a9d06b0fbb3e99a8d87. SHA256: results37.json d7b0f3fb22dfdc8c628f20342275309cbcc42394302408d1a21f409ff933547f; fine37.json 0e4d2b5ce8a631a4f5ed39bd2cc079642f015215886288e5c761def56baf66ed; baseline37.json f1d4e27c780c983b3e888b7a02c9abed2a1aa6010c7728ad9051a25b59ec5d4c; general_moments37.json e1b6a5a0a7a199b1d4d8e4593ebacf843fc09e463c2e9768ae98c009511a8a6b. Nema novog native Corea, DNS integracije, PDF izmjene ili neovisne stručne recenzije. R³ OPEN.
