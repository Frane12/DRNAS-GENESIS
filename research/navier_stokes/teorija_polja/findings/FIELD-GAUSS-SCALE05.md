# FIELD-GAUSS-SCALE05 — razdvojena Gaussova deformacija i pripadna disipacija
13.12.2026. Nastavak SINTEZA27B i SCALE01–04. Pregledani SHARP28, APOST29 i naknadni APOST30 (main f394600dfdcbd4e28b5af1b7a18e82c46b808735). Ne prepisuju se paralelni nalazi. Egzaktni identiteti uz glatkoću, nova periodička Galerkin numerika, ne univerzalni zakon gašenja ili dokaz R³. Ne tvrdi se bibliografska novost.

## 1. Dva reda i PSD ostatak
Za glatki neforsirani solenoidalni NS na R³ uz dovoljan raspad, ili periodički T³, H_σ=exp(σΔ/2), v=H_σu, E=||u||²/2, F_σ=E−||v||²/2, Σ=H_σ(u⊗u)−v⊗v, S=sym∇v. J=−∫Σ:S, D=ν(||∇u||²−||∇v||²), F_σ'=J−D. Fizički L² na R³; normalizirani prosjek na T³.
Za Y~N(0,σ Id), Z=Y/√σ, w=u(x+Y)−v(x), Gaussova parcijalna integracija daje E[w Z_i]=√σ ∂_i v i E[w(Z_i Z_j−δ_ij)]=σ ∂_ij v. Ortogonalnost standardnih Gaussovih polinoma reda 0,1,2 i njihovi drugi momenti daju egzaktne projekcijske kovarijance
T1=σ Σ_i ∂_i v⊗∂_i v,
T2=(σ²/2) Σ_(i,j) ∂_ij v⊗∂_ij v,
R3=Σ−T1−T2≽0.
R3 je kovarijanca ostatka nakon oduzimanja linearne i kvadratne ortogonalne projekcije w, ne PDE rezidual. T1,T2≽0, R2=T2+R3. Ne treba invertirati kovarijancu. Na periodičkom prostoru koristi se periodičko proširenje u Gaussovu očekivanju. Ovo je elementarni konačni izvod Hermiteove dekompozicije, ne tvrdnja o novosti metode.

## 2. Egzaktno uparivanje s viskoznim troškovima
Neka x=σ|k|², w1=x exp(−x), w2=x² exp(−x)/2, w3=1−(1+x+x²/2)exp(−x). M_i=∫w_i|û|²=∫tr T_i (T_3=R3), D_i=ν∫|k|² w_i|û|², J_i=−∫T_i:S. Iz Parsevala M1+M2+M3=2F_σ, D1+D2+D3=D, J1+J2+J3=J. J1=σI(v), I(v)=∫curl(v)ᵀ S curl(v), D1=σν||Δv||². Dakle
F_σ'=σ(I(v)−νP(v))+(J2−D2)+(J3−D3).
Ovo je egzaktno računovodstveno razlaganje ukupne bilance; NE tvrdi se da su M_i neovisne energije ili da M_i'/2=J_i−D_i. Ponderi se spektralno preklapaju.
Za M_i>0 definiraj κ_i=D_i/(ν M_i), ℓ_i=J_i/M_i; F_σ'=Σ M_i(ℓ_i−νκ_i). κ_i ima jedinicu L^-2 (kvadrat efektivne frekvencije), ℓ_i i νκ_i su stope 1/T. Ako M_i=0, koristimo nedijeljenu bilancu (tada T_i=0 a.e. i D_i=0). Dokaz κ1≤κ2≤κ3: w2/w1=x/2 je rastući na x>0; w3/w2=Σ_(j>=3)2 x^(j−2)/j! je rastući. Za pozitivnu mjeru ponderiranu w_i, nagib očekivanja x pod dodatnim rastućim ponderom r jest Cov(x,r)/E[r]≥0. Za κ3 isto uz w2, monotona konvergencija i konačni momenti (ili glatko polje). Jedna spektralna sfera daje jednakost. Poredak ne nameće predznak J_i−D_i. Uključuje i niske frekvencije, ne novu spektralnu prazninu.
Za L=sup(−λ_min(S)), J3≤L M3; ako L≤νκ3, preostali viši rad apsorbira se vlastitim gubitkom. To je uvjet o stvarnom stanju, ne apriorna univerzalna ograda.
Za PSD T s eigenvalues a1≤a2≤a3 i S s λ1≤λ2≤λ3, tr S=0, definiraj B(T)=∫[(a3−a2)(−λ1)+(a2−a1)λ3]. Iz von Neumannove nejednakosti −∫T:S≤B(T). Stara SCALE04 ograda B_old=J1+B(R2), nova B_new=J1+J2+B(R3). Obje vrijede, pa koristi B=min(B_old,B_new). Nije dokazana univerzalna dominacija B_new (svojstvena ograda ne mora biti aditivna). Za [s,s+σ/ν] vrijedi ΔF_σ≤∫(B−D)dt. Treba rigorozno ograditi taj integral; uzorkovani trapezi nisu dokaz punog intervala. Povezivanje s TAIL-POOL09/Gaussovim kritičnim pragom iz SINTEZE27B i dalje zahtijeva uniformnu apriornu kontrolu svih malih σ.

## 3. Stvarno izvršena numerika
Šest novih periodičkih Fourier–Galerkin/RK4 integracija, T³ 2π, strogi komponentni rez 4|k_i|<N (kvadratni produkti kovarijance bez aliasinga i izvan zadržanih modova), normirani prosjeci; rotacijski puni projektirani operator, stage-konzistentna kvadratura E. Tri početna polja: TGV 4(sin x cos y cos z,−cos x sin y cos z,0), E0=2, te dva random solenoidalna seed173/229 s početnim |k|≤4 i E0=1 (CRYSTAL03 generator uz filtriranje i renormalizaciju). Isti početni koeficijenti u uspoređenim mrežama. Nema novog arhivskog raw FT31J proračuna.
|case|N|dt|ν|T|E(T)|σ|puni prozori (oba σ)|old/new/stvarni pad|
|---|---:|---:|---:|---:|---:|---|---:|---|
|TGV|24|.02|.05|1.2|1.12185290624|.02,.04|32|0/1/1|
|TGV|32|.02|.05|1.2|1.11600882601|.02,.04|32|0/1/1|
|TGV|32|.01|.05|1.2|1.11600878975|.02,.04|32|0/1/1|
|random173|32|.01|.02|.8|.66435671485|.008,.016|12|0/1/2|
|random173|40|.01|.02|.8|.66140061665|.008,.016|12|0/1/2|
|random229|32|.01|.005|.4|.96020355627|.001,.002|12|0/0/0|

312 dijagnostika, 132 preklapajuća uzorkovana puna klizna prozora; nije 132 neovisnih pokusa. Nova ograda numerički uža na 312/312 točaka (ne opći teorem). Trapezna ∫(B−D) negativna u 5/132 nasuprot 0/132 starih, stvarni krajnji F pad u 7/132, nijedan uzorkovani lažno negativni integrirani bound prema krajnjem ΔF. Max identitet 8.37546178245e−16; min PSD3 eigen −2.11758e−22 (floating roundoff u degeneriranom početnom TGV), min κ razlika −4.44089e−16, min slack B−J 3.39820e−7. Max stage energy defect 3.64466e−8; max |ΔF−trapez ∫(J−D)|=1.33467e−4. Opaženo J_i−D_i>1e−10 u 252,77,42 uzorka (prvi,drugi,viši red). Sve tvrdnje o prozorima numeričke, bez intervalne verifikacije.
TGV N32 dt=.01, σ=.02, [s,t]=[.8,1.2]: trapezni doprinosi redova +.00754597892247, −.00728980187355, −.00286669963113; ukupno −.00261052258221; ΔF=−.00261539750903. Stari bound +.00538833612398, novi −.00144741989823. Pri t=1.2 κ_i=12.7692563,24.2544774,39.8848447. Za σ=.04 na [ .4,1.2] prvi red daje +.0551121877559, drugi −.0190402322301, viši −.0165466664308; ukupni F raste. TGV .02 σ: F(T) razlikuje se ~.0082% N24→N32, ali κ3 raste 27.328→39.885, dakle visoki momenti nisu prostorno konvergirali. Na N32 prepolovljeni dt daje bliski integral nove ograde i E; ne tvrditi kontinuumsku točnost.
Random173 N40, σ=.008, [ .4,.8]: doprinosi +.00375216023316, −.00439329316514, −.00139153770434; ΔF=−.00203524623742, stari +.00619238692584, novi −.00075634523443. Pri ν=.005 (random229) σ=.002, puni [0,.4] pozitivna ukupna promjena +.00577660227653, integrirani viši red +9.8714e−8; 15/21 uzoraka tog reda pozitivno. Nije potvrđen univerzalni znak ni za viši ostatak. Niska ν samo jedna mreža; random40 visoki momenti još znatno odstupaju od N32.
## 4. Paralelni rezultat i sljedeći smjer
APOST30 izvještava o pet racionalno ograđenih prozora punog periodičkog problema do t=.005, H¹ pogreška ≤3.253393101e−8 i strogo pozitivan q' na svakom. To je jedan odabrani TURN24 podatak, ne globalni dokaz; taj audit ovdje nije ponovno izvršen. Dalje: povezati novi potpisani Gaussov rad s punim H¹ rezidualom, uvesti referentne ograde za vremenski integral i neovisne nisko-ν obitelji; ne zaključivati da diskretni prolaz znači R³.
Reprodukcija DRNAS_GAUSS_SCALE05.zip, 11 stavki, CRC PASS, SHA256 1c5df6977bfdbfac88a813acd9b476ec26fc09cc372a56e387673e1140f7eab1; script SHA256 229f439fa7d95716a77c6fcd9998bacbc24acc7233746d3c539a0f5e69d7c16b; summary SHA256 9e1270acfe621ef40404976168cc316755008f700f9261a7a00f7628a2786493. Python/NumPy/SciPy, svih šest naredbi u README; CRYSTAL03 initializer uključen. Samo tekstualni nalaz upisan ovdje, ZIP i kod lokalno. Nema novog native Core izvršavanja, PDF revizije, intervalne certifikacije, R³ ekstrapolacije ili proof-memory admissiona. Globalna regularnost OPEN/UNKNOWN.
