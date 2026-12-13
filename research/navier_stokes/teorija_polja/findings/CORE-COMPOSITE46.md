# CORE-COMPOSITE46 — modalno težinska deformacija i aktivna negativna kontrola
13.12.2026. Nastavak [COMPOSITE45](CORE-COMPOSITE45.md), [SCHUR21](CORE-SCHUR21.md), [COMPOSITE43](CORE-COMPOSITE43.md). Egzaktne analitičke nejednakosti uz glatki neforsirani nestlačivi NS. Neovisni lokalni periodički Fourier–Galerkin referentni pokusi, ne native CORE ili kontinuumski certifikat. R³ OPEN.

## 1. Modalno težinska donja granica deformacijskog rada
Oznake COMPOSITE45: h=P_{≥H}b, z=P_[H−2K,H)b, H≥4K, ℓ=(1−ρ−V)b, S=sym∇ℓ, g=P_{≥H}P_Leray(Sz), Rm=(|ξ|²−x0 K²)V. Na visokom pojasu P(k)=ν(1−ρ)(|k|²−x0 K²)>0. Pmin=ν(1−ρ)(H²−x0 K²). Za solenoidalni ℓ, q·ℓhat(q)=0, Shat(q)=i(q⊗ℓhat+ℓhat⊗q)/2 i njegova kompleksna operator norma jednaka je |q||ℓhat(q)|/2: u ortogonalnoj bazi s prvom osi q/|q| matrica ima samo red/stupac s transverzalnim vektorom; dva nenulta singularna broja jednaka su njegovoj normi. Vrijedi i za kompleksne koeficijente.
Definiraj
μ_H=sup_{|k|≥H} ∫_{|l|≥H} [|k−l||ℓhat(k−l)|/(2 sqrt(P(k)P(l)))] dl /(2π)^(3/2)
za unitarni Fourier na R³. Na T³ zamijeni integral sumom Fourierovih koeficijenata s normaliziranim prosjekom; u Galerkinu ograniči k,l na zadržanu mrežu. Simetrična nenegativna jezgra (realno ℓ) ima operator normu ≤μ_H Schurovim testom. Stoga |<h,Sh>|≤μ_H<h,Ph>. Solenoidalne projekcije ne mogu povećati normu. Budući da ℓ ima potporu |q|<2K, μ_H≤L/(2Pmin), gdje je L Fourierova L¹ norma gradijenta iz SCHUR21 s odgovarajućim faktorom normalizacije. Stari kriterij koristi L/Pmin<1. Novi koristi stvarnu modalnu raspodjelu P umjesto samo najmanje P, i simetričnu deformaciju umjesto cijelog gradijenta.
Ako μ_H<1, dovršenje kvadrata s (1−μ_H)P daje trenutačni visoki blok
Hnet=−2<h,g>−<h,Ph>−<h,Sh>−νR_z ≤ <g,P^(-1)g>/(1−μ_H)−νR_z.
Kriterij neovisan o izmjerenom smjeru h: <g,P^(-1)g>≤(1−μ_H)νR_z. Ako μ_H≥1, ne koristiti ovaj oblik. U svim slučajevima vrijedi Hnet≤C+μ_H D−D_z, C=<g,P^(-1)g>, D=<h,Ph>, D_z=νR_z; integrirati s težinom w iz COMPOSITE45. Ovo nije apriorna kontrola D, ali ne zahtijeva stvarni predznak deformacije. Može se uzeti minimum s drugim valjanim ogradama istog funkcionala; ne zbrajati disipaciju više puta.

## 2. Analitički početni protuprimjer univerzalnoj apsorpciji
Na T³ 2π, K=2,H=8,ρ=1/16, Qcut=.5, početni ℓ=a=(0,cos(2x),0). Donor z=.6(1,−1,0)/sqrt(2) cos(5x+5y+z_coord). Spektralni g je projekcija Sz na |k|≥8, s jednim nenultim parom modova ±(7,5,1) i normom .3 sqrt(73/150). Izaberi h=−.30g/||g||, zatim normaliziraj cijelo polje a+z+h faktorom α=1/sqrt(.385), E=1. Fourierova ortogonalnost daje <h,Sh>=0: S ima samo frekvencije ±(2,0,0), a hᵀh proizvodi 0 i ±2(7,5,1). Z_K(0)=.28814935064935>0. Točna početna vrijednost:
J=2*.30*.3 sqrt(73/150) α³=.5256506567664263 (decimalni prikaz);
R_z+R_h=(15/16)[(51−19/4)*.18+(75−19/4)*.09] α²=35.667613636363626.
Hnet(0)=J−ν(R_z+R_h)>0 za 0<ν<νcrit=J/(R_z+R_h)≈.01473747759313. Na ν=.001: Hnet≈.489983043130063. Obrt predznaka h mijenja J u −J bez promjene energije, R ili nultog početnog deformacijskog rada; Hnet je tada negativan. To je točan kinematički početni protuprimjer univerzalnoj nepozitivnosti visokog bloka na T³. Lokalna glatka egzistencija i kontinuitet daju dovoljno kratak stvarni pozitivni vremenski prozor za pozitivnu početnu marginu. Ne dokazuje pojavu singularnosti ni protuprimjer kriteriju uz njegove premise. Hnet je doprinos bliskom potpisanom impulsu nakon visokog i bufferskog viskoznog troška, nije samostalno d/dt energije h.

## 3. Izvršeni novi lokalni referentni pokusi
7 periodičkih 3D Fourier–Galerkin RK4 integracija, strogi 2/3 rez, N32/N40, dt=.005/.0025, T=.12, K2,H8. Početna energija 1. Tri rafiniranja usklađenog polja, obrnuta faza, dodatna 3D perturbacija (seed42, amplituda .04, pet transverzalnih modova), dvije veće viskoznosti. 103 snimke. 768 kandidatskih preklapajućih prozora s pozitivnim Z na snimkama; eksponencijalna kvadratura komadno-linearnog interpolanta. Najkraći viskozni prozor τ=5, T=.12, niti jedan puni prozor. Max split defect 7.494005416219807e−16; min uzorkovani S+μ_H D=0.04252298225583309. Maksimalni μ_H/(L/Pmin)=.48393152751206253, dakle modalna ograda barem 51.60% manja od starog koeficijenta, ali nije jednaka točnoj negativnoj svojstvenoj vrijednosti. FFT konvolucija i RK4 u floating point, bez usmjerenog zaokruživanja, nema intervalne provjere.
|N|ν|dt|faza|pert|Hnet(0)|Hnet(.12)|impuls [0,.12]|poz. prozori|
|---|---|---|---|---|---|---|---|---|
|32|.001|.005|+|0|.4899830431|.1376003789|.0391890371|78/78|
|40|.001|.005|+|0|.4899830431|.1352243399|.0391014426|78/78|
|32|.001|.0025|+|0|.4899830431|.1376003762|.0391971325|300/300|
|32|.001|.005|−|0|−.5613182704|−.5409754961|−.0706780416|0/78|
|32|.001|.005|+|.04|.4858153685|.1368986546|.0388818550|78/78|
|32|.02|.005|+|.04|−.1937338078|−.4201745994|−.0363489740|0/78|
|32|.05|.005|+|.04|−1.2667061916|−.8389267499|−.1192049334|0/78|
Ukupno 534 pozitivna prozora, nisu neovisni događaji. N32/N40 razlika impulsa .224% na usklađenom polju; dt/2 razlika .021%, bez konvergencije svih visokih modova. E(T) N32 ν=.001 +≈.9944383332, faza −≈.9944568477. Nova modalna koercivnost na ν=.05 vrijedi u svih 13 snimki; stari a0≤0 na svih 13. Početno μ_H=.5856527379 prema starom L/Pmin=1.2334328002, nova gornja granica Hnet≤−.8014898997; stvarni Hnet=−1.2667061916. Svih 13 novih Schur granica negativno, najmanja razlika od stvarnog Hnet .1072727336. Pri ν=.001 μ_H≈26–29, prevelik za koercivnost; i pri .02 μ_H>1. Nova opća ograda C+μ_HD−D_z pri .02 daje negativan kumulativni rezultat −.0032432156 na [0,.12], stvarni −.0363489740. Pri ν=.001 vrlo široka, .6614685137 za stvarni .0391890371. Ne proglašavati univerzalno povoljan predznak.
Provenijencija: near46_adversarial.py SHA256 57674617f00d49c94b600c8a230895e283e7bd544683b20535d833e55bbdf71b; near46_adversarial.json 343bf51c0102d0bd1135c2ded3e706c5d362e115b93e66dd0b640a077783b58f; near45_schur.py 6e7d05271070eaca582684da7766067ca00552c16c0dc10c73638cf1ad36d3e6. Lokalni ZIP s tri datoteke CRC PASS. Tekst i sažetak u main, ZIP ostaje lokalni.

## 4. Daljnji cilj
Nema univerzalnog znaka Hnet; potrebno kontrolirati potpisani impuls kroz stvarni odnos sprege, spektralnog repa i disipacije. Sljedeće: zadržati matricu P^(-1/2)P_high S P_high P^(-1/2) umjesto apsolutnih Fourierovih blokova, dokazati oštriju negativnu spektralnu ogradu uz rigorozan rez i njegov ostatak; ispitati stvarne pune viskozne prozore, osobito unaprijed napunjeni rep i aktivnu obnovu; povezati sa zajedničkim COMPOSITE43 uvjetom, bez dvostrukog brojanja. Ne poistovjetiti ove lokalne testove s native CORE ili certifikatom R³. Glavni PDF i runtime neizmijenjeni.

