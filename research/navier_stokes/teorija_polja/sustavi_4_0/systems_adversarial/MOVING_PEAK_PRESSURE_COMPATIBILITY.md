# Puni tlak jedne stvarne zone: kompatibilnost skala i eliminacija daleke obnove

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak MOVING_PEAK_LOCAL_ENERGY_BRIDGE i SIGNED_MINIMUM_ACTIVE_SCALE. Egzaktni identiteti i ograde na stvarnom glatkom prefiksu neforsiranog R³, ν>0. Bez dodatnih energetskih rezervi, ¾D₃ netaknuto. Ne postoji slobodno biranje tlaka pri promjeni skale.

## 1. Zona, centar i tlak nisu nezavisni početni podaci

Za stvarni vrh u t_j neka M_j=||curl u(t_j)||∞, R_j=√(ν/M_j), h_j=εR_j²/ν, kao u prethodnom dokazu. Fiksiraj R_j unutar prozora [t_j−h_j,t_j]. Centar y_j(s) zadovoljava y_j'=m_j=avg_{B_R(y_j)} u(s), y_j(t_j)=x_j. Sve su to opažaji iste putanje iz izvornog t=0.

Na fiksnoj referentnoj kugli B_R(0) stavi v(s,z)=u(s,y(s)+z)−m(s), p_y(s,z)=p(s,y(s)+z). Puni tlak je p=(-Δ)^−1 ∂_i∂_j(u_i u_j) s uobičajenim konačnoenergetskim R³ izborom, do prostorne konstante; nije nezavisna tenzorska varijabla. Tlačni Hessian zadovoljava −tr(Hess p)=tr((∇u)^2). U ubrzanom okviru egzaktno je

    v_s+v·∇v=−∇p_y+νΔv−m′,  div v=0,  avg_B v=0.

Integracija u fiksnoj kugli daje **stvarnu akceleraciju centra**:
    m′=−avg_B(v·∇v)−avg_B∇p_y+ν avg_B Δv.

Oduzimanjem, egzaktna unutarnja jednadžba zone:

    v_s + [v·∇v−avg_B(v·∇v)]
        = −[∇p_y−avg_B∇p_y]+ν[Δv−avg_BΔv].

Dakle prostorno uniformni tlačni gradijent ubrzava centar, ali ne može sam proizvesti unutarnju diferencijalnu brzinu. On nije izbrisan iz fizike; preuzet je stvarnom akceleracijom centra. Puni tlak i svi rubovi ostaju. Množenje s v daje već izvedeni K_R′+νG_R=Φ_R, K_R=1/2∫_B|v|², G_R=∫_B|∇u|²; sve prosječne sile točno nestaju iz unutarnjeg rada zbog ∫v=0.

## 2. Koordinatni prikaz na stvarnim skalama; nema reseta

Na j-tom prozoru τ=(s−t_j)ν/R_j², z=(x−y_j(s))/R_j, definiraj V_j=(R_j/ν)(u−m_j), Π_j=(R_j²/ν²)p. Tada unutarnja jednadžba iz 1 vrijedi na B_1, s jediničnom viskoznošću i mean-free nelinearnošću, tlakom i ΔV_j; nije novi nezavisni Cauchy problem. Cijeli `Π_j` izračunat je iz istoga originalnog u; vlastiti curl je ω_j=(R_j²/ν)ω, na stvarnom rekordu =1, na prvom rekordnom prozoru ≤1. Ako umjesto mean-free jednadžbe uključimo potencijal ubrzanog okvira, to je samo točno poznat linearni član u z, čiji je Hessian nula.

Na svakom preklapanju dvaju stvarnih prozora i istom fizičkom (s,x) moraju vrijediti točne kompatibilnosti:
    z_i=(x−y_i(s))/R_i, τ_i=(s−t_i)ν/R_i²,
    V_j(τ_j,z_j)=(R_j/R_i)V_i(τ_i,z_i)+(R_j/ν)(m_i−m_j),
    Π_j=(R_j/R_i)² Π_i   (uz isti gauge tlaka),
    ∇_z Π_j=(R_j/R_i)³ ∇_z Π_i,
    Hess_z Π_j=(R_j/R_i)^4 Hess_z Π_i.
Zadnja dva izraza odnose se na stvarni p, ne na mean-oduzete gradijente različitih kugli; za njih treba zadržati razliku dvaju stvarnih prosjeka. Na preklapanju se ne smije birati tlak, faza ili početni profil nezavisno po skali. Ove su jednake fizičke vrijednosti prikazane u dva koordinatna sustava.

Normirana disipacija je D_j=∫_{−ε}^0∫_{B_1}|∇_z V_j|²=(νR_j)^−1∫G_R. Prethodna lema daje D_j>δ za svaki stvarni dovoljno kasni vrh; nije dokaz ∑D_j<∞.

## 3. Kvantitativna eliminacija udaljenog tlaka istog u

Za jedan stvarni presjek i centar y, ρ≥2R, uzmi glatki radijalni χ_ρ=1 na B_ρ(y), 0 izvan B_{2ρ}(y), ∇χ_ρ≤c/ρ. Tlačni dijelovi p_N i p_F dobiveni su iz istog u_i u_j s faktorima χ_ρ i 1−χ_ρ. p=p_N+p_F u standardnom Rieszovom prikazu. Ne diferencirati cutoff u vremenu: ovdje se radi o prostornom rastavu na svakom stvarnom presjeku. p_F harmonijski unutar B_ρ.

Četvrte derivacije Newtonova kernela G=1/(4π|x|), kontrahirane s unitarnim vektorima a,b i s u,u, imaju bound
    |D⁴G[a,b,u,u]| ≤ (105+6·15+3·3)/(4π |x|⁵) |u|² = 204/(4π |x|⁵)|u|².
Za x∈B_R(y), z izvan B_ρ, |x−z|≥|z−y|/2. Zato
    ||Hess p_F||_{L∞(B_R),op} ≤ c_p U₀/ρ⁵, c_p=1632/π.
Ovo je konzervativna apsolutna konstanta, ne optimalna. U₀=||u₀||₂² iz JEDNE energetske bilance. Uniformni dio ∇p_F(y) ne ulazi u −∫_B v·∇p_F. Ostatak i mean-oduzeta sila su zato točno ograničeni:
    |∇p_F(x)−avg_B∇p_F|≤2R c_p U₀/ρ⁵,
    |−∫_B v·∇p_F|≤c_p U₀ R/ρ⁵ ∫_B|v|
                     ≤ C U₀ R^(7/2)/ρ⁵ sqrt(G_R).
Zadnji korak Poincaré (v ima nultu sredinu), zatim Cauchy u kugli. S h=εR²/ν i D=(νR)^−1∫_h G_R dobiva se
    |∫_h −∫_B v·∇p_F|/(ν²R) ≤ C sqrt(εD) U₀R⁴/(ν²ρ⁵).
Ovo je točna ograda samo tog potpisanog tlačnog dijela iz prethodnog zajedničkog rubnog rada; ne proglašavati znak ni nezavisnu rezervu.

## 4. Daleka konvekcija i deformacija također otpadaju u relativnoj zoni

Za isti χ_ρ, u_F=curl(−Δ)^−1[(1−χ_ρ)ω], u_N=curl(−Δ)^−1[χ_ρω]. R³ konačna energija i solenoidalnost daju u=u_N+u_F. Ne tvrdi se da su u_N,u_F zasebne NS putanje. U B_R polje u_F je harmonijsko.

Za ∇u_F kernel je druge derivacije G (O(d^−3)) sparene s curl u. Integracija po dijelovima na izvornom u prebacuje još jednu derivaciju na kernel ili cutoff. Na vanjskom području oba resulting kernela su O(|z−y|^−4), izvan ρ (kad derivira χ_ρ podržan je u annulus ρ..2ρ). Njihova L² norma je O(ρ^−5/2). Bez pretpostavke o veličini ω u dalekom polju:
    ||∇u_F||_{L∞(B_R)} ≤ C sqrt(U₀)/ρ^(5/2).
Rub u beskonačnosti opravdava L² i rezanje; lokalni kernel je nesingularan. Zato i relativni transport iz dalekog polja u_F−avg_B u_F ima normu ≤2R C sqrt(U₀)/ρ^(5/2). U bezdimenzijskoj zoni njegova brzina, deformacija i normirana Hessian tlačna reakcija zadovoljavaju

    ||(R/ν)(u_F−avg_B u_F)||∞ + ||(R²/ν)∇u_F||∞ ≤ C sqrt(η),
    ||(R⁴/ν²) Hess p_F||∞ ≤ c_p η,
    η=U₀R⁴/(ν²ρ⁵).

Isto za punu relativnu tlačnu silu (R³/ν²)(∇p_F−avg_B∇p_F), s faktorom 2c_p. Vidjeti da η nije omjer proizvoljno biranog lokalnog i vanjskog tlaka, nego a priori gornja cijena iz stvarnog u.

## 5. Zbroj svih kasnih rekordnih prozora bez pretpostavke o njihovom preklapanju

Nulta energija trivijalna; neka L_E=U₀/ν²>0 (duljina). Na hipotetskim prvim record-vorticity udvostručenjima M_j=2^j M₀, R_j=2^(−j/2)R₀. Za dovoljno velike j izaberi ρ_j=L_E^(1−γ) R_j^γ, s fiksnim 0<γ<4/5. Tada ρ_j≥2R_j i
    η_j=(R_j/L_E)^(4−5γ),  Σ sqrt(η_j)<∞, Ση_j<∞, Ση_j²<∞.

Iz 3–4:
* Na svakoj zoni, normirana (relativna) sila dalekog tlaka i njegov Hessian te normirana daleka deformacija i relativni drift idu na nulu uniformno.
* Integrali dalekog strain-a uz bilo koju povijest ostalu unutar B_R tijekom h_j ograničeni su C ε sqrt(η_j); zbroj tih gornjih brojčanih ograda je konačan. Ne tvrdi se da globalni vrh nužno ostaje u istoj kugli.
* Normirani akcijski integral Hess p_F kroz svaki prozor jednako je ≤C ε η_j (koristiti R_j²/ν puta vremenski integral stvarnog Hessiana), supsidijarni zbroj konačan.
* Za svaki fiksni α>0, apsolutni normirani tlačni rad iz 3 ≤ α D_j + C_α ε η_j², sa sumabilnim ostatkom. **αD_j uspoređuje se isključivo sa stvarnom disipacijom istoga prozora**; ne zaključujemo da je ΣD_j konačna niti štedljivu cijenu iz jedne zone trošimo ponovno. Ne zbrajati preklop kao nezavisnu energiju. Ograde ne zahtijevaju da se centri ne razdvajaju, ne zahtijevaju istu orijentaciju, ni disjunktne prozore.

**Stvarni napredak:** dio punog tlačno-deformacijskog sustava iz udaljenosti >ρ_j ne može sam održavati order-one normiranu obnovu na svim sve kasnijim rekordnim zonama. Ni linearna translacija nije izvor lokalne strukture. Ostaje bliski i međuprostorni dio, koji može sadržavati punu nelinearnu reakciju. Ovo ne isključuje stvarnu zatvorenu dinamiku na tom dijelu.

## 6. Dodatni točni dihotomijski prikaz intermedijarnih annula bez globalnih maksimuma

Fiksiraj presjek, centar y i r_n=2^n R, G_n=∫_{B_{r_n}}|∇u|², m_n=avg_Br_n u. Za j≥1,
    |m_j−m_{j−1}|≤C r_j^(−1/2) sqrt(G_j).
Galilejevski centriraj `v=u−m_0` u ovom presjeku kroz R³; ∂_i∂_j(v_i v_j)=∂_i∂_j(u_i u_j) jer div u=0 i m_0 prostorno konstantan. Za Hessian tlaka globalna distribucijska formula iz v je ista (derivati konstantnih i solenoidalnih križnih članova se ponište). Pri rezanju nastane druga raspodjela bliskog/dalekog tlaka od §3: ne miješati dijelove iz različitih raspodjela. Hessian kernela integrabilan je u beskonačnosti za v s konstantnim pomakom; lokalni singularni dio definiran distribucijski.

Za centrirani tlačni izvor iz područja |z−y|≥2R, kernel Hessiana je nesingularan u B_R. Poincaré i stvarna razlika sredina daju po annulu r_n..r_{n+1}
    ∫_{annulus}|v|² ≤ C r_{n+1}² G_{n+1}
                      + C r_{n+1}³ (Σ_{j=1}^{n+1}r_j^(-1/2)√G_j)².
Pomnožiti s r_n^(-5) i zbrojiti n≥1. Za drugi zbroj koristiti diskretnu ℓ² konvoluciju:
    r_n^(-1)Σ_{j≤n}r_j^(-1/2)√G_j = Σ_{j≤n}2^(-(n−j)) r_j^(-3/2)√G_j.
ℓ¹ norma geometrijske jezgre je 2; stoga square-sum ≤4 Σ r_j^(-3)G_j. Dobiva se
    ||Hess p_{F,centered}||∞≤ C Σ_{j≥1} r_j^(-3) G_j.
Normirani vremenski integral u prozoru h istoga centra (r_j fiksni unutar prozora) slijedi
    (R²/ν) ∫_h ||Hess p_{F,centered}||∞ ≤ C Σ_{j≥1}(R/r_j)² D_{r_j,h},
    D_{r_j,h}=(ν r_j)^(-1)∫_h G_j.
Dakle nije potrebna jedna globalna norma na svim annulusima; stvarni međuradijalni gradijenti sa svim svojstvima sredina ulaze s točnim geometrijskim faktorima. Nije dokaz da je RHS univerzalno malena ili sumabilna po svim rekordima; posebno, to nije ograda cijelog near-source Hessiana u B_{2R}. Ne dodavati kao novu rezervu na cijenu §5; drugi kompatibilni rastav.

## 7. Povrat α iz pune jednadžbe

Na stvarnoj materijalnoj povijesti gdje w=|ω|>0, ξ=ω/w, A_u=∇u, α=ξ·Sξ. Budući da antisimetrični dio A_u annihilira ξ (ω je njegova os), iz pune jednadžbe D_t A_u=−A_u²−Hess p+νΔA_u i D_t ξ=(I−ξ⊗ξ)(Sξ+νΔω/w) slijedi
    D_t α=−α²+|(I−ξ⊗ξ)Sξ|²−ξ·Hess p ξ
           +ν ξ·ΔA_u ξ+2ν Sξ·(I−ξ⊗ξ)Δω/w.
Nije dopušteno zadržati samo pozitivan orijentacijski rad niti izbaciti negativni −α² ili miješanu viskoznost. U stvarnom maksimumu (log M)′=α−νd, d je prethodna geometrijska zakrivljenost. Pri promjeni maksimuma koristiti njegov stvarni aktivni presjek, ne umjetnu materialnu granu. Daleki tlak i daleka relativna deformacija iz §5 kontrolirani su na tim zonama za povijest koja ostane unutra; ne mogu se samostalno birati. Miješanja s lokalnim S u kvadratičnim članovima nisu automatski ogradila cijelu α dinamiku.

**Sljedeći dokazni napad:** zajednički bliski/intermedijarni stvarni p, `|(I−ξξᵀ)Sξ|²−α²`, geometrijska difuzija d i točno nasljeđivanje lokalne pohrane preko preklapanja. U svakom prozoru NEMESIS neka verificira mean-free jednadžbu, cijeli Poissonov tlak, oba kompatibilna prostorna rastava, stvarne potpise i uvjete skale; posebno pravila preklapanja §2. Ne radi proizvoljne nezavisne normalizirane putanje. Ne tvrdi PASS numerike bez razlučivog prostorno-vremenskog gate-a. Ovdje nije izveden novi DNS, nego egzaktan izvod. 

Relevantni postojeći matematički okvir, ne tvrdnja novosti: [Constantin, local pressure formulas](https://arxiv.org/abs/1309.5789), [Bradshaw–Tsai, local pressure expansion](https://arxiv.org/abs/2001.11526). 

Globalna regularnost i kumulativna ograda bliskog sektora **OTVORENE**.
