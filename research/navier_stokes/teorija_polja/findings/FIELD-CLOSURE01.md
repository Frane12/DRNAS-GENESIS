# FIELD-CLOSURE01 — P1: jedinstveni egzaktni kostur i granica reducirane predikcije
12.12.2026. | Kandidat dokumentacijske dopune sinteze 2.9 EXIT04; nije novi dokaz regularnosti niti potpuni audit svih 333 inventarnih izraza. Baza 4a223fdf45a7b657b92429840fdc251cf97e2623. Izvori: [parna deformacija](FIELD-PAIR-DEFORMATION.md), [obnova](FIELD-PAIR-RENEWAL.md), [tlačna povratna veza](FIELD-PRESSURE-FEEDBACK.md), [spektralni kapacitet](FIELD-SCALE-FEEDING-CAPACITY.md), [registar FT27](../DOPUNA_2_7_REGISTAR.md), [#395](https://github.com/Frane12/DRNAS-GENESIS/pull/395) (otvoren, nije integriran). Povijesne numeričke izvore ne predstavljamo kao novo izvršavanje.

## Jedinstvena arhitektura
Domena R³ za glatke dovoljno opadajuće solenoidalne putanje ili T³, bez sile, konstantna gustoća i ν>0. p je tlak/gustoća, A_ij=∂_j u_i, S=sym A, ω=curl u, H=Hess p, D_t=∂t+u·∇. Status EXACT (izvedeno na glatkim putanjama; ne jamči njihovo globalno postojanje). Puni sustav je egzaktan uz kompletno početno polje, ne nova reducirana konstitutivna jednadžba.
- F1: D_t u=−∇p+νΔu; div u=0; −Δp=tr(A²)=|S|²−|ω|²/2. Na R³ odabrati odgovarajući opadajući Newtonov tlak, na T³ srednja vrijednost tlaka proizvoljna.
- F2: e=|u|²/2; ∂t e+div((e+p)u−ν∇e)=−ν|A|². Integracija daje E'=-ν||∇u||²₂ uz nestanak rubnih tokova. Za materijalni volumen V, d/dt ∫_V e=∫_∂V(−pu+ν∇e)·n−ν∫_V|A|². Lokalni rubni rad nije nužno negativan. Unutarnja relativna energija K=1/(4|V|)∫_V∫_V |u(x)−u(y)|² dxdy, ne energija jedne materijalne čestice.
- F3: D_t A=−A²−H+νΔA; D_t ω=Sω+νΔω. Enstrofija Z=||ω||²₂/2, Z'=∫ω·Sω−ν||∇ω||²₂. Za a=|ω|>0, ξ=ω/a: D_t a=a ξ·Sξ+νΔa−νa|∇ξ|²; D_t ξ=(I−ξξᵀ)Sξ+ν[Δξ+|∇ξ|²ξ+2(∇log a·∇)ξ]. Na nulama koristiti vektorsku jednadžbu.
- F4: materijalna karta X'=u(X,t), F=∂X/∂a0, F'=AF, det F=1; G=FᵀF. Pullback Laplaceova operatora za skalar f je div_a0(G⁻¹∇_a0(f∘X)). Nije nova fizikalna anizotropna viskoznost.
- F5: par r=x₂−x₁, v=u₂−u₁, ℓ=|r|>0, ε=|v|²/2, q=ε/ℓ², σ=r·v/ℓ². b=−δ∇p+νδΔu, r'=v, v'=b, ℓ'=σℓ, ε'=v·b, q'=v·b/ℓ²−2σq, σ'=2q−2σ²+r·b/ℓ². log q'=log ε'−2σ gdje ε>0 (derivacije logaritama, ne log derivacija); ℓ''/ℓ=2q−σ²+r·b/ℓ². Poprečni član 2q−σ²≥0, 2q−2σ² nema fiksan znak. Egzaktno ali nije autonomno u (ℓ,ε,σ).
- F6: fiksni translacijski invarijantan filter koji komutira s derivacijama i čuva konstante. U=G_ℓ*u, τ=overline(u⊗u)−U⊗U. ∂t U+U·∇U=−∇pbar+νΔU−div τ. K=|U|²/2, Π=−τ:S(U). ∂t K+div((K+pbar)U+τU−ν∇K)=−ν|∇U|²−Π. Π je potpisan međuskalni tok, ne dodatna molekularna disipacija; lokalni povrat moguć. τ i Π Galilejevski invarijantni; K nije. Filter može biti oštra Fourier projekcija za kontrolu ispod; ona nije pozitivni prostorni kernel.
- F7: ortogonalni spektralni pojas Q_j koji komutira s derivacijama: E_j=||Q_j u||²₂/2, E_j'=−<Q_j u,Q_j P(u·∇u)>−ν||∇Q_j u||²₂. Za particiju nepoklapajućih pojaseva zbroj nelinearnih prijenosa je nula. Ne poistovjetiti spektralni prijenos, lokalni filtrirani Π i materijalni rubni tok.

SI: u [m/s], p,e,ε,K (gustoće po masi) [m²/s²], A,S,ω,a,σ [1/s], H,q [1/s²], τ [m²/s²], Π,ν|A|² [m²/s³], ℓ [m], ν [m²/s], F,G,ξ bezdimenzijski. Integrirani E,Z imaju dodatni volumni faktor. Izvodi F1–F7 standardni/izvedeni identiteti, ne tvrdnja originalnosti. Potrebna je zasebna formula-by-formula provjera dokaza i simulacija za cijeli povijesni registar. Ovaj ciklus numerički testira samo prepreku zatvaranju F6, ne sve relacije.

## F8 — egzaktna negativna kontrola zatvaranja (T³, 2D3C)
Na kocki 2π uz cjelobrojni m≥5, u_±=(0,cos(mx),±cos(y−mx)). Oba glatka solenoidalna, U=P_{|k|≤2}u=0, jednake modalne energije i E=1/2 (volumni prosjek), jednake enstrofije. U·∇U=0, pa iz pune jednadžbe ∂t U_±(0)=±(1/2)sin(y)e_z: (u·∇)u=∓cos(mx)sin(y−mx)e_z, proizvod sadrži 1/2 sin y i visokofrekvencijski član, Leray ostavlja niskofrekvencijski e_z mod, viskozni niski član nula. τ_yz=±cos(y)/2, τ_yy=τ_zz=1/2, ostalo nula. Zato nema determinističkog točnog trenutnog RHS-a iz samog U i svih modalnih energija za ovu klasu. Ne opovrgava model s dodatnim faznim ili korelacijskim informacijama, uvjetnu/statističku predikciju ili regularnost. Posebni periodički ulazi, ne R³.

## Stvarni neovisni lokalni numerički test F8
NumPy, Fourier-Galerkin na 3D mreži, strogi komponentni 2/3 rez, Leray projekcija, rotacijski oblik nelinearnosti, RK4; m=5, ν=.01, T=.04, bezdimenzijski model. Dva predznaka u svakom od tri prostorno/vremenska para (šest dovršenih putanja). Izvršeno lokalno neovisno o DRNAS runtimeu, native Core NOT_RUN; nije opći 3D stress test. Kod [field_closure_check.py](../evidence/FIELD-CLOSURE01/field_closure_check.py), SHA256 786d9e066670eede68a202a601a8ad6f951c4c8d4f875f11e0c8e545ce5c7b17.
| N | dt | sin y amplituda +/− u t=.04 | abs. defekt ukupne energije |
|---|---|---|---|
|24|.002|±.01979079497988591|4.33681e−16|
|32|.002|±.019789501633615883|4.26742e−15|
|32|.001|±.019789501633615956|5.01335e−16|
Početni max |U| komponentno ≤1.454e−15; max komponentni defekt početnog tangenta 1.277e−15; inicijalna divergencija 0 prema diskretnoj mjeri. E0=.4999999999999996/.4999999999999999. Energijski ostatak je RK4-stadijski diskretni bilans, ne stroga kontinuumska ograda. N24→32 relativna razlika .00654%, dt kontrola na N32 ~3.7e−15 relativno; ovo je kontrola konvergencije, ne certificirana pogreška. Numerički PROŠLO za F8 u navedenom testu; neovisni NHC/PDE audit PENDING; R³ UNKNOWN.

## P2 — otvorene veze i prvi prediktivni cilj
1. Predvidjeti τ i njegovu divergenciju uz minimalno potrebne korelacije/geometriju; F8 dokazuje da modalna energija sama nije dovoljna.
2. U parnoj dinamici razlučiti lokalni i nelokalni H, kao i δΔu; ne zamijeniti ih univerzalno negativnim članovima.
3. Razlikovati trenutnu egzaktno rekonstruiranu predikciju iz punog u0 od reducirane predikcije. Zamrznuti modele, ulaze, horizonte, baseline i metrike prije novih holdout putanja. Prva meta potpisani Π i međuskalna promjena energije. Full-state tangent kao odvojena referenca, persistence/resolved-only i transparentni standardni closure baseline. Testirati neovisne random 3D/TG/multivortex, ν i mrežu/dt, bez budućih podataka. R³ odvojeno.
4. Ne tvrditi konačnu skalu, svjetsku jedinstvenost ni globalnu regularnost. Nema izmjene runtimea/rasporeda/PDF-a ili admissiona. Normalni exact-head CI/review prije main integracije.
