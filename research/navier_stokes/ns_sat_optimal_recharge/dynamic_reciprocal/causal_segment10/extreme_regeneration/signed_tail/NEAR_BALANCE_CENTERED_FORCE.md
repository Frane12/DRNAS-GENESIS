# Potpisani centrirani materijalni izvor pri p_* ~ a

Referenca: [postojeći zbroj na razinama, (1)–(J)](net/README.md), commit e5ac9245eaf85ad6b6067867de62da6db4d86f46. Radimo na istom glatkom neforsiranom NS rješenju na R³, ν>0, s punom normalizacijom U=||u||₂², Z=||∇u||₂². Nema novog izvora ni alokacije 3D₃/4. Ovo je egzaktna redukcija, ne završna gornja ograda.

## 1. Simetrična kontrakcija bez dijeljenja s p_*-a

Neka L=Δu, A₂=||L||₂², P=⟨L,G⟩, h=𝓟G, G=(u·∇)u, g=|G|, e=G/g. Za postojeći prag C i test φ=e l_C definirajmo

    V = 𝓟[(∇φ+(∇φ)ᵀ)u],
    D_C = D_{r,C}+D_{a,C},
    T_C = 2ν∫(∇u)(∇u)ᵀ:∇φ,
    L_C = ∫g l_C ≥0.

Divergencija je po drugom indeksu. Svi integrali su prostorni na R³; prag se pri prostornoj derivaciji drži fiksnim. Test je nula u blizini g=0 jer je C>0. Lančana pravila vrijede a.e. ili preko glatkog približenja.

Budući da ∇p=h-G i ∫(G⊗u):∇φ=−∫u·∇E_C(g)=0, egzaktno vrijedi

    q_C = ⟨h,V⟩ + T_C.

Integracijom po dijelovima na Δ(u⊗u) dobivamo

    ν⟨L,V⟩ + T_C = −ν⟨ΔG,φ⟩ = D_C,

a testiranjem u smjeru u

    ⟨u,V⟩ = −2∫g l_C = −2L_C.

Prva jednakost zadržava zajednički rad i kutni dio; druga je kvadratna homogenost G, ne nova disipacija. Ako r=P/(νA₂)=p_*/a, h_⊥=h−νrL, tada ⟨h_⊥,L⟩=0 i

    q_C = r D_C+(1−r)T_C+⟨h_⊥,V⟩,
    𝒢 = w[d_F+(r−1)(D_C−T_C)+⟨h_⊥,V⟩−ρ S_C].       (NB1)

Na N_T se u NB1 dodaje upravo stari član 2ν² τdot β(p_*−a) da se dobije 𝒜. Na D_T se ne dodaje. Ne mijenjaju se maske, Π, memorija ni oduzimanje P_m. Omjer r koristi A₂>0, nikako malu razliku p_*-a. Ovaj zapis vrijedi i na točkama Z'=0.

## 2. Stvarna negativna reakcija vezana uz kinetički smjer

Postavimo k=Z²/(UA₂)∈[0,1), B=L+(Z/U)u. Tada ⟨B,u⟩=0 i ||B||²=A₂(1−k). Na R³ jednakost k=1 za netrivijalno L² polje nije moguća: značila bi Δu=−(Z/U)u, pa bi Fourierova masa bila na sferi mjere nula. Ne pretpostavljamo uniformnu udaljenost od k=1.

Budući da ⟨h,u⟩=0, možemo rastaviti stvarni h:

    μ = P/[A₂(1−k)],    h = μ B + h_T,
    ⟨h_T,u⟩=⟨h_T,L⟩=0.

Odavde slijedi

    q_C = T_C +(μ/ν)(D_C−T_C)−2μ (Z/U)L_C+⟨h_T,V⟩,

i zato egzaktno

    𝒢 = w[d_F+(r/(1−k)−1)(D_C−T_C)
           −2ν r Z/[U(1−k)] L_C +⟨h_T,V⟩−ρ S_C].     (NB2)

Na r>0 kinetički smjer daje stvarni nepozitivni član. Nije dopušteno dodati ga kao novu energetsku rezervu: on je dio upravo izvorne q_C. Član h_T je stvarni potpuno tangencijalni donor, okomit na oba globalna gradijenta; u njegovoj kontrakciji može se koristiti odgovarajuća ortogonalna projekcija V.

Nema skrivene degeneracije u uravnoteženom sektoru s a≥a_min>0. Naime Sobolev i interpolacija daju ||h||₂≤||G||₂≤C_S Z^{3/4}A₂^{1/4}. Kinetička ortogonalnost daje

    |P|=|⟨h,B⟩|≤C_S Z^{3/4}A₂^{3/4}√(1−k),
    |r| a^{1/4}≤C_S√(1−k),
    1−k≥r²√a/C_S².                                      (NB3)

Stoga za |r−1|≤1/2 i a≥a_min omjer u NB2 ostaje nedegeneriran, bez donje ograde U. Za k→1 u tom relativno uravnoteženom području nužno a→0; ondje se zadržava nedijeljeni NB1 i postojeće maske za mala a. Na k≤1/2 vrijedi |r/(1−k)−1|≤2(|r−1|+k). U grani U>0 ograničen odozdo i a≥a_min na rastućim rekordima k=ν⁴/(aUZ)→0. To je samo informacija o koeficijentu, ne ocjena produkta s D_C−T_C.

## 3. Što ova redukcija stvarno rješava, a što ne

Na p_*=a iz NB2 proizlazi

    𝒢/w = d_F + [k/(1−k)](D_C−T_C)
          −2ν Z/[U(1−k)] L_C + ⟨h_T,V⟩−ρ S_C.

Dakle iz same ravnoteže enstrofije ne slijedi gašenje materijalne proizvodnje. Pozitivni d_F ostaje u preuređenom izrazu; ne smije se ponovno računati ni odvojiti od preostalih članova. Nova meta za zajednički potpisani integral je baš tangencijalna kontrakcija i geometrijski kinetički debit iz NB2, zajedno s razlikom D_C−T_C i stvarnim d_F. Ovdje nije dokazana njihove međusobna kompenzacija. NB3 isključuje lažnu singularnost normalizacije na a≥a_min i relativnoj ravnoteži, ali nije ograda h_T.

Samo vremenska analitičnost Z ne daje uniformnu kontrolu blizu izoliranih nula Z'. Kao test nedostatnosti skalarnih satova, na razini j uz y reda 2^j dopustiti trajanje reda 2^{-3j/2} sa strogo pozitivnim ali proizvoljno malim (log y)' (na primjer red 2^{-j/2}). Skalarni kinetički trošak Σ∫Z dt konvergira kao Σ2^{-j/2}, dok Σ∫ w Z² dt divergira kao Σ2^{j/2}/j. Prijelazi između razina mogu trajati red 2^{-2j}; njihove kinetičke cijene su opet zbrojive. Odabrati fiksno a>0 dovoljno malo da dopusti p_*≈a u kubičnoj ocjeni, te postaviti p_*=a+(log y)'/(2τdot). Ovo ilustrira da skalarni satovi i izoliranost točnih nula ne daju cijenu zadržavanja; nije konstrukcija stvarnog NS polja i nije kontraprimjer regularnosti.

U daljnjem radu koristiti NB1/NB2 unutar Π i potpisanog zbroja (J), bez ponovnog trošenja već plaćenih izdvajanja. NEMESIS može na pohranjenim poljima odvojeno mjeriti D_C−T_C, −2μ Z L_C/U i ⟨h_T,V⟩, a provjeriti q_C i 𝒢 iz obaju egzaktnih zapisa. U blizini ravnoteže zadržati neposredno vremensko integriranje umjesto dijeljenja s |p_*-a|. Na svim rezovima zadržati originalne rubne i memorijske članove. Ograda drugog retka (J) reda O_data,T(ν²[1+log W]) ostaje otvorena.

**Status:** egzaktni algebarski i prostorni identiteti NB1–NB3; nije provedena nova simulacija niti dokazana globalna regularnost. FIZIKA FIRST. ¾D₃ netaknuto.

Dodatna egzaktna algebarska kontrola: 511 nedegeneriranih racionalnih vektorskih slučajeva, BigInt razlomci, provjereni NB1, NB2 i obje ortogonalnosti h_T; svi reziduali točno 0. Jedna degenerirana inicijalizacija izostavljena prema nenultim nazivnicima. To nije prostorna niti evolucijska NS verifikacija.
