# DRNAS — bliski potpis P₁: egzaktna afina jezgra, Betchov i stvarna lokalna zapreka

30.12.2026. **GLOBAL REGULARITY — OPEN.** Izravni napad na JEDINU metu iz STRICT_PROOF_DEPENDENCY_CUT, uz CENTERED_NEAR_PRESSURE_LOCAL_CRITICAL_FLUX. Nije uvedena nova pohrana niti F′. Puni neforsirani 3DNS R³, ν>0. ¾D₃ netaknuto.

## 1. Točno što se događa kad je prostorni rez vrlo malen

Iz prethodnog egzaktno potpisanog dvotočkastog rada, za A=∇u, S=(A+Aᵀ)/2, Ω=(A−Aᵀ)/2, r=ℓ n, |n|=1, 
    δ_{ℓ n}u(x)=ℓ B_{ℓ,n}(x)n,
    B_{ℓ,n}(x)=∫₀¹ A(x+θℓ n)dθ.
Zato s c₃=1/π²:
    P_{1,near ρ} = −c₃∫₀^ρ∫_{S²}∫ |B_{ℓ,n}n|² (n·B_{ℓ,n}n) dx dσ dℓ.
Sve je signed; ne odbacujemo negativnu kompresiju niti prilagođujemo faze. Ovdje B_{ℓ,n} nije nova rezerva; to je stvarni prosjek gradijenta na istom segmentu.

Za jedan fiksni glatki presjek, afina jezgra ima točno izračunljiv kutni koeficijent:
    ∫_{S²}|A n|²(n·A n)dσ
      =(4π/15)[tr(AᵀA)tr S +2tr(Aᵀ A S)]
      =(8π/15) tr(Aᵀ A S), jer tr A=0.
Globalna solenoidalna Betchov identiteta ∫tr A³=0 proizlazi iz ponovne integracije po dijelovima na brzom opadanju (det ∇u je null Lagrangian, tr A=0 ⇒ tr A³=3det A), pa po gustoći na glatkim prefiksima. Otvaranje: tr A³=tr S³+3tr(SΩ²), a tr(AᵀAS)=tr S³−tr(SΩ²). Kako Ω²=(ω⊗ω−|ω|² I)/4, integrirano
    ∫ tr(AᵀAS)=−∫ ω·Sω=−P₂,
gdje P₂=〈Lu,N〉 stvarni nelinearni enstrofijski rad. Slijedi **egzaktni mali-scale limit**
    lim_{ρ→0} P_{1,near ρ}/ρ = (8/(15π)) P₂.
Ovo nije uniformni limes prema mogućem T*. U približno afinoj jezgri kompresija nije sama po sebi nova informacija: ona se na vodećem redu vraća istom P₂.

## 2. Kontrolirani ostatak, bez novih derivata (i jasno gdje bound ne prolazi)

Za F_n(a)=|a|²(a·n), vrijedi |F_n(a)−F_n(b)|≤c(|a|²+|b|²)|a−b|. Na svakom stvarnom presjeku ||B||₃≤||A||₃ i
    ||B−A||₃ ≤ sup_{|h|≤ρ} ||τ_h A−A||₃
             ≤ c_* [∫ min(4,ρ²|k|²)|k|³ |û|² dk]^(1/2),
iz stvarne Hdot^(1/2) Sobolev norme gradijenta. ||A||₃²≤c_*² M₃. Dakle
    **|P_{1,near ρ}−(8/(15π))ρ P₂|
      ≤ c ρ M₃ [∫ min(4,ρ²|k|²)|k|³ |û|²]^(1/2).**
Ova ograda koristi samo spektar postojećeg M₃, bez četvrtog derivata. Na fiksnom glatkom presjeku integral u korijenu ide u nulu po dominated convergence; na rekordima prema T* to NIJE pokazano. Čak i ako ρ_j→0, ne smije se reći da je pogreška uniformno mala.

Na pravom C-rekordu I_j i ρ_j iz dokaznog reza, uz A₂=||Lu||², P₂=Z′/2+νA₂ točno, dobivamo:
    2∫_I P_{1,near ρ_j}−2ν∫_I M₃
     ≤ (8/(15π))ρ_j[Z(b_j)−Z(a_j)+2ν∫_I A₂]
       −2ν∫_I M₃
       + cρ_j∫_I M₃ [∫ min(4,ρ_j²|k|²)|k|³ |û|²]^(1/2)dt.
Ovo je konkretna alternativa direktnom napadu. Ne tvrditi `ρ_j Z(b_j)→0`, `ρ_j A₂≤M₃`, ni uniformno malu termalnu frekvencijsku razliku bez dokaza. Za zatvaranje treba stvarna desna strana <3 m_j/4 na neograničenom podnizu, ne samo postojanje formula.

Jednostavnija apsolutna ograda bez izdvajanja afine jezgre: |P_near|≤c ρ ||∇u||₃³≤cρ M₃^(3/2). Ako na neograničenom podnizu potpunih velikih C-rekorda ρ_j sup_I √M₃≤ν/c, onda bliski rad ≤ν M₃ na tim intervalima, što proturječi potrebnom neto 3m_j/4. Slabije je dovoljan odgovarajući M₃-ponderirani vremenski prosjek. Ovo zatvara tu točno definiranu podklasu, ali nije izvedeno za proizvoljan stvarni NS. 

## 3. Egzaktni protivnik lokalnoj točkastoj apsorpciji: stvarna afina jezgra

Želimo iskušati je li moguće jednostavno pokazati da unutarnji lokalni radialni rad uvijek plaća lokalna kritična gradient-difference disipacija. To je pogrešno.

A=diag(−2,1,1)a, a>0, traceless. Neka B(x)=−(1/3)x×Ax i ζ smooth compact cutoff jednak 1 na B₂(0). Legalni početak
    u₀=curl(ζ B)
je glatko, kompaktno, solenoidalno R³ polje, i u₀=Ax na B₂ jer curl(x×Ax)=−3Ax za homogeni div-free polinom stupnja 1. Puni NS ima svoj lokalni jaki tok i stvarni tlak iz Poissonove jednadžbe; tlak nije biran. Unutar afine jezgre Δu=0, −Δp=tr A²=6a² u t=0, ali stvarni Hessian ovisi o cijelom polju i izvornom rubu.

Za nenegativnu lokalnu ψ supported B₁ i |r|≤ρ≤1, oba kraja u afinoj jezgri:
    δu=Ar, δ∇u=0.
U egzaktnom C_{ψ,ρ} lokalnom zapisu D_{ψ,ρ}=0. Ipak radialni signed rad je STROGO pozitivan: tr(AᵀAS)=tr A³=−6a³, pa kutni integral =−16π a³/5. Za glatki radialni w_ρ=χ(|r|/ρ)|r|^-4 s nenegativnom opadajućom χ kako prije,
    c₃∫ ψ e_rel δu·∇_r w_ρ
      = −(c₃/2) (∫ψ) (∫₀^∞ [4χ(s/ρ)−(s/ρ)χ′(s/ρ)]ds)
         ·∫_{S²}|An|²(n·An)dσ >0,
jer srednji integral =5∫₀^∞χ(s/ρ)ds>0. Također sharp near P₁ u jezgri je pozitivan. 
Dakle lokalni unutarnji kompresivni rad može biti strogo pozitivan uz **nulti lokalni gradient-difference viskozni gubitak** u tom presjeku, čak i za legalan puni NS. Ne postoji univerzalna točkasta nejednakost "taj rad ≤ fiksna konstanta × νD_{ψ,ρ}". Ovdje ne tvrdimo da lokalni C_{ψ,ρ}′ mora biti pozitivan: stvarni pressure i midpoint transport rubovi su upravo ono što može kompenzirati, te će stvarna evolucija brzo izmijeniti afinu jezgru. Ne radi se o blow-up svjedoku niti o nelokalnom patchu zamijenjenom umjetnom jednadžbom.

## 4. Reproducibilni gate

[audit_near_affine_betchov.mjs](audit_near_affine_betchov.mjs) izvršen točnim cjelobrojnim računom: PASS za 4.096 tracefree matrica, angular fourth-moment contraction, dva Betchov polinomska identiteta i konkretni A=diag(−2,1,1). Kontinuirani integralni identitet i compact-curl afini fixture dokazani su gore; gate nije DNS i ne dokazuje buduću kumulativnu ogradu.

## 5. Rezultat napada

DOKAZANO: točni mali-scale koeficijent bliskog P₁, stvarna ograda ostatka kroz postojeći M₃ spektar, dodatni uvjetni rekordni gate i legalni afini kontratest lokalnoj točkastoj apsorpciji. 
Ovaj pokušaj NE zatvara opću preostalu potpisanu kumulativnu ogradu. Sada je preciznije zašto: lokalni linearni strain može napajati kompresiju bez lokalne relative-gradient disipacije, a afina jezgra se u potpunoj dinamici vraća enstrofijskom P₂ radu. Zato treba dokazati kumulativni odgovor punog tlaka, promjene geometrije i radialne regeneracije uz isti P₂/C rekord; nije dopušteno pretpostaviti točkasto lokalno kočenje. Ne uvoditi novu pohranu. **Globalna regularnost OTVORENA, ¾D₃ netaknuto.**
