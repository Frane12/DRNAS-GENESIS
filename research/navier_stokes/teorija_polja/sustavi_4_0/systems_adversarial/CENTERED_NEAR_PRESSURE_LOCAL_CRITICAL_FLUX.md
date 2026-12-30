# DRNAS — bliži tlak i lokalni prostorni tok u egzaktnoj kritičnoj dvotočkastoj bilanci

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja LOCAL_TWO_POINT_CRITICAL_CONCENTRATION i MOVING_PEAK_LOCAL_ENERGY_BRIDGE. Puni neforsirani 3DNS R³, ν>0. Bez novog izvoda višeg reda, bez novih energetskih rezervi, ¾D₃ netaknuto. Ovdje zatvaramo određene prostorne RUBNE cijene, ne tvrdimo da je unutarnji kompresivni tok omeđen za proizvoljan početak.

## 1. Bolji egzaktni viskozni zapis: stvarni kritični gradijentni inkrement na istom z

Neka z=(x+y)/2,r=x−y, δu=u(x)−u(y), m=(u(x)+u(y))/2, e_rel=|δu|²/2, δp=p(x)−p(y). U tim koordinatama podjednako vrijedi
    δΔu = Δ_z δu = (1/2 Δ_z+2Δ_r) δu.
Prva jednakost je egzaktna zbog toga što x=z+r/2,y=z−r/2, ∂z djeluje na oba. Stoga iz pune dvotočkaste jednadžbe smijemo pisanjem difuzije izravno u z dobiti:
    **∂_t e_rel + div_z(m e_rel+δp δu)+div_r(δu e_rel)
       = ν Δ_z e_rel−ν|δ∇u|².**
Ovo je ekvivalentno starom zapisu s (1/2 Δ_z+2Δ_r)e_rel i |∇u(x)|²+|∇u(y)|², ali sada je negativni član točno gradient DIFFERENCE. Zbog toga nema singularnog pojedinačnog dalekog ν člana u r integralima. Tlak je puni stvarni `δp δu` z-tok; ne mora biti malen lokalno. 

Za glatku nenegativnu prostornu masku ψ(z,t), radialni cutoff w_ρ(r)=χ(|r|/ρ)|r|^-4 sa χ=1 u [0,1/2], χ=0 iznad 1, definiraj stvarnu lokalnu kritičnu pohranu i disipaciju:
    C_{ψ,ρ}=c₃∫ ψ w_ρ e_rel dzdr,
    D_{ψ,ρ}=(c₃/2)∫ ψ w_ρ |δ∇u|² dzdr, c₃=1/π².
Točno
    C_{ψ,ρ}′+2νD_{ψ,ρ}
      = c₃∫ ψ e_rel δu·∇_r w_ρ
        +c₃∫ w_ρ e_rel(∂_tψ+m·∇_zψ)
        +c₃∫ w_ρ δp δu·∇_zψ
        +ν c₃∫ w_ρ e_rel Δ_zψ.
Radialni rub χ′ je u PRVOM članu, ne preskače se. Sve je konačno na glatkom prefiksu även kraj r=0, jer e_rel i |δ∇u|² su O(|r|²), a r-advektivni rub nestaje. Za ψ≡1 i χ→1 globalni C i M₃ su točno vraćeni, bez dodatne rezerve. Za nenegativnu fiksnu spatial partition unity Σψ_i=1, Σ grad/Δψ_i=0, ΣC_i i ΣD_i daju globalne radialno rezane veličine; tlačni i midpoint tokovi se potpisano poništavaju. Ne knjižiti svaki lokalni tok kao novu energiju. Ne tvrdi se da proizvoljno pomične neovisne kugle održavaju partition unity; to treba dokazati zasebno.

## 2. Materijalno centriranje bez gubitka tlaka

U jednom rekordnom testu fiksiraj L≥ρ, centar y(t) sa y′=a(t)=avg_{B_{4L}(y(t))}u(t), ψ(t,z)=ψ₀((z−y(t))/L). Tada ∂_tψ+m·∇ψ=(m−a)·∇ψ. Nije prebačena stvarna deformacija, samo zajedničko nošenje. Postavi v=u−a na tom presjeku. Neka ζ=1 na B_{3L}(y), support u B_{4L}(y), |∇ζ|≤c/L, i stvarni bliži tlak
    p_near = R_i R_j(ζ² v_i v_j).
Ima točan lokalni izvor jer div div(u⊗u)=div div(v⊗v) za konstantni a. Za derivaciju tlaka, konstantni i linearni (a⊗u,u⊗a) dijelovi pune div-div sile egzaktno nestaju (div u=0). Zato gradient stvarnog p−p_near u B_{2L} je integral derivative Newton pressure kernela nad (1−ζ²) v⊗v, koji je apsolutno konvergentan čak i uz konstantu a u beskonačnosti (derivacija kernela r^-4). Točno ista v geometrija, nema zasebnog pressure izvora:
    |∇(p−p_near)|≤c[U₀/L⁴+|a|²/L]≤c U₀/L⁴,
jer |a|²≤c U₀/L³. Slijedi |δp_far|≤c U₀ |r|/L⁴ za z∈B_L(y), |r|≤ρ≤L. Dakle centriranje ne stvara neplaćeni harmonic cross term. Prethodna daleka pressure flux ograda ostaje valjana za ovaj stvarni centrirani split.

## 3. Bliži tlak i midpoint transport imaju jednu zajedničku lokalnu cijenu

Neka G=∫_{B_{4L}(y)}|∇u|² i w=ζ v. Poincaré i Sobolev na kugli:
    ||v||_{6,B4L}≤c√G, ||v||_{2,B4L}≤c L√G,
    ||w||₆+||∇w||₂≤c√G.
Za globalne translation differences w:
    ||δ_r w||₂≤|r|√G c, ||δ_r w||₆≤c√G,
    ||δ_r w||₃≤c |r|^(1/2)√G.
Leray/Poisson multiplikator tensor→scalar u L² je kontrakcija do fiksne konvencije, komutira s translacijom. Zato
    ||δ_r p_near||₂≤c||δ_r(w⊗w)||₂
       ≤c||w||₆||δ_r w||₃≤c |r|^(1/2) G.
Ovo koristi stvarni Reynoldsov stres v⊗v, ne zasebno namješteni pressure Hessian.
Za z∈B_L, |r|≤ρ≤L, δu segmenti unutar B2L, pa ||δu||_{2,B_L}≤|r|√G, ||δu||_{6,B_L}≤c√G. Zato
    |∫_{B_L} (∇ψ·δu) δp_near dz|≤c L^-1 |r|^(3/2) G^(3/2).
Isti bound za midpoint prostorni transport: ||m−a||_{6,B_L}≤c√G, interpolacijom ||δu||_{12/5}²≤c |r|^(3/2)G; 1/6+2/(12/5)=1. 
Integriraj w_ρ(r)≤|r|^-4 (radial Jacobian r²):
    **|Φ_near|+|Φ_transport,relative|≤c (√ρ/L) G^(3/2).**
Daleki centrirani tlak iz prethodne leme i §2:
    |Φ_far|≤c U₀ ρ L^-7/2√Z.
Visoko lokalno viskozno pomicanje po z u §1:
    |νc₃∫w_ρ e_rel Δψ|≤cν ρ L^-2 G
jer ||δu||₂≤r√G. Ovi su stvarni signed rubni članovi; apsolutna gornja ograda vrijedi za njihov zbroj samo putem navedenih cijena. Nema novog disipacijskog troška.

## 4. Kumulativni gate na stvarnoj običnoj energiji i provjerljivi brzi rep

Ako je za niz lokalnih testova uvjet sup_{t∈I_j} (√ρ_j/L_j)√G_j(t)≤B neovisan o j, onda suma bližeg tlaka i relativnog midpoint transporta kroz disjunktni niz ≤c B∑ E_j<∞, G_j≤Z, E_j=∫_I Z. Za svaki pojedinačni rekord njihova cijena ≤c B E_j→0. Isto s integrabilnim ponderom na stvarnoj gradijentnoj mjeri, ne treba globalnu uniformnost cijelog fluida. Ova podklasa zatvara stvarni spatial rub, ne automatski cijeli radialni kompresivni rad. Za više lokalnih testova odjednom potrebna je ograda njihova overlap-a.

Druga, u određenim brzim rekordnim režimima jača ocjena bez pretpostavke G_j^1.5 integrala: lokalni Hölder `G≤c L ||∇u||₃²≤c L M₃`; također C na kompletnom rekordu ≤2m_j i Z≤√(C M₃). Zato 
    |Φ_near|+|Φ_transport,relative|≤c √(ρ/L) Z √M₃
                              ≤c √(2ρ m_j/L) M₃.
Na rekordu s ρ_j iz LOCAL_TWO_POINT_CRITICAL_CONCENTRATION, ako `ρ_j m_j/ν²→0` na neograničenom podnizu (ekvivalentno U_j E_j m_j^(1/2)/ν⁴→0 do fiksne konstante), možemo odabrati shrinking L_j≥ρ_j koji istodobno plaća far i near spatial rub. Npr. fiksna duljina L_* i
    L_j=L_* max{(ρ_j/L_*)^(1/7), ((ρ_j m_j/ν²)/L_*)^(1/2)}.
Tada ρ_j L_j^-7/2→0, ρ_j/L_j²→0 i ρ_j m_j/(ν² L_j)→0. Daleki tlak i ν spatial flux sumabilni preko disjunktnih prijamnih prozora (∫√Z i ∫Z konačni), a centrirani bliži/transportni rub je **o(ν M₃)** na tim rekordima. To je dopuštena apsorpcija samo jednom u globalnoj C bilanci/kompletnoj lokalnoj particiji kad je opravdan overlap; nije lokalni dokaz da globalno M₃ može biti dodijeljen svakoj kugli. Za pojedini lokalni test je dovoljno usporedbeno mjerilo cijene. Ne potrošiti ¾D₃ i ne zaključiti konačnost ∫M₃.

## 5. Reproducibilni gate

[audit_centered_near_pressure_flux.mjs](audit_centered_near_pressure_flux.mjs) izvršen točnim cjelobrojnim računom: PASS za 4.096 identiteta između starog i novog lokalnog viskoznog zapisa te 4.096 centriranih midpoint transporta. Kontinuirane pressure i prostorne ocjene dokazani su analitički gore; ovo nije 3DNS simulacija.

## 6. Šta time doista dobivamo

Egzaktna lokalna kritična disipacija je gradijentni INKREMENT, pa nema više umjetnog singularnog ν ruba u r integralima. Bliži pressure i midpoint transport imaju jednu stvarnu cijenu iz centrirane lokalne mase gradijenata, uz eksplicitnu kontrolu dalekog pressure dodatka. Na određenim brzim podnizovima spatial rub može se učiniti malim čak bez pretpostavljene omeđenosti lokalne koncentracije. 
OSTAJE: unutarnji radialni kompresivni tok `c₃∫ψ e_rel δu·∇_r w_ρ` naspram STVARNE lokalne D_{ψ,ρ} i kumulativnog kretanja koncentriranih mjesta. U sporijim rekordima uvjet ρ_j m_j→0 nije dokazan. Ni na brzim podnizovima ne izvoditi regularnost samo iz plaćenog rubnog toka: treba zatvoriti unutarnju cijenu ili dokazani lokalni pre-basin uvjet. Ovo nije globalni dokaz niti nova numerička simulacija. **¾D₃ netaknuto.**
