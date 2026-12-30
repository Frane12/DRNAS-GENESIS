# DRNAS — lokalna dvotočkasta C bilanca: koncentracija, tlak i stvarni energetski sat

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja JOINT_HELICAL_HARMONIC_FORCE_COST i MOVING_PEAK_LOCAL_ENERGY_BRIDGE. Ne diferenciramo F. Iz iste pune NS dinamike tražimo prostorno-vremensku cijenu nužnog rasta. R³, ν>0, bez vanjske sile, bez nove rezerve; ¾D₃ netaknuto.

## 1. Egzaktni globalni kritični rad je longitudinalna kubična dvotočkasta kontrakcija

U=||u||²,Z=||∇u||²,C=||Λ^(1/2)u||²,M₃=||Λ^(3/2)u||²; P₁=〈Λu,N〉, C′=2P₁−2νM₃. N=−Π(u·∇u). Leray u sparivanju s Λu uklanja gradijent, ali u lokalnoj dinamici PUNI tlak ostaje. Za r=x−y, δu=u(x)−u(y), c₃=1/π² (standardni (-Δ)^(1/2) kernel u R³):
    〈Λu,f〉=(c₃/2)∫∫ δu·δf / |r|⁴ dxdy.
δ(u·∇u)=(u(x)·∇_x+u(y)·∇_y)δu; iz solenoidalnosti i integracije po dijelovima:
    **P₁=−c₃∫∫ |δu|² (δu·r)/|r|⁶ dxdy.**
Za Schwartz glatka polja rub pri |r|=ε nestaje (δu=O(ε), traženi kubični rub O(ε)), a zatim gustoća na glatkim prefiksima. Potpis je stvarni kompresivni minus longitudinalni rad; pozitivni i negativni doprinosi iz istog presjeka. Zajedničko uniformno nošenje nestaje iz δu, bez aproksimacije. 

## 2. Prostorna udaljenost koja se može platiti običnom energijom

Za |r|≥ρ, koristi ∫|δu|³dx≤8||u||₃³≤8C_S^(3/2)U^(3/4)Z^(3/4). ∫_{|r|≥ρ}|r|^-5dr=2π/ρ². Dakle
    |P_{1,far ρ}|≤A_L ρ^-2 U^(3/4) Z^(3/4),  A_L=16π c₃ C_S^(3/2).
Na stvarnom kompletnom C rekordu I_j=[a_j,b_j], C(a_j)=m_j,C(b_j)=2m_j,C≥m_j, definiraj U_j=U(a_j), E_j=∫_I Z, h_j=|I_j|. C²≤UZ daje h_j≤U_j E_j/m_j². Stoga
    ∫_I |P_far|≤A_L ρ^-2 U_j E_j/√m_j.
Odaberi stvarni fiksni radijus unutar rekorda
    ρ_j²=8 A_L U_j E_j/m_j^(3/2).
Tada 2∫_I |P_far|≤m_j/4. Za hipotetski singularni niz m_j→∞, E_j→0, slijedi ρ_j→0. Daleka prostorna preraspodjela nije dovoljna da sama plati nužnu kritičnu obnovu. Parametri su iz stvarnog završenog rekorda, ne lažna slijepa prognoza.

## 3. Koncentracija mora biti na istom gradijentnom energetskom mjestu i vremenu

Za δ_r u(x)=u(x+r)−u(x), G_r^−(x)=[−δ_r u(x)·r̂]_+, iz fundamentalnog teorema duž segmenta:
    |δ_r u(x)|²≤|r|²∫₀¹|∇u(x+θr)|²dθ.
Niski prostorni dio POTPISANOG P₁ stoga je omeđen odozgo:
    P_{1,near ρ}≤c₃∫ |∇u(z)|² K_ρ(z)dz,
    K_ρ(z)=∫_{0<|r|<ρ} |r|^-3 ∫₀¹ G_r^−(z−θr)dθ dr.
Zadržan je stvarni kompresivni dio; njegov pozitivni bound samo je nužan uvjet, nije zamjena signed C/W bilance. K_ρ je stvarni lokalni, translacijski invariantan potencijal longitudinalnih razlika uz ISTU običnu gradijentnu energetsku mjeru. Kod glatkog u integrali kraj nule fini. Iz §2 za svaki potpuni rekord:
    **2c₃∫_I∫ |∇u|² K_{ρ_j} ≥ 3m_j/4+2ν∫_I M₃.**
Definiraj L_j=m_j/(8 c₃ E_j). Sektor K≤L_j može dati najviše m_j/4. Zato
    **2c₃∫_{I, K_{ρ_j}>L_j}|∇u(z,t)|² K_{ρ_j}(z,t) dzdt
       ≥ m_j/2+2ν∫_I M₃.**
Ovo je egzaktna potrebna PROSTORNO-VREMENSKA koincidencija: na mjerama gdje fluid stvarno gubi običnu energiju, mora nastajati vrlo veliki kompresivni inkrementni potencijal na sve manjim prostornim skalama. Ne bilo koji vrtložni vrh, ne proizvoljan pressure model. E_j je cijela postojeća obična energijska cijena; M₃ se ne proglašava konačnim, ¾D₃ nije korišten.

Ako je za neki fiksni ρ>0 ∫∫|∇u|²K_ρ konačan na kasnom glatkom prefiksu, daleki dio je već integrabilan, pa C bounded⇒regular. Posebno je dovoljna K_ρ bounded samo na stvarnoj gradijentnoj mjeri (ne u cijelom prostoru). Alternativno je dovoljna gornja ograda ovog sektora na neograničenom podnizu rekorda strogo ispod nužne veličine. To su SAFE cijele podklase; ne tvrdi se da su univerzalne.

## 4. Lokalni prostorni smisao K, bez umjetne najniže skale

Još iz fundamentalnog teorema, s a=λ−θ i promjenom y=a r:
    K_ρ(z)≤2∫_{|y|<ρ} [log(ρ/|y|)−1+|y|/ρ] |∇u(z+y)|/|y|² dy.
Točan unutarnji faktor je iz ∫_{|y|/ρ}¹(1−a)da/a. Ovo zadržava lokalnost i stvarnu gradijentnu masu, ne traži globalni L∞ u. Za r_n=2^-n ρ i G_{r_n}(z)=∫_{B_{r_n}(z)} |∇u|², dyadički Cauchy daje
    K_ρ(z)≤c Σ_{n≥0}(n+1)√(G_{r_n}(z)/r_n).
Stoga sufficient je, primjerice, uniformni (na istim energijski aktivnim točkama) G_{r_n}≤A r_n/(n+1)^p za p>4; ili G_{r}≤A r^(1+2α), α>0. To su eksplicitne lokalne SAFE podklase iz stvarne geometrije. Ne pretpostavljamo da je takva koncentracijska ograda automatska iz ∫Z. Ako K_ρ>L, za barem jedan n mora G_{r_n}/r_n≥c L²/(n+1)^6 (inače zbroj s težinama (n+1)^-2 daje K≤L). Zato rast zahtijeva sve veću lokalnu, kritično normaliziranu gradijentnu koncentraciju na nekoj r≤ρ_j; r nije samostalno birana singularna točka.

## 5. Puni lokalni tlak je egzaktni prostorni parni tok

U midpoint koordinatama z_m=(x+y)/2,r=x−y, neka m=(u(x)+u(y))/2, e_rel=|δu|²/2, δp=p(x)−p(y). Iz obje stvarne NS jednadžbe (bez aproksimacije):
    ∂_t e_rel + div_{z_m}(m e_rel+δp δu)+div_r(δu e_rel)
      =ν[(1/2)Δ_{z_m}+2Δ_r]e_rel −ν(|∇u(x)|²+|∇u(y)|²).
Jer div_{z_m}m=div_r δu=div_{z_m}δu=0, δ∇p=∇_{z_m}δp. Ovo je lokalna relativna energetska bilanca; tlak je stvarni MIDPOINT tok, ne neovisan volumenni izvor. U globalnoj z_m integraciji taj tok nestaje, dajući gore longitudinalni kritični rad; lokalno ne smije biti izostavljen. Na fiksnom cutoffu ψ(z_m) i glatkom w(r) podržanom udaljeno od 0, točno ψ-w integral ima pressure flux ∫ w ∇ψ·δpδu i transport/divergenciju po r; ν rubne članove zadržati zajedno s negativnim gradijentima. Ne uzimati singularni w limes pojedinačnih ν članova.

**Daleki tlak u lokalnom testu:** neka ψ podržana u B_L(center), |∇ψ|≤c/L, |r|≤ρ≤L, a p_far dobiven iz stvarnog u⊗u izvan B_{4L}(center) (Newton/Poisson, r^-3 kernel). Na segmentu oko z_m gradijent tog kernela bounded c/L⁴; stoga |δp_far|≤c U₀ |r|/L⁴. Iz ∫_{B_L}|δu| dz_m≤c L^(3/2)|r|√Z:
    |c₃∫_{|r|<ρ} |r|^-4 ∇ψ·δp_far δu dz_m dr|
       ≤c U₀ ρ L^(-7/2) √Z.
Integrabilno i s donjim ε cutoffom uniformno. Na kasnom rekordu s ρ=ρ_j i L_j^loc=L_* (ρ_j/L_*)^γ, 0<γ<2/7, za ρ_j dovoljno mali, ovaj daleki tlak kroz I_j omeđen je c U₀ ρ_j (L_j^loc)^(-7/2)∫_I √Z=o(1), čak zbroj konačan za po jedan takav lokalni test po disjunktnoj etapi; ∫√Z≤√(T*∫Z). Uniformno u centru, ne tvrdi se isti zbroj preko proizvoljno mnogo preklopljenih kugli. Za pomični centar dodatni ∂_tψ ostaje u cijeloj bilanci. Ovdje nije plaćen bliži tlak ili kumulativno kretanje koncentriranih mjesta. 

## 6. Ne odbaciti stvarni odziv pri prethodnoj harmonijskoj C ogradi

Komplementarni točan algebraički oblik iz JOINT_HELICAL_HARMONIC_FORCE_COST: x_s=Λ^(3/2)P_hi u_s,y_s=Λ^-1/2 P_hi N_s, D_lo=M₃−Σ||x_s||², l_s=p−〈x_s,y_s〉. Za stvarne θ_s≥0,Σθ_s=1, 
    C′+νM₃+νD_lo+νΣ||x_s−2θ_s y_s/ν||²
      =4Σθ_s l_s+(4/ν)Σθ_s²||y_s||².
Ako y_s zamijenimo pozitivnom projekcijom y_s^+=(〈x_s,y_s〉)_+ x_s/||x_s||² (0 za x_s=0), dodaj na LHS točno 4Σθ_s(〈x_s,y_s〉)_−. Optimalna harmonijska težina minimizira kvadratni force dio; ne smije se po drugi put oduzeti ista ν cijena. Za θ_s=1/2 stvarni neprojektirani mismatch x_s−y_s/ν=−Λ^-1/2 P_hi u_{s,t}/ν (ne derivacija pomične maske). Na R=0 aligned H točno je (p_+)²/M₃, pa samo preimenovanje nije proboj. Potrebna je nova nezavisna kumulativna ograda iz stvarnog u, poput prostornog napada gore; ne tvrdi se da je mismatch kvadrat već dokazan velikim na svim rekordima.

## 7. Reproducibilni gate

[audit_local_two_point_concentration.mjs](audit_local_two_point_concentration.mjs) izvršen točnim racionalnim/cjelobrojnim računom: PASS za 1.024 midpoint transporta, 1.024 tlačne razlike, 2.048 exact mismatch kvadrata s punom i pozitivnom projekcijom, te 1.024 rekordna praga. Kontinuirana integralna ocjena i tlak dokazani su gore, a ove provjere nisu DNS niti univerzalni dokaz.

## 8. Status

DOKAZANO: točni potpis C na parovima, daleki prostorni rad plativ iz E_j, nužna lokalna koincidencija kompresivne inkrementne akcije i obične gradijentne energije na sve manjim skalama, izričita tlačna midpoint bilanca i ocjena udaljenog tlaka za navedene lokalne testove. OPEN: iz pune dinamike zatvoriti potrebnu koncentracijsku cijenu §3 ili potpisani harmonijski mismatch §6 kroz neograničen podniz rekorda. Bliski tlak i lokalni tokovi moraju ostati povezani. Sama ∫Z ne daje uniformnu malenkost G_r/r. Nema novog DNS runa ni vanjskog neovisnog audita. ¾D₃ netaknuto.
