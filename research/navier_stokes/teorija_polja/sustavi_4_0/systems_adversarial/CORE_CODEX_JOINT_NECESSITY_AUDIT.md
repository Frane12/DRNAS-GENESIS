# DRNAS CORE — neovisna provjera ključnih Codexovih zajedničkih nužnosti

30.12.2026. **GLOBAL REGULARITY — OPEN**, ¾D₃ netaknuto. Polazište: Codexov završni izvještaj lokalnog commita a75c8483 (nije prenesen na udaljeni main) i eksplicitni korisnikov zadatak FINAL JOINT SPACE–TIME REGENERATION. Ovdje neovisno ponovno izvodimo ključne konstante iz već javljenih DRNAS identiteta. Nemamo čitav Codexov lokalni ZIP u ovom radnom okruženju; druge tvrdnje ne označavamo PASS bez čitanja punog izvoda. Neforsirani puni NS R³.

## 1. Jača zajednička nužnost iz stvarne podjele force troška

Isti I_j,m=m_j,E=∫_I Z,B=∫_I ||Λ^-3/2 N||², R=[m/(8√(EB))]^(2/3), L_eff²=νm/(16B), T_j iz JOINT_HELICAL_HARMONIC_FORCE_COST. Na I\T_j izaberi mjerljivo s(t) jedan znak s k_eff,s²≤L_eff² (ako oba, biraj deterministički). Niski i visoki force troškovi TOG istog izabranog znaka:
    b_lo(t)=||Λ^-3/2 P_{≤R}N_s||²,
    b_hi(t)=||Λ^-3/2 P_{>R}N_s||²;
    B_lo+ B_hi≤B,   B_lo=∫_{I\T}b_lo, B_hi=∫_{I\T}b_hi.
Jedan odabrani znak po vremenu, ne dva nezavisna maksimuma. Iz helicalne neutralnosti p jednako na oba znaka, C′=4p−2νM₃. Za odabrani znak:
    p≤ |p_s^lo|+(p_s^hi)_+,
    |p_s^lo|≤R^(3/2)√Z √b_lo,
    (p_s^hi)_+≤√(D_s A_s),  A_s≤ L_eff² b_hi.
Young sa stvarnim M₃≥D_s daje
    C′+νM₃≤4R^(3/2)√Z√b_lo+ (4/ν)L_eff² b_hi.
Integracijom, x=B_lo/B∈[0,1]:
    ∫_{I\T}(C′+νM₃)
      ≤ (m/2)√x + (m/4)(1−x) ≤ m/2,
jer 2√x≤1+x. **PASS** za Codexovu jaču konstantu m/2, bez novih pretpostavki. Stara m*3/4 nije bila optimalna jer je u odvojenim gornjim procjenama koristila cijeli B i za niski i za visoki trošak. Ovdje se B dijeli TOČNO jednom.
Neka J_j=m/2−∫_{I\T}(C′+νM₃)≥0. Tada
    2∫_T P₁ = m/2+J_j+ν∫_I M₃+ν∫_T M₃.
Ovo je egzaktno s pravim J_j, ne premještanje izgubljenog negativnog rada. Ne diferencirati indikator T_j.

## 2. Potpisani lokalni potencijal: η i egzaktni joint prag

δ=δ_r u(x)=u(x+r)−u(x), D=∫₀¹|∇u(x+θr)|²dθ. Iz segment Cauchy |δ|²≤|r|² D. Za D>0 η=|δ|²/(|r|²D), za D=0 η=0 (tada δ=0), pa 0≤η≤1. Iz globalnog signed P₁ identity:
    P_near,ρ=−c₃∫_{|r|<ρ}∫ |δ|² δ·r̂ /|r|⁵ dxdr
            =c₃∫|∇u(z)|² K̃_ρ(z)dz,
    K̃_ρ(z)=−∫_{|r|<ρ}|r|^-3∫₀¹η(z−θr,r) δ_r u(z−θr)·r̂ dθdr.
To je EXACT, zadržava ekspanziju i koherenciju, ne pozitivni bound prethodne lokalne leme. Nije nova energija; isti P_near. 
S ρ̂=2ρ_j, L̂=L_j/4 (L_j=m/(8c₃E)), prethodni daleki bound daje 2∫_T |P_far|≤m/16. Na K̃≤L̂, potpisani dio (2c₃∫_T |∇u|²K̃≤2c₃L̂ E=m/16) čak uključuje negativne vrijednosti. Dakle kombinacijom §1:
    **2c₃∫_T∫_{K̃_ρ̂>L̂}|∇u|² K̃_ρ̂ ≥ 3m/8+J_j+ν∫_I M₃+ν∫_T M₃.**
PASS za jači zajednički Codexov prag. Prostorna kompresija mora raditi tijekom ISTIH vremena visoke poravnanosti obje helicalne sile. Ovo NE lokalizira Fourierove helicalne projekcije automatski u iste prostorne kugle i ne daje gornju ogradu.

## 3. Puni pressure i midpoint tok bez rezanja tlaka

Za puni p=R_iR_j(u_i u_j), operator je L^(3/2) omeđen i komutira s translacijom. δ_r(u⊗u)=(τ_r u)⊗δu+δu⊗u, pa 
    ||δ_r p||_(3/2)≤c ||u||₃ ||δ_r u||₃.
Sobolev na svakom δ_r u: ||δ_r u||₃²≤c_*² ||Λ^(1/2)δ_ru||². Integracija r^-4 dr i fractional difference identity za Λ^(1/2)u daju
    ∫_{R³}|r|^-4 ||δ_r u||₃²dr ≤ c Z.
Točno isti Z (ne M₃), bez divergencije kraj r=0 na glatkom prefiksu. Za ψ s ||∇ψ||∞≤c/ℓ u prethodnoj midpoint pair-energy bilanci:
    |Φ_p|+|Φ_transport|≤c ℓ^-1 ||u||₃ Z≤c ℓ^-1 √C Z.
Transport koristi ||m||₃≤||u||₃ i e_rel=δu²/2. Oba pressure i transport su PUNI. PASS, jača gornja cijena od ranije uvjetne near/far ocjene ako se želi globalno normalizirati, ne nova disipacija. Ako se uzima prostorna familija maski s bounded overlap, zbroj apsolutnih fluxova ima istu ogradu do konstante overlap-a, jer ∑|∇ψ_i|≤c/ℓ. Za fiksnu partition unity signed prostorni fluxovi zapravo se poništavaju. 

Za materijalno centriranu masku koja se pomiče s a_i=avg_{B_{4ℓ}}u, ∂tψ_i+m·∇ψ_i=(m−a_i)·∇ψ_i. Dodatno ∥a_i 1_{B_ℓ}∥₃≤c ∥u∥_{3,B_{4ℓ}}, pa bounded overlap i averaging kugli daje istu zajedničku transportnu ocjenu (ne automatski za proizvoljne centre ili neograničen overlap). Na fiksnom ℓ_j=ℓ_*ν/√m_j, C≤2m_j daje
    Σ (1/m_j)∫(|Φ_p|+|Φ_transport|) ≤ c/(νℓ_*) ΣE_j <∞.
ρ̂_j/ℓ_j→0 (jer ρ_j²∝U_j E_j/m_j^(3/2)). U z-only viskoznom fluxu iz CENTERED_NEAR_PRESSURE_LOCAL_CRITICAL_FLUX vrijedi |Φ_ν|≤cν ρ̂_j ℓ_j^-2 Z; nakon /m_j daje c ρ̂_j/(νℓ_*²) Z, također sumabilno. Oštri temporalni rubovi T_j ne smiju se diferencirati; integralne procjene su direktne.

Zaključak: **glavni normalizirani prostorni rub sada je stvarno plaćen u navedenim testovima**, ne samo conditional brzom režimu. Ovo ne plaća unutarnji potpis K̃ na T_j ili poništavanje lokalnih rekoncentracija. Za moving family treba dokazati bounded overlap kroz cijeli interval; ne pretpostaviti coverage bez toga.

## 4. Reproducibilni gate

[audit_codex_joint_budget_split.mjs](audit_codex_joint_budget_split.mjs) izvršen točnim cjelobrojnim računom: PASS za 33.152 raspodjele x=(p/q)², y=1−x te egzaktni faktor 3/8. Analitički dokaz vrijedi za svaki realni x∈[0,1], ne samo ove uzorke.

## 5. Šta čekamo iz Codexova paketa i kako dalje

Prijavljena konstrukcija proizvoljno mnogo konačnih stvarnih C-udvostručenja na R³ uz fiksni U₀,ν i proizvoljno mali ∫Z jača prethodni replicas kontratest. Ona koristi periodičku shearing putanju i R³ lokalizaciju; zadnja je ključna, jer cut/periodic limit mora kontrolirati puni tlak i H^s residual za stvarni glatki prefiks. Ne dodjeljujemo PASS cijelom tom dokazu samo iz Codexove završne poruke. Treba čitati puni LINKANI lokalni ZIP/HTML ili objavljeni commit i provjeriti sve rubove. Isto vrijedi za Codexov novi jači pointwise W prag, razinu 17m/64 na ćelijama i njegovu jednadžbu (13). Nisu odbijeni nego **još nisu neovisno provjereni ovdje**.

NEMESIS je prijavio 173 spremljena presjeka, 41 dodatno mjerenje, periodički C i zasebni Z rekord te 5 sačuvanih FAIL prostornih kontrola; ovo nije novi lokalni run. Konačna suprotna ograda za zajednički signed tok na neograničenom podnizu iste stvarne putanje i dalje OTVORENA. ¾D₃ netaknuto.
