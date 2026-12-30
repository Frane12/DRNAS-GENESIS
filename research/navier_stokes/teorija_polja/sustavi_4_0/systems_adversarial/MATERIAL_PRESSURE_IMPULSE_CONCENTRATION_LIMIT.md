# DRNAS — tlačni impuls na materijalnim izuzecima i točna granica male mjere

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja MATERIAL_COMPRESSION_RECURRENCE_COST i STRICT_PROOF_DEPENDENCY_CUT. Jedan stvarni puni NS na R³, ν>0. Bez novih funkcionala za dokaz regularnosti; koristimo običnu energiju, puni pressure i postojeći signed P₁. ¾D₃ netaknuto.

## 1. Puni tlak ima običnu integrabilnu cijenu na istim materijalnim labelama

Neka U=||u||²,Z=||∇u||² i stvarni interval I duljine h, E=∫_I Z, U_a=U(a). Iz Sobolev i interpolacije:
    ∫_I∫ |u|^(10/3) ≤ c U_a^(2/3) E.
Puni p odredi u standardnoj pressure gauge (Riesz p=R_iR_j(u_i u_j)). Calderón-Zygmund za 5/3 i 5/4, te ∇(u⊗u) product rule daju
    ∫_I∫|p|^(5/3)≤c U_a^(2/3)E,
    ∫_I∫|∇p|^(5/4)≤c (∫|u|^(10/3))^(3/8) (∫|∇u|²)^(5/8)
                       ≤ c U_a^(1/4) E.
Sve je iz istog u⊗u i ISTE ∫Z obične energije. Nema pretpostavke bounded pressure Hessian-a niti biranja tlaka. Te su ocjene standardne energetske integrabilnosti punog NS (ne tvrdimo njihovu literaturnu novost).

Za stvarni materijalni tok X (Jac=1) i pressure impulse labela
    J_I(a)=∫_I |∇p(t,X(t,a))|dt,
dobivamo
    **∫ J_I(a)^(5/4) da ≤ c h^(1/4) U_a^(1/4) E.**
Za bilo koji fiksni T*<∞ i glatki prefiks prema T*, iz cijele ∫Z konačno slijedi ∫₀^{T*}|∇p(t,X_a)|dt<∞ za gotovo svaki a. Stoga istim fiksnim materijalnim česticama ne može se beskonačno puta dati pressure impuls fiksne apsolutne veličine do konačnog T*. Ovo je uz prethodnu konačnu logaritamsku distorziju gotovo svakog fiksnog para.

Ako na paru uniformni tlak ne djeluje (δ∇p=0) nema pressure doprinosa relativnoj brzini; u općem slučaju relativni pressure impuls ≤J_I(a)+J_I(b). Ne pretpostavljamo da je νδΔu preuzela svu preostalu cijenu: deterministic materijalni `∫|Δu(X_a)|` nije dobiven iz ove energije. U stvarnoj jednadžbi δu′=−δ∇p+νδΔu zadržati OBA.

## 2. Kvantitativna kombinacija kompresivnih i tlačnih događaja

Na I_j stvarnog C rekordnog niza h_j≤U_j E_j/m_j². Neka B_j bude skup prethodno definiranih materijalnih izuzetaka za kontrakciju fiksnog faktora η>1:
    |B_j|≤c h_j E_j/(logη)².
Za pressure impulse većeg od fiksnog q>0,
    B_j^p(q)={a:J_{I_j}(a)≥q},
    |B_j^p(q)|≤c q^-5/4 h_j^1/4 U_j^1/4 E_j
               ≤c q^-5/4 U_j^1/2 E_j^5/4 / m_j^1/2.
Zbroj preko disjunktnih geometrijski rastućih m_j konačan. Za svaki q>0, gotovo svaka ista materijalna labela ima tek konačno mnogo takvih događaja; uz countable q→0, sve kasne impulse te veličine izbjegava. Za bilo koji par iz pune mjere i fiksni konačni T* ukupna varijacija log udaljenosti i ukupni apsolutni pressure impulse su konačni. To NE znači da su relativne brzine bounded na svakom paru ili da se kritični rad mora sakupljati iz tih makroskopskih događaja. 

Za proizvoljan materijalni skup B početnih labela konačne mjere, njegov stvarni transport A(t)=X(t,B) ima |A(t)|=|B|. Hölder preko prostora i vremena daje dva izričita obična bulk bounda:
    ∫_I∫_{A(t)}|∇p|
      ≤c (h|B|)^(1/5)(U_a^(1/4)E)^(4/5),
    ∫_I∫_{A(t)}|p u|
      ≤c (h|B|)^(1/10)(U_a^(2/3) E)^(9/10).
Drugi koristi 1/(5/3)+1/(10/3)+1/10=1. Za B=B_j, |B_j|≤c h_j E_j/(logη)², obje obične pressure cijene opadaju preko velikih rekorda. To je stvarna absolute continuity pune tlak sile na sve manjem materijalnom skupu. Ali pu je VOLUMENSKI bulk; za lokalni boundary flux treba stvarni ∇ψ, koji može rasti (ne preskači ga). Još više, kritična C bilanca nosi parovni singularni ponder |r|^-4. Ne koristiti male obične pressure integrale kao već dokazanu malu kritičnu akciju.

## 3. Egzaktni protivnik pogrešnoj uniformnoj integrabilnosti iz same male mjere

Zašto se ne smije automatski zaključiti da shrinking materijalni skup ne može nositi značajni kritični rad? Uzmimo jedan stvarni smooth NS početak s compact-curl afinom jezgrom u=Ax, A=diag(−2,1,1)a, a>0, iz NEAR_CRITICAL_AFFINE_BETCHOV_CORE. Odaberi dvije male početne kugle A₀,B₀ unutar jezgre, međusobno pozitivno razmaknute pretežno duž kompresivne prve osi. Na takvim parovima u t=0 longitudinalni potpis −δu·r>0, relativna brzina nenulta, udaljenost nenulta. Kontinuitet stvarnog punog NS i njegovog materijalnog toka na dovoljno kratkom fiksnom prefiksu [0,τ] čuva strogi znak na kompaktnom dijelu parova. Zato njihov stvarni signed P₁ doprinos
    J =−c₃∫₀^τ∫_{A₀×B₀}|δu(t)|² δu(t)·r(t)/|r(t)|⁶ da db dt>0.
Tlak i viskoznost su iz stvarne putanje, ne afina jednadžba poslije t=0.

Za bilo koji λ>0, točno NS skaliranje u_λ(t,x)=λu(λ²t,λx), p_λ=λ²p(λ²t,λx), X_λ(t,a)=λ^-1X(λ²t,λa). Na [0,τ/λ²], skalirane početne kugle λ^-1 A₀,λ^-1 B₀ imaju mjeru λ^-3. Njihov STVARNI kritični signed J ostaje identičan: integrand skala λ⁸, mjera dvaju labela λ^-6, vrijeme λ^-2. Za iste prostore obična ∫Z se skalira λ^-1; obični pressure impulse integriran nad labelama skalira se λ^-2. Svi ti bulk brojevi idu na 0, ali J>0 ostaje. Ako treba near cutoff, skaliraj istu stvarnu ρ u ρ/λ. 
Dakle ne postoji univerzalni argument da mala mjera (ili mali obični bulk/pressure rad) sama prisiljava malu kritičnu parovnu akciju na svim legalnim smooth NS prefiksima. Ovdje se mijenjaju početna polja i skale; NE isključujemo podatkovno ovisnu uniformnu integrabilnost za jednu fiksnu u₀, NE tvrdimo da postoji singularnost. Točno opisuje gdje treba novi neovisan PDE argument, a ne jednostavna procjena mjere.

## 4. Presudna meta ostaje jedan signed integral, bez novog funkcionala

Zaključeno: gotovo svi fiksni materijalni labeli imaju konačnu logaritamsku distorziju i konačni pressure impulse, a skupovi koji mogu podržavati velike takve pojedinačne događaje na kasnim pravim C rekordima imaju opadajuću mjeru i malu običnu pressure bulk cijenu. 
**OTVORENO**: poveži to s kritičnom težinom |δu|²|r|^-4 na istom stvarnom u, bez pretpostavke uniformne integrabilnosti. Treba zatvoriti originalni
    2∫_{I_j}P_{1,near ρ_j}−2ν∫_{I_j}M₃ <3m_j/4
na neograničenom podnizu, uz stvarnu pressure/diffusion reakciju unutar ever smaller materijalnih setova. Ne ponavljati dokaz pada obične mjere kao da se time kritični integral zatvorio. Ne uzimamo novi derivat niti trošimo ¾D₃. Globalna regularnost OTVORENA.
