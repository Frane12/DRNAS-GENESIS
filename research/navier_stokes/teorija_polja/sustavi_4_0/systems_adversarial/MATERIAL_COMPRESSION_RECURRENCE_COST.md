# DRNAS — materijalno ponavljanje stvarne kompresije i njezina obična energetska cijena

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja STRICT_PROOF_DEPENDENCY_CUT, LOCAL_TWO_POINT_CRITICAL_CONCENTRATION i CENTERED_NEAR_PRESSURE_LOCAL_CRITICAL_FLUX. Jedna stvarna putanja od t=0. Bez novog funkcionala za dokaz regularnosti, koristimo samo postojeći dvotočkasti C, obični ∫Z i stvarno materijalno nošenje. ¾D₃ netaknuto. Ovdje ograničavamo regeneraciju SAME materijalne kompresije, ne cijeli kritični P₁.

## 1. Cijeli P₁ na stvarnim materijalnim parovima

Neka X(t,a) bude stvarni Lagrangeov tok X_t=u(t,X), X(0,a)=a na svakom kompaktnom glatkom prefiksu. Div u=0 ⇒ Jac_a X=1. Za dva fiksna početna labela a,b neka r(t)=X(t,a)−X(t,b), δu=u(t,X_a)−u(t,X_b). Tada
    r′=δu,   (log |r|)′=δu·r/|r|²,
    δu′=−δ∇p+νδΔu.
Druga jednadžba u zadnjem redu je puna materijalna ubrzanja, uključuje stvarni tlak iz cijelog fluida, nije nezavisna pogodna sila.

Prethodni egzaktni signed rad u materijalnim koordinatama (Jac oba toka =1):
    C=(c₃/2)∫∫ |δu|² |r|^-4 da db,
    P₁=(c₃/4)∫∫ |δu|² d_t(|r|^-4) da db,
    C′=2P₁−2νM₃.
Cijeli weighted kernel je stvarni odnos dviju materijalnih čestica. Ako se geometrija r ne komprimira, ona ne daje pozitivan trenutni P₁; ali relativna brzina može se obnavljati kroz stvarni δ∇p i νδΔu. Ne tvrdi se da su isti geometrijski parovi cijelim tokom jedini aktivni ili da je C samo funkcija udaljenosti.

## 2. Stvarni materijalni deformacijski exposure iz postojeće energije

Koristi standardnu pointwise Sobolev/Poincaré nejednakost za glatki u:
    |u(x)−u(y)|≤c |x−y| [M(|∇u|)(x)+M(|∇u|)(y)],
gdje je M Hardy-Littlewoodov centrirani maksimalni operator prosjeka po kuglama. Kratki dokaz: za R=|x−y| dyadički telescoping prosjeka B(x,2^-jR) i L¹ Poincaré daje |u(x)−u_{B(x,R)}|≤cR M(|∇u|)(x); isto kod y. Razliku dvaju prosjeka kontroliraj prosjekom veće zajedničke kugle radijusa cR i Poincaréom. Ovo vrijedi pointwise za glatko polje; M je standardno strong L² omeđen. 
Stoga na stvarnom paru
    |d_t log |r|| ≤ c [M(|∇u|)(X_a)+M(|∇u|)(X_b)].
Za bilo koji stvarni interval I_j duljine h_j, E_j=∫_{I_j}Z, uvedi samo mjeru stvarnog exposure-a (ne novu energiju):
    D_j(a)=∫_{I_j} M(|∇u|)(X(t,a))dt.
Cauchy po vremenu i volume-preserving promjena varijable daju
    **∫_{R³} D_j(a)² da ≤ c h_j E_j.**
Nema ∫M₃ ni nove rezerve; samo postojeća obična energija ∫Z≤U₀/(2ν). 

## 3. Ponavljanje fiksne relativne kompresije iscrpljuje materijalne labele

Fiksiraj kontrakcijski faktor η>1 (npr. η=2). Ako isti par a,b na bilo kojem podintervalu I_j smanji udaljenost za faktor η, onda
    log η≤c(D_j(a)+D_j(b)).
Dakle barem jedan njegov kraj leži u stvarnom skupu
    B_j={a: D_j(a)≥ logη/(2c)}.
Chebyshev:
    **|B_j|≤c h_j E_j/(logη)².**
Na potpunom C-rekordu m_j→2m_j imamo C²≤UZ ⇒ h_j≤U_j E_j/m_j², pa za potencijalni neograničen niz
    |B_j|≤c U₀ E_j²/(m_j²(logη)²).
To je mjera POČETNIH labela, ne prostora odabranog naknadno na slici. Σ |B_j|<∞ na disjunktnim rekordima prema konačnom T*; Borel-Cantelli daje gotovo svako a izvan B_j za sve dovoljno kasne j. Štoviše za gotovo svako a, ∫₀^{T*} M(|∇u|)(X_a)²dt<∞ iz volume-preserving promjene varijable i ∫Z; stoga ∫₀^{T*} M(|∇u|)(X_a)dt<∞. 
Za svaki par iz tog istog skupa pune mjere različitih labela, ukupna varijacija log |r| na [0,T*) je konačna. Dakle taj fiksni par ne može:
- kolabirati udaljenost na nulu do konačnog T*;
- beskonačno puta ponovno proći kontrakciju fiksnog faktora η, čak s proizvoljnim vraćanjem udaljenosti između kontrakcija.
Dodatno `∫|u(t,X_a)|²dt<∞` za gotovo svako a iz globalnog ∫U≤T*U₀, pa se te putanje mogu produžiti kontinuirano kao pojedinačne pozicije do T*. Ne tvrdimo uniformnu glatkoću X na svim labelama niti regularnost u. 

Na toj istoj energetski aktivnoj grupi, stvarni obični kinetički sadržaj izuzetaka ima još jednu cijenu. Po volume preservation |X(t,B_j)|=|B_j|, i Sobolev/Hölder:
    ∫_{I_j}∫_{X(t,B_j)} |u|² dxdt
       ≤ c |B_j|^(2/3)∫_{I_j}Z
       ≤ c (h_j E_j)^(2/3) E_j/(logη)^(4/3).
Na hipotetskim rekordima to ide u nulu. Ovo je stvarno prostor-vremensko suženje materijalnog nositelja regeneracije; ne računati kao dodatnu disipaciju.

## 4. Zašto ovo još ne zatvara preostali P₁ i što točno napasti

**ZATVORENO:** neograničeno ponavljanje kontrakcije fiksnog relativnog faktora na istom materijalnom paru iz pune mjere. Ne postoji potreba za stvaranjem nove rezerve da se to dokaže; obična energija kontrolira ukupno materijalno deformacijsko izlaganje gotovo svake čestice. Ako neki cijeli class regularnosti može egzaktno pokazati da bi singularnost morala koristiti isti takav neizuzetan materijalni par, taj class isključen je ovom lemom.

**PRESUDNA GRANICA:** stvarni C rekord sam po sebi NE garantira postojanje fiksnog para koji kontrahira faktor 2. Može skupiti rad preko mnoštva malih kompresija, novih parova i sve manjih materijalnih skupova, uz stvarni δ∇p i νδΔu koji obnavljaju relativnu brzinu. Čak i kada geometrijski exposure po labelu konačan gotovo svuda, ne smije se zamijeniti uvjetom uniformne boundednosti težinskog |δu|²|r|^-4 integrala. Na izuzetnim skupovima vrlo mala obična kinetička mjera može biti uparena s ogromnim kritičnim ponderom. Nema dokaza uniformne integrabilnosti pod C težinom. 
Zato isti preostali potpisani cilj iz STRICT_PROOF_DEPENDENCY_CUT ostaje:
    2∫_{I_j}P_{1,near ρ_j}−2ν∫_{I_j}M₃ <3m_j/4
na dovoljno velikim rekordima. Novi nezavisni podatak za njegovo zatvaranje je upravo |B_j|→0 uz stvarnu materijalnu putanju. Sljedeća meta: iz stvarnoga δ∇p, νδΔu i lokalne kritične težine dokazati da se kritična obnova NE može održati seljenjem na sve manji materijalni skup ili koncentriranjem na nul-skupu. Ne pretpostaviti tu tvrdnju. Bez novih funkcionala i bez trošenja ¾D₃. Globalna regularnost OTVORENA.
