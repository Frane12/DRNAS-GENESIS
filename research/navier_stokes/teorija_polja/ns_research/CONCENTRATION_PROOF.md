# Kritična troosna koncentracija na ℝ³

Izvodi za [CORE 0.45](CONCENTRATION.md) prate oba dostavljena dokumenta. Izvori su pobrojani na kraju. Sve tvrdnje o nastavku pretpostavljaju neforsirani nestlačivi 3DNS na cijelom prostoru, ν > 0, gustoću jedan, solenoidalni glatki početni podatak konačne H¹ norme i maksimalno jako rješenje. Računamo na glatkim prefiksima s dovoljnom integrabilnošću za navedene derivacije i integracije po dijelovima. Prostorni integrali su nenormirani. U nultom rješenju nema potrebnih omjera. Lokalna H¹ teorija, Plancherel, Becknerova oštra Hausdorff–Youngova nejednakost i standardne Soboljevljeve nejednakosti ulaze kao analitičke premise. [Racionalni audit](concentration_certificate.py) provjerava prikazane konstante i polinome. Status globalne regularnosti ostaje **OPEN**. Rezerva ¾D₃ ostaje netaknuta.

## Kritična koncentracija, str. 1–2 · zajednički normalizator

Pišimo J = ∇u, Jᵢⱼ = ∂ⱼuᵢ, S = sym J, Ω = skew J, Hₚ = ∇²p, −Δp = tr J². E = ∫|u|²/2. Po Parsevalu i k·û = 0 vrijedi Z = ∫|ω|²/2 = ∫|S|². Tenzor D = 2νS² daje d = tr D, M = ∫d = 2νZ = −E′. Uz I = ∫|S|³, Tₛ = ∫det S, L = ∫(λ₂⁺)³ imamo

    C = I^(2/3)/Z,   C₂ = L^(2/3)/Z,
    K = ∫ |S| S² / (Z I^(1/3)),   tr K = C,
    Hᵢⱼ = ∫ ∂ᵢS:∂ⱼS,   P = tr H,   χ = 3(det H)^(1/3)/P,
    η = −3√6 Tₛ/I,    F = χ(η₊)².

H je Gramova matrica prostornih derivacija. Razlikuje se od Hₚ. Po AM–GM vrijedi 0 ≤ χ ≤ 1. Za svojstvene vrijednosti a,b,−a−b razlika |S|⁶−54(det S)² jednaka je 2(a−b)²(2a+b)²(a+2b)², pa je |η| ≤ 1 nakon potpisanog integrala. Ako je λ₂ ≤ 0, tada je −det S ≤ 0. Ako je λ₂ > 0, vrijedi 2λ₂ |S|² + 4det S = 4λ₂³. Zato je −4Tₛ ≤ 2L^(1/3) I^(2/3). Tek kad je −Tₛ > 0 smije se kvadrirati ta gornja ograda. Slijedi

    FC ≤ χ min(C, 27 C₂/2).

Za najbolji skalarni omjer K* u ‖f‖₃ ≤ K* ‖f‖₂^(1/2) ‖∇f‖₂^(1/2) primijenimo nejednakost na |S(Lx)| s det L = 1. Slaba lančana derivacija daje ‖∇|S(L·)|‖₂² ≤ tr(LᵀHL). Četvrta potencija i dijeljenje sa Z daju C²Z ≤ K*⁴ tr(LᵀHL). Minimum je 3(det H)^(1/3) za L = (det H)^(1/6) H^(−1/2). Ako je H singularan, infimum je nula usporedbom s H+εId. Nenulta L² funkcija na ℝ³ ne može biti konstantna duž cijelog pravca, što se vidi i iz nosača Fourierove transformacije. Za netrivijalno polje H > 0. Ovo afino preslikavanje služi skalarnoj procjeni integrala na ℝ³. Na fiksnom torusu općenito mijenja periodičnost.

Integriranjem nul-lagranžijana det ∇u dobivamo nulu po Piolinom identitetu, po potrebi gustoćom glatkih kompaktnih funkcija. Egzaktno det J = det S + ωᵀSω/4. Vrtložna jednadžba zato daje Betchovljev saldo

    Z′ = −4Tₛ − 2νP = 4η(CZ)^(3/2)/(3√6) − 2νP.

Globalno ∫ S:Hₚ = 0 integracijom po dijelovima. To ne vrijedi općenito s lokalnim težinama. Uz B* = K*^(−4), z = ν√(C/Z) i b = P/(C²Z) ≥ B*/χ imamo

    (log Z)′ = (CM/ν²) [2ηz/(3√6) − bz²] ≤ (CM/ν²) F/(54B*).

Za η ≤ 0 maksimum je na z = 0. Inače dovršetak kvadrata daje η²/(54b) − b(z−η/(3√6 b))². Time smo cijelu cijenu viskoznosti upotrijebili jednom.

## Str. 4 · kvantitativni razmak bez pretpostavke postojanja optimizatora

**Dobivena je eksplicitna donja granica Γ* ≥ Γ₁ = Γ₀ (10000/9831)^(2/3) > 524,82278113.** Ovdje Γ* = 54 B*, Γ₀ = 6·2^(16/3) π^(2/3). To je dovoljna ograda, optimalnost Γ₁ nije utvrđena.

Uz unitarnu Fourierovu normalizaciju, inverzni Hausdorff–Young daje faktor √3/(2√(2π)) za prijelaz 3/2 → 3. Težinski Hölder s a²+|ξ|² daje dodatni faktor (π²/(4a³))^(1/6) puta (a²‖f‖₂²+‖∇f‖₂²)^(1/2). Radijalni integral dobije se zamjenom r = a tan θ. Odabirom a = ‖∇f‖₂/‖f‖₂ slijedi K₀ = √3/(2^(4/3) π^(1/6)). Dokaz iz PDF-a također daje strogu nejednakost. Radijalno padajući maksimizirajući niz s obje norme jedan ima uniformni rep ∫_{|x|>R}|f|³ ≤ √(3/(4π)) R^(−3/2). Rellich i slaba poluneprekidnost daju optimizator. Gaussova jednakost u Hausdorff–Youngovoj nejednakosti nije spojiva s modulom proporcionalnim (a²+|ξ|²)^(−2).

### Prvi dio nove procjene

Zamijenimo f njegovim modulom pa amplitudom i skalom postavimo ‖f‖₂ = ‖∇f‖₂ = 1. Neka je g inverzna Fourierova transformacija G = |f̂|. Tada je g realan i iste dvije norme imaju vrijednost jedan. Vrijedi

    ‖f‖₃³ = ∫ f³ ≤ ∫ g³ ≤ ‖g‖₃³.

Za prvu nejednakost u trostrukom Fourierovu produktu uzmemo apsolutne vrijednosti. Opravdanje prolaza granicom daju G ∈ L^(3/2), Youngova nejednakost za konvoluciju i aproksimacija, ili H¹ konvergencija simetričnih frekvencijskih rezova.

Uvedimo skalarni produkt (g,h)ₕ = ∫(gh + ∇g·∇h)/2 i W = (1+|ξ|²)/2. Za φ = exp(−|x|)/√π obje su norme jedan, φ̂ = W^(−2)/√J₀, J₀ = ∫ W^(−3) = 2π². Sada je t = (g,φ)ₕ = ∫ G/W / √J₀ u [0,1]. Cauchy daje

    (∫ G^(3/2))² ≤ ∫ WG² ∫ G/W = t√J₀,
    ‖g‖₃³ ≤ K₀³ t.

Zadnji korak je ista oštra Hausdorff–Youngova nejednakost. Stoga za u = √(1−t²) ≥ 13/100 imamo ‖f‖₃³/K₀³ ≤ √(9831/10000).

### Drugi dio nove procjene

Pišimo g = tφ + h, (h,φ)ₕ = 0, ‖h‖ₕ = u. Po AM–GM i već dokazanoj ogradi ‖h‖₃ ≤ K₀u. Za linearni član u kubu koristimo Rieszov reprezentant v od h ↦ ∫φ²h u ovom Hilbertovu prostoru. Izravno, za r = |x|,

    v = 8(e^(−r)−e^(−2r))/(9πr) − 2 e^(−2r)/(3π),
    (1−Δ)v = 2φ²,   ‖v‖ₕ² = ∫φ²v = 29/(324π),
    (v,φ)ₕ = ∫φ³ = 8/(27√π).

Singularni dijelovi dvaju Yukawinih kernela u razlici se poništavaju. Preostali radijalni integrali koriste ∫rⁿ exp(−ar) dr = n!/a^(n+1) na pozitivnoj poluosi. Po ortogonalnosti, |∫φ²h| ≤ u√(‖v‖ₕ²−(v,φ)ₕ²). Uz K₀⁶ = 27/(256π), Hölder za ∫φh² te razvoj ∫g³ slijedi

    ‖f‖₃³/K₀³ ≤ ρ t³ + 3δ t²u + 3tu² + u³,
    ρ = 128/(81√3) < 0.91236,    δ = √(320/19683) < 0.12751.

Za 0 ≤ u ≤ .13 konveksnost funkcije (1−x)^(3/2) i sekanta na [0,.13²] daju t³ ≤ 1−1.49u². Zamijenimo t² s 1−u² i t u trećem članu s 1. Dobiveni polinom s gornjim racionalnim koeficijentima ima nenegativne koeficijente nakon grupiranja. Vrijednost na .13 iznosi .99117134443 < √.9831. To zatvara i drugi slučaj. Zaključno K*³ ≤ K₀³√.9831. Obje su procjene homogeno valjane za sve f ∈ H¹. Nije potrebna pretpostavka o obliku ekstremala.

## Str. 3 i 1 · cijena vremena, udvostručenja i podniza

Integracija potpisane nejednakosti za log Z od Z do 2Z, uključujući sve padove, daje ∫FC(−dE) ≥ Γ*ν² log 2 > 363,77ν². Za isti interval to je jedna cijena. Za odvojenu procjenu recipročnog repa stavimo η ≤ 1 i P ≥ B*C²Z u Z′. Maksimum kvartika u √C je na C = Z/(24 B*²ν²). Slijedi

    Z′ ≤ Z³/(864 B*³ν³),     (1/Z)′ ≥ −Z/(864 B*³ν³).

Pri hipotetskom prvom slomu postoji niz s Z → ∞ po lokalnoj H¹ teoriji. Integracijom do tog niza dobivamo x = rZ/ν⁴ ≥ L* = 1728 B*³ > 1586355 uz r = E−E*. Pišimo s = log(r₀/r), y = rC/ν². Budući da je ds = Mdt/r i log Z = s + log x + konstanta,

    ∫₀ˢ Fy dσ ≥ Γ* [s + log(x(s)/x(0))] ≥ Γ* [s + log(L*/x(0))].

Dakle liminf prosjeka mora biti barem Γ*. Podniz s limesom do Γ₀ ili bilo kojeg broja strogo manjeg od Γ₁ isključuje slom. Dovoljno je i limsup y ≤ Γ₀, posebno za proizvoljan logaritamski popravak s pozitivnim eksponentom iz PDF-a. Jednako vrijedi za uvjet limsup(∫ Vdt − s) ≤ log(Γ₀/y(0)), V = (log C)′. Ne tvrdimo da je broj dobiven zaokruživanjem sigurna granica pri jednakosti s Γ*.

Ako y ≤ A na repu, iz točne jednadžbe za Z′ izostavljanjem negativnog člana slijedi 2(√x)ₛ + √x ≤ 2A^(3/2)/(3√6), dakle x ≤ U = max(x(0),2A³/27). Integriranjem na svakom bloku duljine l prosjek je barem Γ* [1−log(U/L*)/l]. Za A > Γ₀, 0 ≤ q < Γ₀, asimptotski donji udio vremena s u kojemu je Fy > q iznosi barem (Γ₀−q)/(A−q). To slijedi usporedbom s q+(A−q)·udio. Pretpostavka o A je bitna.

## GENESIS · egzaktni izvori, trzaj i kontinuirani povrat

Neka je 𝒟 = ∂ₜ+u·∇. Iz gradijenta jednadžbe slijedi

    𝒟J = −J²−Hₚ+νΔJ,     U = 𝒟S = −S²−Ω²−Hₚ+νΔS,
    𝒟∂ᵢS = ∂ᵢU − Jₖᵢ ∂ₖS,
    H′ᵢⱼ = ∫ [(∂ᵢU − Jₖᵢ ∂ₖS):∂ⱼS + ∂ᵢS:(∂ⱼU − Jₖⱼ ∂ₖS)].

Ekvivalentno H′ᵢⱼ = −2∫ ∂ᵢⱼS:(U−u·∇S). Drugi zapis koristi kod. Prvi pokazuje miješani transportni član koji bi nestao pri zamjeni 𝒟∇ s ∇𝒟. Viskozni dio je −2ν∫ ∇∂ᵢS:∇∂ⱼS. U zapisu preko vrtložnosti transport gradijenata zadržava +2ν∫Σ Sᵢⱼ(∂ᵢω·∂ⱼω) u Z″. Ne treba mu pribrajati još jednu cijenu ako je već sadržan u diferenciranom RHS-u.

Za materijalnu akceleraciju a = −∇p+νΔu trzaj je

    j = 𝒟a = −∇𝒟p + Jᵀ∇p + ν[Δa − (Δuₖ)∂ₖu − 2∂ᵢuₖ∂ᵢₖu].
    −Δpₜ = 2 tr(J∇uₜ),    𝒟²S = sym[∇j − (∇a)J − (𝒟J)J − J(𝒟J)].

To slijedi iz 𝒟J = ∇a − J². Trzaj pripada drugom izvodu deformacije. U prvom izvodu H pojavljuju se gradijenti akceleracije i njihovi prostorni izvodi. Za zadržane modove koristimo R = Π(u×ω)+νΔu, Rₜ = Π(R×ω+u×curl R)+νΔR, a = R + Ju i j = Rₜ + 2(∇R)u + Ja + uᵢuⱼ ∂ᵢⱼu. Π je zajednička Lerayeva i Galerkinova projekcija. Iz istog Rₜ dobivamo Sₜₜ za C″. Oba člana križnog produkta potrebna su i pri nultom tragu tlaka.

Za svaki potpisani prirast V u S upotrijebimo linearnost. Za globalne integrale bez prostornih derivacija smije se upotrijebiti U ili Sₜ nakon zbrajanja. Rezultati se razilaze za lokalne komponente bez odgovarajućeg toka.

    δZ = 2∫S:V,    δI = 3∫|S| S:V,    δTₛ = ∫cof S:V,
    δ log C = 2δI/(3I) − δZ/Z,
    δK = ∫[(S:V)S²/|S| + |S|(SV+VS)]/(Z I^(1/3)) − K(δZ/Z + δI/(3I)),
    δη = −3√6 δTₛ/I − η δI/I,
    δχ = χ[(cof H:δH)/(3 det H) − tr δH/P],
    δF = (η₊)² δχ + 2χη₊ δη.

U nuli S kontinuirano se stavlja nula u brojnik doprinosa za K. Za V = Sₜ i W = Sₜₜ vrijedi I″ = 3∫[ |S| (|V|²+S:W)+(S:V)²/|S| ], Z″ = 2∫(|V|²+S:W). Otuda C″/C = (log C)″ + ((log C)′)². U potpunom kvadratu ostaju svi miješani članovi.

Kod singularnog H pratimo H i (det H)′ = cof H:H′ bez inverza, a δχ označavamo nerazriješenim. Ne postoji univerzalna glatka derivacija kubnog korijena u nuli. Za λ₂ > 0 jednostavnu, δλ₂ = tr(Π₂ V), gdje je Π₂ projektor njezina smjera. Kod dvostrukog pozitivnog bloka desna derivacija λ₂ jest najmanja svojstvena vrijednost restrikcije **ukupnog** V na taj blok, a lijeva najveća. Zasebne derivacije sila tada se ne smiju zbrojiti. Kod koristi simetrične invarijante za izdvojenu λ₂ i označava nerazlučiv pozitivan blok za REFINE. U λ₂ = 0 funkcija (λ₂⁺)³ ima nulti prvi izvod. Za L > 0 koristimo δL = 3∫(λ₂⁺)² δλ₂ i δC₂ = C₂(2δL/(3L) − δZ/Z). Za L = 0 prvi izvod kvadrata norme je nula.

### Kovarijanca na istom polju

Za h = |S|² normalizacija s 2ν se krati. Neka su g₁ = −2tr S³, g₂ = −2S:Ω², g₃ = −2S:Hₚ, g₄ = −2ν|∇S|². Tada (𝒟−νΔ)h = Σgᵢ, ρ = h/Z, w = √h Z/I. Po parcijalnoj integraciji

    V = (log C)′ = Σ[∫√h gᵢ/I − ∫gᵢ/Z] − (ν/2I)∫ |∇h|²/√h.

To je Covρ(w,Σgᵢ/h) umanjena za difuziju. Koristimo integralni zapis i |∇h|² ≤ 4h|∇S|². Zasebni νΔS u tenzorskoj tablici i g₄ s difuzijom dvije su reprezentacije istog učinka. Puni fizički V koristimo za usporedbu. Za integriranje stvarne Galerkinove putanje uzima se projicirani Sₜ. Nepravilnost kvadrature transporta i razliku izvan reza bilježimo odvojeno.

### Neovisni pokušaj gornje ograde preko kumulativne obnove

Postavimo Q = FC, R = C F′ + Q V. To su mjerljivi funkcional stanja i njegova potpisana brzina. Vrijedi

    ν² ∫₀ˢ Fy dσ = r₀Q₀ − rQ + ∫ r R dt.

Formula zadržava sve povratke istog fluida. Za svaki interval možemo izostaviti krajnji negativni član. Druga inačica izbjegava buduću energiju unutar integrala. Na proizvoljnom [a,b] parcijalnom integracijom slijedi

    ∫ₐᵇ Q dμ = (E(a)−E(b))Q(a) + ∫ₐᵇ (E(t)−E(b)) R(t) dt.

Za gornju ogradu zamijenimo drugi član integralom pozitivnog dijela tek **nakon** zbroja svih izvora R. Na uzastopnim blokovima u kojima r padne na polovicu neka Δᵢ = E(aᵢ)−E(bᵢ). Definirajmo Aᵢ = Δᵢ Q(aᵢ) i Bᵢ = ∫(E(t)−E(bᵢ)) [R]₊ dt. Nužno je liminf Σ(Aᵢ+Bᵢ)/(nν² log 2) ≥ Γ₁ pri slomu. Ovdje log 2 mjeri pomak s. To nije dodatna cijena udvostručenja Z. Za numeričke blokove zadržavamo stvarne krajeve s dvostrukim Z i ne identificiramo ih s polovicama repa.

Dodatno, za svako α > 0 vrijedi gornja ograda bez numeričke derivacije η u malim vrijednostima. Uz η₊ = e, R = C[e²(χ′+χV)+2χ eη′] i 2eη′ ≤ αe² + ([η′]₊)²/α. Parametar α ima dimenziju recipročne sekunde. Ova ograda razdvaja obnavljanje potpisanog volumena deformacije i promjenu troosne geometrije. Ne vrijedi automatska apsorpcija pozitivnih članova. Polje u sljedećem odjeljku ima rast istodobno u oba faktora C i η uz maksimalni χ. Neovisna univerzalna procjena prosjeka do Γ₀ na beskonačnom podnizu ostaje **OPEN**.

## Dodatna ograda iz kompatibilnosti pojedine trijade

U međuvremenu je na [mainu 35f00cc7](../sustavi_4_0/systems_adversarial/dissipation_concentration/STRAIN_SHAPE_AND_COMPATIBILITY.md) izveden rastav H = Hₐ + H_geom. Za a = |S| vrijedi Hₐ = ∫∇a⊗∇a i (H_geom)ᵢⱼ = ∫ a² ∂ᵢ(S/a):∂ⱼ(S/a). Na nulama koristimo slabe derivacije, koje nestaju gotovo svuda na skupu nula. Oba su dijela PSD. Izravno primijenimo afini korak na a. Dobivamo b ≥ B*/χₐ uz χₐ = 3(det Hₐ)^(1/3)/P ≤ χ. Ovo je raspodjela unutar P. Sljedeća procjena koristi baš solenoidalni strain na svakoj frekvenciji i potpisani kubni integral.

**Lema.** Za tri nenulta valna vektora sa zbrojem nula i njima kompatibilne kompleksne Fourierove matrice deformacije Sᵢ vrijedi

    |tr(S₁ S₂ S₃)| ≤ |S₁| |S₂| |S₃| / (2√2).

U ravnini trijade odaberimo jedinične smjerove nᵢ pod kutovima θᵢ, njihove zakrete za π/2 označimo s eᵢ i zajedničku normalu s z. Za kolinearne valove bilo koja zajednička ravnina je dovoljna. Budući da je ûᵢ ⟂ nᵢ, nakon dijeljenja Frobeniusovom normom svaka je matrica oblika

    [nᵢ⊗(pᵢeᵢ+qᵢz)+(pᵢeᵢ+qᵢz)⊗nᵢ]/√2,      |pᵢ|²+|qᵢ|²=1.

Trag produkta triju ravninskih simetričnih matrica traga nula je nula. Članovi s neparnim brojem normalnih polarizacija također nestaju. Preostaje, nakon množenja s 2√2, zbroj sᵢ pᵢ qⱼ qₖ po cikličkim indeksima. Tu je sᵢ = sin αᵢ, αᵢ = θⱼ+θₖ−2θᵢ i α₁+α₂+α₃ = 0. Pišimo cᵢ = cos αᵢ. Za q₂ q₃ ≠ 0 stavimo X = sign(s₂)|p₂/q₂|, Y = sign(s₃)|p₃/q₃| uz izbor predznaka +1 u nuli. Trokutna nejednakost i Cauchy po prvoj polarizaciji daju za kvadrat apsolutne vrijednosti tog zbroja gornju ogradu

    [s₁²+(s₂ X+s₃ Y)²] / [(1+X²)(1+Y²)] ≤ 1.

Naime nazivnik umanjen za brojnik je točno (XY+c₁)² + (c₂ X−c₃ Y)². Slučaj nultog q slijedi po neprekidnosti. Ovaj račun ne traži da su polarizacije realne.

Neka je ĝ(ξ) = |Ŝ(ξ)| s punom Frobeniusovom normom. Tada ∫g² = Z i ∫∇g⊗∇g = H. Uzmimo apsolutnu vrijednost svakog trostrukog Fourierova produkta nakon leme i integrirajmo po ravnini zbroja nula. Ista unitarna konstanta javlja se u ∫g³. Kako je tr S³ = 3det S, uz κ = √3/2 dobivamo

    |η| I = √6 |∫tr S³| ≤ κ∫g³ ≤ κ K*³ (Z χP)^(3/4).

g je realan i ne mora biti nenegativan. Koristimo ∫g³ ≤ ‖g‖₃³. Apsolutna integrabilnost trostrukog produkta slijedi iz ĝ ∈ L^(3/2). Promjena varijabli za skalar g radi se nakon kontrakcije. Time slijede dvije usporedive ograde iste cijene

    b ≥ B* max{1/χₐ, (|η|/κ)^(4/3)/χ},
    F_tri = min{χₐ (η₊)², χ κ^(4/3) (η₊)^(2/3)} ≤ F,
    (log Z)′ ≤ CM F_tri / (ν² Γ*).

Za η ≤ 0 desna strana se postavlja na nulu. Vrijedi isti nužni kumulativni uvjet i ista donja cijena udvostručenja s F_tri umjesto F. Budući da F_tri ≤ κ^(4/3), za **neponderirani y** nužno je

    liminf (1/s)∫₀ˢ y dσ ≥ Γ* / κ^(4/3) ≥ Γ₁ (4/3)^(2/3) > 635,77752211.

To nije tvrdnja Γ* > 635. Za x maksimiziramo 4κ K*³(ZP)^(3/4)/(3√6) − 2νP u P ≥ 0. U ranijoj ogradi za Z′ pojavljuje se dodatni faktor κ⁴. Slijedi x ≥ 1728 B*³/κ⁴ > 2820187. Sve te alternative koriste isti M. Nema pretpostavke male skale, konačnog broja frekvencija ili dijeljenja svojstvenim jazovima.

## NEMESIS · jednaka raspodjela po osima uz rast i ubrzanje koncentracije

**Rezultat za početni trenutak.** Postoje glatki kompaktni solenoidalni podaci na ℝ³ za koje istodobno vrijedi χ = 1, C′ > 0, C″ > 0, η > 0 i η′ > 0, s proizvoljno malim relativnim početnim tlačnim doprinosom u V. To ruši potrebu za trenutačnim padom F kad C raste. Tvrdnja se ne odnosi na beskonačni niz rekorda ili na veličinu χₐ.

Krenimo od [kontrole d6b9cf79](../sustavi_4_0/systems_adversarial/dissipation_concentration/ENERGY_CLOCK_COVARIANCE_AND_COUNTERTEST.md). U periodičkom predlošku v = (sin y,0,ε cos θ), θ = x−sin y+sin³ y/3. Pišimo c = cos y. U bezviskoznom predlošku W je transportiran brzinom sin y. Na čestici je Wₓ konstantan i Wᵧ(t) = (−c³−tc) Wₓ. Tu je tr J² = 0 i tlak je konstantan. Za h = 2|S|² početni materijalni izvodi su

    h = c² + ε² sin²θ (1+c⁶),
    g = 2ε² c⁴ sin²θ,     j = 2ε² c² sin²θ,
    −det S = g/8,          −𝒟 det S = j/8.

Koristimo periodički potencijal V = (0, ε sin θ, −cos y), curl V = v. Za glatku radijalnu kompaktnu masku ψ ≥ 0, ne konstantnu na pozitivnom skupu, stavimo aᵢ = ∫ψⁱ. Jedan paket je curl[ψ(x/R)V(x)]. Odaberimo skup svih 24 orijentaciju čuvajućih potpisanih permutacija Q i vektor b = (3,6,9). Uz nosač ψ u jediničnoj kugli i jedan paket v_R postavimo

    u₀(x) = λ Σ_Q Q v_R(Qᵀ x − R b).

Nosači su disjunktni. Ovo je jedan početni podatak. U evoluciji koristimo tlak zajedničkog polja. Ekvivarijantnost u₀, jedinstvenost glatkog rješenja i rotacijska invarijantnost jednadžbe daju Q H Qᵀ = H za svaku od 24 rotacije dok je rješenje glatko. Stoga je H skalarni višekratnik identiteta. Za netrivijalno rješenje χ = 1 točno. Ne zaključujemo to iz lokalnih determinanti.

### Kontrola drugog izvoda s punim tlakom

U vremenu τ = λt i za brzinu u/λ viskoznost je ν/λ. Najprije analiziramo početne izvode pri viskoznosti nula za konačni R pa tek nakon strogo utvrđenih znakova vratimo ν/λ > 0. Za svaku fiksnu potrebnu derivaciju, razlika jednog paketa od vodećeg ψ_R v je O(R⁻¹) uniformno na nosaču volumena O(R³). Otuda je ‖tr J²‖_{Hᵏ} = O(R^(1/2)) jer vodeći član nestaje. Fourierovi multiplikatori za Hₚ istog su reda u Hᵏ. Isto vrijedi za ∇p u L² za ove pakete na sljedeći način. U −∇p primijeni gradijentni Helmholtzov projektor na J u. Vodeće (v·∇)v = (0,0,sin y Wₓ) je solenoidalno, sredine nula, pa opet ima glatki periodički potencijal. Nakon množenja ψ_R² razlikuje se od točnog rotora samo za O(R⁻¹) na nosaču. Ostatak ima L² normu O(R^(1/2)). Projektor je kontraktivan na L², zajednički za sve pakete.

Zato je Jₜ vodeće −ψ_R² ∇[(v·∇)v] s L² pogreškom O(R^(1/2)). Budući da tr(J ∂τJ) vodećeg predloška nestaje, isto slijedi za izvor 2 tr(JJₜ) i Hₚ,ₜ u L². Član u·∇Hₚ također je O(R^(1/2)) u L². Po 𝒟J = −J²−Hₚ i još jednoj materijalnoj derivaciji, pogreške 𝒟S i 𝒟²S od odgovarajućih vodećih ψ_R² i ψ_R³ članova imaju L² normu O(R^(1/2)). U drugim izvodima integrala članovi kvadratni u 𝒟S kontroliraju se s L²×L² i ograničenim S. Linearni pogrešni članovi uz ograničene faktore na nosaču daju O(R²). Funkcija |S|³ je C², s Lipschitzovim drugim izvodom i u nuli. Sve ove pogreške su o(R³). Time je uključena i tlačna reakcija prvog vremenskog izvoda, koju sama kontrola C′ ne bi obuhvatila.

Neka m = ⟨h⟩, I₀ = ⟨h^(3/2)⟩, A = ⟨√h g⟩/I₀, B = ⟨g⟩/m, gdje zagrade sada označavaju periodički prosjek predloška. Prostorno usrednjavanje na rastućim nosačima daje sljedeće limite pri R → ∞ za inviscidne početne izvode po τ

    V₀ = (a₄/a₃) A − (a₃/a₂) B,
    (log C)″ → (a₅/a₃) ⟨√h j + g²/(2√h)⟩/I₀ − (3/2)(a₄ A/a₃)²
                − (a₄/a₂) ⟨j⟩/m + (a₃ B/a₂)²,
    η → (3√3/2) ⟨g⟩/I₀,
    η′ → (3√3/2)(a₄/a₃) [⟨j⟩ − (3/2)⟨g⟩ A]/I₀.

Pri ε ↓ 0 slijedi A/ε² → 4/5, B/ε² → 3/4. Zato je V₀ > 0 za male ε jer a₄/a₃ ≥ a₃/a₂. Za odvojenu provjeru C″, oba omjera s j podijeljena s ε² idu u jedan. Vrijedi g²/√h ≤ 4ε⁴|c|⁷. Kvadrati stopa, uključujući V₀² u C″/C, reda su ε⁴. Prema tome uz navedeni redoslijed limesa

    (C″/C)/ε² → a₅/a₃ − a₄/a₂ > 0.

Strogost je stroga log-konveksnost momenata ψ. Također je η′ vodeće strogo pozitivan reda ε². Fiksiraj dovoljno mali ε pa dovoljno veliki konačni R. Za taj glatki početni podatak navedeni izvodi do drugog reda kontinuirani su u ν/λ pri nuli, iz jednadžbe i njezina prvog izvoda. Izaberi λ dovoljno velik za zadani ν > 0. Povratak u vrijeme t množi izvode s λ i λ² te čuva znakove. Ukupna kinetička energija pritom opada. Simetrija se može zadržati na kratkom intervalu, a strogi znakovi opstaju i pri malim glatkim perturbacijama bez te simetrije.

[Provjera](../../../../runtime/core/integration/fluid3d/concentration/counter.py) računa točnu grupnu sumu na devet matričnih jedinica i neovisne kvadrature vodećih koeficijenata za ψ(r) = exp(−r²/(1−r²)) unutar kugle. To je provjera asimptotskih momenata. Nije intervalni dokaz znaka za određeni konačni trojac ε,R,λ.

## Energija, tri osi i vrijeme · svih sedam stranica

Ovaj dio koristi Kᵤ za kinetički tenzor kako bi se razlikovao od koncentracijskog K. Pišimo A = ∫ JᵀJ, Bᵤ = ∫ JJᵀ, W = ∫ωωᵀ i Kᵤ = ∫uuᵀ/2. Matrice A i H uključuju prostorne smjerove s različitim brojem derivacija. Ovdje koristimo Millerovu procjenu vremena postojanja iz izvora [1] priloženog dokumenta kao analitičku premisu.

**Str. 1.** Pri prvom slomu Millerova ograda daje Z(t) ≥ √1728 π² ν^(3/2)/√(T−t). Integriranjem M = 2νZ dobivamo r(T−h) ≥ C_Eν^(5/2)√h, gdje je C_E = 4√1728 π². Ograničen Z na glatkom nastavku daje O(h), pa je nulti donji limes omjera ekvivalentan nastavku. Već dobivena alternativa Z′ ≤ κ⁴ Z³/(864 B*³ν³) daje i Z(t) ≥ √(432 B*³) ν^(3/2)/(κ²√(T−t)). Primjenjuje se jača od raspoloživih ograda, bez zbrajanja.

**Str. 2.** Za realni i imaginarni dio v od û, tri ortogonalna vektora |v|k, |k|v, k×v imaju jednake duljine. Parseval daje A+Bᵤ+W = 2Z Id. Kinetička jednadžba u tenzorskom obliku jest Kᵤ′ = Πₚ−νBᵤ gdje je Πₚ = −sym∫u⊗∇p, tr Πₚ = 0. Zato je

    ν∫ₐᵇ A dt = (E(a)−E(b)) Id + Kᵤ(b)−Kᵤ(a) − ∫ₐᵇΠₚ dt − ν∫ₐᵇW dt.

Za ortonormirani okvir eᵢ neka Aᵢ = ∫∇(u·eᵢ)⊗∇(u·eᵢ), m_c = 3Σ(det Aᵢ)^(1/3), m = 3(det A)^(1/3). Skalarni afini argument sa Soboljevljevom konstantom S₀ = (2/π)^(2/3)/√3 i trokutna nejednakost daju ‖u‖₆² ≤ S₀²m_c. Konkavnost i homogenost kubnog korijena determinante na PSD konusu daju m_c ≤ m ≤ tr A. To vrijedi trenutačno u svakom okviru, bez derivacije odabrane baze.

**Str. 3.** Neka R = |u|, Y = ∫R⁶, X = ‖∇R³‖₂ i P₆ = −∫R⁴u·∇p. Množenje s R⁴u i parcijalna integracija daju

    Y′/6 = P₆ − ν∫R⁴(|J|²+4|∇R|²) ≤ P₆ − 5νX²/9.

Tlak s Rieszovim operatorima na L³ zadovoljava ‖p‖₃ ≤ Cₚ‖u‖₆², Cₚ = 3·9^(2/3). Ovdje je dovoljna gornja ograda √3 za svaku pojedinačnu transformaciju i Σᵢⱼ‖uᵢuⱼ‖₃³ ≤ Y. Parcijalnom integracijom slijedi P₆ = (4/3)∫p R u·∇R³ jer je ∇R⁴ = (4/3)R∇R³. Zato je

    |P₆| ≤ (4/3) ‖p‖₃ ‖u‖₁₂² X,
    ‖u‖₁₂² ≤ ‖u‖₆^(1/2) ‖u‖₁₈^(3/2) ≤ Y^(1/12)(S₀X)^(1/2).

Maksimum aY^(5/12)X^(3/2) − bνX² za a = 4Cₚ√S₀/3 i b = 5/9 daje Y′ ≤ C₆ ν^(−3) Y^(5/3), C₆ = (1458/125) Cₚ⁴ S₀². Ograničen Y kontrolira Z Grönwallom iz Z′ ≤ const ν^(−3)‖u‖₆⁴ Z. Zato integracija derivacije Y^(−2/3) do niza Y → ∞ daje ‖u‖₆² ≥ √(3/(2C₆))ν^(3/2)/√(T−t).

**Str. 4.** S c = S₀^(−2)√(3/(2C₆)) slijedi 2cν^(5/2)(√(T−a)−√(T−b)) ≤ D_c ≤ D_m ≤ D_A ≤ D_E, gdje su D_c = ν∫ m_c, D_m = ν∫ m, D_A = 3(det ν∫ A)^(1/3), D_E = E(a)−E(b−). Druga usporedba s determinantnom funkcijom koristi Jensenovu nejednakost u vremenu. To daje troosni kriterij s prve stranice. Za q = D/(2cν^(5/2)√(b−a)) u (0,1) slijedi T−b ≥ (b−a)(1−q²)²/(4q²) inverzijom razlike dvaju korijena. Uz D_E može se staviti C_E umjesto 2c. Ako se u prethodnom maksimumu zadrži ζ = (P₆)₊/(aY^(5/12)X^(3/2)), s nulom pri iščezavanju nazivnika, dobiva se (log Y)′ ≤ C₆ S₀⁴ ν^(−3) ζ⁴ m_c². Singularnost bi zahtijevala divergenciju integrala ζ⁴m_c².

**Str. 5.** Pri slomu je 4νEZ ≥ C_E²ν⁵ i Em_c ≥ C_Ecν⁴. Integracija daje potrebne donje ograde za (E(a)²−E(b)²)/(ν⁵(b−a)) i E(a)D/(ν⁵(b−a)), redom 27648π⁴ i C_Ec. Za globalno rješenje oba kvocijenta idu u nulu pri fiksnom a i b → ∞ jer D ≤ E(a). Stoga je postojanje nekog intervala sa strogim prolazom ekvivalentno globalnom nastavku u toj klasi. To ne jamči prolaz za svako početno polje.

**Str. 6–7.** U numerici izračunavamo P₆ i Y iz stvarnih stanja na mreži s više od 7k_c čvorova po osi, zasebno fizičku i projiciranu brzinu Y′/6. Dijagonaliziramo razliku Kᵤ krajnjih stanja, umjesto razlike sortiranih spektara. Vrijednost D_m/D_E iz izlaznih čvorova ovisi o vremenskoj kvadraturi. Neovisna rekonstrukcija po stadijima RK4 opisana je na kraju izvoda. Trostruki primjer s cikličkim matricama diag(3,0,0) daje nula za m na svakom podintervalu i Id za prosjek A. Za NS skaliranje prostorni integrali E i A skaliraju se kao λ⁻¹ i λ, vremenski integrali D kao λ⁻¹. Zonske križne članove mora se zadržati do pune prostorne integracije. Numerički rezultati nisu upotrijebljeni za ℝ³ pragove. Navod o mogućem slomu iz literature na posljednjoj stranici ne koristimo kao premisu.

## Izvori i granice audita

- DRNAS_Kriticna_koncentracija.pdf, 5 stranica, SHA-256 `e5278f0b7a9da23034e40721d7801aeaa26b34c50bc02726f3ddc966633d11b3`.
- DRNAS_Energija_tri_osi.pdf, 7 stranica, SHA-256 `415cb61777d8028a07ac3fd1bd5f3a400ede86e42d9dcfec7fff2b86b4c0df4e`.
- W. Beckner, *Inequalities in Fourier analysis*, Annals of Mathematics 102 (1975). Oštra Hausdorff–Youngova nejednakost. Za dokaz kvantitativnog razmaka nije potreban teorem o jednakosti.
- E. Miller, *The Navier–Stokes strain equation*, University of Toronto, 2019, poglavlja 4 i 5. R. Bañuelos i A. Osękowski, *Sharp martingale inequalities and applications to Riesz transforms*. Analitičke premise preuzete su u navedenim normalizacijama.
- [Početni kriterij](../sustavi_4_0/systems_adversarial/dissipation_concentration/DISSIPATION_CONCENTRATION_CRITERION.md), [energetski sat](../sustavi_4_0/systems_adversarial/dissipation_concentration/ENERGY_CLOCK_COVARIANCE_AND_COUNTERTEST.md) i [izvorni solver](../sustavi_4_0/systems_adversarial/dyadic_escape_energy_clock/nemesis_refine/dyad_native.cpp). Arhive starih certifikata ostaju nepromijenjene.

## Poveznica s kritičnom sinkronizacijom

Provjeravamo i identitete iz [fba502ab](../sustavi_4_0/systems_adversarial/dissipation_concentration/CRITICAL_SYNCHRONIZATION_AND_LIMIT.md). Neka je π prostorna vjerojatnost s gustoćom |S|³/I, h = λ₂/|S| na nenultom skupu, p₊ i p₋ njezine mase za dva predznaka h i r± = (∫h±³dπ)^(2/3). Iz det S = λ₂(λ₂²−|S|²/2), |h| ≤ 1/√6, Höldera i h₋ ≥ 6h₋³ slijedi

    η ≤ 3√6 [ p₊^(2/3) √r₊/2 − r₊^(3/2) − 2r₋^(3/2) ].

To čuva informaciju o negativnim zonama. Numerički čuvamo b = P/(C²Z), w = ν√(C/Z), w* = η₊/(3√6 b) i W = b(w−w*)² + 2η₋w/(3√6). Oznaka W u ovom odjeljku znači preostali skalarni kvadrat. U zapisu za kinetičke tenzore ranije je korištena za matricu vrtložnosti. Točan integrirani račun na jednoj dionici glasi

    ∫ CM η₊²/(54b) dt − ∫ CM W dt = ν² log[Z(b_t)/Z(a_t)].

Registar sprema φ/B_dd = η₊²/b, bez numeričkog nagađanja konstante K_dd. U torusnoj kontroli za ovu algebru nije potrebna konstanta s ℝ³. [Uvjeti na granični ekstremal](../sustavi_4_0/systems_adversarial/dissipation_concentration/EXTREMAL_COMPATIBILITY_RIGIDITY.md) ne slijede samo iz konačno mnogo čvorova. Trijadna lema dodatno zahtijeva K_dd³ ≤ κ K*³ za takav ekstremal u stvarnom strain prostoru s η = 1. Bez neovisne suprotne ograde za K_dd time ga nismo isključili.

## Zajednički trošak obnove i granica osjetljivosti η

**Točan potpis pojedinog izvora.** Stavimo a = |S|, U₀ = S/a, N = −√6 dev(S²)/a², ρ₀ = N:U₀ na a > 0. U ovoj sekciji Q = FC. Po Cayley–Hamiltonu tr S⁴ = a⁴/2, pa je |N| = |U₀| = 1. S mjerom dπ = a³ dx/I imamo η = ∫ρ₀ dπ. Za bilo koji simetrični prirast V traga nula vrijedi

    δη[V] = 3∫ (N − η U₀):(V/a) dπ,
    ∫ |N − η U₀|² dπ = 1 − η².

To slijedi diferenciranjem integrala tr S³ i I. Vrijednosti na nulama a nemaju masu. V uključuje promjenu iznosa, osi i relativnih prostornih težina. Kod V = −dev(S²) dobivamo točan jednostrani mehanizam

    δη[−dev(S²)] = (√6/2I) ∫ a⁴ (1 − ηρ₀) ≥ (√6/2I)(1−|η|)∫a⁴ ≥ 0.

Taj predznak ne određuje ukupni η′. Tlak i rotacija ostaju potpisani. Tenzori −S², −Ω² i −Hₚ zasebno imaju tragove −a², |ω|²/2, a²−|ω|²/2. U izvodu determinante vrijedi tr cof S = −a²/2. Zato svaki izotropni dio doprinosi (√6/2I)∫a² tr V u δη. Zbroj triju doprinosa je nula. Upravo zato se izvorima u tablici može promijeniti pojedinačni predznak pri uklanjanju tragova premda ukupni η′ ostaje isti. Kod H′, Z′, I′ i C′ izotropni doprinos nestaje već zasebno. [Kontrola](../../../../runtime/core/integration/fluid3d/concentration/pressure.py) integrira oba potrebna kvartika iz istoga spektra s više od 4k_c čvorova po osi.

**Kumulativna gornja ograda bez η′.** Pišimo U = 𝒟S, tr U = 0. Za bilo koji realni broj β i bilo koji konstantni vektor v u danom trenutku, zamjena U s U − βS − v·∇S ne mijenja δη. Razlog su homogenost i invarijantnost prema translacijama. Stoga definirajmo

    L² = inf_{β,v} ∫ a |U − βS − v·∇S|² dx / I,
    |η′| ≤ 3 √(1−η²) L.

Infimum je projekcija u težinskom L², dobro definirana i kad su četiri vektora zavisna. U kvadratu ostaju svi miješani članovi. Nijedna se sila ne smije najprije zasebno kvadrirati. Slijedi |arcsin η(b)−arcsin η(a)| ≤ 3∫ₐᵇ L dt, regularizacijom s arcsin((1−ε)η) i prolazom ε ↓ 0. Na disjunktnim povratcima od η ≤ u do η ≥ v, −1 ≤ u < v ≤ 1, nužna cijena svakog je barem (arcsin v−arcsin u)/3 u integralu L. To vrijedi i kada povrat nosi druga zona. Cijena se ne dodaje ν² log 2.

Neka je sad V = (log C)′ kao u odjeljku o kovarijanci. Na istom prefiksu postavimo

    J = ∫ Q M dt,     B = ∫ r C [χ′ + χV]₊ dt,
    D = ∫ (r²/M) C χ(1−η²) L² dt.

Ovdje D označava skalarni integral, lokalni tenzor disipacije u uvodu nazvan je istim slovom. Identitet parcijalne integracije s r, odbacivanje krajnjeg nepozitivnog člana i Cauchy na zajedničkom vremenskom integralu daju

    J ≤ r₀Q₀ + B + 6√(JD),
    J ≤ (3√D + √(9D+B+r₀Q₀))².

Za prvi red koristimo e = η₊, e² ≤ 1 i rastav r C χ e √(1−η²) L = √(M Q) √[(r²/M) C χ(1−η²) L²]. Tako je desna strana drugog reda dana bez kumulativnog J i bez η′. Za usporedbu na beskonačnom podnizu dovoljno je da za B/(ν²s) i D/(ν²s) istodobno vrijede gornje granice b i d u limesu duž toga niza s

    b + 6√(Γ₀ d) ≤ Γ₀.

Tada limsup duž podniza za J/(ν²s) ne prelazi Γ₀, protivno nužnom donjem pragu. Posebno, ako je B = o(ν²s), singularnost zahtijeva liminf D/(ν²s) ≥ Γ₁/36. Nijedna od navedenih gornjih hipoteza o b,d zasad ne slijedi iz same konačne energije. To je uvjetna redukcija otvorene karike. Za konačni interval može se zamijeniti r s E(t)−E(b_t) i r₀ s ukupnim padom energije na njemu. Tako se ne procjenjuje E* iz numerike.

[Isključenje kontinuiranih simetrija iz 8b0a2819](../sustavi_4_0/systems_adversarial/dissipation_concentration/EXTREMAL_CONTINUOUS_SYMMETRY_EXCLUSION.md) razmatra ekstremal s točnim jednostranim spektrom. Protupokus s 24 rotacije ima diskretnu simetriju i mali pozitivni η. U njemu ne pretpostavljamo kritičnu jednakost.

## Neovisna provjera kvadratne korekcije po stadijima RK4

Za jedan korak duljine h, početnu brzinu u, stadije uᵢ i njihove desne strane kᵢ označimo Δu = hΣ bᵢ kᵢ s b = (1,2,2,1)/6. U tenzoru Kᵤ koraku treba pridružiti korekciju

    Rₕ = ∫(Δu⊗Δu)/2 − hΣ bᵢ sym∫(uᵢ−u)⊗kᵢ,
    ΔKᵤ = hΣ bᵢ(Πₚ,ᵢ−νBᵤ,ᵢ) + Rₕ.

To slijedi razvojem produkta, bez aproksimiranja korekcije po tragu. U obnovi ν∫A treba oduzeti Σ Rₕ i upotrijebiti za prvi skalar D_vis = νΣ h bᵢ tr Aᵢ. Ovdje indeks i označava stadij. U odnosu na izmjereni pad E vrijedi D_vis = ΔE_gubitak + tr Σ Rₕ. Izračun tlaka oduzima gradijent Bernoullijeva tlaka i dodaje gradijent |u|²/2. Za globalni produkt s u dovoljni su svi njegovi zadržani modovi. Ostali su ortogonalni brzini. To skraćenje ne vrijedi za P₆ ili log C.

[Rekonstrukcija](../../../../runtime/core/integration/fluid3d/concentration/stages.cpp) polazi od prvoga pohranjenog rekorda i reproducira korake do stvarnog drugog rekorda. Ne zamjenjuje izvornu evoluciju i ne prenosi oznake u novu putanju. Svaki red datoteke [stages.json](replays/0.45.0/stages.json) sadrži t, h, indeks 0–3, pa četiri matrice 3×3 po redcima. To su A, W, Πₚ i doprinos u Rₕ, s prvim članom Rₕ u zadnjem stadiju. Prve tri matrice integriraju se težinama h bᵢ, četvrta se izravno zbraja.
