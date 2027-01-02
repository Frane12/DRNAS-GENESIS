# FIZIKA FIRST: strogi potpisani razmak troosnih Fourierovih trijada

Nastavak CORE 0.45, main b913d499ed990cfb02a642536d84aa1b33c3cc92,
i njegova CONCENTRATION_PROOF.md, odjeljak o kompatibilnosti pojedine
trijade. Koristimo tu lemu uz neovisnu algebarsku provjeru
dovršetka kvadrata. Racionalni concentration_certificate.py
i read-only concentration_audit.py na navedenom mainu reproducirali
su PASS, 224 čvora/134 puna tenzorska računa; to ne certificira NS
kontinuum. Novi rezultat u ovom dokumentu je zasebni analitički korak.

**PASS:** strogo nepostizanje zajedničke trijadne i skalarne GN konstante,
čak ni optimizirajućim nizom stvarnih strain polja.
**OPEN:** eksplicitna veličina novog razmaka i univerzalni gornji
energetski strop. ¾D₃ netaknuto; GLOBAL REGULARITY OPEN.

## 1. Postojeća točna trijadna ograda

Y je zatvoreni H¹ podprostor stvarnih solenoidalnih strain tenzora
(sym gradient Fourier range: Qhat(k)=sym(i k⊗vhat), vhat⊥k).
Ovdje je dopuštena i homogena rekonstrukcija v (ne zahtijevamo L²
velocity za variational supremum); to proširuje, ne sužava fizičku klasu.
Z=||Q||₂², P=||∇Q||₂², I=∫|Q|³, η=−√6∫tr Q³/I.
K* najbolja skalarna GN konstanta, κ=√3/2.
Iz CORE 0.45: za tri kompatibilna moda sumirana na nulu,
 |tr(Qhat(k₁)Qhat(k₂)Qhat(k₃))|
 ≤ |Qhat(k₁)||Qhat(k₂)||Qhat(k₃)|/(2√2).
U dokazu iz CORE 0.45 dovršetak kvadrata provjerava se iz
α₁+α₂+α₃=0, cos α₁ = cos α₂ cos α₃ − sin α₂ sin α₃:
(1+X²)(1+Y²)−[sin²α₁+(sinα₂ X+sinα₃ Y)²]
=(XY+cosα₁)²+(cosα₂ X−cosα₃ Y)² ≥0.
Ne zamjenjujemo kompleksne polarizacije realnima; trokutasta
nejednakost primjenjuje se kao u izvornoj lemi.

G(k)=|Qhat(k)|≥0, g=F^{-1}G realan (parnost).
Unitarnom Fourierovom transformacijom, trostruka konvolucija
i prethodna lema daju
 −√6 ∫tr Q³ ≤ κ ∫g³ ≤ κ ||g||₃³ ≤ κ K*³ (ZP)^(3/4).
Apsolutna integrabilnost trostrukog produkta: G∈L^(3/2)
težinskim Hölderom, Youngova konvolucija i aproksimacija.
Polja nemaju nužno pozitivan potpisani kubni moment; sup je
invarijantan na promjenu predznaka Q.

## 2. PASS: optimum stvarnog signed cubic momenta postoji

Definiraj
 T_* = sup_{0≠Q∈Y} [-√6∫tr Q³]/(ZP)^(3/4).
0<T_*≤κK*³. Pozitivnost se npr. ostvaruje glatkom lokalizacijom
shear primjera iz d6b9cf7962229072c7032a433a0451f49a248214,
s odgovarajućim predznakom det S; ne treba singularni podatak.
Može se također okrenuti predznak bilo kojeg primjera s nenultim det
integralom.
Normiraj amplitude i izotropne prostorne dilatacije Q_j tako da
Z_j=P_j=1 i signed cubic numerator →T_*.
Kako |tr Q³|≤const |Q|³, L³ ne ide u nulu.
Standardni lokalni cube interpolation (kao u 35f00cc) osigurava
translacije i podniz Q_j⇀Q u H¹, lokalno jako L² i L³,
s Q∈Y, Q≠0. Y je Fourierov zatvoreni linearan podprostor.
Za ostatak R_j=Q_j−Q imamo razdvajanje Z i P.
Kubni polinomski integral se razdvaja:
 ∫tr Q_j³ =∫tr Q³+∫tr R_j³+o(1).
Jer međučlanovi tr(Q² R_j) i tr(Q R_j²) nestaju, lokalno
jakim L³ i globalno aproksimacijom fiksnog Q kompaktno poduprtim
L³ funkcijama uz uniformnu L³ normu R_j.
Pišimo A=||Q||₂²∈(0,1], D=||∇Q||₂²∈(0,1].
Definicija supa na oba dijela daje
 1 ≤ (AD)^(3/4)+[(1−A)(1−D)]^(3/4)
   ≤ sqrt[(A^(3/2)+(1−A)^(3/2))(D^(3/2)+(1−D)^(3/2))] ≤1.
S obzirom na A,D>0, jednakost zahtijeva A=D=1.
Dakle Q_j→Q jako u H¹ i Q postiže T_*.

## 3. PASS: nepostizanje κ K*³

Pretpostavi T_*=κK*³. Uzmimo ekstremal iz §2.
SVE nejednakosti iz §1 sada su jednakosti.
Posebno g je nenegativni skalarni GN ekstremal s
||g||₂=||∇g||₂=1; nenegativnost slijedi iz ∫g³=||g||₃³.
Ako J=∫g³, Euler-Lagrange homogenog omjera daje
  (1−Δ)g = (2/J) g².
U Fourierovu prostoru
 G(k) = [2/(J(2π)^(3/2)(1+|k|²))](G*G)(k) a.e.
G≥0, G parna, G∈L². G*G je kontinuirana funkcija
(Cauchy–Schwarz i kontinuitet translacija u L²),
a (G*G)(0)=∫G²=1. Stoga G ima kontinuiranog reprezentanta
koji je strogo pozitivan na nekoj cijeloj kugli oko k=0.

Odaberi tri nenulta kolinearna moda u toj kugli sa zbrojem
nula, npr. k₁=k₂=ε e, k₃=−2ε e. U okviru s osi e,
svaka njihova kompatibilna Qhat je čista off-block shear matrica
(line↔orthogonal plane). Umnožak TRI takve matrice je
off-block i njegov trag je NULA, i za kompleksne koeficijente.
Near-collinear nastavak: kompatibilni polarizacijski podprostori
continuously ovise o jediničnoj osi n, a skup normiranih matrica
kompaktan je (i kompleksni slučaj je konačnodimenzionalan).
Stoga postoji otvoreni okoliš odabranih (k₁,k₂) u ravnini
trostruke konvolucije, s k₃=−k₁−k₂, gdje je svim normiranim
kompatibilnim polarizacijama
 |tr(Q₁Q₂Q₃)| < 1/(2√2)−δ
za neku δ>0. Sva tri moda mogu se držati u kugli gdje je G>0.
Okoliš ima pozitivnu 6D mjeru, pa integralni trostruki bound
iz §1 mora imati strogi deficit: deficit je najmanje
 √6 δ/(2π)^(3/2) ∫_okoliš G(k₁)G(k₂)G(−k₁−k₂) dk₁dk₂ >0.
Kontradikcija jednakosti. Ne zahtijevamo da Qhat bude
kontinuirana kao matrica, jer se stroga ograda odnosi na
SVE kompatibilne polarizacije u tom otvorenom skupu.

Zaključak T_* < κK*³. Ovo je univerzalni strogi variational
razmak, ne samo stroga pointwise nejednakost na jednom polju.
Kompaktnost u §2 nužna je da bi se isključilo približavanje
jednakosti nizom polja.

## 4. Jači neponderirani kritični prag

η_+ I ≤ T_* (ZP)^(3/4).
Po b=P/(C²Z), C=I^(2/3)/Z, to daje
 b ≥ (η_+/T_*)^(4/3), pa
 η_+²/(54b) ≤ T_*^(4/3)η_+^(2/3)/54 ≤ T_*^(4/3)/54.
Uvedi Γ_tri,sharp=54/T_*^(4/3). Tada strogo
 Γ_tri,sharp > Γ*/κ^(4/3) ≥ Γ₁(4/3)^(2/3) > 635,77752211.
Ovdje Γ*=54K*^-4, Γ₁ je eksplicitna certificirana donja granica
iz CORE 0.45. Veličina striktne razlike nije izračunata.
Pošto iz punog NS (log Z)' ≤ CM/(ν² Γ_tri,sharp),
na hipotetskoj singularnoj evoluciji prethodna energijska
promjena varijable s, y=rC/ν², r=E−E*, daje
 liminf (1/s)∫₀ˢ y dσ ≥ Γ_tri,sharp.
Koristi se ista log Z bilanca i isti x donji bound, ne dodatna
cijena. Posebno je limsup y≤Γ*/κ^(4/3) dovoljan za nastavak,
čak i pri jednakosti s tim starijim trijadnim pragom.
Ne tvrdimo univerzalnu ogradu tog y niti nepostojanje ekstremala
pri novom višem pragu. Rezultat je dodatno suženje kritičnih uvjeta.

## 5. Odnos prema stvarnoj numerici

K5 ima izrazito nesaturirana signed determinantna i strain-shape
stanja u ranim rekordima. Periodički Fourier triplet bound
može se provjeravati zasebno, ali R³ variational strogi razmak
ne smije se umetati kao broj u periodičke prostorne prosjeke.
Kumulativni deficit, vremenske kompenzacije i full physical
RHS nasuprot Galerkin projekciji ostaju zasebna dinamička meta.
