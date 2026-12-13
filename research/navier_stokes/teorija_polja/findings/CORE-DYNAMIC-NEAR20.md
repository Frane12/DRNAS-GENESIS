# CORE-DYNAMIC-NEAR19–20 — kritična amplituda, ponderirano napajanje i vremenska ograda
13.12.2026. Nastavak [NEAR18](CORE-DYNAMIC-NEAR18.md). Egzaktni identiteti i analitičke nejednakosti uz glatko rješenje; lokalni periodički Galerkin testovi, ne intervalni certifikat. Globalni R³ OPEN/UNKNOWN.

## Definicije i NEAR19
Neforsirani solenoidalni NS: u_t=N(u)−νAu, A=−Δ, N=−P_Leray div(u⊗u). Na R³ uz dovoljan raspad, ili na periodičkom T³ (numerika s prostornim prosjekom); E=||u||₂²/2. V=P_(|ξ|≥K/2), W=clip((|ξ|²−K²)/(3K²),0,1), B=<u,Vu>/2, H=<u,Wu>/2, q=H/B za B>0, g=(W−qV)u, T tangentni projektor iz NEAR18. q∈[0,1], D=ν<g,Au>/B≥6νK² Var_μ(W)≥0. J=Bq'=H'−qB'=<g,N>−BD. Za B=0 definirati ponderiranu stopu J=0, ne q'.

Za a=(I−V)u, b=Vu i u_α=a+αb (α>0) q, var i D su nepromijenjeni u početnom stanju. Kvadratnost N daje q'_α=α A_bb+A_ab+α⁻¹ A_aa−D, pri čemu A_ij=<g,N_ij>/B računamo na u, N_ab=N(a+b)−N(a)−N(b). Za skaliranje cijelog polja u_α=αu vrijedi q'_α=α A_0−D, A_0=<g,N(u)>/B. Ako A_0>0, α_crit=D/A_0, E_crit=E_0α_crit². To je točan trenutačni prag za fiksnu geometriju, ne univerzalni prag energije ni jamstvo kasnijeg znaka.

N32, ν=.005, dt=.01, T=.30, seed17, E0=1: A_0=.366852472470061, D=.011681223894892819, α_crit=.03184174776373118, E_crit=.0010138969006490794.
| E0 | q'(0) | q(.30) |
|---:|---:|---:|
| .000253474225162 | -.005840611947446 | .060766488127162 |
| .001013896900649 | -1.46e-18 | .062487985003825 |
| .004055587602596 | .011681223894893 | .066014358826407 |
| 1 | .355171248575168 | .211469035599337 |
| 4 | .722023721045229 | .401636248057067 |
Max rezidual rastava u pet N32 integracija 4.44e-16. Iz lokalnog loga near19_n32.log. Zasebna inicijalna kontrola s low-low donorom i visokim rezervoarom, q=.09375: pri B=1,.01,.0001,.000001 pozitivne stope .02936702723,.37382652231,3.81842147310,38.26437098099, obrnuti predznak faze daje -.04717952723,-.39163902231,-3.83623397310,-38.28218348099. J=Bq' teži 0 u ovom primjeru; ne opći dokaz uniformnog nestanka J pri proizvoljno promjenjivim poljima. Low-low donor ima potporu ispod K te mijenja B a ne H u početnom trenutku. Ovo su evaluacije početnog RHS-a, ne evolucije. Max defekt te kontrole 7.11e-15.
Cauchy: √B[q']_+≤√(2 Var(W))||T N||₂≤||T N||₂/√2. Young: [q']_+≤||T N||₂²/(12νK²B). Potonja ograda ostaje singularna u B→0.

## Energetsko-vremenski budžet
Na potpori V vrijedi |ξ|²≥K²(1+15W)/4 (provjera od K/2 do K, od K do 2K i iznad 2K). Zato −E'=ν||∇u||₂²≥νK² B(1+15q)/2. Integral ∫B(1+15q)dt≤2(E(0)−E(T))/(νK²). Mjera skupa vremena gdje B≥b>0 i q≥ρ je ≤2E0/[νK²b(1+15ρ)]. To ne isključuje kratke ili energetski male koncentracije.

## NEAR20: egzaktna komplementarna formulacija
M=I−W−q(I−V), g=(1−q)u−Mu. Simbol M ima potporu |ξ|<2K i 0≤M≤1, pa ||∇Mu||₂≤||∇u||₂. Budući da <u,N>=0 i Mu solenoidalno, integracija po dijelovima daje
J=−<Mu,N>−BD=−∫(u⊗u):∇(Mu) dx−BD.
Ne diferencira se M po vremenu: ovo je trenutačna kontrakcija, ne evolucija energije Mu. Za B=0 izabrani q∈[0,1] daje g=0, a izraz J=0.
Hölder: [J]_+≤|<Mu,N>|≤||u||₃²||∇Mu||₃. Bernstein (R³ ili T³, K≥1 u periodičkim jedinicama): ||∇Mu||₃≤C_B√K||∇u||₂. Homogeni Sobolev i interpolacija na R³, ili T³ uz nultu sredinu: ||u||₃²≤C_S||u||₂||∇u||₂. Stoga
[J]_+≤C√K||u||₂||∇u||₂²,
K^(-1/2) ∫₀ᵀ B[q']_+ dt ≤ C√(2E0)(E0−E(T))/ν ≤ √2 C E0^(3/2)/ν.
Konstante ne ovise o K,T,B, ali mogu ovisiti o konvenciji normi/domene. Na T³ s nenultom sredinom treba oduzeti sredinu ili zasebno kontrolirati dodatni član. Nije uniformna ograda neponderiranog integrala, niti kriterij nastavka; faktor √K ostaje.

## NEAR20 numerička provjera
Iz [reprodukcijskog koda](../evidence/CORE-DYNAMIC-NEAR20/near20_test.py) i dva lokalna JSON izlaza. T³ 2π, normaliziran prostorni prosjek, strict 2/3 dealiased projected RK4, dt=.01, T=.30, 24³ i 32³, seed17; isto početno polje u pet varijanti: weak (α=.1), base (α=1), strong (α=2), reverse (−u), viscous (ν=.04 umjesto .005). 10 integracija ×31 vremenskih snimki ×3 skale K=2,4,8 =930 povezanih dijagnostika, ne neovisnih pokusa. Trapezna kvadratura. Max komplementarni rezidual 3.813247460848768e-15, max kontrakcijski rezidual 1.7763568394002505e-15, min Hölder slack .0033728617243771984, min diskretni Bernstein slack .026056705996441807, min BD 1.9246532412439833e-35. Max apsolutni rezidual integralne energijske bilance 1.580934422337754e-5. Max opaženi omjer |<g,N>|/(√K||u||₂||∇u||₂²)=.005235317896599536, nije dokaz univerzalne konstante. Broj 930/930 odnosi se na uzorkovane točkaste ograde, ne intervale između uzoraka.
Kumulativno pozitivno ponderirano napajanje Jpos=∫[J]_+ dt:
| N | case | K2 | K4 | K8 |
|---:|---|---:|---:|---:|
|24|weak|2.60283549677e-5|7.26552026577e-5|1.24043959872e-9|
|24|base|.0522279850888|.108999636760|1.18200499326e-5|
|24|strong|.337662653972|.626499375592|5.72618537883e-5|
|24|reverse|0|0|3.13110918206e-6|
|24|viscous|.00960979277417|.0575366371513|4.0115172739e-6|
|32|weak|2.59570776559e-5|7.49193613621e-5|1.71072495409e-7|
|32|base|.0496891867887|.144694624847|.00230609853854|
|32|strong|.320269792996|1.31153291245|.0444524401043|
|32|reverse|0|.000189519801763|.000941656508982|
|32|viscous|.00901505730203|.0685550950711|.000901255178859|

Na K4, base N32/N24 Jpos≈1.33; strong ≈2.09. Na K8 base ≈195, strong ≈776. Spektralni rez značajno utječe na rezultate: ne zaključivati da je opaženi pad Jpos prema K8 univerzalan ili konvergiran. Isti dt na obje mreže; nema neovisnog vremenskog rafiniranja. Opaženo smanjenje pri obratu faze je za ovo početno polje i ovaj prozor; ne opći zakon. Hölder/Bernstein ograde su široke.

Lokalne izvorne datoteke SHA256: near20_test.py 6bb5166b24b885c29cfd45c273feb7557b4cb1d2f89fc16690b732694b6ccc4a; near20_n24.json 61c9f6d39959d42446f21708cfb538fd49611f7c75aa755ef57245becea8896a; near20_n32.json 72340b40ce70d39a4fd45b6c680262d5cf2b6454f7ef645ac2029d9d83ac70ea; near19_n32.log e2a60c56164a6c8ef215b40563069c8214e6135bb209a42a76cfcd4f00da7360; near19_test.py df24766e9ab4729bdc49078fa2caea4c7c3db558b4270b1610c5e16d5c294ff0. U ovom zapisu sažetak je transkribiran iz lokalnih izlaza; nije nova integracija. Kod koristi izlaznu mapu /mnt/data.

## Sljedeći korak
Tražiti oštriji potpisani komutatorski/triadni budžet koji kompenzira √K, ne postavljati to kao pretpostavljeni zakon. Testirati N48/64/96 s nezavisnim dt, više K ispod sigurnog reza, neovisna polja i unaprijed napunjene repove; mjeriti rezidual punog PDE. Zasebno povezati s kriterijem nastavka na R³. Nema novog native Core/SAT ili NHC certifikata u ovom zapisu, nema promjene glavnog PDF-a ni solver koda.
