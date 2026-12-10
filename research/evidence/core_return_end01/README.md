# CORE RETURN-END01 — kraj ponovnih pobuda

Nastavak kontrole iz [AXIS-DEFICIT01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48578450514). Vraćamo se istom periodičnom polju trostruke frekvencije, amplitudama iz VORTEX-AXIS01, viskoznosti ν=0,02 i intervalu koji je prethodno završavao u t=0,50. Povezane su četiri različite tvrdnje: numeričko vrijeme zadnjeg opaženog povratka, dovoljan invarijantni prag, teorijski rok za konačni Galerkinov model i otvorena procjena za cijeli prostor.

## Periodična ograda koja vrijedi na svim mrežama

U kutiji [0,2π]³ volumena V spektralna potpora leži u κℤ³, κ=3, bez konstantnog moda. Ta se podrešetka čuva pri konvoluciji, linearnim Fourierovim projekcijama i viskoznoj evoluciji. Zadržavamo E=||u||₂²/2, Z=||∇u||₂²/2, Q=||Δu||₂² i W=∫ω·Sω. Za ortogonalni Galerkinov odsječak vrijede E′=−2νZ i Z′=W−νQ. Neforsirana konačna ODE postoji globalno po energetskoj ogradi.

Pišemo u=Σuₖ exp(ik·x) s Parsevalovom normalizacijom ||u||₂²=VΣ|uₖ|². Cauchy–Schwarz daje ||u||∞ ≤ [S₄/(Vκ⁴)]^(1/2) √Q, gdje je S₄=Σ_{n∈ℤ³, n≠0}|n|⁻⁴. Egzaktno S₄<17. Na kocki ||n||∞≤32 zbrajamo gornje racionalne aproksimacije po vrijednosti |n|², uz zaokruživanje svakog doprinosa naviše. Izvan kocke ljuska ||n||∞=m ima 24m²+2 točaka i |n|≥m. Integralni test daje gornju ogradu repa 24/32+2/(3·32³). Zbroj obiju racionalnih ograda iznosi 325650969889/19200000000<17.

Zapis W=⟨Δu,(u·∇)u⟩ stoga daje

    |W| ≤ ||u||∞ ||∇u||₂ ||Δu||₂ ≤ ν Q √(Z/Z*),
    Z* = V κ⁴ ν²/34 = 0,2363772622… .

Na bilo kojem glatkom intervalu nakon Z<Z* slijedi Z′≤0 dok je Z ispod praga, pa povratak do praga nije moguć. H¹ je omeđen i daje nastavak. Na granici vrijedi ista invarijantnost primjenom Grönwallove nejednakosti na (Z/Z*−1)₊ uz lokalno ograničen Q. Budući da su i oštri i postupni M≥0, ostatak R=[W−M−νQ]₊ je nula u cijelom budućem razvoju ispod praga.

Postoji i egzaktan krajnji rok za ovu obitelj Galerkinovih sustava, neovisan o mreži. Vrijedi Z≥κ²E, pa E(t)≤E₀ exp(−2νκ²t). Ako je κ²E₀>Z*, uzmimo s=log(κ²E₀/Z*)/(2νκ²). Tada E(s)≤Z*/κ². Kad bi na cijelom [s,s+1/(2νκ²)] vrijedilo Z≥Z*, energetska bi bilanca na kraju dala E≤0, što je nespojivo sa Z≥Z*>0. Dakle strogi ulaz događa se prije ili do

    T*= [1+log(κ²E₀/Z*)]/(2νκ²) = 35,18790947… .

Ovdje je E₀=12,36 V. Isti se argument primjenjuje na glatku periodičnu PDE putanju koja doživi taj interval uz istu simetriju. Ni rok ni vremenski niz pojedine mreže ne dokazuju glatkost izvornog kontinuuma prije ulaza.

## Cijeli zbroj na zadanoj mreži

Neka je K najveći zadržani fizički valni broj, L=1+log₊(Z/Z₀) i J=∫ R²/(νQ L²). Za Q=0 uzima se nula. Iz M≥0 i L≥1 slijedi J≤34/(νVκ⁴) ∫ZQ. Z≤K²E i Q≤2K²Z daju ZQ≤2K⁴EZ. Identitet (E²)′=−4νEZ konačno daje

    J(∞) ≤ 17 K⁴ E₀²/(ν²Vκ⁴).

Ovo kontrolira sve povratke, uključujući eventualne propuštene uzorkovanjem, za svaki fiksni Galerkinov sustav. Faktor K⁴ raste pri profinjenju. Za prijelaz u kontinuum ostaje potrebna ograda stvarnog kumulativnog viška prije ulaza koja je uniformna u K.

## Što vrijedi na cijelom prostoru

Na ℝ³ iz Hölderove i homogene Soboljevljeve nejednakosti ||f||₆≤Cₛ||∇f||₂ dobivamo |W|≤||u||₃||∇u||₆||Δu||₂ ≤ C (EZ)^(1/4)Q, s C=√2 Cₛ^(3/2). Vektorska procjena slijedi primjenom skalarnog ulaganja na normu i identiteta ||∇²u||₂=||Δu||₂. Definiramo H=(ν/C)⁴. Strogi ulaz u EZ<H vrijedi kao trajan prag: tada Z′≤0, E′≤0 i H¹ ostaje omeđen. Pod hipotezom prvog konačnog sloma produkt EZ mora ostati iznad ili na H tijekom prethodnog glatkog razvoja. Integracija (E²)′=−4νEZ tada daje T≤E₀²/(4νH). To je vremensko ograničenje mogućeg ranog sloma. Klasični kontekst predstavlja Lerayeva eventualna regularnost, npr. [pregled](https://link.springer.com/article/10.1007/s00028-020-00645-3). Sama konačnost vremena kojeg imamo na raspolaganju ne daje konačnost J prije T.

## Zašto konačna energija i ponovljeno gašenje sama ne zaključuju dokaz

Za 0≤t<1, ν=1 definiramo τ=−log(1−t), v=(1−t)(1+sin(4τ)/2), Z=v^(−1/2), Q=Z³, a=(1+sin(4τ)/2−2cos(4τ))/2, W=(1+a)Z³ i M=0. Tada Z′=aZ³=W−Q. Uzmimo E=E_T+2∫ₜ¹Z s E_T dovoljno velikim i konačnim, pa vrijedi E′=−2Z. Z je između √(2/3)(1−t)^(−1/2) i √2(1−t)^(−1/2), tako da su ∫Z i ∫Q/Z² konačni. Vrijedi −3/4≤a≤7/4 i Z′≤(9/4)Z³−Q/2. Izbor E_T>max(4,√(3/2)(11/(4C))⁴) osigurava i Q≥2Z²/E, |W|≤C(EZ)^(1/4)Q te EZ>H.

U svakoj punoj fazi a mijenja predznak. Na cos(4τ)≤−1/2 vrijedi a≥3/4. Zato postoji beskonačno mnogo odvojenih epizoda pozitivnog viška prije t=1. Na tim intervalima integrand J zajedno s dt ima donju ogradu c exp(τ/2)/(1+τ)² dτ. Fiksna pozitivna duljina u svakoj periodi daje J=∞. Riječ je o glatkim skalarnim funkcijama bilance; niti je konstruirano prostorno polje niti je dokazana singularna NS putanja. Time je identificirana konkretna prepreka pokušaju da se sve epizode ograniče samo energetskim, enstrofijskim i trajanjem uvjetovanim skalarnim procjenama.

## Račun i opseg provjere

Evolucija koristi Fourierovu projekciju i nelinearni operator iz točno određene verzije VORTEX-AXIS01. Uvodi eksponencijalni prediktor–korektor drugog reda, smanjeni korak po CFL-u i periodičku simetriju u(x,t)=v(3x,3t). Navedene mreže 32³, 48³ i 72³ pripadaju pomoćnoj kutiji. Fizičko vrijeme, integrali i valni pragovi uvijek su skalirani natrag. Niskofrekvencijski rad mjeri se izravnom kontrakcijom s punom vrtložnošću, koja je jednaka zbroju po glavnim osima iz izvornog pokusa. Obje varijante M i kontrolni linearni smični tok provjereni su zasebno. Mreža i korak nisu intervalno validirana integracija. Vremena prelaska dobivena interpolacijom i uzorkovana razdoblja nisu egzaktna vremena NS događaja.

Core provjerava šest konačnih racionalnih implikacija i protumodela. Audit provjerava sve koeficijente certifikata i svaki red protumodela u racionalnoj aritmetici. Fourierov izvod, vremenska invarijantnost i zaključci za neprekinute vremenske intervale obrazloženi su gore.
