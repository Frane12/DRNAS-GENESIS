# DRNAS · Objedinjena teorija polja fluida

## Deformacija, razmjena, viskozno prigušenje i obnova

Istraživačka revizija od 10. prosinca 2026. za Franu Drnasa. Cilj je povezati numerički opažene mehanizme s unaprijed dokazivom ogradom rasta na istoj proizvoljnoj Navier–Stokesovoj putanji.

**Glavni smjer.** Pratimo kako polje deformacije isteže vrtložnost, kako kompresija zaoštrava njen prostorni vrh, kako viskoznost reagira na zakrivljenost i kako okolno polje ponovno obnavlja pobudu. Za svaki ciklus mjerimo ukupno pojačanje. Zatim tražimo ogradu zbroja tih pojačanja kroz sve cikluse.

U ovoj reviziji objedinjeni su nacrt teorije polja, prostorne i spektralne bilance, materijalne osi, lokalna vrtložna pobuda, zakrivljenost maksimuma, obnova i eksperimentalna mreža Corea. Ponovno su izračunata četiri nova arhiva domenskih pokusa s ukupno 52 snimke. Provjereni su njihovi SHA-256 sažeci i ZIP CRC. Uključeni su prethodni izravni račun četiriju polja 256³ i nova provjera iste grane lokalnog maksimuma.

**Tri rezultata određuju nastavak.** Prvi globalni pad enstrofije može se preklopiti s rastom najjačih čestica. Kod manjeg viskoziteta kasnija obnova može prijeći prethodni ukupni rekord. Na provjerenom vrhu kompresija pojačava zakrivljenost, a viskozna difuzija naposljetku nadvlada pozitivno istezanje. [1–4]

**Nova matematička dopuna.** Iz jednadžbe zakrivljenosti izvedena je uvjetna ograda ukupnog pojačanja tijekom jedne glatke epizode. Ona dopušta postupno približavanje ravnoteži. Time obuhvaća i Gaussovu kontrolu koja pragu prilazi asimptotski. Za cjelovitu regularnost treba dodatno kontrolirati obnovu, promjene maksimuma i sve relevantne skale.

Globalna regularnost u ℝ³ ostaje otvorena. Numerička većina rezultata odnosi se na periodičnu kocku, konačne mreže i ograničene vremenske prozore. Lokalna lema u ovoj reviziji ima prikazane pretpostavke i analitički izvod. Vanjska neovisna matematička recenzija još je potrebna.

<!--page-->

# Jedinstven matematički opis

Za glatko, neforsirano, nestlačivo polje s konstantnom ν > 0 koristimo brzinu u, tlak p po jedinici gustoće, vrtložnost ω = curl u i materijalni derivat Dₜ = ∂ₜ + u·∇. A = ∇u, S = (A + Aᵀ)/2, Ω = (A − Aᵀ)/2 i Hₚ = ∇²p.

$$D_tu=-\nabla p+\nu\Delta u,\qquad \nabla\cdot u=0,\qquad -\Delta p=\mathrm{tr}(A^2)$$

$$D_tS=-S^2-\Omega^2-H_p+\nu\Delta S,\qquad D_t\omega=S\omega+\nu\Delta\omega$$

Materijalna deformacija Fₘ = ∂x/∂a zadovoljava Ḟₘ = AFₘ i det Fₘ = 1. Normalizirani tenzor Bₘ = FₘFₘᵀ/tr(FₘFₘᵀ) opisuje oblik iste skupine čestica. Njegova evolucija glasi DₜBₘ = ABₘ + BₘAᵀ − 2(S:Bₘ)Bₘ. Smjer vrtložnosti dodatno se mijenja difuzijom, pa zahtijeva zasebno praćenje. [5, 6]

Za w = |ω| > 0, ξ = ω/w, f = log(w/w_ref) i α = ξᵀSξ definiramo Γ = α − ν|∇ξ|². Referentni w_ref je proizvoljna fiksna pozitivna veličina iste dimenzije.

$$D_tf=\Gamma+\nu\Delta f+\nu|\nabla f|^2$$

Na glatkoj grani prostornog maksimuma x*(t) vrijedi ∇f = 0. Uz K = −Δf ≥ 0, stopa rasta maksimuma postaje

$$\frac{d}{dt}\log w(x_*(t),t)=\Gamma-\nu K$$

Ova formula povezuje pobudu, promjenu smjera i zaoštravanje amplitude. Efektivna duljina K⁻¹ᐟ² opisuje zakrivljenost vrha. Geometrijski radijus cijelog vrtloga zahtijeva dodatnu definiciju.

Tlak ulazi kroz evoluciju S i smjera istezanja. Hessian tlaka, Hessian log-amplitude i materijalni tenzor oblika imaju različite uloge. U zapisima koristimo oznake Hₚ, H_f i Bₘ kako bi se njihove bilance mogle provjeriti.

Kod Galerkinove simulacije Γ dobiva dodatak od projekcije nelinearnog člana. Za evoluciju K potrebne su i prostorne derivacije tog dodatka. Mali globalni ostatak sam po sebi ostavlja otvoren lokalni ostatak i njegove derivacije.

<!--page-->

# Rad i prijenos moraju zatvarati bilance

Za E = ½∫|u|², Z = ½∫|ω|², Q = ∫|∇ω|² i P = ∫ω·Sω, uz dovoljno opadanje na ℝ³ ili periodičnost, vrijedi

$$E'=-2\nu Z,\qquad Z'=P-\nu Q$$

Odatle slijedi ∫₀ᵀ Z dt ≤ E(0)/(2ν). Rast sve viših i kraćih vrhova ostaje spojiv s tom integralnom ogradom. Za dokaz nastavka potrebno je povezati energetsku ogradu s kritičnom koncentracijom ili s jačom vremenskom kontrolom. [7]

## Temeljna jednadžba geometrijske evolucije polja (FIELD-GEOMETRIC-TURNOVER01)

Za glatki neforsirani nestlačivi tok na ℝ³ ili periodičnoj domeni, s pozitivnima E i Z, definiramo efektivnu spektralnu duljinu ℓ_g = √(E/Z) i q_g = Z/E = ℓ_g⁻². Oznaka q_g razlikuje se od lokalnog omjera q = νK/Γ na grani maksimuma. ℓ_g nije izravno izmjeren radijus pojedinog vrtloga.

Iz E′ = −2νZ i Z′ = P−νQ slijedi egzaktno

$q_g'=\frac{P}{E}-2\nu\left(\frac{Q}{2E}-q_g^2\right),\qquad \frac{\ell_g'}{\ell_g}=-\nu q_g-\frac{Z'}{2Z}.$

Uz energetsku spektralnu vjerojatnosnu mjeru dμ = |û|² dξ/(2E) (ili odgovarajući diskretni zbroj na torusu), q_g je sredina |ξ|², a

$V_g=\frac{Q}{2E}-q_g^2=\operatorname{Var}_{\mu}(|\xi|^2)\geq0.$

Stoga je egzaktni trenutni prag

$P_{\mathrm{krit},g}=2\nu E V_g=\nu(Q-2Z^2/E).$

P > P_krit,g znači kontrakciju efektivne skale; jednakost znači stacionarnost, a P < P_krit,g znači širenje efektivne skale. Stacionarnost sama ne jamči promjenu predznaka. Na stacionarnoj enstrofiji Z′=0 dobivamo q_g′=2νq_g²>0; na stacionarnoj geometrijskoj skali q_g′=0 dobivamo Z′=−2νZ²/E<0. Preokreti se zato ne smiju poistovjetiti.

Energetski sat χ=1−E(t)/E(0) zadovoljava χ′=2νZ/E(0). Na svakom intervalu pozitivne energije vrijedi

$2\nu\int_s^t q_g(\tau)\,d\tau=\log\frac{E(s)}{E(t)}.$

Pad E sam ne jamči rast ℓ_g: kontrola s jednim Fourierovim valnim brojem ima opadajuću E i konstantnu q_g. Navedena integralna jednakost ne daje uniformnu točkastu ogradu q_g niti dokaz globalne regularnosti.

### Numerički pilot i ponovna pobuda

Prema zabilježenom pilotu FIELD-GEOMETRIC-TURNOVER01 [17], na posebnoj egzaktnoj invarijantnoj periodičkoj obitelji iz #346, uparene Fourierove truncacije |n|≤12 i |n|≤24 s vremenskim profinjenjem dale su:

| ν | Prvi vrh Z | Prvi minimum ℓ_g | Kašnjenje | Minimum ℓ_g |
|---|---:|---:|---:|---:|
| 0,04 | 1,555762 | 3,433363 | 1,877601 | 0,389394 |
| 0,02 | 2,138204 | 3,752826 | 1,614623 | 0,259610 |
| 0,01 | 2,653056 | 3,808308 | 1,155251 | 0,203460 |

Na intervalu [0,30] zabilježeni su dodatni lokalni maksimumi q_g pri ν=0,02 i ν=0,01. To je dokaz mogućnosti ponovljene geometrijske pobude u kontrolnoj obitelji, a ne univerzalan zakon kašnjenja. Brojke su preuzete iz istraživačkog dnevnika; ovom izmjenom nisu ponovno izvršene. Native Core i puna nesimetrična 3D validacija ostaju otvoreni.

**Nastavak:** iz arhiviranih punih 3D putanja izračunati E,Z,Q,P,V_g i potpisanu rezervu P−P_krit,g u istoj normalizaciji, usporediti oba preokreta i svaku obnovu, provjeriti energetski i enstrofijski rezidual, rep spektra te prostorno i vremensko profinjenje. U lokalnim regijama zadržati granične tokove i ne pretpostaviti V_g≥0 bez zasebnog dokaza. Cilj je apriorna kontrola ukupne kontrakcije i kritične koncentracije na istoj proizvoljnoj putanji; globalna regularnost ostaje otvorena.

## Lokalno-globalni most geometrijske evolucije (FIELD-LOCAL02)

Za stacionarnu glatku nenegativnu prostornu particiju jedinice Σφ_i=1, e=|u|²/2, z=|ω|²/2, E_i=∫φ_i e, Z_i=∫φ_i z, q_i=Z_i/E_i (E_i>0), glatki neforsirani nestlačivi NS tok daje

$E_i'=\int(e+p)u\cdot\nabla\phi_i+\nu\int e\Delta\phi_i-\nu\int\phi_i|\nabla u|^2,$
$Z_i'=\int zu\cdot\nabla\phi_i+\nu\int z\Delta\phi_i+\int\phi_i\omega\cdot S\omega-\nu\int\phi_i|\nabla\omega|^2.$

Odatle q_i'=(Z_i'−q_i E_i')/E_i. Lokalni doprinos tlaka je −q_i∫pu·∇φ_i/E_i, iako se radovi tlaka poništavaju u ukupnoj energetskoj bilanci. Lokalna viskozna razlika ne mora naslijediti globalnu nenegativnost spektralne varijance. Za Galerkinov račun dodaju se izravno izračunati reziduali jednadžbe brzine i vrtložnosti.

Uz a_i=E_i/E, egzaktni most glasi

$q_g=\sum_i a_i q_i,\qquad q_g'=\sum_i a_i q_i'+\sum_i a_i'(q_i-q_g).$

Drugi član mjeri promjenu energetske težine regija, ne samostalni izvor energije; jednakost je neovisna o izboru particije, pojedinačni doprinosi nisu. Globalni oporavak ne povlači lokalni oporavak svih regija. Za svako glatko rješenje također vrijedi

$\sum_i a_i(q_i')_+ = q_g' - \sum_i a_i'(q_i-q_g)+\sum_i a_i(q_i')_-.$

Dakle potpisana globalna stopa ne daje apriornu ogradu ukupnih pozitivnih lokalnih stopa bez dodatne kontrole negativnih stopa i preraspodjele.

**Numerički pilot:** stvarno izvedene tri pune periodičke 3D dealiased Fourier-Galerkin RK4 putanje N=24,32,48, ν=0,02, Δt=0,02, T=8, isti ulaz kao FIELD-NS3D01. Osam preklopljenih težina φ_s=∏_{d=1}^3(1+0,8 s_d cos x_d)/2, s_d=±1; uzorkovanje Δt_sample=0,1. Zbog simetrije ulaza postoje dvije skupine od po četiri regije, ne osam nezavisnih vrtloga. Vremena prvih maksimuma q_i iz linearne interpolacije q_i':

| N | Rana skupina | Globalni vrh q_g | Kasna skupina |
|---:|---:|---:|---:|
| 24 | 6,207596 | 6,434458 | 6,649994 |
| 32 | 6,209819 | 6,438206 | 6,653725 |
| 48 | 6,210883 | 6,438955 | 6,654286 |

Pri N=48 i t=6,5: q_g'=-0,00873767, lokalni q_i' od −0,03901415 do +0,02387583. Doprinos unutar regija −0,00850154; preraspodjela −0,00023613. U sva tri pokusa 328 od 648 parova regija/vrijeme imaju E_i'<0, Z_i'<0 i q_i'>0; dva uzorkovana vremena imaju q_g'<0 i barem jedan q_i'>0. Na 48³ najveći trenutni rezidual rekonstruirane bilance E_i 6,7e−17, Z_i 4,0e−16, q_i 4,2e−14 (uz projekcijske reziduale); maksimalni projekcijski doprinos q_i' 3,60e−5; najveći rep Q za |k|≥N/4 je 0,8573% (32³: 7,8978%). Suma tlačnih dotoka po particiji ≤9,5e−20. Ovo su diskretne provjere jedne putanje i jedne particije, ne neovisna provjera Poissonove jednadžbe, vremensko profinjenje ili dokaz globalne regularnosti.

Sljedeći korak: razbiti preostale simetrije neovisnim početnim poljima, provjeriti istu dijagnostiku s prepolovljenim vremenskim korakom i finijom mrežom; usporediti različite prostorne particije i materijalne težine. Razviti apriornu kontrolu ukupnog pozitivnog lokalnog rasta i njegovu vezu s kritičnom koncentracijom; ne poistovjećivati q_i s lokalnom zakrivljenošću maksimuma. Native Core nije izvršen.

Za materijalni volumen Vᵢ, srednju brzinu cᵢ, unutarnju kinetičku energiju eᵢ = ½∫Vᵢ|u−cᵢ|² i naprezanje σ = −pI + 2νS vrijedi

$$e_i'=\int_{\partial V_i}(u-c_i)\cdot\sigma n\,dA-2\nu\int_{V_i}|S|^2\,dx$$

Susjedna regija može dovesti rad i povećati eᵢ dok ukupna energija opada. Na zajedničkoj plohi radovi u okvirima različitih srednjih brzina uključuju i pretvorbu između gibanja središta i unutarnjeg gibanja. Za glatke težine dodaju se promjena oznake Dₜχᵢ i projekcijski član numeričkog polja. Referenca tlaka utječe na pojedine otvorene plohe, dok ukupni rad zatvorene materijalne granice ima odgovarajuću invarijantnost.

Za oštru particiju Fourierovih pojaseva, Tᵢⱼ = −⟨uᵢ,(u·∇)uⱼ⟩ ima svojstvo Tᵢⱼ = −Tⱼᵢ. Na frekvencijskom rezu K energija visokih modova H_K zadovoljava Ḣ_K = Π_K − νD_K. Različiti ugniježđeni rezovi mjere tok kroz različite granice skala. Njihovo zbrajanje višestruko broji iste doprinose. [1, 8]

**Što Core sada može koristiti.** Eksperimentalna mreža regija već razlikuje vanjski dotok, disipaciju, regionalnu energiju i potpisani prijenos. Njene konačne linearne potvrde provjeravaju algebru zadanih bilanci. Veza svakog brida te mreže s izmjerenim prostornim radom, tlakom i projekcijskim ostatkom zahtijeva vlastitu provjeru. [9]

Najnoviji Coreov izlaz za kovarijantno naprezanje τ ≥ 0 potvrđuje konačne ograde potpisanog toka Π = −τ:S. Općenito vrijedi −λmax(S) tr τ ≤ Π ≤ −λmin(S) tr τ. Protuprimjeri oba predznaka pokazuju potrebu za praćenjem relativne orijentacije. Otvorena ostaje prostorno-vremenska ograda umnoška tr τ i najveće apsolutne svojstvene vrijednosti S. [16]

Za svaki rezultat zato pohranjujemo domenu, viskoznost, normalizaciju, početno polje, mrežu, vremenski korak, interval i identitet artefakta. Usporedba različitih putanja služi provjeri osjetljivosti. Mehanistička atribucija koristi zajedničke vremenske i prostorne uzorke.

<!--page-->

# Što pokazuju obnovljeni podaci

Na 256³ pri ν = 0,08 ukupna enstrofija prelazi u pad oko t = 0,758790. Materijalno praćenje početnih 16 779 najjačih točaka od t = 0,758 do 0,760 daje pozitivan prirast. Čestice s porastom amplitude nose 85,96 % početne enstrofije te skupine. Interpolacija petog reda i izravna bilanca slažu se u prirastu do 10⁻⁸ apsolutno. Linearna interpolacija u tom prozoru mijenja predznak procjene. [2]

Za R = 2η i najjačih 0,1 % trenutačnih mrežnih točaka, ponderirano enstrofijom, slijedi

| Vrijeme | Blisko istezanje | Udaljeno istezanje | Difuzija amplitude | Smjerno prigušenje | Neto |
|---|---|---|---|---|---|
| 0,759 | +0,0106 | +1,7672 | −1,4792 | −0,0294 | +0,2692 |
| 0,850 | +0,0229 | +1,6455 | −1,9015 | −0,0260 | −0,2591 |

Razdjel ovisi o radijusu kugle i obuhvaća i različite dijelove istog vrtloga. Za identifikaciju drugog vrtloga potrebne su njegove materijalne oznake. Pozitivni bliski doprinos u toj skupini potvrđuje potrebu za punom bilansom difuzije i istezanja. [2, 10]

U četiri novoprovjerena domenska arhiva pri t = 0,6 definiramo W = |∇(Bₘ−I/3)|². Gornjih 10 % materijalnih uzoraka prema W sadrži sljedeći udio uzorkovane disipacije 2ν|S|².

| Mreža fluida | Mreža čestica | ν i obitelj | Udio disipacije | Korelacija W i disipacije |
|---|---|---|---|---|
| 32³ | 12³ | 0,04 referentna | 26,77 % | 0,361 |
| 32³ | 24³ | 0,04 referentna | 27,09 % | 0,338 |
| 48³ | 24³ | 0,04 referentna | 28,07 % | 0,366 |
| 48³ | 24³ | 0,02 perturbirana | 29,12 % | 0,366 |

Korelaciju zadržavamo kao eksperimentalni trag. Noviji račun derivacije istog geometrijskog polja pokazuje značajan diskretni defekt već oko t = 0,6. Dinamička atribucija zahtijeva poboljšanu dijagnostiku. Procjena gradijenta na materijalnoj mreži i palinstrofijski rep ostaju ograničenja. Pri 48³ rep iznosi 7,89 % u referentnoj i 17,89 % u perturbiranoj konfiguraciji. Promjena ν i obitelji u zadnjem retku zahtijeva zasebne kontrole prije pripisivanja uzroka. [11]

<!--page-->

# Popravak geometrijske dijagnostike

Novi FIELD-GRADIENT-BUDGET03 završio je tijekom ove revizije. Pročitani su sva tri izlazna budget.json s po 31 vremenskim uzorkom, provjeren ZIP CRC i definicija pokazatelja u izvornom kodu. Omjer norme greške diskretnog pravila deriviranja i norme izravno izračunate derivacije doseže 0,71–0,76 pri t = 0,6 te 2,77–3,09 pri t = 1,5. Medijan najveće udaljenosti početno susjednih materijalnih točaka raste s 0,262 na približno 2,70–2,85. [14]

Determinanta Fₘ pritom ostaje vrlo blizu jedinici. Očuvanje volumena tako može biti numerički uredno istodobno s gubitkom prostorne točnosti deriviranja na rastegnutoj mreži. Velike kasne vrijednosti gradijenta oblika i njegove tlačne akceleracije zahtijevaju ponovnu provjeru.

**Pripremljena zamjenska metoda.** Uz Bₘ po istoj čestici izravno razvijamo Gₖ = ∂ₖBₘ. Za L_B(A) = AB + BAᵀ − 2(S:B)B vrijedi

$$D_tG_k=L_B(\partial_k A)+A G_k+G_kA^T-2(S:G_k)B-2(S:B)G_k-\sum_l A_{lk}G_l$$

Ulaz ∂ₖA računa se iz Fourierovih derivacija brzine na Eulerovoj mreži, a zatim interpolira na česticu. To izbjegava izvođenje gradijenta iz sve udaljenijih materijalnih susjeda. I dalje ostaju provjere Eulerove rezolucije, interpolacije i vremenskog koraka.

Implementiran je modul material_gradient.py s ovom jednadžbom. Provjera na točnom viskoznom smicanju koristi tri viskoznosti i dva vremenska koraka do t = 1,5. Najveća pogreška gradijenta je 1,66 × 10⁻¹⁰ pri koraku 0,02. Prepolovljenje koraka smanjuje je približno 16 puta. Prošla je i kontrola točke s nultom disipacijom i pozitivnim gradijentom oblika.

Modul je spreman za upareni pilot s postojećom konačnom razlikom na istoj NS putanji. Taj puni NS pilot i profinjenje Eulerove mreže preostaju. Do tada je nova metoda provjerena na egzaktnom kontrolnom toku.

<!--page-->

# Zakrivljenost daje lokalni mehanizam

Na glatkoj grani maksimuma neka je B = −H_f ≥ 0, K = tr B > 0, κ = tr(B²)/K² i c = −S:B/K. Vrijedi 1/3 ≤ κ ≤ 1. Skalar c mjeri kompresiju ponderiranu zakrivljenošću. Uz ostatak ℛ dobivamo

$$K'=2cK-2\nu\kappa K^2+\mathcal{R}$$

$$\mathcal{R}=-\nu\Delta^2 f-\Delta\Gamma-(x_*'-u)\cdot\nabla\Delta f$$

Prvi član može zaoštriti vrh, drugi doprinos dolazi iz difuzije log-amplitude, a ostatak uključuje prostorne promjene pobude i seljenje maksimuma. Izvođenje zadržava komutator materijalnog derivata i Laplaceova operatora. Za numeričku putanju Γ se zamjenjuje punom Γ s projekcijskim dodatkom.

| Vrijeme | Γ | K | κ | νK/Γ | Stopa Γ−νK |
|---|---|---|---|---|---|
| 0,758 | 1,82386 | 19,0642 | 0,94204 | 0,83622 | +0,29872 |
| 0,759 | 1,82430 | 19,1262 | 0,94217 | 0,83873 | +0,29420 |
| 0,850 | 1,91758 | 26,4637 | 0,95144 | 1,10404 | −0,19951 |

Tablica ponavlja lokalno profinjene maksimume iz CURVATURE02. U tim podacima najveća svojstvena vrijednost B nosi 97,0–97,5 % njegova traga. Vrh je izrazito anizotropan. U kasnoj snimci najveći kompresijski doprinos iznosi oko +190,48, dok druga dva zajedno daju oko −2,40. Vrijednosti opisuju konkretne maksimume jedne obitelji. [3, 4]

Novi izravni Fourierov račun prati jednu obližnju granu kroz t = 0,758, 0,759 i 0,760. Gradijent log-amplitude nakon profinjenja manji je od 4,8 × 10⁻¹², a Hessian negativno definitan. Središnja procjena pri t = 0,759 daje Γ′/Γ ≈ 0,248888 i K′ ≈ 62,203205, u usporedbi s prethodno rekonstruiranih 62,202150. Projekcijski dodatak lokalnoj stopi u te tri točke manji je od 6,5 × 10⁻¹⁴. Kombiniranjem s ostatkom CURVATURE02 dobiva se procjena Θ ≈ 2,448934. To je kratka lokalna provjera. Derivacije projekcijskog dodatka i postojanost kroz kasniju obnovu još zahtijevaju dodatne podatke.

Najnoviji analitički nastavak izvodi Γ′ iz punog Hessiana tlaka, rotacije smjera, difuzije i migracije maksimuma. Materijalni derivat Γ i derivat duž maksimuma povezuje dodatak (x*′−u)·∇Γ. Usporedba tih članova s izravnim vremenskim računom čini sljedeću provjeru zatvaranja bilance. [15]

Za Γ > 0 definiramo q = νK/Γ. Vrijednost q < 1 znači pozitivan trenutni rast, q = 1 ravnotežu, a q > 1 pad na promatranoj grani. Za Γ ≤ 0 maksimum već ima nepozitivnu stopu. Promjena grane maksimuma zahtijeva eksplicitno evidentiranje.

<!--page-->

# Nova uvjetna ograda ukupnog pojačanja

Na intervalu I = [a,b] iste glatke grane maksimuma pretpostavimo K > 0, Γ > 0 i 0 < q ≤ 1. Uvedimo

$$\Theta=2c+\frac{\mathcal{R}}{K}-\frac{\Gamma'}{\Gamma}-2\kappa\Gamma$$

Iz prethodne jednadžbe slijedi točan identitet

$$\frac{d}{dt}\log q=\Theta+2\kappa\Gamma(1-q)$$

Neka je κ₀ > 0 dokazana donja ograda za κ na cijelom intervalu. U tri dimenzije uvijek možemo uzeti κ₀ = 1/3. Budući da je lokalna stopa L = Γ(1−q) ≥ 0, dobivamo 2κ₀L ≤ d(log q)/dt + Θ₋, gdje je Θ₋ = max(−Θ,0). Integriranjem slijedi

$$\log\frac{w(b)}{w(a)}\leq\frac{1}{2\kappa_0}\left[\log\frac{q(b)}{q(a)}+\int_a^b\Theta_-\,dt\right]$$

Pošto je q(b) ≤ 1, gornja ograda može se dalje zamijeniti izrazom [log(1/q(a)) + ∫Θ₋dt]/(2κ₀). Vrijedi i za limes epizode kada postoje odgovarajući integrali. Ne zahtijeva se vremenska derivacija κ.

**Fizikalno značenje.** Početni nesrazmjer pobude i difuzije određuje raspoloživ rast, a negativni dio Θ mjeri koliko se taj rast može produžiti promjenom kompresije, ostatka ili same pobude. Ograda dopušta postupno zasićenje amplitude.

**Egzaktna kontrola.** Gaussova jezgra u propisanom stalnom afinnom istezanju a ima κ = 1/2, Θ = 0 i q′ = a q(1−q). Ako q(0) < 1, q se približava jedinici, a ukupno log-pojačanje iznosi log(1/q(0)). Za q(0) = 0,1 ograničeno je na log 10 ≈ 2,302585. Taj afinni tok ima neograničenu ukupnu energiju i služi provjeri lokalne jednadžbe.

Analitički izvod popraćen je sa 180 egzaktnih racionalnih provjera i numeričkom provjerom zatvorenog Gaussova izraza. Skalarna kontrola sa 100 ponovljenih obnova daje 100 log 2 ≈ 69,31. Time je izložena preostala obveza ograničavanja ukupne cijene svih epizoda. Globalna NS tvrdnja još zahtijeva kontrolu tih obnova, slučajeva K = 0 i trenutaka u kojima se glatka grana gubi.

<!--page-->

# Što smo ispravili u smjeru istraživanja

| Dosadašnja pretpostavka | Formulacija koju podržavaju provjere |
|---|---|
| Prvi preokret završava opasni rast | Obuhvatiti obnovu i sve kasnije rekorde. Na 128³ pri ν = 0,02 završni Z je 10,92 % iznad prvog vrha. |
| Svaka jezgra sama stvara kočenje | Blisko istezanje može biti pozitivno. Mjeriti cijelu neto bilancu. |
| Smjerno prigušenje uvijek apsorbira istezanje | Egzaktno lokalno početno polje dopušta ∇ξ = 0 i α > 0. Difuzija amplitude ostaje nužna. |
| Prostorna neusklađenost jamči donju ogradu disipacije | Postoji točno smicanje s pozitivnim gradijentom materijalnog oblika i nultim S u točki. Provjeravati raspodjelu i integralne odnose. |
| Poravnanje se mora uvijek prekinuti | Simetrijske kontrole dopuštaju trajno poravnanje na pojedinim česticama. Kontrolirati potporu i intenzitet zajedno. |
| Konačna energija određuje sve vrhove | Energija daje vremenski integral Z. Kritična koncentracija zahtijeva dodatnu ogradu. |
| Prag mora biti prijeđen u konačnom vremenu | Ograničeni kumulativni rast dopušta asimptotsko približavanje pragu. |
| Analogija s domenama ili gravitacijom određuje silu | Koristiti analogije za izbor geometrijskih mjerenja. Dinamičke članove izvoditi iz NS jednadžbi. |

Za pozitivan dio lokalne reakcije treba također zadržati prostornu difuziju. Točan viskozni smični tok može lokalno povećavati amplitudu vrtložnosti i kad je istezanje nula. Indikator reakcije sam zato ne rekonstruira materijalni rast. [2, 5]

Ovo su izmjene radnih hipoteza. Provjerene energetske i kinematičke jednakosti ostaju temelj računanja. Istraživački prioritet je pronaći vezu između ponovnog napajanja i kumulativne cijene koja se može ograničiti iz početnih podataka i pozitivne viskoznosti.

<!--page-->

# Most prema nastavku regularnosti

Odaberi fiksan R > 0 i glatki prosjek kugli s radijusima između R i 2R. Udaljeno istezanje je S_daleko = sym ∇(φ_R*u). Cauchy–Schwarz i energija daju

$$\|S_{\mathrm{daleko}}\|_\infty\leq C R^{-5/2}\sqrt{2E(0)}$$

Na konačnom vremenu i fiksnom radijusu taj dio ima kontroliran integral. Ako se R mijenja prema nuli, potrebno je zasebno kontrolirati integral R(t)⁻⁵ᐟ². Za standardni oštri kuglasti razdjel numerika koristi poznati Fourierov množitelj. Analitička ograda iz energije ovdje koristi glatki prosjek kugli. [10]

Neka je M(t) = max_x |ω(x,t)|. Za dovoljno glatka opadajuća polja, gornja Dini derivacija log M kontrolirana je najvećom lokalnom stopom na trenutačnom skupu maksimuma. Dovoljan cilj je apriorno ograditi

$$\int_0^T\sup_{|\omega|=M(t)}[\alpha_{\mathrm{blisko}}-\nu|\nabla\xi|^2-\nu K]_+\,dt$$

Tada je M omeđen i vrijedi Z′ ≤ 2MZ. Gronwallova ograda daje H¹ kontrolu i standardni nastavak glatkog rješenja. Potrebna ograda mora ovisiti o dopuštenim početnim podacima, ν i konačnom T, uz kontrolu koja ostaje valjana do hipotetskog prvog singularnog vremena. [7, 12]

**Gdje je otvoreni korak.** Lokalna ograda pojačanja daje oblik cijene jedne epizode. Treba dokazati konačnost zbroja tih cijena, zajedno s granama koje postaju dominantne, degeneriranim vrhovima i prostorom izvan praćenih jezgri. Pad u jednoj regiji može istodobno hraniti drugu.

BOUND14 ostaje paralelni analitički pristup kroz ponderiranu rekordnu okupaciju i pamćenje prijašnjeg napajanja. Novi funkcionali lokalnog maksimuma zahtijevaju izričitu vezu s tamošnjim Y, Kⱼ i zajedničkim momentima prije kombiniranja procjena. [13]

<!--page-->

# Sljedeći rad za Core

**Prvi prioritet je pouzdana potpuna bilanca jedne grane kroz rast, pad i obnovu.** Iste snimke trebaju sadržavati brzinu, vrtložnost, S, Hₚ, Γ, K, c, κ, projekcijski ostatak i njegove potrebne derivacije. Uz materijalne čestice prati se i lokalni maksimum te njegov prijelaz u dominantni globalni vrh. Izvorni identitet polja i normalizacija putuju sa svakim zapisom.

| Korak | Konkretna provjera | Kada imamo rezultat |
|---|---|---|
| Popraviti lokalne gradijente | Upariti izravnu evoluciju Gₖ s postojećom razlikom na istoj putanji | Slaganje s egzaktnim kontrolama i konvergencija ciljane NS dijagnostike. |
| Obraditi postojeće pokuse | Dovršeni BRIDGE02 i GRADIENT-BUDGET03, fine mreže, ALIGNMENT05 i nova mreža Corea | Preuzeti stvarni izlazi, uspoređeni parametri, objašnjeni reziduali i repovi. |
| Izmjeriti punu Θ | Ista grana maksimuma, Γ′/Γ, kompresija, migracija, tlak i projekcija | Neovisna vremenska derivacija slaže se s rekonstruiranom bilansom unutar procijenjene greške. |
| Provjeriti ogradu epizode | Integral stvarnog pozitivnog rasta i izvedena cijena iz q, κ₀ i Θ₋ | Ograda vrijedi na cijeloj razlučenoj epizodi uz eksplicitne pretpostavke. |
| Napasti obnovu | Odvojene jezgre, predznak cirkulacije, pomak faze, nesimetrično polje i manja ν | Bilanca obuhvaća novu dominantnu jezgru i novi rekord. |
| Tražiti apriornu ogradu | Povezati kumulativnu cijenu s energijom i kritičnom prostornom koncentracijom | Analitička procjena prolazi skaliranje, sve epizode i uvjete nastavka na ℝ³. |

Za sljedeći kontrolirani numerički niz predlažem promjenu jedne veličine po usporedbi. Referentni ulaz i perturbirani ulaz računaju se na istoj ν. Isti ulaz zatim se uspoređuje na drugoj ν. Prostorno i vremensko profinjenje provjeravaju ciljane lokalne veličine, uključujući blizinu nulte stope i granice između epizoda.

Nedostajući puni podaci opravdavaju novo izvođenje. Za postojeće potpune snimke dijagnostika se računa iz arhiva. Nakon prvog prolaza dugog pokusa pohranjuju se polja kroz preokret i obnovu, uz metapodatke i sažetke za ponovnu provjeru.

Formalni Core treba dobiti konačne algebraičke obveze iz izvedene nejednakosti uz eksplicitnu donju ogradu κ₀. Numerički intervali služe mjerenju i opovrgavanju hipoteza. Tvrdnja o svim NS putanjama zahtijeva analitički dokaz vlastitih premisa. Pripremljen je core_campaign.json s dvije konačne obveze i otvorenom analitičkom obvezom zbroja epizoda. Cjelobrojna linearna kombinacija premisa provjerava pozitivni zaključak, a eksplicitni protuprimjer pokazuje potrebu za Θ₋. Native Core za tu novu datoteku još nije izvršen.

<!--page-->

# Izvori i ponovljivost

[1] TENSOR-NETWORK01, audit bilanci, obnove i tokova između skala. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7597803412

[2] Četiri puna polja 256³, ν = 0,08, izvorni korak 0,001. Run 47890474837, artefakt 16103629912. SHA-256 bd8924ae6dd12a0047c49136c551e137847aae770699b962aa1ff6824cdd236f. Ponovni račun u prethodno isporučenom paketu bliskog i udaljenog istezanja. https://github.com/Frane12/DRNAS-GENESIS/actions/runs/47890474837

[3] FIELD-CURVATURE02, lokalni tenzor zakrivljenosti i izvorni CSV. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7597996884

[4] FIELD-CURVATURE03, Riccatijeva bilanca i relativni prag. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7598091489

[5] Nacrt DRNAS Teorija polja fluida, 10.12.2026., te FIELD-COUPLING02–04 i PRESSURE-WEIGHTED01. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7597502366

[6] Galanti, Gibbon i Heritage. Vorticity alignment results for the three-dimensional Euler and Navier–Stokes equations. Nonlinearity 10, 1675–1694, 1997. https://arxiv.org/abs/chao-dyn/9709003

[7] Fefferman. Službeni opis problema egzistencije i glatkoće Navier–Stokesovih rješenja. https://www.claymath.org/millennium/navier-stokes-equation/

[8] FIELD-NETWORK03 i FIELD-ALIGNMENT05, lokalni rad i kontrola poravnanja. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7597473265

[9] Eksperimentalna grana core-fluid-field-network, revizija dc793e2e2c43fc64c6dfc868f56fa099bb15bfeb. https://github.com/Frane12/DRNAS-GENESIS/tree/research/core-fluid-field-network

[10] Buaria, Pumir i Bodenschatz. Self-attenuation of extreme events in Navier–Stokes turbulence. Nature Communications 11, 5852, 2020. https://doi.org/10.1038/s41467-020-19530-1

[11] FIELD-DOMAINS01, četiri ponovno provjerena ZIP-a 16445343224, 16443099441, 16444874235 i 16443984433. https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48626599261

[12] Stanfordove bilješke o Navier–Stokesovim jednadžbama i kriteriju vrtložnosti. https://virtualmath1.stanford.edu/~ryzhik/STANFORD/STANF256B-19/notes-256B-19.pdf

[13] RENEWAL-BOUND14, rekordna okupacija i prijašnje napajanje. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7592228086

[14] FIELD-GRADIENT-BUDGET03, završeni replay triju arhiva BRIDGE02 i definicija prostornog defekta. https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48631740723

[15] FIELD-CURVATURE04, puni materijalni derivat Γ i migracija maksimuma. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7598234396

[16] CORE FIELD-STRAIN-GEOMETRY, konačne ograde i kontrole predznaka. https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48630816258

[17] FIELD-GEOMETRIC-TURNOVER01, jednadžba i numerički pilot. https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7600982120

Program audit.py provjerava SHA-256 i CRC četiri arhiva, svih 52 snimke polja disipacije i geometrijskog gradijenta, sažetke, Riccatijevu bilancu iz CSV-a, 180 racionalnih slučajeva i egzaktni Gaussov izraz. Program track_maximum.py radi izravnu Fourierovu evaluaciju i prati jednu granu kroz susjedne snimke 256³. CSV-ovi i izvorne identifikacije priloženi su uz istraživačku reviziju.
