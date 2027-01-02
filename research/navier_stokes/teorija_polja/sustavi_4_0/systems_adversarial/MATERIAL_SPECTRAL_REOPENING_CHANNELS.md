# FIZIKA FIRST — ponovno otvaranje materijalne jezgre i stvarni rad finih modova

Nastavak main 08b274ef872d0abae337ee7ee861ff0345832334. Cilj: odvojiti stvarni potpisani povrat relativne troosne stope jezgre od globalnog spektralnog dotoka. Isti fluid i isto vrijeme; nema isključivanja moda iz dinamike niti novih nezavisnih sila. **¾D₃ netaknuto. GLOBAL REGULARITY OPEN.**

## 1. Egzaktan most na glatkim prefiksima pune 3DNS

Neka P_b tvore disjunktnu spektralnu particiju (svi modovi, fiksna tijekom promatranog vremenskog prozora), w_b=P_b ω, ω=Σ_b w_b. Materijalni operator D_t=∂_t+u·∇. Tada

    a_b=D_t w_b=P_b(Sω)+[u·∇,P_b]ω+νΔw_b,
    b_b=D_t² w_b=P_b D_t²ω+2[D_t,P_b]D_tω+[D_t,[D_t,P_b]]ω.
    a=Σa_b, b=Σb_b.

Prijenosni komutator nije isti kao globalna nelinearna proizvodnja enstrofije u pojasu. Za vremenski promjenjiv rez uključiti i ∂_t P_b. U ovom pokusu rez je fiksan (0–5,5–8,8–15,15+); ne gubimo gornji ostatak. U konačnom Galerkinu P_b su unutar P_K: P_b r_nome=0, zbroj komutatora može sadržavati izvanrezni ostatak P_K≠I. Direktni D_t²w_b računa cjelovite Galerkinove vremenske derivacije, ne pretpostavlja nestanak projekcijskog ostatka.

Za iste materijalne čestice/težine iz prethodnog rada, G=⟨ωωᵀ⟩/2, B=G′=sym⟨ωaᵀ⟩, B′=⟨aaᵀ⟩+sym⟨ωbᵀ⟩. G>0, r=λmax(B,G), nᵀGn=1 za jednostavni maksimum. Definiramo **jednu** potpisanu alokaciju po pojasevima:

    G_b=½sym⟨ω w_bᵀ⟩, B_b=sym⟨ω a_bᵀ⟩,
    G=ΣG_b, B=ΣB_b,
    r=Σ nᵀB_b n,
    r′ = Σ R_b,
    R_b=⟨(n·a)(n·a_b)⟩ + ⟨(n·ω)(n·b_b)⟩ − nᵀ B_b G^−1 B n.

Pri degeneraciji zadržati aktivni maksimalni svojstveni blok i izravnu matricu, bez izmišljanja jedne osi. U prvom članu svi križni članovi između a_b računaju se jednom preko zajedničkog a; u zadnjem svi križni metrički članovi jednom preko zajedničkog B. Zasebni B_b G^−1 B_b i |a_b|² ne daju stvarni saldo kad se samostalno zbroje. Tako se r′ pripisuje potpisanim doprinosima pojasa u stvarnom polju, bez tvrdnje da bi njegovim uklanjanjem evolucija ostala ista.

Fiksnom smjeru n u jednom trenutku, nᵀB_b n dijelimo točno na

    nᵀsym⟨ω [P_b(Sω)]ᵀ⟩ n
    + nᵀsym⟨ω [[u·∇,P_b]ω]ᵀ⟩ n
    + ν nᵀsym⟨ω (Δw_b)ᵀ⟩ n.

Obavezno: avizualni alokacijski G_b nije obična energija samo moda b, jer uključuje križne članove s cijelom ω. Isto tako nᵀB_b n nije samo vremenska derivacija nᵀG_b n; potonja ima oba faktora koji se mijenjaju. Zbroj svih B_b je stvarni materijalni račun. Cjeloviti G_{bc}=½sym⟨w_b w_cᵀ⟩ i A_{bc}=sym⟨a_b a_cᵀ⟩ dodatno pohranjeni, s miješanim blokovima.

Globalno: P_b^self=⟨Λ²u_b,Π(u_b×ω_b)⟩, T_b=⟨Λ²u_b,Π(u×ω)⟩, X_b=T_b−P_b^self; `E_b′=P_b^self+X_b−2νD_b`. Nije identifikacija pojedinačnog donora. Uspoređujemo X_b i R_b na istim trenucima; predznaci ne moraju biti jednaki.

## 2. Analitički protivnik: lokalni JOJO ne zahtijeva kaskadu

Iz prethodne neovisno provjerene lokalizirane Stokes konstrukcije uzmemo konačni veliki L, zatim puni glatki NS s početnim podatkom εu_L, ε→0. Na fiksnom intervalu [0,T], u_ε/ε→v_Stokes u visokim H^s i lokalno u C^k; materijalne oznake konvergiraju. Normalizirani G_ε/ε², B_ε/ε² konvergiraju ρ=G_S, B_S. Relativni r=λmax(B,G) je invarijantan zajedničkim skaliranjem. Striktno r(0)<0 i r(T)>0 opstaju, s pozitivnom konačnom razlikom neovisnom o ε.

Za bilo koju disjunktnu ortogonalnu Fourier particiju, čak countably mnogo pojaseva, u visokim Soboljevljevim normama:

    Σ_b |T_b| ≤ ||Λu_ε||₂ ||ΛΠ(u_ε×ω_ε)||₂ = O(ε³),
    Σ_b |P_b^self| ≤ C Σ_b ||P_bu_ε||_{H^s}³
                     ≤ C (Σ_b ||P_bu_ε||_{H^s}²)^(3/2) = O(ε³),
    Σ_b |X_b| ≤ O(ε³).

Konstante ovise o fiksiranom L,T,ν,s, ne o ε ni o broju disjunktnih pojaseva. Koristimo s dovoljno velik da proizvod bude kontroliran. Nenulti Stokesov u ima E_S>0 i D_S>0 kroz kompaktni interval, pa E_ε=ε²E_S+O(ε³) i E′_ε=−2νε²D_S+O(ε³)<0 za dovoljno malo ε. Dakle

    ∫_0^T Σ_b|X_b|/E_ε dt = O(ε) → 0, 
    a r_ε(T)−r_ε(0) ≥ c > 0.

To vrijedi za fiksne particije i trenutni rad particije odabrane u svakom trenutku (kod kretanja reza dodati rubnu promjenu prije tumačenja E_b′). Ovo je rigorozni **FAIL** za opću tvrdnju da se lokalni relativni JOJO povrat mora platiti pozitivnom količinom normiranog nelinearnog spektralnog dotoka. Može ga ostvariti difuzijska/interferencijska geometrija na istom fluidu dok cijeli fluid gubi enstrofiju. Ne daje rekordni rast, a kamoli beskonačan niz. Globalnu nužnu Millerovu i materijalnu kariku i dalje treba uspoređivati samo na stvarnim E rekordima.

## 3. Puni numerički pokus

Replay opt09 K5 iz prethodnog maina, isti ν=.0001, identične 7168 početne stratificirane oznake i težine. Sve bandove evaluiramo iz jedne evolucije, s istim fiksnim labels C/N/O. RK4, dealiased, puni Lagrangeovi integracijski podkoraci. N48,64 i 80, dt=.0025, dodatno N48 dt/2 odabrani čvorovi. U svakoj oznaci računamo w_b, ∂_t w_b, ∂_t² w_b i sve prostorne derivacije na >4K padded mreži; order5 periodička interpolacija pojedinačnih derivacija, zatim lančani produkti u istom materijalnom položaju. Zato se može malo razlikovati od prethodnog interpoliranja već pomnoženih polja. 

    a_b= w_b,t+u·∇w_b
    b_b=w_b,tt+(u_t+u·∇u)·∇w_b+2u·∇w_b,t+u_i u_j∂_ij w_b.

u_t, u_tt izravno iz punog projected rotational RHS-a s viskoznošću. Odvojeno nezavisni unsplit jet i projekcijska provjera `w_t=P_K(Sω-u·∇ω)+νΔω` prije prijenosa na čestice. Sačuvane su sve četiri band alokacije, križne Gram matrice, lokalne zone, globalni E_b,P,X,visc, potpisani izvor i closure. Ni jedna informacija nije dvostruko računata, ali to nije egzaktna numerička kvadratura kontinuuma.

### 4. Fizički prostorni oblik komutatora — veza s troosnom spojnicom

Za glatki Fourierov filtar P_b f=K_b*f s integrabilnom derivacijom jezgre i div u=0, integracijom po dijelovima na ℝ³:

    [u·∇,P_b]ω(x)
      =∫ ∇K_b(z)·[u(x)−u(x−z)] ω(x−z) dz
      =∫ ∇K_b(z)·[u(x)−u(x−z)] [ω(x−z)−ω(x)] dz.

Druga jednakost koristi ∫∇K_b(z)·[u(x)−u(x−z)]dz=0 iz nestlačivosti. Za fiksan z,

    u(x)−u(x−z)=∫₀¹ A(x−θz)z dθ,
    δu_i = Σ_j z_j ∫₀¹ ∂_j u_i(x−θz)dθ.

Svaka križna prostorna komponenta postoji u istom integralu. Ovo direktno povezuje egzaktni raniji materijalni račun spojnice s međupojasnim transportom. Komutator traži i razlikovanje brzina i razlikovanje vrtložnosti; nije samostalna sila, nego efekt promjene odnosa okolnog fluida i odabranog filtra.

Za K_b=κ³K(κz) s glatkom Schwartz jezgrom, Minkowski i translacijske razlike daju npr. ||C_bω||_p≤κ^−1 (∫|y|²|∇K(y)|dy)||∇u||∞||∇ω||_p; također uz Hölder inkremente α,β, škala κ^(1−α−β) s točnim momentom jezgre. To je uvjetna mala-skala kontrola, ne univerzalna ocjena regularnosti. Za oštre radialne Fourierove indikatore iz numerike koristi se spektralni identitet, ne apsolutno integrabilna jezgra. U materijalnoj projekciji r_b^(transport)=⟨(n·ω)n·C_bω⟩ možemo izravno ugraditi potpisane troosne inkremente. Sljedeća fizička meta: izmjeriti koji parovi udaljenosti i orijentacije stvaraju ili poništavaju taj potpisani povrat na istim rekordnim vremenima, bez dvostrukog obračuna.

### 5. Rezultati: kontrola redoslijeda, a ne jednostavan uzrok

| t | 80³ jezgra r | r′ | R_[0,5) | R_[5,8) | R_[8,15) | R_[15,∞) |
|---:|---:|---:|---:|---:|---:|---:|
| .150 | −7.62003 | +2.055 | −52.999 | +27.690 | +34.434 | −7.071 |
| .175 | −7.17164 | +27.243 | −29.378 | +54.555 | +9.549 | −7.483 |
| .200 | −6.39647 | +31.584 | −7.361 | +51.318 | −16.045 | +3.672 |
| .225 | −5.68566 | +26.863 | +10.889 | +35.068 | −29.746 | +10.652 |
| .250 | −5.03035 | +26.224 | +29.572 | +13.655 | −29.471 | +12.468 |
| .275 | −4.45321 | +23.736 | +70.324 | −7.522 | −42.337 | +3.271 |
| .300 | −2.47907 | +190.568 | +258.155 | −92.489 | −121.396 | +146.298 |
| .325 | +1.63408 | +100.604 | +214.313 | −158.997 | −14.759 | +60.047 |
| .350 | +2.22273 | +14.871 | +136.489 | −142.664 | +85.960 | −64.914 |

N64 potvrđuje zatvoreno (.300 r=−.38138) i otvoreno (.325 r=+2.35074). N48 prelazi ranije, pozne amplitude i trenutak nisu konvergirani. D rep N80 .25=.01744, .325=.06945, N64 .325=.12202, N48 više. Svi zbrojevi i predznaci su iz konačnih polja, ne kontinuumske ograde.

Ključna trostruka razlika pri 80³ t=.200: globalni X_[8,15)=+8.200, lokalni r doprinos istog pojasa +1.967 (stretch −.177, komutator +2.145, visc −.001), ali lokalni R=−16.045. Na 64³ R=−16.262; ista promjena predznaka nakon t=.175. Pri otvaranju t=.325 80³, globalni X=+12.59629, lokalni r doprinos −7.29074 (stretch −9.67845, komutator +2.39891, visc −.01119), R=−14.7593. Jezgrin ukupni tr B=−534.642 uz pozitivan r. Na 64³ isti X=+12.59753, isti negativni lokalni r, R=−.444 (iznos REFINE). Dakle globalni dotok, lokalni trenutni učinak i lokalna promjena učinka nisu isto.

Vremenska alokacija ∫R_b (trapez, sample .025; rezidual prema Δr odvojeno):
| Mreža | interval | Δr | [0,5) | [5,8) | [8,15) | [15,+) | zbroj−Δr |
|---|---|---:|---:|---:|---:|---:|---:|
|48³|.15→.25|4.5512|+.5342|+4.5318|−2.4581|+2.7584|+.8151|
|64³|.15→.25|2.8046|−.8734|+4.0893|−.8124|+.2838|−.1173|
|80³|.15→.25|2.5897|−.9391|+4.0403|−.8440|+.2385|−.0939|
|64³|.15→.325|9.9949|+11.7628|−.1302|−5.7820|+3.3852|−.7591|
|80³|.15→.325|9.2541|+10.3214|−.2767|−5.4902|+4.8842|+.1846|

Rano obnavljanje geometrije dominira srednjim pojasom, a ponovno otvaranje najkrupnijim uz doprinos ekstremnog repa. Fini [8,15) potpisani povrat do otvaranja je negativan na obje fine mreže. Potrebna je još gušća vremenska kvadratura i prostorni refine za točne iznose.

### 6. Zatvaranje lokalno → globalno putem svih križnih Gram blokova

U kontinuumu (disjunktne material zone i solenoidalni volumen-preserving tok), Σ_z ∫_{z(t)} tr G_{bc}=0 za b≠c kod disjunktnih Fourier pojaseva, i b=c daje E_b. Lokalno miješani parovi nisu nula. U zoni, band alokacija tr G_b=Σ_c tr G_bc. Volumenske težine i fiksne materijalne oznake iz prethodnog rada; računamo promjenu od kraja do kraja, bez vremenske quadrature. Za 80³ .15→.25:
| početna materijalna zona | ΔG_[0,5) | ΔG_[5,8) | ΔG_[8,15) | ΔG_[15,+) | ukupno |
|---|---:|---:|---:|---:|---:|
| C | −.429571 | +.006980 | +.060003 | −.011563 | −.374151 |
| N | +.464363 | +1.086088 | +.798128 | +.170587 | +2.519166 |
| O | −.112089 | +.148900 | −.043038 | −.004587 | −.010815 |
| Zbroj stratificirane kvadrature | −.07730 | +1.24197 | +.81509 | +.15444 | |
| Egzaktni Fourier Galerkin ΔE_b | −.08466 | +1.26048 | +.80611 | +.15216 | |

Odstupanje za fini [8,15) +.00899; ne prikrivati kvadraturni ostatak. N64 iste zonske predznake za tri relevantna band-zona segmenta. Jezgra istodobno gubi cijelu enstrofiju, dobiva fini band Gram sadržaj, fine komponente doprinose trenutačnoj r stopi, a njihov R kasnije koči obnavljanje. To je četiri različita aspekta iste fizike, ne četiri samostalna izvora. **Nije identifikacija stvarnog uzročnog donora niti učinak uklanjanja pojedinog moda.**

N48 dt/2 odabrani čvorovi .25,.3,.325,.35: najveća razlika core r 3.21e−6, svih R_b 1.15e−4. Svi generalizirani maksimalni jazovi pozitivni na sačuvanim čvorovima. Jet algebra i nezavisna puna projekcija zatvorene do zaokruživanja, usporedba približnih točkastih interpolacija ne dokazuje kontinuum.

**PASS**: analitički kontra-uvjet malog ε na ℝ³, novi točni alokacijski i dvostruko-increment identitet; numerički predznak globalnog dotoka nasuprot negativnom lokalnom ubrzanju, potvrđeno N64/N80, te povrat iste jezgre. **REFINE:** iznosi kasno (posebno [15,+) i projekcijska osjetljivost), prostorna i vremenska kvadratura, ne pretvarati local band alokaciju u uzročnu tvrdnju. **OPEN:** može li amplitudno rastuća zajednička obnova na sve višim globalnim rekordima beskonačno trajati.

Reprodukcija: `band_material.py` koristi `miller.py`, `tube.py`, `joint.py` i identični opt09.npz iz prethodnog commita. `python band_material.py 48 .0025 .5 .0001 band48.json`; N64 isto; N80 do .4; `BAND_TIMES=.25,.3,.325,.35 python band_material.py 48 .00125 .35 .0001 band48half.json`. `python band_summary.py; python band_plot.py`. 

Završna N80 kontrola do .4: t=.375 r=7.58001, t=.4 r=14.26639, r′=117.07203, R_b=(−65.89390,+51.83681,+121.13941,+9.98971). Fini član nakon otvaranja opet može postati pozitivan. Modalni rep D na .4=.15548 (REFINE). Sva N80 stanja: nezavisni unsplit jet maksimalne apsolutne razlike ω≈9.95e−14, a≈2.46e−12, b≈2.54e−10; α source closure 1.07e−12; retained ω_RHS L² defect 6.87e−14; signed r′ closure 2.04e−12. Najmanji obični razmak vršnih generaliziranih λ= .16699 u očuvanim zonama i terminima. Iznosi su konačni numerički i mogu se promijeniti refine-om.

Komprimirani cjeloviti zapis `band_results.json.gz` SHA256 cb07ef5a35b0ddbf1515883cb00dc17568f46ab21a77aee1de5f93bb81e5573c, Git blob 31e32011f0cb6722f7cfd9e9e39a3aece42e3700. Git prijenos je podijeljen u `band_results.json.gz.part00…part03`; `cat band_results.json.gz.part* > band_results.json.gz` rekonstruira original. U ZIP-u je već cjeloviti zapis.
