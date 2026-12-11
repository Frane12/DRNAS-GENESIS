# FIELD-PAIR-DEFORMATION — relativna energija, geometrijska koncentracija i obrat
11.12.2026. | Egzaktni identiteti za glatke NS putanje; periodička numerička provjera. Visoki prioritet za teoriju polja. Nastavak FIELD-MATERIAL-ENERGY-LAW i FT32. Opći R³ UNKNOWN.

## 1. Izvod iz punih NS jednadžbi
Za nestlačivi fluid konstantne kinematičke viskoznosti ν>0, bez sile, D_t u = -∇p + ν Δu, div u=0 (p je tlak/gustoća). Dvije različite materijalne čestice x₁,x₂; r=x₂-x₁, v=u₂-u₁, ℓ=|r|>0, e=|v|²/2, q=e/ℓ², σ=r·v/ℓ². δ označava razliku vrijednosti na česticama. a=-δ∇p+νδΔu, r'=v, v'=a.
* ℓ'=σℓ.
* e'=v·a = -v·δ∇p + ν v·δΔu.
* q'=P_q+V_q-2σq, P_q=-v·δ∇p/ℓ², V_q=νv·δΔu/ℓ².
* σ'=2q-2σ²+P_σ+V_σ, P_σ=-r·δ∇p/ℓ², V_σ=νr·δΔu/ℓ².
SI: ℓ [m], e [m²/s²], q [s⁻²], σ [s⁻¹], a [m/s²], e' [m²/s³], q' [s⁻³], σ' [s⁻²]; svi članovi usklađeni. q je kvadrat usmjerenog diferencijskog gradijenta /2, ne sama enstrofija ili cijeli gradijent. e je relativna specifična energija, ne ukupna energija paketa.

**Ispravak prethodnog razgovora:** za v_parallel=(r·v)/ℓ i v_perp=v-v_parallel r/ℓ, vrijedi 2q-σ²=|v_perp|²/ℓ²≥0. Međutim 2q-2σ²=(|v_perp|²-v_parallel²)/ℓ² može biti negativno; prethodno izrečena jednakost s poprečnim članom i tvrdnja nenegativnosti bile su pogrešne. Kod je od početka koristio ispravni izraz 2q-2σ². Na finalnom N48 zapisu taj izraz je negativan u 107/288 parova, dakle ispravak je i numerički bitan.
Alternativno ℓ''/ℓ=2q-σ²+P_σ+V_σ. Sam geometrijski poprečni doprinos relativnom ubrzanju udaljenosti je nenegativan, ne nužno doprinos σ'.

## 2. Energetsko-geometrijski kriterij koncentracije
Za e>0: (log q)'=(log e)'-2σ. Ako e'<0 i -2σ> -e'/e, q'>0. Na intervalu s pozitivnim krajnjim e vrijedi egzaktno q(T)/q(0)=[e(T)/e(0)][ℓ(0)/ℓ(T)]². Stoga e može pasti, a q porasti. Nema univerzalnog predznaka lokalnog viskoznog člana V_q ni tlačnog člana. Nema zatvaranja iz (ℓ,e,σ) bez informacija o cijelom polju.
Za materijalni volumen V konstantnog volumena m i srednju brzinu U, K=1/2 ∫_V |u-U|² = (1/(4m))∫_V∫_V |u(x)-u(y)|² dxdy, po jediničnoj gustoći. Ovo je Galilejevski invarijantno.
Za glatki prozor W(ℓ), (We)'=W e'+e W'(ℓ)ℓσ. W=1/(1+(ℓ/L)^4) daje ℓW'=-4W(1-W), L=.35 u testu. To odvaja promjenu relativne energije od migracije parova između skala; nije jednak klasičnom spektralnom toku energije.

## 3. Memorija deformacije
X(a,t), F=∂_a X, F'=(∇u)F, F(0)=I, det F=1. G=FᵀF. Za skalar f i njegov pullback f̃=f∘X, (Δ_x f)∘X=div_a(G⁻¹∇_a f̃), zbog det F=1. Vrijedi komponentno za Kartezijeve komponente brzine. F i G bezdimenzijski; ν [m²/s]. Nije nova anizotropna materijalna viskoznost, već koordinatni prikaz. Za simetrično centrirane bliske parove r(t)=F(t)r(0)+O(|r(0)|³) ako X ima dovoljne prostorne derivacije na promatranom segmentu. F integriran na centralnoj čestici iz punog DNS gradijenta; to nije autonomna predikcija.
Ove su formule standardni diferencijalni/Lagrangeovi identiteti; istraživački doprinos DRNAS-a je povezivanje dijagnostika, podataka i cilja kontrole obnove, ne dokaz novosti samih identiteta.

## 4. Izvršeni numerički pokusi
Python NumPy/SciPy, puni nelinearni nestlačivi NS na periodičkoj kocki 2π, 2/3 Fourier-Galerkin pseudospektralni postupak, RK4, periodička kubična spline interpolacija čestica i polja, 288 parova (96 za svaku početnu separaciju .12/.35/.8), T=.8, početni RMS brzine 1. Fourier random seed 413, čestice seed 1415. Random ulaz isti na svim mrežama, TG je perturbirano Taylor–Green polje, nije neovisna statistička kampanja. Bezdimenzionalni brojevi. Početno E=.5 (prostorni prosjek specifične kinetičke energije). Defekt je ||Δ−zbroj integriranih članova||₂ / ||zbroj apsolutnih vrijednosti pojedinačnih integriranih članova||₂ po parovima; nije pogreška predikcije niti intervalna ograda.
| ulaz | N | dt | ν | E(T) | defekt e | defekt q | defekt σ | defekt We | e↓ q↑ / 288 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| random |24|.02|.03|.452160939791|.007882112|.008480778|.005145834|.010839149|26|
| random |32|.02|.03|.452160889214|.000865451|.001259738|.000775388|.001327887|27|
| random |32|.01|.03|.452160888086|.000865428|.001259637|.000775361|.001327863|27|
| random |48|.01|.03|.452160887694|.000057952|.000112564|.000057378|.000072589|27|
| TG |32|.02|.015|.464979668396|.003376316|.005356932|.004485162|.005708982|9|

N48 random: globalni energetski defekt 4.17123e-11, Fourier div RMS 2.34709e-16, max |det F−1| 1.24251e-9, završni fiksni rep |k|≥6 udio 1.18909e-4. Srednji q pada .3164273→.2493226. U 32/288 parova finalni viskozni doprinos relativnoj energiji je pozitivan (nije globalna negativna disipacija). N32 dt-halving na ovoj kratkoj putanji praktički ne mijenja defekt q; prostorna/interpolacijska pogreška dominira. Defekt s N24 na N48 pada ~75.3×. Ne izvoditi univerzalnu stopu konvergencije.

### Par 65, random N48
ℓ .12000000000000015→.05481739401959973 (−54.3188%); e .005360936087407186→.0036259753091437584 (−32.3630%); q .37228722829216476→1.2066687654425707 (+224.1231%).
Integrirani P_q = −.08772755178141689; V_q = −.2715138977291506; geometrija = +1.1931882641917604. Zbroj ≈.833946814681; stvarni Δq=.834381537150406; defekt +.0004347224692130558. Geometrijski član nadvladao oba negativna integrirana člana u tom intervalu, ne nužno u svakom trenutku. Ovo je primjer koncentracije gradijenta dok relativna energija pada, ne singularnost.
F aproksimacija, medijan |F r₀−r|/|r| po grupama .12/.35/.8: .000733526/.005936712/.031700951 (0.07335%/0.59367%/3.17010%). Raste s početnom separacijom.

## 5. Audit, ograničenja i sljedeće
Ponovno pročitane svih pet spremljenih NPZ, iz start/final e,q,σ,We ponovno izračunate D i iz B ponovno izračunate R; maksimalna razlika s arhivskim D i R 0.0 u svih pet. Svi defekti i brojevi e↓ q↑ reproducirani. Max |q-e/ℓ²| ≤4.441e-16 u start/final svim zapisima. Provjeren ZIP CRC (bez greške) i SHA256. Arhiva DRNAS_pair_deformation_test.zip SHA256 e462fd30070f0b6a5d5175bc84471948c618ddcd80015986dc71ab47f0c5d96d; izvršeni skript SHA256 d476539f2258ea1e80508a054b237ec501e298f85e548504e5dac717a6bded48; prenosivi skript u ZIP SHA256 237e617433e405af9eb74afb874f4ea035723702e300c6cf561539d4d730aeff. ZIP i NPZ ostaju lokalni; ovaj zapis nije neovisno ponovno izvršavanje DNS-a, nego audit spremljenih rezultata.
Sljedeće prioritetno: dulja puna 3D dinamika s više početnih polja i ν; N64/96 uz dt i interpolacijsku kontrolu; gusto uzorkovanje parova kroz obrat; razdvojiti logaritamski budžet koncentracije i relativnu energiju, kontrolirati najmanje razmake; usporediti s maksimumom gradijenta, enstrofijom i spektralnim prijenosom, ne poistovjetiti ih; testirati materijalni W-budžet uz prostornu i čestičnu konvergenciju; zatim lokalizirana konačnoenergijska R³ provjera s rigoroznim rezidualima. Otvoreno: apriorna kontrola q na svim parovima i vremenskim skalama, kontrola ponovnog napajanja i globalna regularnost. Nema novog native Core izvršavanja, izmjene runtimea ili automatike, niti univerzalnog dokaza. Ne pretvarati opažene trendove ili dimenzijsku konzistentnost u teorem.
