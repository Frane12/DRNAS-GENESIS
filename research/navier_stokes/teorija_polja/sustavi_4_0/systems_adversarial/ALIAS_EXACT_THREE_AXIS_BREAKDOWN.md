# FIZIKA FIRST — egzaktno glatki 3DNS, lažni numerički slom

Base 58677584b1938d93365bf26280a857f9d0262ffa. GLOBAL REGULARITY OPEN; ¾D₃ netaknuto. Ovdje "standardni" znači konvencionalni advektivni pseudospektralni račun **bez odgovarajuće kvadrature proizvoda**. Nije tvrdnja da su svi standardni DNS solveri neispravni, niti da drugi oblik iste PDE može imati drukčiju pravu regularnost. Ispravno dealiasirani konvencionalni i rotacijski račun daju isto rješenje.

## 1. Egzaktan potpuno troosni glatki fluid

Na torusu duljine 2π izaberi tri realna vala s k₁=(m,m,0), k₂=(m,0,m), k₃=(0,m,m), κ=√2 m. e₁=(0,0,1), e₂=(0,1,0), e₃=(1,0,0), f_j=−k_j×e_j/κ. Neka

    U(x) = (1/√3) Σ_j [e_j cos(k_j·x)+f_j sin(k_j·x)].
    u(t,x) = e^(−νκ²t) U(x).
    p(t,x) = −|u|²/2 + prostorna konstanta.

Jer k_j·e_j=k_j·f_j=0, curl U=κU, ΔU=−κ²U, div U=0. Stoga u×ω=0 i (u·∇)u=∇(|u|²/2). Puna 3DNS je zadovoljena egzaktno za svako t≥0. Sve tri osi i sve komponente stvarno postoje. E₀=1/2, Z₀=κ²/2=m², E/E₀=Z/Z₀=e^(−2νκ²t). Nema stvarnog sloma ovog polja, na torusu. Ovo nije ℝ³ konačnoenergetski primjer globalnog dokaza.

## 2. Egzaktan lažni Fourierov mod: gdje nestane informacija

Za retained box |k_i|≤K=m, konvencionalni pseudospektralni produkt na mreži N^3 s 2m<N≤3m može biti aliasiran. Neka ℓ=(2m,m,m)=k₁+k₂ i a=(2m−N,m,m) njegov pogrešni reprezentant. Fourierovi pozitivni koeficijenti c_j=(e_j−if_j)/(2√3), pa je c₁·c₂=1/24. Koeficijent |u|²/2 u modu ℓ pri t=0 je 1/24, a pravi gradijent ima koeficijent iℓ/24. Taj mod ne pripada retained boxu.

Ako pogrešna kvadratura njegov sadržaj preslika u a, tlak/projekcija oduzme komponentu paralelnu **pogrešnom** a, a ne pravom ℓ. Lažna nelinearna solenoidalna sila je

    −i Π_a ℓ /24,  Π_a = I−aaᵀ/|a|².

Nije nula, jer a i ℓ nisu paralelni. Za m=6,N=13: ℓ=(12,6,6), a=(−1,6,6), |a|²=73, a·ℓ=60. Egzaktno

    −i (39/73, 13/292, 13/292).

Sve tri komponente, uključujući kosi mod; div lažne sile je nula. Izmjerene imaginarne vrijednosti −.5342465753424658, −.04452054794520552, −.04452054794520546. Mod je potpuno nova nepostojeća informacija, ne samo greška zaokruživanja.

Isti krivi mod u dvije kontinuumski ekvivalentne formule tlačnog izvora:

    q = tr(A²) = div((u·∇)u),   −Δp=q.
    q_hat(a) = −|ℓ|²/24,   [div_N adv_hat](a) = −a·ℓ/24,
    razlika = −mN/12.

Za m=6,N=13: −9 prema −5/2, razlika −6.5 (izmjereno −6.500000000000003). Poissonov tlak računat iz prvog izvora ima koef. −9/73; projekcijski tlak iz drugog −5/146. Ako se drugi član emergentno projicira, solenoidalnost je egzaktna ali lažna transverzalna sila ostaje. Ako se koristi prvi izvor bez završne projekcije, divergencija momentum RHS-a prima upravo taj diskretni mismatch. Slom je u diskretnoj identifikaciji moda, ne u jednadžbi fluida.

Općenito ako pravi gradijent ℓ iz kvadratnog produkta pređe periodizacijom u k=ℓ−Nn, tada Π_k ℓ=Π_k Nn. Ne nestaje osim kad n i k imaju zajednički smjer. Ovo je geometrijski mehanizam, ne isključivo naš primjer.

**Granica kvadrature:** ako N_i>3K_i za svaki i, kvadratni produkt s pravim |ℓ_i|≤2K_i ne može imati alias u retained |k_i|≤K_i: |ℓ_i−k_i|≤3K_i<N_i. Tada vrijedi egzaktno na retained modovima

    Π[-(u·∇)u] = Π[u×ω].

Na N=3K jednakost granice NIJE dovoljna kad su krajnji modovi zadržani. U konkretnim slabije popunjenim spektrima može i manja mreža biti dovoljna, zato je N_i>3K_i dovoljna, ne nužna za svako polje. Izvorni CORE Mesh default K=(N−1)//3 već ispunjava ovu zaštitu. Namjerno smo uklonili zaštitu samo u kontratestu. Dijagnostički kvadratni tlak do 2K i njegov P′ produkt traže vlastito šire uzorkovanje; ne miješati tu kvadraturu s velocity cutoffom.

## 3. Egzaktno glatko rješenje — izvršene numeričke provjere

Puni RK4, isti retained K=6, m=6, ν=10⁻⁵, CFL≤.55. Različita kvadratura (N=13 i N=19), ne promjena PDE. Rani runaway stop E/E₀>10 ili Z/Z₀>200, nije test stvarne singularnosti.

| Kvadratura / format | kraj t | E/E₀ | Z/Z₀ | relativna L² pogreška prema egzaktnom u |
|---|---:|---:|---:|---:|
|13³ adv bez dealiasinga, dt cap .01|.53|10.2049004|9.97527335|2.60518955|
|13³ adv, dt cap .005, CFL .275|.53|10.2049112|9.97528373|2.60519131|
|13³ adv, dt cap .0025, CFL .275|.53|10.2049119|9.97528440|2.60519142|
|13³ skew (energijski konzervativni split)|2|.997361354|.706911017|1.17880777|
|13³ rotacijski|2|.997124143|.997124143|6.63e−16|
|19³ adv dealiasiran|2|.997124143|.997124143|1.27e−15|
|19³ rotacijski dealiasiran|2|.997124143|.997124143|1.06e−16|
|19³ skew dealiasiran|2|.997124143|.997124143|1.08e−15|

Točna vrijednost na t=2 je e^(−.00288)=.99712414322. Adv N13 pri najfinjem koraku ima maksimalni CFL oko .133; stoga runaway nije objašnjiv velikim korakom. Njegov diskretni račun (uključujući krivu nelinearnu injekciju) zatvara E do 4.07e−8, ali pravi fizikalni saldo E ima defekt +4.60336. Skew račun poštuje svoju energetsku bilancu (~2.2e−9) a daje potpuno krivu putanju i ~29% pogrešku enstrofije. Rotacijski račun na N13 ovdje prolazi jer je u×ω=0 u svakoj točki, prije FFT-a; nije opća imunost na aliasing.

Sweep iste retained K=6: adv N15 runaway t=.46390, N17=.49, N18=.47; N19 i N20 prolaze. Ovo numerički potvrđuje i strogu granicu >3K za ovaj tip interakcije.

**Refine, bez odabiranja "sretnog" smjera:** m∈{2,3,4,6,8,12}, N∈{2m+1,3m,3m+1}; egzaktni lažni koeficijenti iz formule §2 reproducirani do 3.39e−16. Svih 24 pravilnih potpisanih permutacija fizičkih osi: N13 najmanja norma RHS defekta 1.3176878879, na N19 najveća 7.03e−16. To provjerava simetriju kvadratne mreže, ne proizvoljnu realnu rotaciju torusa. Dodatna polja s valovima (3,4,0),(3,0,4),(0,3,4) i (3,6,6),(6,3,6),(6,6,3), svako potpuno Beltramijevo s vlastitom κ, također daju lažne mode:
- 3-4-5, N9 adv runaway t=.81, E/E₀=10.3638; ista N9 rotacijska forma prolazi t=2 uz L² pogrešku 5.75e−16. N13 adv ispravno prolazi (3.32e−16).
- svi k-koordinatni unosi nenulti, N13 adv runaway t=1.33486, E/E₀=10.1892; N13 rot prolazi t=2 (1.13e−15), N19 adv prolazi (6.88e−16).
- za ovu potonju familiju pri N=3K može artefakt nestati zbog posebnog supporta, što potvrđuje da je gore navedena granica dovoljna a ne nužna za svako polje.

## 4. Posebno opasna nevidljivost: agregati na istom stvarnom početku

U N13 Beltramijevu primjeru lažni RHS prema egzaktnom rotacijskom obliku ima L² normu 1.3176878878789977. Istodobno razlika E′=1.79e−17, Z′=1.30e−15, svih 9 komponenti prostorno prosječnog vrtložnog G′ do 1.25e−15, a div lažnog RHS-a do 3.95e−15. Zašto: lažni modovi nemaju početni amplitude overlap s pravim valovima. Skalarni i tenzorski agregati mogu propustiti stvaranje krivog moda. Ne proglašavati izolirani test zakona očuvanja niti zonski saldo potpunim certifikatom čitavog polja.

## 5. Provjera stvarno teškog nelinearnog K16 iz postojećeg maina

Isti pinned početni uvjet freeK16.npz iz 58677584, E=.5,Z=4.89256,ν=10⁻⁵. Dva neovisno implementirana potpuno dealiasirana RHS-a (adv i rot) na istom retained K=31, N96, istom adaptivnom rasporedu. Do t=.04 oba daju Z/Z₀=2.027553171, relativna razlika cijelog polja 7.74e−17, max same-state RHS relativna razlika 1.12e−15. Ista dva oblika na K20/N61 do .06 daju 2.41072595, razlika polja 1.13e−16, RHS 1.39e−15, ali taj K20 je prostorno nedovoljan (rub .192). Dakle ekvivalencija formi ne dokazuje prostornu konvergenciju.

Na istom K31 ali nedovoljnoj kvadraturi N63:

| t=.04 | Z/Z₀ | E/E₀ | rub | 
|---|---:|---:|---:|
| ispravni 96³, oba oblika | 2.02755317 | .999988407 | .024652 |
| adv bez dealiasinga | 2.05058428 | .999864144 | .043561 |
| skew bez dealiasinga | 2.07454852 | .999988341 | .054645 |
| rot bez dealiasinga | 2.62164338 | .999987659 | .279942 |
| prethodni fini 128³ (iz 58677584, nije novo izvršenje) | 2.03886497 | vidi raw | .008100 |

Do .06 isti N63 adv počne kršiti fizikalni E (E/E₀=1.00235786), Z/Z₀=3.05487; rot očuva E/E₀=.9999704, ali Z/Z₀=6.82079 uz rub .665. Fini prethodni 128³ t=.06 daje Z/Z₀=2.6941 (rub .0355). Lažni rotacijski rast unatoč očuvanoj energiji ne smije se nazvati fizikalnim. Na K20/N41 adv u .08 daje E/E₀=1.05577, Z/Z₀=5.92073; sve forme na toj gruboj kvadraturi prostorno REFINE/FAIL. Ovi kontrapokusi izoliraju i redovitu potrebu dealiasinga i ograničeni retained space.

## 6. Kontrola istog stvarnog stanja, prije pogrešne evolucije

U novom alias_audit.py uzeta je samo jedna ispravna native-rot putanja na K31,N96. U svakom uzorku ista točna Fourierova polja evaluiraju se na N63 i N96, ne na dvjema već razdvojenim putanjama. Mjeri se cijeli vektorski RHS, njegovih triju komponenti normu, top lažne modove, E′,Z′,G′ i q=div(adv) prije projekcije. Na t=.04:

| Izračun + razlika prema istoj ispravnoj kvadraturi | aps. L² RHS razlika | relativna L² razlika |
|---|---:|---:|
|adv N63|1.40950237|.23820715|
|rot N63|5.67734490|.95947632|
|skew N63|2.14267919|.36211468|

Poissonova razlika ||q−div(adv)||₂ na N63=68.17715699, N96=9.52e−14. E-rate razlike rot i skew ≈10⁻¹⁷, iako RHS greška velika. Ova provjera posebno odgovara zahtjevu da se ne izgubi nijedna lokalna međureakcija.

## 7. Konkretan sljedeći CORE guard (standalone istraživački alat, ne promijenjen proizvodni engine)

1. Prvo provjeriti retained support i N_i>3K_i za velocity kvadratne produkte; ako ne, koristiti točnu konvoluciju ili proširenje, a ne samo smanjiti dt.
2. Na odabranim stvarnim stanjima neovisno usporediti adv, rot i Poisson source q vs div(adv); ne samo međusobno nego i protiv alias-free kvadrature istog polja. Usporedba dviju loših formi može imati zajedničku grešku.
3. Čuvati sve tri komponente, top modove, križni tensor, lokalni/materijalni saldo i zasebne projekcijske ostatke. E,Z,div i integrirani G nisu dovoljni ni na jednoj mreži, kao što dokazuje §4.
4. Odvojene provjere spatial cutoffa, vremena, kvadrature visokorednih dijagnostika, stvarnog spektralnog repa. Dealiasing rješava ovaj dio greške reprezentacije, ne cjelokupnu pogrešku kontinuuma.
5. FAIL pri neregularnoj kvadraturi ili prevelikom RHS/Poisson defektu; REFINE pri nerazriješenom repu. Ne proglasiti fizikalni slom iz konačnog numeričkog bijega.

**PASS**: egzaktna glatka obitelj na T³, racionalni lažni vektorski mod, Poissonova razlika, rotacijske/adv ekvivalencije nakon pravilnog proizvoda, konačni numerički reprodukcijski i kontra-testi. **FAIL**: aliasirane konvencionalne putanje, kao i rot/skew na generičkom nedovoljnom gridu (unatoč E). **OPEN**: globalna regularnost pune neforsirane 3DNS na ℝ³. Sve tri osi, bez trošenja ¾D₃.
