# RAW-SHELL-NS05 — uklanjanje krajnjih visokih frekvencija iz istog potpisanog rada

14.12.2026. | EGZAKTNA lokalizacija integralne pogreške; UVJETNA regularnost. Izvori: [NS04](RAW-SHELL-NS04.md), [NS03](RAW-SHELL-NS03.md), [SCALE55](SCALE-PRODUCT55.md), [QUARTER56](QUARTER-POOL56.md), [VORTEX-DECAY01](VORTEX-DECAY01.md). Početni main ae19fcb91ba2433834ee24aaff95ef096551ec13. Nije tvrdnja o bibliografskoj novosti.

## 1. Dvostrani spektralni rastav (R³)

Iste pretpostavke kao NS04: glatko realno solenoidalno neforsirano NS rješenje na fizičkom R³, [0,T), T<∞, ν>0, u0∈H^s, s>5/2, unitarni Fourier. Zadržavamo G, M=B+c, c=ν²/(16K), P=r_K r_2K, D_G≥0 iz NS03/04. Svi množiteli u ovom računu uzeti su u istom trenutku, bez diferenciranja njihovih koeficijenata. N(v)=−Π div(v⊗v).

NS04 već dokazuje da za a=P_{<Q}u, b=P_{≥Q}u i Q=K0^(3/5)K^(2/5) uz Q≤K/4 vrijedi ∫_0^T |J_G−J_b|/M → 0, gdje je J_b=<G b,N(b)>. Sada odabiremo Λ>4K i rastavljamo b=ℓ+h, ℓ=P_{Q≤|ξ|<Λ}u, h=P_{≥Λ}u. J_ℓ=<Gℓ,N(ℓ)> nije rad dobiven rješavanjem druge NS putanje; G i M i dalje dolaze iz punog u.

Neka je D=G−G∞, G∞=w+d−P. Budući da 0≤P≤w, 0≤w+d≤1, iz linearnih dionica pondera slijedi −1≤D≤0, D=0 na |ξ|≥4K. Zbog <v,N(v)>=0 za svako solenoidalno v vrijedi J_b=<Db,N(b)>, J_ℓ=<Dℓ,N(ℓ)>, a Db=Dℓ. Pišemo ℓ_* = P_{≥Λ−4K}ℓ. U miješanim članovima h⊗ℓ i ℓ⊗h mogu doprinositi samo ℓ_*: ako je |p|≥Λ i |q|<Λ−4K onda |p+q|>4K. Test v=Dℓ je solenoidalno polje s Fourierovom potporom |ξ|<4K.

Egzaktno, nakon integracije po dijelovima,

    J_b−J_ℓ = ∫ ∇(Dℓ):(h⊗h+h⊗ℓ_*+ℓ_*⊗h) dx.

Rubni članovi nestaju u zadanom H^s i konačnoj energiji; oštri Fourierovi rezovi su ograničeni u H^s. Članove se može dobiti prvo glatkom aproksimacijom. Nema pretpostavke o njihovom predznaku. Zbog 2ab≤a²+b² i ortogonalnih spektralnih potpora slijedi

    |J_b−J_ℓ| ≤ 2 ||∇(Dℓ)||_∞,F ||P_{≥Λ−4K}u||².

Prvo je Fourier Cauchy–Schwarz na kugli:
||∇(Dℓ)||_∞,F ≤ (4K)^(5/2) sqrt(2E0)/(sqrt(10)π).
Drugo, ||P_{≥Λ−4K}u||² ≤ (Λ−4K)^(-2) ||∇P_{≥Λ−4K}u||². Uz M≥ν²/(16K) dobiva se

    ∫_0^T |J_b−J_ℓ|/M dt
    ≤ [32 K (4K)^(5/2) sqrt(2E0)]/[sqrt(10)π ν² (Λ−4K)²] ∫_0^T ||∇P_{≥Λ−4K}u||² dt.

Uzmimo Λ=4K+K0^(-3/4)K^(7/4), za fiksni K0>0 istih jedinica kao K. Tada je K^(7/2)/(Λ−4K)²=K0^(3/2). Integrabilnost pune disipacije i dominirana konvergencija visokog repa daju

**lim_{K→∞} ∫_0^T |J_G−J_ℓ|/M dt = 0.**

Oba krajnja spektralna doprinosa uklonjena su u normaliziranom L¹ vremena, uz isti puni P, G i viskoznu rezervu. Ograda je za jednu fiksnu putanju, ne za cijelu klasu početnih podataka uniformnom brzinom. Nije pretpostavljena uniformna kritična norma. Ako je E0=0, polje je nula. Sve je dimenzijski konzistentno: J/M ima jedinicu 1/vrijeme, K, Q i Λ jedinicu 1/duljina, E0 L⁵/t², ∫||∇u||²dt L³/t. Na T³ koriste se periodički Fourierovi zbrojevi, ne fizička R³ konstanta.

## 2. Jedna obveza umjesto dodatnog kriterija

Označimo f_band=J_ℓ/M−D_G i istim skupom intervala I iz NS04: 1/10<P_K<1/5 u unutrašnjosti. Za statistiku S_K(f)=sup_I [∫_I f dt]_+, uz 0 ako je skup prazan, vrijedi

    |S_K(f_band)−S_K(J_b/M−D_G)| ≤ ∫_0^T |J_b−J_ℓ|/M dt → 0.

Dakle **isti** otvoreni limsup kriterij iz NS04 može se ispitivati samo radom konačnog rastućeg prstena Q≤|ξ|<Λ. Ako je limsup po visokim dijadičkim skalama S_K(f_band)<1/10, NS03/04 daje nastavak. Ovo je ekvivalentna formulacija te premise, ne nova nezavisna hipoteza ni bezuvjetni dokaz. Širina prstena raste s K: ne svodi se na fiksan broj susjednih ljusaka. Nema kontrole preostalog unutarnjeg rada iz same energije. Neforsirani tok može i dalje prolaziti prag na fiksnoj skali. VORTEX-DECAY01 daje komplementarnu prostornu mjeru gubitka i zasebni uvjet o Rayleighovu kvocijentu jakog vrtloga; ne tvrdimo da su te dvije otvorene premise ekvivalentne. Tlak i geometrija ostaju kodirani u solenoidalnom polju i Lerayevoj projekciji.

## 3. Lokalna provjera (izvedeno)

Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, jedan thread. local_band05.py: 32 264 egzaktne racionalne i cjelobrojne kontrole pondera, potpore, nejednakosti; 12 sintetičkih periodičkih 3D stanja-dijagnostika (tri polja i četiri para K,Λ), n=48/64, ν=.01/.003, seed 67/68, fiksni Q=K/4 za ovaj konačni test. Puna projekcija nelinearnosti, neovisna advektivna/rotacijska provjera, izravni fizikalni tenzorski rad nakon integracije po dijelovima. Maksimalni apsolutni defekt identiteta 4.5102810375396984e−17, operatora 5.232585509783639e−15; max |razlika|/cap 8.515375359512463e−6; svih 12 UV razlika nenulto, oba predznaka. Cap je vrlo konzervativan. Mreže s istim slučajnim seedom nisu isti fizički podatak, pa to nije konvergencija niti 12 neovisnih DNS putanja. Izvod nije neovisno formalno recenziran. Lokalni source SHA256 51da853936f68b1ea23f3d1230c0acb81cd0e0fdde6d140416ac40b7b85f4e70, izlaz e2a5da94ead535f65fdcf4e1f3e593b16d23c4109e69944c0dcb1353274527eb; hash udaljene tekstualne kopije treba potvrditi odvojeno.

## 4. NS04: stvarni rezultat završene kampanje

[Run 49379554462](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49379554462), 4/4 success, CI 141000 egzaktnih skalarnih kontrola. 24 originalna FT31-J polja, 72 dijagnostike, max defekt razdvajanja 5.204170427930421e−17; niti jedan uzorkovani P nije dosegnuo 0.1. Na K=8,16 high_signed ima po jednu promjenu predznaka prostorno, vremenski nijednu. K=32 n96 daje P=0 zbog reza, ne fizički nestanak repa. Na istom overlap ulazu ν=.003, T=.8, K=8:

| N³ | dt | max P | prolaz 0.1→0.2 | ∫J_a/M | ∫(J_b/M−D_G) | defekt bilance |
|---|---:|---:|---:|---:|---:|---:|
|96|.01|.266964554|.398379–.490658|−9.82e−19|.0999665332|3.34668e−5|
|96|.005|.266978627|.398396–.490647|−8.70e−19|.0999992366|7.63438e−7|
|128|.01|.265296196|.398442–.491197|−1.39e−18|.0999785483|2.14517e−5|

Integral pozitivnog normaliziranog ukupnog rada .123238918/.123259533/.123885343; viskozna rezerva .023272384/.023260297/.023906795. NS04 remote cutoff Q=(K²/8)^.2 ≈1.516 za K=8, pa je udaljeni dio ovog posebnog ulaza skoro nula već zbog spektralne strukture; ne univerzalna tvrdnja. Vremenska kvadratura prolaza se poboljšala na istom N; prostorna usporedba nije intervalna potvrda. Veliki fiksni P je korisna negativna kontrola. Četiri ZIP identifikatora i digest iz Actions metapodataka su zapisani u registration.json; ovaj ciklus pročitao je logove, ali nije ponovno preuzeo i neovisno hashirao izlazne ZIP-ove. Ne ponavljati cijelu overlap putanju.

## 5. Novi posao i globalna sinteza

CI NS05 ponovno izvršava lokalne kontrole i učitava tri zamrznuta FT31-J arhiva s izvornim SHA-256; ne pokreće novu evoluciju. 24 stanja × 4 para (K,Λ) = 96 radova, K4/6/8, Λ=20/30/40/48; Q=K/4 na konačnim periodičkim testovima. N96 i N128 ne razlučuju sve radijalne smjerove na visokim granicama: testira se ista aproksimirana putanja, ne asimptotska R³ lema. Usporediti dt i N odvojeno i zadržati oba predznaka. Kriterij: svi egzaktni algebarski checkovi i numeričke identitetske kontrole, bez zaključka o kontinuumskoj konvergenciji iz samog defekta. Nema dupliciranja NS04 niti novog native SAT izvršenja.

Pregledani su issue #416, posljednjih 20 Actions, 30 otvorenih PR-ova prve stranice, 169 workflow datoteka, RAW-SHELL 01–04, SCALE55, QUARTER56, GLOBAL_SYNTHESIS, EXIT63_PENDING, paralelni VORTEX-DECAY01 te prve tri stranice oba izvorna PDF-a 2.6 (71 i 57 stranica). Potvrđuje se njihova temeljna odluka: paket je dijagnostički podsustav, ne nova sila/elastična energija; globalni energetski pad ne isključuje lokalni rast. Novi prsten je spektralna lokalizacija, nije prostorni tlak iz FT26. Povijesni certifikati 2.03/2.22, plan 11.12. i puni R³ adapter nisu pronađeni kao upotrebljivi binarni izvori u ovom ciklusu; raniji izvještaji EXIT03 spominju kasnije prefikse 2.25/2.48, bez neovisno utvrđenih hashova. EXIT63 status i dalje djelomični uvoz. Puni H12 69.5625/128 ostaje UVJETAN prefiks; FT31-I univerzalni ostatak, UNIFORM_SCALE i R³ OPEN. Prioritet nastavlja biti potpisana međuskalna jezgra u prstenu, uz odvojeni stvarni lokalni H12/EXIT rad kad se pribave nedostajući podaci. Nema novog proof-ledger admissiona.
