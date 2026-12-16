# 16.12.2026 — CORE ADAPTIVE-RECORD-TAIL30
Polazište stvarni main 4643be011dcee439e8fe4a2753d786a35e545317 (6.43R). Nadogradnja iste P0 obveze, ne nova nezavisna lema koju treba zatvoriti. Ne tvrdi se bibliografska novost.

## Egzaktno: rekordno adaptivni energetski prag uz konačnu cijenu pomicanja
Na glatkom dovoljno opadajućem nestlačivom neforsiranom NS prefiksu R³, ν>0, e=|u|²/2, E=∫e, Y=∫|∇u|², Q=∫e², E'=-νY, E0,Q0,Y0>0. r(t)=log(max_{s≤t}Y(s)/Y0), τ(x) prvo dosezanje x. Označi q(x)=Q(τ(x))/Q0. Iz 6.37R (isti C_*, c0=ν⁸Y0/(2 C_* Q0²)>0) na svakom dosegnutom intervalu [l,h], 0≤l<h:
    c0 ∫_l^h exp(x)/q(x)² dx ≤ E(τ(l))−E(τ(h)).
Isti dokaz radi za l=0, h proizvoljan (rekordni dr=2bY dt, b≤C_* Q²/(ν⁷Y)); nerecordni gubici samo povećavaju cijenu. Dakle ∫_0^h exp(x)/q(x)² dx ≤ E0/c0 uniformno po h.

6.43R koristi fiksni a u Q_a=∫(e−a)_+², R_a=Q_a+Q0+2aE, A_a=log(R_a/(2Q0)), R_a≥Q+Q0, G_a=∫_{e>a}|∇e|², W_a=∫(e−a)_+|∇u|², P_a=−∫(e−a)_+u·∇p. Sada dopusti a=a(r(t))>0, nepretpostavljajući monotonost Q ili volumena. Parcijalna derivacija pri fiksnom polju:
    ∂_a R_a=2[E−∫(e−a)_+]=2∫min(e,a) ∈[0,2E].
Lančano pravilo (pozitivni dio na kvadrat je C¹) daje
    dA_a/dt = 2[P_a−νG_a−ν(W_a+aY)]/R_a
              + (∂_a R_a/R_a) a'(r) r'(t).
Ovo je stvaran dodatni nenegativni član za rastući prag, ne fizikalna produkcija. r je lokalno apsolutno kontinuiran, konstantan izvan rekordnog skupa a.e.; zamjena varijable po running maximumu koristi Q(τ(x)) za a.e. x. Platô razine imaju nultu Lebesgueovu mjeru u x.

Neka a(x)≥0 bude lokalno C¹, a'≥0, s
    J_a=∫_0^∞ a'(x)² exp(−x) dx <∞.
Na bilo kojem dosegnutom prefiksu:
    ∫ (∂_a R_a/R_a) a'(r) r' dt
    ≤ (2E0/Q0) ∫_0^h a'(x)/q(x) dx
    ≤ (2E0/Q0) sqrt[(E0/c0) J_a] = C_move.
Prva nejednakost koristi R_a≥Q+Q0≥Q; druga Cauchy–Schwarz s exp(x/2)/q i a' exp(−x/2). Ograda je uniformna i ne treba pretpostaviti slom. Isti bound vrijedi za ponder w_L∈[0,1].

Posebno odaberi a(x)=a0 exp(x/2)/(1+x/2), a0=Q0/E0 ili bilo koja pozitivna referenca dimenzije e. a'(x)=a0 exp(x/2) x/[4(1+x/2)²]≥0. Supstitucijom z=1+x/2 dobiva se
    J_a=(a0²/2)∫_1^∞ (z−1)²/z⁴ dz = a0²/6.
Prag raste približno kao sqrt(Y_record/Y0)/log(Y_record/Y0) i kvadratna cijena pomaka je konačna; nije samo polinom u log-rekordu. C_move=(2E0 a0/Q0)sqrt[E0/(6c0)]. Dimenzije: a i a' imaju L²/T², J_a kvadrat te dimenzije, E0/c0 bezdimenzijski, C_move bezdimenzijski. Nema vremenskog deriviranja Fourierova ili izvornog amplitudnog reza iz 6.40R, samo eksplicitni testni rez a.

## UVJETNO: ista potpisana blokovska obveza s pokretnim testnim pragom
Uniformna točkasta 6.43R ograda u a ostaje valjana za a(r(t)):
    A_a' ≤ 2[P_hi,a−(1−θ)νG_a−ν(W_a+aY)]/R_a
           +C_rem(1+Y/Y0) + (∂_a R_a/R_a)a'(r)r'.
Za θ∈(0,1), iste m,K, P_hi,a i C_rem kao 6.43R; C_fin=C_rem(T+E0/(νY0)). Za dosegnuti [L,2L], w_L=clip((2L−r)/L,0,1), B_hi,adapt(L) integral prvog člana puta w_L. Iz Fubini, A=log[(Q+Q0)/(2Q0)]≤A_a i C_move:
    Abar_L≤A_a(0)+B_hi,adapt(L)+C_fin+C_move.
    D(L)≥(c0/4) L exp[3L/2−2(B_hi,adapt(L)+A_a(0)+C_fin+C_move)].
A_a(0)≤log(1+a0E0/Q0), fiksna konstanta. Dakle B_hi,adapt(L)≤3L/4+0.5 log L+C na neograničenom nizu dosegnutih L uz isto konačno C bi bilo dovoljno za H¹ nastavak, bez dodatne rastuće logaritamske kazne za pomicanje praga. Sama ta potpisana ograda NIJE dokazana; moguće je da rez uklanja korisne negativne doprinose. Nema dokaza dominacije nad fiksnim rezom niti nad kubičnim putem.

## EGZAKTNO: adaptivni rez ne skriva veliki Q na većini rekordnih razina
Iz 0≤Q−Q_a≤2aE (6.43R), f(x)=1−Q_a(τ(x))/Q(τ(x))∈[0,1], za gornji a(x) i dosegnuti [L,2L]:
    ∫_L^(2L) f(x)² dx
    ≤ 4(a0 E0/Q0)² D(L)/[c0 (1+L/2)²].
Stoga relativna mjera razina s izgubljenim udjelom f≥δ>0 najviše je desna strana / (δ² L). U hipotetskom slomu ona ide u nulu; čak bez pretpostavke sloma vrijedi uniformno D(L)≤E0. Ovo ne daje vremensku kontrolu B_hi niti govori da je visokofrekvencijski tlak mali. Samo pokazuje da je odabrani testni prag matematički kompatibilan s očuvanjem koncentracije na rekordima. Integrali po rekordnim razinama, ne po fizičkom vremenu ili prostornim stanicama.

## Numerički status i anti-loop
Run 49648202110 GEOMETRIC23 12/14 success, preostali jobovi 152913392574 TG128 i 152913396435 ABC128 aktivni; 49654108754 EVENT26 10/12, 152934605863 TG128 i 152934606020 ABC128 aktivni. UNIFIED25 17/17 (49649696068), IMPULSE24 10/10 (49648784770), EPSILON27 1/1 (49660793690), DIRECT22 21/21 (49644826740). Ukupno 71/75 poslova završeno uspješno. Listing artefakata potvrđuje GEOMETRIC23 vortex128 16950110521, job 152913392217. Ovo je novi rezultat od audita 29, ali već autentificiran i obrađen u 6.43R (ne računati kao drugi replay). Neovisno pročitan FINAL log: E=3.168240322→2.917637094, Q=245.746867406→124.716130944, V_eff=10.131828932→16.930879526, 1290 koraka, τ=12, Re480. 6.43R navodi Ymax/Y0=2.35973683, tail .039134; cijena prvog udvostručenja na 64/96/128³ .167798230/.165580958/.165208878, drugo nije dosegnuto. T³ sredine, ne koristiti R³ c0. Nema novih binarnih preuzimanja, novih DNS, nezavisnog dt refinementa, intervalnog certifikata ni punih polja. Nije moguće iz arhivskih skalara rekonstruirati a-adapt P_hi. Budući dijagnostički korak samo ako postojeći poslovi ne daju potrebne članove: na istoj putanji spremiti r, a, Q_a, ∫min(e,a), G_a, W_a, P_hi,a i korekciju projekcije; provjeriti cijeli potpisani ledger i zasebno dt. Ne duplicirati aktivne 128³ grane.
P0: potpisana vremenska ograda na proizvoljnoj R³ putanji i dalje otvorena. Global R³ OPEN. Ovaj izvod je analitički; nije numerički testiran na punim poljima.
