# 16.12.2026 — CORE RECORD-TAIL-GAP31
Polazište potvrđen main 82f27ac44f57edc47a8337765f294fb5c14e2be5 (ADAPTIVE30), orkestar 6.43R 4643be011dcee439e8fe4a2753d786a35e545317. Isti P0. Nova posljedica postojeće cijene rekorda: adaptivni rez ne može sam proizvesti asimptotsko poboljšanje punog potpisanog budžeta. Bez bibliografske tvrdnje.

## EGZAKTNO — asimptotska podudarnost punog i adaptivnog log-Q budžeta
Na glatkom opadajućem neforsiranom R³ NS prefiksu, ν>0, e=|u|²/2, E=∫e, Y=∫|∇u|², Q=∫e², E'=-νY, E0,Q0,Y0>0. Koristimo postojeću cijenu 6.37R / ADAPTIVE30, s c0>0:
    ∫_L^(2L) exp(x)/q(x)² dx ≤ D(L)/c0,
    q(x)=Q(τ(x))/Q0, r(t)=log(max_{s≤t}Y(s)/Y0),
    D(L)=E(τ(L))−E(τ(2L)), τ(x)=prvo dosezanje.
Neovisni dokaz 6.37R ovdje se ne ponavlja; svi zaključci koriste taj ulaz.

Neka a(x)=a0 exp(x/2)/(1+x/2), a0>0 dimenzije e. R0=Q+Q0, R_a=∫(e−a)_+²+Q0+2aE. A=log(R0/(2Q0)), A_a=log(R_a/(2Q0)). Ovdje a u A_a(t) znači a(r(t)). Točkasto 0≤R_a−R0≤2aE, pa
    0≤A_a−A≤log(1+2aE/R0)≤2aE/Q.
Zato na dosegnutom bloku [L,2L], L>0,
    0≤Δbar_L := (1/L)∫_L^(2L) [A_a(τ(x))−A(τ(x))] dx
      ≤ (2a0 E0/Q0) sqrt[D(L)/(c0 L(1+L/2)(1+L))] = δ_L.
Dokaz: Cauchy–Schwarz na exp(x/2)/q(x) i 1/(1+x/2); egzaktno ∫_L^(2L)(1+x/2)^(-2) dx = L/[(1+L/2)(1+L)]. Budući da D(L)≤E0, δ_L=O(L^(-3/2)) bez ikakve pretpostavke monotonosti Q. Na hipotetskom konačnom H¹ slomu D(L)→0 pa je još o(L^(-3/2)). Omjeri su bezdimenzijski.

Definiraj w_L(t)=clip((2L−r(t))/L,0,1), integrali do τ(2L), G=∫|∇e|², W=∫e|∇u|², P=−∫e u·∇p. Adaptivni G_a,W_a,P_a kao ADAPTIVE30. Fizički puni potpisani integrali (bez dodatne cijene pomicanja)
    J0(L)=∫ w_L 2[P−νG−νW]/R0 dt,
    Ja(L)=∫ w_L 2[P_a−νG_a−ν(W_a+aY)]/R_a dt,
    M_a(L)=∫ w_L (∂_a R_a/R_a) a'(r)r' dt.
J0=bar A (A(0)=0), Ja+M_a=bar A_a−A_a(0), Fubini po prvim dosezanjima i lančano pravilo. Stoga egzaktno
    Ja(L)−J0(L)=Δbar_L−A_a(0)−M_a(L).
ADAPTIVE30 daje 0≤M_a≤C_move. Dakle
    −A_a(0)−C_move ≤ Ja−J0 ≤ −A_a(0)+δ_L.
Uz hipotetski neograničen r na konačnom T, w_L→1 na svakom fiksnom t<T, nenegativni pomak je integrabilan, pa dominirana konvergencija daje M_a(L)→M_a,total. Slijedi Ja−J0→−A_a(0)−M_a,total (konačno). Ovo je kontrola cijelog potpisanog budžeta, jača od samog malog izgubljenog udjela Q iz ADAPTIVE30. Preraspodjela testnog reza sama po sebi ne može riješiti asimptotski rekordni problem; nema nove neovisne premise.

## UVJETNO — gdje se stvarno može popraviti B_hi
Za fiksne 6.40R m,K,θ i točkasti test a(r), definiraj S_a(L)=∫ w_L 2[P_m,a+P_lo,a−θνG_a]/R_a dt; S0 analogno a=0. Tada Ja=B_hi,adapt+S_a, J0=B_hi+S0. Egzaktno
    B_hi,adapt−B_hi = Δbar_L−A_a(0)−M_a−(S_a−S0).
Gornja ograda S_a≤C_fin iz 6.43R ne daje donju ogradu S_a; ne može se tretirati kao apsolutno integrabilan samo iz Younga. Ako bi se visokorezni kriterij poboljšao za neograničen iznos, to mora biti zbog promjene odbačenog potpisanog sporog rada/disipacije, ne zbog promjene log-Q funkcionala na rekordima. Ne tvrdi se da je B_hi,adapt uvijek bolji ili lošiji. Sljedeći dijagnostički prioritet: mjeriti Ja,J0,S_a,S0,M_a na istoj putanji, uz zasebni potpisani tlak i Galerkin correction; ne tražiti novu definiciju K ili nova imena kriterija. P0 i dalje stvarna vremenska ograda ili nesumabilna energetska cijena.

## NUMERIČKI — novo dovršeni TG128, bez dvostrukog brojanja
EVENT26 run 49654108754 job 152934605863 artifact 16953082091 (2026-12-16 02:00:17 UTC), GEOMETRIC23 run 49648202110 job 152913392574 artifact 16953164650 (02:05:40 UTC). Oba FINAL loga čitana; identični E,Q,Y endpoints, 2772 koraka, sign−, Re960, seed17, tau=12, isti Kmax i ista korekcija: tretirati kao jednu putanju s dvjema dijagnostikama, ne neovisne potvrde. Artefakt metapodaci provjereni, ZIP sadržaj/CRC/SHA nisu ponovno preuzeti. Stare 64/96 vrijednosti iz FINAL logova korištene samo kao referenca mreže (6.42R ih već obrađuje).

| N | tau up | tau down | Q(T)/Q0 | Y(T)/Y0 | max tail enstrophy | ∫ numerical log-Q correction |
|---|---:|---:|---:|---:|---:|---:|
|64|6.8156692|10.1499792|.75979854|11.35077875|.34830422|−.03817080|
|96|6.8291028|9.9961397|.76412988|11.57681861|.22389922|−.02146716|
|128|6.8376571|9.9093669|.76678692|11.35999334|.13622920|−.01038275|

128³: E(T)/E0=.90457609, log-Q endpoint error −3.4333e−6 (diskretni ledger, ne kontinuumska pogreška), max R=1.84513, Kmax=.19191725 pri tau=8.5416667. Bracket up [6.8333333,6.875], down [9.875,9.9166667]. Down se 96→128 pomaknuo .086773 (više od 2 sample koraka .041667); 128 rep 13.62% znatan. Korekcija apsolutno .01038 nasuprot fizičkom pozitivnom log budžetu .04994236; ne zanemariti. Y(T)/Y0 ne raste monotonije s N. Nema neovisne dt studije, punih polja ni kontinuumskog certifikata.

EVENT26 interpolirani Mdot rast/pad: termini [2Pdot_pressure,2Pdot_motion,2Pdot_gradient,−3νGdot,−νCdot]. Up: [−767695.713,−369163.158,+1666137.073,−82175.803,−32187.460], zbroj +414914.940. Down: [−2988483.472,−1760225.300,+4419743.066,−143241.730,−93206.499], zbroj −565413.935. Omjer pozitivnog gradijentnog člana prema zbroju apsolutnih ostalih: 1.331608 up, .886581 down. Oba prijelaza isti obrazac predznaka; promjena dominacije, ne univerzalno gašenje jednog člana. Fizički M>0 epizoda postoji na sve tri mreže usprkos konačnom Q padu. Na 16³ particiji I_uncancelled=.03324421, I_cancellation_bound=.002785854, max K identity error 1.6653e−16; face quadrature errors zasebni i znatni. Pozitivni K uz nepozitivni M .2422145 udjela uzoraka prema event summary (ne kontinuumska mjera vremena). Zaključak ne pretpostavlja monotonost ni univerzalni redoslijed događaja.

## Status / odluka
GEOMETRIC23 13/14, EVENT26 11/12; ABC128 jobovi 152913396435 i 152934606020 aktivni. UNIFIED25 17/17, IMPULSE24 10/10, EPSILON27 1/1, DIRECT22 21/21: ukupno 73/75. Nema novog dispatcha ni duplicirane DNS. Novi korak je gornja egzaktna ograda razlike budžeta i audit novih logova. Nema podataka za rekonstruirati S_a ili B_hi,adapt iz ovih skalara; sljedeći prioritet je potpisani slow/high ledger i neovisna dt provjera, ne još jedna preparametrizacija. Global R³ OPEN.
