# BRIDGE-MOVING-DONOR02 — monotona spektralna granica i zajednički donorski budžet
13.12.2026. Nastavak BRIDGE-FEEDBACK-COMPOSITION01, BRIDGE09–10, FEEDBACK41 i UNIFIED01. Egzaktne analitičke ograde na glatkim prefiksima R³ s dovoljnim raspadom; periodički CI audit zasebno. R³ opća regularnost OPEN. Ne tvrdi se bibliografska novost.

## 1. Definicije i egzaktna skalarna jezgra
Zadržati fiksnoskalne filtre i bilance iz COMPOSITION01: Q=K/4, H_high=18K/5, V=W−U/16, L_K=(15/16−V)1_{r≥K/4}, A_K=<u,L_Ku>/2, d_K=ν<h+z,r_K(h+z)>, P_K=J_H−d_K=I_K−d_K−A_K'. P_K ovdje nije puni kontrastni izvor. Za varijabilnu donju granicu k>0 definiraj ℳA(k,t)=∫_k^∞ A_K dK, ℳP=∫_k^∞ P_K dK, ℳI=∫_k^∞ I_K dK, ℳd=∫_k^∞ d_K dK. Integrali pretpostavljeni konačni (npr. Schwartz u na glatkom prefiksu); ne zbrajati diskretne K kao neovisne energije.
Neka dε(r)=radijalna spektralna energetska mjera (pushforward |û|²dξ/2 pod r=|ξ|), dα=r dε. BRIDGE09/10 kvantil H(k,t)=∫w dα, w=r²/(r²+k²), mobility ℓ=∫w(1−w)dα/H kada H>0, B_H=∫r²w dα. Jensen daje B_H≥k²H(1/ℓ−1). Ako H=0 na nenultom k i nema nulte energije, u=0; ne dijeliti nulom.

Za x=k/r, L(s) kao funkcija s=K/r iznosi:
0 za s<1/2; 4/3−1/(3s²) za 1/2≤s≤1; 11/12+1/(12s²) za 1≤s≤2; 15/16 za 2≤s≤4; 0 za s>4. Granice pojedinačnih točaka ne utječu na integral. S(x)=∫_x^4 L(s) ds (nula za x≥4). Egzaktno ℳA=∫S(k/r)dα, S(0)=19/6. Ispravak u BRIDGE-MOVING-RENEWAL03: 0≤L≤1, L(1)=1; prethodna tvrdnja 0≤L≤15/16 u cijelom pojasu bila je netočna. Za x≤1/2 vrijedi S(x)(1+x²)≤95/24. Za 1/2≤x≤2, S(x)≤31/8−x jer L≤1 do 2 i L=15/16 od 2 do 4; (31/8−x)(1+x²) raste na tom intervalu (derivacija −1+(31/4)x−3x²>0), pa je maksimum 75/8. Za 2≤x≤4 vrijedi egzaktno S(x)=(15/16)(4−x), čiji ponderirani maksimum je 125/18+65√13/72 =10.19945601257, pri x=(4+√13)/3>2. Izvorna konačna ograda 41/4 ostaje valjana, sada s ispravnim dokazom. Racionalna sigurna ograda <41/4=10.25 (√13<361/100). Tako
ℳA(k,t)≤(41/4)H(k,t).
Također k A_k=∫x L(x)dα≤(255/4) H(k,t), jer za x≤2 vrijedi L≤1 i x(1+x²)≤10, a za 2≤x≤4 vrijedi L=15/16 i x(1+x²)≤68. Vrijedi za R³ fizičke norme i zasebno normalizirane T³ s istim Fourierovim ponderima; ne poistovjetiti brojčane norme domena.

## 2. Donorska bilanca na pomičnoj granici
Za apsolutno kontinuiranu k(t)>0, uz regularnost potrebnu za Leibniz/Fubini (a.e. kod oštrih rezova), egzaktno
ℳP(k(t),t)=ℳI−ℳd−(d/dt)ℳA−k'(t)A_{k(t)}.
Na [s,t]:
∫(ℳP+ℳd)=ℳA(s)−ℳA(t)+∫ℳI−∫k'A_k.
Pomična granica ne stvara energiju. Kad k raste, posljednji član je nepozitivan; kad pada, povrat već uklonjenih pojaseva treba računati. Na BRIDGE09 intervalu A_crit>h>0, jedinstveni glatki kvantil k_q(t) zadovoljava H(k_q(t),t)=h. Odaberi monotoni running maximum k_*(t)=max_{s≤r≤t} k_q(r). Lokalno AC, H(k_*,t)≤h i k_*'≥0 a.e. Stoga za SVE spojene podintervale te monotone granice
∫_s^t(ℳP+ℳd)≤(41/4)h+∫_s^t ℳI.
Nema resetiranja donorske zalihe pri novim skalama. Za originalnu nemonotonu kvantilnu granicu dodatni sigurni gornji trošak je (255/4)h ∫_s^t [−(log k_q)']_+; taj integral nije univerzalno kontroliran.
Ograda je za POTPISANI integral, ne za ∫∫(P_K)_+ ili ∫(ℳP)_+. Na uniji pozitivnih izleta treba dodatno platiti ponovno punjenje ℳA na međuprostorima, odnosno odvojeno kontrolirati negativni rad na njima. Uvjetno ako je ∫ℳI omeđen iznad, onda je potpisani impuls plus stvarni viskozni trošak omeđen iznad. Nije dokazano da to vrijedi proizvoljno. Running max ne daje sam po sebi kontrolu kvantilnog toka ili svih J_a+J_c.

## 3. Veza mobilnosti s istim viskoznim budžetom
Iz COMPOSITION01, za radijus r, d_K je 2ν r³ dε koeficijent s integrandom ψ(s)=(1−19s²/16)V(s) na 0<s≤5/8; ovdje ψ≥0. Definiraj c(x)=∫_x^{5/8}ψ(s)ds za x≤5/8, inače 0. Egzaktno ℳd=2ν∫r² c(k/r)dα. c(0)=2804057/5898240.
Za svaki a≥8/5, c_a=c(1/a)≥0, na r≥a k vrijedi c(k/r)≥c_a. Budući da w≤1 i ∫_{r<a k}r²w dα≤a²k²H,
ℳd≥2ν c_a [B_H−a² k² H]_+ ≥2ν c_a k² H [1/ℓ−1−a²]_+.
Primjeri: c_2=312857/5898240, c_3=3125771/17694720, c_4=1455857/5898240, c_8=529283/1474560. Uzmi maksimum valjanih donjih ograda, ne zbrajati iste viskozne rezerve. Ovo je dio crossing budžeta, ne dodatna fizička disipacija.
Na monotonoj granici k_* zajedno:
∫_s^t ℳP + 2ν c_a ∫_s^t k_*² H(k_*,r)[1/ℓ(k_*,r)−1−a²]_+ dr ≤ (41/4)h+∫_s^t ℳI.
Ovo spaja FEEDBACK41 donorsku obnovu, BRIDGE10 mobilnost i RAW apsorpciju na istom funkcionalu. H(k_*,t) ne smije se zamijeniti h u donjoj ogradi (može biti znatno manji). Za originalni kvantil H=h uz korekciju za pad granice iz §2. Dimenzije R³: H,ℳA L_phys^4/T², ℳP,ℳd,ℳI L_phys^4/T³, k L_phys^-1. Nikakva apriorna konačnost obnove nije izvedena. Preostaje kontrolirati potpisanu ℳI i J_a+J_c bez kružne premise.

## 4. Izvršena egzaktna provjera i svježi CI
Lokalno izvršen Python Fraction verifier: 500 determinističkih sintetičkih radijalnih mjera, svaka 12 pozitivnih racionalnih radijusa i težina, 4 praga a po mjeri; svih 2000 kombinacija prolazi obje viskozne nejednakosti, uz 500 provjera donorske zalihe, rubne ograde i Jensenove nejednakosti. Ovo nisu realizirane NS putanje niti DNS, analitički dokaz iznad ne ovisi o testnim primjerima. Odabir pragova i seeda samostalan.
Stvarni CI run 49165229304 UNIFIED01: 8/8 DNS + smoke success. Posljednji reverse96, job 151243219028, dt=.0025, T=.2: E=.9841551543371214, C=4.202386140907366, maxQ=2440.9173143150256, max rubni Q udio .013910236677254934, tail screen false; 0 negativnih RAW uzoraka i 0 pozitivne neto donorske obnove na svim pet K, 105 dijagnostika, max donor defect 9.3892e−17, max RAW defect 1.11023e−16. 64³→96³ maxQ raste ~.9625%, ali kriterij repa .001 nije prošao. Bez tvrdnje o prostornoj konvergenciji.
LOCAL-DONOR02 run 49164207968: 3/6 success pri pregledu, 192³ (+/−) i 256³ u tijeku. K=6, T=.08, ν=.002: 96³ dt=.000625 positive_work=.019180472519406754; 128³ dt=.000625 .000029878393756740335; 128³ dt=.0003125 .00003005108942902528 (relativna promjena +.578% prema grubljem 128³). Positive_renewal=0 za sve tri na K6; signed_renewal na finom 128³ −.5916662591295819; signed_work −.07574189052618027. K4 fine positive_work=.00026496428203162914, positive_renewal=.002081984268321114. Tail screen false za sve tri, nema zaključka o kontinuumskom nestanku napajanja. Sažeci stvarnih job logova 151239850448,151239850311,151239850457; ne tvrdi se replay cijelih artefakata ili provjera nove kontinuumske kompozicije na tim putanjama.
Izvori: COMPOSITION01 blob 19491bb557580365356056a3e2ea12c82108b7d4, BRIDGE10 blob 802bf222ed0e760a3abfe89942e6c104bc6f699c; HEAD početak 276b601960b9242d0c7fac918d4ddf22e465f055, prije upisa 1eeb522629cc11cadfef8c28dc79937581ab6bf6. Ne prepisivati paralelne nalaze. Bez novog native dispatcha, DNS, promjene rasporeda ili PDF-a. Sljedeće: mjeriti ℳI, ℳP i ℳd preko K na spremljenim istim poljima, kvantificirati integracijsku i repnu pogrešku, testirati neto obnovu preko više ciklusa. R³ OPEN.
