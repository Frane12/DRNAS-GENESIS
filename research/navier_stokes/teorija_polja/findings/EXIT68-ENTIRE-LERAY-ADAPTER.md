# EXIT68 — cijeli Lerayev adapter i kontrola miješane konvolucije

13.12.2026. | Nastavak EXIT67 #412. Isti A=.2, nu=.08, T=2.4, trogaussovski početni podatak. Javni zapis prema prethodnom odobrenju vlasnika. Fourier (2π)^−3; L2 označava L2 Fourierova polja. Naslijeđene EXIT65–67 ograde i intervalni backend ostaju eksplicitne pretpostavke. Nema novog punog DNS-a, formalne verifikacije ili dokaza opće regularnosti.

## Cijeli projektor

Q(a,b)=P div(a⊗b+b⊗a)/2, L=∂t−νΔ. P_S(k)=I−kk^T∫_0^S exp(−s k·k) ds je cijela funkcija kompleksnog k. Na realnom k≠0, P_S−P=exp(−S r²)kk^T/r². P_S je kontrakcija, ali pomoćni ulazi nisu solenoidalni. Q_S zamjenjuje samo projekciju u simetričnom stresu. Točan Q simbol ≤r/2 puta umnožak normi dvaju kompleksnih ulaza; longitudinalni ostatak Q_S−Q ≤ r exp(−S r²) puta konvolucija magnituda. Cauchy daje točkastu ogradu konvolucije L2(a)L2(b). Radijalno:

χ^j((Q_S−Q)(a,b)) ≤ 2π Γ((j+4)/2) S^(-(j+4)/2) L2(a)L2(b), j≥0.
L2((Q_S−Q)(a,b)) ≤ (9π³/[4(2S)^5])^(1/4) L2(a)L2(b).

Za regulariziranu hijerarhiju Ld1=−Q(H,H), Ld2=−2Q(H,d1)−Q(d1,d1), Lz=−2Q(H,d2), Ly=−2Q(d1,d2)−2Q(H,z), primijeniti bilinearnu razliku s točnim Q, zatim longitudinalnu pogrešku na regulariziranim ulazima. Toplinski faktor κτ^−1/2, κ=(2eν)^−1/2; panelne težine 2Δ/(sqrt(jΔ)+sqrt((j−1)Δ)) i 2sqrt(Δ) na trenutnom panelu. χ0 i L2 propagiraju se zasebno. Za H iz U0<.823 i Parsevala L2(H)^2≤.823/(2π)^3. Za NH iz EXIT65 Gram G_alpha, razdvajanje kugle i vanjskog dijela daje L2(NH)^2 ≤ π/5 L2(H)^4 R^5+(2π)^(-3/2)G_alpha exp(−αR²)/R². Min po α,R. L2 ostalih korekcija Youngom. Za H,d1 minimum naslijeđenih pozitivnih normi i EXIT67 rekonstrukta plus njegove dokazane uvjetne pogreške; za d2,z,y samo EXIT65 pozitivni omotači. Fraction s racionalnim gornjim zaokruživanjem. S=64: uniformne χ0 pogreške same zamjene d1,d2,z,y ≤.000012216,.000027273,.000045032,.000083977. Vanjski P ostavljen točan za d2^sharp, S=12: .000622837297429.

## Potpisana rešetkasta konvolucija na R³

B=d1_S. Za k=x+iy, |y|=δ, r=|x|, ||P_S||≤1+(1+Sδ²)exp(Sδ²). Gaussovi polinomi iz EXIT63 daju omotače:
H: C_H(r+δ)exp(−r²/2+B_Hδ²+√2δ);
B: T[1+(1+Sδ²)exp(Sδ²)](g2(r+δ)^2+g1(r+δ))exp(−r²/4+B_Bδ²+√2δ).
C_H<.068256, B_H=1.317, B_B=.8505, g1<.005021531, g2<.001445857. Iz devet uređenih parova, amp≤C A² σ_i³σ_j³ L_min^(-3/2) exp(−dist²/(2L_max)); d≤dist/L_min, v≤1/L_min, beta maksimum na krajevima vremena. Radijalni momenti daju L1 omotače M_H(δ),M_B(δ). Poissonova sumacija uz pomak konture u smjeru nenultog dualnog vektora daje faktor exp(−2πδ|m|/h). Broj vektora ||m||∞=n je 24n²+2; zbroj ≤ E=24 q(1+q)/(1−q)^3+2q/(1−q), q=exp(−2πδ/h). Za vanjski točan Q i izvor F=−2Q(H,B)−Q(B,B), χ^-1 pogreška beskonačne rešetke ≤ E[M_H(δ)M_B(δ)+M_B(δ)^2/2]. Vrijedi za kontinuirani izlaz, ne samo izlazne čvorove. Odsjeći prvi rešetkasti i drugi prevedeni argument na ||p||∞≤L. Ulazni diskretni rep omeđen zbrojem (24n²+2)(√3 hn)^j exp(−a h²n²), n>L/h, geometrijski omjer iz prvog člana; kontinuirani rep drugog argumenta Gaussovom rekurzijom. Diskretna puna masa ≤ (h+sqrt(2π/a))³ puta supremum polinoma s pola Gaussove težine. mpmath.iv 50 znamenki. Nije certificirano kasnije izlazno odsijecanje niti FFT zaokret.

## Vremenska kvadratura i egzaktno definirana nova referenca

Na čvorovima B_GL24 koristi točnu pozitivnu Gauss–Legendreovu kvadraturu u unutarnjem vremenu. Na disku radijusa 2.4 oko t/2, kompleksni parametri iz EXIT67 daju Re L≥1.232, Re B_eff>.3, |Im c|<.2, |beta|<.76, |d|<1.41, sumarni koeficijenti <1 za r² i <3 za r. |heat G|≤exp(.4)(r²+3r)exp(−.125r²). GL24 egzaktan do stupnja 47; Cauchy ostatak ≤4T 2^−48 puta omotač. P_S na realnom k je kontrakcija. χ0 i diskretna masa ostatka propagirane kroz finite-lattice Q, bez pretpostavke o FP evaluaciji čvorova.
Definirati F_{h,L,i} iz konačne rešetkaste konvolucije H(t_i),B_GL24(t_i) i točnog vanjskog P, s oba ulaza odrezana kako je gore navedeno, za sve k∈R³. Između čvorova F_Δ linearno interpolira F_{h,L,i}; W_2(t)=∫_0^t heat(t−s)F_Δ(s) ds, egzaktni toplinski integral afine funkcije. Matematička definicija ne ovisi o evaluaciji svih čvorova.
χ^-1(F'')≤χ0(H'')χ0(B)+2χ0(H')χ0(B')+χ0(H)χ0(B'')+χ0(B')²+χ0(B)χ0(B''). H_j Gaussovi momenti, B'=νΔB+N_S(H), B''=ν²Δ²B+νΔ N_S(H)+(N_S(H))'. N_S normna ograda iz Gram NH i longitudinalne korekcije po j; (N_S(H))' koristi sigurni faktor 1 (ne .5): χ0≤2ν(H1 H2+H0 H3). Linearni ostatak Δ²/8 sup χ^-1(F''); heat faktor 2sqrt(T)κ.

S=12, h=.125, L=9, δ=.8, Δ=.02: unutarnji P pogreška .000622837297429, rešetka i rep .0000282251333734, GL24 .000000004034199, vrijeme .000179984137972; ukupno ||d2−W_2||χ0<.000832 uniformno do T=2.4. Ostavlja >.002168 za dokaz ||W_2−d2_tilde_EXIT66||χ0. Novi W_2 nije evaluiran na kompletnoj finoj rešetki; ta usporedba i zaokruživanje ostaju otvoreni. Za S=16,h=.1,L=9,δ=.8,Δ=.01 ukupno <.000402 uz skuplju i drugačiju rešetku. Nema zatvaranja d2 premise.

## Izvršeni numerički pokusi

Puni simetrični stres, točan vanjski P. N24/.75/.12: slaganje s starom d2 nodalnom formulom <2.36e−18 u χ0. Na 48³/h=.375/Δ=.12, S=12: max d2 razlika prema točnom P (isti diskretni problem) 1.07248e−5; razlika prema staroj trilinearnoj rekonstrukciji 5.01773e−4. N64/.25/.12: 1.15424e−5 i 5.47927e−4. N64/.25/.06: 1.15453e−5 i 5.48918e−4. Uzorkovane razlike na zadržanim modovima; mreže i rezi nisu potpuno usklađeni. Nema tvrdnje konvergencije ni da je evaluirana fina W_2 referenca. Negativna kontrola za S=12, N48, t=2.4: izostavljanje člana divergencije korištenjem rotacijskog prečaca daje 6.18250e−6 u χ0 izvora; s korekcijom P[(H+B)div B] defekt 6.19e−18. Nije izvršena puna NS putanja, samo prisiljene linearne korekcije.

## Status

Sljedeće certificirati izlaznu usporedbu W_2 i stare d2 rekonstrukcije (rotacija, divergencija, svi repovi, zaokruživanje), zatim z,y. Izbor S,h,L,δ,Δ istraživački je izbor. Puni lokalni reprodukcijski ZIP s kodom, JSON-ima, logovima i SHA256 popisom je zaseban; ovdje javno nalaz i skalarni replay. Nema nove vanjske stručne recenzije, native Corea, općeg R³ dokaza ni main mergea.
