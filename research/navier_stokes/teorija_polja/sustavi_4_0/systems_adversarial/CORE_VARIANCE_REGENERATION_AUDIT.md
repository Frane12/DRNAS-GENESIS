# DRNAS CORE — neovisni audit memorije regeneracije varijance i visokih trijada
30.12.2026. **PASS za egzaktni zakon, selektivni kriterij i izvođenje frekvencijskih rezova ispod. Gornja ograda preostalog J OTVORENA.** 
Nastavlja CORE_MILLER_TRIAD_RADIAL_AUDIT.md. Neovisna provjera devet stranica paralelnog izvoda DRNAS_Regeneracija_varijance.pdf, bez preslikavanja njegova numeričkog PASS-a u dokaz. R³, ν>0, N=−Π[(u·∇)u], L=−Δ, Λ=√L. U=||u||₂²,Z=||∇u||₂²,C=||Λ^1/2 u||₂²,A=||Lu||₂²,D=||Λ^3/2 u||₂²,Q=UZ,V=Q−C²,v=V/Q,W=Cv,P_j=〈Λ^j u,N〉. Svi identiteti na jednom stvarnom glatkom prefiksu.

## 1. Eksplicitni momentni kvadrati i potpuno zatvoren toplinski dio
Uvedi a=Z/C, α=C³/(UZ²), β=1−3C²/Q=v−2αa.
W′/2=P_W−νB, P_W=αP₂+βP₁, B=α(A+Z²/U)+βD.
Izravno otvaranje kvadrata:
B=α||(L−aΛ)u||₂²+v||Λ^1/2(Λ−a)u||₂²+v²Z²/C.
Naime, drugi kvadrat je D−Z²/C, prvi A−2aD+a²Z, a preostali konst. zajedno daju αZ²/U. Puni tlak ostaje u istome N. 
F=W²/4, R_W=WB−Z²v³≥0. 
**F′+νZ²v³+νR_W=W P_W.**
Ovo je jedna fizička bilanca, ne dodatni energetski fond.

Dodatna neovisna kratka provjera: neka r=|k|/√(Z/U) pod kinetičkom spektralnom vjerojatnošću |û|²dk/U. η=E r, E r²=1, ζ=E r³, κ=E r⁴, y=ηζ−1. Tada v=1−η², y≥0 i κ−ζ²≥0 po Cauchyju. Iz momentnih bilanci
WB/Z²=ηv[(1−3η²)ζ+η³(1+κ)].
Oduzmi v³ i rastavi:
R_W/Z²=v[v y+η²y²+η⁴(κ−ζ²)]≥0.
Posebno y=η E[r(r−1/η)²], η²y²+η⁴(κ−ζ²)=η² E[r²(ηr−1)²]. To su stvarne momentne devijacije, ne slobodni skalari.
Za H¹ početak lokalno C_tH¹∩L²_tH² osigurava kontinuirane U,Z,C i integrabilne B,P_W na kompaktnom prefiksu; može i početi na stvarnom pozitivnom rezu. Nulti fluid je trivijalan. Nenulti L² fluid ima C>0 i V>0, jer ne može imati spektar samo na jednoj sferi.

## 2. Cijeli zbroj potpisanih trijada, ne pojedinačna apsolutna napajanja
Za k+p+q=0, w(r)=αr²+βr, T_{k←p|q}=−Re[i(p·û(q))(û(k)·û(p))]. Zamjenom k,p znak T se preokreće (q·û(q)=0). Na simetričnom skupu Ω doprinos P_Ω je integral [w(|k|)−w(|p|)] T/(2(2π)^3/2). Direktni tlačni rad je nula u solenoidalnom testnom polju; pri vremenskoj evoluciji nikad se ne zamjenjuje N sirovim G.
Za l=min triju radija, M₀=max, modul integranda prije prefaktora ≤l(2αM₀²+|β|M₀)∏|û|. Kad je q najmanji koristi se ||k|−|p||≤|q|; inače |p·û(q)|≤min(|k|,|p|)|û(q)|. 
Za L(h)=(2π)^(-3/2)∫_{|k|≤h}|k||û|≤c h^1.5√Z, c=1/(√6 π), dva veća radija r,s≥M₀/2 daju M₀²≤4rs,M₀≤2√(rs). Cauchy u druga dva moda, tri izbora za najmanji i prefaktor 1/2 daju
|P_Ω|≤6(2αZ+|β|C)L(h)≤24 C L(h) za l≤h.
To je univerzalno za bilo koji simetričan podskup, uključujući dijadne rezove. Račun čuva znak cijelog izvora; apsolutni bound koristi se samo na odabranim plaćenim sektorima.

## 3. Zajednički sat i frekvencijska eliminacija, sa samo jednim budžetom
Definiraj H(t)=ν⁴+F(t)+(ν/4)∫₀ᵗ WB, g=W/H. Iz §1
(log H)′=g(P_W−3νB/4), g≤min(ν^-2,4/W).
Niski rez ℓ₁=(ν√Z/(24c U₀ C g))^(2/3). Tada g|P_low|≤ν Z/U₀. 
Druga univerzalna ocjena: L(h)≤c₂ h^2.5√U_h, c₂=1/(√10 π), U_h=∫_{|k|≤h}|û|². Za h≤a/2, ||(Λ−a)u||₂²=a² Uv daje U_h≤4Uv. Stoga g|P_low|≤48 c₂ Cg h^2.5√(Uv). Uz
ℓ₂=min(a/2,(ν Z/(48c₂ U₀ Cg√(Uv)))^(2/5)), ℓ=max(ℓ₁,ℓ₂)
cijeli veći niski sektor L₀ s l≤ℓ plaćen je **jednom**, ∫g|P_{L₀}|≤(U₀−U(t))/(2U₀)≤1/2. Ne zbrajati plaćanja za oba reza.

Preostale trijade razvrstaj u disjunktne dijadne pojaseve K≤M₀<2K. Dva veća radija u S_K=[K/2,2K). Za K≥4a, r≥2a pa 2αr²+|β|r≤3αr²+v r≤48 K^-2(αr²+vr)(r−a)².
B_K=∫_{S_K}(αr²+vr)(r−a)²|û|², Σ B_K≤2B (najviše dva poluotvorena pojasa po radiju, §1). Za
h_K=(ν K²/(2304c√Z))^(2/3)
i simetričan preostali dio l≤h_K, |P_{Ω,K}|≤288 K^-2 B_K L(h_K)≤νB_K/8.
Suma visokog plaćenog sektora H₀ disjunktnog od L₀ daje |P_{H₀}|≤ν B/4. Ne deriviraju se pomične projekcije, dijeli se trenutni puni izvor, a ne jednadžba zasebnih polja.

## 4. Točna preostala potpisana meta, donje obvezne cijene i raspon
Neka P_ost=P_W−P_{L₀}−P_{H₀},
J(t)=∫₀ᵗ g(P_ost−νB/2)ds.
Iz H jednadžbe i oba plaćena sektora:
log(H(t)/H(0))≤(U₀−U(t))/(2U₀)+J(t)≤1/2+J(t).
Zato bilo koji niz t_i→T (rastući prema hipotetskom konačnom T) s J(t_i)≤M daje
∫₀ᵀ Z²v³dt ≤4H(0)e^(1/2+M)/ν.
Monotonost nenegativnog integrala dovoljna je, ne treba omeđenost W ili J na cijelom prefiksu. 
Prethodni audit selektivnog integrala daje za svaki δ∈(0,1), R≥Q₀ dovoljno velik, na ER={Q>R,Q′>0}:
ν I_R(t)≥ Q_△/[2(1+δ)]([log(Q(t)/R)]_++N_R(t)+(1−δ)∫_{ER∩[0,t]}dτ),
N_R=∫_{Q>R} [−(log Q)′]_+, dτ=2νZ/U dt. Stoga puni potpis zaslužuje liminf ∫WP_W/log(Q/Q₀)≥Q_△/2 duž neograničenih Q, uz prethodni prolaz u δ→0. Sve prethodne padove plaćamo kroz N_R, ne resetiramo F. Iz H≥ν⁴+W²/4+ν I_R/4 dobivamo nužan J≥log log(Q/R)−O(1). Na ER s v≤1/2 i Qv³>Q_△(1−δ)/(1+δ)=bδ imamo W²≥bδ^(2/3)Q^(1/3)/2, jači J≥(log(Q/R))/3−O(1). Nema zaključka da se cijena mora divergirati brže od ovog preostalog rada. Opći gornji bound za J ostaje OPEN.

Raspon neplaćenih trijada: Cg√v≤min(√(Qv)/ν²,4/√v)≤2Q^(1/4)/ν. U≤U₀, a≥√(Z/U₀). Iz ℓ₂ slijedi l≳Z^(3/10) na svim dovoljno velikim presjecima (uklj. padove), l≳Z^(1/3) na ER (4/√v≤4(Q/bδ)^(1/6)), l≳Z^(2/5) kad v≥1/2. Konstante ovisne o fiksnim podacima, ne nameću skale. Na ER, P₂>ν A i P₂≤C_S c_crit√C A daje C>ν²/(C_S c_crit)². Ako K<4a=4Z/C, M₀<8Z/C; inače l>h_K i l<2K daju K≲Z/ν². Tako je M₀≲Z/ν² na ER. Ne tvrdi se da su sva tri moda međusobno usporediva. 
Svi rezovi i faktor 1/4 provjereni iznova; **ne trošiti ponovno negativni WB**. 

## 5. Rigorozni protivnik: stvarni rast može trošiti pohranu W
Za f negativ prethodnog Gaussova v_G, neka f_y=f−b λ^(3/2) f(λ(·−y)), λ=4,b=1/10. Kad |y|→∞, kvadratni M_j faktori 1+b²λ^j, P_j faktori 1−b³λ^(j+5/2). Miješani lokalni Schwartz produkti nestaju u L², ostalo slabom konvergencijom translacija; puni Leray uklonjen je samo u solenoidalnom sparivanju. 
Za u₀=1000ν f_y pri ν=1, neovisni racionalni intervali za granične vrijednosti:
Q′∈[1.243e16,1.244e16], C′∈[1.011e9,1.012e9], V′∈[−2.987e16,−2.986e16], W′∈[−1.185e9,−1.184e9].
Strogi predznaci vrijede već za dovoljno veliki konačni |y| i lokalnu stvarnu evoluciju. Audit_variance_counterclasses.mjs (izvršen, BigInt intervali Machinove formule i korijena) reproducira sve četiri. Nema tvrdnje o globalnosti ovog nesimetričnog dvopaketnog polja niti o dugom vremenu. To opovrgava svaki zahtjev da V i W moraju rasti tijekom svakog rastućeg Q presjeka.

## 6. Dodatni egzaktni test: isti U,Z,C,v, suprotni v′
Za m_j=E[|k|^j] pod kinetičkom spektralnom vjerojatnošću, kad su nelinearne momentne kontrakcije nula,
v′=2ν(m₁²/m₂)[2m₃/m₁−m₄/m₂−m₂].
Usporedi dvije radijalne mase: (1/2,1/2) na (1/2,3/2) i (4/5,1/5) na (3/4,2). Obje m₁=1,m₂=5/4; zagrada je +1/5 odnosno −11/80. Pretvori u stvarne R³ podatke, ne Diracove prstenove: svakoj radijalnoj masi dodaj isti neovisni pomak s parnom glatkom gustoćom ψ², ∫ψ²=1, podrškom u (−1/16,1/16). Nosači su disjunktni. Ako s=E[pomak²],t=E[pomak⁴], novi m₂=5/4+s u obje. Zagrada puta m₂ postaje 1/4+s+5s²−t, odnosno −11/64+(11/8)s+5s²−t. Stroge suprotne oznake slijede s≤1/256,t≤1/65536, racionalno provjereno.
Realno parno solenoidalno Schwartzovo Fourierovo polje proporcionalno [Σ√p_i ψ(|k|−r_i)] (I−k̂⊗k̂)e_z/|k| daje točno ovu radijalnu razdiobu jer se faktor radijalnog Jacobiana poništi. Osna simetrija i refleksija u svakoj vertikalnoj ravnini jamče odsustvo swirla. Paritet u parnoj brzini daje neparni N, pa početni P_j=0. Globalni glatki nastavak za ta no-swirl polja slijedi klasičnim rezultatom ([Gallay–Šverák](https://www.numdam.org/article/CML_2015__7_2_67_0.pdf), Theorem 1.1).
Pri istoj ν, odaberi amplitudu U=4000ν² za obje. Z=U(5/4+s),C=U, pa obje Q>Q_sig i C>C_c, a U,Z,C,v isti. U t=0 se Q i W smanjuju kod obje, ali v′ ima suprotne stroge predznake. To nije svjedok na ER, već egzaktan kontratest univerzalnoj monotonosti relativne varijance ili prognozi njezina predznaka samo iz U,Z,C. Ne proturječi §1 ni selektivnom kriteriju.
 
## 7. Zaključak
PASS za izvedene identitete, rezove, uvjetnu gornju implikaciju i dvije navedene analitičke kontrole. Numerička trijadna kampanja iz PDF-a nije ponovljena; ne preuzimamo njenu kontrolu kao R³ dokaz. **Sljedeća točno otvorena ograda je J(t_i)≤C na nekom nizu prema konačnom T iz stvarne pune dinamike preostalih visokih trijada.** Nijedna prethodna disipacija nije ponovno knjižena. ¾D₃ netaknuto. Globalna regularnost OTVORENA.
