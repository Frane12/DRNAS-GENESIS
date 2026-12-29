# DRNAS • egzaktni komplement sporih rekordnih etapa

Polazište: [REVERSE_HEAT_FAST_GAP](REVERSE_HEAT_FAST_GAP.md) i [CORE audit](REVERSE_HEAT_FAST_GAP_CORE_AUDIT.md). **Rezultat:** skoro zasićenje cijene 2 ne može se sakriti u kratkom završnom prozoru sporog rekorda. Izvod na glatkim neforsiranim R³ NS prefiksima, bez 3/4 D3. Univerzalna gornja cijena i globalna regularnost OTVORENE.

## 1. Sektorski komplement bez nove alokacije

U etapama I_j od prvog Z=Z_j do prvog Z=2Z_j, neka je k_j=Z_j/ν², σ=ν k_j²(t-t_j), h_j=ν k_j²|I_j|, u=ν k_j v(k_j x,σ) i z=||∇v||²<=2. U ovim jedinicama L=-Δ, N=-P((v·∇)v) i v_σ+Lv=N. Neka su

    r=v_σ-Lv=N-2Lv,     a=||Lv||²,
    e_j=∫₀^{h_j}||r||²dσ = A_j/(ν Z_j)-2.

B_j=∫_{I_j∩R}ν^{-3} Z²dt=∫_{R_j} z²dσ, gdje je R_j rastući rekordni kontakt. Za fiksni K, identitet Σe_j=Σ_{B_j<=K}e_j+Σ_{B_j>K}e_j odvaja brze od sporih; svaki se fizički interval koristi jednom. CORE je dokazao Σ_{B_j<=K}e_j>=η(K) N_K. Sljedeći rezultati odnose se na sve moguće spore etape s e_j→0 (čak i ako ih odaberemo iz različitih glatkih rješenja; tražimo stvarne etape s prethodnim dovršenim rekordom).

## 2. Egzaktna obrnuta toplinska memorija onemogućuje duboke padove kad e_j→0

Za bilo koja 0<=s<=t<=h_j, u obrnutom vremenu obična toplina daje

    v(s)=exp(-(t-s)L)v(t) - ∫_s^t exp(-(q-s)L) r(q)dq.

Fourierov Cauchy–Schwarz pri svakoj frekvenciji, ∫_s^t |ξ|² exp(-2(q-s)|ξ|²)dq <= 1/2, daje

    ||∇[v(s)-exp(-(t-s)L)v(t)]||² <= (1/2) ∫_s^t ||r||²dq <= e_j/2.

Zato sqrt(z(s))<=sqrt(z(t))+sqrt(e_j/2), a posebno

    z(t)>= (1-sqrt(e_j/2))_+² =: z_min(e_j).

Čak i ako rekordni sat nije aktivan, ista ograda vrijedi. U ovom režimu nema dubokih relativnih padova. Ne tvrdi se monotonost stvarne putanje.

## 3. Puni NS isključuje svaku normaliziranu koncentraciju palinstrofije kad e_j→0

**Tvrdnja.** Za bilo koji niz stvarnih dovršenih etapa j>=1 s e_j→0,

    sup_{0<=σ<=h_j} ||Lv(σ)||² → 0,     sup_{0<=σ<=h_j} ||r(σ)||₂ → 0.

Konstante su uniformne u normaliziranim jedinicama. Nema pretpostavke B_j<=K, niti uniformne U=||v||².

**Dokaz.** Prethodna etapa postoji (j>=1). U jedinicama tekućeg Z_j, na prethodnom intervalu z<=1 i z raste od 1/2 do 1. Gornja ograda z'<=2D_H z³<=2D_H zato daje fiksan razmak prethodnog početka do σ=0 najmanje 1/(4D_H). Tekuća etapa ima h_j>=1/(16D_H), iz z'<=16D_H i porasta 1. Time za SVAKI σ∈[0,h_j] postoji fiksna pozitivna glatka povijest u kojoj je z<=2. Uniformni homogeni Fourierov bootstrap iz [REVERSE_HEAT_FAST_GAP §3](REVERSE_HEAT_FAST_GAP.md), koji ne traži uniformnu ||v||₂, daje na cijelom tekućem intervalu uniformne ||v||∞ i sve ||∇^m v||₂, m>=1. Iz v_σ=-Lv-PW, W=(v·∇)v, slijede uniformni ||v_σ||_{H^m}. Iz W_σ=(v_σ·∇)v+(v·∇)v_σ i iste jednadžbe slijedi uniformni ||v_σσ||₂, zatim ||r_σ||₂<=C. Zato ||r||₂ ima uniformnu Lipschitzovu ogradu. Ako je ||r||₂ u nekom presjeku barem ε>0, onda je barem ε/2 na jednostranoj okolini pozitivne duljine min(ε/(2C),1/(32D_H)) unutar etape. To proturječi e_j→0. Dakle supremum ||r||₂ ide u nulu.

Pretpostavimo sada da postoji a(σ_j)>=δ>0. Iz N=2Lv+r slijedi ||W||₂>=||N||₂>=2sqrt(δ)-o(1). Uz uniformni ||W||_{3/2}<=C to prisiljava točku gdje je |W|>=c(δ)>0. Translatiramo je i vrijeme σ_j u ishodište. Ovisno o položaju presjeka izaberemo fiksnu jednostranu vremensku okolinu (desno ili lijevo) unutar etape; h_j ima uniformnu donju ogradu. Uniformno zaglađivanje i vremenska kompaktost daju lokalno jaki C¹ limes v_* do središnjeg reza. Nenulti W_* ostaje u središtu pa, po kontinuitetu, i u unutrašnjosti jednostrane okoline. Globalna slaba L² konvergencija W_j i omeđenost Lerayeve projekcije prenose čitavi NS u limesu. e_j→0 prenosi v_{*,s}=Lv_*. Lema o Fourierovoj Laplaceovoj mjeri iz prethodnog CORE audita daje v_*=0 na otvorenoj okolini. Kontradikcija. Time je dokazano a_max,j→0.

Ovo je kvalitativna uniformnost: za svako δ>0 postoji ε(δ)>0 takvo da e_j<ε(δ) prisiljava a_max,j<δ. Nema izračunate brzine ovisnosti ε(δ). Posebno je z' = 2a+2<Lv,r>, pa sup |z'|→0. Na svakom presjeku, za svaki fiksni α>0, ∫_{|ξ|>=α}|ξ|²|v̂|²<=α^{-2}a_max,j→0; cijela enstrofija migrira ispod kritične rekordne skale. Zaključak ne daje uniformnu fizičku frekvencijsku ogradu jer k_j raste.

## 4. Točna cijena trajanja i završnog prozora

Neka S_j=∫₀^{h_j} a(σ)dσ. Integriranje iste bilance (ne zasebnog budžeta) daje

    1 = 2 S_j + 2∫<Lv,r>,
    |1-2S_j|<=2 sqrt(S_j e_j).

Stoga

    (sqrt(e_j+2)-sqrt(e_j))²/4 <= S_j 
        <= (sqrt(e_j+2)+sqrt(e_j))²/4.

Dakle S_j→1/2, iako a_max,j→0. Nužno h_j a_max,j>=S_j→1/2.

Na bilo kojem podintervalu [s,t],

    |z(t)-z(s)| <= 2 a_max,j (t-s)
                          + 2 sqrt(a_max,j (t-s) e_j).

Za SVAKI fiksni L0>0, svi normalizirani prozori trajanja najviše L0 imaju promjenu z koja ide u nulu. Napose ni završni prozor [h_j-L0,h_j] ne može nositi fiksni dio udvostručenja. Ako se porast koncentrira u terminalnom prozoru duljine l_j, taj prozor nužno ima l_j→∞ u rekordnim jedinicama. To nije isto što i pozitivan fizički vremenski razmak.

## 5. Spajanje s izvornom kinetičkom bilancom

Pišimo U_v=||v||₂². Za nenulto polje, <r,v>=-2z; zato e_j>=4∫ z²/U_v dσ. S U_v'=-2z i z>=z_min(e_j)>0 (za e_j<2) dobivamo

    e_j >= 2 z_min(e_j) log(U_v(0)/U_v(h_j)),
    e_j >= 4 z_min(e_j)^2 h_j/U_v(0).

Posljednje je iz U_v<=U_v(0). To nije nova disipacija; jedan dio iste obrnute akcije. U fizičkim jedinicama U_v(0)=Z_j U(t_j)/ν⁴. Iz istog energetskog identiteta neovisno vrijedi za prefiks (z<=2 na I_j)

    Σ B_j/Z_j <= 2ν^{-3}∫ Z dt <= U(0)/ν⁴.

Ako e_j→0, relativni gubitak kinetičke norme tendira nuli, h_j/U_v(0)→0, a U_v(0)→∞ već iz z²<=U_v a i z>=z_min. Nije pretpostavljena pozitivna donja ograda fizičkog U. Ako bi Σ e_j<∞ kroz sve dovoljno kasne etape, prva nejednakost daje U_*>0; bez zbrojivosti e_j to ne slijedi.

Sve ovo i dalje dopušta algebarski kompatibilan spor raspored, npr. h_j reda 2^{j/2}, e_j reda 2^{-j/4}, a_max,j reda 2^{-j/2}, s relativnim kinetičkim gubicima reda 2^{-j/2} i h_j a_max,j reda jedan. U fizičkom vremenu |I_j|=ν³ h_j/Z_j², pa je suma tih trajanja konačna, kao i obični kinetički trošak ∼ν⁴Σ h_j/Z_j. To je samo usporedba redova i nije konstrukcija stvarnog NS rješenja, niti kontraprimjer uniformnosti a_max(e) bez njezine kvantitativne brzine.

## 6. Preostala analitička meta

Prije je spori sektor mogao izgledati kao velik B_j uz kratki snažni završni događaj. Za e_j→0 taj je scenarij sada isključen za svako ograničeno trajanje u normaliziranim jedinicama. Preostaje stvarno spora proizvodnja na skalama ispod k_j, s a_max,j→0, S_j→1/2 i h_j→∞, bez dubokih padova te s približno obrnutom toplinskom poviješću na svakom podintervalu. Potrebna je nova puna NS kompatibilnost tog niskofrekvencijskog režima kroz susjedne etape (na istoj povijesti), ne proglasiti ga zatvorenim na temelju konačnoga energetskog sata. Nijedan zaključak iz §3 nije numerički certificiran; neovisni audit nove uniformnosti je poželjan.

3/4 D3 netaknuto. Globalna regularnost OTVORENA.
