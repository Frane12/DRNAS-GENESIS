# W-regeneracija: dvije neutralne frekvencije, jedan potpisani izlaz sile

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nova alternativna dekompozicija iste W-bilance, bez dodatne rezerve i bez ponovnog knjiženja prethodnih L₀/H₀ trijada. R³, ν>0, N=−Π div(u⊗u). Nastavlja PRIORITY_FIVE_CHANNEL_REGENERATION, CORE_VARIANCE_REGENERATION_AUDIT, MODEWISE_DUHAMEL_OVERLAP. Nema novog DNS runa.

## 1. Potpuna radijalna disipacija u jednom pozitivnom multiplikatoru

U=||u||²,Z=||∇u||²,C=||Λ^(1/2)u||²,Q=UZ,v=1−C²/Q,W=Cv,a=Z/C, α=C³/(UZ²),β=1−3C²/Q. Za nenulti R³ L² vrijedi 0<v<1 i αa=1−v. Prethodna egzaktna bilanca W'/2=P_W−νB, P_W=〈w(Λ)u,N〉, w(r)=αr²+βr, β=v−2αa. Puni tlak je u N. Identitet 〈u,N〉=0 dopušta oduzimanje JEDNE konstante w(a) na cijelom spektru. Stoga
    σ(r)=w(r)−w(a)=(r−a)(α(r−a)+v)=(r−a)(αr+2v−1).
    b(r)=r[(αr+v)(r−a)²+v²a²] >0 za r>0.
Zadnji član predstavlja točno v²a² C=v²Z²/C kada je integriran uz |û|²; nije novi budžet. Prethodni B=α||(Λ²−aΛ)u||²+v||Λ^(1/2)(Λ−a)u||²+v² Z²/C, dakle B=∫b(r)|û|²dk.

**Dva egzaktna neutralna radijusa potpisanog W rada:** a i a₀=(1−2v)/α ako je v<1/2. Na r=a₀ i r=a potpis σ=0; ispod a₀ pozitivan, između a₀ i a negativan, iznad a pozitivan. Za v≥1/2 drugi pozitivni radijus ne postoji (granična nula r=0 mjere nula); σ je negativan ispod a i pozitivan iznad njega. To NIJE tvrdnja da su sve nelinearne sile nula na tim sferama ili da se energija ne prenosi. Samo njihova kontrakcija u točno toj energetskom neutralno centriranoj W-bilanci je nula.

## 2. Egzaktni frekvencijski kvadrat bez dijeljenja s W′

H=ν⁴+W²/4+(ν/4)∫₀ᵗ WB, g=W/H. Iz prethodnog identiteta log H'=g(P_W−3νB/4). Za svaki r>0 egzaktno vrijedi
  g[σ Re(conj(û)·N̂)−(3ν/4)b |û|²]
    = g σ²/(3ν b)|N̂|² − (3ν/4)g b |û−2σ N̂/(3ν b)|².
Oba faktora iz istog presjeka iste pune NS putanje. Ovo nije apsorpcija dodatnim ¾D₃. Nijedna prethodna plaćena trijada nije zasebno dodana ovom alternativnom računu. Cauchy/Young u ovom kvadratu nije zahtjev da realni fluid saturira optimalnu fazu.

Uvedimo stvarnu mjeru nelinearne sile μ_t(dk)=r^-3 |N̂(t,k)|² dk. Iz MODEWISE_DUHAMEL_OVERLAP dokazano ∫₀ᵀ μ_t(R³)dt≤E_N=(c C_S)² U₀²/(4ν), čak do hipotetskog maksimalnog vremena. Taj bound potječe samo iz (U²)'=−4νUZ.

Definiraj potpunu radijalnu cijenu
    F(t,r)=g r³ σ(r)²/b(r)
          =g r² (r−a)²[α(r−a)+v]² / [(αr+v)(r−a)²+v²a²].
Za proizvoljnu fiksnu pozitivnu konstantu K, P_K={r>0:F≤K}, E_K={r>0:F>K}. To su disjunktni simetrični trenutni sektori; ne deriviramo masku (dijelimo rad, ne zasebne jednadžbe). Na P_K cijeli pozitivan rad N kontra kočenja B plaćen je najviše
    ∫₀ᵀ∫_{P_K} g[σ Re(conj(û)·N̂)−3ν b|û|²/4] ≤ K E_N/(3ν).
Na E_K zadrži originalni potpis
    J_K(T)=∫₀ᵀ∫_{E_K} g[σ Re(conj(û)·N̂)−3ν b|û|²/4] dkdt.
Dobivamo jednu ogradu
    log H(T)−log H(0) ≤ K E_N/(3ν)+J_K(T).
Ako je J_K omeđen odozgo na bilo kojem završnom podnizu, H ostaje omeđen na tom podnizu. Monotoni integral WB tada ima konačnu granicu; prethodni selektivni kriterij s WB≥Z²v³ isključuje konačan slom. Dovoljno je i ∫₀ᵀ∫_{E_K}F dμ_t dt<∞ po egzaktnoj kvadratnoj formuli, ali ne tvrdi se nužnost te jače apsolutne ograde za globalni nastavak. Za slom nužno je da TAJ ponderirani integral divergira za svaki fiksni K, iako je neponderirani ∫μ konačan. Ako pozitivni dio potpisa na E_K nestaje na kasnom repu, cijela taka podklasa SAFE; ne zahtijevamo da golo W′ bude monotono.

## 3. Dvije potpuno plaćene frekvencijske zone oko neutralnih radijusa

Za r≤2a i δ=r−a, (αδ+v)²≤2α²δ²+2v² i imenitelj je ≥(αr+v)δ², odnosno ≥v²a². Zato, uključujući δ=0 izravno,
    F ≤ 2g δ² [r²α²/(αr+v)+r²/a²] ≤ 12g δ²,
jer αr≤2(1−v)≤2, r²/a²≤4. Dakle cijela zona
    r≤2a, |r−a|≤√(K/(12g))
pripada P_K. Nadalje α(r−a)+v=α(r−a₀), pa
    F ≤ g r² α²(r−a₀)²/(αr+v) ≤ 2g(r−a₀)²
za r≤2a. Kada v<1/2, cijela zona
    r≤2a, |r−a₀|≤√(K/(2g))
pripada P_K. Ako se zone preklapaju knjiži samo njihovu uniju, i ostatak P_K samo jednom. Na oba radijusa F=0. Budući da g≤4/W, garantirane apsolutne poluširine su barem √(KW/48), odnosno √(KW/8), uz rez r≤2a. Nisu obećane relativne širine, niti diskretno cijeli pojas. Ovaj rezultat koristi STVARNU punu B-disipaciju, uključujući v²Z²/C; bez tog člana prva neutralna zona se iz kvocijenta ne bi vidjela.

## 4. Kvantitativna nužna cijena preko svih C rekorda

Ponovno provjeren prethodni W/C dokaz: na [s_j,t_j] zadnjeg uspona C=m_j→2m_j (C≥m_j cijelim intervalom), za m_j²>max(R,4b_*) i b_*=Q_△(1−δ)/(1+δ) postoji τ_j u intervalu s W(τ_j)³/C(τ_j)≥b_*/2. Ako je v(s_j)≥1/2 to vrijedi već na ulazu. Inače Q(s_j)<2m_j² i Q(t_j)≥4m_j², pa postoji Q′>0 uz Q>R, a rezultat slijedi iz selektivnog praga ili široke v≥1/2. Iz H≥W²/4 slijedi
    H(τ_j) ≥ (b_* m_j/2)^(2/3)/4.
Dakle na svakom hipotetskom singularnom repu, za svaki K,
    J_K(τ_j) ≥ (2/3) log(m_j/m_0) − C_data,K,
gdje m_0>0 je fiksna referenca iste dimenzije i konstanta uključuje osnovno H(0), b_* i K E_N/(3ν). Uz log m_j=j log 2+O(1) to je najmanje linearna kumulativna nužna cijena. Ograda vrijedi na τ_j, ne nužno na kraj t_j, uz sve međupadove u integralima. Divergencija potpisanog J_K nije dokazana nemogućom; to je precizan zahtjev singularnog kandidata. Kod trajnog G6 rezultat se može spojiti s Codexovim zahtjevom za istodobni C′/W′, ali NE prenosi se automatski izvan njegova dokaznog scope-a.

## 5. Egzaktni audit algebre

[audit_W_neutral_shells.mjs](audit_W_neutral_shells.mjs) izvršen racionalnom BigInt aritmetikom: PASS za 11.776 točkastih identiteta dovršenog kvadrata, 6.624 ograde oko a, 3.168 ograde oko pozitivnog a₀ i 184 nezavisna momentna identiteta B. To su algebraičke provjere, ne stvarna vremenska evolucija niti dokaz buduće konačnosti J_K.

## 6. Knjiženje u kanonski registar

Ovo zatvara cijele pre-basin podklase sa sljedećim dodatnim predikatom: ∃K>0 takav da je J_K omeđen odozgo na završnom podnizu (ili konačna ponderirana cijena E_K). Terminalne vanjske klase s tim predikatom su UNSAT, sve podklase nasljeđuju rezultat. Ne zaključivati da je ostatak SAT iz neuspjeha bounda. Točno otvoreni zadatak: iz stvarnoga N_t=DN(u)[N−νLu] (ili Duhamelove memorije istog u), uključujući puni tlak i međupojasne faze, ograničiti J_K za opću povijest. Nijedan od numeričkih 57 Codex presjeka nije ovdje korišten kao dokaz kontinuuma. **¾D₃ netaknuto. Globalna regularnost OTVORENA.**
