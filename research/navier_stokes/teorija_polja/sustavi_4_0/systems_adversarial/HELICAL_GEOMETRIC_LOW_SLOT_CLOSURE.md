# DRNAS — egzaktno helicalno geometrijsko slabljenje malog istosmjernog slota

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja FRESH_TRIAD_REMOTE_SOURCE_CUMULATIVE_BOUND, HELICAL_TRIAD_THERMAL_LIFETIME i COMPLETE_HELICAL_TRIAD_C_W_TRANSFER. Nastavljamo kontrolirati isti stvarni F (bez višeg derivata). Puni neforsirani 3DNS R³, ν>0. Bez novih energetskih rezervi, ¾D₃ netaknuto.

## 1. Nelinearna geometrija: dva visoka suprotno helicalna vektora gotovo su ista kompleksna linija

Za kompletnu trijadu k₁+k₂+k₃=0, r_i>0, h_i jedinični helicalni vektori u eigenspace i k_i×h_i=s_i r_i h_i. Ako trijada nije kolinearna, neka n bude zajednički normalni jedinični vektor, p_i=n×k_i/r_i, h_i=(p_i+i s_i n)/√2 do proizvoljne jedinične faze. Izravno
    det(h₁,h₂,h₃) = [i/(2√2)] Σ_i s_i det(p_j,p_k,n)
                  = [i A/(2√2 r₁r₂r₃)] (s₁r₁+s₂r₂+s₃r₃)
do zajedničke faze, A=n·(k₁×k₂)=n·(k₂×k₃)=n·(k₃×k₁).
Svaki fizički a_i=û_{s_i}(k_i) i n_i=P_{s_i}N̂(k_i) leži u TOJ istoj kompleksnoj liniji. Dakle za bilo koju takvu trojku v_i, uključujući stvarni n_i slot,
    **|det(v₁,v₂,v₃)| =
    |A||Σ s_i r_i|/(2√2 r₁r₂r₃) ∏||v_i||.**
Na kolinearnom trokutu uzmi n okomito na liniju, det=0 jer sva tri v_i leže u istom dvodimenzionalnom kompleksnom transverzalnom prostoru; formula se slaže s A=0. Nema dijeljenja s nulom faze, niti nezavisnog izbora orijentacije visokih faktora. Puni tlak je i dalje u n_i.

Na miješanoj trijadi neka je mali radijus l od ISTOSMJERNOG para (s,s,−s), drugi visoki istosmjeran b, visoki suprotni o. K≤max r_i<2K, l≤K/4. Trokut daje
    |r_b−r_o|≤l,  |Σ s_i r_i|=|l+r_b−r_o|≤2l,
    |A|≤l max(r_b,r_o)≤2lK,
    r_b,r_o≥3K/4, max(r_b,r_o)≥K.
Stoga determinant ima dodatni geometrijski faktor ≤2 l/K (konzervativno 3 l/K je također dopušten) u usporedbi s golom ∏modula. Ključna informacija: kad je mali istosmjeran, dva velika visokofrekvencijska vektora imaju suprotni helicitet i skoro antiparalelne k, pa se kompleksne linije podudaraju u limitu. To NIJE isti mehanizam kao mali suprotni radijus, gdje S_C koeficijent već slabi kao l²/K²; ne miješamo ih.

Ne tvrdimo da su dvije visoke faze nezavisne ili da ovdje ASIMPTOTSKI n_i nestaje. Geometrijski bound vrijedi za sva tri F izvora bez obzira koji je n_i. 

## 2. Stvarno plaćen mali istosmjerni u slot i visoki N

Neka F_i=det(a₁,...,n_i,...,a₃), μ=νΣ r_i². Na miješanoj trijadi f_i=2s r_o(r_b−r_a) Re F_i, puni C izvor, |2r_o(r_b−r_a)|/μ≤2/ν. Ako je mali istosmjerni FAKTOR stvarni u, a n_i i drugi u visoki u S_K=[K/2,2K], uz geometrijski faktor l/K:
    ∫_{slot,K,l≤L} |f_i|/μ dΠ
      ≤ c_ν (L/K) L^(3/2)√U K^(1/2)e_K√Z_K
      = c_ν L^(5/2) K^(-1/2)√U e_K√Z_K.
Ovdje e_K²=∫_{S_K}r^-3 |N̂|², Z_K=∫_{S_K}r²|û|²; isti stvarni N i u. Dva L² faktora i mali Fourier L¹ kao u prethodnom radu. Za L_{1/5}(K)=min(K/4,k_*(K/k_*)^(1/5)) koeficijent L^(5/2)K^-1/2 uniformno je omeđen. Dakle
    ∫_0^{T*}Σ_K ∫_{novom slotu,K} |f_i|/μ dΠdt
        ≤ c_data (∫||Λ^-3/2 N||²)^(1/2)(∫ Z)^(1/2)<∞.
Korišten je samo preklop S_K≤3 i U≤U₀. Nije korišten nepoznati ∫M₃, niti rezervni ¾D₃. Prethodna rupa malog istosmjernog u slota sada je zatvorena na ovom egzaktno definiranom dalekom podsektoru.

Kao u FRESH_TRIAD_REMOTE_SOURCE_CUMULATIVE_BOUND, Σ_j K_C,j(ξ;s)≤1/μ, jer su prijamni I_j disjunktni. Preklop svih proširenih izvora se stoga plaća samo jednom. Apsolutni zbroj stvarnih doprinosa ovog sektora kroz sve rekorde konačan; njegov pojedinačni unos u j-ti rekord teži nuli.

## 3. Proširenje prethodnih plativih malih N slotova

Ako je mali isti-sign radijus umjesto u upravo n_i, raniji Fourier low-force bound U L⁴ K^-2 Z_K dobiva dodatni L/K iz §1. Slijedi:
    C: ∫|f_i|/μ ≤ c_data U L⁵/K³ Z_K,
pa se raniji L_{1/2} širi na L_{3/5}. Za normalizirani W izvor (na prijamu g|β|≤2ν^-2, gα≤U₀/(ν²m_*) na velikim rekordima), puni |S₂/Ξ|/μ≤c K/ν, pa isti geometrijski L/K daje
    W: ≤c_data U (L⁵/K²+L⁵/K³) Z_K.
Plativo s L_{2/5}(K), umjesto ranijeg L_{1/4}(K). Mali suprotni N već ima C L_{2/3} i W L_{2/5} iz prethodne leme. Dakle zajednički W prag za oba znaka malog N je sada L_{2/5}, bez ikakvog uvjeta na |gΓ|. Sve su to konačne kumulativne cijene iz obične energije. U registru stare uže zone zamijeniti proširenom UNIJOM, ne plaćati dvaput.

## 4. Jači zajednički W gate i za mali u slot s visokim N

Zadržimo dva slučaja:
- mali suprotni u: L_{3/7}(K) za C (stari bound s C prefaktorom l²/K²);
- mali istosmjerni u: L_{1/5}(K) za C (§2).
Za α S₂ W prefaktor nakon geometrije iz §1 vrijedi |S₂/Ξ|/μ · G_helical≤c l/ν u OBA slučaja: u prvom Δ=r_b−r_a≤l i |S₂|≤l(l+2K)²|Ξ|; u drugom |S₂/Ξ|/μ≤c K/ν, ali G_helical≤2l/K. Za stvarni visok n i visok u te mali u, kao gore:
    ∫_{slot,K} g α |S₂/Ξ| |F_i|/μ dΠ
      ≤ c_ν gα L^(5/2) K^(1/2)√U e_K√Z_K.
Nije potrebno pretpostaviti fiksnu ogradu gΓ po trijadi. Na vremenu prijama t∈I_j, C≥m_j i `gα≤U₀/(ν² m_j)`. Definiraj u svakoj C zoni p∈{1/5,3/7} stvarni prošireni W gate uz uži cutoff
    L_{W,j,p}(K)=min(L_p(K), k_*(m_j/m_*)^(2/5)(K/k_*)^(-1/5)).
Tada L^(5/2)K^(1/2)/m_j≤k_*³/m_*. β dio je već plaćen odgovarajućim C gateom. Zato cijeli normalizirani W f_i/μ na tom sektoru omeđen je c_data √U(s)e_K(s)√Z_K(s) za SVAKO vrijeme izvora s i prijama t∈I_j. Nema uzimanja g ili α iz krivog vremena.

Budući da ovaj cutoff ovisi o j, ispravno je koristiti dyadičku termalnu envelope: νK²≤μ≤12νK², pa za τ=t−s≥0,
    μe^(−μτ)≤12νK²e^(−νK²τ).
Na svakom t∈I_j najprije koristi uniformnu prostornu ogradu iz gornjeg reda s L_{W,j,p}, zatim sumiraj sva disjunktna prijamna vremena. Integral ove envelope po t≥s je ≤12, nezavisno j, preklopu d_j ili K. To daje upravo konačnu ukupnu cijenu preko svih j iz istog ∫√U e_K√Z_K. Ne umnažamo preklopljeni izvorni prozor. Ovaj adaptivni W gate može biti stroži ili širi od starog |gΓ|≤G u pojedinom presjeku; zadržati disjunktnu uniju oba dokazana sektora (najprije stari pa novi komplement) bez dvostrukog plaćanja.

## 5. Reproducibilni gate

[audit_helical_geometric_low_slot.mjs](audit_helical_geometric_low_slot.mjs) izvršen: PASS za 21.452 egzaktne kvadratne geometrijske nejednakosti cjelobrojnih strana i pet rubnih eksponenata; dodatni neovisni floating kompleksni determinantni regression na 50.560 planarna vektorska/chiralna označavanja daje maksimalno odstupanje 5,56×10^-16. Ovo nije DNS; točan kontinuirani identitet izveden je u §1.

## 6. Šta je ušlo u zatvoreni registar

Za C je kumulativno zatvoren svaki daleki izvor u sljedećoj tabeli; maska H_j i originalni rezovi ostaju:
| mali radijus | mali faktor | eksponent p cutoffa L_p(K) |
|---|---|---:|
| istosmjeran | N | 3/5 |
| suprotan | N | 2/3 |
| istosmjeran | u, visoki N | 1/5 |
| suprotan | u, visoki N | 3/7 |
W ima zajednički cutoff 2/5 za mali N, a mali u plativ u prethodno navedenim W podsektorima. Svi se cijene kroz cijelu potpisanu budućnost, bez nove energije. Na svakom hipotetskom singularnom rekordu preostali C svježi izvor još mora dati m_j/4+(ν/2)∫_{I_j}M₃−o(1); takav lanac ne mogu održavati samo ovi zatvoreni prijenosi. SAFE/UNSAT nasljeđivanje cijeloj povijesnoj podklasi gdje se ostali izvori isključe egzaktnim uvjetom, ne pretpostaviti tu odsutnost općenito. 
**OTVORENO:** umjereno razmaknuti i usporedivi visoki izvori te W prijamni ponder izvan dokazanih gateova. Nema višeg izvoda, ali još nije izvedena zajednička gornja ograda cijelog svježeg izvora. Nema novog DNS runa ni vanjskog neovisnog audita. Globalna regularnost OTVORENA.
