# DRNAS – adaptivni unutarnji rez ovisan o terminalnom repu

29. 12. 2026. Analitički nastavak [TERMINAL_ENERGY_COMPLEXITY](TERMINAL_ENERGY_COMPLEXITY.md) i [MIDDLE_BAND_KINETIC_MEMORY](MIDDLE_BAND_KINETIC_MEMORY.md). Ista glatka neforsirana R³ NS putanja, ν>0, hipotetski beskonačan niz potpunih rekordnih udvostručenja do konačnog T*. Uvjetno na kasnom repu e_j≍1/j ili 1/log j, na kojem vrijede već izvedene ograde srednjeg pojasa. ¾D₃ netaknuto. Globalna regularnost OTVORENA.

## 1. Trajanje, stvarni terminalni trag i njegova automatska ograda

Kao ranije, Z_j=2^jZ₀, h_j=Z_j²Δ_j/ν³, w_j=ν⁴h_j/Z_j, δ_j=e_j+e_{j−1}/2; w_j je kinetička cijena etape. Neka

    g = limsup_j log₂(h_j)/j ∈ [0,1),     γ=1−g>0.

Na cijelom kasnom repu, za svaki ε∈(0,γ),

    h_j≤C_ε 2^{(g+ε)j},     w_j≤C_ε 2^{−(γ−ε)j}.

Egzaktna akcija i Cauchy daju ∫stage||u_t||₂≤sqrt((1+e_j)w_j). Geometrijski zbroj od j nadalje dokazano konvergira. Stoga postoji jaki terminalni L² limit u_*, uz

    sup_{t∈[t_{j−1},T*)} ||u(t)−u_*||₂ ≤ C_ε 2^{−(γ−ε)j/2}.

Indeks j−1 umjesto j mijenja samo konstantu. Nije pretpostavljena terminalna regularnost. Grana U*=0 već je nespojiva s g<1 iz ranijeg rada, pa je ovdje U*>0. Za T_*(R)=||1_{|k|>R} û_*||₂², na rekordu j:

    T_*(R) ≤ 2Z_j/R² + C_ε 2^{−(γ−ε)j}.

Odabirom 2^{(1+γ−ε)j} reda R² u fiksnim dimenzijskim jedinicama dobivamo automatski

    T_*(R) = O(R^{−2γ'/(1+γ')}),     za svaki 0<γ'<γ.

Ovo je stvarna posljedica akcije i kinetičkog sata, ne gornja pretpostavka. Ne daje automatski veći eksponent.

## 2. Upotrijebi hipotetski bolji rep unutar stvarnog Lerayevog izvora

Pretpostavimo radi kontradikcije T_*(R)=O(R^{-p}), s

    p > 5γ/(2+γ).

Ako je p≥2, smanjimo ga na neki i dalje veći od praga, a manji od 2. Dakle možemo uzeti 0<p<2. Iz §1, za sve t u dokumentiranom paru I_{j−1}∪I_j,

    T_t(R)≤C (R^{-p}+2^{−(γ−ε)j})    za R iznad fiksne referentne frekvencije.

Sada koristimo isti tenzor u⊗u u svim frekvencijama, ne apsolutnu procjenu dvaju sektora kao nezavisnih izvora. Za k≠0, u integralu Fourierove konvolucije barem jedan od |q|,|k−q| iznosi najmanje |k|/2. Cauchy–Schwarz i U(t)≤U₀ daju točno opravdanu ocjenu

    |(u⊗u)^hat(k)|_F ≤ 2 c_F sqrt(U₀) sqrt(T_t(|k|/2)),

gdje je c_F Fourierova konstanta, a |.|_F Frobeniusova norma. Leray P_k je kontrakcija pa N=-P div(u⊗u) zadovoljava |N̂(k)|≤|k| |(u⊗u)^hat(k)|_F. Radijalna integracija do Q stoga daje

    ||P_Q N||₂ ≤ C [1+Q^{(5−p)/2}+2^{−(γ−ε)j/2}Q^{5/2}].

Konstanta sadrži potrebnu fiksnu dimenzijsku skalu i podatke. Za gradijent, raspodjela repa daje ∫_{|k|≤Q}|k|²|û|²≤2∫_0^Q R T_t(R)dR. Budući da p<2,

    ||∇P_Q u||₂² ≤ C [1+Q^{2−p}+2^{−(γ−ε)j}Q²].

To su ocjene na cijelom paru, ne samo na centralnom rezu. Znak W na kraju ne propisujemo.

## 3. Zajednički neprazan raspon unutarnjeg reza

Uzmimo fizički Q_j=Q_ref 2^{a j}. Za dovoljno mali ε>0 postoji

    (γ+ε)/p < a < min{2/(5−p), (2+γ−ε)/5}.

Obje stroge nejednakosti pri ε=0 ekvivalentne su istom uvjetu p>5γ/(2+γ); stoga maleni ε ne zatvara raspon. Korištenje dvaju različitih, međusobno nekompatibilnih rezova nije potrebno.

U j-normalizaciji prethodnog rada k_j=Z_j/ν², ℓ=P_{Q_j/k_j}v. Iz skaliranja:

    z_ℓ=||∇P_{Q_j}u||₂²/Z_j,
    ⟨N(v),ℓ⟩=⟨N(u),P_{Q_j}u⟩/(νZ_j).

Cauchy s U₀ i izabrani a daju uniformno z_ℓ=o(1) i ⟨N(v),ℓ⟩=o(1) na cijelom paru. Za gradijent vrijedi a(2−p)<1 i 2a−γ+ε<1; za nelinearni izvor a(5−p)/2<1 i (5a−γ+ε)/2<1. Zato iz egzaktne definicije W, uz ∫ψ||P_q r||²≤δ, dobivamo

    W_inner=o(1).

Nije ovime dokazana nova apsolutna kumulativna ograda niskog sektora: samo potrebna potpisana ocjena na odabranim parovima.

Stari vanjski rez K_j^new=δ_j^{3/4} Z_j/(ν² sqrt(h_j)) ostaje netaknut. Iz g-ograde raste najmanje kao 2^{(1+γ−ε)j/2} puta subeksponencijalni faktor, dok a<(2+γ−ε)/5<(1+γ−ε)/2. Dakle Q_j/K_j^new→0. Na dovoljno kasnim strogim rekordima trajanja zato stvarni pojas M_j=(Q_j,K_j^new) ima

    W_M = W_outer−W_inner ≥ 1/2−o(1).

Isti dokaz iz §4 MIDDLE_BAND_KINETIC_MEMORY koristi E_M≤δ, z_M≤49λ i relativnu L² promjenu, bez obzira na veći unutarnji rez. Slijedi na istom rezu

    ||M_j u(t_j)||₂² ≥ c w_j/δ_j.

## 4. Uskladi budući rep i donorsku masu

Ako je g>0, na proizvoljno kasnim strogim rekordima trajanja j₀ može se postići h_{j₀}≥2^{(g−ε)j₀}: maksimum do bilo kojeg indeksa s takvim rastom nastaje na prethodnom strogom rekordu, pa postiže barem isti pozitivni eksponent. Za g=0 dovoljno je neograničeno h. Fiksiramo s∈(g,1) i kao ranije izaberimo maksimizator h_i 2^{−s(i−j₀)} na budućem repu i≥j₀. On je strogi rekord j≥j₀ i zadovoljava

    h_j≥2^{(g−ε)j},     w_{j+m}≤2^{−(1−s)m}w_j.

Stoga je ||u(t_j)−u_*||₂≤C_s sqrt(w_j). Oduzimanjem te pogreške od donje mase istog pojasa slijedi

    T_*(Q_j)≥||M_j u_*||₂²≥c' w_j/δ_j
              ≥c'' 2^{−(γ+ε)j}/δ_j.

Ali hipotetska gornja T_*(Q_j)≤C2^{−apj} ima ap>γ+ε. Kontradikcija na proizvoljno kasnom izabranom podnizu.

## 5. Rezultat i točan jaz

Pod navedenim slow-tail hipotezama i g∈[0,1) stvarni terminalni rep ne može zadovoljiti

    T_*(R)=O(R^{-p}) za p>5(1−g)/(3−g).

Ekvivalentno, takav rep isključuje terminalni homogeni Sobolevov uvjet α>5(1−g)/(2(3−g)). Za g=0 dovoljno je p>5/3 ili α>5/6 (prijašnji jednostavni rez tražio je p≥5/2). Za g>0 ovo jača jednostavnu ogradu p>(5/2)(1−g). Rub p=5γ/(2+γ) nije zatvoren. Veći eksponent vremenskog sata zahtijeva sve hrapaviji terminalni trag.

Automatski dostupni eksponent p<2γ/(1+γ) iz §1 je strogo slabiji od zabranjenog praga. Razlika je

    5γ/(2+γ) − 2γ/(1+γ) = γ(1+3γ)/[(1+γ)(2+γ)] >0.

Dakle iz sadašnje akcije još ne možemo izvesti kontradikciju pozitivnog terminalnog nivoa. Grana g=1 nije obuhvaćena ovim argumentom. Nije zadana univerzalna gornja ograda enstrofije. Ni jedan član ne troši ¾D₃. Ne namećemo dekorelaciju ili nestajanje donora.

## 6. CORE

Neovisni audit Fourierove konvolucije, radijalnih eksponenata, dimenzijskog skaliranja, kompatibilnosti pragova, buduće selekcije i terminalnog repa: PASS za uvjetni dokaz. Izričito potvrđeno da automatski dobiveni p još ne doseže zabranjeni prag i da se ne smije proglašavati globalna regularnost.
