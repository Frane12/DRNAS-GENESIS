# DRNAS – CORE audit jačeg unutarnjeg reza i spektralnog sata

29. 12. 2026. Ovo je samostalan audit i nastavak javnog [MIDDLE_BAND_CORRELATION_BRIDGE](MIDDLE_BAND_CORRELATION_BRIDGE.md), [MIDDLE_BAND_KINETIC_MEMORY](MIDDLE_BAND_KINETIC_MEMORY.md) i [TERMINAL_TAIL_ADAPTIVE_CUT](TERMINAL_TAIL_ADAPTIVE_CUT.md). Privatni radni PDF nije objavljen. Uvjetne tvrdnje, neforsirani glatki NS na R³, ν>0. ¾D₃ netaknuto.

## 1. Jači unutarnji rez – provjera

Na kasnim strogim rekordima trajanja H=h_j, s dva ranije razmatrana spora repa e_j≍1/j ili 1/log j, D=4h_{j−1} i δ=e_j+e_{j−1}/2, vrijedi iz ranije memorije pri a=q√H<1/2 i floor(log₂(1/a))≤j:

    ||∇P_qv||₂, q||(1−P_q)v||₂ ≤ C√a.

Neka ℓ=P_qv i S=Sym∇ℓ. Bernstein za S i Fourier Cauchy za ℓ (∫_{|ξ|≤q}|ξ|^{-2}dξ=4πq) daju

    ||S||∞≤C q^{3/2}√a,  ||S||₂≤C√a,  ||ℓ||∞≤C q^{1/2}√a.

Cijepanjem v=ℓ+(1−P_q)v, ||Sv||₂≤C q^{1/2}a. U istom potpisanom radu W(P_q)=−2∫ψ[C₃+⟨Sv,r⟩], uz z≤2, ∫||r||²=δ, D+H≤5H, slijedi

    |W(P_q)| ≤ C H^{1/4}(a² + a^{3/2}√δ).

Za q₀=H^{-2/3}, a=H^{-1/6}, pravilan red je O(H^{-1/12}+√δ)=o(1). m≤j iz H=o(2^j). Ovo o(1) je apsolutna cijena rada po odabranom paru, ne apsolutna cijena svakog izvornog člana.

Na starom fizičkom rezu Q_j=Q_*2^{2j/5}, vrijedi i jača ocjena W(P_{Q_j/k_j})=o(1): u fizičkim jedinicama ||Sym∇P_Q u||∞≤C Q^{5/2}√U₀≤C_data Z_j. Točno skaliranje W je −2/(νZ_j)∫ψ[ν∫S_u:G_u+⟨S_u u,R⟩]dt. Zato

    |W(P_{Q_j/k_j})| ≤ C_data Σ_{i=j−1,j}(w_i+√(e_i w_i)) = o(1).

Uključeni su svi povratci prije prvog idućeg dosega. Ovdje nije uvedena nova disipacija. Budući da vanjski rez nosi strogo pozitivan W, q₀ i Q_j/k_j moraju ležati ispod njega za kasni par. Dakle

    A_j=max{Q_j,k_j H^{-2/3}}

je valjan pomak donje granice. Po aditivnosti odbačeni dio ima apsolutni rad o(1) po paru, odnosno kumulativno o(m) na m kasnih odabranih parova.

## 2. Koeficijenti potpisanog rada

Za obrnutu toplinsku usporedbu ζ=||∇e^{−(H−σ)L}v(H)||², |z−ζ|=O(√δ), a log ζ je konveksan. Na rubovima ζ≈1/2,1,2. Iz sekanti slijedi 1/4≤H/D≤1+o(1), pri čemu je donja ograda posljedica rekorda H. Iz lijeve spojnice log ζ i desnog produžetka:

    z̄_- ≤ 1/(2 log2)+o(1),
    z̄_+ ≥ 4(2^{1/4}−1)/log2−o(1).
    z̄_+ ≤ 1/log2+o(1),  z̄_-≥1/2−o(1).

Stvarni vanjski rad W(P_K)=2(z̄_+−z̄_-)+o(1). Uz §1 dobivamo na oba pojasa (Q_j,K_j] i (A_j,K_j]:

    b₀−o(1) ≤ W_M ≤ b₁+o(1),
    b₀=[8(2^{1/4}−1)−1]/log2=0.7410502912337039,
    b₁=2/log2−1=1.8853900817779268.

Konstante su kompatibilne s jednim i istim rezom. Iz relativne L² memorije i Cauchy za obje sredine, s H/D≤1+o(1), slijedi ||M_j u(t_j)||²≥(b₀²/2−o(1)) w_j/δ_j. Ni jedan od dva koeficijenta nije univerzalni trenutni predznak. Donja vrijedi na hipotetskim sporim parovima; gornja 1.88539 nije dovoljna za kontradikciju.

## 3. Jači terminalni prag i usporedba s našim adaptivnim rezom

Na grani g=limsup log₂h_j/j<1, iz budućeg odabira iz prethodnog rada postoji jak terminalni trag u_* i na odabranim rekordima ||u(t_j)−u_*||≤C_s√w_j. Stoga stvarna terminalna masa iznad A_j ima donju ogradu c w_j/δ_j. Kako A_j≥k_j H^{-2/3} i k_j w_j=ν²H,

    A_j T_*(A_j) ≥ c ν² H^{1/3}/δ_j →∞.

Uvjet O(Q^{-1}) terminalne kvadratne Fourierove mase sada je dovoljan za isključenje spore grane g<1. To je terminalna besovljevska tail-ograda; npr. Hdot^{1/2} je dovoljno, ali sama ograda nije dokazana.

Dodatno, za g>0 izaberemo buduće maksimalne rekorde j s H≥2^{(g−ε)j}, kako je već opravdano. Za 0<p≤1,

    A_j^p T_*(A_j) ≥ c Z_j^{p−1} H^{1−2p/3}/δ_j

s uključenim fiksnim faktorom ν. Desna strana divergira ako p>(1−g)/(1−2g/3)=3(1−g)/(3−2g), birajući ε mali. Za p≥1 primjenjuje se već prethodni endpoint p=1. Za g=0 endpoint je p=1, bez dodatne stope. Kombiniranjem s neovisnim ranijim [adaptivnim Reynoldsovim rezom](TERMINAL_TAIL_ADAPTIVE_CUT.md) dobiva se strogi dovoljni terminalni prag

    p > min{ 3γ/(1+2γ), 5γ/(2+γ) },   γ=1−g.

Dva odabira nisu dvije cijene u istoj bilanci, nego dva neovisna dovoljna testa. Za γ>1/7 prvi je bolji; za γ<1/7 drugi. Za g=0 automatska terminalna ograda iz kinetičkog sata doseže sve p<1, dok isključenje traži endpoint O(Q^{-1}). Taj rub NIJE dokazan. Za 0<γ<1 oba dovoljna praga još su iznad automatskog eksponenta 2γ/(1+γ). Posebno je razlika prvog i automatskog praga γ(1−γ)/[(1+2γ)(1+γ)]>0. Ne može se zatvoriti interpolacijom bez nove informacije.

## 4. Napomena o numerici

Konačni periodički MIX iz novog Work dodatka ima kontrolu identiteta W i punog tlaka; nema dovršen rekordni par. Zato se njegov potpisani broj ne uspoređuje s gornjim b₀. Nije ovdje neovisno reruniran niti su privatna polja objavljena.

## 5. Spektralni sat za gašenje energije – CORE PASS

Za ovaj dio dosta je e_j→0, ne posebna stopa, i U_*=0. U fizičkim jedinicama α=νZ/U, τ'=||R||²/(νZ)≥4α, jer ⟨R,u⟩=−2νZ. Tako τ≥−2 log(U/U₀)→∞, ali na etapi τ(t_{j+1})−τ(t_j)≤e_j/(1−e_j/2). Stoga |log U|=o(j) na kasnom I_j. Budući da na budućim etapama Z≥Z_j/2, T*−t≤C U(t)/(νZ_j).

Za fiksan malen ε>0 neka q_j=Q_ref 2^{(2/5−ε)j}, b_j=Q_ref 2^{(1/2+ε)j}. Iznad b_j enstrofija daje o(U(t)) energije; ispod q_j, integral niskog u_t do nultog terminalnog polja daje ||P_{q_j}u(t)||≤(T*−t)(C q_j^{5/2}U(t)+νq_j²√U(t))=o(√U(t)). Sve uniformno na I_j.

Za 0<ρ<4/5 izaberemo ε tako da (2/5−ε)/(1/2+ε)>ρ. Definiramo za ξ≠0 m(ξ)=max(0,floor(log₂(|ξ|/Q_ref)/(1/2+ε))), te x_ξ=τ(t)−τ(t_{m(ξ)}). U gore lokaliziranom pojasu m leži između floor(ρj) i j. Ako bi limsup_j Σ_{i=floor(ρj)}^j e_i<π√3, tada 0≤x_ξ≤L₀<π√3 na tom pojasu. Zamjenski sat τ ima isti prozorski limit jer e_i→0, a prozorski zbrojevi e_i su u toj grani omeđeni.

Neka η>0 bude dovoljno mali da (1+η)L₀<π√3. Definiramo nenegativni Fourierov množitelj p(x)=tan((1+η)x/(2√3))/√3, na [0,L₀], nulom lijevo i konstantom desno. Kontinuirana je Lipschitzova funkcija; p'=(1+η)(p²/2+1/6) na aktivnom dijelu. Na krajnjim točkama nema skoka.

Za f=u/√U, g_R=R/(α√U)+2f, y=||g_R||, vrijedi ⟨f,g_R⟩=0, ||f||=1, f_t=νLf−αf+αg_R i τ'=α(4+y²). Za F=⟨f,pf⟩, B=⟨f,p²f⟩ (realni produkt) dobiva se

    F'≥τ'⟨f,p'f⟩−2αF−2α y√(B−F²).

Zanemaruje se samo stvarni nenegativni νL član. Rayleighov kvocijent matrice s dijagonalom (F/2,0) i izvandijagonalom √(B−F²)/2 daje

    (2F+2y√(B−F²))/(4+y²)
       ≤ (F+√(4B−3F²))/4 ≤ B/2+1/6.

Zadnja nejednakost slijedi iz √s≤(1+s)/2 i (3F−1)²≥0. Kako gotovo sva f-masa leži u aktivnom pojasu, ⟨f,p'f⟩≥(1+η)(B/2+1/6)−o(1); F'≥(η/6−o(1))τ'. To je kontradikcija s ograničenim F i τ→∞.

Stoga je nužno

    limsup_j Σ_{i=floor(ρj)}^j e_i ≥ π√3,   0<ρ<4/5.

Ako a=limsup_j j e_j<∞, lijevo je najviše a log(1/ρ). Pustimo ρ↑4/5:

    a ≥ π√3/log(5/4)=24.385190881185665.

Dakle rep e_j~1/j s koeficijentom jedan nije spojiv s gašenjem U_*=0. Veći koeficijent i rep 1/log j nisu isključeni. Ovo nije univerzalna donja ograda svake pojedinačne etape ili svakog prozora.

## 6. Terminalni trag i rub g=1 – CORE PASS

Ako e_i=O(1/i), čak i bez g<1, iz integrabilnosti svakog fiksnog niskog P_q u_t slijedi slabi terminalni L² trag u_*. Na rekordu j uz b_j=Q_ref 2^{(1/2+ε)j}, 0<ε<1/10, iznad b_j je o(1) energije. Obrnuta toplina i puna greška R do reza m=2j daju

    ||P_{b_j}u(t_j)||≤||P_{b_j}u(t_{2j})||+Σ_{i=j}^{2j−1}√(e_i w_i)
                     ≤||P_{b_j}u(t_{2j})||+o(1).

Drugi korak je Cauchy, Σ_{j≤i<2j}e_i=O(1), Σ_{i≥j}w_i→0. Budući da T*−t_{2j}=O(2^{-2j}), integral niskog u_t do T* daje ||P_{b_j}(u(t_{2j})−u_*)||=o(1), jer (5/2)(1/2+ε)<2. Norme na rekordima stoga konvergiraju normi slabog traga; monotonost U i slaba konvergencija do T* proširuju jaki L² trag na cijelu putanju. Nije pretpostavljena regularnost tog traga. Za 1/log j isti Cauchy ne daje automatski o(1).

Dodatno, za e_i≍1/i, limsup i e_i<24.38519088 i g=limsup log₂h_i/i=1, U_*>0, potpisani spektralni sat radi uvjetno i na V=U−U_*. **Pretpostavi** terminalni rep O(Q^{-s}) za bilo koji s>0. Na niskom q_i iz §5, integracija u_t do T* i terminalna ograda daju za neki c>0 apsolutne pogreške

    ||P_{q_i}(u−u_*)||=O(2^{-ci}),
    ||P_{>q_i}u||²=V+O(2^{-ci}),
    |⟨P_{q_i}R,P_{q_i}u⟩|≤CνZ 2^{-ci}.

Duž n s w_n=2^{-o(n)}, V(t_n)≥w_n, biramo J→∞, J=o(n), |log V(t_n)|=o(J). Tada pri J≤i<n sve gornje pogreške nakon dijeljenja s V ili V² ostaju uniformno O(2^{-c'i}) za neki c'>0. Na f=P_{>q_i}u/√V unutar fiksne etape koristimo isti g_R s α=νZ/V i projiciranim R. ||f||²=1+O(2^{-c'i}), ⟨f,g_R⟩=O(2^{-c'i}), τ'/α≥4+y²−O(2^{-c'i}). Varijanca nakon ortogonalizacije f je B−F²/||f||²; Rayleighova računica i ograničeni p,p' daju F'≥(η/6−o(1))τ'. Na rastu reza q_i, F može izgubiti samo masu uklonjenog prstena/V, tj. O(2^{-c'i}) iz dviju ocjena na istom rezu. Zbroj svih takvih skokova od J je o(1). No τ(t_n)−τ(t_J)≥(1/2)Σ_{i=J}^{n−1}e_i→∞, jer J=o(n) i e_i≥c/i. Ponovno kontradikcija s ograničenim F.

Zato za taj rub g=1 i mali koeficijent uz 1/j nužni jaki pozitivnoenergetski trag ne može imati nikakvu pozitivnu potencijsku ogradu kvadratnog Fourierova repa. To je nužna hrapavost, **ne** dokazana nemogućnost takvog traga.

## 7. Status audita

Neovisni CORE provjerio §5–6: PASS za navedene hipoteze. Posebno provjereni Rayleighov predznak, faktor 4 u satu, uniformnost prozora, proširenje množitelja bez skoka, jaki L² limes, dijeljenje s V(t_n), i svi rubni skokovi. §1–3 provjereni su izravnim izvodom i kompatibilnošću pragova. Ograda za opći g=1, terminalni rub bez potencijske regularnosti i kumulativni potpisani rad ispod b₀ još su OTVORENI. Nijedna cijena nije dodatak rezervi ¾D₃.
