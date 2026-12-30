# DRNAS — selektivna helicalna visoka regeneracija: prag i nužna dvostruka cijena

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja W_HELICITY_OPTIMAL_FORCE_DISPERSION. Puni neforsirani 3DNS na R³, ν>0. Nema pretpostavljene homochiralne decimation dinamike, nema dodatne rezerve; ¾D₃ netaknuto. Ovdje dokazujemo dodatne cijele podklase regularnosti, ne globalnu univerzalnu ogradu.

## 1. Simetrična trijada: kritični niži derivat smije biti na BILO KOJEM faktoru

Neka c_*= (2π²)^(-1/6) bude Hdot^(1/2)→L³ Sobolevljeva konstanta u prethodno korištenoj unitarnom Fourierovu prikazu. Za glatka realna solenoidalna a,b,c definiramo
    T(a,b,c)=−[〈Λa,(b·∇)c〉+〈Λc,(b·∇)a〉]/2.
T(u,u,u)=P₁=〈Λu,N(u)〉. Na trijadi k+p+q=0, b̂(p)·p=0 i cijela simetrizacija daje faktor −i(|k|−|q|)(q·b̂(p))/2 uz â(k)·ĉ(q). 
Apsolutni modul prije faktora 1/2 omeđen je proizvodom amplitude triju faktora i bilo kojeg od sljedećih DVA radijusa:
    |p||q|, |p||k|, |k||q|.
Prve dvije ograde: ||k|−|q||≤|p|, |q·b̂|≤min(|q|,|k|)|b̂|. Treća: ||k|−|q|| min(|q|,|k|)≤|k||q|.
Nema upotrebe nezavisnih maksimalnih kutova tri stvarna moda.

Za odabrani faktor x koji nije deriviran u toj ogradi, ostala dva označi y,z. Primijeni Plancherel s apsolutnim Fourierovim amplitudama (njihove inverzne transformacije imaju identične Hdot^s norme; realnost čuva parnost Fourierovih amplituda), zatim Hölder L³×L³×L³ i Sobolev:
    |T(a,b,c)| ≤ (c_*³/2) √(C_x M_{3,y} M_{3,z}),
gdje C_x=||Λ^(1/2)x||², M_{3,x}=||Λ^(3/2)x||². Vrijedi za BILO KOJI označeni x, a ne samo advektor. Također
    |T(a,b,c)|≤(1/2) ||F^-1|x̂|||_∞ √(Z_y Z_z),  Z_y=||Λy||².
Ove nejednakosti iz trostrukog Fourierova integrala vrijede za stvarne pune faze; apsolutni bound koristi se nakon egzaktne simetrizacije, ne prije. Dokaz početi na Schwartz/test funkcijama i proširiti po gustoći na regularne prefikse.

## 2. Čiste nelinearne chiralne interakcije ne hrane ukupni kritični C

u=v+w, gdje su v=u_s, w=u_{−s} pune helicalne Fourierove projekcije. Obje su solenoidalne, realne, orthogonalne u svim radijalnim Sobolevljevim normama. Čak i kada bi N(v) proizveo suprotnu chiralnost, 〈Λv,N(v)〉=s〈curl v,N(v)〉=0, jer je nelinearni helicitetni identitet za bilo koje legalno polje. Isto za w. ZATO točno
    P₁ = T(u,u,u)−T(v,v,v)−T(w,w,w)
       = Σ svih ŠEST miješanih rasporeda (tri s jednim w, tri s dva w).
Nema tvrdnje da cijela čista chiralnost ostaje invariantna kroz punu evoluciju.

U svakom miješanom terminu izaberi JEDAN w kao niži derivat iz §1. Za tri rasporeda s jednim w ostala dva daju M_{3,v}, a za tri s dva w daju √(M_{3,v} M_{3,w}). Zato
    |P₁| ≤ (3c_*³/2)√C_w (M_{3,v}+√(M_{3,v} M_{3,w}))
        ≤ K √C_w M₃,    M₃=M_{3,v}+M_{3,w},
    K₀=3(1+√2)/4,  K=K₀ c_*³.
Zadnji faktor slijedi kao najveća svojstvena vrijednost matrice [[1,1/2],[1/2,0]], tj. ≤(1+√2)/2. Izbor s proizvoljan u svakom presjeku. Dakle vrijedi s C_w=min(C_+,C_−).

**Novi dovoljni kritični prag** (cilj nije optimalnost ili literaturna novost):
    C_ch=ν²/K²=[32π²/(9(1+√2)²)]ν²≈6.0208227723 ν².
Ako je min(C_+,C_−)≤C_ch na cijelom završnom glatkom prefiksu, C′=2P₁−2νM₃≤0. C omeđen; ESS ⇒ glatki nastavak. Cijela ta povijesna podklasa SAFE, terminalni outside rep UNSAT. Može koristiti konzervativni prag 6ν², jer 27(3+2√2)<16π² (racionalne granice √2<1.415 i π>3.14). Ovo je dovoljan uvjet za cijelu navedenu povijest, NE početni invariant sam po sebi. Dopušta proizvoljno veliku većinsku kritičnu pohranu; ne nameće omeđenost κ.

## 3. Jači zaključak: samo visoki manjinski REP treba biti mali

Fiksni ili stvarni promjenjivi R≥0, w=w_L+w_H=same chirality projections na r≤R, r>R. U svakom od šest miješanih termina §2 podijeli SAMO prethodno označeni w faktor; ostala dva ne rastavljaj. Tada svaki termin ide točno jednom u low ili high, bez dvostrukog računa. 
High koristi prvu §1 ogradu i low drugu, dobivamo:
    |P₁| ≤ K√(C_{−s,>R}) M₃ + K₀ ||F^-1 |ŵ_L|||∞ Z.
Fourierov Cauchy daje ||F^-1 |ŵ_L|||∞≤ R^(3/2)√U/(√6 π). Neka B=K₀/(√6 π)≈0.2352943240. Budući da možeš birati s po aktualnom presjeku, vrijedi
    **C′ ≤ 2B R^(3/2)√U Z + 2(K√C_{min,>R}−ν) M₃**, 
    C_{min,>R}=min(C_{+,>R},C_{−,>R}).
Ne diferenciramo projektore niti maske (dijelimo trenutni trilinearni rad); nema komutatora pomičnog cutoffa u ovoj nejednakosti. Puni tlak je u N. Suštinski je korištena puna međusobna energijska i helicitetna kompenzacija.

Ako za neki fiksni konačni R na cijelom kasnom glatkom prefiksu C_{min,>R}≤C_ch, onda
    C(t)≤C(a)+2B R^(3/2)√U(a) ∫_a^t Z
        ≤C(a)+B R^(3/2) U(a)^(3/2)/ν.
Isto ako se R(t) mijenja, ali je ∫ R(t)^(3/2)√U Z konačan. Dodatno dovoljan uvjet: ∫ (K√C_{min,>R}−ν)_+ M₃ konačan; NE pretpostavljamo da je M₃ ukupno konačan. Na nenultom polju min-izbor uključuje i slučaj kada se dominacija chiralnosti proizvoljno često mijenja. Granice jednakosti uključene.

**Stvarni smisao:** nije potrebno da ukupni manjinski C bude malen; njegova niska pohrana može biti velika. Važno je da ti isti mali modalni donor/receiver repovi ne mogu oboje ostati iznad kritičnog praga. Time su egzaktno zatvorene sve eventualne 5-bit liveness podklase s ovim dodatnim predikatom, bez pretvaranja početnog svjedoka u cijelu granu.

## 4. Svako potpuno C-udvostručenje zahtijeva istodobno visoke obje chiralnosti

Na stvarnoj istoj putanji uzmi disjunktni potpuni rekord [a_j,b_j], C(a_j)=m_j, C(b_j)=2m_j i m_j≤C≤2m_j (zadnji prolaz donjeg reza prije prvog gornjeg). U_j=U(a_j), E_j=∫_{a_j}^{b_j} Z=(U_j−U(b_j))/(2ν)>0. Definiraj stvarni donor cutoff
    R_j = [m_j/(4B √U_j E_j)]^(2/3).
To je konstantan rez unutar rekorda; koristi njegovu zatvorenu stvarnu povijest, nije prognoza s budućim podacima. Niski rad integriran je ≤m_j/2. Zato na S_j={t∈[a_j,b_j]: C_{min,>R_j}(t)>C_ch}, 
    ∫_{S_j} (K√C_{min,>R_j}−ν) M₃ dt ≥ m_j/4.
Posebno S_j neprazan i mora postojati stvaran presjek u kojem **OBJE** chiralnosti imaju visok kritični rep >C_ch, bez obzira na njihov početni odnos, sve prethodne padove i prostorne faze. Kako je E_j disjunktna obična kinetička cijena, E_j→0 na hipotetskom nizu, R_j/m_j^(2/3)→∞ (U_j≤U₀).

Dodatno C_{min,>R_j}≤C/2≤m_j i Z≥R_j(C_{+,>R_j}+C_{−,>R_j})>2R_j C_ch na S_j. Zato 
    |S_j|≤E_j/(2R_j C_ch),
    ∫_{S_j} M₃ dt ≥ √m_j/(4K),
    ess sup_{S_j} M₃ ≥ C_ch √m_j R_j/(2K E_j).
Dakle nužna obnova je istodobno sve brža, prostorno sve viša i ima sve veći M₃ vrh. Ovaj M₃ NIJE zaštićena rezerva D₃; ne pokušavamo ga proglasiti plaćenim kao dodatnu energiju. Ne tvrdi se da su S_j povezani ili da je M₃ monotoni; mjera uključuje sve disjunktne prolaze. Dodatna konačna podklasa SAFE ako za sve dovoljno velike rekorde jedna od dvije gornje stvarne uvjetne visoke cijene ne može biti dosegnuta. Da bi to bilo dokazivo za klasu, potrebno je iz njezine dinamike izvesti baš tu ogradu, ne pretpostaviti je radi rezultata.

## 5. Reproducibilni gate

[audit_selective_helical_tail.mjs](audit_selective_helical_tail.mjs) izvršen točnim cjelobrojnim računom: PASS za 137.152 dopuštena trojstva pozitivnih cjelobrojnih radijusa (sve tri trijadne nejednakosti), šest miješanih rasporeda i racionalni konzervativni prag C_ch>6ν². Kontinuirana nejednakost slijedi iz analitičkog dokaza §1, ne iz enumeracije. Ovaj gate ne predstavlja nezavisni 3DNS run.

## 6. Status

DOKAZANO (analitički izvod): simetrizirana trijada dozvoljava izbor manjinskog faktora, čisti chiralni radovi nestaju iz istog P₁, visokorepni prag s mogućom promjenom dominantne chiralnosti, egzaktna potrebna zajednička akcija na kompletnim rekordima. Neovisni ljudski/matematički audit i univerzalni bound ostaju otvoreni. Codexova zasebna prijavljena podklasa s 8[κ(1−v)]² min(C_+,C_−)≤C ima drugačiji scope i ne oduzima se od ove bilance; čeka puni izvod. Puni visoki rep iz §4 može ostati neograničen; to je sada precizna daljnja meta, uz W potpisanu disperziju. Nema novog 3DNS runa. ¾D₃ netaknuto.
