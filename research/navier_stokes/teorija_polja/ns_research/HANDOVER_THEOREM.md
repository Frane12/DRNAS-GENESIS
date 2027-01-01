# Koliko košta preuzimanje rasta u istom fluidu

Na glatkom prefiksu neforsirane 3DNS na ℝ³ izvodimo dva različita testa. Prvi prati promjenu nositelja i smjera čak i kad je Z konstantan. Drugi daje konačan zajednički račun **regeneracije povrh stvarnog pasivnog prijenosa**. Nema pretpostavljenog znaka Hessiana. Globalna regularnost svih podataka ostaje **OPEN**. ¾D₃ ostaje netaknuto.

## I. Jednadžbe i pretpostavke

Pretpostavimo ν>0, realno solenoidalno glatko rješenje na [0,T], primjerice dovoljno glatko u vremenu s vrijednostima u H⁶, s jednakošću energije i standardnim tlakom koji opada u beskonačnosti. Za granično vrijeme svi iskazi vrijede prvo na kompaktnim glatkim prefiksima. Pišemo E=∫|u|²/2, Z=∫|ω|²/2, E′=−2νZ, Aᵢⱼ=∂ⱼuᵢ, A=S+Ω, D=∂ₜ+u·∇, L=D−νΔ, H=∇²p, q=tr A²=|S|²−|ω|²/2. Norma matrice bez posebne oznake je Frobeniusova. T=∇²(−Δ)⁻¹ u formulama s izvorom. Rabimo sve frekvencije. Mjerljive oznake χₐ≥0 sa ∑χₐ=1 prenosimo volumenski očuvanim tokom, Dχₐ=0. Za parcijalne integracije s derivacijama uzimamo glatke oznake. Integrali se dobivaju rezom na velikim kuglama i limesom. Na torusu srednjaci zamjenjuju integrale.

    Lu=−∇p,  LA=−A²−H,  H=Tq,  Lω=Sω,
    Lq=−2 tr A³−2 S:H−2ν∑ᵢ tr[(∂ᵢA)²].

Na spektralno odrezanom rješenju definiramo stvarni ostatak ρ=Du+∇p−νΔu. Desnim stranama dodajemo redom ρ, ∇ρ, r=curl ρ i 2 tr(A∇ρ). Ne zamjenjujemo H projekcijom Hessiana samo na zadržane frekvencije. Tlak ima puni trag −q. U Lq posljednji član s gradijentima nije općenito kvadrat Frobeniusove norme.

## II. Povećanje iznosa, zakret i obnova

Neka su w=ω, m=|w|², s=Sw, P=w·s, F=Dw=s+νΔw+r. Za m>0 pišemo ξ=w/√m, α=P/m, b=s−αw. Tada

    D(m/2)=P+νw·Δw+w·r,
    Dξ=(I−ξξᵀ)F/√m,
    D(wwᵀ/2)=(w·F/m)wwᵀ + sym[w⊗(F−(w·F/m)w)].

Drugi član ima trag nula. Oba se na w=0 u tenzorskoj formuli postavljaju na nulu. Fiksni kosi smjer dobiva se jednom kontrakcijom cijele matrice. Za pokretni e(t) vrijedi dodatni član 2e′ᵀGe. Promjena m ne ovisi o koordinatama.

Iz Ωw=0 i DS=−S²−Ω²−H+νΔS+sym∇ρ slijedi

    DP=|s|²−wᵀHw+ν(2Δw·s+wᵀΔS w)+2r·s+wᵀ∇ρ w,
    |s|²=mα²+|b|²,
    Dα=|b|²/m−α²−ξᵀHξ
        +ξᵀ(νΔS+sym∇ρ)ξ+2b·(νΔw+r)/m.

Za Jₛ=w×s dio DJₛ koji dolazi iz −H u DS jest −w×Hw. U D|b|² taj dio je

    R=−2b·Hw=2 Jₛ·(−w×Hw)/m.

Stoga mogu istodobno vrijediti −wᵀHw<0 i R>0. Za w=(1,0,0), S s prvim stupcem (1,1,0), dijagonalom (1,−1,0) i ostalim slobodnim komponentama nula, uz H₁₁=1, H₂₁=H₁₂=−1 i tr H=−q, daju −1 i +2. Ovo je lokalna algebra. Zasebna DNS provjera traži oba uvjeta i kasniji predznak P na istim oznakama. R utječe na buduću geometriju preko |b|². Ne dodaje se DP. Izotropni H ne daje moment. U longitudinalnoj kontrakciji ostaje −m tr(H)/3. Izravno zakretanje vrtložnosti još sadrži w×(νΔw+r).

Uz disipaciju ℒ=ν∫|∇w|² vrijedi Z′=∫P−ℒ. Računamo

    ℒ′=−2ν∫Δw·(s+νΔw+r)−2ν∫∑ᵢⱼ Sᵢⱼ(∂ᵢw·∂ⱼw).

Posljednji član dolazi iz [D,∂ᵢ]w=−∑ⱼ∂ᵢuⱼ ∂ⱼw. U Z″ ostaje **+2ν∫∑ᵢⱼ Sᵢⱼ(∂ᵢw·∂ⱼw)**. Za Galerkin je ∫Δw·r=0 zbog razdvojenih frekvencija. Svaki je član obračunan jednom.

## III. Tko prima, a tko šalje

Gₐ=∫χₐ wwᵀ/2, Kₐ=∫χₐ uuᵀ/2. Za h=|v|²/2, v=w ili u, difuzijski prijenos a→b definiramo kao

    Fₐᵦ=ν∫(χᵦ∇χₐ−χₐ∇χᵦ)·∇h,
    ν∫χᵦ v·Δv=−ν∫χᵦ|∇v|²+∑ₐFₐᵦ.

F je antisimetrična. Ista zamjena vrijedi komponentno za simetrične produkte. U K je preostali rad −sym(u⊗∇p)+sym(u⊗ρ). U G ga čine sym(w⊗s)+sym(w⊗r). U računu konačnih oznaka dodaje se ∫hDχₐ, a razlika kvadrature prema izravnom Eulerovu računu čuva se zasebno. Za trzaj vrijedi D²u=uₜₜ+A uₜ+∇(Du)u.

Tlačni izvori daju usmjereni račun

    Hₐ=T(χₐq),   Bₐᵦ=−∫χᵦ wᵀHₐw,   Qₐᵦ=−2∫χᵦ S:Hₐ,
    Rₐᵦ=−2∫χᵦ b·Hₐw.

Zbroj po a vraća odgovarajući rad u b. Ove matrice nisu antisimetrične. U njima su i povratni i dijagonalni unosi. Bliski dio je umnožak periodičke konvolucijske jezgre T sa C² rezom na udaljenostima od 0,4 do 0,8. Daleki dio je točna razlika. Kontakt pripada bliskom dijelu. Na ℝ³ ista definicija koristi distribucijsku jezgru s glavnom vrijednošću i kontaktom. Pojedini izdvojeni izvor ne mora imati nultu sredinu.

Za uzročno uređen povrat izdvajamo f=−2χ_N S:T(χ_C q) iz Lq. U(t,s) označuje propagator skalarne advekcije i difuzije s istim u. Za I₁=[0,a], I₂=(a,t] i a=0,25 definiramo

    hᵢ(t)=∫_{Iᵢ∩[0,t]} U(t,s)f(s) ds,
    q=h₁+h₂+q_ost,  H=T h₁ + T h₂ + T q_ost.

To je Duhamelova dekompozicija izvora, s početnim q i svim ostalim kanalima u q_ost. Poslije a stari zapis nema novi izvor. Slijedi ½d‖h₁‖₂²/dt=−ν‖∇h₁‖₂². U račun povratka C→N→C ulazi −∫χ_C wᵀT hᵢ w u DP. Njegov integral s težinom (b−t) je dio promjene Z_C kroz povijest P_C. Ne zbraja se s B. Ne označava povrat materijalne mase između oznaka. U diskretnoj provjeri izvor se integrira trapezima između pohranjenih čvorova. Svaki dio impulsa prenosi se svim stvarnim RK4 međukoracima do prijema. Povećanjem gustoće čvorova provjeravamo i ovu dodatnu aproksimaciju.

## IV. Cijena promjene nositelja pri fiksnoj normalizaciji

Za Z>0 povucimo w natrag u početne volumenske koordinate X i postavimo ψ=w(X,t)/√(2Z). Tada ‖ψ‖₂=1 i

    ‖ψ′‖₂²=∫ |Dw|²/(2Z) − (Z′/(2Z))².

Uklonjen je zajednički porast amplitude. Desna strana sadrži i lokalnu promjenu relativnih amplituda i zaokret. Za bilo koje prostorno ovisne simetrične testove 0≤Bₐ≤I fiksne u materijalnim koordinatama, p=∫∑χₐ ψᵀ Bₐ ψ zadovoljava |p′|≤2√(p(1−p))‖ψ′‖₂. Doista, za M=∑χₐ Bₐ vrijedi M²≤M, ψ′⊥ψ i ‖(M−pI)ψ‖₂²≤p−p². Stoga svaki neto prijelaz plaća barem

    ∫_a^b ‖ψ′‖₂ dt ≥ |arcsin√p(b)−arcsin√p(a)|.

Na rubovima korigiramo p u (ε,1−ε) linearnim skupljanjem i uzimamo limes. Za gornju ocjenu istodobnih testova uzima se supremum na jednom intervalu. Dopustivi su povratci na vremenski disjunktnim intervalima. Više osi jednog događaja ne troši više kopija istog računa. Sama ova cijena još nema poznatu konačnu apsolutnu gornju ogradu iz energije.

## V. Neovisni zajednički račun nove regeneracije na ℝ³

Za isti U, usporedimo na izlazu intervala [a,b] stvarni w s v=U(b,a)w(a) po komponentama. Nema druge NS evolucije. Duhamel, L¹ kontrakcija za vektore (Kato ili pozitivnost i očuvanje Lebesgueove mjere) i ‖S‖₂²=Z daju

    ‖w(b)−v‖₁ ≤ ∫_a^b ‖Sw‖₁ dt ≤ √2 ∫_a^b Z dt.

Dovoljna je integrabilnost razlike. Slijedi donja cijena koja istodobno vidi sve tri osi, mješovite članove i povratke u bilo koju materijalnu zonu. Neka su Gₐᵛ tenzori istih izlaznih oznaka s v, a M=‖w(b)‖∞+‖w(a)‖∞. Budući da ‖v‖∞≤‖w(a)‖∞ i da je nuklearna norma tenzorskog produkta umnožak normi, iz wwᵀ−vvᵀ=(w−v)wᵀ+v(w−v)ᵀ dobivamo

    c[a,b] = (2/M)∑ₐ ‖Gₐ(b)−Gₐᵛ‖_* ≤ ‖w(b)−v‖₁.
    ∑ⱼ c[aⱼ,bⱼ] ≤ [E(0)−E(T)]/(√2 ν).                       (1)

Nulti M daje cijenu nula. Vrijedi za vremenski disjunktne intervale i proizvoljne mjerljive particije uključujući prebrojive, uz monotonu konvergenciju. Izlazni smjerovi mogu se birati proizvoljno. Usporedba uzima isti smjer za oba polja. Test obuhvaća i izmjenu dominantnog smjera uz nepromijenjen trag. Ako se traži samo ukupan rast Z, kontrakcija U u L² daje ∑‖Gₐ(b)−Gₐᵛ‖_*≥[Z(b)−Z(a)]₊. Ova slabija cijena je sadržana u (1).

Za deformaciju vrijedi slična ograda bez hipoteze o predznaku tlaka. Koristimo div–curl teorem Coifmana, Lionsa, Meyera i Semmesa, *Compensated compactness and Hardy spaces*, J. Math. Pures Appl. 72 (1993), i omeđenost Rieszovih transformacija na Hardyjevu prostoru ℋ¹. Za svaki j polje ∂ⱼu je solenoidalno, ∇uⱼ je gradijent, oba su u L². Zbrajanjem njihovih skalarnih produkata dobivamo q. Zato ‖q‖_{ℋ¹}≤C‖A‖₂² i ‖H‖₁≤C_H‖A‖₂². To je globalni račun prije dijeljenja izvora maskama. Rezanje q može uništiti kompenzaciju. Vidi i [raniji Hardyjev račun](../sustavi_4_0/systems_adversarial/MIDDLE_CORE_ALL_MATERIAL_ZONES_HARDY_HEAT_LEDGER.md).

    ∑ⱼ ‖A(bⱼ)−U(bⱼ,aⱼ)A(aⱼ)‖₁ ≤ (1+C_H)[E(0)−E(T)]/ν.      (2)

Dokaz je ista kontrakcija za LA, uz ‖A²‖₁≤‖A‖₂². Za S koristimo simetrični dio. Jednostrane nagrade i povratke ograničavamo iz istoga računa. (1) i (2) nisu dvije zalihe energije. Za konačni Galerkin ostaci ulaze dodatno, a odrezani pasivni propagator ne smije se proglasiti L¹ kontrakcijom. Brojčani pokusi ne verificiraju analitičku premisu.

## VI. Granica isključenja

Ako na svakom dovoljno kasnom disjunktnom prijelazu ∑‖ΔGₐ‖_* prema pasivnom stanju iznosi barem δⱼ Zⱼ, tada je divergencija ∑ δⱼ Zⱼ/Mⱼ dovoljna za isključenje. Može se također zahtijevati nesumabilno odstupanje deformacije u (2). U oba kriterija svi povratci ostaju u nizu. Za Zⱼ=2ʲZ₀ i Mⱼ reda Zⱼ²/ν³ čak i stalni δⱼ daje sumabilnu donju cijenu reda ν³/Zⱼ. Time ovaj pokušaj univerzalne kontradikcije ostaje otvoren. Takav niz cijena nije konstruirana NS singularnost. Posebno je još potrebno kontrolirati slučaj kad velik dio preuzimanja dolazi iz U, ili kad visine rastu brže od potrošnje. Nijedan od ovih testova ne troši log 2 kao dodatni izvor. **GLOBAL REGULARITY OPEN.**

### Egzaktni pregled mogućih uvjeta

[GENESIS](../../../../runtime/core/integration/fluid3d/handover/genesis.py) uzima Rⱼ=2ʲR₀. Za svaki dovoljno velik j pretpostavlja barem c·2^{γj} prijelaza takvih da je ∑ₐ‖Gₐ−Gₐᵛ‖_* ≥ c·Rⱼ·2^{−λj}/jᵖ i M≤C·2^{βj}. Svi intervali su disjunktni i između razina. To su premise o ponašanju rješenja, izvan numeričke provjere. Tada iz (1) slijedi nužnost konvergencije reda ∑ⱼ 2^{(1+γ−λ−β)j}/jᵖ. Pozitivan eksponent ili nulti eksponent uz p≤1 isključuje postojanje takva niza. Za podniz se mora provjeriti upravo njegova suma. Jedan prijelaz po razini pri β=2, λ=γ=p=0 ostaje OPEN. Isti se uvjet može primijeniti i na preuzimanje bez udvostručenja, uz neovisno zadanu skalu Rⱼ. U zasebnom računu ponovno se provjeravaju [fiksni pojasevi](SIMULTANEOUS_THEOREM.md). Njihova cijena ne pribraja se materijalnoj.
