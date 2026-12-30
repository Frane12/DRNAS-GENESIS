# DRNAS — potpuna helicalna trijada: zajednički C/W potpis i selektivna visoka regeneracija

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja SELECTIVE_HELICAL_HIGH_TAIL_CRITERION i W_HELICITY_OPTIMAL_FORCE_DISPERSION. Puni neforsirani 3DNS R³; ν>0. Jedna stvarna sila, jedan B/M₃ račun, nema novih rezervi, ¾D₃ netaknuto. Ovdje nije uveden helical-decimated sustav.

## 1. Dvije fizičke neutralnosti na svakoj potpunoj trijadi

Na k₁+k₂+k₃=0, r_i=|k_i|>0, s_i∈{−1,+1}, x_i=s_i r_i, a_i=û_{s_i}(k_i). Uz N=Π(u×ω) (gradijent iz konvekcije uklanja Leray) i stvarne kompleksne faze, definiraj Ξ=Re[a₁·(a₂×a₃)]. U kompletnom paru donorskih permutacija:
    a₂×x₃a₃+a₃×x₂a₂=(x₃−x₂)a₂×a₃.
Ciklički potpuni potpis je točno
    T₁=(x₃−x₂)Ξ,  T₂=(x₁−x₃)Ξ,  T₃=(x₂−x₁)Ξ.
Ovi T su gustoće nelinearnog rada bez globalnog Fourierova faktora; stvarni P_f=〈f(Λ)u,N〉 na simetričnom skupu Ω dobiva se
    P_{f,Ω}=(2π)^(-3/2)/6 ∑_{s₁,s₂,s₃} ∫_{Ω,k₁+k₂+k₃=0} ∑_i f(r_i)T_i dk₁ dk₂.
Faktor 1/2 iz parnih donorskih permutacija i 1/3 iz tri cikličke pozicije, kad se integriraju SVE uređene trijade. Za pojedinačan neuređeni trostruki skup ne primijeniti dodatni faktor 1/6. Ω mora biti invariantan pod zajedničkom permutacijom (k_i,s_i); nema odabiranja pojedinog pogodujućeg primatelja izvan kompletne trijade. U sparivanju s a_i Leray tlakom ne mijenja vrijednost; u vremenskoj dinamici puni N ostaje.

Izravno ∑T_i=0 i ∑x_i T_i=0. Ovo je istodobno egzaktna kinetička i helicitetna neutralnost, a Ξ je stvarni geometrijsko-fazni odgovor, ne slobodna varijabla. Sve tri komponente rade zajedno.

## 2. Koja trijada može napajati obje chiralnosti?

Za čistu (svi s_i=s) trijadu C-potpis S_C=∑r_i T_i=s∑x_iT_i=0. Ali ta trijada može prebacivati već postojeću C pohranu između radijusa; nije nužno njezin visokofrekvencijski potpis nula.

Za miješanu trijadu permutiraj tako da su a,b istog znaka s, o suprotnog −s, r_a≤r_b. Koristi odgovarajuće cikličko Ξ nakon permutacije. Tada
    T_a=−s(r_o+r_b)Ξ, T_b=s(r_o+r_a)Ξ, T_o=s(r_b−r_a)Ξ,
    S_C=2s r_o(r_b−r_a)Ξ=2r_o T_o.
Kritični C rad obje chiralnosti jednak je per kompletnoj miješanoj trijadi. Ako r_a=r_b, nema ni C ni W rada (vidi §3), ali može postojati razmjena T_a=−T_b na istom radijusu. Ako r_b>r_a i S_C>0, niži od istosmjernih modova je donor, viši i suprotna chiralnost su primatelji. Ako S_C<0, sva tri predznaka se preokreću. Nijedna konfiguracija ne dobiva predznak bez stvarnog Ξ.

**Isti visoki rez R na obje chiralnosti:** za miješanu trijadu, visoki C rad suprotne chiralnosti jednak je 1_{r_o>R}r_o T_o. Visoki rad istosmjernog para:
    R<r_a:     r_a T_a+r_b T_b = S_C/2;
    r_a≤R<r_b: r_b T_b;
    R≥r_b:     0.
Dakle oba visoka potpisa imaju znak S_C ili su nula; NIKADA se ne proturječe na istoj miješanoj trijadi. Strogo pozitivno zajedničko napajanje moguće je točno kad S_C>0 i r_o,r_b>R. Kod r_a=r_b oba ukupna visoka potpisa su nula jer zajednički rez ne razdvaja iste radijuse. Ova karakteristika pripada cijeloj miješanoj trijadi; čiste trijade, druge miješane trijade i viskoznost mogu promijeniti ukupni saldo, ne tvrdi se da su oba C_{s,>R} derivata istog znaka u cijelom fluidu.

## 3. Egzaktni W/C multiplikator, s cijelim negativnim radom

w(r)=αr²+βr, αa_phys=1−v, β=v−2αa_phys, a_phys=Z/C; ostale oznake kao prethodno. Kvadratni rad S₂=∑r_i²T_i=Ξ (x₂−x₁)(x₃−x₁)(x₃−x₂) (Vandermonde). Zato:
- čisto helicalna trijada: S_C=0, S_W=αS₂, koji može imati oba znaka;
- miješana: 
    S₂=s(r_b−r_a)(r_o+r_a)(r_o+r_b)Ξ,
    **S_W=Γ S_C, Γ=β+α(r_o+r_a)(r_o+r_b)/(2r_o)**.
Za r_a=r_b oba rada nestaju; ne dijelimo s nulom S_C. R≥a_phys i sva tri r_i≥R jamče Γ≥v>0, jer (r_o+r_a)(r_o+r_b)/(2r_o)≥(√r_a+√r_b)²/2≥2R. U nižim granama Γ može biti negativan, pa pozitivni C rad može koštati W, a njegov stvarni povratak može obnavljati W. Ne smiju se odbaciti negativni ni Γ<0 radovi. Odvojeno zadržati čiste W donore. 
Ovo daje egzaktan zajednički ledger W/C: na svakoj simetričnoj podklasi miješanih trijada isti Ξ se pojavljuje u odnosu Γ, a ne dva maksimuma. Ne smije se zaključiti integral W iz samog neto C bez kontrole stvarnog Γ i potpisanih povrataka.

## 4. Plaćeni sektor skoro jednakih istosmjernih radijusa

Za miješanu trijadu definiraj θ=(r_b−r_a)/(r_a+r_b)∈[0,1). Ako θ≤ε<1, iz trokuta r_o≤r_a+r_b slijedi
    |S_C|≤2r_o(r_b−r_a)|Ξ|≤8ε/(1−ε²) r_a r_b |a_a||a_b||a_o|.
Primijeni Fourierovu majorantu iz SELECTIVE_HELICAL_HIGH_TAIL_CRITERION s nižim H^(1/2) derivatom na suprotnoj chiralnosti i dvama H^(3/2) derivatima na istosmjernoj. Tri položaja suprotne chiralnosti za svaki znak, faktor 1/6 iz §1. Za cijeli simetrični sektor N_ε (samo miješane θ≤ε):
    |P_{1,N_ε}|≤[4c_*³ ε/(1−ε²)](√C_- M_{3,+}+√C_+ M_{3,-})
             ≤[4c_*³ ε√C/(1−ε²)] M₃,
c_*=(2π²)^(-1/6), M₃=||Λ^(3/2)u||².
Ovo je stvarna geometrijska mala razlika istosmjernih radijusa, ne pretpostavljena decorrelation. Na punom C rekordu m≤C≤2m odaberi
    ε_j=min(1/2,3ν/(32c_*³√(2m))).
Tada |P_{1,N_ε}|≤ν M₃/2 (jer 1/(1−ε²)≤4/3). Plaćeno je točno pola postojeće viskozne cijene u C bilanci, ne cijeli M₃ dvaput.

## 5. Zajednička C cijena samo na visokim razmaknutim miješanim trijadama

Ostatak miješanih θ>ε_j podijeli disjunktno: L_R s min_i r_i≤R, H_R s min_i r_i>R. Čiste trijade imaju nulti P₁. Za L_R koristi simetriziranu advective trilinear form iz prethodnog audita (puni donor parovi u rotacijskoj i advective formi isti su na simetričnom skupu). Bilo koji low faktor može biti bez derivata; na preostala dva radijusa ostaje faktor 1/2. U zbroju signs A(k)=∑_s|û_s(k)|≤√2|û(k)|. Niska majoranta L∞≤√2 R^(3/2)√U/(√6π), dva L² derivata ≤√2√Z svaki. Zbroj tri mogućnosti za low slot samo gornja ograda unije, ne tri nezavisne plaćene cijene. Dobivamo
    |P_{1,L_R}|≤L R^(3/2)√U Z,   L=√3/π.
N_ε i L_R i H_R su disjunktni. 
    C′≤2 P_{1,H_R}−ν M₃+2L R^(3/2)√U Z.
Za stvarni potpuni rekord [a_j,b_j], C(a_j)=m_j,C(b_j)=2m_j i m_j≤C≤2m_j, U_j=U(a_j), E_j=∫_I Z=(U_j−U(b_j))/(2ν)>0, uzmi
    R_j=[m_j/(4L√U_j E_j)]^(2/3).
Niski član integriran je ≤m_j/2. Slijedi **nužna potpisana cijena**
    ∫_{I_j} P_{1,H_{R_j}} dt ≥ m_j/4+(ν/2)∫_{I_j} M₃ dt.
Dakle bez stvarnog neto pozitivnog rada VISOKIH miješanih razmaknutih trijada nema rekordnog C udvostručenja na toj putanji. Sve tri frekvencije >R_j, isti znak radijusi razmaknuti θ>ε_j, i neto potpis zadržava sve padove. Za neograničen niz disjunktnih C rekorda E_j→0, R_j/m_j^(2/3)→∞; na tim trijadama
    r_b−r_a>ε_j(r_a+r_b)>2 ε_j R_j,
što raste bez ograde (po velikom m_j barem reda m_j^(1/6) E_j^(-2/3) uz fiksni ν,U₀). Ne tvrdi se da relativna razlika θ ima fiksnu pozitivnu donju ogradu: ε_j→0. Puna pozitivna trijada ima iz §2 oba visoka C primatelja; negativne H trijade ne odstranjujemo.

Ako se na cijeloj pre-basin podklasi dokaže da na svim dovoljno velikim rekordima taj preostali potpis ne doseže navedenu cijenu, ili je njegova kumulativna pozitivna akcija na disjunktno odabranim rekordima konačna, C mora biti omeđen i klasa SAFE (ESS, zatim konačni energetski horizont). Terminalni rep UNSAT, nasljeđivanje svim potomcima. Ovo nije tvrđenje da su svi preostali formalni kodovi zatvoreni.

## 6. Sljedeća prepreka

Na istom H sektoru računati S_W=Γ S_C, ali pridružiti i čiste W trijade te jednu preostalu potpisanu W-disipaciju iz vlastite B bilance (ne zbrajati alternativne ograde iste cijene). Dokaz universalan za sve konfiguracije treba gornju ogradu kumulativne H akcije ili dokaz da W/C i κ regeneracija s tim cikličkim potpisom ne mogu opstati. Ovo je sužen, fizikalno točno imenovan sektor, s punim Ξ i svježim vremenskim potpisom; ne dokaz da je on prazan. Nema novog 3DNS runa ni vanjskog neovisnog audita. ¾D₃ netaknuto.
