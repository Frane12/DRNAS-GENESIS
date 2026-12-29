# CORE — Vektorska kontrola stvarnog geometrijskog komutatora (harmonijska klasa)

29.12.2026. **DOKAZANO UVJETNO**. Neovisni CORE audit proširenja [e9a18993](GEOMETRIC_GRAM_SIGNED_UPPER_CORE_20261229.md), §§3–5. Bez nove pohrane, bez ponovne naplate N, bez trošenja 3/4 D3. Globalna regularnost OTVORENA.

## 1. Hipoteze i točan vektorski izraz

I_j je potpuni rekord M_j→2M_j, M_j=2^j Z₀, iz iste neforsirane R³ NS evolucije. Pretpostavimo harmonijsku klasu limsup j e_j≤1 iz §3 referentnog audita, pa U_*>0, s uniformnim terminalnim tragom. N je stvarna Lerayeva sila. U=||u||²; e=u/√U; v=P_Lu; l=v/||v|| gdje v≠0; Q*=O_e O_l (točan redoslijed). P_L je fiksan unutar I_j i disjunktan od stvarnog primatelja P_B, sa squared-frequency cutoff Λ_L≤C(M_j/U_j)^{3/5}. P_B ima fiksni rez unutar I_j, donja fizička frekvencija ≥c 2^{j/2}. Na v=0 koristimo kontinuirano proširenje visokog izlaza, ne derivaciju punog operatora kroz singularnu normiranu orijentaciju.

Iz §4 vrijedi egzaktno

    V_j=P_B(Q*)'N=h_L' u_B+h_L P_Bu_t+C_t P_Be,
    h_L=<N,v>/U, C_t=(<N_t,u>−<N_t,v>)/√U.

Ovo je derivirani orbitni popravak baš na aktualnom N. Pri zbroju s P_B Q*N_t C_t se egzaktno poništava. Njegovu kontrolu ne knjižimo kao dodatnu disipaciju.

## 2. Cijeli vektor, ne samo kontrakcija s u_B

Kako U(t)≥U_*>0 na ovoj grani, Λ_L^{5/4}≤C M_j^{3/4}. Puna Fourierova Reynoldsova konvolucija i derivacija h_L daju

    |h_L|≤C Λ_L^{5/4}√U,
    |h_L'|≤C Λ_L^{5/4}||u_t||+2νZ |h_L|/U.

Iz ∫||u_t||≤√((1+e_j)w_j), ν∫Z≤2w_j i ||u_B||≤√U₀ slijedi

    M_j⁻¹∫||h_L' u_B+h_L P_Bu_t|| ≤ C M_j^(-1/4)(√w_j+w_j).

Konstante su uniformne po etapama iste putanje, uz dokazani U_*>0 (ne tvrdimo univerzalan U_* donji prag iz same energije). Prva dva puna vektorska člana su apsolutno zbrojiva čak bez visokog terminalnog repa.

Za zadnji član imamo egzaktno

    ||C_t P_Be|| = √U_B/U · |<N_t,u>−<N_t,v>|.

Puna NS bilanca daje −<N_t,u>=||u_t||²+νZ'/2. Na ovim etapama ∫|<N_t,u>|≤CνM_j. Novi prethodno auditirani niski derivacijski račun daje M_j⁻¹∫|<N_t,v>|≤C M_j^(-1/4) U_j^(1/4)√w_j. Stoga je ukupni normalizirani integral zadnjeg člana ≤C sup_{I_j}√U_B. S terminalnim tragom iz §3:

    sup ||u(t)−u_*||²=o(j^(-45/4)), E_*(c2^{j/2})=o(j^(-49/4)),
    sup U_B≤2 sup||u−u_*||²+2 E_*(c2^{j/2})=o(j^(-45/4)).

Dakle, za c_j=M_j⁻¹∫_{I_j}||V_j||₂ dt:

    c_j≤C M_j^(-1/4)(√w_j+w_j)+o(j^(-45/8)),
    c_j=o(j^(-45/8)),   Σ c_j<∞.

Nulti v je uključen, jer se P_B Q* kontinuirano proširuje formulom P_B−P_Be⊗e+P_Be⊗v/√U, s glatkim fiksnim P_L i U>0. Na promjeni etapnog reza ne povezujemo derivacije bez rubova. Ovo daje proširenje prethodne skalarne ograde na L¹ vremena u L² prostora. Nije operatorska norma (Q*)'. U vrijednosti V_j uzeta je puna sila s tlakom preko Leraya, bez ponovne naplate N ili zasebnog energijskog računa.

## 3. Što ova karika zaista pokriva

Za bilo koji kontraktivni Fourierov toplinski ili fresh množitelj A_{s,t,v} na tom visokom izlazu, i bilo koji podinterval [s,t]⊂I_j,

    M_j⁻¹ ||∫_s^t A_{s,t,v} V_j(v) dv||₂≤c_j.

Slijedi zbrojivost kontrakcija s uniformno ograničenim L² adjungiranim vektorima na ISTOJ normalizaciji, pa i za polinomno rastuću normu O(j^r) kada r<37/8. Za čisti kvadrat tako normalizirane integrirane korekcije s nenegativnom lag-mjerom ukupne mase O(j^r), doprinos je ≤C j^r c_j², zbrojiv za r<41/4. Rubne eksponente ne tvrdimo: samo malo-o ne jamči harmonijsku sumu. To nisu novi fizički budžeti nego posljedice jedne ograde.

Važan STOP: originalni svježi Gram ima f(s)=∇H_s P_Bχ_f Q*N i normalizaciju ||∫f||²/M. Njegov derivacijski komutator sadrži ∇H_s χ_f V_j. Na stvarnom gornjem rezu |k|≤C M_j može se pojaviti faktor M_j, a realna toplinska starost može ići do nule; gornja kontrola C_t u L² i c_j NE apsorbira taj gradijent i promijenjenu normalizaciju automatski. Prije uporabe ovog rezultata na stvarnom paru treba dokazati odgovarajuću ogradu adjungiranog gradijenta i realne lag-mase/normalizacije, uključujući križne članove. Također nisu plaćeni transport/deformacija N_t, unutaretapni pomični P_L ili P_B, skokovi reza, neograničeni relativni djelitelji pri nulama sile, niti rubovi koji spajaju različite etape. Povratne rotacije ne postaju konačni chord samo iz apsolutne vremenske varijacije.

## 4. Audit

Neovisni CORE ponovno provjerio redoslijed projekcija i tri vektorska člana, puni diferencijal Reynoldsova izvora, normalizaciju, zbrojivost i ograničenu primjenu na maskirane testove. Polinomni rasponi ovise isključivo o gore izvedenom eksponentu. Stvarni gradijentni Gram i opća kubna gornja ograda I₂ OSTAJU OTVORENI. Nijedna prethodna numerička kontrola se ne promovira; nema novih DNS runova. Embargo na nedokazanu globalnu regularnost ostaje.
