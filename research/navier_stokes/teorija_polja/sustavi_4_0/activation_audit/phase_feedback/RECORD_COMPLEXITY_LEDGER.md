# DRNAS • složenost rasta po broju dovršenih rekorda

Ovdje je n broj potpunih rekordnih udvostručenja na JEDNOJ putanji, Z_j=2^jZ₀; nije broj točaka mreže niti vrijeme izvršavanja algoritma. Izvodi su nužne i dovoljne UVJETNE nejednakosti; ne nova univerzalna gornja ograda. 3/4 D3 netaknuto.

## 1. Koja složenost se mora uspoređivati

Za e_j=A_j/(νZ_j)−2>=0 vrijedi točno

    Σ_{j<n} A_j/(νZ_j) = 2n + E(n),    E(n)=Σ_{j<n} e_j.

| Hipotetski rep e_j | Red E(n) | Red ukupne normalizirane akcije |
| --- | --- | --- |
| e_j>=c>0 i e_j<=C | Θ(n) | Θ(n) |
| e_j ≍ j^{-α}, 0<α<1 | Θ(n^{1−α}) | 2n+o(n) |
| e_j ≍ 1/j | Θ(log n) | 2n+Θ(log n) |
| e_j ≍ 1/log j | Θ(n/log n) | 2n+Θ(n/log n) |
| e_j ≍ j^{-α}, α>1 | Θ(1) | 2n+O(1) |

Ako e_j→0, ukupna je akcija 2n+o(n) po Cesàrovoj ocjeni. Sama činjenica da je ukupna akcija O(n), ili Θ(n), ne razlikuje ove scenarije. Gornja ograda ukupne akcije (2−ε)n+O(1) bila bi nespojiva sa svim neograničenim nizovima (ako je izvedena neovisno o budućim rekordima). Gornja ograda viška o(log n), uz kumulativno plaćeni niski sektor O(1), isključila bi dva repa 1/j i 1/log j, ali ne proizvoljan e_j→0.

## 2. Normalizirano trajanje i skalirana složenost

h_j=Z_j² Δ_j/ν³, B_j=∫_R z²dσ. Za e_j→0 vrijedi Σ 2^{-j}h_j<∞ iz kinetičke jednakosti i z>=1−e_j/2. Zato se ne smije iz O(1) običnog energetskog budžeta izvesti O(1) za h_j ili bilo koji njegov neponderirani parcijalni zbroj. Polinomni h_j su kompatibilni s tom potrebnom sumom, čak i h_j reda 2^{s j} sa s<1. To nisu stvarni NS primjeri.

Ako vrijedi zasebno izvedeni polinomni test e_j>=c B_j^{-1/3}, onda rep e_j≍j^{-α} zahtijeva B_j≥c' j^{3α}. Na kasnim rekordima trajanja s jačim dvorekordnim testom δ_j=e_j+e_{j-1}/2>=c h_j^{-1/8}, isti rep zahtijeva h_j≥c''j^{8α}; rep 1/log j zahtijeva h_j≥c''(log j)^8. Stoga bi neovisna gornja ocjena h_j=O(j^p), p<8α, isključila prvi rep; h_j=O((log j)^p), p<8, drugi. To su mete za punu dinamiku, ne dobivene gornje ograde.

## 3. Složenost potpisanog srednjeg pojasa

U [MIDDLE_BAND_KINETIC_MEMORY](MIDDLE_BAND_KINETIC_MEMORY.md) izdvojeni rad W_M na disjunktnim parovima trajanja ima donju granicu c_*=1/2−2/(sqrt(10)π)>0 pri razmatranim repovima. Ako je m(n) broj IZABRANIH parova do reza t_n, nužno je Σ_{i<=m(n)} W_{M,i} >= (c_*−o(1))m(n). Biranje parnosti osigurava disjunktna vremena, ne gustoću m(n) u n. Dovoljno je neovisno dokazati gornju ocjenu o(m(n)), ili limsup prosjeka <c_*. Sama ocjena O(n), čak O(log n), nije dovoljna ako ne znamo odnos m(n) i n.

Egzaktno W_M je razlika prosječnih potpisanih kinetičkih nagiba ISTOG pojasa do korekcije od enstrofije tog pojasa i reziduala. Zbog toga je odgovarajući cilj neovisna gornja ocjena te razlike uz puni N, tlak, deformaciju i memoriju, ne zbrajanje novih pozitivnih cijena.

## 4. Numerička disciplina

Stroj može izračunati E(n), B_j, h_j, E_low, E_high i W_M na razlučenim potpunim rekordima te prikazati nagibe rasta. Prvi rekord ili konačni katalog ne određuje asimptotski red. Potrebna je ista putanja, isti prag, provjerene prostorne i vremenske ograde. Periodički/Galerkinov red ne prenosi se automatski na R³. Ne proglašavati eksponent ili univerzalnu regularnost iz fit-a.

Globalna regularnost OTVORENA.
