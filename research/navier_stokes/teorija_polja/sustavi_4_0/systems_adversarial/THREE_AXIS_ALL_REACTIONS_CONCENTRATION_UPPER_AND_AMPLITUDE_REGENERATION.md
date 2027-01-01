# Prirodni troosni rekordi: gornja ograda svih reakcija i jača nužna regeneracija amplitude

2027-01-01. Nastavak bace69129b01efc7b4fb1d6c78884a9e0e2e1812, 8a67052ffb4e5f448b00faaca25dc3c1249462af i 5f9853653da811f7cbc6900634950562a7d46046. **GLOBAL REGULARITY OPEN; ¾D₃ netaknuto.** DOKAZANO: (i) zajednička gornja POINTWISE ograda SVIH reak­cija istog tenzora iz prirodne lokalne koncentracije, uključujući puni Hessian, tri viskozne osi i puni materijalni odgovor; (ii) miješani tlačni ULAZ i miješana viskozna chain-rule reakcija sada kumulativno plaćeni čak u L∞; (iii) poboljšanje nužne serije regeneracije iz Σ X_j^-6 na Σ X_j^-3 za amplitudu istoga traga (ne nova energija); (iv) više stvarnih klasa B postaje cilj. Nije dobivena bezuvjetna neponderirana globalna gornja ograda.

## 1. Isti NS, sve dosadašnje definicije i povrati

A=∇u, S=sym A, ω=curl u, m=|ω|², P=ω·Sω, q=tr(A²), H=∇²p, −Δp=q, D_tA=−A²−H+νΔA. Z=||A||₂²/2, E=||u||₂²/2, E'=−2νZ. R_j=2^jZ0, I_j=[t_j,t_{j+1}] prvi dosezi R_j i 2R_j; Z≤2R_j na cijelom prefiksu do t_{j+1}. X_j=(R_j/ν³)∫_{I_j}Z. ΣX_j/R_j≤E0/(2ν⁴). ℓ_j=ν²/(2R_j), λ_j=ν/ℓ_j²=(2R_j)²/ν³. λ'_j=Kλ_j, K≥1 iz prethodnoga elementarnog mild dokaza ||A||∞≤Kλ_j za sve dovoljno kasne j. Sve tri osi, isti ν, bez promjene polja na rekordima.
𝓕=P sym(ω⊗Sω)+(2/9)q²ω⊗ω, Φ_j=𝓕/(r²+λ'_j²)^3, r=|A|_F; f_j=trΦ_j≥0. 
Neka je lokalni koncentracijski udio
γ_j(t)=R_j^-1 sup_x∫_{B_{ℓ_j}(x)}|A(t,y)|²dy, Γ_j=sup_{I_j}γ_j.
0≤γ≤2Z/R_j≤4. Važno: ovo je stvarna koncentracija na prirodnoj kugli, NE ukupna kinetička energija niti odabrana koordinatna os.

## 2. Svi konačni prostorni izvodi: uniformno zaglađivanje iz prošlog prefiksa

Za svaki fiksni red M (ne supremum po M) postoje univerzalne konstante C_M i dovoljno kasni indeksi j s
||D^k A(t)||∞≤C_M λ_j ℓ_j^-k, 0≤k≤M, t∈I_j.                         (1)
Dokaz: skaliranje ν=1, ℓ=1 iz bace691 daje ||∇v||₂≤√2 na cijelom ranijem prefiksu. Prethodna L⁶ mild simulacija s Oseenovim gradijent-kernelom daje ||v||∞+||∇v||∞≤C nakon fiksnog pozitivnog vremena. Indukcija: ako su svi D^k v do k=m bounded na potrebnom prethodnom intervalu, diferenciramo nedivergentnu mild jednadžbu m puta i još jednom toplinski kernel. D^m(v·∇v) ima v·∇D^m v plus konačan zbroj produkata s derivacijama ≤m. Za vrijeme τ nakon početnog s:
||D^{m+1}v(s+τ)||∞ ≤ C τ^-1/2 ||D^m v(s)||∞ + C∫_0^τ(τ-r)^-1/2[||v||∞ ||D^{m+1}v(s+r)||∞+C_m]dr.
Množenje √τ, integral od r^-1/2 daje konst. U fiksnom dovoljno kratkom δ, član s Y=sup √τ||D^{m+1}v||∞ ima koeficijent ≤1/2, linearno stanje i ostalo bounded. Za konačan M uzimamo konačno mnogo takvih prethodnih prozora (ili potrebni dulji fiksni skalirani prethodni interval). Dostupan je na svim dovoljno kasnim rekordima jer ℓ_j²/ν→0 i t_j→T*>0. Uvijek isti Leray i isti u; kernel D^k e^{tΔ}Π ima L¹ ogradu za k≥1 kao u prethodnom radu. Ne koristi dodatnu visokorednu disipacijsku rezervu niti globalnu H^M energiju. (1) je relativna ograda, ne sprečava rast λ_j.

## 3. Zajednička koncentracijska gornja ograda SVIH prostornih ulaza

Za cijeli A i 0≤k≤2, M≥3:
||D^k A||∞≤ C_M λ_j ℓ_j^-k γ_j^((M−k)/(2M+3)).                  (2)
Dokaz jednostavnom lokalnom interpolacijom: uzmemo glatku kompaktnu mollifier funkciju η s integralom 1 i nultim momentima do reda M−1 (potpisana linearna kombinacija skaliranih bump funkcija daje takvu funkciju; unija nosača u B1). Za δ≤ℓ:
||D^k(A*η_δ)||∞≤C δ^(-3/2−k)√(R_jγ_j),
||D^k A−D^k(A*η_δ)||∞≤C δ^(M−k)||D^M A||∞.
Drugo je Taylorov ostatak D^k A; koristimo cijeli tenzor. Za γ≤1 biramo δ=ℓ_j γ^(1/(2M+3)), jer λ_j²ℓ_j³=2R_j; γ=0 daje A=0. Za γ≥1 vrijedi (1), pa ista (2). Svi članovi su uniformno nad x, ne uvjetujemo glatku geometriju vrtložnosti.

Puni tlak: H=∇²(-Δ)^-1 q = p.v. K*q s |K(z)|≤C |z|^-3, nulta sferna sredina, uz lokalni −(q/3)I. Bliski dio |z|≤ℓ: oduzmi q(x) u principal value delu, norma ≤C ℓ||∇q||∞. Iz q=tr A² i (2), a=M/(2M+3), b=(M−1)/(2M+3),
||q||∞≤C λ² γ^(2a), ℓ||∇q||∞≤C λ² γ^(a+b).
Udaljeni dio izvan ℓ: prsten [2^kℓ,2^(k+1)ℓ] može se pokriti s C 2^(3k) kugli polumjera ℓ. ∫_{svakoj kugli}|q|≤R γ, pa svaki prsten daje ≤C Rγ/ℓ³=C λ²γ. Za γ∈(0,1] uzmi vanjski polumjer ℓ γ^-1/3; do njega ≤C λ²γ(1+|logγ|). Iza njega globalni ||q||₁≤2Z≤4R i kernel bound daju ≤C λ² γ. Za γ≥1 koristi ℓ kao vanjski polumjer. Budući da γ(1+|logγ|)≤C_M γ^(a+b) (a+b<1), slijedi egzaktno
**||H||∞≤C_M λ_j² γ_j^((2M−1)/(2M+3)).**                         (3)
Čitav Poisson, svi devet Hessian elemenata, i lokalni i daleki izvori; ne namećemo L∞ omeđenost samog Riesz operatora. Isto vrijedi na glatkom prefiksu svih grana; ne izbacujemo nijedan povrat. Ovo je gornja ograda punog tlaka iz stvarne koncentracije.

## 4. Gornja ograda svih reakcija (ne samo geo/pressure)

Dva opažanja istoga F: stupanj d=6 daje Φ_j (puni tenzor); stupanj d=3 daje četverovektor G_j=(P,√(2/9) q ω)/(r²+λ'_j²)^(3/2), čija norma kvadrat je točno trΦ_j. P skalar, qω vektor sa sve tri osi; nije nova fizikalna energija. Definiramo F_d=Φ_j ili G_j. Za r≤λ'_j homogeni polinom i derivacija nazivnika daju
||F_d||≤C(r/λ')^d,
||DF_d||≤C/λ' (r/λ')^(d−1), ||D²F_d||≤C/(λ')² (r/λ')^(d−2).
Nema dijeljenja vrtložnošću, i nula je glatka.
Egzaktne jednadžbe (λ' fiksan unutar I_j):
D_t F_d=DF_d[−A²−H+νΔA],
ℛ_d=(D_t−νΔ)F_d=DF_d[−A²−H]−νΣ_{i=1}^3D²F_d[∂_iA,∂_iA].
Iz (2),(3) i ν/ℓ²=λ, zasebne Frobenius/vektorske norme svih članova:
geo ≤C_M λ γ^(((d+1)M)/(2M+3));
pressure ≤C_M λ γ^(((d+1)M−1)/(2M+3));
izravna materijalna viskoznost i zbroj triju chain-rule viskoznih osi ≤C_M λ γ^((dM−2)/(2M+3)).
Sve tri ograde iz iste lokalne koncentracije i istoga glatkog prefiksa; ne trošimo ¾D₃, ni jednu disipaciju ne brojimo dvaput (materijalna i chain-rule podjela su alternativne egzaktne reprezentacije). Za p_{d,M}=(dM−2)/(2M+3), 0≤γ≤4, slijedi
**||ℛ_d||∞+||D_tF_d||∞≤C_{d,M} λ_j γ_j^{p_{d,M}}.**                 (4)
Pritom su i zbrojevi apsolutnih normi unutar svake reprezentacije zasebno omeđeni istim tipom ograde. Za d=6, p_{6,M}→3 odozdo (M≥3); za d=3, p_{3,M}→3/2 odozdo (M≥6 osigurava p>1). Svaki fiksni p<3 odnosno p<3/2, p>1, možemo ostvariti dovoljno velikim konačnim M. Ne puštamo M u beskonačnost uz istu konstantu.

Pokretna prirodna jezgra: M_d=ℓ^-3∫χ((y−x(t))/ℓ) F_d, χ kao u bace691, x'=mean_{B2ℓ(x)}u. Egzaktno
M_d'=ℓ^-3[∫χ D_tF_d+∫F_d (u−x')·∇χ].
Ovo je puna materijalna reprezentacija, s stvarnim protokom kroz rub. ||u−x'||_{B2ℓ,∞}≤Cℓ||A||∞; ||∇χ||∞≤C/ℓ, pa rubni član ≤C λ γ^(((d+1)M)/(2M+3)). Koristeći (4) dobivamo ||M_d'||≤C λ γ^p. Za lokalnu scalar amplitudu |G_j|, neposredno ||D_t |G_j|||≤||D_t G_j|| a.e. (ili gladak √(|G|²+δ²)−δ), ista rubna ograda i ista gornja ograda vrijede. Za f_j=trΦ, faktor √3. Dakle svaki centar, svaki povrat, isti račun vrijedi i za integral uz stvarni drift, bez skrivenoga transportnog troška.

Uspjela je POINTWISE gornja ograda svih reakcija i lokalnoga odziva:
V_j^{(d)}+W_j^{(d)}≤C∫_{I_j} λ_j γ_j(t)^p dt≤ C X_j Γ_j^(p−1), 1<p<d/2.          (5)
V^d je sup po drift-centrima pozitivne promjene lokalnog skalara (f za d6 ili |G| za d3); W^d integral pozitivne stvarne maksimalne scalar reakcije (za d3 max-aligned iz §6; slabije i integral norme). Drugi korak γ≤2Z/R_j, λ=4R_j²/ν³. (5) pokriva i apsolutne varijacije cijeloga tenzora/vektora, odnosno pde reakciju prije poništenja.
Kao posljedica **Σ(V_j^{(d)}+W_j^{(d)})/R_j<∞**, čak za točkasti vrh; prethodna ponderirana prostorna ograda nije sama davala ovaj L∞ rezultat. Na skokovima je ΔF_j samo promjena opservable; norme ≤Cγ^{dM/(2M+3)} na staroj skali, pa ponderirani zbroj skokova također konačan zbog Σ1/R_j.
NE tvrdi se Σ V_j ili Σ W_j<∞ bez koncentracijske kontrole. Čak Γ_j konstantno pozitivna i X_j konstantno pozitivna zadovoljavaju običnu energet­sku seriju.

## 5. Egzaktno zatvaranje miješanih tlačnih i viskoznih ulaza čak na globalnom vrhu

Trenutačni (ne deriviramo cutoff) glatki radijalni Fourier P_≤κ, 0≤m≤1, supp unutar κ, jednak 1 u unutrašnjoj kugli. A_l=∇P_≤κ u, A_h=A−A_l, q_mix=tr(2A_l A−A_l²), q_hh=tr A_h², H_mix i H_hh iz istoga punog Poissona.
Neka κ=κ0 (Z/Z0)^(2/5)/(1+j)^(2/5), glatki trenutni rez. Fourier Cauchy–Schwarz iz energije daje ||A_l||∞≤a_l=C Z/(1+j), ||∇A_l||∞≤C κ a_l; κ ℓ_j bounded na I_j (Z≤2R_j). Iz (1), ||A||∞≤Cλ, ||∇A||∞≤Cλ/ℓ, a_l≤Cλ. Stoga ||q_mix||∞+ℓ||∇q_mix||∞≤C λ a_l, ||q_mix||₁≤C Z (L² kontrakcija). Hessian podijeli na bliski |z|<ℓ_j s oduzimanjem q_mix(x), srednji ℓ_j→ℓ_0, daleki |z|≥ℓ0 i delta-lokalni dio. Kernel:
||H_mix||∞≤C [λ a_l(1+log(ℓ0/ℓ_j))+ℓ0^-3 Z].
Kako log(ℓ0/ℓ_j)=j log2, **||DF_d[−H_mix]||∞≤ C Z**. Dakle cijeli miješani tlačni ULAZ kumulativno je plaćen i na globalnom vrhu (prije je dokazano samo na prirodnom tijelu u L¹ sredini). Ovo uključuje sve izlazne frekvencije, tlak nije modeliran iz izdvojenog u_l.
Niska geometrija A_l A + A_h A_l: DF_d norma ≤C a_l. U chain-rule viskoznosti piši ∂_i A=∂_i A_l+∂_i A_h, puni miješani dijelovi 2D²F_d[∂A_l,∂A_h]+D²F_d[∂A_l,∂A_l]. Zbog ||D²F_d||≤C/λ², ||∂A_h||∞≤Cλ/ℓ, najviše Cνκ a_l/(λℓ)=Cℓκ a_l≤C a_l, uključujući nisko-niski kvadrat. Direktni niski ΔA_l u alternativnom materijalnom računu plaćen ranijim (8). SVE ove niske geometrijske, tlačne i viskozne chain-rule ulaze možemo jednom oduzeti iz ℛ_d; apsolutni L∞ vremenski zbroj je konačan jer ∫Z≤E0/(2ν). Isto za far H_hh iz 5f98536 na polumjeru ρ_j=ℓ_j(R_j/R0)^(1/3).
Točno ostaje:
ℛ_d^rem=DF_d[−A_h²−H_hh^near]−νΣ_i D²F_d[∂_iA_h,∂_iA_h].
Puni chain-rule, ne materijalna jednadžba u_h. Sljedeća sekcija uklanja i nepotrebno ekstremne ulaze.

## 6. Amplituda istoga traga: nužna serija pooštrena na X_j^-3

h_j=|G_j|=√(trΦ_j), nova opservabla NIJE nova energija. U izmijenjenom normiranju λ'≥r, identitet h≥θ (r/λ')³/√8 za θ=P_+/r³. Prethodni (A),(B) za aktivnu koncentraciju ostaju.
Definiraj μ^h_j(t)=sup_x ℓ^-3∫χ h_j, S^h_j=sup_{I_j} μ^h. Tada θ² (r/λ')²≤C h^(2/3) (θ≤2); Hölder u prirodnoj kugli daje η^+_j=a_positive/R≤C (μ^h)^(2/3). Iz (B), sup μ^h bounded, slijedi
log2≤C(R²/ν³)∫_{J_j}(μ^h_j)^(1/3)≤C X_j (S^h_j)^(1/3), tj. S^h_j≥c X_j^-3.           (6)
Za globalni peak H^h_j(t)=sup_x h_j isto iz pointwise P_+/r²≤Cλ' h^(1/3), enstrofijske jednadžbe sa cijelom disipacijom. Na stvarnom skoku λ'→4λ', ℓ→ℓ/2:
H^h_{j+1}≤Q0 H^h_j, μ^h_{j+1}≤Q_h μ^h_j, Q0=(2/17)^(3/2), Q_h=8Q0<1.
Na nuli koristi glatku regularizaciju sqrt(|G|²+δ²)−δ i δ→0. Kato:
(D_t−νΔ)h_j = (G_j/h_j)·ℛ_3−ν h_jΣ_i|∂_i(G_j/h_j)|² na h>0, u globalnom smislu ≤(G/h)·ℛ_3 (regularizacija). Potonji drugi dio nije dodatna proizvodnja; stvarna pozitivna reakcija W^3=∫sup_{h>0} ((G/h)·ℛ_3)_+dt, na nulama RHS definiran 0 kroz regularizaciju. Omeđena max-principom, transport/difuzija opservable ne mogu sami podići cijeli globalni peak.
Ista geometrijska rekurzija kao bace691, za lokalni V^3 (pozitivna promjena h u mean-drift jezgrama) i peak W^3 (pozitivna poravnata reakcija), daje
**Σ_{j=k}^N V_j^(3)≥c(1−Q_h)Σ X_j^-3−μ^h_k(t_k)**,
**Σ W_j^(3)≥c(1−Q0)Σ X_j^-3−H^h_k(t_k)**.                       (7)
Ovo je jača nužnost za amplitudu istog F, NE tvrdnja da su stari f-squared odzivi morali zadovoljiti jaču seriju. Uključuje A i B s npr. X_j=O((1+j)^p), p≤1/3; prije je p≤1/6 bio dovoljan za squared odziv. Za peak Q0<2^-3, tako kandidat s W_j^(3)=O(R_j^-3) već krši energetsku seriju konvolucijom (isti dokaz kao bace691 (F), sada eksponent3). To još nije dokazana gornja ograda. Lokalni Q_h je >2^-3, pa se takav geometrijski zaključak ne prenosi automatski na lokalnu amplitudu.

Kombiniraj (5) i (7): za svaki fiksni 1<p<3/2,
Σ X_j Γ_j^(p−1) ≥ c_p Σ X_j^-3 − C_p.                            (8)
U A, pozitivni koncentracijski udjeli moraju iznova javljati stvarni odziv s nenultim blokovskim prosjekom; u svim granama imamo točnu donju potrebnu seriju i gornju procjenu svih članova iz iste dinamike. Ako se dokaže ΣX_j Γ_j^(p−1)<∞, onda se isključuju sve grane iz (7) s divergentnom serijom. Ne možemo pretpostaviti tu koncentracijsku sumabilnost.

## 7. Dodatna oštra lokalizacija dopuštenih ulaza (sve grane i specijalno A)

Po želji uklanjamo ulazne ultra-visoke frekvencije N_j/ℓ_j s N_j=(R_j/R0)^ε, bilo koje fiksno ε>0. Glatki Fourier low-pass na N_j/ℓ_j (jednak1 ispod pola cutoffa), A_h=A_mid+A_U. Za svaki fiksni red n,k, (1) i glatka dyadic high-pass dekompozicija (L¹ normirane annularne multiplikatore s dovoljno derivacija) daju ||D^k A_U||∞≤C_{n,k} λ ℓ^-k N_j^-n; L² norma svakog pojasa ≤C√Z. Low κ iz §5 je ispod N_j/(2ℓ) za kasne j. 
q_U=tr(A_h²−A_mid²) ima ||q_U||∞+ℓ||∇q_U||∞≤C λ² N^-n, ||q_U||₁≤CZ. Isti kernel iz §5 daje nakon DF_d normiranja ≤C λ(1+j)N_j^-n +CZ. Geometrijski i viskozni miješani U ulazi ≤C λ N^-n. 
Za kontrolu ČITAVOG I_j (ne samo posljednjeg prolaza) standardna enstrofijska ograda Z'≤Cν^-3Z³ slijedi iz GN (ili (A) s a_j≤4Z). Integriranje (1/Z)'≥−Cν^-3 Z od t do t_{j+1} daje 1/Z(t)≤(1/2+C X_j)/R_j. Stoga λ_j|I_j|≤ C X_j(1+X_j). Kako X_j≤C R_j iz obične energije, izbor nε>2 daje Σ (1+j) N^-n X_j(1+X_j)<∞. Dakle i svi U inputi plaćeni u L∞ bez rezerve; daleki tlak preostalog mid izvora kao §5. Ostaje stvarni mid-mid input unutar trenutnoga frekvencijskog prstena i njegov bliski puni Poisson, plus cijeli preostali viskozni chain. Ovo je exact RHS split, ne evoluiramo odrezano polje.
U grani A (sup X<∞), prethodni dokaz daje Z(t)≥c_A R_j na svim povratima. Biramo oštriji prirodni niski rez κ=ε_j Z/ν², high N_j/ℓ_j i far polumjer L_jℓ_j. Sada a_l≤C ε_j^(3/2) Z²/ν³ iz L² gradijenta; ℓ κ≤Cε_j. U kernelu log razmaka ≤log L_j, daleki q source doprinos po rekordu ≤C L_j^-3 X_j; ultra ulazi ≤C N_j^-n(1+log L_j) X_j(1+X_j). Prema tome svi izbačeni ulazi ukupno po rekordu ≤C_A[ε_j^(3/2)(1+log L_j)+L_j^-3+N_j^-n(1+log L_j)]. Primjer: ε_j=(1+j)^-β, β>2/3, L_j=(1+j)^α, α>1/3, N_j=(1+j)^δ, nδ>1. Serija svih plaćenih pointwise normi konačna. Dakle nužna divergencija iz (7) mora dolaziti od tzv. relativno prirodne frekvencijske zone [c_A ε_j R_j/ν²,N_j/ℓ_j], bliskog mid-mid tlaka unutar L_jℓ_j, i stvarnog viskoznog zajedničkog odziva. Fiksni vrlo mali ε i veliki L,N daju proizvoljno mali proračun izbačenih dijelova po rekordu u A, pa u blokovima pozitivan srednji reakcijski udio ostaje u preostalom sektoru. 
**PREOSTALO:** nema dokaza da zajednički preostali prirodni mid-mid + bliski tlak + viskozni odziv imaju konačnu NEPONDERIRANU pozitivnu kumulativnu akciju. U svih grana imamo (4)–(5); potrebna je dodatna vremenska fizička kontrola same koncentracije i ponovne regeneracije. Nije dopušteno zamijeniti λ_j težinu prostorne energije prirodnim volumenom ili proglasiti (8) kontradikcijom za sve u. GLOBAL OPEN.

## 8. Jači POTPISANI cilj: isti primatelj, isti transport, stvarna starost izvora

Neka U(t,s) bude stvarni scalar propagator D_t−νΔ duž istoga u, ne filtrirana putanja. Divergence-free drift, pa L∞ i L¹ kontrakcija vrijede; Nashova nejednakost i egzaktni L² toplinski saldo daju ||U(t,s)||_{1→2}≤C(ν(t−s))^-3/4. Adjoint s vremenski obrnutim divergence-free driftom daje 2→∞, kompozicija u sredini daje ||U(t,s)||_{1→∞}≤C[ν(t−s)]^-3/2, neovisno o brzini drifta. 
Za f=trΦ imamo stvarni Duhamel; za h=|G| Kato raspis daje h(t)≤U(t,t_j)h(t_j)+∫_{t_j}^t U(t,s)a(s)ds, a=(G/h)·ℛ_3 za h>0, 0 pri h=0. Ovo slijedi i regularizacijom (na konačnom glatkom prefiksu dominated convergence), jer negativni viskozni gubitak smjera ne povećava h. Opcionalno se može koristiti egzaktni vector Duhamel G(t)=U G(t_j)+∫ U ℛ_3 (norma signed vektorskog zbroja nakon propagacije).
Definiraj za d=3
A^{sig}_j=sup_{t∈I_j,x}[∫_{t_j}^t (U(t,s)a(s))(x) ds]_+,
a za d=6 analog sa a=trℛ_6. Ovo je manji gornji cilj od W_j: a(s) može biti negativan, geometrija, puni tlak i sva viskoznost kontrahiraju isti G i zbrajaju se prije propagacije i supremuma u ISTOG receivera. U∞ kontrakcija daje A^{sig}_j≤W_j i peak(t)≤peak(t_j)+A^{sig}_j. Stoga (7) (za peak) vrijedi s A^{sig}_j umjesto W_j; stari squared analog također. Ne tražimo više apsolutnu varijaciju svih izvora ako možemo zatvoriti stvarni potpisani povrat.

Zadržimo iz e24306c isti konveksni ψ. I za d=3 vrijede globalne coarse derivacijske ograde ||DF_d||≤C/s, ||D²F_d||≤C/s², s²=r²+(λ'_j)². Iz full pressure CLMS i jedne lokalno-vremenske entropijske bilance, bez trošenja rezervne disipacije, na jednom punom I_j slijedi
∫_{I_j}||ℛ_d||₁dt ≤ C[R_j/(λ'_j)²+(λ'_j)^-1∫_{I_j} Z] ≤ C ℓ_j³(1+X_j).
Jer λ'^2ℓ³=2K²R i 1/(λ'ℓ³)=(2R)/(Kν³). To je ISTI raniji entropijski račun primijenjen na stupanj 3 ili 6, ne novi zasebni budžet. 
Za age-bound T_L=Lℓ_j²/ν, svaki stari izvor s≤t−T_L nakon U doprinosi normom najviše C L^-3/2 ℓ^-3∫||ℛ_d||₁≤C L^-3/2(1+X_j). Ako t−t_j<T_L, stari dio je prazan. Ovo je stvarno starosno ograničenje uz puni drift, BEZ pretpostavke decorrelation ili izoliranih materijalnih jezgri. Isti bound za a jer |a|≤||ℛ_d||.
U A, X bounded, odaberemo L dovoljno velik da stari izvori po cijelom rekordu budu proizvoljno mali. U kombinaciji sa §5,7 uklanjamo kumulativno plaćene ulaze i male stare repove; (7) preko A^{sig}_j prisiljava **linearni blokovski rast nedavnog potpisanog preostalog visokog odziva pristiglog ISTOM receiveru** (uz odbitak plaćenog i malog starog dijela). U∞ kontrakcija plaća već omeđene ulaze i njihove propagirane reakcije. Time je globalni zadatak sveden na zajedničku stvarnu recent-age dinamiku, ne na maksimume zasebnih izvora. Dokaz ne daje potrebnu gornju signed ogradu za preostali dio; nema globalne regularity tvrdnje.
