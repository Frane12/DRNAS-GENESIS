# DRNAS — memorijska toplinska kompenzacija dvaju bazena
30.12.2026. **Egzaktne nove eliminacije i projicirani kvadrati; univerzalna gornja ograda još OTVORENA.**
Nastavak JOINT_BASIN_GRAM_FEEDBACK.md. R³, ν>0, N=−Π((u·∇)u), Λ=√(−Δ), L=Λ², M_j=⟨Λ^j u,u⟩, P_j=⟨Λ^j u,N⟩. U=M₀,Z=M₂,C=M₁,D=M₃,A=M₄. M=Σ_j(∂_j u·∇)∂_j u, B_j=[u·∇,Λ^j]u−(∇u)^TΛ^j u. Svi identiteti na dovoljno glatkom stvarnom prefiksu; kod manje glatkog početnog H^s u₀ smije se početi na nekom fiksnom pozitivnom rezu regularnog prefiksa uz stvarni rub, ne pretpostaviti buduću regularnost.

## 1. Ukloni najviše spektralne radove P₄ i P₃ zajedno s rubovima
Za fiksan β≥0 imamo W=UZ+βC², S=U P₂+2β C P₁:
W′=2(S−ν[UA+Z²+2β CD]).
Cijeli prethodno izvedeni S′:
S′=4βP₁²+⟨N,U B₂+2β C B₁⟩+2ν⟨U Lu+2β C Λu,M⟩−2ν UP₄−2ν ZP₂−4βν(CP₃+DP₁).
Pritom M_j′=2(P_j−ν M_{j+2}), P₀=0. Zato
(UA)′=2UP₄−2ν U M₆−2ν ZA,
(Z²)′=4ZP₂−4ν ZA,
(CD)′=2(CP₃+DP₁)−2ν(C M₅+D²).

Nije potrebno procijeniti P₄ i P₃ apsolutno. Definiramo pomaknuti potpisani trenutni saldo
**H=S+ν(UA+Z²/2+2β CD).**
Ne tvrdi se da je H nenegativan. Egzaktno
W′=2[H−ν(2UA+3Z²/2+4β CD)].
Stavimo B_eff=2UA+3Z²/2+4β CD≥(7/2)Z², jer UA≥Z².

Iz derivacije H se P₄, P₃, ZP₂ i DP₁ potpuno poništavaju, a ostaju potpisani izvor i negativni toplinski momenti:
H′+2ν² U M₆+4ν² ZA+4βν²(D²+C M₅)
=4βP₁²+⟨N,U B₂+2β C B₁⟩+2ν⟨U Lu+2β C Λu,M⟩.
Ovaj račun koristi upravo prethodno poništenje normnih kvadrata N. Nije dodana druga energija ili rezervni budžet. Ako se β mijenja, postoje dodatni članci β′; ovdje je fiksan.

## 2. Egzaktno dovršenje miješane viskoznosti — puni projicirani kvadrati
M=div T s T=Σ_j∂_j u⊗∂_j u simetričnim tenzorom, gdje div djeluje po drugom indeksu. To vrijedi jer je div ∂_j u=0. Leray u sparivanju s Λ^j u uklanja se egzaktno, ali se ne uklanja iz samog M pri dovršenju kvadrata. Definiraj
m₁=Λ^(-1)Π M, m_{3/2}=Λ^(-3/2)Π M.
Niskofrekvencijski limes je dopušten jer M=div T; na glatkom konačnoenergetskom prefiksu T∈L¹∩L². U ovoj R³ normi izolirana frekvencija nula ne stvara divergenciju integralima.
Sada
2ν U⟨Lu,M⟩−2ν² U M₆
=−2ν² U||Λ³u−m₁/(2ν)||₂²+(U/2)||m₁||₂²,
4βν C⟨Λu,M⟩−4βν² C M₅
=−4βν² C||Λ^(5/2)u−m_{3/2}/(2ν)||₂²+β C||m_{3/2}||₂².

Dakle imamo potpunu diferenciranu bilancu:
**H′+𝒟=𝒦,**
𝒟=4ν² ZA+4βν² D²+2ν² U||Λ³u−m₁/(2ν)||₂²+4βν² C||Λ^(5/2)u−m_{3/2}/(2ν)||₂²≥0,
𝒦=⟨N,U B₂+2β C B₁⟩+4βP₁²+(U/2)||m₁||₂²+β C||m_{3/2}||₂².
Sve su veličine iz iste putanje. Dovršeni kvadrati zamjenjuju prethodne negativne M₆ i M₅ i njihove miješane kontrakcije; ne smiju se ponovno dodati uz njih.

Jedna univerzalna geometrijska redukcija bez trošenja dodatne disipacije: T₀=T−tr(T)I/3. Za svaki nenulti k, u ortonormiranom koordinatnom sustavu k/|k|=e₁, Π_k T̂ e₁ izvlači samo izvandijagonalne T̂₂₁,T̂₃₁. Zbog simetrije T̂ njihov se kvadrat pojavljuje dvaput u Frobeniusovoj normi. Stoga
||m₁||₂²≤(1/2)||T₀||₂², 
||m_{3/2}||₂²≤(1/2)||Λ^(-1/2)T₀||₂².
To je L² Plancherelov račun, ne apsolutno maksimaliziranje svakog gradientnog člana. Za pozitivno semidefinitni T vrijedi ||T₀||_F²≤(2/3)(tr T)². Dual Sobolev daje i ||m_{3/2}||₂²≤(c²/3)||∇u||₃⁴≤(c⁶/3)D². Ove ograde mogu pomoći u sektorima malog C; izvan oba bazena nisu dovoljne za opći deficit.

## 3. Puni završni memorijski identitet, bez gubitka rubova
Za svaki T na stvarnom glatkom prefiksu od fiksnog reza 0 (ili zamijenjenog stvarnog početnog reza) integriramo H i W:
**W(T)+2ν∫₀ᵀ B_eff dt+2∫₀ᵀ(T−t)𝒟(t)dt
=W(0)+2T H(0)+2∫₀ᵀ(T−t)𝒦(t)dt.**
Eksplicitni pozitivni toplinski članovi su ista originalna bilanca. Ovaj identitet vrijedi uključujući promjene predznaka, nesinkroni rast i arbitraran broj povrataka. Nije uvedena nova energija.

Budući da W≥0 i B_eff≥(7/2)Z², **dovoljan je** jedan zajednički potpisani gornji bound, uniforman po T<T_max za eventualni konačni T_max:
∫₀ᵀ(T−t)𝒦 dt ≤ ∫₀ᵀ(T−t)𝒟 dt +ν∫₀ᵀ B_eff dt −δν∫₀ᵀ Z² dt+C_data,Tmax,
za neki fiksni δ>0, β≥0. Tada ∫Z² konačan, a poznati Z′≤(27K⁴/(128ν³)) Z³ i integracija log Z daju H¹ nastavak. Dovoljan bi bio i dokaz uniformno konačnog ∫(T−t)𝒦_+, no nije dokazano.
**Ova gornja ograda ostaje otvorena.** Ne smijemo samo odbaciti pozitivni kvartični izvor i promjenjivu težinu 4βP₁².

## 4. Egzaktni protivnik lokalnom zatvaranju H′≤0
Na prethodnom Gaussovu Schwartzovu no-swirl polju v_G iz AXISYMMETRIC_GLOBAL_PHASE_CLASS.md, stvarno globalno regularnom početku, dodatno smo točno izračunali:
⟨N(v_G),B₂(v_G)⟩ = [48939/(14336·2√2)] π^(3/2) >0,
⟨L v_G,M(v_G)⟩ = −(128/27)(2/3)^(3/2)π^(3/2).
Audit_joint_thermal_current.mjs računa polinomske M i B₂=2M−2S Lu u koordinatama, Fourierovu projekciju N=−Π G s punim k·G i k·B₂ članom, uključujući točno radijalno |k|⁻². Ovdje nije zamijenjen projicirani N sirovim G. Izračun je racionalan nakon izdvajanja Gaussovih masa. 
Za β=0 i u₀=−a v_G, a=200ν, imamo
H′(0)=a⁴π³[
a² (7/4)·48939/(14336·2√2)
+2ν a (7/4)(128/27)(2/3)^(3/2)
−ν²(2·(7/4)(9009/32)+4·(63/8)(693/16))].
Pozitivan predznak je egzaktno potvrđen racionalnom ogradom √2<2, čak i bez strogo pozitivnog miješanog člana. Taj isti fluid je na početku izvan oba bazena i raste u Q i C, a globalno je regularan.
Dakle lokalna tvrdnja H′≤0 za β=0 ne vrijedi čak ni nakon eliminacije spektralnih radova. To nije opovrgnuće neke još nedokazane zajedničke vremenske ograde ni svih mogućih fiksnih β>0. Svi nepovoljni svjedoci ostaju sačuvani. 

## 5. Status
DOKAZANO: eliminacija cijelih P₄/P₃ i pripadnih rubnih članova, egzaktni projicirani toplinski kvadrati, geometrijska redukcija simetričnog tenzora i cijeli potpisani memorijski identitet.
OTVORENO: uniformni deficit stvarnog zajedničkog rada 𝒦−𝒟 u §3. Prvi nekontrolirani potpisani član nakon eliminacija je ⟨N,U B₂+2β C B₁⟩, zajedno s 4βP₁² i jedinom preostalom projiciranom miješanom cijenom. Izolirana apsolutna ograda tih članova nije kumulativno zatvaranje. Nema pretpostavke globalnosti, nove rezerve ili potrošnje ¾D₃. Globalna regularnost svih konfiguracija OTVORENA.
