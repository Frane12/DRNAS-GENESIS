# DRNAS CORE — neovisni audit trijadnog i radijalnog praga
30.12.2026. **PASS za dovoljni prag na R³, uz izvode i racionalni certifikat ispod. Globalna regularnost OTVORENA.**
Audit PDF-a DRNAS_Prag_i_zajednicki_deficit.pdf, osam stranica, korisnikova paralelna analiza. Koristimo U=||u||₂²,Z=||∇u||₂²,A=||Lu||₂²,Q=UZ,L=−Δ,P=⟨Lu,N⟩, N=−Π[(u·∇)u]. U′=−2νZ, Z′=2(P−νA). K_D označava **novu determinantnu konstantu**, različitu od K=C_S^(3/2) u staroj Gramovoj analizi.

## 1. Referentni Millerov prag i Fourierova normalizacija
Miller [Prop. 2.6 u izvornom radu](https://arxiv.org/abs/1909.09125) dokazuje K₀ E₀<6912π⁴ν⁴, gdje su K=U/2, E=Z/2. Zato u našoj punoj normalizaciji Q_M=27648π⁴ν⁴. Ne pripisuje se taj poznati rezultat DRNAS-u. 
U unitarnom Fourierovu prikazu s eksponentom −ik·x, oštri Hausdorff–Young za p=3/2 daje konst. b/√(2π), b=√3/2 (Christ, [1.1–1.3](https://arxiv.org/abs/1406.1210), nakon promjene k=2πξ). Oštri Young za konvoluciju (3/2,3/2,3) daje b³.
Za skalarni f, a>0, Hölder:
||f̂||_{3/2}³ ≤ (a²||f||₂²+||∇f||₂²)^(3/2)(π²/(4a³))^(1/2).
Uz a=||∇f||₂/||f||₂ i oštru HY dobivamo ||f||₃³≤H(||f||₂||∇f||₂)^(3/2), H=3√3/(16√π). Za |S| vrijedi ||∇|S|||₂≤||∇S||₂; S je simetričan, tr S=0. Millerov P=−4∫det S, |det S|≤|S|³/(3√6), ||S||₂²=Z/2, ||∇S||₂²=A/2 daju K_D=1/(16√π) u |P|≤K_D(ZA)^(3/4). Sve normalizacije PASS.
Maksimiziraj Z′≤2K_D Z^(3/4) A^(3/4)−2νA po A^(1/4): Z′≤2ν Z³/Q_* uz Q_*=256ν⁴/(27K_D⁴)=2²⁴π²ν⁴/27.

## 2. Neovisni trijadni kutni faktor
Za k₁+k₂+k₃=0, nenulte vektore postavimo u zajedničku ravninu, n_i=(cos t_i,sin t_i,0), p_i=(−sin t_i,cos t_i,0), e normalni. Solenoidalnost daje normirane strain faktore T_i=(n_i⊗w_i+w_i⊗n_i)/√2, w_i=a_i p_i+b_i e, |a_i|²+|b_i|²=1, uključujući kompleksne faze.
Samo članovi s dva normalna faktora daju trag: umnožak triju planarnih simetričnih traceless 2×2 matrica ima trag nula (antikomutator dviju je skalaran), a neparan broj normalnih faktora ima nultu dijagonalu. Za planarno i=1 i normalne j,k, njihov trag je a₁b₂b₃/(2√2)[(n₃·n₁)(p₁·n₂)+(n₃·p₁)(n₁·n₂)]. To daje sin(t₂+t₃−2t₁). Ciklički, 2√2 tr(T₁T₂T₃)=Σ a_i b_j b_k sin α_i, Σα_i=0.
Neka s_i=|sin α_i|, c_i=|cos α_i|, r_i=|a_i/b_i|; nule rješavamo kontinuitetom. Potrebno (Σ s_i r_i)²≤∏(1+r_i²). Cauchy u trećem faktoru svodi na (s₁r₁+s₂r₂)²+s₃²≤(1+r₁²)(1+r₂²). Razlika je
c₃²+r₁²r₂²+c₁²r₁²+c₂²r₂²−2s₁s₂r₁r₂
≥2r₁r₂(c₃+c₁c₂−s₁s₂)≥0, jer cos α₃=cos(α₁+α₂). Stoga **|tr(T₁T₂T₃)|≤1/(2√2)**. Ne tražimo nezavisnu optimizaciju triju stvarnih putanja. 
Uz F=|Ŝ|, realnost daje F parnu; Fourierova kubična kontrakcija za P=−(4/3)∫tr(S³) i oštri Young daju
|P|≤(4/3)(2π)^(-3/2)(1/(2√2)) b³ ||F||_{3/2}³.
Težinski Hölder iz §1 sada izravno za F, ||F||₂²=Z/2, || |k|F||₂²=A/2, daje B=bK_D=√3/(32√π). Prolazi i za kompleksne koeficijente. Gustoćom za H². Zato Q_△=256ν⁴/(27B⁴)=2²⁸π²ν⁴/243. Proveden neovisni analitički dokaz, ne oslanja se na uzorkovanje 100.000 trijada.

## 3. Radijalna korekcija i egzaktni certifikat uniformnog ruba
κ=UA/Z²≥1, a=√(A/Z), r=|k|/a, dμ=2F²dk/Z. Tada ∫r²dμ=1, ∫r⁻²dμ=κ (2F²=|k|²|û|²). Uzimamo W=1+r²+y²/r², y>0. Hölder daje faktor (2+y²κ)^(3/2) i integral W⁻³. Radijalni integral
J(y)=∫₀∞ r⁸/(r⁴+r²+y²)³ dr=π(1+5y)/(16(1+2y)^(5/2)).
Provjera: I(h)=∫₀∞ dr/(h r⁴+r²+y²)=π/(2y√(1+2y√h)), skaliranjem r=√y h^-1/4 t i klasičnim integralom (t⁴+αt²+1)⁻¹ (zamjena t↔1/t pa t−1/t). I″(1)/2=J(y), oba deriviranja dopuštena za h>0,y>0. J(0)=π/16. 
U odnosu na težinu y=0, četvrta potencija korekcije je
M_y(κ)=(1+κ y²/2)^6 (1+5y)²/(1+2y)^5.
Dakle |P|≤B(ZA)^(3/4) min(1,M_y^(1/4)). Q′≥0 bi zahtijevalo
Q/Q_△≥27(κ+1)^4/[256κ³ min(1,M_y)].
Na κ≥5 nekorigirani omjer raste (log derivacija =4/(κ+1)−3/κ≥0 za κ≥3) i kod 5 iznosi 2187/2000=1.0935. Na [1,5], y=3/40, f=1009/1000; p(κ)=27(κ+1)^4−256 f κ³ M_y(κ). Neovisno iznova izračunati točno BigInt racionalni koeficijenti (1+t)^9 p((l+ht)/(1+t)) na [1,16/5] i [16/5,5]. Svi 20 > 6, minimum 751779903337201135633/122763500213623046875 ≈6.12380636. Vodeći koeficijent i konstante uključuju rubove. Točni rezultati spremljeni u audit_triad_radial_coefficients.json. 
Dodatni eksplicitni deficit: (1+t)^9≤126 Σ_{j=0}^9 t^j, pa p(κ)≥6/126 za κ∈[1,5]. Stoga relativni kvadratno-kubični omjer u četvrtoj potenciji ≤1−ε s ε=6/(126·27·6⁴)=1/734832. Na κ≥5 vrijedi isti ε zbog f/(2187/2000)<1−ε.
To dokazuje na **svakom rezu s Q≤Q_sig=f Q_△**, ne samo pri nenultom Q′,
UP/[νZ²(κ+1)]≤(1−ε)^(1/4)≤1−ε/4.
Stoga Q′≤−ν ε Z², jer κ+1≥2. Stroga uniformna margina ostaje i u maloj okolini praga. Na glatkom prefiksu Q se ne može iz njega izvući; za H¹ početak Q kontinuiran, margina u okolini dopušta rub. Integracijom ∫Z²≤Q₀/(νε), a Z′≤2νZ³/Q_△ daje uniformni log Z i H¹ nastavak. Nulto stanje zasebno. **Ovo zaključuje dovoljan uvjet, uključujući jednakost, bez pretpostavke buduće regularnosti.**

Q_sig/ν⁴=(1009/1000)2²⁸π²/243 ≈11000806.27.
Q_M/ν⁴=27648π⁴≈2693166.55.
Omjer ≈4.0847 (oko 4,08). Ovo je rigorozno jači broj od citiranog Millerova dovoljnog praga; **nije ustanovljena optimalnost ni novost u cjelokupnoj literaturi**. 
Iz (U²)′=−4νQ i stvarnog glatkog prefiksa izvan Q≤Q_sig slijedi dovoljan horizont U₀²/(4ν Q_sig), skraćen za isti faktor u odnosu na Millerov prag uključen u taj isti energetski sat. Preživljavanje svih početnih stanja do njega nije dokazano.

## 4. Provjera dalje iz PDF-a: x,θ,V i preostali integral
K_D=1/(16√π), x=4νA^1/4/(3K_D Z^3/4), θ=P/[K_D(ZA)^3/4], q=Q/Q_*. Egzaktno Q_*(P−νA)/(νZ³)=G=4θx³−3x⁴, x⁴=κ/(3q). Zato
(Q_*/Z−U)′=2νZ(1−G).
Uz |θ|≤b, 1−G=7/16+(x−b)²(3x²+2bx+b²)+4x³(b−θ), točno. Kumulativni deficit ≥(7/16)(U₀−U(t)) sam ne zatvara veliku Q putanju. 
V=UZ−C², C=||Λ^1/2u||₂², m=C/U, D=||Λ^3/2u||₂². Točan pomak:
V′/(2U)=⟨(Λ−m)²u,N⟩−ν[||∇(Λ−m)u||₂²+ ZV/U²].
Zadržati kvadrat operatora i faktor ν u oba gubitka (PDF ekstrakcija matematike ih vizualno skriva). 
Za spektralnu razdiobu λ=√(Z/U), s=√V/U, η=m/λ, v=V/Q, ℓ̂=min(1,m/|k|)û, h=u−ℓ, provjerene norme iz PDF-a. Foschi [Theorem 1.1](https://arxiv.org/abs/1310.2510) daje oštru 2π konstantu u neunitarnoj sfernoj eksponent-konvenciji. Minkowski i radijalni Cauchy s w=(r−m)²+s² daju ||f||₄≤c₀ λ^(1/4)√(sU) za |f̂|≤c₀|û|. Primjena na ℓ,∇ℓ,Sℓ s c₀=1,m,m/√2. 
Za J=Z^(3/2)λ^(3/2), četiri termina iz determinantnog razvoja:
|P(ℓ)|/J≤2η²v, |P(h)|/J≤B v^(3/4)κ^(3/4),
4|∫tr(Sℓ²Sh)|/J≤η²v/√3,
4|∫tr(Sℓ Sh²)|/J≤√(2B) η v^(7/8)κ^(3/8).
Zadnji faktor je **√(2B)** (ne 2B), iz interpolacije ||Sh||_{8/3}²≤||Sh||₂^(1/2)||Sh||₃^(3/2) i GN H/3=2B. 
Miješani član ≤εBv^(3/4)κ^(3/4)+η²v/(2ε). Uz sat dτ=2νZ/U dt, Ξ=V³/(Q_△Q²), vrijedi
dlogQ/dτ=qG−1≤(1+ε)^4 Ξ−1+(Q_*^(1/4)/ν)(2+1/√3+1/(2ε)) η²v q^(1/4).
v q^(1/4)=b^(-4/3) Ξ^(1/3) q^(-1/12), pa za bilo koji δ>0 dovoljno veliki R daje qG≤(1+δ)Ξ+δ. Na rastućim rezovima Q>R nužno Ξ≥(1−δ)/(1+δ). Za R≥Q₀, integracija cijelog prefiksa log_+(Q/R) zadržava svaki pad iznad R. Ako hipotetski slom ima limsup Q=∞ (kritični L³ kriterij; [Escauriaza–Seregin–Šverák](https://iopscience.iop.org/article/10.1070/RM2003v058n02ABEH000609)), mora ∫_{Q>R,Q′>0} Ξ dτ divergirati. Budući da Ξ dτ=(2ν/Q_△)Z²(V/Q)³dt, konačna gornja ograda tog selektivnog integrala dovoljna je za isključenje sloma. 
Audit tih izvedenih implikacija PASS; **univerzalna konačnost integrala NIJE dokazana**. Za originalni opći napad nastaviti iz iste stvarne varijance i njene povratne dinamike, ne mijenjati svjedoka između rekorda. ¾D₃ netaknuto.
