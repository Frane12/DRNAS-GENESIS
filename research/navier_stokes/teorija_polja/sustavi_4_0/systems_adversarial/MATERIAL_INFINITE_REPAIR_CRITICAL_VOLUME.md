# Je li beskonačna materijalna obnova neisplativa?

2027-01-01. Nastavak bace69129 (prirodna ograda gradijenta), f4c036aa (zajednički troosni sat) i 48f8646b (materijalni repair i pressure effort). **GLOBAL REGULARITY OPEN. ¾D₃ netaknuto.** Dokazujemo konačan ponderirani račun svih lokalnih reakcija na stvarnim materijalnim česticama, kritični volumenski prag i kritični L^{3/2} rep. Također konstruiramo stvarni glatki R³ pressure-repair događaj za egzaktan test skalne cijene: obična energija može platiti sve manje odvojene događaje po konvergentnoj cijeni. To nisu jedan singularni put ni njegovo konstruiranje.

## 1. Jedan fluid, prirodni rekordi i materijalne čestice

Neka u glatko rješava punu neforsiranu 3D inkompresibilnu NS na R³, ν>0, na svim kompaktnim glatkim prefiksima [0,T*), s dovoljnom H^s regularnosti za donje jednadžbe, konačnom početnom energijom i klasičnim energetskim identitetom. Pretpostavimo za reductio hipotetski konačni slom i neograničen H¹ Z. A=∇u, r=|A|_F, S=sym A, Ω=skew A, ω=curl u, m=|ω|², P=ω·Sω, q=tr A², H=∇²p, −Δp=q. E=||u||²₂/2, Z=||A||²₂/2=||ω||²₂/2, D=||∇A||²₂. E'=−2νZ, Z'=∫P−νD.

R_j=2^jZ0, I_j=[t_j,t_{j+1}] prvi dosezi R_j i 2R_j. Na I_j Z≤2R_j; moguće su duboke ne-monotone putanje. X_j=(R_j/ν³)∫_{I_j}Z, ΣX_j/R_j≤E0/(2ν⁴). Za kasne j iz bace69129 §2 imamo M(t)=||r||∞≤Λ_j=K(2R_j)²/ν³ na cijelom I_j, univerzalni K. ℓ_j=ν²/(2R_j), Λ_j=Kν/ℓ_j². Nije pretpostavljeno sup X_j<∞.

Φ(t,a) je stvarna materijalna mapa od početka, dΦ/dt=u(t,Φ), Φ(0,a)=a. Na svakom glatkom prefiksu je difeomorfizam s Jac Φ=1 zbog div u=0. Isti label a se zadržava kroz sve rekorde. Za ε>0 fiksan uzmi τ_j=εΛ_j, f_j=τ_j log tr exp(S/τ_j), ρ_j=exp(S/τ_j)/tr exp(S/τ_j), F_j=m f_j−P≥0. Ovo je promjena opservable na skoku rekorda, ne promjena u ili fizička energija; ne računamo je kao repair. |F_j−(mλ_max−P)|≤mτ_j log3.

Puni L F_j=G_j+C_j+V_j (L=∂t+u·∇−νΔ), točno iz 48f8646b:
G=2fP−|Sω|²−mρ:(S²+Ω²),
C=H:(ω⊗ω−mρ),
V=−νmΣD²f[B_i,B_i]−2νΣ w_i·(fI−S)w_i+4νΣ w_i·(B_i−(ρ:B_i)I)ω,
B_i=∂_iS, w_i=∂_iω. Svi smjerovi, puni tlak. C ima tracefree receiver, nije relativni pressure kanal η, jer izotropni pressure može mijenjati nazivnik (48f8646b §2). Definiramo apsolutni L-reaction uz jednu originalnu viskoznu komponentu; stvarni materialni D_t F=L F+νΔF i taj diffusion flux ostaje dolje posebno.

## 2. Egzaktno energetski plaćen ponder svih lokalnih reakcija

### Direktni pressure repair

Tr ρ=1, ρ≥0, ||ω⊗ω−mρ||_F≤√2 m. C=H_dev:(ω⊗ω−mρ). U R³ Plancherel s punim Poissonom: ||H_dev||₂²=(2/3)||q||₂². Točno zato H=NELokalni operator jednog q, ne tri neovisna maksimuma. m≤2r²≤2Λ_j², ∫m=2Z, |q|≤r². Za svaku nenegativnu W≤1, na I_j:

∫ W m |H_dev|² / Λ_j⁴ ≤ (4/3)∫q²/Λ_j² ≤ (8/3) Z.       (A)

Cauchy po istom prostoru i istom vremenu, uz ∫m=2Z:

∫_{I_j}∫ |C_j| / Λ_j² ≤ 4√(2/3) ∫_{I_j}Z.                 (B)

Tako **i apsolutni direktni tlak** (oba predznaka, ne samo neto) ima konačan zajednički energetski financiran ponder.

Označi pressure effort normaliziran E_j^H(W)=∫_{I_j}∫ W m |H_dev|²/Λ_j⁴,
D_j^F(W)=∫_{I_j}∫ W F_j/τ_j, 
C_j^+(W)=Λ_j⁻²∫_{I_j}[−∫W C_j]_+.
Iz egzaktne (6) 48f8646b slijedi
(C_j^+)²≤2 D_j^F E_j^H.                              (C)
F_j≤m[(2+ε log3)Λ_j], pa D_j^F≤C_ε∫ W m. Zato Σ E_j^H≤(8/3)∫Z<∞ i Σ C_j^+≤√(2ΣD_j^F ΣE_j^H)<∞. Nema pretpostavke o predznaku pressure source; Σ po različitim stvarnim W_j također vrijedi ako 0≤W_j≤1. Ovo je potvrđen proračun stvarnog pressure napora pod potrebnim ponderom, ne njegova neponderirana suma.

### Deformacija i nelinearna viskoznost

f≤(1+εlog3)Λ_j, |P|≤mr≤2r³, ||ρ||_1=1, |G|≤C_ε(Λ_j r³+r⁴)≤C_ε Λ_j² r². Dakle ∫|G|/Λ²≤C_ε Z.

Za f=soft logtraceexp, ||D²f||≤C/τ_j: u svojstvenoj bazi diagonalni dio je variance/τ, off-diagonal divided difference (ρ_i−ρ_k)/(λ_i−λ_k)=(ρ_i+ρ_k)/(2τ)·tanh(z)/z sa z=(λ_i−λ_k)/(2τ), omeđen 1/τ i kroz sudare. Stoga |V|≤C_ε νΛ_j |∇A|², koristeći |w_i|≤√2|∂_i A|, m≤2Λ², |fI−S|≤CΛ i puni potpisani mixed kanal, bez ispuštanja.

Na cijelom I_j Z(t_{j+1})−Z(t_j)=R_j>0. Iz ISTE pune originalne bilance Z'=∫P−νD i strože ∫P≤(12/25)Λ_j Z iz f4c036aa:
ν∫_{I_j} D/Λ_j ≤ (12/25)∫_{I_j}Z.
Ovo je integralna procjena već prisutnog νD, ne oduzimanje ¾D₃ ili dodatni viskozni budžet. Slijedi

Σ_j ∫_{I_j}∫ (|G_j|+|C_j|+|V_j|)/Λ_j² ≤ C_ε ∫_0^{T*} Z dt ≤ C_ε E0/(2ν).    (D)

Potpuna lokalna L-reaction je energetski plaćena u ovoj normalizaciji, na CIJELOM FLUIDU i svim povratima. Nije tvrđeno da je D_t F isto. 
Za stvarnu materijalnu glatku težinu W, ∂t W+u·∇W=0, difuzijski rub u d∫WF/dt je −ν∫∇W·∇F. Kako |∇F_j|≤C_ε Λ_j²|∇A|, težinski rub po pojedinom rekordu je ≤C_ε(ν∫D/Λ_j)^{1/2}(νΛ_j∫||∇W||₂²)^{1/2}. Bio bi plaćen ako ΣνΛ_j∫||∇W||₂²<∞; to nije opće dokazano (stvarna granica se može deformirati). S actual backward adjoint weightom, ∂tW+u∇W+νΔW=0, rub se egzaktno poništava, no takav W nije materijalna čestica. Nema izbacivanja difuzije iz fizičke putanje.

## 3. Materijalna volumenska zabrana (svi X_j)

Za isti label a definiraj
p_j(a)=∫_{I_j} |C_j(t,Φ(t,a))|/Λ_j² dt,
g_j(a)=∫_{I_j} |G_j(t,Φ(t,a))|/Λ_j² dt,
v_j(a)=∫_{I_j} |V_j(t,Φ(t,a))|/Λ_j² dt,
Q(a)=Σ_j(p_j+g_j+v_j)(a).
Volume preservation + Tonelli + (D) daju

Q≥0, Q∈L¹(da), ∫Q≤C_ε E0/(2ν).           (E)

Tako skoro svaka materijalna čestica ima **konačan cijeli ponderirani lokalni reaction račun**, uključujući V (chain dio, ne difuzijski rub). Isti zaključak za pozitivni direktni pressure repair p_j^+(a)≤p_j.

Prirodni lokalni manjak F_j reda Λ_j³. Ako se na labelu tijekom recorda direktno obnovi ≥δΛ_j³ apsolutnog manjka, onda p_j(a)≥δΛ_j (ili analogno lokalni geometry+vis chain). Definiraj stvarni aktivni label skup A_j(δ)={a: p_j(a)≥δΛ_j}. Za kombiniranu reakciju zamijeni p_j s p_j+g_j+v_j; identičan zaključak. Chebyshev i (D):
Σ_j Λ_j |A_j(δ)|≤δ⁻¹∫Q<∞.                 (F)
Za pressure-only čak po recordu
|A_j(δ)| ≤ [4√(2/3)/(δΛ_j)] ∫_{I_j}Z
         ≤ C δ⁻¹ ν⁶ X_j/R_j³.               (G)
Constant K uračunat; ν⁶/R³ je upravo prirodni volumen reda ℓ_j³.

Dakle **ne može beskonačno na fiksnoj materijalnoj populaciji pozitivne mjere**, niti na label volumenu koji kroz beskonačno mnogo rekorda ima |A_j|≥c/R_j² (odgovarajuće fizičke jedinice implicitne za fiksnu ν). Još općenitije svaki niz s divergentnim ΣΛ_j |A_j| je nespojiv s običnom energijom. Čak i sparse podniz uniformno R_j²|A_j|≥c je isključen. Borel-Cantelli/Tonelli: skup labela koji su u A_j(δ) beskonačno često ima mjera 0; rep mjere ograničen je zbrojem (G). To ne isključuje pojedinačnu putanju nulte mjere ili stalno smanjivanje/regrutiranje druge materije. Nije dokazana nužnost postojanja baš pressure-only A_j za svaki singularni put; (F) zabranjuje klasu fizičkog mehanizma ako on zahtijeva tu obnovu, a ne sve moguće izvore.

### Potrebna održana Poisson-source aktivnost

Na nekom stvarnom prolazu J (podinterval I_j), B_j=∫_J Z>0, κ_j=(∫_J∫ q²/Λ_j²)/B_j∈[0,2]. Ne koristimo samo max H; (A) daje E_j^H(1)≤(4/3)κ_j B_j. Cauchy s m daje ||p_j^J||_1≤(4/√3)√κ_j B_j. Ako stvaran pressure-repair label volumen na tom prolazu ≥cℓ_j³ i prirodna jačina ≥δΛ_j, nužno √κ_j X_j≥c'δ (uz fiksne K,ν). Posebno u omeđenoj grani A, sup X_j<∞, takav zahtjev na svakom kasnom rekordu podrazumijeva da κ_j ne može nestati čak ni na podnizu. Ako bi κ_j→0 i isti pressure repair bio nužan na prirodnom volumenu, ta grana bila bi isključena. Ovo je uvjet o stvarnom punom q, ne izoliranoj osnosimetričnoj sili.

## 4. Kritični materialni rep: točno zašto prirodna jezgra još nije preskupa

U grani A pretpostavi sup X_j≤M0. Dovoljno uzeti posljednje prolaze J_j=[s_j,t_{j+1}], s_j posljednji doseg R_j, Z≥R_j, |J_j|≤ν³X_j/R_j². NE pretpostavljamo istu vremensku ogradu za cijeli I_j s povratima. Ovdje p_j,g_j računamo na J_j (potrebni lokalni pressure+deformation mehanizam), materijalni labels i prethodna povijest ostaju isti.

Za 1≤s<∞, Riesz Hessian bounded on L^{2s}, Hölder, m≤2r² i |q|≤r²: 
||C_j||_s ≤ C_s||r²||_{2s}² ≤ C_s Λ_j^{4−2/s} Z^{1/s}.
Isto ||G_j/Λ_j²||_s≤C_ε||r²||_s≤C_ε Λ_j^{2−2/s} Z^{1/s}.
Minkowski i volume preservation daju za p_j^J+g_j^J:
||p_j^J+g_j^J||_{L^s(da)} ≤ C_{s,ε,ν} X_j R_j^{2−3/s}.      (H)

Zbog geometrijskih R_j, u A zbroj ℚ(a)=Σ_j(p_j^J+g_j^J)(a) pripada L^s za 1≤s<3/2. Na kritičnom s=3/2 (H) daje samo O(X_j) po recordu. Možemo ipak dokazati **weak L^{3/2}**: za s>3/2 i R_N²≈h, iz (H)
||Σ_{j≤N}...||_s≤C R_N^{2−3/s}, ||Σ_{j>N}...||₁≤C/R_N.
Markov plus split na two positive sums daju
|{a:ℚ(a)>2h}|≤C h^{−s} R_N^{2s−3}+C/(h R_N)≤C h^{−3/2}.     (I)

Ne tvrdimo istu L^s gornju ogradu za V cluster bez dodatne prostorne procjene ∇A; njegova L¹ normalizacija dokazana je u (D). Za sada imamo kritični WEAK rep, ne STRONG (ni little-weak).

Ako bi u A na beskonačno mnogo recorda pressure/geometrijski repair prirodne jačine bio nužan na label volumenu ≥cℓ_j³, onda ℚ≥δΛ_j na tom volumenu. Prema Λ_j^{3/2}ℓ_j³=K^{3/2}ν^{3/2},
limsup_{h→∞} h^{3/2}|{ℚ≥h}|≥c_δ>0. To bi bilo nespojivo sa strong L^{3/2}, ili dovoljnom slabijom ogradom h^{3/2}|{ℚ≥h}|→0. Ali (I) to ne daje, pa **precizna nova granična meta je nestajanje critical repa iste materije**, a ne samo konačan L¹ trošak. Čak i taj dodatni zaključak bi zatvorio pressure/geometrijsku klasu uz aktivni volumen, ne automatski sve izvore.

Algebarska oštrina procjene: za nested A_j=B_{ℓ_j}(a*) i price_j=Λ_j 1_{A_j}, Σ||price_j||₁∼ΣΛ_jℓ_j³∼Σ1/R_j<∞, a Q(a)∼|a−a*|⁻² blizu a*, weak L^{3/2} ali ne strong. Ovaj primjer nije NS trajektorija; pokazuje točno koji faktori u procjeni još propuštaju potencijalno zero-volume koncentriranje. Isto vidimo iz prirodne NS skale, E_j~1/R_j, kumulativno konvergentno. To je ozbiljna prepreka izbjegavanju pogrešne energetske kontradikcije.

## 5. Egzaktan R³ pressure-repair događaj i skalni kontratest samoj per-event cijeni

Ne koristimo skalu kao model resetiranja fluida. Ovdje dokazujemo zašto cijena izoliranog događaja ne može imati univerzalnu pozitivnu donju ogradu obične energije.

Počni s eksplicitnim realnim solenoidalnim glatkim periodičkim v:
v=(sin y+e sin z, sin x, e sin x), e=1/10.
A=[[0,cos y,e cos z],[cos x,0,0],[e cos x,0,0]].
q=2cos x cos y+2e²cos x cos z; puni periodički Poisson p=cos x cos y+e²cos x cos z.
U x*=(0,2π/3,π/2) imamo H=diag(1/2,1/2,0), ω=(0,−e,3/2), m=9/4+e², S=[[0,1/4,e/2],[1/4,0,0],[e/2,0,0]]. S ima eigenvalues s,0,−s, s=√(1/16+e²/4), za ±s prvi coordinate ima kvadrat 1/2. Zato ρ_11=cosh(s/τ)/(1+2cosh(s/τ))≥1/3 za svaki τ>0. Izravno
C_H=H:(ω⊗ω−mρ)=(e²−m(ρ_11+ρ_22))/2≤e²/3−3/8=−223/600<0.        (J)
Nije proxy smjer, svi gradientni i Poissonovi izrazi stvarno proizlaze iz istog troosnog v.

Lokalizacija u R³: uzmi periodički v= curl Ψ s Ψ=(0,e cos z−e cos x,−cos y+cos x). Neka χ_L glatki cutoff jednak 1 na B_L(x*), nula izvan B_{2L}, ||∇χ_L||∞≤C/L. u_L=curl(χ_L Ψ), real smooth compact support, solenoidal i uniformno L∞ omeđen, isti A,S,ω kao v u B_L. Puni R³ tlak p_L iz q_L=∂i∂k(u_i u_k). Razlika ∇²p_L−∇²p u x* je convolucija od ∂a∂b∂i∂k(1/(4π|x|)) s (u_{L,i}u_{L,k}−v_i v_k), koja nestaje na B_L; kernel izvana O(|x|⁻⁵), faktori uniformno bounded, pa O(L⁻²) jer ∫_L∞r²r⁻⁵dr=1/(2L²). Periodički H odgovara istoj distributional convoluciji (rep absolutely integrable i Fourier multiplier ima nulti mod 0). Tako (J) ostaje strogo negativan za dovoljno veliki L. Smooth compact solenoidal podatak ima glatku stvarnu lokalnu NS evoluciju, ν>0; u maloj početnoj materijalnoj zoni i malom vremenskom intervalu znak ostaje negativan kontinuitetom. Imamo zato izolirani STVARNI pressure repair u punom R³ bez Galerkin cutoff. Nije dana proizvoljna pressure sila, nego je ona Poisson od v.

Sada za taj fiksni glatki R³ događaj, točna parabolic NS simetrija b>0:
u_b(x,t)=b u(bx,b²t), p_b=b²p(bx,b²t), ν isti, W_b=W(bx,b²t), τ_b=b²τ, Λ_b=b²Λ.
A,ω skaliraju b², q,H b⁴, m b⁴, ρ je isti s τ_b, F b⁶, C_H b⁸. Volumen i vrijeme zajedno b⁻⁵. 
- E i ∫Zdt skaliraju b⁻¹.
- Δ_H=∫[−∫W C_H]_+ dt skalira b³.
- ∫D_W dt=∫WF dt skalira b¹.
- ∫Π_W dt=∫W m|H_dev|² dt skalira b⁷.
- C_H repair normaliziran Λ⁻², pressure effort normiran Λ⁻⁴ skaliraju b⁻¹, kao obični energetski račun. (C) je skalno konzistentna.

Dakle točno postoje odvojeni stvarni pressure-repair događaji iste relativne jačine i sve manje apsolutne energetske cijene. Niz b_j=2^j daje geometrijski sumabilnu skalu svakog takvog događaja. TO NIJE njihovo sastavljanje u jednu evoluciju, nikakav početni blowup svjedok, niti dokaz da ih jedan fluid može ostvariti zaredom. Ali definitivno ne smije se iz izolirane price ograde zaključiti da u beskonačnosti obična energija nužno divergira. Treba dokazati ekstra međurekordnu cijenu (ili critical-tail unprofitability) jedne iste pune evolucije, umjesto samog broja ili jačine odvojenih događaja.

## 6. Status fizičkog mehanizma

DOKAZANO: (A)–(G) konačan ponderirani zajednički račun na istim materijalnim labelima i precizna zabrana prevelikog ili fiksnog volumena; (H)–(I) critical weak rep u omeđenoj A grani; (J) stvarni puni Poisson repair događaj i skalna prepreka izoliranoj energetskoj kontradikciji.

UVJETNO: strong/little-weak L^{3/2} rep u A, ili nenestajanje/nužna nenestajuća Poisson-source aktivnost pod zahtjevom prirodnog pressure-repair volumena; materijalni difuzijski rub treba stvarnu zajedničku kontrolu. U B treba drugi način koji uzima sve X_j; (F) vrijedi i ondje.

FIZIKALNO: beskonačno podmirivanje na istoj *makroskopskoj količini* fluida jest neisplativo; fizika dopušta da energetski račun izoliranih sve manjih jezgri bude geometrijski konačan. Preostala singularna mogućnost mora stvarno koncentrirati ili obnavljati repair u ekstremno malom volumenu, kroz istu evoluciju i sa svim difuzijskim povratima. Ona nije isključena. **GLOBAL REGULARITY OPEN; ¾D₃ netaknuto.**
