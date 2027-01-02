# DRNAS — dijadski izlazak, energetski sat i potpisana log-migracija
2.1.2027. CORE + GENESIS + NEMESIS. Početni commit 2556fed955847a8084f7b93af3211536c9685bdf.
FIZIKA FIRST. Jedan fluid, jedna evolucija. Egzaktni dio na cijelom ℝ³ za glatke solenoidalne konačnoenergetske prefikse neforcesirane 3DNS, ν>0. ¾D₃ STROGO NETAKNUTO. GLOBAL REGULARITY OPEN.

## A. CORE — nužnost preusmjeravanja bez pretpostavke velikih pojedinačnih koraka (PASS)
Neka E=||u||₂²/2, Z=||ω||₂²/2 (||∇u||₂²/2), D=||∇ω||₂²/2. Obična energetska jednakost E′=−2νZ; enstrofija Z′=P−2νD, P=∫ω·Sω. Nijedan od donjih koraka ne troši dodatni rezervirani ¾D₃: koriste se samo izvorična jednakost, konačnost kinetičkog sata i geometrijski nužni uvjeti na rekordima. Ne postoji novo knjiženje disipacije.
Fiksni k₀>0. Pojasevi b=0 za |k|≤k₀, b≥1 za 2^(b−1)k₀<|k|≤2^b k₀, P_b njihovi ortogonalni projekti, Z_b=||P_bω||₂²/2, p_b=Z_b/Z. Fiksni konačni ili prebrojivi materijalni regioni R (disjunktna particija), ortonormirana fiksna fizička baza e_i, tri osi. Povlačenje X(a,t) na početne oznake očuva volumen. Definiraj
Φ_{Rbi}(a,t)=1_{R(0)}(a) e_i·(P_bω)(X(a,t),t)/√(2Z(t)), q_{Rbi}=||Φ_{Rbi}||₂².
Σ q=1; Σ_{R,i}q_{Rbi}=p_b. Puni križni tenzori iz 2556fed i dalje ulaze u stvarnu lokalnu bilancu; ove pozitivne dijagonalne težine su pomoćna normalizirana razdioba, ne tvrde da Σ_b Z_{Rb}=stvarni Z_R bez križnih članova. Na glatkom kompaktom vremenskom prefiksu, Σ||D_t ω_b||₂²≤2||ω_t||₂²+2||u||∞²||∇ω||₂², po Parsevalu i množenju. Φ je AC direktna suma na svakom unutarnjem glatkom prefiksu. Za q>0 pišemo Φ=√q ψ, ||ψ||=1; na nulama radimo s normom Φ, ne dijelimo nulom. Norma preslikavanje u koordinatne norme je 1-Lipschitz. Definiraj akciju:
F(t)=Σ_{R,b,i} ||∂ₜ Φ_{Rbi}||₂²
= Σ_b ||D_tω_b||₂²/(2Z) − (Z′/(2Z))²
= Σ_{q>0} [q′²/(4q)+q||ψ′||²] gotovo svugdje.
U derivaciji ∑⟨ω_b,D_tω_b⟩=Z′ jer se transport cijelog prostora poništi. D_tω_b=P_b D_tω+[u·∇,P_b]ω. Zajednički kvadrat s komutatorom ne smije se razdvojiti kao nova disipacija. F nije fizička energija ili D₃. Normalizirani stvarni singularni kandidat ima Z>0.

Pretpostavi prvi hit rekord t_j, Z=R_j=2^j R₀→∞, t_j↗T*<∞. Za svaki fiksni konačni prefiks B,
p(≤B,t_j) ≤ (k₀ 2^B)² E₀/R_j →0.
To je energetski argument, ne pretpostavka da svaka promjena skale ima veliki skok. Za ε∈(0,1/2), pri svakom t_{j_n} odaberi konačni prefiks B_n s p(B_n)≥1−ε (prebrojiva vjerojatnost je tight). Izbjegavanje niskih modova daje kasniji j_{n+1} s p(B_n,t_{j_{n+1}})≤ε. Cauchy na skupini i komplementu daje afinitet ≤2√(ε(1−ε)). Zato
H²(p(t_{j_n}),p(t_{j_{n+1}}))=∑(√p_b−√p_b′)² ≥ c_ε:=2−4√(ε(1−ε)).
Za ε=1/16 konstanta 2−√15/4. Marginalizacija smanjuje Hellinger udaljenost pa ista donja ograda vrijedi za zajednički q. Norma razlike Φ≥H(q), dakle ∫_I√F dt≥√c_ε na svakom od kronološki disjunktnih blokova I. Nije nova promjenjiva razdioba: B_n su samo testni predikati u jednoj fiksnoj beskonačnoj particiji. Beskonačna duljina nužna čak i ako su svi susjedni pomaci mali. Konačna particija s jednim beskonačnim zadnjim pojasom ne bi dala taj zaključak.

## B. CORE + NEMESIS — jači energetski sat, kvantitativni (PASS)
Na netrivijalnom prefiksu d𝔈=2νZ dt=−dE, konačan isti kinetički sat 0≤𝔈(T*)≤E₀. Cauchy u energetskom satu daje na svakom bloku:
∫_I F/(2νZ) dt ≥ c_ε / (E(a)−E(b)).
Za posljednju polovicu N završenih blokova,
Q_N ≥ c_ε (N−⌊N/2⌋)²/[E(t_{j_{⌊N/2⌋}})−E(t_{j_N})].
Kako E monotono ima konačnu granicu, nazivnik→0. Stoga Q_N/N²→∞. Paralelno obični sat daje isti oblik s T*−t_{j_{⌊N/2⌋}}. Koristimo stvarni potpisani energetski sat, ne drugu neovisnu uporabu log2.

Kvantitativno biranje blokova nije potrebno za divergenciju, ali daje korisnu preciznu metu. Na diferencijabilnom prvom hitu t_j za razinu R_j, Z′(t_j)≥0. Iz običnog enstrofijskog identiteta nužno 2νD≤P; standardna Hölder/Gagliardo-Nirenberg procjena:
|P|≤||S||₂ ||ω||₄²≤C Z^{3/4}D^{3/4}.
Slijedi D≤C′ν⁻⁴ Z³ na tom istom hitu (D=0 trivijalan slučaj). To je točkasti nužni uvjet, nije integrirano dodatno korištenje viskozne cijene i ne uzima se ¾D₃ za apsorpciju drugog člana. CORE ima i nezavisnu lokalnu H² smoothing alternativu: iz Z≤R_j na prethodnom prozoru τ∼ν³/R_j², mild L6→L∞ ponder (t−s)^{1/4} i Sobolev daju U∞≤CR_j/ν na drugoj polovici; mild H² s ||∇²(u⊗u)||₂≤C U∞||∇²u||₂, ponder (t−s)^{1/2}, apsorpcija na podprozoru daju D≤C R_j³/ν⁴, bez integriranja rezerviranog člana. Izravna first-hit procjena dostatna je ovdje.
Na record j, p(|k|>K)≤D/(K²R_j)≤C R_j²/(ν⁴K²). Odaberi testni prefiks s K_j (zaokružen naviše na dijadsku granicu) reda C_ε R_j/ν², na njemu p≥1−ε. Za kasniji m, p_{≤K_j}(t_m)≤K_j²E₀/R_m. Najmanji m koji je >j i ispunjava R_m≥K_j² E₀/ε zadovoljava m≤2j+C_data za dovoljno kasne j. Tako se može birati j_{n+1}≤2j_n+C_data; broj završenih blokova do J je ≥c log J. Stoga na hipotetskom singularnom nizu NUŽNO
Q(t_J)/(log(2+J))² → +∞,  Q(t_J)=∫₀^{t_J} F/(2νZ) dt.
Ovo je jače od ≥konstanta log² J. Neovisni O(log² J) ZA TOČNO OVU zajedničku akciju bio bi kontradikcija; ne poistovjećivati s nekim ranije imenovanim drugim tlačnim momentom. F sadrži punu simetriju zona, osi, materijalnog transporta i spektralnog komutatora. Alternativa finitude obične duljine također bi isključila singularni niz. Niti jedna gornja ograda još nije dokazana.

Dodatna kontrola NEMESIS: za p,q s konačnim drugim momentom b, d=L(q)−L(p), σ²=Var_p b, τ²=Var_q b, c=(L(p)+L(q))/2; Cauchy s (√p+√q)²≤2(p+q) daje
H²≥d²/[2(σ²+τ²)+d²].
Na prvom hitu iz D ograde E_p4^b≤1+4D/(k₀²Z), stoga Markov + suma geometrijskih repova daje E_p b²=O((1+j)²). Za hipotetski konačno vrijeme, ∑_{j<J}Δt_j(σ_j²+σ_{j+1}²)=o(J²) (dominirano nakon podjele J²). Ako bi ∑H_j²/Δt_j bilo konačno, veliki H_j mogu se pojaviti samo konačno mnogo puta; na kasnom dijelu imamo |d_j|≤2 H_j√(σ_j²+σ_{j+1}²) i Cauchy bi dao ukupni drift o(J), proturječno Jensen donjoj ogradi iz C. Ovo je zaseban dokaz nužnosti, ne nova energetska cijena.

## C. GENESIS — egzaktna logaritamska migracija i jači Jensen/KL (PASS)
Za L=∑b p_b, iz |k|²≤k₀²4^b u pojasu b slijedi
2^(−2L) ≤ ∑p_b2^(−2b) ≤ k₀²E/Z.
Dakle L(t_J)−L(t₀)≥J/2+½log₂(E₀/E_J)−C₀, C₀=L₀−½log₂(R₀/(k₀²E₀))≥0. Prva nejednakost je Jensen, druga energija. Nema dodatnog log2 izvora. Za kontinuirani množitelj ℓ(k)=log₂(|k|/k₀), p(k)=|k|²e(k)/Z, q_E(k)=e(k)/E, e(k)=|û|²/2,
L_c=∫ℓp=½log₂(Z/(k₀²E))+D_KL,2(p||q_E)/2.
Tačno iz omjera p/q_E=E|k|²/Z, uz standardne konvencije na nulama. Nisko-frekvencijski |k|²|log |k|| je ograničen, tako da integrabilnost niskog logaritma slijedi iz E; visok log-moment traži glatkoću prefiksa. Za k≤k₀, b−ℓ može biti >1 na ℝ³; nije globalno ograničen po modu. Na periodičnoj K5 kutiji s k₀=1 i bez k=0 vrtložnosti vrijedi 0≤b−ℓ<1. Na ℝ³ alternativni glatki m=½log₂(1+|k|²/k₀²) zadovoljava |m−b|≤1 na svim k, pa su kumulativne promjene L_m i L_b unutar 2. Jensen za m (e.g. m≥ℓ). KL je točno razlika log-skale od energetski nužnog praga, nije zasebni energetski rezervoar.

Neka w_b=P_bω, T^ω_{bc}=−⟨w_b,u·∇w_c⟩, P_b=⟨w_b,Sω⟩, D_b=||∇w_b||₂². Na glatkom prefiksu:
Z_b'=∑_c T^ω_{bc}+P_b−νD_b,
T^ω_{bc}=−T^ω_{cb}; zato
L′=(1/(2Z))∑_{bc}(b−c)T^ω_{bc}
    +(1/Z)∑_b(b−L)P_b
    −2ν Cov_p(b,|k|²).
Posljednja kovarijanca je ne-negativna zbog monotonosti oba skalara (preko dviju nezavisnih kopija); viskoznost logaritamsku migraciju uvijek koči. Antisimetrija se koristi prije apsolutnih vrijednosti. ∑_b T^ω=0; pozitivan globalni log-pomak nije jednak neto enstrofijskom stvaranju. Ovaj račun nije drugi fizički izvor viskoznosti. Po slojevima E_p b=∑_{B≥0}p(b>B), T moment izvire iz istih potpisanih međugraničnih transfera kroz fiksne granice, po jednom s težinom udaljenosti b−c. Lokalni G_{Rbc} i svi križni članovi iz 2556fed računaju se prije globalne ortogonalnosti.
Drugi egzaktni prikaz iz stvarnog antisimetričnog KINETIČKOG modalnog transfera T^u(k,l), u unitarnom Fourieru:
L′=(1/(2Z))∬[|k|²(b_k−L)−|l|²(b_l−L)]T^u(k,l)dk dl−2ν Cov_p(b,|k|²);
T^u(k,l)=−(2π)^−3/2 Re[(û(k)^*·û(l)) i l·û(k−l)], T^u(k,l)=−T^u(l,k) (realnost i solenoidalnost). Faktor |k|² upravo prebacuje kinetičku jednadžbu na enstrofiju; ne miješati ovaj transfer sa T^ω. Prikazi su dvije jednakosti ISTOG L′, ne dva izvora. Za prebrojivi zbroj na glatkim prefiksima deriviraj prvo ograničene množitelje i prijeđi na limit uz visoke Sobolev norme; ne pretpostavljaj uniformnu ogradu kroz T*.

Egzaktni trzaj, bilo koji fiksni realni Fourierov množitelj m: ψ=ω/√(2Z), α=Z′/(2Z), L=⟨ψ,mψ⟩,
L″=2⟨ψ″,(m−L)ψ⟩+2⟨ψ′,(m−L)ψ′⟩,
ψ″=(ω_tt−2αω_t+(α²−α′)ω)/√(2Z).
ω_tt=(ω_t·∇)u+(ω·∇)u_t−(u_t·∇)ω−(u·∇)ω_t+νΔω_t.
Puni u_t=−u·∇u−∇p+νΔu; iz njega je tlak u direktnom materijalnom računu a′=-H_pω+viskozni članovi i gradijentni komutatori, a u Eulerovom log-trzaju
L″_p=Z⁻¹⟨(m−L)ω,∇p·∇ω−H_pω⟩.
Ovaj izraz izolira tlak u ukupnoj diferenciranoj jednadžbi vrtložnosti, ne tvrdi da je svaki pojedinačni force div-free; α′ multiplikativni radijalni član iščezne u kontrakciji s (m−L)ψ. Ostatak sadrži sve križne članove transporta i deformacije. Nema općeg predznaka Hessiana ili ovog integralnog izraza. U materijalnom prikazu M=U m U*, M′=U[u·∇,m]U*, drugi komutator uključuje u_t i [u·∇,[u·∇,m]]. Ne koristiti izolirani tlak kao nezavisni skew-adjoint advector.

## D. GENESIS — pokušaj gornje ograde, točno mjesto koje nedostaje (OPEN)
Za glatki m ili kontinuirani log, min(|k|,|l|)|m(k)−m(l)|≤|k−l|/ln2; jer û(k−l)·l=û(k−l)·k, Young daje normu commutatora ≤ (2π)^−3/2/ln2 |||q|û(q)||₁ ||ω||₂. Egzaktan advektivni moment = −⟨ω,[m,u·∇]ω⟩/(2Z), a stretch ≤2||S||∞√Var_p(m). Za glatki m=½log₂(1+|k|²/k₀²), Var(m)≤Cov(m,k²)/(2k₀²ln2) (monotona Lipschitz funkcija argumenta k²). Young sa **istim** viskoznim log-članom daje stretch+visco ≤||S||∞²/(4νk₀²ln2). Komutator ostaje zasebno. Ovo nije trošenje ¾D₃; raspolažemo egzaktno potpisanim log-kovarijantnim članom samo ovdje. Ne slijedi konačna kumulativna ograda: ni ∫||S||∞² ni Wiener(∇u) nisu pod kontrolom obične energije. Oštri dijadski množitelj ima skokove; glatka log alternativa kontrolira endpoint do 2, ne implicira točkasto slaganje derivacija.

Hipotetski scalar-consistent raspored na prirodnom k_j∼R_j/ν², trajanje ∼ν³/R_j², cijena energije ∼ν⁴/R_j (sumabilno) može imati L porast ~1 po rekordu, ne <.5. To je samo skalarni kompatibilni račun, nije 3DNS rješenje i ne tvrdi se realizabilnost. NS skaliranje u_λ=λu(λx,λ²t) daje E_λ=λ⁻¹E, Z_λ=λZ, kontinuirani L_λ=L+log₂λ, cijena Q skalira λ za dyadičnu translaciju izvan niskog reza. Stoga jednostavno skaliranje ili apsorpcija pozitivnih cijena ne daje nezavisnu gornju ogradu. Potrebna je usmjerena, potpisana kompenzacija na pravim rekordnim blokovima. Nova precizna, ali OPEN meta je Q(t_J)≤C(log(2+J))² za istu F bez kružnog pretpostavljanja regularnosti ili korištenja iste enstrofične cijene dvaput.

## E. Falsifikacije preširokih ograda (CORE/GENESIS/NEMESIS PASS – ograda FAIL)
1. Za svaki konačni N konstruiši solenoidne Schwartz Fourier pakete s disjunktnim uskim prstenovima [k_j,1.05k_j], k_j=16^j k₀, j=1..N; realnost npr. i(k×e) puta realni radijalni glatki bump i normalizirajući faktor. Odaberi početne Z_j=256^j. Na toplinskoj evoluciji t_j=1/(νk_j²), udio j-te ljuske dominira: niži ukupni udio prema j ≤e^2.205/(256−1)<.036, viši ≤ e^2.205∑_{r≥1}256^r exp(−2·256^r)<e^2.205 (256e^−512)/(1−256e^−512). Stoga p_j>15/16 na t_j. Ljuske su u različitim fiksnim pojasevima. Kronološki t_N<...<t_1, N−1 odvojeni obrnuti prijelazi, Hellinger duljina ≥(N−1)√c_{1/16}. Za svako konačno N, množenje inicijalnog polja s malim ε daje stvarnu glatku NS putanju; u/ε konvergira u H^s Stokesu na fiksnom konačnom vremenu, s>4, po mild maloj amplitudi, pa strogi endpoint predznaci i odvojenost opstaju. E₀ prije skaliranja ≤N/k₀², nakon ε² proizvoljno mali. Energetski sat za odvojeni blok može biti proizvoljno mali, pa Q≥c/(ε² ΔE_heat+o(ε²)) proizvoljno velik čak uz jedan obrat. Ovo ruši svaku uniformnu gornju ogradu same duljine ili Q iz samo E≤E* (čak gornjeg Z₀) za SVE glatke povijesti. Smjer toplinskog prometa je iz finog u krupno uz opadanje ukupne enstrofije: ne ruši mogućnost specifične gornje ograde na singularnim RASTUĆIM rekordima, niti tvrdi beskonačan niz u jednoj takvoj toplinskoj putanji.
2. Fizički primjer rasta L uz pad Z. Na periodičnom 2D solenoidalnom predlošku utjelovljenom u 3D, ζ vorticitet u modovima ±k₁=(±1,0,0), ±k₂=(0,±3,0), ±k₃=±(−1,−3,0), realni koeficijenti A. u=∇⊥Δ⁻¹ζ. Za k₁, nelinearni ζ_t=−(3/9−3/10)A²=−A²/30. Ukupni nelinearni Z'=0 zbog 2D, donji pojas gubi A³/15. Uz k₀=1.1, b=(0,2,2), Z=3A², Cov(b,|k|²)=34/9. Zato L′=2A/45−68ν/9>0 za A>170ν, dok Z′=−40νA²<0. Za stvarni ℝ³ glatki konačnoenergetski primjer uzmi solenoidalnu lokalizaciju curl(χ(x/R)W(x)) periodičnog vektorskog potencijala W glatkim pozitivnim Schwartz omotačem χ. Podijeli kvadratne integrale R³, granični envelope derivacijski članovi iščezavaju; glavni kvadratni i kubični momenti su periodički koeficijenti puta ∫χ² i ∫χ³. Fourier paketi se skupljaju oko modova udaljenih od dijadskih granica. Odaberi amplitudu A>170ν ∫χ²/∫χ³, a R dovoljno velik; strogi znakovi opstaju. To je valjani inicijalni hladni/transportni kontratest u ℝ³, nije dokaz dugotrajnog rasta. Ruši točkastu ogradu L′ samo pozitivnim Z′. Ne ruši kumulativnu record-conditioned ogradu s početnim C.
3. Ne-monoton Jensen višak pod čistom viskoznošću. Za kontinuirani Lc gap g=Lc−½log₂(Z/(E k₀²)), viskozni g′=ν/ln2 [E_p q−(E_p q⁻¹)^−1−Cov_p(ln q,q)], q=|k|². p koncentriran s ε mase na q=ε² i 1−ε na q=1 daje E q−harmonic≈1, Cov≈2ε ln(1/ε)→0; g′>0 iako Lc′≤0. Uske glatke Fourierove ljuske čuvaju strogi znak; nema univerzalnog monotonog Jensen-gap budžeta.

## F. Matema­tičko-fizikalna interpretacija
Ni tlak ni viskoznost ne djeluju izvan cijelog polja. Nužan je isti vremenski preklop sve finijih skala, stvarne proizvodnje, promjene geometrije i povrata. Dokazali smo da singularni niz zahtijeva ne samo pomicanje prosjeka skale već stvarno napuštanje svake konačne frekvencijske regije, beskonačnu normaliziranu duljinu, i (log J)²-superdivergentnu akciju na energetskom satu. Točno definiran najmanji otvoreni most: gornja ograda za tu akciju na rastućim rekordima, ili nezavisni deficit signed L′ integrala. Nijedna nije zatvorena. GLOBAL REGULARITY OPEN, ¾D₃ netaknuto.

## G. NOVI puni fizički kvadrat NEMESIS — potpisani viskozni križni član (PASS identitet, OPEN ograda)
Ovo je izravno u istom F iz energetskog sata, ne nova metrika. Neka μ=D/Z=∫|k|² p(k)dk, A_b=D_t w_b=N_b+νΔw_b, N_b=P_b(Sω)+[u·∇,P_b]ω. N'_{m scalar}=Σ_b⟨w_b,N_b⟩=Z′+2νD, α_N=N'_{m scalar}/(2Z). Definiraj normalizirane tangente
Ñ_b=(N_b−α_N w_b)/√(2Z), Ṽ_b=ν(Δw_b+μ w_b)/√(2Z).
Tada F=Σ||Ñ_b+Ṽ_b||². A_N=Σ||Ñ_b||², A_ν=Σ||Ṽ_b||²=ν² Var_p(|k|²). NIJE dopušteno zamijeniti puni kvadrat pukim zbrojem A_N+A_ν.
Definiraj potpisani deformacijsko-transportni član
C_adv=(1/(2Z))Σ_b⟨u·∇w_b,−Δw_b⟩=(1/(2Z))Σ_{b,i,j}∫(∂_iu_j)(∂_jw_b·∂_iw_b).
Neka N_E=N_b−u·∇w_b, C_E=(1/(2Z))Σ_b(⟨N_E,−Δw_b⟩−μ⟨N_E,w_b⟩). Iz derivacije μ dobivamo μ′=2C_E−2ν Var_p(|k|²). U križnom članu ⟨w_b,Δw_b+μ w_b⟩ se zbrojeno poništava, a transport je ortogonalan w_b globalno; zato 2Σ⟨Ñ_b,Ṽ_b⟩=−2ν(C_E+C_adv). Egzaktno:
**F+A_ν+νμ′+2ν C_adv=A_N.**
Na energetskom satu, ∫(F+A_ν)/(2νZ)+½∫μ′/Z+∫C_adv/Z=∫A_N/(2νZ). ½∫μ′/Z=[μ/(2Z)]_a^b +½∫ μZ′/Z² ostaje potpisano. Nema dodatnog knjiženja A_ν, C_adv ili energetskog sata kao novih izvora; ovo je rekonstrukcija istoga F. Puni nonlinear N_b i njegova interakcija s viskoznošću ostaju, a Hessian tlaka određuje materijalni razvoj S. Ne postoji univerzalni znak C_adv; bez nezavisne gornje ograde za A_N−2ν C_adv na istim rastućim blokovima nijedna tražena kontradikcija nije zaključena. Na Galerkin putanji identitet također vrijedi za stvarni N_b iz stvarnog RHS i punih materijalnih produkata; neprojektirani kontinuirani N_b razlikuje se za eksplicitni rezidual. To je konkretna nova fizikalna meta, ne pretpostavljen odgovor.

## H. Kontinuirana varijanca na energetskom satu — neovisna alternativa (PASS)
NEMESIS dodatno nalazi kontrolu varijance i između prvih hitova. Ovo je ALTERNATIVNI dokaz nužnosti, ne zbrajamo ga s B kao novu disipaciju. Iz Z′+2νD=P i Youngove procjene P≤νD+Cν⁻³Z³ slijedi Z′+νD≤Cν⁻³Z³; integrirano na record I_j s Z≤2R_j i pozitivnom neto razlikom, ∫D≤Cν⁻⁴R_j²∫Z. Zbog E_p4^b≤1+4D/(k₀²Z), Markov i geometrijski rep daju Var(b)≤C[1+log²(e+D/(k₀²Z))]. Funkcija log²(e+x) je konkavna za x≥0; Jensen po ISTOM energetskom satu d𝔈 daje ∫_{I_j}Var(b)d𝔈 ≤C(1+j)² Δ𝔈_j (konstante ovise o ν,k₀,Z₀). Bez pretpostavke da D nema kratke špice.
L′=2⟨(b−L)√p,∂ₜ√p⟩ pa |L′|²≤4 Var(b) F. Stoga (ΔL)²≤4(Q_blok=∫F/(2νZ)dt)(∫Var(b)d𝔈). Na cijelom nizu: ∫Var d𝔈=o(J²) prema dominiranoj konvergenciji (konačan energetski sat), ΔL≥J/2−C, pa Q→∞. Jače: first-hit D ograda daje na t_j i GORNJI L(t_j)≤½log₂(∑p_b4^b)≤j+C. Odaberi j′=4j+C₁, tada L(t_j′)−L(t_j)≥c j za kasne j, a ∫_{t_j}^{t_j′}Var d𝔈≤C(1+j′)² Δ𝔈. Stoga Q_blok≥c′/Δ𝔈 na tim disjunktnim geometrijskim rekordnim blokovima. Isti zadnji-half argument B daje Q(t_J)/(log(2+J))²→∞. Dva neovisna puta do iste nužnosti, NE dva troška. Pravi otvoreni cilj ostaje neovisna gornja ograda.
