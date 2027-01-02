# FIZIKA FIRST: Troosni oblik strain tenzora i kompatibilnost

Nastavak d6b9cf7962229072c7032a433a0451f49a248214 i priloženog
DRNAS_Kriticna_koncentracija(1).pdf (5 stranica). Z=∫|S|²;
S=sym∇u, Ω=skew∇u, S trace-free, H_p=∇²p.
Sve R³ tvrdnje za neforsirano nestlačivo glatko rješenje, ν>0,
na smooth prefixu, s potrebnom integrabilnošću. Nulto polje izostavljeno.
**PASS: novi oštriji troosni faktor; strogi kompatibilni GN razmak;
egzaktni potpisani izvodi H i η. FAIL: uniformni geometrijski gubitak
iz same rotacije oblika. OPEN: neovisna gornja ograda duž singularne putanje.**
¾D₃ netaknuto. Nema novog DNS pokusa u ovom analitičkom koraku.

## 1. Dvije potpuno različite vrste prostorne promjene u istom S

Za a=|S|, N=S/a na {a>0}, N:N=1, C=||S||₃²/Z,
P=Σ_i∫|∂_iS|², H_ij=∫∂_iS:∂_jS, χ=3(det H)^(1/3)/P.
H je Gram, ne H_p. Razdijeli bez dvostrukog obračuna:
  H = H_a + H_geom,
  (H_a)_ij=∫∂_i a ∂_j a,
  (H_geom)_ij=∫a² ∂_iN:∂_jN.
Jer ∂_iS=N∂_ia+a∂_iN i N:∂_iN=0.
Na skupu nula S, Sobolevove derivacije S i a nestaju a.e.; N ne mora biti
definiran. H_a,H_geom su PSD. Ovo nije samo promjena eigenvectora:
obuhvaća i promjenu relativnih eigenvalues, njihove degeneracije,
zakret cijelog tenzora, sve prostorne križne članove.

Za netrivijalno a∈H¹(R³), H_a je pozitivno definitan: u protivnom
∂_n a=0 za neki jedinični n, što je nespojivo sa a∈L² osim a=0.
H je tada također pozitivno definitan.

Neka K* označava najbolju skalarnu GN konstantu:
||f||₃ ≤ K*||f||₂^(1/2)||∇f||₂^(1/2).
Primijeni je samo na stvarni a(Lx), det L=1. Miminim tr(Lᵀ H_a L)
iz AM-GM je 3(det H_a)^(1/3), pa egzaktni jači faktor glasi
  C² Z ≤ K*⁴ 3(det H_a)^(1/3) = K*⁴ χ_a P,
  χ_a = 3(det H_a)^(1/3)/P ≤ χ.
Nije potrebno transformirati fizički velocity field ili tlak: ovo je
skalarna prostorna promjena varijabli isključivo u dokazu nejednakosti.
Nije tvrdnja da afinom transformacijom dobijemo novu NS putanju.

Piši G=H^(-1/2)H_geom H^(-1/2) (0⪯G<I).
  χ_a=χ[det(I−G)]^(1/3) ≤ χ(1−tr G/3).
To je egzaktni determinantni gubitak zbog unutarnje promjene oblika.
Čak i ako je izvorni H izotropan, H_a ne mora biti niti velik niti izotropan.
H_geom fizički NIJE nova disipacija, nego točno dio već sadržan u H.

Definiraj η=−3√6 ∫det S/∫a³, F=χ η_+² iz PDF-a.
Jači faktor F_a=χ_a η_+² ≤ F. B=K*^(-4), Γ*=54B.
Betchov i puna strain jednadžba daju
 Z′=4η(CZ)^(3/2)/(3√6)−2νP.
Neka w=ν√(C/Z), b=P/(C²Z)≥B/χ_a.
Izravno
 (log Z)′=(CM/ν²)[2ηw/(3√6)−bw²]
              ≤ (CM/ν²) F_a/Γ*, M=2νZ.
Ovo je jedna te ista optimizacija kao u PDF-u, samo pooštrena stvarnim
tenzorskim rastavom. Na svakom udvostručenju
∫ F_a C (−dE) ≥ Γ*ν² log 2.
I dalje vrijedi F_a C≤χ_a min{C,(27/2)C₂}, C₂=||(λ₂)_+||₃²/Z.

## 2. Strogi GN razmak iz same fizikalne kompatibilnosti

Dodatno pooštrenje, neovisno o prvome. Razmotrimo zatvoreni linearni
podprostor X svih realnih simetričnih traceless H¹ tenzora Q na R³
s double-div(Q)=Σ_ij ∂_i∂_j Q_ij=0 u distribucijama.
Pravi strain S pripada X: ∂_i∂_j S_ij=Δ div u=0.
Ovo je šira klasa od svih strainova, pa svaka ograda vrijedi za njih.
Definiraj
 K_dd = sup_{0≠Q∈X} ||Q||₃/(||Q||₂^(1/2)||∇Q||₂^(1/2)).
K_dd>0 (npr. stvarni strain kompaktnog solenoidalnog u);
K_dd≤K* preko Kato |∇|Q||≤|∇Q|.

**Teorem: K_dd<K*.**

Dokaz kontradikcijom. Ako K_dd=K*, postoji maksimizirajući niz Q_j∈X
normiran amplitudom i prostornom dilatacijom tako da
||Q_j||₂=||∇Q_j||₂=1 i ||Q_j||₃→K*.
Sve te simetrije, kao i translacije, čuvaju X.
Pokažimo kompaktnost, da se ne pozovemo na nepostojeći ekstremal.
Na disjunktnim jediničnim kubovima vrijedi lokalna interpolacija
∫_cube |Q_j|^(10/3) ≤ C ||Q_j||_{L²(cube)}^(4/3)
                              ||Q_j||_{H¹(cube)}².
Ako maksimalna lokalna L² norma ide u nulu, sumiranje daje
||Q_j||_{10/3}→0; interpolacija s L² tada daje ||Q_j||₃→0, kontradikcija.
Zato translacija nekog kuba i Rellichov lokalni teorem daju podniz
Q_j⇀Q u H¹, lokalno jako L², gotovo svuda, s Q≠0; Q∈X.
Piši A=||Q||₂²∈(0,1], D=||∇Q||₂²∈(0,1].
Hilbertovo razdvajanje normi daje za ostatak 1−A i 1−D.
Brezis–Liebovo razdvajanje L³ (vrijedi i za euklidsku matricnu normu)
i skalarnu GN/Kato za oba dijela daje
  1 ≤ (AD)^(3/4)+[(1−A)(1−D)]^(3/4)
    ≤ sqrt([A^(3/2)+(1−A)^(3/2)] [D^(3/2)+(1−D)^(3/2)]) ≤1.
Prva i zadnja nejednakost moraju biti jednakost. Budući A>0,D>0,
stroga konveksnost x^(3/2) isključuje parcijalno razdvajanje:
A=D=1. Snažna H¹ konvergencija, Q je ekstremal za punu skalarnu/Kato
ogradu, ne samo proizvoljni slabi limit.

Neka f=|Q|. GN lanac s jednakostima prisiljava ||∇f||₂=||∇Q||₂=1,
f je nenegativni skalarni optimizator s ||f||₂=1. Euler–Lagrange
(pri maksimiziranju ∫f³ uz obje normirane norme, odnosno derivacija
homogenog GN omjera) daje −Δf+f=(2/∫f³) f². Inverz
(−Δ+1)^(-1) ima strogo pozitivan kernel, f nije nula; eliptička
regularnost i maksimum daju f>0 na cijelom R³.
Jednakost Kato daje ∇(Q/f)=0, jer
 |∇Q|²−|∇f|²=f² |∇(Q/f)|² a.e.
Na povezanoj R³ Q=f N₀ s fiksnom nenultom simetričnom traceless
matricom N₀, |N₀|=1.
Ali double-div Q=0 nalaže N₀:∇²f=0,
tj. (kᵀN₀k) fhat(k)=0 a.e. Nenulti kvadratni polinom ima nulti
skup Lebesgueove mjere nula. Budući fhat∈L², mora biti f=0,
kontradikcija. Dakle K_dd<K*, strogo, bez numeričke optimizacije. QED.

Veličina tog razmaka zasad nije certificirana. Ovo nije dokaz
uniformne vrijednosti H_geom/P>c; sekcija 4 daje kontratest toj tvrdnji.

## 3. Zajednički jači prag

B_dd = K_dd^(-4)>B; θ_dd = B/B_dd = (K_dd/K*)⁴<1.
Na istoj stvarnoj putanji poznate su obje donje ograde:
 b=P/(C²Z) ≥ max{B/χ_a, B_dd}.
Stoga definiraj
 F_joint = η_+² min{χ_a, θ_dd},
 F_exact = η_+² B/b = η_+² B C² Z/P.
Vrijedi F_exact≤F_joint≤F_a≤F.
Potpisana optimizacija daje
 (log Z)′ ≤ (CM/ν²)(F_exact/Γ*) ≤ (CM/ν²)(F_joint/Γ*).
Biraj jednu, ne zbrajaj zajedno. F_exact mjeri stvarnu geometrijsku
i interpolacijsku efikasnost, ne stvarni iznos energije.

PDF je pokazao x=rZ/ν⁴≥L*=1728B³ na hipotetskoj singularnoj evoluciji,
r=E−E*, s=log(r₀/r), y=rC/ν².
S novom kompatibilnom ogradom b≥B_dd istim izvodom pojačava se
x≥1728B_dd³. Isto preračunavanje log Z(s)−log Z(0)
=s+log[x(s)/x(0)] daje
 liminf_{s→∞} (1/s) ∫₀ˢ F_exact y dσ ≥ Γ*,
a posljedično i za F_joint. Ekvivalentno uz H_dd faktor
 F_dd=η_+² min{1,χ_a/θ_dd} ≤η_+²≤1,
 liminf_{s→∞}(1/s)∫₀ˢ F_dd y dσ ≥ Γ_dd=54B_dd>Γ*.
Ova forma je F_joint/θ_dd (jer F_joint=θ_dd F_dd); ista nejednakost,
ne dva neovisna računa energije.
Dakle gornja granica limsup y≤Γ* već bi bila dovoljna
za regularni nastavak, uz već dokazani strogi razmak.
Ali univerzalna a priori ograda od pune evolucije nedostaje i dalje.

## 4. NEMESIS: zašto se ne smije odvojiti geometriju od η

Jednostavni fizički dopušten početni kontratest samoj univerzalnoj
donjoj ogradi tr G≥c>0. Uzmi periodički zero-mean shear
 v(x)=e₂ sin x₁. S je scalar cos x₁ puta fiksna rank-two traceless
matrica. H_geom=0 a.e., H_a=H, ali χ=0 i det S=0.
Nije konačno-energetski R³ primjer dok nije lokaliziran.

Lokaliziraj v_R=curl(χ_R V), gdje curl V=v, V periodički glatki,
χ_R=χ(x/R) nenegativna glatka kompaktna maska.
S_R=χ_R S+O(R^-1), ∇S_R=χ_R∇S+O(R^-1)
uniformno na osloncu volumena O(R³). H/P na vodećem redu ranga jedan.
Kato defect tr H_geom/P→0: na {|χ_R cos x₁|>δ} smjer S_R
konvergira uniformno prema fiksnoj liniji i projekcija ∂S_R ortogonalno
toj liniji je o(1); komplement kontroliraj ograničenim |∇S_R|².
Najprije R→∞, zatim δ↓0; prosječenje spore maske × periodičke faze
daje nulti doprinos komplementa osim χ=0, gdje vodeći gradijent nestaje.
Ovo je jednako dominated convergence za reskaliranu sporobrzu fazu.
Sada složi tri međusobno udaljena (disjunktna oslonca) rotirana primjerka,
čije osi varijacije su x₁,x₂,x₃; uz jednake maske i amplitude
H_R/P_R→I/3, H_a,R/P_R→I/3.
Stoga χ→1, χ_a→1 i tr G→0. Svaki je stvarno kompaktno glatko
solenoidalno početno polje pune NS u R³, bez eksterne sile.
U isto vrijeme η→0 jer vodeći shear S ima det S=0, a ∫|S_R|³~cR³.
Nismo konstruirali singularni niz na jednoj evoluciji, niti primjer
koji održava η visokim dok su χ i χ_a visoki. Kontratest pokazuje zašto
se same prostorne ravnoteže i rotacije ne smiju uzeti kao dovoljan
univerzalni deficit. Kompatibilni GN razmak iz §2 ostaje valjan.

## 5. Egzaktni dinamicki izvodi H, η i F

B_s=−S²−Ω²−H_p, (D_t−νΔ)S=B_s.
D_t∂_iS=∂_iB_s+νΔ∂_iS−Σ_k(∂_i u_k)∂_kS.
Za cijelu R³ i nestajući globalni transport
H′_ij=∫[(∂_iB_s):∂_jS+∂_iS:(∂_jB_s)]
     −∫Σ_k[(∂_i u_k)(∂_kS:∂_jS)+(∂_j u_k)(∂_iS:∂_kS)]
     −2ν∫Σ_k(∂_k∂_iS):(∂_k∂_jS).
Ovdje pressure Hessian ulazi s punim prostornim gradijentom,
a komutator transporta nije izostavljen. P′=tr H′.
χ′=χ[(1/3)tr(H^-1 H′)−P′/P], bez eigenvector derivacija.

Za J=∫det S=(1/3)∫tr S³, I₃=∫a³:
 J′=∫S²:B_s−2ν∫Σ_k tr[S(∂_kS)²].
 I₃′=3∫a S:B_s−3ν∫a(|∇S|²+|∇a|²).
 η′=−3√6 J′/I₃−η I₃′/I₃.
 F′=χ′η_+²+2χη_+η′; formula vrijedi i pri η=0.
Tlak se globalno poništava u `∫S:H_p` (energetski strain trace),
ali ne pretpostavljamo poništenje u višim trenucima H′ ili J′.

Za amplitude blizu nula računaj a_ε=√(a²+ε²)−ε. Za fiksni ε>0
 (D_t−νΔ)a_ε = (S:B_s)/√(a²+ε²)
                −ν(|∇S|²−|∇a_ε|²)/√(a²+ε²) = b_ε.
Sada regularizirani H_a,ε ima točno isti oblik H′ gore s a_ε,
b_ε umjesto S,B_s te skalarnim produktima.
H_a,ε→H_a po dominated convergence u H¹; a to ne dokazuje automatski
konvergenciju klasičnih derivacija H_a,ε′ kroz nule. Za takav
limiting rate treba kontrolirati odgovarajuću vremensku regularnost,
inače zadržati regularizirane bilance. Nema umjetnih vlastitih smjerova.

## 6. Sljedeća provjera

Na istom K5 opt09 zbrojiti H, H_a, H_geom, χ, χ_a, η,F,F_a,F_exact
u istim native čvorovima i spatial/time refinements. Tek onda mjeriti
koliko promjena oblika zaista spušta ∫F C(−dE). H_a,H_geom računati
a.e. uz kontrolu malih |S|, provjeriti PSD i zatvaranje H.
Za već poznati PDF trend 14,11%→4,40% utvrditi koliki dio dolazi
iz pada η, χ i dodatne χ_a, te stvarnog omjera C²Z/P.
Puni H′ i J′ potpisani pressure/rotation/transport/visc dijelovi,
padded full RHS protiv Galerkin projekcije. Ne primjenjivati R³ konstantu
na prostorne prosjeke torusa ni afinu transformaciju na periodičku
kutiju kao da je R³.

Najvažnije: ovo je dodatni fizički kompatibilni gubitak u GEOMETRIJSKOJ
GORNJOJ OGRADI, ne dokaz da isti fluid ne može obnoviti povoljnu
geometriju beskonačno puta. Upravo kumulativna ograda
∫ F_exact y ds ostaje OPEN. GLOBAL REGULARITY OPEN.
