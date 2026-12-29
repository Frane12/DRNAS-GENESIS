# DRNAS — čisti lokalni uvjeti potencijalnog blowupa i stvarna reakcija
29.12.2026. **Egzaktne kontinuumske leme i periodički svjedok; adversarijalni Fourier-Galerkinov test; globalna regularnost ℝ³ OTVORENA.**

## 1. Što se ovdje smatra singularnošću

Za glatko solenoidalno u₀, konačnoenergetsko na R³, ν>0, bez vanjske sile, razmatra se maksimalna glatka putanja originalnog NS. Singularnost bi značila prvo konačno vrijeme T* bez glatkog nastavka, uz punu jednadžbu i energetsku bilancu na svim glatkim prefiksima. Standardni H¹ kriterij zahtijeva neograničen Z=||∇u||²; skalarna divergencija, numerički kvar ili nestajanje normalizatora ne predstavljaju takav svjedok. Periodički test je zaseban slučaj. Konačan Galerkinov sustav sam po sebi ne može pokazati kontinuumsku singularnost.

Pišemo Y=Z'/2, q̄=−Y/Z, c=Z'/Z³ kad Z>0. Egzaktno
(1/Z²)'=−2c,
c'=−2(q̄'+4 q̄²)/Z².
Na potpuno udvostručenoj etapi Z_{j+1}=2Z_j vrijedi ∫c dt=3/(8 Z_j²), bez nametnutog predznaka u međuvremenu. Ako c(0)>0 i zamrznemo ga, usporedna skalarna ODE predviđa T_c=Z₀/(2Z'(0)). Ako je c' također pozitivan, početna dinamika čak pojačava normalizirani kubni rast. Ni jedno ni drugo samo ne dokazuje da se stvarna povijest može održati. U nastavku tu nužnu razlikovnu informaciju tražimo iz punog operatora.

## 2. Tri stvarna prostorna gradijenta i potpuni povrat

L=−Δ, N(u)=−Π[(u·∇)u], A=νL+ΠS(u)Π, K=Π[(u·∇)+Ω(u)]Π. Na solenoidalnom prostoru A je samoadjungiran, K antisimetričan. Za h_i=∂ᵢu slijedi iz pune diferencirane NS h_i'=−(A+K)h_i. Egzaktno za sirovu Gramovu matricu B_{ij}=⟨h_i,h_j⟩:

B'_{ij}=−2⟨h_i,A h_j⟩.

Za normaliziranu gustoću stanja G=Σ h_i⊗h_i/Z, Tr G=1, rank G≤3, dodatno vrijedi
G'=−AG−GA−[K,G]+2q̄G, q̄=Tr(GA),
q̄'=Tr[G(A'−[A,K])]−2(Tr(G A²)−q̄²),
A'=ΠS(N(u)−νLu)Π.

Dokaz zadnje formule: derivirati Tr(GA), koristiti cikličnost na glatkim konačnorankovnim faktorima. Var_G(A)=Tr(GA²)−q̄²≥0. Nijedan od ostalih potpisanih članova nema pretpostavljeni predznak. Puni tlak je u N i Π. Komutator [A,K] je samoadjungiran. To je fizički zakon promjene stvarne stope rasta: sama varijanca vuče q̄ prema negativnijem (povećava potencijalni rast), a promjene operatora i rotacijsko-transportni komutator mogu ga nadjačati. Na nuli Z=0 koristi se nenormalizirana B; ne dijeli se s nulom.

Ako λ₁≤λ₂≤λ₃ označavaju prva tri varijacijska spektralna nivoa A, a β₁≥β₂≥β₃≥0, Σβ=1 nenulti ili nulti svojstveni udjeli B/Z, onda
q̄≥Σ β_i λ_i,
d=q̄−λ₁≥β₂(λ₂−λ₁)+β₃(λ₃−λ₁).
Dokaz: dijagonalizirati G, primijeniti Ky Fanovu varijacijsku nejednakost na svaku početnu ortonormiranu skupinu i Abelov zbroj. Na R³ koristi se min-max i varijacijski nivoi, čak i kad je rub esencijalnog spektra; ne pretpostavljamo postojanje tri izolirane svojstvene funkcije. Ako β_i nestaje, ne izvoditi zaključak o 2D režimu bez dodatnog dokaza; na R³ egzaktna prostorna invarijantnost duž jedne nenulte osi i L² bi dala nulto polje.

Rank-jaz je samo donja ograda stvarnog d; nije dodatna disipacijska rezerva. Može biti vrlo malen i uz značajna tri gradijenta kada su λ_i blizu. Stvarni gubitak usklađenosti može biti mnogo veći; treba pratiti Tr(GP) za spektralne projektore P i njihov puni razvoj. Ne namećemo dekorelaciju ili jednostavan eigenvalue gap.

## 3. Čisto analitički globalno glatki kontratest lokalnih blowup uvjeta

Na 2π-periodičkom T³, volumenski srednji L², postavi
u₀=(a sin y − b sin z cos y, c₀ sin z,0), a=c₀=1, b=1/5, ν=1/50.

Cijelo stvarno rješenje se zatvara u u=(f(y,z,t),g(z,t),0), g=c₀ e^(−νt)sin z,
f_t+g f_y=ν(∂yy+∂zz)f.
Konvekcija je (g f_y,0,0), divergencija konvekcije nula, tlak može biti konstanta. Nema vanjske sile ni nametnutog vremena preokreta. Glatka linearna advekcija-difuzija s poznatim glatkim g daje globalno glatko referentno rješenje. Štoviše
Z_f'≤(||g_z||∞−2ν) Z_f,
Z_f(t)≤Z_f(0) exp[|c₀|(1−e^(−νt))/ν−2νt],
iz ∂z transportnog člana −∫ f_z g_z f_y i Poincaréa. To je izravna fizička ograda ukupne gradijentne regeneracije u ovom režimu.

Egzaktni početni izvodi (samo ortogonalnost trigonometrijskih modova):
Z=(a²+b²+c₀²)/2,
P=ab c₀/4, D=ν(a²/2+b²+c₀²/2),
Z'=ab c₀/2−ν(a²+2b²+c₀²),
P'=a²c₀²/4−νab c₀+b²c₀²/16,
D'=−ν²(a²+4b²+c₀²)+(3/2)νab c₀,
Z''=2(P'−D').
Za provjeru P' koristi P=−∫f_z g_z f_y i f_t=−νa sin y+(2νb−a c₀)sin z cos y−b c₀ sin²z sin y. Također D'=2ν⟨Lf,Lf_t⟩+2ν⟨Lg,Lg_t⟩.

Za fiksne racionalne konstante:
Z₀=51/50, Z'(0)=73/1250>0, Z''(0)=60841/125000,
c(0)=7300/132651>0, c'(0)=1012981/2255067>0.
Zamrznuti kubni model bi eksplodirao na T_c=1275/146≈8,7328767. Stvarni NS nije singularan ni tada ni kasnije. Time je egzaktno opovrgnuta dovoljnost obaju početnih uvjeta za blowup.

Ovo nije ograda samo jednog reduciranog modela: referentni podprostor je invarijantan pod **originalnim** punim NS operatorom. Referenca je posebna periodička geometrija, ne konačnoenergetski primjer na R³. Može se proširiti na otvorenu, stvarno 3D familiju na T³ (bez eksplicitnog numeričkog radijusa): za cijeli f u H^s, s≥5, Leibniz u linearnoj jednadžbi daje (||f||_{H^s}²)'≤(C_s |c₀|e^(−νt)−2ν)||f||_{H^s}². Svaki član s barem jednom derivacijom g ima najviše s derivacija f; advektivni član s nula derivacija g je antisimetričan. Stoga referenca teži nuli u H^s. Odaberi konačno T na kojem je u_ref(T) unutar standardne male H^s zone globalne regularnosti na mean-zero torusu. Stabilnost pune NS oko glatke referencije na [0,T] (lokalna H^s energijska procjena i bootstrap) osigurava egzistenciju do T za dovoljno male H^s promjene, a zatim mala H^s energetska ograda osigurava globalni nastavak. Kontinuitet c(0), c'(0) u H^s zadržava stroge pozitivne znakove. Dakle lokalni idealni kubni uvjeti mogu vrijediti i na otvorenoj familiji stvarnih potpuno trodimenzionalnih glatkih globalnih putanja. Ne daje se univerzalno pravilo za druga početna polja.

## 4. Namjerno nepovoljno polje iz punog 3D operatora

Reprodukcija uz NumPy, SciPy i susjedni systems_jet/jet.py:
  python search.py
  python exact_initial.py
  python probe.py
  python curvature.py

Prethodni severe.txt iz susjednog normalization_search, fiksirani U=1, Z=6, ν=.02, modovi |k|²≤12 uz isključen |k|²=6. Analitički gradijent početnog Y: Π[LN(u)+(u·∇)Lu−(∇u)ᵀLu−2νL²u]; oduzmi komponente normalne na U,Z ograničenja, retrakcijom vrati U,Z na zadane vrijednosti. 172 prihvaćenih koraka daju Y: .56380424005→1.98455974329. Nije dokazan globalni maksimum; pretraživanje je samo u t=0. Poslije nema forsiranja, reskaliranja, nametnutih preokreta ni resetiranja.

Neovisna **egzaktna** provjera u exact_initial.py za obližnji trigonometrijski polinom (zaokruživanje ulaznih koeficijenata na 10^-12 i egzaktna solenoidalna projekcija, 154 nenulta ulazna moda, 1140 nenultih N modova) koristi cjelobrojnu Fourierovu konvoluciju za kontinuumsku derivaciju t=0, bez Galerkinova odrezivanja N. Egzaktni racionalni brojevi u exact_initial.json daju Z'(0)>0 i c'(0)>0:
Z≈6.000000000003477, Z'≈3.96911948659, Z''≈11.13618045616, c≈.01837555317863, c'≈.01508900790157. To je egzaktan svjedok da se lokalni idealni uvjeti mogu ostvariti u punom periodičkom operatoru i za polje s više 3D modova. Nije svjedok singularnosti. Numerička uzastopna povijest u nastavku koristi originalni FP64 target.txt, ne tvrdi se da je identična kvantiziranom racionalnom polju, iako su njihovi početni brojevi vrlo bliski.

## 5. Što se stvarno dogodilo nakon t=0 (numerički, ne proof)

Puna dealiased mean-zero 3D Fourier-Galerkinova evolucija (T³, ν=.02, RK4). 5 osnovnih putanja u results.json (81 presjek po putanji, dio s tri Ritzova nivoa i rezidualima) i 3 deterministička ponavljanja/rezolucije u curvature.json (81 presjek po putanji, potpuna q̄' dekompozicija, odvojena H² kontrola).

| N, dt | Zmax (uzorkovan) | tmax | Z(2) |
| --- | ---: | ---: | ---: |
| 16, .005 | 8.18616558 | .725 | 4.65708247 |
| 16, .0025 | 8.18616556 | .725 | 4.65708246 |
| 24, .005 | 8.55511353 | .825 | 4.53081912 |
| 24, .0025 | 8.55511349 | .825 | 4.53081910 |
| 32, .005 | 8.68812429 | .850 | 4.52273972 |

Zamrznuti model pri stvarnom početnom c(0) predviđa singularno vrijeme .75583514. Na svim kontrolama c'(0)=+.015089..., na t=.025 c' je negativan (N24 -.002891574, dt/2 -.002891574, N32 -.002891502). Na N24 t=.75 Z≈8.5241, t=.825 maksimum, a na N32 maksimum oko .85. Dakle na ovim putanjama početna kubna akceleracija ne održava se. Ne tvrdi se da je na osnovi mreže dokazan kontinuumski obrat.

N24 eigen dijagnostika: na t=0 λ₁≈−3.348748, q̄≈−.330760, d≈3.017988, dok rank-gap≈.038244. Na .75 λ₁≈−3.884188 (nepovoljniji), q̄≈−.043518 i d≈3.840670; rank-gap≈.033492. Udio G u prva tri numerička eigensmjera pada sa .073703 na .026802. Na 1 q̄≈+.142106 i λ₁≈−3.795585. Brojni spektralni nivoi blizu donjeg ruba znače da sama trodimenzionalnost nije dovoljna za snažnu ogradu. Stvarni d je mnogo veći od rank-gap, što je jasno imenovan preostali sektor. Ritzove vrijednosti su FP64 za konačni Galerkinov prostor, nisu intervalski ni kontinuumski spektralni certifikat.

N24 na t=.825 puna q̄' bilanca: nonlinear strain +1.352858, viscous strain +.248166, transport +.267943, rotation +7.692795, −2 Var=-8.890337, zbroj +.671423. N32 na t=.85: zajednička povratna reakcija +11.289877, −2 Var=-10.662108, zbroj +.627770. Dobiveni predznak nije nametnut, rotacijsko-transportni komutator i A' su iz pune dinamike, ali veličine ovise o razlučivosti. Maksimalni numerički defekt egzaktnog q̄' identiteta <2.09e−14, h_t bilance <5.17e−15 na 243 presjeka.

**Prostorni gate FAIL:** N24 dt/2 usporedba H² na zajedničkim t prolazi 1e-6 (maks <9.76e-8). N24/32 zajednički spektralni H² rez na t=.25 je .0345863, .75 je .3778356, 2 je .7213313, daleko iznad 1e-6; zanemariti isključeni rep ne može popraviti ovaj fail. Na uzorkovanom maksimumu udio Z u rubu N24 je .10534, N32 .03139. Zato su kasni preokreti i mehanizam dijagnostika konačnih modela, ne certifikacija kontinuuuma. Granice egzaktne §3 i racionalnog lokalnog svjedoka §4 ne ovise o tim DNS gateovima.

## 6. Otvoreni prijelaz

U singularnom slučaju stvarni q̄=λ+d mora imati divergentan negativan potpisani integral, ne samo postojati povoljan početni smjer. Treba dokazati ili opovrgnuti sposobnost beskonačnog ponavljanja kroz rekordni niz iz egzaktnog G' i q̄', uz vremenski sat. Ne izvoditi univerzalnu ogradu iz numeričkog pada ili iz samog rank-jaza. ¾D₃ netaknuto. Globalna regularnost OTVORENA.
