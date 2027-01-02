# FIZIKA FIRST: R³ kritični ekstremal - kompatibilnost i isključene klase

Nastavak fba502abda1642f076d6bf4757717b72380ee8ec.
Nije dokaz nepostojanja svih ekstremala. Dokazuje se dodatna nužnost
i isključenje konkretnih klasa. GLOBAL REGULARITY OPEN, ¾D₃ netaknuto.
Ovo je statički limit uvjetovan kritičnim energetskim stropom iz
prethodnog rada, NE stacionarno rješenje stvarne NS evolucije.

## 1. Hipotetska kritična konfiguracija

Q∈X∩Y, realna simetrična traceless matrica na R³:
X: div div Q=0;
Y: Fourierov podprostor stvarnih nestlačivih strainova,
 Qhat(k)=sym(i k⊗vhat(k)), vhat⊥k, k≠0.
||Q||₂=||∇Q||₂=1, ||Q||₃=K_dd.
a=|Q|, I₃=∫a³>0, c=2/I₃.
η=1 nalaže a.e. eigenvalues (−2a/√6,a/√6,a/√6).
Q²=(a²/3)I−(a/√6)Q, F=aQ=−√6 dev(Q²).
Euler–Lagrange u širem X:
  (1−Δ)Q=c Π_X F.
Π_X je ortogonalni Fourier projektor na X, simbol za traceless F:
  Π_X(k)Fhat=Fhat−(3/2)(nᵀFhat n)(n⊗n−I/3), n=k/|k|.
Zbog Q∈Y vrijedi Π_TT(k)Fhat=0, s TT ortogonalnim komplementom
Y u X. To je nužno, ne proizvoljno nametnuta jednadžba.

## 2. PASS: rekonstruirani velocity ima konačnu kinetičku energiju

Prethodni limit nije odmah jamčio L² normu v. Ali sada F=aQ∈L¹
(jer a²∈L¹), pa Fhat omeđen i kontinuiran.
Iz Euler–Lagrangea:
 Qhat(k)=c(1+|k|²)^-1 Π_X(k)Fhat(k),
dakle Qhat omeđen i na malim k, a uniformna veličina projektora ≤1.
S obzirom na Y, rekonstruiraj
  vhat(k)=−2i Qhat(k) k/|k|² .
k·vhat=0, sym(i k⊗vhat)=Qhat. Pri |k|≤1,
 |vhat|≤const/|k|, što je kvadratno integrabilno u 3D.
Pri |k|≥1, ||vhat||₂≤2||Qhat||₂.
Zato v∈H², u stvari glatka kako slijedi ispod, E(v)<∞.
Ovo je stvarno dopušteno početno polje pune NS (nije dokaz da
zadovoljava stacionarnu NS ili da je singularno).

Prethodni dokaz Π_TT Fhat=0 i kontinuitet Fhat pri nuli daju
 ∫F=0 i ∫Q²=I_mat/3 (||Q||₂²=1).
Stoga dodatno Qhat(k)→0 pri k→0.
Ne tvrdimo bez daljnjeg da Q∈L¹ ili da |x|F∈L¹.
Uz eksplicitni simbol Y, div Π_Y F=P_σ div F; Π_X F=Π_Y F
na ovoj kritičnoj konfiguraciji. Stoga, s punim Leray operatorom,
  (−Δ)(1−Δ)v = 2c√6 P_σ div(Q²),
  div v=0, Q=sym∇v.
To je točna nelinearna stacionarna JEDNADŽBA EKSTREMALA četvrtog
reda, nije stacionarni Navier–Stokes. Gradient trace dijela
Q² nestaje pod Lerayem. Uparivanje s v vraća GN normiranje:
||∇v||₂²+||Δv||₂²=−2c√6∫tr Q³=2cI₃=4.
Nije nezavisna kontradikcija.

## 3. PASS: glatkoća i analitičnost ekstremala

Polinomna relacija F=−√6 dev(Q²) iz η=1 ključna je:
Q∈H¹ ⇒ Q∈L⁴, F∈L², (1−Δ)^−1Π_X mapira L² u H².
H² je algebra na R³, pa Q²∈H² ⇒ Q∈H⁴. Iteracija daje H^m
za svaki m. Iz rekonstruiranog v, također v∈H^m za svaki m.
Posebno Q,v su glatki, omeđeni te teže nuli uniformno na beskonačnosti
(kontinuiranost + L²).

Ukloni Fourierov nazivnik iz Π_X množenjem Δ². Egzaktno lokalno:
 Δ²(1−Δ)Q_ij = c [Δ² F_ij
       −(3/2)(∂_i∂_j−δ_ij Δ/3) Σ_kl ∂_k∂_l F_kl].
Provjera simbola: |k|⁴Π_X Fhat
= |k|⁴Fhat−(3/2)(k_i k_j−δ_ij|k|²/3) k_k k_l Fhat_kl.
S F polinomom u Q ovo je analitički semilinearni elliptic system
šestog reda, diagonalna principal part −Δ³, desna strana najviše
četvrtog reda. Standardni unutarnji analytic elliptic regularity
za glatke rješenja analitičkih elliptic sustava (Morrey,
Multiple Integrals in the Calculus of Variations, §6.7,
https://www.math.sci.hokudai.ac.jp/~jimbo/morrey.pdf#page=139)
daje da je Q real analytic na R³. Principijelni simbol je invertibilan
za svaki realni k≠0; linearizacija RHS nema derivacija šestog reda.
Ovo primjenjuje teorem na lokalni polynomialni sustav, NE na
nesmooth funkciju |Q| oko nula.

Q se ne može poništiti na otvorenom skupu, jer bi analytic unique
continuation dao Q≡0. Dakle nijedan kompaktno poduprt kandidat
ne može biti taj ekstremal. Kod nule Q(x₀)=0 prvi nenulti homogen
Taylorov član ima parni red: za smjer gdje član nije nula, neparni
red bi dao ± isti nenulti tenzor u konusu maksimalnog negativnog
determinanta, što je nemoguće. Posebno ∇Q(x₀)=0.
Ovo nije dokaz da Q nema nula.

## 4. PASS: linearna fizikalna kompatibilnost zabranjuje fiksnu os

Za svaki jedinični e,
 Q_ee(x) = ∂_e(v·e)(x). Budući v→0 u oba smjera duž svake cijele linije,
 Q_ee ako nije identički nula duž te linije MORA uzeti oba predznaka
(inače je v·e monotona funkcija s oba kraja nula).
Za Q=a/√6 (I−3n⊗n), na dijelu a>0 to znači da se (n·e)²
mora na takvoj liniji naći i ispod i iznad 1/3.
Za gotovo svaki e, Q_ee nije identički nula u R³: izaberi točku
s Q≠0, a skup e s eᵀQ(x₀)e=0 ima sfernu mjeru nula.
Analitičnost daje mjeru nula skupa nula netrivijalnog Q_ee u R³,
pa gotovo svaka paralelna linija za takav e ima nenulti Q_ee i oba znaka.
Ne tvrdi se da prelazak praga ne može proći kroz nulu a.

Jače: nijedan fiksni e ne može biti eigenvector Q na bilo kojem
nenultom otvorenom komadu prostora.
Pretpostavi suprotno. Na podotvorenom skupu bez nula eigenvalue e
je ili pozitivni dvostruki ili negativni kompresivni.
Analitičke relacije
 (I−e⊗e)Qe=0
i, u prvom slučaju, 6(Q_ee)²=a², odnosno u drugom
 6(Q_ee)²=4a²,
vrijede globalno po analytic identity theorem (sve su polynomialne
relacije u Q). Zbog uniaxial konačnog spektra, prva varijanta
znači da globalno Q_ee=a/√6≥0, druga da Q_ee=−2a/√6≤0
na svim nenultim točkama. Linearni line-sign kriterij tada daje
Q_ee=0 posvuda; iz polinomne jednakosti a=0, kontradikcija.
Nisu birani pojedinačni eigenvectori unutar degenerirane ravnine.
Posebno isključujemo:
• fiksnu dominantnu kompresivnu os na bilo kojem otvorenom krugu;
• dominantnu os ograničenu na jednu fiksnu ravninu na otvorenom
  području (normalan e bi bio fiksni pozitivni eigenvector);
• konačan skup mogućih kompresivnih smjerova na otvorenom području
  (jednostruki kompresivni spektralni projektor je kontinuiran bez nula,
  pa bi lokalno bio konstantan).

## 5. PASS: radialna konfiguracija također ne prolazi

Ako Q ima sfernu equivariance pod svim rotacijama oko jedne točke,
npr. Q(x)=f(|x|)(I−3xhat⊗xhat), tada rekonstruirani v iz §2
ima istu equivariance. To slijedi iz Fourier formule
i jedinstvenosti L² velocityja za isti solenoidalni S.
Stoga v=V(r)xhat. Div v=0 nalaže (r²V)'=0 za r>0.
V=k/r² nije ni lokalno L² pri r=0 osim k=0, a v je i glatka.
Zato Q≡0. Ovaj argument vrijedi za sferno equivariantnu stvarnu
konfiguraciju, ne samo kada n(x) ima radijalni izgled ali a nije
radijalno; tu drugu klasu ne isključujemo bez dodatnog izvoda.

## 6. Preostala meta

Potpuno trodimenzionalna, near-rank-one director geometrija može
u načelu mijenjati smjer bez protivljenja gore izvedenim lokalnim
i globalnim sign uvjetima. Još nismo dokazali nepostojanje analitičkog
ekstremala sa svim svojstvima §§1–3. Obavezno razlikovati:
• PASS: navedena restrikcija i zatvorene podklase.
• OPEN: potpuno zakretna konfiguracija i stvarna gornja ograda y(t).
Sljedeći napad: koristiti polynomialnu jednadžbu ekstremala,
Saint–Venantovu kompatibilnost Q i TT(Q²)=0 zajedno.
Identificirati eventualno direktan integralni test koji prisiljava
fiksnu os, determinantni deficit ili nemogućnost cijele zatvorene
orientacijske konfiguracije. Nijedan od tih zaključaka nije
pretpostavljen ovdje. Pri numeričkom testu ne proglašavati
nepostojanje na R³ iz konačne periodičke mreže.
