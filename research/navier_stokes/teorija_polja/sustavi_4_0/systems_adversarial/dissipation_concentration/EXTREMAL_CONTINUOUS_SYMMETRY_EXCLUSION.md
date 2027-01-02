# FIZIKA FIRST: isključenje kontinuiranih prostornih simetrija ekstremala

Analitički nastavak 8b5c1b1e8e9aefb6c63bc3c20e6ab88e56f8d24a.
Kritični kandidat v∈H^m(R³) za svaki m, real analytic, div v=0,
v i ∇v uniformno opadaju prema nuli pri |x|→∞. Q=sym∇v.
Q je a.e. u zatvorenom jednostranom konusu
 K={R diag(−2a,a,a) Rᵀ : a≥0, R∈SO(3)}.
Glatkoća i zatvorenost konusa daju taj uvjet svugdje.
U ovom radu a je pozitivna dvostruka eigenvalue (=|Q|/√6),
ne prethodna oznaka za |Q|.
**PASS:** nijedan takav netrivijalni kandidat nema kontinuiranu
rotacijsku, translacijsku ili vijčanu prostornu simetriju.
**OPEN:** potpuno asimetričan kandidat, univerzalni energetски strop.
¾D₃ netaknuto; nije vremenski DNS pokus niti dokaz globalne regularnosti.

## 1. Sferna bilanca bez ikakve pretpostavke simetrije

Fiksiraj proizvoljan centar c∈R³, r>0, e∈S².
Piši v_r(r,e)=e·v(c+re). Po divergencijskom teoremu
  ∫_{S²} v_r(r,e) dΩ=0
za svaki r>0. Deriviramo po r uz fiksni e i dobivamo egzaktno
  ∫_{S²} Q_rr(c+re) dΩ=0,
Q_rr=eᵀQe. U ovom konusu Q=a(I−3n⊗n) za kompresivni direktor n
na {a>0}, pa za svaki centar i svaku sferu:
  ∫_{S²} a(n·e)² dΩ = (1/3)∫_{S²} a dΩ.
Nule ne zahtijevaju odabir direktora.
Ako je n radijalan gdje god a>0, onda Q_rr=−2a na svakoj sferi
oko tog centra. Integral nula prisiljava a=0 svugdje.
Time je isključena radijalna orijentacija s proizvoljnom kutno
ovisnom amplitudom, ne samo sferno equivariantna amplituda.
Isto se isključuje svako jedno-strano ograničenje
(n·e)²≥1/3 ili ≤1/3 na cijeloj sferi uz strogo pozitivan
ponderirani skup. Ako je svugdje točno 1/3, ova bilanca sama
nije kontradikcija.

## 2. Axisymmetry with swirl: potpuna zabrana

Pretpostavimo da v rotacijski equivariantno oko fiksne osi, uz
dozvoljen nenulti azimuthal velocity. Ako je pretpostavka umjesto
toga Q rotationally equivariantno, jedinstvena L² rekonstrukcija
velocityja iz maina 8b5c1b1 prisiljava istu simetriju v.
Za dokaz translacijom i rotacijom baze postavi os na z-os.
U cilindričnim koordinatama (r,θ,z) analitičko glatko polje ima
  v_r=r A(s,z), v_θ=r B(s,z), v_z=C(s,z), s=r²,
A,B,C real analytic lokalno oko cijele osi (transverzalne
komponente na potpisanoj x-osi su neparne u x, v_z paran).
Fizičke komponente Q u ortonormiranom cilindričnom okviru:
 Q_rr=A+2sA_s, Q_θθ=A, Q_zz=C_z,
 Q_rθ=s B_s, Q_rz=r A_z/2+r C_s, Q_θz=r B_z/2.
Ovo sadrži swirl i sve križne članove.
Div v=0 daje 2(A+sA_s)+C_z=0.

**2a: na osi.**
Rotacijska equivariance realne simetrične matrice daje
Q(0,0,z)=diag(A_0(z),A_0(z),C_0′(z)).
Trag je nula. Zbog jednostranog konusa K ponovljena transverse
eigenvalue mora biti A_0≥0 i C_0′=−2A_0≤0.
Budući v_z na oba kraja osi ide u nulu, C_0(z)=v_z(0,0,z)
je monotona s oba kraja nula, pa C_0≡0, A_0≡0.
Ne pretpostavljamo da je swirl B_0=0 bez dokaza.

**2b: prvi transverzalni član.**
Piši A=Σ A_j(z)s^j, B=Σ B_j(z)s^j, C=Σ C_j(z)s^j.
Formule gore daju, nakon dijeljenja r i uzimanja r→0 pri fiksnom z,
 Q/r → [[0,0,C_1],[0,0,B_0′/2],[C_1,B_0′/2,0]].
Sve dijagonale i Q_rθ su O(r²); A_0=0 na cijeloj osi.
Ovaj limit je u zatvorenom konusu K jer je Q/r∈K za r>0.
Nenulti limit ima spectrum (−b,0,b) s b>0,
što nije moguće u K. Dakle C_1=0 i B_0′=0 za svaki z.
B_0 je konstanta. Na osi B_0 predstavlja ∂x v_θ (u Cartesian:
∂x v_y na potpisanoj x-osi). Budući ∇v→0 za z→±∞,
B_0=0. Lokalna rigid rotation ima B_0≠0 ali krši pretpostavku
konačne energije/decay, zato nije kontraprimjer.

**2c: sve preostale potencije istodobno.**
Ako postoje nenulti C_j, uzmi globalno najmanji indeks m≥2
za koji C_m(z) nije identički nula. Incompressibility daje
 A_j=−C_j′/[2(j+1)] za svaki j, pa A_j=0 za j<m.
Prvi meridional shear je
 Q_rz = m C_m(z) r^(2m−1)+O(r^(2m+1)),
dok su sve dijagonale O(r^(2m)).
Ako postoje nenulti B_j, uzmi najmanji n≥1 za koji B_n nije
identički nula. Prvi azimuthal shear je
 Q_rθ = n B_n(z) r^(2n)+O(r^(2n+2)),
 Q_θz = O(r^(2n+1)).
Ako jedna familija ne postoji, usporedbu izvrši samo s drugom.
Odd 2m−1 i even 2n ne mogu biti jednaki.
Izaberi z gdje je vodeći koeficijent manje potencije nenula;
podijeli Q s tom potencijom r i pusti r→0. Svi dijagonalni i
drugi shear članovi iščezavaju, ostaje nenulta pure shear matrica
s eigenvalues (−b,0,b) i det=0. To je kontradikcija zatvorenom
jednostranom konusu K.
Stoga nijedna familija ne postoji: B=C=A=0 kao analytic germs
oko osi. Analytic identity theorem na povezanoj R³ daje v≡0,
kontradikcija normaliziranom Q. QED.

Audit: izbor minimalnog indeksa opravdan je analitičnošću i
potencijskim redovima (koeficijenti postoje za svaki z). Nije
dopušteno prenijeti ovaj dokaz na samo C∞ flat funkcije bez
dodatnog unique-continuation argumenta. Nisu korišteni eigenvector
derivative ni spektralni gap u dvostrukoj eigenvalue. Rotor i
swirl su zadržani, pure shear ima determinant nula. Niti jedan
analitički identitet ne uključuje još jedan log 2 ili ¾D₃.
Korištene su decay i analytic properties kritičnog ekstremala iz
prethodnog rada, NE pretpostavka da je on NS stacionarno rješenje.

## 3. Sva kontinuirana rigidna prostorna equivariance isključena

Ako je Q equivariantno pod bilo kojim jednoparametarskim
Euclidean rigid motion subgroupom, tada je i v zbog jedinstvene
L² rekonstrukcije. Nontrivialni kontinuirani subgroup u R³ je
(a) čista translacija ili
(b) rotacija oko osi, moguće uz konstantnu translaciju duž te osi
(screw/helical motion). Ovo slijedi razlaganjem generatora
x↦Ax+b, A skew-simetričan; kada A≠0, premještanjem centra uklanja
se b ortogonalan na ker A, preostaje komponenta duž osi.
Čista translacija čuva v, što bi ga učinilo periodičnim uz
nenulti period; v∈L² prisiljava nultu funkciju.
Kod vijčane simetrije s nenultim pitchom, nakon punog 2π obrata
rotacijski dio je identički, ostaje nenulta translacija i isti
L² argument. Kod nultog pitcha upravo je axisymmetry iz §2.
Dakle kritični ekstremal nema nijednu netrivijalnu kontinuiranu
Euclidean rigid symmetry, ali može eventualno imati diskretne
simetrije. Ovo su iscrpne navedene simetrijske podklase, ne
iscrpan obuhvat svih solenoidalnih polja.

## 4. Opseg i idući zadatak

FIZIKA FIRST: axisymmetric čak i uz swirl ne može zadržati
omjer −2:1:1 sve do osi; prvi nenulti prijenos prema osi nužno
stvara čisti shear s nultom srednjom eigenvalue.
Potpuno trodimenzionalna asimetrična konfiguracija nije
ovime isključena. Potreban je dodatni globalni compatibility
test, osobito zajednička Saint-Venant i TT(Q²) ograničenja,
te neovisna gornja ograda energetskog sata.
**GLOBAL REGULARITY OPEN.**
