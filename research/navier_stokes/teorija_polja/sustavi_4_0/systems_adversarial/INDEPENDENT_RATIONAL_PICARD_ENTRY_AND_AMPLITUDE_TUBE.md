# Neovisna racionalna certifikacija ulaska u mali bazen — cijela amplitudna klasa i 3D perturbacije

Status: DOKAZANO za niže navedenu familiju glatkih, solenoidalnih, srednje-nultih početnih polja na periodičkom T³=(R/2pi Z)^3, nu=1/10. Ne radi se o R³ globalnom dokazu niti provjeri originalnih arc JSON datoteka. Izvor: korisnikov izvještaj drnas-3d-izvjestaj.html, d=1. Izveli smo neovisan analitički a-posteriori certifikat bez simulacijskog truncation remainder assumption, bez njihove trajektorije/verifikatora. Puni Leray NS sa svim trima komponentama i realnom viskoznosti. 3/4 D3 netaknuto.

## 1. Ulazno polje i egzaktni početni jet

u_0=A(sin y, sin z, sin x−cos x sin y). Srednja nula i div u_0=0. Fourier normirana prostorna sredina, Z=1/2 sum |k|²|u_hat(k)|². Za A=1 izravni racionalni kinematic jet, b=nu Delta u+B(u,u), c=nu Delta b+B(u,b)+B(b,u), gdje B(a,b)=−Pi(a·grad b), daje točno Z(0)=1, Z'(0)=0, Z''(0)=303/400. Kod izračuna b i c na svim generiranim harmonikama, ne na umjetno zadržanom pojasu. Prva lokalna ravnoteža stoga nije trajna. Ne tvrdi se da je A=1 globalno regularan na temelju jeta.

## 2. Analitički drugi Picard, bez numeričke integracije

U=polje s A=1. v1(t)=A exp(nu t Delta) U; v2(t)=integral_0^t exp(nu(t-s)Delta) B(v1(s),v1(s)) ds; v=v1+v2, v(0)=u0. Svi Fourier koeficijenti v1 imaju točno racionalne kompleksne vrijednosti puta A exp(−nu |k|²t). v2 ima koeficijente A² b_{k,m} I_{|k|²,m}(t), m=|p|²+|q|², s egzaktnim Leray projektorom I−k tensor k/|k|² za k!=0 i
I_{k2,m}(t)=integral_0^t exp(−nu k2(t-s)) exp(−nu m s) ds
= [exp(−nu m t)−exp(−nu k2 t)]/[nu(k2−m)] (k2!=m), ili t exp(−nu k2 t).
Srednji mod nula iz solenoidalnosti.

(v_t−nu Delta v)−B(v,v)=−[B(v1,v2)+B(v2,v1)+B(v2,v2)]=res.
To je kompletan *beskonačno-dimenzionalni* NS residual v, izračunat egzaktno kao konačni polinom eksponencijala, uključujući sve generirane izlazne modove izvan nosača v. Nema Galerkin cutoff težine ni pressure remainder. Program ima 10 početnih Fourier modova, 26 nenultih v2 termova (m grupiran), 276 residual termova nakon grupiranja po (k,bazi,stupnju), 6 analitičkih vremenskih baza. Svi koeficijenti racionalni; nikakva SAT/UNSAT intuicija nije potrebna za certifikat.

## 3. Egzaktni residual-entry kriterij s otvorenim perturbacijskim cijevima

Za srednje-nulta solenoidalna polja uvedi X^s(f)=sum_{k!=0}|k|^s |f_hat(k)|, Euclidean norm vektora u C³, s=-1,0,1. To je puni 3D norm. Za B(a,b), p·a_hat(p)=0 daje q·a_hat(p)=k·a_hat(p) pa Leray kontrakcija i konvolucija daju X^-1(B(a,b))<=X^0(a) X^0(b). Cauchy-Schwarz X^0(w)²<=X^-1(w) X^1(w).

Neka u bude stvarno glatko rješenje na njegovom glatkom prefiksu, w=u−v, E=X^-1(w), D=X^1(w), V=X^0(v), R=X^-1(res). Točna error jednadžba i norm upper (regularizacija normi na nulama ili a.e. derivative) daju
E'+nu D <= R+2 V sqrt(E D)+E D.
Bootstrap E<=eta=1/200=.005. Uz beta=(nu−eta)/2=.0475, Young 2 V sqrt(E D)<= beta D+V² E/beta, pa
**E'+beta D<=R+V² E/beta.** 
Ovdje je beta striktno pozitivna; integral D konačan na svakom potvrđenom prefiksu. Za vremenski slab [t_l,t_{l+1}], uz egzaktne upper R_l,V_l i d_l, c_l=V_l²/beta, ako d_l c_l<1:
sup E <= (E_l+d_l R_l)/(1−d_l c_l).
Dokaz iz integralne nejednakosti uz sup E na slabu. Ako desna <eta, standardni prvi-exit bootstrap, s kontinuitetom E, zatvara svaki slab. U nastavku glatko rješenje ne može izgubiti regularnost prije T: integral_0^T ||grad u||∞ <= integral (X^1(v)+D)<∞ iz sačuvane beta D i standardnog visokog Sobolev energy nastavka (na glatkom lokalnom rješenju vazno je zadržati beta, a ne samo E).

U trenutku T: X^-1(u(T))<=X^-1(v(T))+E(T)<nu. Primjena istog NS norm budgeta bez approx v daje X^-1(u)' + (nu−X^-1(u)) X^1(u)<=0. Pošto je X^-1(u(T))<nu, prvi-exit daje uniformni strict gap, integral X^1 na [T,infinity) konačan; gradijent continuation daje globalnu glatkost. Za bilo koje glatko srednje-nulto solenoidalno početno polje, neovisno o njegovim frekvencijama, čim je certifikat validan, vrijedi navedeni globalni zaključak na torusu.

Za otvorenu cijev oko certificiranog u0: initial error E_0=r0 umjesto 0. Recurrence je monotona affine, pa odvojeno slijedi E_bound(T;r0)<=E_bound(T;0)+K_T r0, K_T=product_l (1−d_l c_l)^(-1). Oba bounda rastu po l, stoga dovoljna radius r0 = polovica min(eta−E_T, nu−entry_T)/K_T (zaokružena nadolje). Kod provjerava strict oba uvjeta s outward cjelobrojnim računom. Ovo potvrđuje cijeli otvoreni neighborhood **proizvoljnih glatkih solenoidalnih 3D perturbacija** u X^-1, ne samo perturbaciju amplitude ili odabir harmonika. Nema zahtjeva simetrije.

## 4. Egzaktni računski certifikat

Neovisni JS verifier (node standard, bez vanjskog paketa): svi prostorni koeficijenti s BigInt racionalnom aritmetikom; vremenske funkcije i norme s intervalima na cjelobrojnim višekratnicima 10^-24. Operacije outward floor/ceil, Euclidean norm cijeli sqrt zaokružen nagore. Exponential exp(−x) dobiva se recipročnom pozitivnom Taylor sumom exp(x), reda 40, plus rigorous geometric tail next_term/(1−x/42), provjera x<42. Svaki vremenski slab d=1/200: midpoint formula za I uz Lipschitz bound |I'|<=max(1,nu k2 T) iz I'=exp(−nu m t)−nu k2 I, I<=T; za exp(−nu k²t) derivative <=nu k². Interval uključuje CIJELI slab, ne samo čvorove. R_l i V_l dobivaju se zbrojem Euclidean norm upper po k nakon grupiranja kompletnog residuala. Recurrence E i multiplicativni K imaju outward racionalne granice. Sve odluke PASS i radius iz BigInt, decimalni Number ispisi su samo prikaz.

UniformAmplitude=true: grupiraj svaki mod i po stupnju A (v degree1,2; residual degree3,4), unutar stupnja zadrži sve koeficijentne signed cancellation; odvojene stupnjeve zbroji po trokutnoj nejednakosti s |A|<=Amax. Tada svaki V_l,R_l,terminal norm upper vrijedi istovremeno za cijelu zatvorenu familiju −Amax<=A<=Amax. Radius dodatno proširuje na sva glatka mean-zero solenoidalna perturbirana polja oko BILO KOJEG člana familije.

Run node independent_picard_entry.js; raw output independent_picard_entry.json istovjetni zasebno izvršenom verifieru. Uključuje exact initial jet assert. Kod je samostalan i ponovljiv, no nije formalni Lean kernel dokaz; građenje intervala i proof residual kriterija dostupni su za CORE audit.

## 5. Rezultati — originalni 3 primjera, veća klasa i perturbacijski neighborhood

| A or uniform | h | terminal approx upper | error upper | entry upper | certified radius at least |
|---|---:|---:|---:|---:|---:|
| 1/32 | 3/2 | 0.099439432 | 0.000138098 | 0.099577529 | 0.00013765 |
| 9/256 | 3 | 0.096024281 | 0.000696912 | 0.096721193 | 0.00063505 |
| 37/1024 | 15/4 | 0.091291549 | 0.001113773 | 0.092405321 | 0.00060158 |
| uniform Amax=37/1024 | 15/4 | 0.093658806 | 0.001154135 | 0.094812941 | 0.00057887 |
| uniform Amax=1/24 | 5 | 0.096280203 | 0.003507826 | 0.099788029 | 0.00001505 |

Exact numerators /10^24 in JSON. Display upper values rounded upward, radii downward. All first five strictly PASS. In particular continuous amplitude class extends Amax=37/1024 to Amax=1/24 (about 15.3% higher). Even at maximum, full 3D perturbation norm X^-1 <=1.505e-5 remains certified (within eta and safe terminal gap). For Amax=1/20 at T=7 same method fails bootstrap at zero-based slab 721 (E bound crosses eta). This is UNKNOWN for that larger class, not counterexample. No conclusion for original report's A=1 arc beyond exact initial jet. No claim to verify their own rational certificates without original JSON: our proof is independent and uses a different analytic approximant. No use of reserve 3/4 D3. Scope torus T³ (periodic data), not all finite-energy R³; GLOBAL REGULARITY — OPEN.
