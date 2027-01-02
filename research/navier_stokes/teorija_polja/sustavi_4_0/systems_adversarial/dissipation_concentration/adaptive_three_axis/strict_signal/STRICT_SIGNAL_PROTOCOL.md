# DRNAS – Strogi signalni obrasci, analogija CNF rekonstrukcije

Nastavak 5dc67a6f855fdca7a0f46576500e0fdd7fde1fdc. Ista metodološka
razlika kao u CNF rekonstrukciji: signal smije predložiti korak,
ali konačnu tvrdnju daje samo neovisno provjerljiv matematički witness
nad VJERNO rekonstruiranim ulazom. UNKNOWN je valjan ishod.
FIZIKA FIRST, ¾D₃ netaknuto. Globalna regularnost OPEN.

## 1. Što je strogo, a što nije

Ne postoji tvrdnja da algoritam odlučuje globalnu regularnost svih
početnih polja ili da je svaki numerički REFINE nužan. Ovdje "bez lažnih
signala" znači: svaki izdani CERT signal ima dokaz svojeg deklariranog
domena. Ne izdati signal kada ne znamo. U ovom prototipu input je
deklarirani potpuni racionalni, konačni solenoidalni Fourierov polinom
na torusu 2π, s nultom srednjom brzinom. Nije R³ niti nepoznati
beskonačni Fourierov ulaz. Za nepoznat ulaz potreban je neovisni tail
bound; bez njega UNKNOWN_INPUT.

Odvojiti četiri razine:
  CERT_REFINE_INPUT: dokaziva razlika u izvornom početnom L² polju
                    prema odrezanom inputu veća od zadane tolerancije.
  CERT_REFINE_TIME: dokaziva razlika endpointa od točnog vremenskog
                    toka od ISTOG početnog stanja veća od tolerancije.
  CERT_RESIDUAL_TIME / CERT_RESIDUAL_SPACE: dokazano prekoračenje
                    deklariranog RESIDUAL norm budgeta; ne tvrdi se
                    samo iz toga da endpoint error ima istu donju ogradu.
  CERT_PASS_INTERVAL: rigorozna dovoljna lokalna continuation i X^-1
                    error ograda za isti rekonstruirani interval.
  UNKNOWN: nema dovoljno strogog dokaza; nije ni PASS ni slom.

Ako je v polinomna rekonstrukcija, Fourierova out-of-cut komponenta
reziduala ne znači nužno da se baš tim načinom treba povećati mreža.
Ona jest egzaktan dokaz spatial complementa izvora na tom stanju.
Za striktan endpoint spatial error nakon vremena potreban je zaseban
Taylor/residual lower bound ili drugi nezavisni witness. Heuristički
spectral tail, CFL i razlika mreža smiju predlagati sljedeći pokušaj,
ne davati strogi zaključak o stvarnom continuum rješenju.

## 2. Analitički witnessi

INPUT: Parseval, 2 E_missing = ||Q_K u0||₂² (periodic mean convention).
Ako je > δ², početna L² greška je >δ neovisno o budućoj evoluciji.
Input se rekonstruira kao potpuni set modova, uključujući kompleksno
konjugiranje i solenoidalnost. Nema tihog rezanja.

TIME: točna periodična neforsirana NS i dealiased Galerkin imaju
E(t+h) ≤ E(t), pri istoj početnoj vrijednosti.
Ako numerički endpoint e ima E_h i deklariranu toleranciju δ≥0,
stavi D=E_h−E_0−δ²/2. Uvjet
 D>0 i D²>2 E_0 δ²
je egzaktna racionalna verzija
 sqrt(2E_h)−sqrt(2E_0)>δ.
Trokutasta nejednakost prisiljava endpoint grešku >δ, čak i ne
znajući stvarno rješenje. Vrijedi za isti početni checkpoint,
ne za pretpostavljenu točnost prethodne povijesti. Certifikat
odbija sporni vremenski rezultat, ne tvrdi da je samo manji dt jedini fix.

RECONSTRUCTION: Hermiteov polinom stupnja 3 u normaliziranom vremenu s
endpoints u0,u1 i retained NS RHS derivacijama iz RK4. Kompletni
Fourierovi koeficijenti bez aliasinga (izravna konvolucija, ne FFT).
Rotor i puni Leray tlak, νΔ na svim modovima. Puni rezidual
v_t−[P(v×curl v)+νΔv] ima stupanj ≤6.
Razdijeli ortogonalno P_K r i Q_K r. Za racionalne koeficijente r_i(k),
 ∫ ||r||₂² dt=h Σ_ij⟨r_i,r_j⟩/(i+j+1).
Zbrojevi su egzaktni racionalni brojevi, nema time quadrature error.
Kvantificiraju dvije odvojene pogreške rekonstrukcije. Pojedini
mode može imati cross-component odgovor, ali se ne računaju isti
modovi dvaput.

PASS: za e=u−v, x=||e||_{X^-1}, y=||e||_{X^1}, A=||v||_{X^0}
uz nultu sredinu, iz solenoidalne konvolucije
 x′+ν y≤xy+2A sqrt(xy)+||r||_{X^-1}.
Ako x≤ν/2, tada x′+(ν/4)y≤4A²x/ν+R.
Objasni bootstrap: ako upper bound od početka do kraja
 e^(4h Amax²/ν) [x0+∫R] < min(ν/2,δ_X),
prvi izlazak iz tog režima je nemoguć. Tada ∫y konačno, zajedno
s glatkom rekonstrukcijom daje ∫||∇u||∞<∞ i lokalni nastavak
iz H¹ procjene. Ovo je standardni sufficient criterion na
periodičkom konačnom vremenu. Uvjet nije nužan.
U prototipu Amax ograda iz sume apsolutnih racionalnih
koeficijenata Hermite polinoma. Za svaki nenulti integer k,
1/|k|≤1; realni+imaginarni apsolutni zbrojevi daju racionalnu
ogradu R, time integration po potencijama h/(j+1).
Eksponencijal se ograđuje egzaktno s
 e^z≤(1−z/m)^(-m), m integer, z/m≤1/2.
Ako budžet za m ne dopušta račun ili mean residual nije nula,
UNKNOWN. Decimalne vrijednosti su samo ilustracija; odluka
se donosi BigInt racionalnim usporedbama.
Treba u većem sustavu sačuvati x0 iz prethodnog certificiranog
intervala, odnosno originalnu input tail ogradu; ne resetirati
ju na nulu kod običnog numerical checkpointa.

## 3. Izvršeni egzaktni testovi

(1) Hidden triad pair, racionalne polarizacije:
 p=(10,10,10), q=(-9,-8,-7), r=(1,2,3);
 a=(2,-1,-1), b=(1,-2,1); U=a cos p+b cos q,
 V=b(cos p+cos q).
Oba imaju E=3, Z=741 i jednaku per-mode scalar power.
K=(3,3,3) vidi potpuno nulto polje; originalna input greška je
egzaktno nenulta. True low derivative sine amplitude U =
(-3/2,3,-3/2); V=(0,0,0). Nema aliasinga. CERT_REFINE_INPUT
za svaki zadani L² tol sa δ²<6. To su različiti početni
podaci, ne dvije fizičke budućnosti istog fielda.

(2) Exact heat mode, ν=1,h=4, E0=1/4. RK4 amplification 5 ⇒ E1=25/4.
Svaki pojedini stage power residual =0, ali ∆E−RK weighted
dissipative work =160/3. Za δ=.01: CERT_REFINE_TIME s dokazom
endpoint greške od istog početka. Time slab residual squared
=7424/105 retained, 0 outside. Dakle ispravna odluka je vrijeme,
ne prostor, a ne "singularity".

(3) Implicit midpoint na istom heat modu daje amplitude −1/3;
discrete energy ledger residual ZERO, ali točan exp(−4)>0.
Strogi sign mismatch dokazuje grešku uprkos savršenom energetskom
saldu. Zato energy alarm nije sam po sebi PASS.

(4) Mali stvarni exact Fourier heat input (amplitude 1/100,
ν=1/5,h=1/100). Hermite residual upper integral =
11983007/450000000000000000000, a racionalni Wiener upper bound
187234484375000000000 / 7031108811373499249624374248438999
≈2.66294391678e-14 u X^-1 (tol=1e-6).
CERT_PASS_INTERVAL. Ovdje je cijela dokaziva vrijednost
dobivena egzaktnim koeficijentima, bez intervala roundoffa,
jer se računa isključivo racionalna aritmetika.

(5) Zamrznuta rekonstrukcija U s K=(10,10,10) ima nenulti
retained squared residual i outside squared residual 27/400.
Ovo izdaje strogi signal za deklarirani spatial residual
budget ako je manji, ne neovisni dokaz endpoint L² greške.

(6) Stvarni 160³ K5 numerical witness iz 09640cc:
u koraku .635→.640 RK stage energy work −7.56115e−5,
discrete time defect +1.615089e−3. Reproduciran numerički FAIL;
za formalno CERT_REFINE_TIME na tom floating zapisu još treba
certificirati roundoff envelope originalnih podataka i svih
aritmetičkih operacija. Ovaj prototip ga ne preimenuje u egzaktan
dokaz.

## 4. Reproduciraj / integriraj s CORE

Node.js (bez dependencies):
 node exact_signal.cjs
 node exact_signal.cjs request.json

Request schema:
 {complete:true,K:[kx,ky,kz],nu:"1/5",h:"1/100",l2_tol:"1/1000000",
 xminus1_tol:"1/1000000",residual_sq_tol:"1/10000000000",
 modes:[{k:[1,0,0],value:[["0","0"],["1/200","0"],["0","0"]]}, ...]}
Brojevi su cijeli ili racionalni strings; present every conjugate mode.
Kod provjerava divergence i Hermitian reconstruction; ne projicira
nepoznati original u potajno nulto polje. Izlaz sadrži exact endpoint
Fourier values, exact residual splits i scope. BigInt direct convolution
nije brz za milijune modova; za veće stupnjeve slobode zamijeniti
provedbu dokazivim intervalnim FFT/verified sums, ali ne promijeniti
semantiku signala. Certifikat mora stajati uz hash originalnih podataka,
rezove, tolerance, same checkpoint, exact witness i poznati scope.
Nijedan model ili pattern score ne smije nadglasati UNKNOWN.

Sljedeći korak: na punoj K5 putanji enkapsulirati floating Fourier
coefficients i intervalne roundoff bounds, izračunati rigorozne
lower/upper residuale preko točnog Fourier logičkog računa.
Bez toga numerical PASS/REFINE i formalni CERT ostaju razdvojeni.
