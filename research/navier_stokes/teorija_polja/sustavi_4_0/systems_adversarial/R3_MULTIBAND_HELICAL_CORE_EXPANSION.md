# CORE 0.41.25 · šire i miješane helične klase punoga ℝ³ fluida

2027-01-01. Nastavak 1ae5a706 (R3_HELICAL_SHELL_CORE_CLASSES.md). **19 cijelih R³ class certifikata PASS, 2 šire kontrole UNKNOWN. GLOBAL REGULARITY svih podataka OPEN. ¾D₃ netaknuto.** Proširenje dopuštenih prstenova i stvarne mješavine suprotnih heliciteta; nisu samo nove amplitude istog tankog prstena. Puni kontinuum Fourierovih izlaza, uključujući blizu nule. Originalni CORE 0.41.25 audit provjerava izračunate scalar certificate; analitičke PDE premise dokazane zasebno ovdje.

## 1. Klasa: više stvarnih heličnih pojaseva, ne periodic

Koristimo istu Fourierovu normalizaciju, χ^s=∫|k|^s|û(k)|, i prirodno normiranje u(x,t)=νκ v(κx,νκ²t). Dosta unit-viscosity v na R³; fizička frekvencija zajednički κ>0 je proizvoljna. Početno v(0)=sum_i a_i + h, realno solenoidalno glatko H^s,s>5/2, finite-energy. Za svaki i:
- Fourierova podrška a_i u [l_i,u_i], 0<l_i<u_i; i k×â_i=σ_i |k| â_i, σ_i=±1, svaki i neovisno.
- A_i≥||a_i||χ^0. Marginal angular cap ∫|â_i(rn)|r²dr≤K_i A_i/(4π).
- Opcijski **conditional angular cap**: za gotovo svaki radijus r, r²|â_i(rn)|≤ K_i a_i^rad(r)/(4π), gdje a_i^rad(r)=r²∫_{S²}|â_i(rn)|dΩ. Ta je preciznija podklasa; implicira marginal, ne obratno. Conditional je primijenjen samo kad označeno.
- h proizvoljan dopušten smooth R³ solenoidalni perturb, ||h||χ^{-1}≤η, bez Fourier support ili helicity restrikcija.

Širina može biti različita po pojasu, prsteni se smiju preklapati; ne traži se ortogonalnost kada upotrijebimo gornje ograde. Multi-shell label je postojanje takve dekompozicije, ne tvrdnja da su sve dekompozicije iste. Nepraznost za svaki ponuđeni profil: smooth radial bump ×P_{σ_i}(k)e_i ima conditional K=4/π<4/3<2, sa stvarnom 3D angular distribucijom, kao prethodni dokaz. Različite sign komponente dopuštene istodobno; svaka Fourier valna polarizacija realno se uparuje k↔−k. Nema periodičkih polja niti konačne-mrežne zamjene.

Toplinska referenca V=∑ exp(tΔ)a_i. Potpune normativne ograde M=||V||χ⁰≤∑ A_i exp(−l_i²t), ||V||χ¹≤∑u_i A_i exp(−l_i²t), ||V||χ⁻¹≤∑ A_i/l_i exp(−l_i²t).

## 2. Egzaktni projektirani helični par: zadržani svi međusobni kutovi

N=Π(u×curl u)=−Π[(u·∇)u]. Za dvije frekvencije p=r n, q=s m, k=p+q, θ=kutevi n,m; σ,τ∈{±1}. Na sinθ>0 i |k|>0 uzmi z=(n×m)/sinθ, t_p=z×n, t_q=z×m. Jedinični kompleksni helični vektori (do faze) a=(t_p+iσ z)/√2, b=(t_q+iτ z)/√2. Tada

a×b=(sinθ z+i(τ n−σ m))/2.
Uz t_k=z×k/|k|, t_k·n=−s sinθ/|k|, t_k·m=r sinθ/|k|. Kako Π_k uklanja samo komponentu uz k,

|Π_k(a×b)| = sinθ/2 · sqrt(1+(σr+τs)²/|k|²).     (1)

Vrijedi i za proizvoljne complex amplitude množenjem normi; na kolinearnim parovima s k≠0 slijedi limit, na k=0 definicija residualnog integranda preko divergency i-a odnosno a.e. measure zero. Nema preskakanja susjednih frekvencija oko nule. Fourier sym residual za isti par s faktorom 1/2 ima kernel |τs−σr| |Π_k(a×b)|/(2|k|). Za križanje dviju različitih komponenti oba ordera spojena, isti kernel bez 1/2. U oba slučaja elementarni sym advective bound daje 1/2 za samo-interaction i 1 za oba ordera, kao prethodni proof.

**Suprotna helicity:** τ=−σ. Neka L=4rs cos²(θ/2), D=(r−s)², k²=L+D. Križni kernel dobiven iz (1) je 
(r+s)/(2√(rs)) · sin(θ/2) · sqrt[L(L+2D)]/(L+D).
Zadnji faktor ≤1 jer (L+D)²−L(L+2D)=D²≥0. Dakle

K_{+-}(p,q) ≤ min(1, (r+s)/(2√(rs)) sin(θ/2)).           (2)

To prekida lažnu singularnu near-antipodal procjenu suprotnih heliciteta bez nametanja razmaka izlazne frekvencije. Za r=s vrijedi kernel upravo sin(θ/2). Tlak je uključen Π_k; nije ispuštena nijedna os.

**Ista helicity:** za self, koristeći |Π_k(a×b)|≤1 i |k|≥2√(rs)cos(θ/2), kernel ≤|r−s|/(4√(rs)cos(θ/2)); za dva same-sign komponenta križni kernel dvostruko veći. Zadržava se stvarna razlika curl eigenvalue. 

## 3. Zajedničke angular i radial gornje ograde

Za uniformnu spherical mjeru, t=sin²(θ/2) uniformno u [0,1] za fiksni n. Za angular density bounded by K times uniform i ukupnu masu ≤1, maksimum decreasing/increasing weight se postiže saturacijom K na intervalu mjere 1/K uz najveću vrijednost weight. Dokaz: oduzmi vrijednost weight na rubu tog intervala, koristi znak i density bound; ne zahtijeva postizanje maksimuma. Tako

E[sec(θ/2)] ≤ K ∫_0^{1/K} z^{-1/2} dz=2√K,
E[sin(θ/2)] ≤ K∫_{1−1/K}^1√t dt = L(K)=(2K/3)[1−(1−1/K)^{3/2}].     (3)

Ovo koristi puni angular cap, bolje od množenja cijelog spherical integrala s K. U križnim komponentama bilo koju angular margina možemo integrirati prvu, pa K=min(K_i,K_j). Ako su samo marginal caps, uzmi radialni prefactor worst-on-support prije angular integracije. Ako je conditional cap, može se zadržati radial pair razdioba. Za isti radial distribution μ podržan u [l,u], iid R,S, E|R−S|=2∫_l^u F(t)(1−F(t))dt≤(u−l)/2. Ovaj dodatni faktor 1/2 koristi se samo kad je conditional cap naveden.

Iz (1)–(3) dobivamo potpuno continuum scalarne koeficijente kojima se množe stvarne reference mass amplitudes. Po komponentama (i=j self, i<j oba križna ordera):

c_ii = min(1/2, √K_i (u_i−l_i)/(2l_i)) za marginal; za conditional umjesto zadnjeg denom 2l_i uzmi 4l_i.
c_ij same helicity = min(1, √K max(|l_i−u_j|,|u_i−l_j|)/√(l_i l_j)).
c_ij opposite = min(1, (B+1)/(2√B) L(K)), B=max(1,u_i/l_j,u_j/l_i).

Nema divergencije pri malom k; (2) i (3) integriraju potpunu angularnu geometriju. Ove su gornje ograde, ne tvrdnja o optimalnosti. Npr. zajednički narrow shell s marginal K=2 ima √2δ/(1−δ) self umjesto prethodnog 2δ/(1−δ); conditional dodatno faktor 1/2, K=4/3 također dopušten fizički primjer. Spherical cap B≥1 daje L(K) monotono, za K=2 L≈.861929<1, doista suprotna helicity nije nužno maksimalna sila.

**PUNI R³ residual**:
F(t)=||N(V)||χ⁻¹ ≤ ∑_i c_ii A_i² exp(−2l_i² t)+∑_{i<j}c_ij A_i A_j exp[−(l_i²+l_j²)t].    (4)
Svi trijadni izlazi uključeni; različite helične komponente nisu odvojene NS jednadžbe, već referentni sum u jednoj punoj jednadžbi. Križni par je obračunat jednom uz oba ordera, ne dvostruko. Male korekcije δ_i ne ispuštaju veliku radijalnu razliku među pojasevima. Za near-antipodal par vrijedi i (2), a ne singularna inverse ocjena.

100000 reproducibilnih random real direction/radius parova × 4 helical combos (400000 testova) independent od scalar native solvera: (1) max absolute error 2.34e−15, (2) i full sym pair upper PASS, 1000 radial spread controls PASS. Dokazi su gore, nasumična aritmetika je pomoćna provjera implementacije.

## 4. Opće topološko proširenje: proizvoljna konačna kombinacija velikih heličnih amplituda

Ne samo konkretni računalni PASS. Iz prethodnog rigorous sym estimate:
E=||u−V||χ⁻¹, D=||u−V||χ¹,
E'+(1−E/2)D≤M sqrt(E D)+F,
na E≤1/2 slijedi E'+D/4≤M²E/2+F. Ako
[η+∫_0∞F] exp[(1/2)∫_0∞M²] <1/2,             (5)
globalni glatki nastavak jer ∫||V||χ¹ i ∫D finite. Ovo je exact same-fluid analytic sufficient bound, bez ¾D₃.

Za i-ti prsten sa središnjim κ_i, relative δ_i≤1/2, l_i≥κ_i/2, u_i≤3κ_i/2, odredi A_i=B_i κ_i, gdje B_i arbitrary konačna kritična amplituda. Vrijedi
∫M²≤∑ij A_i A_j/(l_i²+l_j²) ≤ 2(∑_i B_i)²
(κ_i κ_j/(κ_i²+κ_j²)≤1/2). Iz (4)
∫F ≤ ∑_i C_{K_i} δ_i B_i² + 4∑_{i<j} B_i B_j κ_i/κ_j (κ_1≤...≤κ_N).
Diagonal c_ii slijedi iz prstena; cross c_ij≤1 čak i suprotne helicity. Za SVAKU konačnu listu B_i>0, bilo koji sign pattern σ_i i finite K_i, može se odabrati δ_i>0 dovoljno mali, omjeri κ_{i+1}/κ_i dovoljno veliki i η>0 dovoljno mali da (5) vrijedi. Dakle postoje cijele globalno regularne **višeprstenaste R³ klase proizvoljnih pojedinačnih kritičnih amplituda**, uz velike razmake i dovoljno uske pojedine pojaseve. Toplinska razdvojenost smanjuje cijenu križanja, ali se ne briše niti se uvodi umjetni inter-record reset. Zbroj svih pojedinih amplituda može biti velik, a obje helicity pojedinačno izvan malog χ⁻¹ bazena. To je matematički dovoljna konstrukcija, ne tvrdnja da je svaka arbitrary mixed helicity regularna.

Prebrojiva inačica pod eksplicitnim dodatnim uvjetima: disjunktni prsteni, a=sum a_i∈H^s, ∑ B_i<∞, i iste sumabilne bounds iznad koje daju (5). Tonelli i monotone truncation gornjih boundova vrijede za stvarni puni infinite Fourier sum, ∫||V||χ¹≤C∑B_i<∞. Time ista sufficient klasa obuhvaća i prebrojivo mnogo dopuštenih pojaseva, ako su upravo te hipoteze zadovoljene. Ne tvrdi se da su proizvoljne beskonačne amplitudne liste ili proizvoljni početni podaci obuhvaćeni.

## 5. Native CORE audit i pooštrenje searcha bez izmjene izvornog CORE-a

Original CORE 0.41.25, byte-exact Git blob hashes iz main 1ae5a706:
```json
{
  "runtime/INTEGRATION_VERSION": "e4a7d50d917face4fa92a61dde9ded6e04629a85",
  "runtime/core/integration/ns_residual.py": "f5a74f78ef1e6866c380f6b696f1ab704e57d7f3",
  "runtime/core/integration/ns_residual_contract.py": "d87eb36c0cc8ed374a5e3e74c7134d052611c2fb",
  "runtime/core/integration/ns_residual_audit.py": "12f778f0a7057430b1a0435fafa108d511e23801",
  "runtime/core/integration/ns_checkpoint.py": "008bb1589881eaae87d80aaaf6a57bae1837dadd",
  "runtime/core/integration/runtime.py": "c4f1e63abca0d4446ecbc8db716bb30d8995c9a0",
  "runtime/core/physics/genesis_bundle/DRNAS_GENESIS_0_13/nhc.py": "2efef7192c1b1a50298f1166a67230eea18f723d",
  "runtime/core/physics/genesis_bundle/DRNAS_GENESIS_0_13/autonomous_modules/__init__.py": "a85afc6910f1cdcc294b095a06eebe019f2ddf3e"
}
```
Analitički sym advective bound prethodnog R3_HELICAL_SHELL_CORE_CLASSES daje E/2=x, D/2=d, m_C=M/2, f_C=F/2, g1=||V||χ¹/2. Nativni scalar contract x'+(ν−x)d≤2m_C sqrt(xd)+f_C u stvarnim numeričkim jedinicama. Same source envelope semantics (constant positive polynomial na cijelom slab, swept all frequencies). Generator SHA256 b869e42803ce8bd68287935b2f8b6ffe4efb904e8ce98dd50b8a976783a734e6. Svaka sqrt granica je rational outward integer sqrt na grid 10³⁰, exponent je reciprocal positive Taylor sum 40 stupnjeva, rounded upward. Time mesh uključuje 48 osnovnih slabova i fine dodatne cuts po svakom l_i² heat age (1/8 do 48); time high-band exp(−4) više ne nosimo preko predugačkog narednog intervala. 

Poboljšanje u scalar generatoru: kandidat s malom ali strogo pozitivnom δ_CORE=1/1000, adaptivno bira najmanji admissible rational barrier iz preciznije liste, koristi originalni CORE exponential_upper i upward. U svakom panelu provodi istu independent exact audit (source_hash, monotone time coverage, first touch, exact exponential remainder, strict barrier, integrated error/reference). Ne izmjenjujemo CORE checker niti njegov contract, samo biramo nova dopuštena svjedočanstva. Scalar δ_CORE nije ¾D₃ rezervna disipacija; to je obični χ¹ continuity reserve. Slučaj kada ovaj search ne može zatvoriti ostaje UNKNOWN. Native audit optional Lyapunov budget može imati velike rational denominators; Python digit limit povišen samo za tu actual generated aritmetiku, a input panel contract i row length checks ostaju. Spremamo task, exact certificate, bitne native audit fields i SHA256 cjelovitog native audit JSON (uključujući optional budget). Reproducer može regenerirati cijeli audit iz task+cert; ne pokušavamo krivotvoriti scope. 

Na terminalnom T=5 u nondimensional natural units, strogo u χ⁻¹/ν<2 daje globalni nastavak. Kod ekstremno razdvojenih bandova biramo scalar viscosity units U∈(0,10⁶] radi contract m2/f/g1 granica, s proporcionalnim veličinama x,d, M i inverse time; matematička fizička klasa je ista unit-viscosity klasa. Svi source premises su puni analytic continuum (1)–(4) i exact heat, ne sampled. Native audit ispravno kaže `enclosure_premises: NOT_VERIFIED_BY_THIS_CHECKER`, `continuum_R3: UNKNOWN`; PDE je odvojeno dokazano ovdje. Tek zajedno daju SAFE za odgovarajuću početnu klasu.

## 6. Rezultati: 19 PASS, dvije šire kontrole UNKNOWN

### 6.1 Marginal-only, K=2, ista prethodna helična obitelj s η=δ

Stara δ iz 1ae5a706, nova δ bez zahtjeva conditional cap. Stvarni full norms na R³, posljednji stupac bound ||u(T)||χ⁻¹/ν<2.

| A | stara δ | nova δ | faktor širenja | CORE panels | terminal χ⁻¹/ν | ishod |
|--:|--:|--:|--:|--:|--:|--|
| 2 | 1/20 | 1/10 | 2.0000× | 57 | 1.027816356 | PASS |
| 4 | 1/300 | 1/100 | 3.0000× | 57 | 0.997614986 | PASS |
| 6 | 1/20000 | 1/2000 | 10.000× | 57 | 1.162332515 | PASS |
| 8 | 1/3000000 | 1/100000 | 30.000× | 59 | 1.047404270 | PASS |
| 10 | 1/1000000000 | 1/30000000 | 33.333× | 62 | 0.350163681 | PASS |
| 12 | 1/10000000000000 | 1/10000000000 | 1000.0× | 70 | 0.488843850 | PASS |
| 14 | 1/100000000000000000 | 1/10000000000000 | 10000× | 75 | 0.541465497 | PASS |
| 16 | 1/1e+22 | 1/100000000000000000 | 1.0000e+5× | 88 | 0.251348607 | PASS |

### 6.2 Uži angular cap K=4/3 i conditional radial distribution (dodatna podklasa s još širim radijalnim prstenom), η=δ

| A | nova δ | u odnosu na 1ae5a706 δ | terminal χ⁻¹/ν | ishod |
|--:|--:|--:|--:|--|
| 4 | 1/50 | 6.000× | 1.137969225 | PASS |
| 6 | 1/1000 | 20.00× | 1.048762881 | PASS |
| 8 | 1/50000 | 60.00× | 0.926686924 | PASS |

### 6.3 Stvarni mixed helicity u istom prstenu, K=4/3 conditional, h zasebno

| total A | A_+ | A_- | δ=η | terminal χ⁻¹/ν | status |
|--:|--:|--:|--:|--:|--|
| 3.00 | 11/4 | 1/4 | 1/200 | 0.872282909 | PASS |
| 4.00 | 39/10 | 1/10 | 1/1000 | 1.216079585 | PASS |
| 6.00 | 1799/300 | 1/300 | 1/100000 | 0.459728128 | PASS |

Suprotni helicity ovdje je dio same reference, ne sakriven u h: npr. A=3 ima A_-=1/4, koji χ⁻¹ sam približno .25, mnogo veći od staroga tiny perturbation tube. Svaku modu i njezinu interakciju sa svim ostalim pojasevima plaća (4).

### 6.4 Široki udaljeni prsteni i stvarno velike odvojene critical amplitudes

| pokus | komponente (sign,A,radial interval) | χ⁻¹/ν kraj | CORE panels | status |
|--|--|--:|--:|--|
| broad_opp_low4_high16_k100 | (+,4,[499/500,501/500]); (−,16,[80,120]) | 0.388831678 | 74 | PASS |
| broad_opp_low8_high24_k5000 | (+,8,[999999/1000000,1000001/1000000]); (−,24,[4000,6000]) | 0.275860167 | 76 | PASS |
| separated_4_4 | (+,4,[9999/10000,10001/10000]); (−,4000000,[999999,1000001]) | 0.041417718 | 74 | PASS |
| separated_6_4 | (+,6,[999999/1000000,1000001/1000000]); (−,40000000,[99999999/10,100000001/10]) | 0.044197452 | 74 | PASS |
| three_4_3_3 | (+,4,[99999/100000,100001/100000]); (−,30000,[99999/10,100001/10]); (+,300000000,[99999000,100001000]) | 0.146026866 | 91 | PASS |

Separated_4_4: svaki pojas pojedinačno ima χ⁻¹/ν približno 4 (obje suprotne chiralnosti izvan malog bazena), ukupna početna critical masa ≈8. Three_4_3_3 ima tri odvojene velike komponente znakova +−+, približno χ⁻¹/ν=10, a konačna rigorozna entry upper 0.146027. Nije samo mali suprotni helicitety-tail. Nenulti proizvoljni h dopušten iznad navedenih referenci. Ovo su dovoljno separirane skale, ne proizvoljno preklapanje velikih pojaseva. Dvije šire kontrole A4 δ=1/50 s marginal K2 i broad band centar k=20 su UNKNOWN (partial native envelope, nikakav end-time entry upper ne prijavljujemo). Sve evidence i cijeli parametri u cases.json / certificates/<id>.

## 7. Reprodukcija, registar i ograda interpretacije

Iz root:
```sh
ROOT="$PWD"
cd research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/r3_multiband_core
python3 audit_helical_kernel.py # samo independent numerical identity check, NumPy
PYTHONPATH="$ROOT/runtime/core:$ROOT/runtime/core/physics/genesis_bundle/DRNAS_GENESIS_0_13" python3 replay_certificates.py
PYTHONPATH="$ROOT/runtime/core:$ROOT/runtime/core/physics/genesis_bundle/DRNAS_GENESIS_0_13" python3 r3_multiband_core.py --out replay
```
Svaki certificate vezan je na task_sha256. Native exact audit prihvaća originalne source polynomials i first-touch rows. U summary se full verdict audita hashira deterministički, ne mijenja. Reproducer replay_certificates.py čita spojene archive bundles, poziva isti originalni auditor, provjerava SHA256 cjelovitog native audit JSON-a i exact terminalni zbroj. Kanonski dodaj R3-MULTIBAND-HELICAL-SAFE-v1 s preciznim predikatima. Prvih osam je monotono proširenje staroga marginal-only K2 prstena i njegove tube (ista A, veća δ i η). Conditional i multi-shell su dodatni komplementarni razredi, ne tvrdimo da sadrže sve prethodne.

**GLOBAL REGULARITY OPEN.** Fizički jasan mechanizam ovog proširenja je kombinacija stvarne curl geometrije, angularni Leray alignment i kraći termalni život udaljenog visokog pojasa. Nema univerzalnog pokrova svih R³ podataka, niti preslikavanja 3DNS periodičkih certifikata. Što još treba: bliski široki/miješani pojasevi s velikom radijalnom disperzijom, i vremensko obnavljanje takvih geometrija na istoj putanji. ¾D₃ netaknuto.


**Naknadna provjera na CORE 0.41.26:** tijekom rada main napredovao na ada91e66d41d7c25782b52cfbb6a2652fa1178e7 (nova discovery route). CORE residual/contract/audit/checkpoint/runtime/NHC blobovi nisu promijenjeni; version file sada 0.41.26 (blob 54f27435f798aca1fe142d757feea954a4ef23f2). Replayed svih 21 spremljenih certificates sa stvarnim 0.41.26, rezultat identičan 19 PASS/2 UNKNOWN, SHA cijelih native audit JSON-ova identičan. Izvorni taskovi i provenance ostaju 0.41.25, retroaktivno ih ne prepisujemo. Novo main stablo zadržava cijelu 0.41.26 nadogradnju.
