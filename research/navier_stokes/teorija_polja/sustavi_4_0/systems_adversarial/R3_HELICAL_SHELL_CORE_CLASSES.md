# CORE 0.41.25 · nove potpune ℝ³ klase u heličnom frekvencijskom pojasu

2027-01-01. Franeov nalog: primijeniti nadograđeni CORE za klase i proširenje na ℝ³. Polazište main c9d6be33, CORE 0.41.25. **DOKAZANO za niže definirane obitelji na R³; GLOBAL REGULARITY svih podataka OPEN. ¾D₃ netaknuto.** Ni jedan periodički certifikat nije sam po sebi prenesen na R³; ovdje su početni podaci stvarno finite-energy, ne periodičke kopije. Analitički dokaz punih continuum Fourierovih ograda i neizmijenjeni CORE exact scalar audit su odvojene karike.

## 1. Dopušteni stvarni podaci i normiranje

Fourierova konvencija \hat u(k)=(2π)^{-3}∫e^{-ikx}u(x)dx, u(x)=∫e^{ikx}\hat u(k)dk, konvolucija bez konstante. χ^s=∫ |k|^s |û(k)|dk s Euclidean complex vector norm. Za proizvoljnu fizičku ν>0 i središnju valnu frekvenciju κ>0, nondimensionaliziraj

u(x,t)=νκ v(κx,νκ²t), p(x,t)=ν²κ² p_v(κx,νκ²t).

To je puna neforsirana 3DNS s jediničnom viskoznošću za v. χ^0 skalira νκ, χ^{-1} skalira ν, χ^1 skalira νκ². Ne skaliramo između stvarnih vremenskih rekorda; ovo je definicija cijele obitelji početnih problema.

U jediničnoj mjeri uzmi v(0)=a+h, a realno, solenoidalno, glatko H^s (dovoljno s>5/2), a Fourier podržano u **stvarnom kontinuumskom** prstenu 1−δ≤|k|≤1+δ, 0<δ<1, jedna helicity σ=±1 na CIJELOJ podršci:
i k×â(k)=σ|k|â(k).
Neka A≥||a||_{χ^0} i angular marginal ograda
∫_0^∞ |â(r n)| r² dr ≤ K A/(4π) za a.e. n∈S², K≥1.
h je proizvoljan realni solenoidalni glatki finite-energy poremećaj u cijelom R³ (s obje chiralnosti, bez odrezivanja frekvencija), ||h||_{χ^{-1}}≤η. Ovdje ova klasa nije zadana jednom Fourier točkom ili jednim poljem. Izbor σ, κ, rotacija, translacija, dopuštenih radijalnih i kutnih profila i h daju cijele obitelji.

Klasa je neprazna: uz bilo koji realni jedinični e, neka â(k)=g(|k|) P_σ(k)e, g≥0 smooth compact bump u prstenu i P_σ=(Π_k+σ i \hat k×)/2. P_σ(-k)=overline(P_σ(k)), i k×P_σ e=σ|k|P_σ e. |P_σ e|=sqrt[(1−(n·e)²)/2]; njegov max / sphere mean je 4/π<2. Zato K=2 dopušta ovu cijelu smooth trodimenzionalnu obitelj, a skalarna normalizacija g daje bilo koji pozitivan A. Takav a je Schwartz, finite-energy i nije 2D ni periodički podatak. Suprotna helicity može biti u h.

## 2. Puni residual toplinske reference na R³ (nema odsijecanja)

V(t)=exp(tΔ)a uz unit ν, A norm i δ prsten. Tada
M(t)=||V||_{χ^0}≤A exp[−(1−δ)²t],
||V||_{χ^1}≤(1+δ)A exp[−(1−δ)²t],
||V||_{χ^{-1}}≤A/(1−δ) exp[−(1−δ)²t].

Puni NS operator N(u)=Π(u×curl u)=−Π[(u·∇)u]. Za istu helicity u referenci, symmetrized convolution, k=p+q:
\hat N(V)(k) = σ/2 Π_k ∫ (|q|−|p|) \hat V(p)×\hat V(q) dp.
Nema promjene znaka proizvoljno, i Π cijeli pressure uključen. |a×b|≤|a||b| vrijedi i kompleksno (norma wedge). Za p,q u prstenu ||q|−|p||≤2δ i ≤|p+q|. Ovo drugo je važno oko k=0, gdje ne smijemo samo zamijeniti inverse weight s konstantom. Za kut θ između p,q:
|p+q|²=(|p|−|q|)²+4|p||q|cos²(θ/2)≥4(1−δ)²cos²(θ/2).
Cjeloviti χ^{-1} residual, bez preskakanja ikojeg izlaznog k, zato
R(t)=||N(V)||_{χ^{-1}}
≤ (1/2)∫∫ min(1,2δ/|p+q|)|V̂(p)||V̂(q)| dp dq
≤ [Kδ A²/(1−δ)] exp[−2(1−δ)²t].        (A)

Zadnji korak: za fiksni p integriraj q radialno preko cijelog dopuštenog prstena i angularno koristeći marginal ≤ K A/(4π). Točno ∫_{S²} sec(θ/2)dΩ/(4π)=2. Kut antipodalnog para je integrabilan, ne diskretno izbrisan; s originalnom min ogradom je i pointwise finite. A vrijedi čak i kada generirani izlazi padnu blizu nule ili izvan početnog prstena. V_t−ΔV=0, dakle potpuni Leray residual je upravo −N(V), ne Galerkin Δ. Geometrijski razlog malog reziduala je skoro isti curl eigenvalue, a ne ignoriranje nelinearnosti.

## 3. Simetrična geometrijska konstanta i stvarni CORE scalar contract

Neka w=v−V na glatkom prefiksu, E=||w||_{χ^{-1}}, D=||w||_{χ^1}. Za a,b∈C³ i e=k/|k|, neka a⊥=Π_k a, b⊥=Π_k b. Tada
|(e·a)b⊥+(e·b)a⊥|≤ |e·a||b⊥|+|e·b||a⊥|≤|a||b|.
Za samointerakciju ista konvolucija se upari p↔q, pa ||N(w)||_{χ^{-1}}≤(1/2)||w||_{χ^0}². Za miješani N(V+w)−N(V)−N(w) isti simetrični izraz bez dodatne polovine daje ≤ M||w||_{χ^0}. Ovo je jednostavna egzaktna konstanta 1/2; ne koristimo potencijalno jaču vanjsku paired estimate 77/200 u ovom certifikatu. Cauchy ||w||_{χ^0}²≤E D. Na svakom stvarnom glatkom prefiksu puna jednadžba u Fourier prostoru i regularizirana norma daju

E' +(1−E/2)D ≤ M sqrt(E D)+R.            (B)

Promijeni varijable x=E/2, d=D/2. Tada
x' +(1−x)d ≤ 2m_C sqrt(xd)+f_C,
m_C=M/2, f_C=R/2.                      (C)

Ovo je TOČNO scalar contract CORE ns_residual s coefficients self=1, reference cross=2. Ni jedna izmjena CORE solvera/auditora. g1 za referencu je ||V||_{χ^1}/2. Na terminalnom kraju T=5 iz auditiranog x(T) i gornje reference provjeravamo x(T)+||V(T)||_{χ^{-1}}/2<1, tj. **||v(T)||_{χ^{-1}}<2**. Na početku x(0)≤η/2.

Native first-touch provjera drži x ispod barijere na svakom CIJELOM intervalu; positive viscous reserve daje ∫d fini. Zato postoji kontinuirano glatki prefiks do T: H^s lokalna egzistencija i kriterij nastavka iz ∫||∇v||∞dt≤∫||v||χ¹dt (standardna H^s energijska procjena, s>5/2). Nakon terminalnog strogog ulaza self inequality x_full'=≤−(1−x_full)d_full čuva mali x_full i daje konačnu χ¹ vremensku integraciju na svakom sljedećem prefiksu. Time su (A) kao ANALITIČKI PUNI PDE premise + (C) strogi native audit + continuation stvarni globalni dokaz za navedenu R³ klasu. CORE sam po sebi namjerno izvještava continuum_R3=UNKNOWN jer audit ne provjerava PDE premise. Ne mijenjamo taj status: certifikat je conditional scalar implication, a PDE premisa dokazana je ovdje odvojeno.

## 4. Općeniti analitički rezultat: svaki konačni A uz dovoljno uzak radijalni prsten

I bez računala, na barrieri E≤1/2, Young M√(ED)≤D/2+M²E/2. Iz (B), E'+D/4≤M²E/2+R. Prema (A), ∫_0∞ M²/2≤A²/[4(1−δ)²], ∫_0∞R≤Kδ A²/[2(1−δ)^3]. Strogi uvjet
[η+KδA²/(2(1−δ)^3)] exp[A²/(4(1−δ)²)] < 1/2            (D)
jamči E ostaje ispod barijere i ∫D finite bez resetiranja. Referenca termalno daje ∫χ¹ fine, pa globalni nastavak. Za SVAKI konačni A i K dovoljno mala δ>0,η>0 postoji, klasa je neprazna. Ova tvrdnja ne znači da je svaki početni podatak bilo koje amplitude regularan, nego da postoje cijele eksplicitne troosne obitelji s proizvoljno velikim početnim χ^{-1} i proizvoljno malim nelinearnim residualom zbog geometrije. Poznatu literaturu o large-data near-Beltrami obiteljima ne proglašavamo nadmašenom niti novost/optimalnost tvrdimo. Native adaptivna integracija dolje traži korisnije granice od jednoga grubog (D).

## 5. Stvarni CORE 0.41.25 rezultati (hash-bound, provjera iznova)

Nepromijenjeni CORE source na main c9d6be33a253e60a653e8753da7094dc43e31e0b: ns_residual.run i ns_residual_audit.audit, uz exact contract/checkpoint/runtime/NHC JSON. Lokalno su učitane originalne datoteke i byte-for-byte Git blob SHA provjeren. Nije izvršavan periodički DNS CAPTURE kao dokaz R³. Ovaj work koristi rezidualnu route prethodno uvedenu u CORE, uz najnoviju integraciju 0.41.25. 
Provenance originalnih blobova:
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
Generator source SHA256: aeb6eec0cc8a303d7e8f8ce2c3e12b09cc43e1906cd24e96ff6cc765bfeec84f. Native task je source-bound (source.domain=R3, norms=full_chi_euclidean). Cijeli interval podijeljen u 64 source slabova; Core dodatno adaptivno dijeli po potrebi. Svakom slabovu t_i bound exp(−a t_i) iz recipročne točne pozitivne Taylor sume do 32 i integer upward rounding 10⁻³⁰. Constants m2, f, g1 na cijelom slabovu prema (A)–(C), nikad sampled. Native rounding 10⁻¹⁸ i nezavisni replay certificate. Za A16 numeričke JEDINICE skalirane ν'=10000, a_t=T/ν', polje normirano s ν', norm X raspon 1/ν', matematički ista jedinična klasa. Ne mijenja se fizička viskoznost problema niti se time širi klasa; f,m² i vrijeme se koordinirano množe ν'² i dijele ν', x i d množe ν'. Native rounding u tim jedinicama postaje finiji relativno. A16 nominal T=5 se provjerava t'=1/2000, a nulti mode i svi izlazi i dalje u analytic R³.

Svi redovi K=2 i η=δ. Physical class amplitude ||a_phys||χ⁰≤A νκ, h bound η ν, središnji prsten κ(1±δ). U tablici zadnji broj je verified ||u(T)||χ⁻¹/ν (siguran prag 2).

| A | Relativna δ | Dopušteni η | CORE accepted panels | Krajnja χ⁻¹/ν ograda | Ishod |
|--:|--:|--:|--:|--:|--|
| 2 | 1/20 | 1/20 | 64 | 0.639628520 | PASS |
| 4 | 1/300 | 1/300 | 64 | 0.919484769 | PASS |
| 6 | 1/20000 | 1/20000 | 64 | 0.679945438 | PASS |
| 8 | 1/3000000 | 1/3000000 | 66 | 0.665520613 | PASS |
| 10 | 1/1000000000 | 1/1000000000 | 71 | 1.423606298 | PASS |
| 12 | 1/10000000000000 | 1/10000000000000 | 78 | 0.284802962 | PASS |
| 14 | 1/100000000000000000 | 1/100000000000000000 | 88 | 0.450119726 | PASS |
| 16 | 1/10000000000000000000000 | 1/10000000000000000000000 | 97 | 0.205040983 | PASS |
| 4 | 1/200 | 1/200 | 25 | — (partial) | UNKNOWN |
| 16 | 1/1000000000000000000000 | 1/1000000000000000000000 | 73 | — (partial) | UNKNOWN |

8 od 8 izabranih strogo admissible klasa prolaze. Dvije šire kontrole za A4 i A16 stanu na djelomičnom envelopeu, NEMA terminalne entry ograde u tim redovima i UNKNOWN nije neregularnost. U A10 terminalna fizička entry ograda 1.4236063<2; A16 0.20504098<2. Svi pozitivni certifikati neovisno replayani originalnim Core auditorom. 
Native audit izvještava `CONDITIONAL_ENVELOPE`, `enclosure_premises: NOT_VERIFIED_BY_THIS_CHECKER`, `continuum_R3: UNKNOWN`; PDE provjerena analitičkim (A)–(C), a glatki nastavak u §3. Nije provedena periodička simulacija ili testirani finite-grid subset ove klase.

### Stvarno izvan prethodnih dovoljnih pragova

Za primjer s h=0, ||a||χ⁰=A točno i radialni prsten, A/(1+δ)≤||a||χ⁻¹≤A/(1−δ). Za A4,6,...16 začetna χ⁻¹/ν norma može biti iznad 2 i iznad prethodnog paired praga 20/77 pri ν=.1 (tj. 200/77 u mjeri χ⁻¹/ν). Svi imaju dokazano finite-time entry, ne uvjetovanje početnog polja malom χ⁻¹ normom.
Prsten ima Lebesgue volumen Vδ=8πδ(1+δ²/3). Cauchy i Parseval za h=0: U=||a||₂²≥(2π)³ A²/Vδ, Z=||∇a||₂²≥(1−δ)² U. Stoga UZ≥(1−δ)²[(2π)³A²/Vδ]² u unit ν=κ=1; u fizičkoj mjeri UZ/ν⁴ isti skalno invariantni broj. Za A4, δ=1/300, minimum već iznad 2×10⁹, višestruko iznad README produktnog sufficient praga 11,038,748 (nije tvrdnja da su svi drugi kriteriji regularnosti promašeni). C=||Λ^{1/2}a||₂²≥(1−δ)U također daleko iznad prethodnog complementary critical basin smallness. Dakle certificirani su stvarno dodatni otvoreni perturbation tube oko helical reference. Mala perturbacija je u χ⁻¹ i može imati bilo koje dopuštene frekvencije.

## 6. Reprodukcija i kanonska klasifikacija

Iz root repozitorija, koristeći stvarni CORE (ne kopiramo solver):
```sh
ROOT="$PWD"
cd research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/r3_helical_shell_core
PYTHONPATH="$ROOT/runtime/core:$ROOT/runtime/core/physics/genesis_bundle/DRNAS_GENESIS_0_13" python3 r3_shell_core.py --out replay
```
`cases.json` sadrži 8 PASS i 2 UNKNOWN kontrole. `certificates/<id>/task.json`, `residual_certificate.json`, `verdict.json` i `residual_audit.json` su native source tasks, exact rational certs, independent audit input/output. Ponovno pokretanje radi iz novih kontrolnih točaka; stari PASS ostaje sačuvan.

Predloženi class registry label: R3-HELICAL-SHELL-SAFE(A,δ,η,K,σ,κ) s dovoljnim (D) ili validnim native entry certifikatom. Obuhvaća sve fizički dopuštene reference u klasi, noseći proizvoljne rotacije/translacije i oba globalna heliciteta. Povećanjem A traži se tanji prsten ili pooštravanje rezidualnog i propagacijskog računa, ne čisto povećanje tvrđenog broja. Mješovita helicity s velikim poremećajem, širok prsten ili nespoznata angular distribution ostaju UNKNOWN ovom metodom. Ne postoji automatski prijenos periodičke 1/7 klase na R³. Ovim korakom je registriran drugačiji, stvarni continuum safe family; sljedeći smjer je zadržati **zajednički signed curl residual** preko više preklapajućih heličnih prstenova i time proširiti tanju shell klasu (potpuna konvolucija, uključujući zero-near outputs). Opća globalna regularnost ostaje otvorena; nema ¾D₃ potrošnje.
