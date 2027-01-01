# Potpisani pozitivni P i rotacijski propagator: dvije uže globalne mete

Na temelju f398110 (međurekordni blokovski prag) i ff9053b (amplitudni donji prag), puni neforsirani inkompresibilni 3DNS na glatkim prefiksima R³. Puni tlak, sve tri osi, viskoznost i transport. Bez trošenja 3/4 D3. Niti jedna nova dovoljna gornja ograda ovdje nije dokazana.

## 1. Za rast enstrofije dovoljan je pozitivan skalar, ne norma četiri komponente

A=grad u, S=sym A, omega=curl u, r=|A|, P=omega·S omega, q=tr A², H=D²p, -Delta p=q. Freeze lambda=lambda'_j=K(2R_j)²/nu³ kao prije; na kasnom rekordu r<=lambda. Neka f_j=P/(r²+lambda²)^(3/2), f_j je PRVA komponenta G. Nije jedna prostorna os; P kontrahira puni S sa svim komponentama omega. S^P_j=sup_{I_j,x}(f_j)_+.

P_+<=C r³ i P_+= (f_j)_+(r²+lambda²)^(3/2) daju
P_+/r² = P_+^(1/3)(P_+/r³)^(2/3)<=C lambda (f_j)_+^(1/3)
(s nulom definirano na r=0). Točna enstrofijska jednadžba Z'=integral P - nu||grad omega||² daje Z'/Z<=C lambda (S^P_j)^(1/3). Integriraj na posljednjem prolazu od R_j do 2R_j, gdje Z>=R_j; lambda|J_j|<=C X_j. Stoga
**S^P_j >= c X_j^-3.**                                             (A)
Nema pretpostavke pozitivnosti q, rotacije, tlaka ili pojedinoga člana S.

L=D_t-nu Delta. L f_j je prva komponenta punoga izvora Rcal_G iz ranijeg rada. Za eksplicitni potpis, L P=|S omega|²-omega·H omega -2nu sum_a[(partial_a omega)·S(partial_a omega)+2(partial_a omega)·(partial_a S)omega]. L r²=-2 A:(A²+H)-2nu sum_a|partial_a A|².
Za w=r², beta(w)=(w+lambda²)^(-3/2):
L f=beta L P+P beta' L w-nu P beta''|grad w|²-2nu beta' grad P·grad w.
Ovo je puna geometrija, puni Hessian, svih 3 viskozna lanca, bez odvajanja nezavisnih osi. Isti fizički H ulazi u dva člana, njihov združeni potpis H:[-beta omega tensor omega +3P(w+lambda²)^(-5/2) S].

B^P_j=||(f_j(t_j))_+||∞, C^P_j=sup_{t,x}[integral_{t_j}^t U(t,s)(L f_j)(s) ds]_+.
Pozitivan skalarni propagator U daje S^P_j<=B^P_j+C^P_j, C^P_j<=C_j (stari vektorski signed odziv). Na stvarnom skoku f_{j+1}=a_j f_j sa 1/64<=a_j<=Q0, pa B^P_{j+1}<=Q0 S^P_j. Prethodni dokaz (f398110) sad vrijedi s manjim C^P_j, S^P_j, B^P_j, odnosno L^P_j=S^P_j-B^P_j. Stoga dovoljan globalni uvjet postaje samo
**C^P_j <= C [(1+j) log(2+j)]³/R_j³**, odnosno prethodni enlarged-block prag za C^P.
Nije potrebno dokazati da q omega kanali imaju malu normu zasebno. Na istom primatelju sa stvarnim skalnim multiplikatorima, W_P=M_P^+−M_P^- gdje M_P^± su integrali pozitivnog i negativnog dijela L f_j kroz submarkovsku jezgru iz f398110. Negativni dio ne uklanjati. To je matematički slabiji dovoljan uvjet, ali još otvoren.

## 2. Egzaktno uklanjanje reverzibilne izotropne tlačno-geometrijske razmjene

U materijalnoj reakciji P izotropni dio Hessiana H_iso=−(q/3)I daje +q|omega|²/3. Za q vrijedi L q=−2 tr A³−2 A:H−2nu sum_a tr((partial_a A)²), a tr A³=tr S³+(3/4)P (Omega²=(omega tensor omega−|omega|²I)/4, tr S=0). Zato q prima egzaktni −3P/2 geometrijski povrat. Ostali izvori P,q,omega ostaju. U G0=(P,c q omega), c=sqrt(2)/3, zajednički par daje točno
(q|omega|²/3, −(3/2)c P omega) = J(omega) G0,
J(omega) = [[0,b^T],[-b,0_3]], b=omega/sqrt(2).
J je realno antisimetričan, J^T=-J. Nema dijeljenja omega, vrijedi kroz nule. Normalizacija G=beta(w)G0 je skalarna; par JG se pojavljuje u beta L G0 bez promjene, a ostali članovi chain-rule ostaju u Rcal_rem. L beta nema izotropni tlak u A:H jer tr A=0. Dakle
**(D_t−nu Delta−J(omega)) G = Rcal_rem := Rcal_G−J(omega)G.**             (B)
Ovo je egzaktan split, ne uklanjanje fizičkoga tlaka niti zamjena u. U svim prostornim osima JG·G=0; izotropni q/P par sam ne mijenja normu G, samo preusmjerava R⁴ vektor. Ostavlja se puna devijatorska tlačna reakcija, geometrija i svi stvarni viskozni članovi, uključujući derivacije beta. Isto nema tvrdnje da svi ostali tlačni članovi koče.

Na glatkom prefiksu neka V(t,s) bude vektorski linearni propagator L−J duž istoga u, sa stvarnim omega. Za homogen Y: (D_t−nu Delta)|Y|²=−2nu sum_a|partial_a Y|². Kato preko regulariziranog |Y| daje
**|V(t,s)Y_0|(x) <= U(t,s)|Y_0|(x)**,
isto Lp kontrakcije i Nash L1→∞ dominacija. Uvedi stvarne multiplikatore a_j nakon svakog rekorda, ponovno dominacija istom pozitivnom skalarnom jezgom K_{j,i}; nema nove disipacijske rezerve. Normirani skok i starosna/prijelazna kontrakcija vrijede identično. Duhamel sada koristi samo Rcal_rem:
G_j(t)=V(t,t_j)G_j(t_j)+integral V(t,s) Rcal_rem(s) ds.
C^rot_j=sup norm ovog signed integrala. S_j<=B_j+C^rot_j, pa cijeli f398110 superkvartični prag i kritični log sufficient upper vrijede s C^rot_j. Nije garantirano C^rot<=C (novi propagator; stare signed reakcije možda su se slučajno poništile), ali partner JG nije samostalan izvor obnove. Njegov se rad ne broji dvaput.

Dodatno, za izvor i i konačni receiver j: pozitivni jumped kernel K_{j,i}<=Q0^(j-i) K_u(t,x;s,y) jer se svaki a<=Q0 može ispustiti iz pozitivne kompozicije. I za V-jumped normu vrijedi ista dominacija. Zato stari dio do s<=t−L ell_i²/nu omeđen je C Q0^(j-i) L^(-3/2)(1+X_i) koristeći prethodnu L1 reakcijsku ogradu. Oštrije na cijelom završenom rastućem rekordu: |DG|<=Cr²/lambda³, |D²G|<=Cr/lambda³. Puni H ima ||H||₂=||q||₂<=C lambda||A||₂; ||r²||₂<=lambda||A||₂. Stoga ||Rcal_G||₁<=C Z/lambda+C nu||grad A||₂²/lambda². Egzaktni enstrofijski saldo na dovršenom rastućem rekordu daje nu integral ||grad A||₂² <= integral P <=C lambda integral Z. Dakle integral ||Rcal_G||₁<=C lambda^-1 integral Z<=C ell_i³ X_i. To je obična stvarna enstrofijska jednadžba kao gornja procjena, ne apsorpcija dodatnog člana 3/4 D3; isti račun ne zbrajamo s entropijskim. Vrijedi i za Rcal_rem: |JG|<=C r^4/(r²+lambda²)^(3/2)<=C r²/lambda (r<=lambda). Starosni cap se tako poboljšava na **C Q0^(j-i) L^(-3/2) X_i** za dovršeni rekord i, posebno, za svaki njegov stari dio. To pokriva starosni i međurekordni prigušivač, NE daje potrebni R_j³-ponderirani upper za sve grane.

## 3. Kako odvojiti unutarrekordni i međurekordni gubitak na istom receiveru

Za stvarne K_{j,i}, neka B_i bude potpisani vektor odziva iz i-tog rekorda na jednom (t,x), M_i=integral K|Rcal_i|. W=sum_i B_i, M=sum_i M_i, z_i=B_i/M_i na M_i>0, p_i=M_i/M, z=W/M. Točno
**1−|z|² = sum_i p_i(1−|z_i|²) + sum_i p_i|z_i−z|².**                (C)
Dokaz: drugi član = sum p_i |z_i|²−|z|², jer z=sum p_i z_i. Oba nenegativna iz pozitivnosti i |B_i|<=M_i. Prvi gubitak je unutar izvora svakog rekorda, drugi je neslaganje njihovih konačnih odziva. Nema neovisnih receivera. Za V iz (B) ista algebra uz M_i propagiran skalarnom dominirajućom jezgrom; z_i uključuju stvarne rotacije, ne samo sirove smjerove Rcal_rem. (C) je vrijedan i za diskretni operator koji egzaktno čuva dominaciju. Za spektralne promatrače bez pozitivnosti ne deklarirati oba člana nenegativnima.

## 4. Stroga prepreka prejakom očekivanju: proizvoljno mnogo konačnih obnova u legitimanom 3D polju

U periodičkom prostoru, odaberi ortogonalne cijelobrojne vektore k=(1,1,1), l=(1,-1,0), n=(1,1,-2)=k×l, e1=k/sqrt(3), e2=l/sqrt(2), e3=n/sqrt(6).
X=k·x, Y=l·x. Egzaktni 2D3C Euler:
v(t,x)=e1 sin Y+e3 sin(X−sqrt(3)t sin Y).
Sva tri kartezijanska člana brzine aktivna, e2 komponenta u vlastitom okviru nula; nije generički 3D. Puni q=0 jer je grad v u ovom ortonormalnom okviru oblika [[0,U_y,0],[0,0,0],[w_x,w_y,0]], pa puni tlak konstanta. Derivacije U_y=sqrt(2)cos Y, w_x=sqrt(3)cos theta, w_y=−sqrt(6)t cos Y cos theta. Z/V=5/4+3t²/4, P=−U_y w_x w_y=6t cos²Y cos²theta >=0. Prvi J udvostručenja na t_j=sqrt((5/3)(2^j−1)), bilo koji konačan J. Na X=Y=0, P=6t, r²=5+6t². P/(r²+lambda²)^1.5 raste uz zamrznuti lambda ako lambda²+5>12t². U granici velikog lambda ovom P odgovara globalni peak (derivacije po cos² Y i cos² theta pozitivne na jediničnom kvadratu za dovoljno velik lambda).

Ovaj Euler nije viskozni NS, ali za svaki fiksan konačan J isti početni glatki shear u viskoznom NS v_eta, eta→0, ostaje u exact 2D3C invariantnoj klasi: U_eta je heat u Y, w_eta je linearni advection diffusion u (X,Y) s U_eta. Na svakom fiksnom vremenskom intervalu v_eta→v_0 u C^k za svaki fiksni k: oduzmi egzaktni glatki Eulerov vektor, koristeći linearnu pasivnu jednadžbu w i glatke, uniformno ograničene derivacije U_eta, standardni diferencirani L2 energy/Gronwall daje O(eta) u svakom fiksnom H^m, a Sobolev u C^k. Prvi prelazi pragova stabilni su jer Euler Z ima strogo pozitivan izvod na svim t_j>0. Za fiksni nu>0 uzmi u_a(t,x)=a v_{nu/a}(a t,x): puno NS s istim nu; a→∞. U normiranju po R_j, lambda_j/a→∞. Nakon skaliranja zajedničkom konstantom lambda_j³/a³, f_j approacha Euler P na svakom zamrznutom intervalu. Stvarni peak na kraju svakog od J rekorda strogo veći od početka, za dovoljno visok a. Ovo dokazuje da nikakav univerzalni konačan broj obnova, neovisan o početnom polju, nije moguć. Štoviše, u Eulerovu shear limitu duž bilo koje materijalne trajektorije ostaju cos²Y i cos²theta konstantni. P je nenegativan linearan u t, r²=alpha+beta t² (alpha,beta>=0), pa uz dovoljno velik zamrznuti lambda materijalni izvor normaliziranog P nenegativan na cijelom fiksnom prefiksu. Ostale tri G komponente su nula. Sve doprinose, kroz svaki pozitivan skok, vidi isti receiver u istom P smjeru: kutni gubitak je nula kad ukupni izvor nije nula. U skaliranom viskoznom limitu eta=nu/a, uz zajedničku normalizaciju lambda_0³/a³, puni izvor i njegov normirani G konvergiraju tom glatkom Eulerovu izvoru (sa skalnim težinama 64^(-j)); na fiksnom prefiksu U_eta se približava stvarnom Euler transportu. To se za glatku početnu funkciju i glatki izvor dobije oduzimanjem riješenog linearno-transportnog rješenja i max principom, a |source| se aproksimira uniformno glatkim funkcijama ako je potrebno. Skokovi se približavaju 1/64 i prijelazna vremena konvergiraju. Zato je koherencija proizvoljno blizu 1 kroz svaki unaprijed odabran konačan broj rekorda za odgovarajući glatki NS početni uvjet. Ne postoji univerzalni pozitivni međurekordni kutni gubitak za originalni full-source prikaz samo iz navedenih općih uvjeta. Ne isključuje uniformnu all-branch procjenu s konstantama koje ovise o početnom u, niti daje jedan beskonačan put. Nije suprotan globalnoj regularnosti niti je R³ konstrukcija. Mala glatka, stvarno 3D solenoidalna perturbacija zadržava konačne stroge nejednakosti kontinuiranom ovisnosti glatkog rješenja do fiksnog konačnog T; numerički test ispod koristi upravo takvo puno polje s nenultim tlakom.

## 5. NEMESIS: višerekordni test na stvarnom punom perturbiranom 3D polju

Periodički fizički pravokutni fundamentalni prostor u gore zadanom ortonormalnom okviru, stranice 2pi/sqrt(3), 2pi/sqrt(2), 2pi/sqrt(6), volumen (2pi)^3/6. Puni Fourier Leray Galerkin solver u sve tri prostorne koordinate, ne invariantni 2D3C solver: u=e1(sin Y+eps cos Z)+e2 eps(sin X+sin Z)+e3 sin X gdje Z=n·x, eps=.002, nu=1e-5. Svih 3 fizičkih komponenti, nezavisna Z varijacija i nenulti q/H. Bez resetiranja u, bez forcinga, 2/3 cut u svakoj koordinati. Main run N=12×96×12, Q=18×144×18 (Q_i>4K_i), dt=.02 i .01. Independent spatial velocity-only control N=18×128×18, dt=.01. First-hit records are discrete time nodes, not interval-certified crossings; exact analytic Euler base above is not this numerical perturbation.

Physical source computed by exact normalized polynomial derivatives in all 3 axes; full q pressure Poisson and H, all viscosity chain terms, independently evaluate velocity Galerkin defect e=ut+u·grad u+grad p−nu Delta u. Independent source chain comparison DG[At+advA−nu Delta A]+vis vs R_phys+R_e. To avoid extremely small numbers, all G and source vectors multiplied by one CONSTANT lambda0³ (not time-dependent rescaling, not rescaling velocity). R0=51.67774792603329, lambda0=1.068235852282655e19. Actual lambda_j=lambda0*4^j. G reported in raw JSON is G times lambda0³; actual values can be recovered exactly by division. The true natural ell_0=9.675344225829142e−13, ell_4=6.047090141143214e−14, far below observation grid. At each record/substep retain true computed multiplicative a_j(A) (rounds to 1/64 at this enormous lambda), same actual jump on each stored vector and its magnitude envelope, no dynamics reset. Retain all source records, not just independently selected maxima. Same receiver x maximizing actual |G| in each discrete time; a second receiver maximizing total observed physical response also recorded. Signed physical/e/passive and within/between exactly as (C). The projected velocity residual is separate from physical source. Positive response observer (upwind all three axes and central diffusion, SSPRK2); CFL enforced by subcycling, row weights nonnegative. It is numerically diffusive; max observer reconstruction error is measured, not suppressed or charged to physics. Time-refinement and spatial velocity controls are distinct from observer convergence.

Rotation-aware replay uses the same native velocity solver and all same physical terms but forms Rrem=Rphys−JG. Advance passive, e and each record contribution by positive observer plus Strang pointwise exact orthogonal rotation exp(h J), with endpoint b=omega/sqrt(2). Magnitude envelopes do not rotate. For b!=0 with unit n=b/|b|, scalar z and vector w, rotation maps z' = z cos(theta)+(n·w) sin(theta), w'=w+n[(cos(theta)−1)(n·w)−z sin(theta)], theta=h|b|; zero b gives identity. Thus each stage preserves norm domination and all record contributions share same velocity, jumps and rotation. Piecewise linear source interpolation; no use of JG as independent positive forcing. Rrem replay coherence denominator is DIFFERENT from the original full-source denominator. It need not be smaller; reduced coherence is not itself extra energy destruction. Compare actual signed response, absolute envelope and error separately.

Reproduction:
```
python replay.py --out primary.json
python replay.py --dt .01 --out half.json
python native_control.py --out spatial.json
python rotation_replay.py --J 4 --out rotation.json
python rotation_replay.py --J 4 --dt .01 --out rotation_half.json
python rotation_replay.py --J 3 --Q 24 144 24 --out rotation_q24.json
```

Record diagnostics at discrete pre-jump, original full-source; error = global positive-observer reconstruction sup relative to Gmax. Coherence at actual peak receiver (not separate maximum). H sup calculated in physical coordinates. X and natural response in raw data.

| completed record | dt | hit t | Z/Z0 | coherence | within loss | between loss | observer error % | H sup | e-source sup / physical-source sup |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | 0.02 | 1.3 | 2.0137174 | 0.99999841 | 3.1861808e-06 | 0 | 11.522 | 0.03579 | 0.0044519 |
| 2 | 0.02 | 2.24 | 4.0086712 | 0.9999684 | 4.4875336e-05 | 1.8315198e-05 | 16.818 | 0.074621 | 0.011808 |
| 3 | 0.02 | 3.42 | 8.0066484 | 0.99814771 | 0.0012067978 | 0.0024943483 | 21.497 | 0.32141 | 0.039069 |
| 4 | 0.02 | 5.02 | 16.059433 | 0.94660098 | 0.037438424 | 0.066508156 | 28.533 | 1.674 | 0.25432 |
| 5 | 0.02 | 7.1 | 32.163036 | 0.4405446 | 0.78100581 | 0.024914652 | 53.566 | 109.11 | 2.0183 |
| 1 | 0.01 | 1.3 | 2.0137174 | 0.99999841 | 3.1854437e-06 | 0 | 11.525 | 0.03579 | 0.0044519 |
| 2 | 0.01 | 2.24 | 4.0086712 | 0.99996842 | 4.485119e-05 | 1.8309968e-05 | 16.819 | 0.074621 | 0.011808 |
| 3 | 0.01 | 3.42 | 8.0066485 | 0.99814787 | 0.0012065366 | 0.0024942963 | 21.498 | 0.32141 | 0.039069 |
| 4 | 0.01 | 5.02 | 16.059434 | 0.94659884 | 0.037442444 | 0.066508191 | 28.533 | 1.674 | 0.25432 |
| 5 | 0.01 | 7.09 | 32.042659 | 0.37597554 | 0.83166637 | 0.026976026 | 54.438 | 103.83 | 2.0433 |

Original first 3 records remain highly coherent at tested receivers; fourth drops to .94660, mixed within and between mismatch. Fifth late observer error >53%, e source sup twice physical source sup, spatial control changes crossing 7.09 to 7.03 and has 3.85% enstrophy at the boundary of retained modes: **REFINE**, cannot certify fifth coherence (not time-converged at different crossing/receivers). At fourth max-actual-G receiver total physical coherence .94660, but receiver maximizing physical response has .99416; do not conflate. Same-receiver angle share is essential.

Rotation-aware diagnostics at same actual peak receiver on identical velocity, not changing underlying field.

| completed record | observer Q | dt | hit t | coherence | within loss | between loss | observer error % | physical norm (scaled) | absolute envelope (scaled) |
|--:|:--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | 18x144x18 | 0.02 | 1.3 | 0.53898306 | 0.70949727 | 0 | 10.981 | 7.8680362 | 14.597929 |
| 2 | 18x144x18 | 0.02 | 2.24 | 0.27067329 | 0.66627261 | 0.26046336 | 14.82 | 0.21500691 | 0.79434104 |
| 3 | 18x144x18 | 0.02 | 3.42 | 0.13525877 | 0.89078729 | 0.09091777 | 15.144 | 0.0052484262 | 0.038802852 |
| 4 | 18x144x18 | 0.02 | 5.02 | 0.082826557 | 0.97288681 | 0.02025295 | 14.696 | 0.00012447246 | 0.0015028086 |

At fourth record the rotation-aware physical return scaled norm .00012447246 is comparable to actual Gmax .00012475487, but its source norm envelope is .00150280859, hence ratio .08283. This is not a reduction of the actual physical response by 91.7%; it is strong cancellation in the new covariant source representation. In the baseline observer total physical return norm .00010048043 with M=.00010614867. Original peak-receiver reconstruction error 18.28% (global 28.53%) reduces to 2.32% (global 14.70%) under exact skew propagation, without changing velocity. At third record the peak receiver error goes from .744% to .122%. The rotation-aware source includes signed orthogonal returns through the full actual history. The raw per-record signed P components change signs for old cohorts; they are not independent maxima. The larger absolute envelope is counted once, and no energy is claimed lost by J.

Natural scale values: X_j ranges 4.65e18 to 2.07e21 (expensive branch B), and G physical peak first record 6.46e−57. The test's measured R_j³*new-physical-response-sup/[(1+j)log(2+j)]³ falls from 2.68e−51 to 1.04e−56 in four records, slight fifth increase 2.31e−56 (REFINE). This is only the positive observer physical source response, not the continuum C_j; at this under-resolved theoretical worst-case natural scale the tiny ratio is not a universal bound. All relevant physical components are retained except that Galerkin and observer defects are explicitly separate.

Independent rotation controls:

| completed record | observer Q | dt | hit t | coherence | within loss | between loss | observer error % | physical norm (scaled) | absolute envelope (scaled) |
|--:|:--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | 18x144x18 | 0.01 | 1.3 | 0.53891023 | 0.70957576 | 0 | 10.984 | 7.8666044 | 14.597244 |
| 2 | 18x144x18 | 0.01 | 2.24 | 0.27062302 | 0.6663862 | 0.26037698 | 14.824 | 0.21496177 | 0.79432182 |
| 3 | 18x144x18 | 0.01 | 3.42 | 0.13519609 | 0.89083105 | 0.090890966 | 15.15 | 0.0052459235 | 0.038802332 |
| 4 | 18x144x18 | 0.01 | 5.02 | 0.082741057 | 0.97290823 | 0.020245686 | 14.7 | 0.00012434209 | 0.0015027858 |
| 1 | 24x144x24 | 0.02 | 1.3 | 0.53899208 | 0.70948754 | 0 | 8.7971 | 7.8732158 | 14.607294 |
| 2 | 24x144x24 | 0.02 | 2.24 | 0.27081893 | 0.66621309 | 0.26044402 | 12.072 | 0.21506245 | 0.79411896 |
| 3 | 24x144x24 | 0.02 | 3.42 | 0.13500282 | 0.89065382 | 0.091120422 | 12.538 | 0.0052493515 | 0.038883274 |

PASS algebra and signed record accounting on all 5 full response controls: maximum full chain relative error <3.2e−14, variance identity error <5e−16; discrete triangle inequality no violation. Original and rotation-aware velocity same by construction. Time-refined fourth rotation coherence .082741 vs .082827, observation refinement at third .135003 vs .135259. REFINE continuum, global observer error still 12–15% in early rotation controls; fifth full field spatial tail unresolved. The physically reversible skew pair alone cannot create a norm, which is an exact theorem, not a numerical inference. The low coherence of remaining source does not prove all-branch quantitative global upper; it identifies a physically compatible signed mechanism to study. Test and formula (A) / (B) give two separate sufficient targets, not a combination of budgets. Global regularity OPEN; 3/4 D3 untouched.
