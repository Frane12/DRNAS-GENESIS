# Certificirani atlas legalnih 3DNS konfiguracija iz simuliranih podataka

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak GLOBAL_HIERARCHY_AND_TAIL_LIVENESS, COMPLETE_OUTSIDE_INITIAL_CLASS_REALIZATION i ROBUST_BASIN_REACHABILITY. Cilj je da simulacija služi kao provjerena referentna klasa stvarnih punih NS putanja, ne da definira „za sve” pomoću numeričke navike. Nema novog DNS-a u ovom izvještaju; izveden i izvršen egzaktan aritmetički gate. Bez ¾D₃.

## 1. Tri skupa, ne smijemo ih pomiješati

Za ν>0 i R³ neforsirani, X_S=Schwartz_σ (ili X=H^s_σ dovoljno visok), legalni početak uključuje cijelo u₀, ne samo njegove simulirane skalarne veličine. Puni fizički graf definiran je
    Gν(T)={(u₀,u): u₀∈X, T<T_max(u₀), u=Sν(·)u₀ na [0,T]}.
Tlak je p[u]=(−Δ)^−1 ∂ᵢ∂ⱼ(u_i u_j) do prostorne konstante. Samo cijeli graf predstavlja punu 3DNS dinamiku.

Za dobivene podatke d_j u stvarnim vremenima t_j i njihove stvarne mjerne/izlazne operatore A_j, tolerancije ε_j, matematički točan skup kompatibilnih početaka:
    X_data={u₀∈X: T<T_max(u₀), ||A_j Sν(t_j)u₀−d_j||≤ε_j za sva j}.
Ovo je podskup svih legalnih početaka, ne univerzalna zamjena za X. Ne tvrdi se da su neki nesimulirani oblici nelegalni niti da svaki brojčano dobar fit zadovoljava pune jednadžbe. Finito mnogo podataka nije injektivna identifikacija cijelog polja.

Naš alat je *certified simulation tube*: reference w(t) rekonstruirane iz stvarnog DNS zapisa ili analitički opisane, s potpisanim punim rezidualom te rigorozno omeđenom početnom pogreškom. Atlas svih validnih cijevi pokriva graf stvarnih konačnih glatkih prefiksa; konačna kolekcija stvarnih DNS zapisa pokriva samo certifikabilne podklase. Ne miješati fizičke parametre, pravu domenu i periodični model.

## 2. Puni rezidual, bez opravdanja samo na uzorkovanim frekvencijama

Rekonstruirati w(t,x) po cijelom promatranom intervalu, solenoidalno. Ako raw zapis nije solenoidalni, uporabi egzaktni Leray i povuci razliku od raw zapisa u ogradu pogreške mjerenja; nije dopušteno pretpostaviti div=0 samo zato što je numerički mali. w može biti kontinuiran, po dijelovima diferencijabilan u t, bez neobračunatih skokova. Puni rezidual
    r=w_t+ν Lw−N(w), N(w)=−Π[(w·∇)w], L=−Δ.
Ako je w interpolirani Galerkinov solver: rezidual ima i neregistrirani vanjski dio (I−P_N)N(w) i dt/interpolacijski defekt. Na čistom egzaktnom Galerkinovom toku r=−(I−P_N)N(w). To ne nestaje izvan reza zato što podaci imaju PASS na N. Evaluirati puni rezidual i visoke derivate r u H^5 (ili drugi dokazani normni kriterij). Tlak na isti način iz cijelog w; raw p_sim usporediti s p[w] u odgovarajućem gaugeu, ne izabrati samostalan p. Za T³ koristiti odgovarajući periodični projektor, Fourierovu normalizaciju i Sobolevljevu konstantu domene. N320 R³ ne slijedi iz periodičkog N320 zapisa. Fiksni originalni t=0 i puni podatak ostaju.

## 3. Nova H^5 cijev; prethodni H¹/H² gate nije dovoljan za sve lokalne reakcije

Radimo R³ unitarno Fourierovo normiranje, H^m težina (1+|k|²)^(m/2) u fiksnim koordinatama (može biti jednom normalizirana početna duljina). Za m≥2,
    ||fg||_{H^m}≤C_m ||f||_{H^m}||g||_{H^m},
    C_m=2^m(2π)^(-3/2)(∫(1+|k|²)^(-m)dk)^(1/2).
Izvod: √(1+|p+q|²)≤√(1+|p|²)+√(1+|q|²), zatim (a+b)^m≤2^(m−1)(a^m+b^m) i Young L²*L¹, Cauchy za L¹ Fourier normu. Isti bound za vektore i tenzorski produkt uz Frobeniusovu normu. Za m=5, integral ≤4π(1/3+1/7)=40π/21 (podijeli r≤1 i r>1), C₅²≤1024·5/(21π²)<36. Valjana konzervativna konstanta C₅=6. Ako uvedemo drugi fizički length scaling, transformira se i algebra konstanta; ne preuzimati 6 na periodičku mean normalizaciju.

h=u−w, H=||h||_{H^m}, D=||∇h||_{H^m}, W=||w||_{H^m}, ρ=||r||_{H^m}. Puni h_t+νLh=−Π div(w⊗h+h⊗w+h⊗h)−r. Leray ortogonalan na solenoidalnom h, komutira s H^m normom; sparivanje izvodi:
    (H²)'/2+νD² ≤ C_m(2WH+H²) D+ρ H
                 ≤ νD²/2 +[C_m²/(2ν)](2W+H)² H²+ρH.
Stoga, na H>0 (pri H=0 preko regulariziranog kvadrata i kontinuiteta),
    H′ ≤ [C_m²/(2ν)](2W+H)² H+ρ.
Ovo je granična pogreška stvarnog punog u, ne rezervni energetski fond niti rješenje izolirane skalarne fizike.

Odaberi barijeru δ>0. Dok H≤δ, c_δ=C_m²(2W+δ)²/(2ν). Iz H(0)≤e₀, Gronwall
    H(t)≤E_δ(t)=exp(∫₀^t c_δ)[e₀+∫₀^t exp(−∫₀^q c_δ)ρ(q)dq].
Ako VALIDIRANI E_δ(T)<δ, bootstrap do prve moguće granice daje puni jaki NS nastavak do T za SVAKI legalni u₀ u početnoj H^m kugli. H^m norm u≤W+δ uniformno omeđen, pa lokalni H^m teorem isključuje kraći maksimalni glatki kraj. Kompletno vrijeme [0,T], ne samo uzorkovani presjeci. Nema budućeg znanja o u; W i r su iz reference i njezine validacije.

### Egzaktni aritmetički solver za numeričke intervale, ne zahtijeva numerički eksp

Ako na stvarnom time cellu duljine Δτ imamo rigorozne rational upper bounds W_i,ρ_i, uzmi c_i=C_m²(2W_i+δ)²/(2ν). Po potrebi podijeli ćeliju na n=max(1,ceil(2c_iΔτ)) dijelova duljine h, c_i h≤1/2. Na odabranom dijelu:
    E_{i+1}=(E_i+ρ_i h)/(1−c_i h).
Dok H≤δ, sup H na tome dijelu ≤ E_i+c_i h sup H+ρ_i h, pa je gornja formula rigorozna; ako E_{i+1}<δ, prvi izlaz iz barijere nije moguć. Sve operacije su racionalne i vrijedi ne samo na krajevima. Pad gatea znači UNCERTIFIED, NIKAD fizikalni UNSAT.

[certify_h5_residual_tube.mjs](certify_h5_residual_tube.mjs) implementira BigInt rational propagation. Stvarno izvedeni testovi:
- legalna nulta R³ referenca w=0, ρ=0, ν=1, C5=6, H^5 početna kugla e₀≤1/100, δ=1/10,T=1: PASS s H≤1/82 tijekom T. Ovo je stvarno dokaziva klasa svih tih početaka, ne brojčana pretpostavka. Terminalno malo polje daje i safe basin.
- aritmetički zero-error control: H≤0; large-residual aritmetički fixture: UNCERTIFIED. Ove dvije su test aritmetike, ne certificirani NS archive.
Sirovi W_i,ρ_i moraju sami imati rigorozan vanjski dokaz iz reference. Gate ne može iz običnih decimalnih DNS logova proizvoljno proglasiti input bound.

## 4. Kako iz cijevi certificirati naši stvarni potpis i udaljenost od simuliranih podataka

m=5 jer kontrolira prostorne derivate do reda 3 u L∞ (5>3+3/2). Za svaki k≤3,
    ||∇^k h||∞≤(2π)^(-3/2)[∫ |ξ|^(2k)(1+|ξ|²)^(-5)dξ]^(1/2) H.
S konzervativnim konstantama i komponentnim tenzorima dobivamo rigurozne intervale u, ∇u, ω, ∇ω, ∆ω. Integrirali smo puni NS tangent, pa ne smijemo zamijeniti te ograde običnom vizualnom sličnosti.

Globalni momenti U,Z,A,M₆ kontinuirani u H^5: iz ||Λ^j h||₂≤H za j≤5 (j ovdje derivacije), razlike korijena normi ≤H. P₂,P₄ iz istog Leray operatora imaju explicit Lipschitz upper bounds iz C₅ i W,H, npr. |P₄(u)−P₄(w)| ≤ ||L²h||₂||N(u)||₂+||L²w||₂||N(u)−N(w)||₂; drugi faktor omeđen H⁵ produktom. Sign poređenja za G i F sve se računaju s intervalima naziva i potreban je pozitivan donji nazivnik; na skoro nultom u koristiti zaseban siguran bazen. Strogo nulti sign se ne može potvrditi tolerancijom; samo egzaktna simetrija/identitet ili dokaz nule. Ako interval siječe nulu, zadržati sve kompatibilne oznake, ne izmišljati jednu.

Puni tlak: Fourierova operatorna norma `p=R_iR_j(u_i u_j)` od tenzora do skalara je ≤1, jer je kontrakcija s unitarnim k⊗k. Zato
    ||p[u]−p[w]||_{H^5}≤C₅(2W+H)H
(u istom R³ konačnoenergetskom gaugeu); gradijent i Hessian slijede iz Sobolevljevih konstanti. Tlačni rad nije neovisni dof.

Aktivni maksimum i mogući handoff: ako ||ω−ω_w||∞≤e_ω, |M(u)−M(w)|≤e_ω. Svaki STVARNI maksimizator x u mora ležati u referentnoj zoni |ω_w(x)|≥M(w)−2e_ω. Na toj zoni rigorozno omeđi α=ξ·Sξ i g=α+ν ξ·∆ω/w uz gore navedene derivativne intervale i pozitivan donji |ω| na stvarnom vrhu. Ako je M(w) preblizu nuli ili se zone natječu s različitim predznacima, ne proglašavati fiksni L kod; intervalne mogućnosti idu u SAT. Ne pretpostaviti iste max lokacije, ni sign |ω_w| iz jednog grid node-a. Na R³ traži i rigorozni prostorni tail da se globalni maksimum ne sakrije izvan boxa. Periodični max ima svoj zatvoren domain.

Za mjerne operatore A_j (npr. Fourierov rez) s poznatom omeđenom normom, uvjet
    ||A_j w(t_j)−d_j||+||A_j|| E(t_j) ≤ ε_j
dokazuje da svi članovi te početne cijevi prate d_j. Za nonlinear opservacije koristiti njihova vlastita intervalna okruženja. Ovo je certificiran PODSKUP X_data, ne tvrdnja da su sve kompatibilne konfiguracije već identificirane.

## 5. „Za sve”: teorem točne obuhvatnosti svih legalnih glatkih prefiksa

Neka validna cijev bude w, validirani racionalni intervalni c_δ/ρ, e₀,δ,T s gate PASS. Set početaka C(w)={u₀∈X: ||u₀−w(0)||_{H^5}≤e₀}. Iz §3 svi imaju stvarni puni NS prefiks i u svakom t nalaze se unutar certificirane cijevi. Tlak i reakcije slijede iz njih, ne iz odvojene skalarne relaksacije.

Obratno, za svaki u₀∈X_S i svaki konačan T<T_max(u₀), njegova stvarna glatka putanja može se na [0,T] približiti solenoidalnim glatkim racionalno opisanim referencama w_n s
    sup_t||w_n−u||_{H^7}→0,
    ess sup_t||w_n′−u′||_{H^5}→0.
Dokaz: u∈C(H^7), u′∈C(H^5) na regularnom glatkom prefiksu; racionalna vremenska particija s linearnom interpolacijom točnih čvorova, pa aproksimacija čvorova u prebrojivoj gustoj solenoidalnoj H^7 familiji s pogreškom o(h). Puna nelinearnost i toplinski operator kontinuirani između tih normi, stoga sup||r_n||_{H^5}→0. W_n ostaje uniformno omeđen, početni e_n→0. Za bilo koji fiksni δ>0 gate prođe za dovoljno veliki n (integralna Gronwall granica→0; racionalne vremenske subdivizije uz dovoljno fine boundove također). Posebno tako dobivamo proizvoljno tanke validne cijevi stvarne glatke putanje, bez izostavljanja visokih frekvencija. Za opći H^5 u₀ (ne H^7) koristiti odgovarajući slabiji ili t>0 certifikat; ovdje je puna odabrana Schwartz klasa pokrivena. Ovo je matematički teorem postojanja validnog opisa, ne tvrdnja o dostupnom univerzalnom algoritmu odlučivosti za svaku realnu funkciju.

Tako, na razini finite-prefix grafa,
    Gν(T) = unija svih stvarnih prefiksa čiji početak pripada validnom C(w,T),
a za svaku validnu referencu certifikati su zvučni (ne mogu potvrditi nepostojeći puni NS nastavak). To nije definicija globalnosti kroz pretpostavku glatkoće nakon T_max; teorem pokriva svaki STVARNI regularni prefiks i ništa ne jamči o hipotetskom singularnom vremenu. Finito mnogo izvedenih simulacija pokriva samo dio ovih cijevi, ali možemo ih matematički širiti uz potpune reziduale. Ne isključivati legalni početak samo zato što se nije našao u postojećem atlasu.

Ako još terminalno
    [(||w(T)||₂+E(T))(||∇w(T)||₂+E(T))]^2 ≤ ν⁴ q_sig
s valjanim dovoljnim safe thresholdom, cijela klasa C(w) dokazano je globalna. Ovo je konkretni list SAFE u prethodnom kompaktno granajućem stablu. Da se zatvori "za sve", treba takav pokrov (ili drugi egzaktni argument za sve početke); ne tvrdi se da on sada postoji.

## 6. NEMESIS / CORE radni acceptance gate

Za svaki stvarno simulirani arhiv zadržati:
1. domena (T³ ili R³), ν, točan t=0, grid, dt, SHA, normalizacija, solenoidalna rekonstrukcija, raw-to-reference pogreška;
2. puni r u H^5 na cijelom vremenskom intervalu uključujući neresolved konvoluciju, W upper bounds, početni e₀, certificate δ,E;
3. H⁵ gate PASS/UNCERTIFIED + zasebni normni/pressure/geometry gateovi; starija H² kontrola ne potvrđuje automatski H⁵ ili L kodove;
4. stvarni 361-code sign intervali, nule i handoff kandidati, nikakav preskok kroz međuklase; SAT nužnih zakona, UNSAT samo iz egzaktno opravdanih premisa;
5. terminalni bazen i certifikati koji pokrivaju cijelu početnu klasu, ne samo granični numerički trajektorij.

Dosadašnji accepted N320 H² gate ostaje valjan u svom opsegu; nije retroaktivno potvrđen kroz ovaj H⁵ gate. Ako arhiv nema dovoljno gust vremenski zapis ili rezidualnu ogradu, ne tvrditi da je potvrđena cijela prava NS putanja. Korisniku je ovo “skup legalnih početnih uvjeta koji prate simulirane podatke” u strogom smislu. Potpuni univerzalni atlas kao matematička definicija jest opravdan, njegova globalna SAFE pokrivenost OTVORENA.
