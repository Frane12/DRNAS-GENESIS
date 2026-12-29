# DRNAS – fizikalni rječnik, operator prijelaza i početni dinamički jet

29.12.2026. **Egzaktne implikacije za klase početnih stanja; konačni Galerkin testovi. Globalna regularnost OTVORENA.** Nema novih rezervi ni mijenjanja operatora.

## 1. Sustav, a ne pojedinačna formula

Prostor dopuštenih početnih stanja je solenoidalni Sobolev H^s (na R³ ili zasebno T³), s>5/2, pri određenoj viskoznosti i odgovarajućim rubnim uvjetima. Dinamički operator F(u)=N(u)−νLu s N(u)=−Π((u·∇)u), L=−Δ. Povijest je stvarno rješenje na njegovu regularnom intervalu. Potpis je skup funkcionala Φ(u) i, po potrebi, stvarnih funkcionala prefiksa. Za fiksni funkcional H, derivacija kroz dinamiku je D_F H(u)=DH(u)[F(u)]. Nije dopušteno zamijeniti puni operator proizvoljnom ODE samo zato što dijeli nekoliko skalara.

Klasu definiramo egzaktno iz svih stanja koja zadovoljavaju isti *prethodno zadani* uvjet na potpisu. Skup dopuštenih prijelaza do T sastoji se od Φ(u(t)), t≤T, za stvarna rješenja iz klase. Ograda ovog skupa nije isto što i procjena jedne putanje. Strogi uvjet iz nižeg/višeg certifikacijskog intervala može jamčiti istu karakteristiku svim članovima klase.

## 2. Univerzalna jet gramatika

Za dovoljno glatke početne podatke, v_j=∂_t^j u(0)/j!. Definiraj B(a,b)=−Π((a·∇)b) (ili simetriziranu polarizaciju N). Iz kvadratnosti:

    (j+1)v_(j+1) = Σ_{i=0}^j B(v_i,v_(j−i)) − νLv_j.

Sve postojeće derivacije proizlaze iz istog pravila, za proizvoljan početni oblik. Ova formalna rekurzija **ne pretpostavlja vremensku analitičnost u t=0** i ne jamči konvergenciju beskonačne Taylorove serije. Zato ograđujemo ostatak konačnog polinoma V_m(t)=Σ_{j=0}^m t^j v_j.

    r(t)=V'_m+νLV_m−N(V_m) = Σ r_j t^j.

Za egzaktne koeficijente r_j=0 kada j<m, ostali su potpuno poznate kontrakcije do stupnja 2m. Zadržava se stvarni Leray tlak, bez dodatne sile u stvarnom rješenju. Rezidual samo mjeri odstupanje pomoćnog polinoma.

## 3. Zajednički zakon dopuštenog prijelaza

Neka e=u−V, div e=div V=0 i E=||e||₂. Točno na glatkom prefiksu:

    ½(E²)' + ν||∇e||² = −∫eᵀS(V)e − ⟨r,e⟩.

K=||S(V)||_∞,op. Slijedi E(T)≤exp(∫₀ᵀK)(E(0)+∫₀ᵀ||r||₂). Za polinom i Fourierovu reprezentaciju možemo uzeti ∫ K≤Σ_j T^(j+1) β_j/(j+1), β_j=Σ_k |k| |v̂_j(k)|, a ∫||r||≤Σ_j ||r_j|| T^(j+1)/(j+1). Svi članovi iz početnog stanja; buduće polje se ne koristi.

Na fiksnom Galerkin prostoru s λ_max=max|k|², neka η(T) bude ta gornja ograda E. Tada

    |Z(u(T))−Z(V(T))| ≤ 2||LV(T)||₂ η + λ_max η² = M_Z.

Definiramo tri klase za fiksni m,T: C+ ako Z(V(T))−Z(u₀)>M_Z; C− ako Z(V(T))−Z(u₀)<−M_Z; C? inače. Izvod dokazuje da svaki član prve/druge klase ima odgovarajući predznak promjene stvarnog Z na T (za Galerkin sustav). C? nije dokaz suprotnog ponašanja. Stroge klase su otvorene u prostoru koeficijenata. Nema podjele s iščezavajućim skalarom.

Ovo je način spajanja fizike, matematičke ograde i teorije sustava: potpis + egzaktni operator + ostatak daju dopušteni interval prijelaza za cijelu klasu konfiguracija, a ne naknadnu regresiju.

### Kontinuumska inačica i prijelaz u vremenu

L² ograda ne kontrolira Z u punom R³ bez konačne λ_max. Za cijeli R³ uzmi integer s≥3 i dovoljno regularne početne podatke/polinom, primjerice v_j s dovoljno prostornih derivacija tako da r∈H^s. Standardna H^s energijska procjena za razliku s inkompresibilnim advektivnim članom (Leibniz, Sobolev ugradnja H^s⊂W^(1,∞) i poništenje vodeće advekcije) daje

    d||e||_(H^s)/dt ≤ C_s||V||_(H^(s+1))||e||_(H^s)
                       + C_s||e||_(H^s)² + ||r||_(H^s).

Za radijus R>0, strogi uvjet

    exp[C_s∫||V||_(H^(s+1)) + C_s R T] (η₀+∫||r||_(H^s)) < R

zatvara bootstrap na [0,T] i, uz standardni lokalni teorem nastavka u H^s, daje postojanje do T za sve članove klase s tom dokazivom ogradom. To je *dovoljan* kriterij, ne garancija da je uvjet ostvariv na proizvoljno dugom vremenu. Z se sada ograđuje s 2||∇V|| η_s+η_s². Za sljedeći vremenski korak mora se prenijeti postojeća pogreška η₀: nema resetiranja. Podjela prostora na klase i adaptivno rafiniranje može smanjiti interval, ali ne smije sakriti prethodnu povijest. Uniformna kontrola svih potrebnih koraka do proizvoljnog T ostaje otvorena.

## 4. Numerički test istog rječnika

Iz normalization_search uzeta tri zamrznuta početna polja (severe, negative, median), U₀=1, Z₀=6, ν=.02. Ulazi i njihove faze nisu mijenjane. Za svaki N=24,32 unaprijed postavljamo m∈{1,2,4,6} i T∈{.01,.025,.05,.1,.2,.25}. Izračun egzaktne formule ograde u FP64. Zatim potpuno neovisan stvarni Galerkin RK4, dt=.001 i .0005, bez upotrebe budućeg polja u izračunu ograde. Korekcija računa ostatka uključuje čak i numeričke niže rezidualne koeficijente, ne postavlja ih nasilno na nulu.

Ovo je provjera matematičke konstrukcije, ne intervalski certifikat: FP64 bez zaokruživanja prema van, dva konačna prostorna reza; nije potvrđen kontinuumski limes. Za C? ne zaključujemo. Polinom može gubiti korisnost mnogo prije nego se stvarni fluid promijeni; široka ograda znači da nedostaje kontrola, ne blow-up.

Reprodukcija: `python3 jet.py` s NumPy/SciPy i točnim početnim koeficijentima iz susjedne mape normalization_search. Rezultati u results.json. ¾D₃ netaknuto.

### Rezultat
144/144 odnosa stvarne RK4 promjene Z nalazi se unutar izračunatog intervala; 76 strogo klasificira predznak, 68 ostaje OPEN. To su različiti redovi/horizonti i kontrole, ne 144 neovisna polja. Na m=6, T=.1:

| Polje | N24 interval | N24 RK4 | N32 interval | N32 RK4 |
|---|---|---:|---|---:|
| severe | [.156069,.172425] | .164245 | [.147698,.180823] | .164259 |
| negative | [−.407541,−.392263] | −.399905 | [−.416065,−.383726] | −.399898 |
| median | [−.134560,−.132531] | −.133546 | [−.135370,−.131709] | −.133540 |

T=.2 i .25 daju otvorene intervale; široka ograda ne znači da fizikalna putanja postaje singularna. Ne prijavljujemo neovisnu kontinuumsku validaciju.
