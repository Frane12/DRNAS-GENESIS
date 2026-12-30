# Stvarna povijest klasa: SAT tranzicije, zabrana skoka kočenja i nužna cijena preokreta

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak UNIVERSAL_RESPONSE_CLASS_SAT_MATRIX. Puni neforsirani R³ NS u glatkom maksimalnom prefiksu, ν>0. Svi događaji pripadaju jednoj stvarnoj putanji, ne složenim nezavisnim svjedocima. Bez dodatnih energetskih rezervi, ¾D₃ netaknuto.

## 1. Vremenske tranzicije globalnih i spektralnih klasa

Oznake: globalni trojac (P,Y,J)=(P₂,Z′/2,Q′/(2U)) ima P>Y>J. Sedam G0..G6 iz prethodne matrice. Spektralni par (P_D,S_D), S_D=−(log ℓ_D)′, ima P_D>S_D i pet F0..F4. Nulti fluid je siguran; promatramo nenulti glatki prefiks. B=0 izvan, B=1 unutar Q≤ν⁴ q_sig. U sigurnom bazenu J<0 prema interno auditiranom static threshold, ulazak je konačno siguran; B ne može ići 1→0. Na samom graničnom Q=ν⁴ q_sig, B=1 i J<0, pa na stvarnom ulasku B ima trojac (0,1,1).

Sva tri globalna i dva spektralna funkcionala su realno analitička u t>0 na glatkom prefiksu. Za potrebnu H^m-vrijednosnu verziju, uzeti stvarni glatki presjek prije razmatranog t i lokalnu complex-mild jednadžbu na sektoru |arg z|<π/4. Analitički semigroup e^(−νzL), ∥e^(−ν(1−θ)z L)∥_{H^(m−1)→H^m}≤C(ν Re z(1−θ))^(−1/2)+C. Puni bilinearni Leray operator H^m×H^m→H^(m−1) za m>3/2; integracija duž segmenta `θ z`, 0≤θ≤1, daje C sqrt(|z|/ν) za mali z, pa holomorfni lokalni fixed point. Na pozitivnoj realnoj zraci podudara se sa stvarnom putanjom po jedinstvenosti. Pomeranjem početnog reza (iste putanje) analitičnost vrijedi u svakom unutarnjem pozitivnom vremenu. Uzimamo m dovoljno visok za sve momente; glatki pozitivni prefiks daje njihovu regularnost. Srodna poznata teorija: [Dong–Zhang, time analyticity](https://arxiv.org/abs/1907.01687).

Nenulti glatki početak ne postaje nulti na unutarnjem pozitivnom rezu: ako u(t0)=0, forward uniqueness daje u=0 na kasnijem otvorenom intervalu, a vremenska analitičnost kroz cijeli povezani glatki pozitivni interval tada povlači u≡0, kontradikcija s početnom kontinuitetnošću. Tako nazivnici U,Z,A ostaju pozitivni u promatranim intervalima.

**Nužna lokalna topologija događaja.** Za svaki unutarnji t>0, globalni i spektralni znakovi su konstantni na dovoljno kratkim otvorenim poluintervalima lijevo/desno, osim identički nultih funkcionala koji su ionako konstantni znak 0. Ako trenutna klasa nema nulu, lijevo i desno isti su znakovi. Ako ima nulu, samo neposredno susjedne sign klase dolaze u obzir: središte G_i za neparni i=1,3,5, lijevi/desni interval je G_(i−1) ili G_(i+1). Moguć je dodir s obje strane istog znaka. Ako je ista nula na otvorenom poluintervalu, mora biti identički nula na cijelom povezanom pozitivnom prefiksu, pa i drugi poluinterval ostaje nulti. Isto za F1/F3. Ne preskakati centar nule ili pretpostaviti da je svaka susjedna tranzicija stvarno ostvariva.

**Dvije dodatne nedopuštene trajne klase:**
1. G3 (Y=0) ne može opstati na otvorenom vremenskom intervalu nenultog fluida. Analitičnost bi dala Z konstantan>0 kroz cijeli maksimalni pozitivan prefiks. To isključuje konačan slom po H¹ kriteriju. Globalna putanja s konstantnom pozitivnom Z krši ∫₀^∞Z dt≤U₀/(2ν). Dakle Y=0 može se dogoditi na izoliranom vremenu, ne kao trajna faza.
2. G5 (J=0) ne može opstati na otvorenom intervalu. Tada Q=UZ konstantan>0 na maksimalnom prefiksu, pa ||u||₃≤C Q^(1/4) uniformno; poznati endpoint kriterij [Escauriaza–Seregin–Šverák](https://www.mathnet.ru/eng/rm609) isključuje konačni slom. Globalno konstanta Q>0 krši (U²)′=−4νQ. Nije dopušteno pretpostaviti samo mali Q; ovdje koristimo endpoint L³ kriterij za bilo koji konačan Q. G5 također samo izoliran događaj.

Za P≡0 ili spektralne nule nema novog općeg argumenta koji ih sve isključuje; ostaju u logičkom gateu. Na kompaktnom pozitivnom regularnom intervalu početne G/F klase mogu imati samo konačno mnogo promjena: neidentički nulti analitički funkcionali imaju konačno mnogo nula na intervalu koji leži u unutrašnjosti njihove domene. Nema uniformne gornje ograde toga broja do hipotetskog singularnog T* (akumulacija na krajnjem T nije isključena). Ne primjenjivati argument na sve lokalne maksimalne grane ili na t=0 bez vremenske analitičnosti.

## 2. Stvarni peak-handoff: egzaktna nejednakost lijevog i desnog odziva

Neka M(t)=||ω(t)||∞>0 i m(t)=log M(t). Na svakom pozitivnom kompaktnom glatkom prefiksu, stvarni maksimizirajući prostorni skup je neprazan i kompaktan jer polje kontinuirano opada u beskonačnosti, uniformno u t preko C(H^s) za s dovoljno velik. Za t u unutrašnjosti:

    A(t)={x:w(t,x)=M(t)}, w=|ω|,
    g(x,t)=α(x,t)−νd(x,t), α=ξ·Sξ, d=|∇ξ|²−Δw/w.
    m'_-(t)=min_{x∈A(t)} g(x,t),   m'_+(t)=max_{x∈A(t)} g(x,t).

Dokaz envelope: razlika m(t+h)−m(t) odozdo je vremenska razlika na svakom aktivnom x pri t; odozgo je razlika na maksimizirajućem x_h pri t+h. Za h→0, uniformna kompaktnost i kontinuitet daju konvergentni podniz x_h→x∈A(t); na maksimumu ∇w=0 pa ∂t log w=D_t log w=g. Za h>0 dobiva se max, za h<0 min. Ekvivalentno uzeti materijalne oznake kroz stvarni Lagrangeov difeomorfizam: maksimum putanja je ista m(t).

**Egzaktna zabrana**
    m'_-(t) ≤ m'_+(t).
Predaja maksimuma među različitim stvarnim jezgrama može uzrokovati samo SKOK GORE u stopi maksimalne vrtložnosti. Nije dozvoljeno da rast prijeđe iz stvarnog pozitivnog lijevog derivata u negativni desni derivat samo promjenom lokacije aktivnog vrha. Na unutarnjem vremenskom lokalnom maksimumu M, m'_−≥0 i m'_+≤0, pa oba moraju biti 0. Zato je g(x,t)=0 za svaku tada aktivnu jezgru, uz njezinu stvarnu α=νd. Ovo je univerzalni kriterij bilo kojeg dovršenog rasta i pada maksimuma; ne pretpostavlja monotonu fazu između i ne jamči da taj obrat mora nastupiti za svaki u₀.

Za SAT događaj definirati lijevu klasu L^- iz g^- i najveće α među g^−-aktivnim jezgrama, analogno L^+ među g^+-aktivnim. Obe koriste svoje ISTE fizičke α,d. Nužno g^-≤g^+, i ako su oba g=0, tada su oba aktivna skupa cijeli A(t) i po istom pravilu najveće α imaju isti predznak. Iz 6×6 formalnih znakova L^-,L^+ preostaju 23. Ostalo UNSAT. Ovi L parovi su stvarni one-sided derivati u ISTOM događaju, ne znače da se znakovi ne mogu promijeniti između dva proizvoljno udaljena vremena; ne rabiti ih kao zabranjene parove proizvoljnih snapshotova.

## 3. Kolika se stvarna reakcija mora platiti za silazak stope: materijalna zakrivljenost

Ovo ide dalje od diskretnih sign oznaka. Uzmimo na jednom kompaktnom glatkom prefiksu stvarni materijalni difeomorfizam X(t,a); m(t)=max_a log w(t,X(t,a)). Uvedi *isti stvarni* high-zone funkcional
    B_rev(t)=sup_{x : w(t,x)≥M(t)/2} [−D_t² log w(t,x)]_+
            =sup_high [ν D_t d−D_t α]_+.
d se izvan aktivnog vrha može predznačno mijenjati, zato ne nametati d≥0 u cijeloj high-zoni. Definicija koristi stvarni w>0 i pune materijalne reakcije, ne dužnju nezavisnih skalarnih trajektorija. U ovoj zoni D_t² log w je konačna glatka funkcija na kompaktnom prefiksu; B_rev je lokalno omeđen i mjerljiv.

**Egzaktna distribucijska nejednakost:**
    m″ + B_rev ≥ 0,
pa za svaka dva unutarnja reza a<b u istom glatkom prefiksu
    g_*(b)−g_*(a) ≥ −∫_a^b B_rev(t) dt,   g_*(s)=m'_+(s).

Dokaz: za svako t odaberemo bilo koju stvarnu aktivnu materijalnu oznaku A. Definiramo F(s)=log w(s,X(s,A)). Uniformna kontinuitetnost na maloj zatvorenoj vremensko-prostornoj okolini svih aktivnih oznaka i strogo pozitivan M-min na kompaktnom prefiksu daju da F na dovoljno malom prozoru oko t ostaje unutar high-zone (w≥M(s)/2). Zatim
    m(t+h)+m(t−h)−2m(t) ≥ F(t+h)+F(t−h)−2F(t)
      =∫_{−h}^h(h−|r|)F″(t+r)dr
      ≥−∫_{−h}^h(h−|r|) B_rev(t+r)dr.
Integrirati uz nenegativnu testnu funkciju s kompaktnom podrškom, dijeliti h² i pustiti h→0 (B_rev lokalno omeđen). Dobivamo distribucijsku nejednakost. Stoga t↦m(t)+∫_{a0}^t (t−r)B_rev(r)dr konveksna je na unutarnjem kompaktnom intervalu. Monotonost desnih derivata daje tvrdnju bez ikakve pretpostavke o broju peak handoffova. Upward jumps već su pokriveni, ne broje se kao negativni trzaj.

Posebno, ako g_*(a)≥γ>0, g_*(b)≤−δ<0, nužno
    ∫_a^b B_rev dt ≥ γ+δ.
Ovo je stvaran nužni trošak NEGATIVNE MATERIJALNE ZAKRIVLJENOSTI (dimenzije t^-1 nakon integracije), ne novi energetski budžet. Ako promatramo disjunktne takve prijelaze na kompaktnom prefiksu s fiksnom marginom, broj je ograničen tim istim integralom. Ne dobivamo automatsku uniformnost prema T_max; u singularnom kandidatu integral može divergirati, a kandidat može i trajno rasti bez mnogo povrata. Ne tvrdi se da se konačan preokret mora dogoditi na svakoj putanji prije sloma.

B_rev sadrži punu lokalnu već izvedenu formulu
    D_t α=−α²+|(I−ξξᵀ)Sξ|²−ξ·Hess p ξ
          +ν ξ·ΔA ξ+2ν Sξ·(I−ξξᵀ)Δω/w,
zajedno s D_t d (zakrivljenost i difuzija). Znak ne može generirati sama peak-predaja. Ovo je točno identificirani fizikalni mehanizam koji treba povezati sa skalno kompatibilnim lokalnim i intermedijarnim tlakom i stvarnim rubnim radom prethodnih radova. Ne izdvajati umjetne nezavisne viskozne cijene.

## 4. Stvarni SAT/UNSAT tranzicijski gate izvršen

[solve_response_transition_sat.mjs](solve_response_transition_sat.mjs) i [rezultat](response_transition_sat_result.json) kodiraju egzaktne nužne zakone kao CNF (one-hot, zabranjene riječi). Faktorizirana matrica ima tri NEZAVISNE logičke skupine (fizikalno nisu nezavisni podaci, nego su to samo trenutno kodirani nužni uvjeti):
- G lijevo/središte/desno i basin B lijevo/središte/desno: 7³·2³=2744 formalnih, 41 SAT, 2703 UNSAT. Globalni event triple bez B ima 17 (oduzete dvije nedopuštene trajne nule); B safe ili entry dopušta samo J<0 kroz obje susjedne faze.
- F lijevo/središte/desno: 5³=125, 13 SAT, 112 UNSAT.
- L^-, L^+ stvarnih one-sided derivata u istom eventu: 6²=36, 23 SAT, 13 UNSAT.

Svaki potpuni input pojedinog faktora provjeren je unit-propagacijom CNF-a, za svako SAT dijete model provjeren klauzulama. Zbroj kartezijevih mogućnosti logičke RELAKSACIJE je
    12.348.000 formalnih event-signature riječi
    12.259 algebraički dopuštenih (41·13·23)
    12.335.741 isključenih (barem jedan faktorski UNSAT).
Nije pokrenut zaseban solver 12 milijuna puta; egzaktna faktorizacija tih provjerenih CNF gateova dokazuje ovaj broj riječi. To nisu brojevi stvarno različitih NS trajektorija. SAT ne jamči realizaciju event signature; UNSAT vrijedi za ovu preciznu definiciju događaja iz istoga glatkog rješenja. Ne primjenjivati na snapshot time jumps, ne koristiti kao globalni dokaz.

## 5. Dokazano stvarno nasljeđivanje više klasa na jednoj punoj R³ putanji

Uz isti u₀=−200ν v_G iz prethodne matrice (poznato globalno no-swirl). U t=0 G6 (+,+,+), L5 (+,+), F4 (+,+) i izvan sigurnoga bazena. Iz obične energije ∫Z<∞ slijedi da Y=Z′/2 ne može ostati nenegativan zauvijek, a u početku Y>0. Na prvom stvarnom prelasku Y u negativan znak ima Y=0 i J<0, P>0. Neposredno prije toga G4 (+,+,−), neposredno nakon G2 (+,−,−). Vremenska analitičnost isključuje Y=0 plato. Budući da prije svega, u početku J>0, a pri kasnijem G4 J<0, prije G4 postoji barem jedan stvarni G5 (+,+,0). Dakle na JEDNOJ stvarnoj evoluciji dokazujemo vremenski redoslijed barem jedne podsekvence
    G6 → G5 → G4 → G3 → G2.
Mogu postojati dodatne posjete između njih; ne pretendirati da su to sve susjedne pune 361 oznake, niti zadati isti spektralni L/F znak u svim trenucima. Vrijeme prijelaza nije izračunato numerički. Ista putanja konačno mora ući u sigurni bazen u prethodno dokazanom energetskom horizontu. Povratak iz bazena je UNSAT.

Lokalno početni M strogo raste. Na toj istoj globalnoj no-swirl putanji Gallay–Šverák Theorem 1.1, (1.11), s p=∞ daje t||ωθ(t)||∞→0 pri t→∞ (viskoznost vratiti skaliranjem vremena; [izvor](https://www.numdam.org/article/CML_2015__7_2_67_0.pdf)). Zato na nekom konačnom vremenu M<M₀ i između postoji unutarnji stvarni vremenski maksimum, na kojem SVE aktivne jezgre zadovoljavaju α=νd. Nakon toga na nekom rezu g_*<0 (lokalna Lipschitz regularnost i neto pad). To je **dokazani L5→neutralni→pad primjer na istom fluidu**, bez pretpostavke obveznog preokreta za opću klasu. Nužni trošak B_rev vrijedi kroz taj stvarni prijelaz. Dovršeni preokret nije dokaz da bilo koji drugi fluida mora pratiti isti redoslijed.

## 6. Sljedeća meta i status

Nove egzaktne zabrane: dvije globalne nultočne faze ne mogu trajati interval, ulazak u sigurno je nepovratan, maksimumov handoff ne daje negativan skok, stvarni pad zahtijeva potpisanu negativnu materijalnu zakrivljenost. Sve izvedeno iz pune dinamike, ne iz niza proizvoljnih brojeva. Sat solver faktorizirano provjerio nužne događaje; stvarni no-swirl svjedok dokazuje više posjeta na jednoj putanji. Za opći globalni dokaz ostaje odrediti može li proizvoljan stvarni fluid neograničeno ostvarivati pozitivni g_*, i prevladati tu zajedničku neto akciju prije hipotetskog T. B_rev sam ne daje gornju ogradu pozitivnog rasta. Ne koristiti konačnu kombinatoričku matricu kao dokaz isključenja svih beskonačnih povijesti. ¾D₃ netaknuto. Neovisni CORE audit obvezan.
