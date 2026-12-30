# Funkcional „za sve” i egzaktna SAT/UNSAT matrica fizikalnih reakcija

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak GLOBAL_CONFIGURATION_HISTORY_GRAMMAR. Cilj je potpuna podjela svih legalnih početnih stanja i stvarnih presjeka na konačne klase određenih reakcija, uz odvojenu provjeru POSTOJANJA stvarnog NS svjedoka i kompatibilnosti cijele povijesti. Bez dodatnih rezervi; ¾D₃ netaknuto.

## 1. „Za sve” u jednoj matematičkoj ekspresiji

X = H^s_σ(R³), s>9/2 za točkaste početne izvode, naročito svi solenoidalni Schwartz početni podaci. Za slabije regularne početke iste oznake primjenjujemo na pozitivnim glatkim rezovima. Neforsirani puni NS s ν>0, maksimalni jaki tok Sν. Dopušteno početno stanje nije proizvoljan niz brojeva nego cijelo u₀∈X; vektori dolje funkcionali su stvarnog polja. Nulti fluid je posebna klasa.

Na nenultom presjeku U=||u||₂²,Z=||∇u||₂²,A=||Lu||₂²,M₆=||Λ³u||₂², L=−Δ, Λ=√L. P_j=⟨Λ^j u,−Π[(u·∇)u]⟩. Zadržavamo tri međusobno povezane skupine potpisanih funkcionala.

**Globalna (3):**
    P=P₂,
    Y=P−νA=Z′/2,
    J=Y−νZ²/U=Q′/(2U), Q=UZ.
Za nenulti u, ν>0, A,Z>0: P>Y>J. Stoga samo sedam znakova poredaka:
    G0=(−,−,−), G1=(0,−,−), G2=(+,−,−), G3=(+,0,−),
    G4=(+,+,−), G5=(+,+,0), G6=(+,+,+).
Energija U′=−2νZ uvijek je strogo negativna, zato ne dodajemo proizvoljan znak za nju.

**Lokalna (2):**
    M=||ω||∞>0, w=|ω|, ξ=ω/w, α=ξ·Sξ, d=|∇ξ|²−Δw/w≥0 na stvarnim globalnim vrhovima;
    g_*(u)=max_{w=M}(α−νd).
Ako vrhova ima više, među g*-aktivnima uzmi najveći α_*, pa d_* pripada upravo istom aktivnom vrhu. Tada g_*=α_*−νd_*, α_*≥g_*. Maksimum je dosegnut za opadajuće regularne u; za nenulti u, M>0. To jest aktualni desni derivat log M duž stvarnog toka (a.e.), ne maksimum zasebnih nepovezanih veličina. Šest logičkih znakova:
    L0=(−,−), L1=(0,−), L2=(0,0), L3=(+,−), L4=(+,0), L5=(+,+).
Nule ostaju. Ako d=0, nije nametnut strogi g<α. Za klasifikaciju na stvarnoj putanji, g* je Borel po kompaktnom argmax i glatkoj lokalnoj evoluciji; α* može se dobiti desnim derivatom max_{w=M}(aα−νd) u a=1, također Borel.

**Spektralna (2):** uzeti fiksno stvarnu RMS gradijentnu skalu ℓ_D=√(Z/A), a ne tvrdi cutoff. 
    P_D=P₄/A−P₂/Z,
    S_D=P_D−ν(M₆/A−A/Z)=−(log ℓ_D)′.
Razlika M₆/A−A/Z>0 za nenulto L² R³ polje, Cauchy–Schwarz; jednakost bi zahtijevala Fourierovu podršku gradijenta na jednoj sferi (Lebesgueove mjere nula). Stoga P_D>S_D i pet logičkih znakova:
    F0=(−,−), F1=(0,−), F2=(+,−), F3=(+,0), F4=(+,+).
Analogna enumeracija može se izvesti za soft spectral quantile iz SIGNED_MINIMUM_ACTIVE_SCALE, ali ovdje je zaključani spektralni objekt ℓ_D; ne mijenjati ga radi rezultata.

Dodaj jednu binary oznaku B∈{siguran,izvan}, siguran ako Q≤ν⁴ q_sig s već interno auditiranim dovoljnim pragom q_sig; u sigurnom bazenu J<0 prema tom rezultatu (u slučaju strogog praga koristiti strogo manju konstantu).

Matematički funkcional definira svaku klasu c=(B,G_i,L_j,F_k):
    χ_c(u)=1_{B(u)=B} 1_{sgn(P,Y,J)=G_i}
                       1_{sgn(α_*,g_*)=L_j} 1_{sgn(P_D,S_D)=F_k}.
Za nulto polje χ_zero=1. Sve oznake su egzaktno funkcije ISTOG u, ν, tlaka određenog tim u, i točnog operatora Fν. 

**Izraz „ZA SVE”:**
    ∀u₀∈X ∀t∈[0,T_max(u₀)):
        ∃! c∈C   χ_c(Sν(t)u₀)=1.
Ekvivalentno Σ_c χ_c(u)=1 i χ_cχ_d=0 za c≠d, za svaki u u odabranoj klasi.
Ovo je egzaktno obuhvatna KONAČNA particija REAKCIJA, ne tvrdnja da su sva moguća prostorna polja finitno mnogo, niti da svaki algebraički dopušten c ima svjedoka. Konačno mnogo oznaka ne znači konačno mnogo vremenskih slijedova; riječ duljine n ima najviše |C|^n mogućnosti, ali svaka stvarna riječ mora biti iz iste pune NS putanje. Sama kombinatorika ne može zamijeniti nelinearnu dinamiku.

## 2. Stvarno pokrenuti SAT/UNSAT solver

Iz 7 ternarnih znakova i jedne binarne oznake: 2·3⁷=4374 formalnih nenultih riječi, plus nulti fluid. Jednadžbe i stroge nejednakosti iz 1 daju točan logički CNF:
- 7 one-hot trojki, 21 boolean + basin bit (22 varijable);
- zabrane p<y, y<j, oba nulta na strogom poretku;
- zabrane α<g; dopuštena jednakost;
- zabrane PD<SD i oba nulta;
- siguran ⇒ J<0.
[solve_response_class_sat.mjs](solve_response_class_sat.mjs) implementira DPLL s unit-propagacijom i enumerate-all-models s blocking clauses. Ne radi samo brojanje formule. Za svih 4374 potpunih inputnih riječi stvarno je pokrenut SAT/UNSAT query, svojom punom one-hot oznakom; svaki SAT model provjeren klauzulama, svaki UNSAT ima provjerenu unit-kontradikciju pod očekovanim oznakama. Neovisni izravni znak audit je istovjetan. 22 varijable, 44 klauzule.

| Gate | Rezultat |
|---|---:|
| CNF SAT (nenulto) | 360 |
| CNF UNSAT zbog egzaktnih nužnih zakona | 4014 |
| Neovisno provjerenih unit-kontradikcija | 4014 |
| U sigurnom bazenu | 150 |
| Izvan sigurnog bazena | 210 |
| Izvan bazena, L5 (g_*>0) | 35 |
| Nulti fluid, zasebno | 1 |

[Rezultat i svih 360 modela / 35 rastućih](response_class_sat_result.json). [Neovisna mala enumeracija](audit_universal_response_classes.mjs).

**Ključna logička disciplina:** SAT je zadovoljivost eksplicitnih NUŽNIH algebarskih zakona ove apstrakcije; ne znači nužno postojanje fizičkog rješenja. UNSAT je egzaktna zabrana te reakcijske oznake za svaki puni legalni NS presjek. Za svaki SAT c, NS-REALIZED zahtijeva stvarno početno polje ili dokaz egzaktno dosegnutog presjeka; UNKNOWN ako još nema svjedoka ili nove zabrane. Ne pretvoriti neuspješnu pretragu u UNSAT.

## 3. Sedam stvarnih NS-REALIZED svjedoka matrice 7×5 rastućih klasa

Ovdje je svih sedam različitih globalnih varijanti ostvareno čak dok stvarni lokalni vrh raste izvan sigurnog bazena. To su prvotni presjeci stvarnih R³ no-swirl NS rješenja, ne skalarni modeli, svi globalno glatki po [Gallay–Šverák](https://www.numdam.org/item/CML_2015__7_2_67_0/). Ove klase stoga NE smijemo univerzalno zabraniti.

Uz prethodno auditirano polje v_G iz SIGNED_MINIMUM_ACTIVE_SCALE (osnosimetrično, Schwartz, solenoidalno), uz u₀=−a v_G, neka a/ν=t_a. Koristimo egzaktne momente iz JOINT_BASIN_GRAM_FEEDBACK i peak threshold iz SIGNED_MINIMUM_ACTIVE_SCALE:
    T_basin=(q_sig/[U(v_G)Z(v_G)])^(1/4)≈12.66694,
    T_peak=7/a_c≈54.94010,
    T_Z=A(v_G)/|P₂(v_G)|≈67.13731,
    T_Q=(A(v_G)+Z(v_G)²/U(v_G))/|P₂(v_G)|≈122.06783,
    T_ℓ=1/c₀≈8.951641, c₀=(1280/6237)(2/3)^(3/2).
Ovi su brojevi evaluacije egzaktnih formula. Racionalne široke margine daju poredak T_ℓ<T_basin<T_peak<T_Z<T_Q. P₂>0, P_D=a c₀>0, S_D=a c₀−ν>0 kad t_a>T_peak. Tada svih pet G2..G6 ostvarujemo s t_a=60, T_Z, 100, T_Q, 200; na jednakostima uzeti egzaktne simboličke pragove, ne decimale. Lokalno L5, spektralno F4, izvan bazena. Točno zato lokalni vrh može rasti dok globalna Z pada: a=60ν.

Za preostala G0 i G1 koristimo pune superpozicije prostorno odmaknutih legalnih početnih polja, ne zbrajamo njihove buduće putanje. Neka a=60ν, f=v_G, z0=e_z, i
    u₀(x)=−a f(x)+b f(λ(x−Lz0))+b f(λ(x+Lz0)).
Sve tri komponente zadržavaju istu os, no-swirl i solenoidalnost; cijeli u₀ je Schwartz i globalno glatka NS evolucija. Za b oko 47..55ν i λ dovoljno blizu 1, svaki drugi paket ima maksimalnu vrtložnost bλ M(f)<aM(f) s uniformnom marginom. Za veliki konačni L maksimalne točke cijelog u₀ ostaju blizu dvaju prstenova stvarnog glavnog vrha, gdje g>0 strogo za −60ν f. Dokaz: glatki Gaussovi repovi druge dvije komponente konvergiraju nuli u C³ na glavnoj zoni, maksimalna visina na drugim izoliranim zonama strogo niža, izvan svih zona repovi mali; na glavnom prstenu uniformna pozitivna margina α−νd ostaje. I u maloj okolini prstena ona je pozitivna. Nema pretpostavke o njihovom daljnjem odmaknutom kretanju.

P₂ i P₄ globalno su stvarne kubične kontrakcije. Na solenoidalnom testu L^j u Leray se u sparivanju poništi; polinomski lokalni integrali miješanih odmaknutih Gaussovih derivacija konvergiraju nuli, uniformno C¹ u (b,λ) na malom kompaktnom području. Kvadratni momenti također se razdvajaju. U limitu L→∞:
    P₂ → |P₂(f)|(a³−2b³),
    P₄ → |P₄(f)|(a³−2b³λ²).
Skalni faktor u P₂ je λ^0 (3 derivacije i 3D volumen), u P₄ λ²; to su stvarni prostorni ulazi, ne umjetna reskalirana evolucija. Norma U,Z,A,M₆ za pojedini plus-paket skalira b²λ^(−3,−1,1,3).

* G0,F0: b=55ν, λ=1. U limitu P₂<0 i P_D<0 strogo (isti shape omjeri i faktor a³−2b³<0), stoga P,Y,J negativni i P_D,S_D negativni za dovoljno veliki konačni L. L5, izvan bazena, svi uvjeti imaju strogu marginu.
* G1,F1: b∞=(a³/2)^(1/3)<a, λ∞=1. U limitu točno P₂=P₄=0. Jacobi (P₂,P₄) po (b,λ) ima ∂bP₂=−6b∞²|P₂(f)|≠0, ∂λP₂=0, ∂λP₄=−4b∞³|P₄(f)|≠0, dakle invertibilan. Uniformna C¹ konvergencija daje egzaktan korijen (b_L,λ_L)→(b∞,1) za veliki konačni L. Npr. kontrakcija x↦x−J∞^−1 F_L(x) na maloj zatvorenoj kugli oko jednostavnog korijena daje konstrukciju. Stoga P₂=P₄=0 TOČNO, ne samo mali; Y,J<0, P_D=0 i S_D<0. Marginom glavni vrh L5 ostaje i Q>q_sigν⁴ jer su U,Z glavnoga paketa već strogo izvan, kvadratni zbrojevi dodatno rastu u limitu. Svi inputi imaju stvarnu globalnu evoluciju.

**Matrica preostalih 35 (izvan bazena i L5):**

| G / F | F0 (−,−) | F1 (0,−) | F2 (+,−) | F3 (+,0) | F4 (+,+) |
|---|---|---|---|---|---|
| G0 (−,−,−) | NS-REALIZED | OPEN | OPEN | OPEN | OPEN |
| G1 (0,−,−) | OPEN | NS-REALIZED | OPEN | OPEN | OPEN |
| G2 (+,−,−) | OPEN | OPEN | OPEN | OPEN | NS-REALIZED |
| G3 (+,0,−) | OPEN | OPEN | OPEN | OPEN | NS-REALIZED |
| G4 (+,+,−) | OPEN | OPEN | OPEN | OPEN | NS-REALIZED |
| G5 (+,+,0) | OPEN | OPEN | OPEN | OPEN | NS-REALIZED |
| G6 (+,+,+) | OPEN | OPEN | OPEN | OPEN | NS-REALIZED |

7 dokazanih početnih NS svjedoka (dva algebraička/egzistencijska odmaknuta svjedoka za dovoljni konačni L, bez odgajanja neke željene decimale); 28 još otvorenih u ovoj matrici. Stroge reakcije ostaju na kratkom glatkom prozoru; rubne sign-equality klase verificirane su na t=0. Nijedan od ovih svjedoka nije singularan, ne tvrdi se da riječ svih 7 ili 35 klasa izvedena uzastopno na jednoj putanji. Za NEMESIS numerički dokaz L ili intervala ne treba pogrešno zvati gornjom univerzalnom ogradom; ovdje su analitički egzistencijski svjedoci.

## 4. Dodatna konačnost po jednoj oblikovnoj zraci, za sve intenzitete

Za f fiksiran i u₀=a f, a>0, ν fiksan (ne mijenjati oblik), P₂=a³P₂(f), Y=a²(aP₂(f)−νA_f), J=a²[aP₂(f)−ν(A_f+Z_f²/U_f)]. Ako P₂(f)>0, najviše dvije nultočke intenziteta; inače ni jedna. P_D=a P_D(f), S_D=aP_D(f)−ν(M₆,f/A_f−A_f/Z_f) najviše jedna nultočka. Basin jedna granica iz a⁴Q_f.

Lokalno Argmax w je isto za sve a>0. Uz potpisanu oblikovnu α_f(x) i nenegativnu d_f(x)≥0, g(a)=max_{x∈Argmax}(a α_f(x)−νd_f(x)). Konveksan kontinuiran maksimum afinih funkcija, g(0)≤0. Aktivna najveća α_f je desni nagib g, pa je monotona u a; njezin znak ima najviše dvije granice (−→0→+). g(a) ima najviše jednu granicu znaka na a>0 (negativno do pozitivno preko točke nule, početni nulti plato do pozitivnog, ili nema prelaska; konveksnost i g(0)≤0 isključuju drugi povrat). Fizički α_* = a puta aktivni nagib. Sveukupno najviše 2+1+1+2+1=7 graničnih vrijednosti intenziteta; s otvorenim intervalima i pojedinačnim rubovima najviše 15 sign-ćelija po zraci f (moguća stapanja). To pokriva proizvoljan oblik, nule i višestruke vrhove. Nije tvrdnja da cijela njegova buduća putanja ima konačno mnogo prijelaza.

## 5. „Svaka moguća singularnost” i ispravan globalni SAT cilj

Za istu maksimalnu stvarnu povijest Sν(t)u₀, iz ∑χ=1 slijedi egzaktno:
    log M(t)/M(0)=Σ_c ∫_0^t χ_c(u(r)) g_*(u(r)) dr
(na nenultom glatkom prefiksu; nulti je siguran).
Ako fluid ikad uđe u siguran bazen, već ima dokazani globalni nastavak. Na pre-basin dijelu svi članovi s L0..L4 imaju g_*≤0; samo 35 iz matrice mogu doprinijeti pozitivnim članu. **Sufficient target** za isključenje svih stvarnih singularnih povijesti:
    ∀u₀∈X ∀T<∞:
        ∫_{0}^{min(T,T_max,T_basin)} Σ_{35 c} χ_c(u(t)) g_*(u(t)) dt < ∞.
Kraj integrala shvatiti kao limes glatkih prefiksa; ako nema ulaska T_basin=∞. Jednako se može napasti cijela potpisana suma uz zadržavanje svih negativnih doprinosa, što je slabiji dovoljan cilj. Ova ograda nije dokazana. Globalna glatkoća daje konačnost pozitivne akcije na svakom kompaktnom vremenu jer g_+≤||S||∞. Na hipotetskom konačnom slomu M mora biti neograničen pa pre-basin pozitivna akcija nužno divergira. To precizno izražava "za sve potencijalne singularnosti" u jednoj kvantificiranoj tvrdnji, ne kroz numeričku pretpostavku.

Za nastavak SAT/DPLL:
- proširiti nužne klauzule novim egzaktnim odnosima i istinskim predznakima izvedenim iz stvarnog polja; UNSAT vrijedi samo uz matematički opravdane klauzule.
- NS-REALIZED provjera punog svjedoka, ne SAT opuštenih skalarnih vrijednosti; svako stanje i rez ima stvarni u, puni tlak, isti t=0.
- definirati tranzicije kodova na istoj putanji, zadržati pune lokalne zone, kompatibilnost tlaka, rubni rad, stare/svježe sektore. Ne zaključivati da je kompozicija parova stanja realizirana ako su svjedoci različiti. Za globalnu regularnost treba isključiti svaku cjelovitu singularnu povijest (ili dati gornju ogradu), a ne samo naći konačno mnogo nedopuštenih riječi.

**Status:** 4014 logičkih UNSAT klasa iz nužnih identiteta; 360 algebraički SAT nenultih, od kojih samo 35 imaju lokalni rast izvan bazena. 7 tih 35 dokazano imaju stvarne globalno regularne NS početke; 28 otvorenih u matrici. Isključenje beskonačnog same-history kritičnog slijeda OTVORENO. Nije pokrenut novi 3DNS solver-run; stvarno je pokrenut Boolean SAT/UNSAT i dokazani su analitički svjedoci. Neovisni audit obvezan.
