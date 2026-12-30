# Za sve: stroga hijerarhija klasa, automatski UNSAT repova i zajednička bilanca

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak GLOBAL_CONFIGURATION_HISTORY_GRAMMAR, UNIVERSAL_RESPONSE_CLASS_SAT_MATRIX i SAME_HISTORY_TRANSITION_SAT_AND_REVERSAL_COST. Puna neforsirana 3DNS, R³, ν>0. Bez novih energetskih rezervi, ¾D₃ netaknuto.

## 1. Što obuhvaća kvantifikator, a što ne

Službena Clay formulacija za R³ precizno kvantificira glatke solenoidalne brzo opadajuće početne podatke ([Fefferman, službeni opis](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf)). U našem širem rječniku X=H^s_σ(R³), s>9/2 za točkaste početne izvode, osobito X_S=Schwartz_σ. To je neprebrojivo beskonačan skup: već zraka a f, a>0, za jedno nenulto dopustivo f, ima neprebrojivo mnogo elemenata. Proizvoljan oblik, njegova faza i položaj ne zamjenjuju se finitnim listom.

Ciljani teorem: ∀u₀∈X (ili za službenu klasu X_S), T_max(u₀)=∞. Stvarna maksimalna putanja u(t)=Sν(t)u₀, puni u i njegov p=(−Δ)^−1 ∂ᵢ∂ⱼ(uᵢuⱼ). Nema neovisnog odabira tlaka, resetiranja ili dopuštanja umjetnih brojeva kao trajektorije. Izvorni problem nije neformalno neodređen; naš novi rječnik omogućava precizno razdvajanje reakcijskih klasa i stvarnih povijesti.

Sve konfiguracije (u₀≠0) imaju jedinstven početni zapis (ℓ,R,f) iz GLOBAL_CONFIGURATION_HISTORY_GRAMMAR. U prethodnom SAT gateu svakom stvarnom presjeku pridružuje se točno jedna od najviše 361 oznake reakcija (nulti fluid posebno). To je **konačna particija odabranih funkcionalnih oznaka**, ne konačnost stvarnih polja niti konačna dinamika. Za sve = univerzalni kvantifikator nad cijelim poljem i njegovim vremenom. Ako {K_i} pokriva X i za svaku K_i dokazujemo ∀u₀∈K_i globalni nastavak, tada po logici ∀u₀∈X globalni nastavak. Pokrov može biti konačan ili prebrojiv; skup pod njim ostaje neprebrojiv. Ne dokazujemo samo reprezentanta. Odbacivanje neke kombinacije je korisno samo ako je dokazano da nijedan stvarni legalni u ne može imati taj presjek ili povijest.

## 2. Strogo definirana podklasa cijelih povijesti izvan sigurnoga bazena

Oznake zaključane iz prethodne matrice: G0..G6 za P>Y>J, J=Q′/(2U), Q=UZ; F0..F4 za P_D>S_D=−(log ℓ_D)′, ℓ_D=√(Z/A); L0..L5 za α_*≥g_*=(log M)'_+, M=||ω||∞. Safe threshold Q≤ν⁴q_sig je dovoljan za regularnost i apsorbirajući (J<0 na njegovoj granici). Prvi ulazak označimo τ_b, ∞ ako ga nema unutar maksimalnog glatkog prefiksa.

Izvan bazena imamo najviše 210 sign-codes. Tri bitne familije oznaka:
    A_Q={c:G6},           30 oznaka: Q′>0,
    A_D={c:F4},           42 oznake: S_D>0 (ℓ_D se smanjuje),
    A_M={c:L5},           35 oznaka: g_*>0 (vrh raste).
Sve tri pozitivne oznake zajedno čine samo jednu od 210, G6/L5/F4.

Za *svaki* skup S podskup od 210 oznaka definiramo:

    P_S={u₀: ∃t₀<min(T_max,τ_b), ∀ t∈[t₀,min(T_max,τ_b)):
                  c(Sν(t)u₀)∈S }.
To je pre-basin podklasa čiji članovi ostaju u tom skupu na cijelom preostalom stvarnom glatkom prefiksu dok ne uđu u bazen. Definicija ne zahtijeva regularnost; ulaz ili slom ostaje rezultat.

    H_S={u₀: τ_b=∞, ∃t₀<T_max, ∀t∈[t₀,T_max): c(u(t))∈S}.
To je stvarna završna vanjska povijest, s nepoznatim maksimalnim vremenom. Razlika ovih definicija bitna je: pre-basin klasama dopušten je ulazak u bazen; terminalni outside-tail ga zabranjuje.

**Teorem (cijela podklasa, ne pojedinačna simulacija).** Ako S ne presijeca barem JEDNU od familija A_Q,A_D,A_M, tada svaki član P_S dokazivo je globalno regularan i u konačnom vremenu ulazi u siguran bazen. H_S=∅, tj. cijela ta terminalna povijest UNSAT.

Dokaz:
- Ako nedostaje A_Q, Q′≤0 na cijelom promatranom repu. Q omeđen ⇒ ||u||₃≤C Q^(1/4) omeđen (Gagliardo–Nirenberg); endpoint kriterij [Escauriaza–Seregin–Šverák](https://www.mathnet.ru/eng/rm609) isključuje konačan slom.
- Ako nedostaje A_D, S_D≤0, pa ℓ_D≥ℓ_D(t₀)>0. Standardni |P₂|≤C (ZA)^(3/4) daje (log Z)'≤2C√Z ℓ_D^(−3/2), čiji je integral konačan na svakom konačnom vremenu iz ∫Z≤U₀/(2ν). Z omeđen ⇒ H¹ nastavak.
- Ako nedostaje A_M, g_*≤0, pa M ne raste (lokalna Lipschitz regularnost i a.e. derivat). Z′≤2M Z daje konačan H¹ nastavak.
- Ako bilo koji član P_S dosegne bazen, već je siguran; ako ne, tri gornja slučaja isključuju konačan maksimalni glatki kraj. Ako ostane izvan bazena zauvijek, Q>ν⁴q_sig daje (U²)′=−4νQ strogo negativnu linearnu gornju ogradu do negativne energije u konačnom vremenu, nemoguće. Zato mora ući. Za H_S je i ulazak zabranjen po definiciji, pa H_S prazan.

Posljedica: od 210 eventualno stalnih vanjskih oznaka, **209 terminalnih jednodijelnih povijesti egzaktno je UNSAT**, a pre-basin podklasa takve trajne oznake mora ući u sigurni bazen. Samo G6/L5/F4 može proći ove nužne zahtjeve kao eventualno stalni vanjski label. Ne izvoditi iz toga da sve singularne povijesti moraju eventualno imati samo tu jednu oznaku: familije mogu alternirati, što ostaje otvoreno.

## 3. Automatski SAT repova, ne proizvoljno namješteni rezultati

Za stvarni mogući konačni singularni kraj T* definiramo recurrent set
    R(u₀)={c: ∀s<T* ∃t∈(s,T*) s c(u(t))=c}.
To je neprazan konačni podskup od 210 oznaka, budući da nijedna singularna putanja ne ulazi u bazen. Nakon nekog t₀ sve posjećene oznake moraju ležati u R(u₀) (konačan broj oznaka koje se ne javljaju arbitrarnо kasno). Teorem iz 2 nalaže da R(u₀) presijeca svih A_Q,A_D,A_M.

[solve_singular_tail_liveness.mjs](solve_singular_tail_liveness.mjs) kodira 210 boolean varijabli r_c i tri klauzule:
    OR_{c∈A_Q}r_c, OR_{c∈A_D}r_c, OR_{c∈A_M}r_c.
Za bilo koji allowed S ako klauzuli svi članovi zabranjeni, unit contradiction daje stvarni UNSAT terminalnog repa. Inače se daje provjeren Boolean model, ne NS svjedok. Stvarno pokrenuto 22155 singleton/pair queries, kombinatorički certifikat uključivanja/isključivanja za sve dimenzije. [Rezultat](singular_tail_liveness_result.json).

| Broj oznaka k u eventualnom outside repu | Formalno | UNSAT prema nužnom gateu | Preostalo algebraički |
|---:|---:|---:|---:|
| 1 | 210 | 209 | 1 |
| 2 | 21945 | 21302 | 643 |
| 3 | 1521520 | 1404667 | 116853 |
| 4 | 78738660 | 67514444 | 11224216 |
| 5 | 3244032792 | 2531221757 | 712811035 |

Ukupni broj svih S je 2^210, a broj odbačenih je egzaktno 2^180+2^168+2^175−2^144−2^150−2^140+2^120. Ne tvrdi se da su ostali S fizički realizirani. Osobito sve tri familije moraju se pojavljivati arbitrarnо kasno, ali ne nužno istodobno; alternaciju treba napadati punom zajedničkom dinamikom. To je stvarni korak prema uskim vratima, ne preostala jedna jedina potencijalna singularnost.

## 4. Jači potpisani gate: globalni sve veći Q zahtijeva zajedničku spektralnu akciju

U jednoj stvarnoj putanji definiraj κ=UA/Z²≥1 (Cauchy–Schwarz); Q=UZ, ℓ_D²=Z/A. Tada Q ℓ_D²=U²/κ točno i
    (log κ)' = 2 S_D−(log Q)'−4ν Z/U.
Za svaki stvarni interval [a,b]:
    2∫_a^b S_D dt =
      log(Q(b)/Q(a))+log(κ(b)/κ(a))+4ν∫_a^b Z/U dt.
Kritična vizualna napomena: rastezanje, palinstrofija i globalni produkt ne mogu imati proizvoljnu nezavisnu povijest. Na stvarnim Q-udvostručenjima od a do t_j, Q(t_j)=2^j Q(a):
    2∫_a^{t_j} S_D dt ≥ j log 2 − log κ(a)+4ν∫_a^{t_j} Z/U dt.
Dakle pozitivni F4 sektor mora dati barem aritmetički rast POTPISANE spektralne kompresijske akcije (sa svim prethodnim padovima), a ne samo jedan proizvoljan posjet. Ako Q nema neograničenih rekorda, ESS već isključuje slom. Ovdje nije uvedena nova energija.

Na sektoru E={Q′>0,S_D≤0} (G6 zajedno s F0..F3), egzaktno
    −(log κ)'=(log Q)' +4ν Z/U +2|S_D|>0.
Zbroj svih takvih posjeta na prefiksu [a,T] ograničen je
    ∫_E [(log Q)' +4ν Z/U +2|S_D|] dt
        ≤ log κ(a)+∫_{[a,T]\E}[(log κ)']_+ dt.
To je stvarni “regeneration debt” κ, ne samostalni energetski rezervoar: ako Q ustrajno raste bez spektralne kontrakcije, mora trošiti prethodnu radialnu razliku; beskonačna takva obnova traži novi stvarni unos κ. Ne tvrditi konačnost zadnjeg integrala. Na svakoj disjunktnoj klasi intervala može se dodati ovom SAT-u kao egzaktni linearni ledger u integralnim log-inkrementima; svi kanali moraju potjecati od iste putanje, ne nezavisnih brojeva.

## 5. Precizno stablo klasa i podklasa od početka, ne samo pre-basin definicija

Konačne sign-oznake su presjeci, ne dokaz budućnosti. Da bismo dokazivali cijele početne familije, koristimo normalizirane kompaktne K_n iz GLOBAL_CONFIGURATION_HISTORY_GRAMMAR:
    K_n={(R,f): 1/n≤R≤n, ||f||₂=||∇f||₂=1,
           f solenoidalno, ||f||_{H^s}≤n, ||(1+|x|) f||₂≤n}.
Kompaktne su u R×H¹; njihova unija pokriva sve Schwartz početke nakon normiranja, ne nužno sve nelokalizirane H^s podatke. Svaki K_n ima zajednički konačni horizont s_H(n)=n⁴/(4q_sig) (preživljavanje do njega dovoljno, nije pretpostavljeno).

Za svaki K_n konstruiraj konačno granajuće stablo: korijen K_n; na dubini j uzeti konačan pokrov K_n zatvorenim kuglama u R×H¹ radijusa ≤2^(−j) (kompaktnost). Svako dijete je presjek roditelja i jedne takve kugle. Pokrov može preklapati ali ništa ne izostavlja; ovo je pokrov početnih objekata, ne zbrajanje novih energetskih rezervi. Promjer djece ide u nulu; svaka neprazna grana ima u presjeku jednoga istog (R,f). Kodovi reakcija i njihove nužne buduće ograničenja primjenjuju se kao egzaktni filteri, ali ne pretpostaviti zatvorenost strict sign-cells kada se radi compact proof.

Leaf status:
    EMPTY/UNSAT: dokaz da je početni skup prazan, ili da njegova NAVEDENA obavezna puna povijest krši dokazane nužne zakone (time prazan ako je ta povijest doista nužna za baš svaki član).
    SAFE: valjani puni residual certificate obuhvaća cijelu ćeliju, dokazuje stvarni glatki razvoj i ulazak u siguran bazen, po prethodnim H¹ robusnim certifikatima. Alternativno, dokazan puni invariant koji svim članovima jamči neku upravo dokazanu pre-basin podklasu iz 2.
    OPEN: ništa od toga dokazano; podijeliti dalje, ne promovirati u UNSAT ako solver nije našao svjedoka.

**Teorem o cjelovitosti hijerarhije za svaki K_n.** Ako svi članovi K_n regularni, prethodna obuhvatnost valjanih otvorenih certifikata daje konačan otvoreni pokrov K_n; Lebesgueov broj daje dubinu j na kojoj je svaka neprazna ćelija u jednoj od tih sigurnih okolina. Dakle postoji konačno zatvoreno stablo dokaznih ćelija (matematički, ne nužno efektno pronađeno u zadanom roku). Obratno, takav potpun konačan pokrov SAFE/EMPTY dokazuje svakog člana K_n. Ako imamo stvaran dokaz da NIJEDAN konačan validan pokrov ne postoji (ne samo da naša pretraga nije završena), onda po kompaktnoj alternativi postoji stvarni neobuhvaćeni singularni kandidat. Po Königovoj lemi beskonačno neprazno finitno granajuće „nije certifikabilno” stablo ima trajnu granu; kompaktnost i promjeri daju istog početka. Mora se koristiti kompletna familija valjanih certifikata, ne neuspjeh algoritma. Ako zatvorimo svaki K_n za n∈N, pokrivamo sve službene brzo opadajuće početke. To je točno logička veza „svaka klasa i sve njezine podklase”.

## 6. Status i ova smetnja

DOKAZANO: matematički rječnik za sve, cijele podklase pre-basin regularnosti, 209 singleton terminalnih repova UNSAT i produbljene višestruke skupine, egzaktna κ akcija i konačna kompaktna proof-tree arhitektura. OTVORENO: dokaz da svaki početak pripada zatvorenom leaf-u, ili gornja ograda zajedničke stvarne akcije za sve preostale povijesti. Najkritičnije: alternacija G6/F4/L5 i κ regeneracija; ne smijemo samo izbaciti nijednu stvarnu dopuštenu putanju zato što je ne znamo opisati. Ograda ne smije pregaziti puni NS. ¾D₃ netaknuto; nema globalnog dokaza.
