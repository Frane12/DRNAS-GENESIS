# DRNAS – terminalna kinetička energija i kompleksnost sporih rekorda

29. 12. 2026. Analitički nastavak, R³, ν>0, neforsirani NS. Uvjetno na stvarnoj hipotetskoj putanji iz [MIDDLE_BAND_KINETIC_MEMORY.md](MIDDLE_BAND_KINETIC_MEMORY.md), §4. Nema novog trošenja D₃. Globalna regularnost OTVORENA.

## 1. Ulaz iz izvornog potpisa

Z=||∇u||₂², U=||u||₂², Z_j=2^j Z₀, Δ_j=t_{j+1}−t_j, h_j=Z_j²Δ_j/ν³, w_j=ν Z_jΔ_j=ν⁴h_j/Z_j; e_j=(ν Z_j)⁻¹∫||u_t−νLu||², δ_j=e_j+e_{j−1}/2. Ovdje w_j je **kinetička cijena**, ne logaritamski ponder w(t). U*=lim U(t_j)≥0. Na dovoljno kasnim etapama e_j≤1, pa Z≥Z_j/2 i Z≤2Z_j. Energetska jednakost U′=−2νZ daje

    w_j ≤ U_j−U_{j+1} ≤ 4w_j,   Σw_j <∞.

Iz akcije slijedi

    ∫_{I_j}(||u_t||²+ν²||Lu||²) = νZ_j(1+e_j).

Neka r označava strogi rekord trajanja h_r>max_{i<r} h_i. Na kasnim takvim rekordima ranija potpisana srednjopojasna ograda daje

    ||P_r u(t_r)||² ≥ c w_r/δ_r,      c>0,

za istu fizikalnu projekciju na (Q_r,K_r^new), Q_r=Q_*2^{2r/5}; c je bilo koja fiksna pozitivna konstanta ispod c_*²/3 nakon dovoljno kasnog reza. U nastavku koristimo tu ogradu i ne tvrdimo da je dokazano e_j→0 na svakoj singularnoj putanji. Za provjerene stope cijelog kasnog repa e_j ≍ 1/j ili 1/log j imamo δ_j→0, h_j neograničen iz prethodne ograde sporih rekorda. Sve izjave su uvjetne na navedenom ulazu.

## 2. Egzaktno grupiranje međurekordnih blokova

Neka r=r_k, r'=r_{k+1} budu uzastopni strogi rekordi h. Za svaki r≤i<r' vrijedi h_i≤h_r (uključujući vezane maksimume), dakle

    w_i ≤ 2^{−(i−r)}w_r.

Stoga za svaki r≤j≤r' slijedi

    U_r−U_j ≤ 4 Σ_{i=r}^{j−1}w_i ≤ 8w_r ≤ (8/c) δ_r U_r.

Ovaj zadnji korak koristi stvarni donorski pojas iz jedne iste NS putanje jer ||P_ru(t_r)||²≤U_r. Nismo zbrajali projekcije ni ponovno trošili energije između susjednih parova. Pišimo a=8/c i na kasnom početku odaberimo aδ_r≤1/2. Za svaki kasni j, produkt po blokovima, uključujući posljednji nedovršeni blok, daje

    U_j ≥ U_{r₀} exp(−2a Σ_{r₀≤r≤j, r duration record} δ_r).

Jer log(1−x)≥−2x za 0≤x≤1/2. Ako je j baš rekord, uključivanje posljednjeg nenaplaćenog faktora samo slabi donju ogradu. U_{r₀}>0 slijedi iz Z_{r₀}>0, ne iz pretpostavljene uniformne donje ograde.

**Posljedica A.** Ako je U*=0, nužno je Σ_{r duration record}δ_r=∞. Za e_j≍1/j to znači divergentan harmonijski zbroj upravo na rekordima trajanja. Za e_j≍1/log j analogno Σ_r1/log r=∞. Sparse podskup s konačnim odgovarajućim zbrojem ne može isprazniti energiju.

**Posljedica B.** Za prikazane dvije stope, zanemarivanjem svih informacija o gustoći rekorda:

    e_j≍1/j     ⇒ U_j≥c_data j^{−C_data},
    e_j≍1/log j ⇒ U_j≥c_data exp(−C_data j/log j).

Konstante su ovdje uvjetne: ovise i o konstantama pretpostavljenog repa te kasnom početku. Druga slijedi iz Σ_{i≤j}1/log i=O(j/log j), što se vidi podjelom na i≤√j i i>√j. Ne tvrdi se uniformni univerzalni donji pod energetskog nivoa.

## 3. Bira se rekord koji kontrolira i budućnost

Pretpostavimo limsup_j log₂(h_j)/j<1. Fiksiramo s∈(0,1) strogo iznad tog limsup. Iz proizvoljno kasnog strogog rekorda j₀, maksimizirajmo h_i 2^{−s(i−j₀)} na i≥j₀. Maksimum se postiže jer niz teži nuli. Svaki takav maksimizator j je strogi rekord: za j₀≤i<j imamo h_j≥2^{s(j−i)}h_i>h_i; za i<j₀ imamo h_i<h_{j₀}≤h_j. Za m≥0,

    w_{j+m}≤2^{−(1−s)m}w_j.

Stoga egzaktni energetski rep daje

    U_j−U* ≤ C_s w_j,     C_s=4/(1−2^{−(1−s)}).

Maksimizatori su proizvoljno kasni. Ako je U*=0, donor donja ograda c w_j/δ_j≤U_j zahtijevala bi c/δ_j≤C_s, što je nemoguće.

**Posljedica C.** Na U*=0 grani, uz razmatrani e-rep, nužno limsup(log₂ h_j)/j=1. Gornji smjer slijedi iz Σ2^{−j}h_j<∞. Svi polinomni i strogo subeksponencijalni satovi otpadaju, kao i h_j=O(2^{s j}) za fiksan s<1. Ovo je analitički izbor iz cijele hipotetske povijesti, ne predviđanje iz konačne simulacije.

Još kvantitativnije: ako U*=0 i U_j≥c_data j^{−C_data}, tada U_j≤4Σ_{i≥j}w_i prisiljava limsup_j j^{C_data+1}w_j>0. Inače bi rep bio o(j^{−C_data}). Dakle h_j≥c′2^j/j^{C_data+1} na beskonačnom podnizu. Za drugi rep U_j≥c_data exp(−C_data j/log j) analogno mora postojati beskonačno mnogo j s w_j≥exp(−2C_data j/log j) (povećaj C_data>0 po potrebi). Inače Σ_{i≥j} w_i ≤ exp(−C_data j/log j) Σ_{i≥j}exp(−C_data i/log i)=o(exp(−C_data j/log j)). To su donje ograde potrebnih satova, a ne gornje ograde stvarne evolucije.

## 4. Pozitivni terminalni nivo i isti Fourierov donor

Pod pretpostavkom eksponenta <1 iz §3, za bilo koji dio sljedeće etape Cauchy i akcija daju

    ∫_{I_i}||u_t|| dt ≤ sqrt((1+e_i)w_i).

Na izabranom j, Σ_{m≥0}sqrt(w_{j+m})≤sqrt(w_j)/(1−2^{−(1−s)/2}). Zato postoji jak L² terminalni limit u_* (na cijeloj putanji do T*, ne samo presjeci). Za te rekorde

    ||u(t_j)−u_*||₂≤C′_s sqrt(w_j),
    ||P_j u_*||₂≥sqrt(c w_j/δ_j)−C′_s sqrt(w_j)
                  ≥sqrt(c/4) sqrt(w_j/δ_j)

za dovoljno kasne j. Projekcija je kontrakcija u L², ostaje identična na oba polja. Nužna donorska masa dakle preživljava u stvarnom terminalnom Fourierovu repu.

Ako bi još vrijedila nezavisna ograda ||1_{|ξ|>Q} û_*||₂²=O(Q^{−5/2}), npr. u_*∈Ḣ^{5/4}, onda na Q_j∝2^{2j/5} terminalna masa iznosi najviše C2^{−j}, a donja je c′2^{−j}h_j/δ_j. Kako h_j→∞ na izabranim rekordima i δ_j→0, kontradikcija. Točnije, nužno je da Q_j^{5/2}||1_{|ξ|>Q_j}û_*||₂²→∞ na izabranom podnizu, pa ni sama krajnja tail-ograda O(Q^{−5/2}) ne može vrijediti. Ako se uzme i raniji dvorekordni test iz RECORD_COMPLEXITY_LEDGER §2, δ_j≥c h_j^{−1/8}, onda donja masa na tim rekordima iznosi najmanje c″2^{−j}δ_j^{−9}. To daje rast ponderirane terminalne mase najmanje reda j⁹ za 1/j i (log j)⁹ za 1/log j. Ovaj dodatak je uvjetan na tom dvorekordnom testu.

Ova terminalna glatkoća **nije dokazana** i ne smije se pretpostaviti za isključenje svih putanja. Sam U*>0 nije dovoljan. Nismo zamijenili izvorni Q_j rez s manjim logaritamskim rezom.

## 5. CORE skalarni rub i stvarni otvoreni problem

Za provjeru granica samih novih ovisnosti uzmimo w_j=A j^{-p}, p>1, h_j=Z_j w_j/ν⁴, U_j=2 Σ_{i≥j}w_i. Tada U_j→0, U_j−U_{j+1}=2w_j i h_j je za kasne j strogo rastući. Za δ_j=d/j, omjer U_j/(w_j/δ_j)→2d/(p−1). Možemo ga učiniti većim od c izborom p dovoljno blizu 1. Za δ_j=d/log j omjer ide u beskonačnost. Dakle obični energetski budžet i nova nužna donorska MASA na svakom rezu još dopuštaju rubni eksponent 1. Ovo je samo skalarni model navedenih nejednakosti, ne solenoidalno polje, ne Lerayeva jednadžba, ne singularni NS svjedok.

Ostaje kontrolirati upravo kasni energetski rep i potpisanu memoriju stvarnog donora:
- U*=0, eksponent 1: može li ista Lerayeva dinamika regenerirati potrebnu srednjopojasnu masu pri h_j skoro eksponencijalnom uz konačnu Σw_j?
- U*>0, eksponent <1: može li terminalni rep istog fluida održavati nužnu masu c′w_j/δ_j u rastućim stvarnim pojasevima? Nema pretpostavke glatkog terminalnog polja.
- U*>0, eksponent 1: nije obuhvaćen terminalnim argumentom §4.

Ovaj nastavak ne daje univerzalnu ogradu viška akcije i ne rješava putanje s drugim e_j. Nijedna cijena nije dodatak rezervi ¾D₃. Ne nametati preokret, gubitak faze ili monotonost osim egzaktne kinetičke jednakosti.

## 6. Neovisni CORE audit

Audit geometrijske selekcije, skaliranja w_j, znaka akcije, terminalne konvergencije i produkta blokova: PASS. Posebno je potvrđeno da se zaključak o pozitivnom terminalnom nivou ne smije pretvoriti u bezuvjetno isključenje; na toj grani dobiva se nužna hrapavost terminalnog repa, ne njegova ograda. Skalarni rub provjerava samo navedene nejednakosti, ne sve skalarne identitete ili NS. Nema nove alokacije disipacije.
