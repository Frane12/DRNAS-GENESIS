# DRNAS — prebrojiva klasifikacija stvarnih regeneracijskih povijesti
30.12.2026. **GLOBAL REGULARITY — OPEN.** DOKAZANO: iscrpan prebrojiv pokrov, nasljeđivanje, nova nužna kumulativna ograda za preostalu granu. Nema pretpostavke monotonosti, novih rezervi ni trošenja 3/4 D3. Nastavak [kanonske sortirnice](CANONICAL_CLASS_SUBCLASS_REGISTRY.md) i [EJ sata](EARLY_SIGNAL_GLOBAL_EVENT_CLASSES_AND_JERK_CLOCK.md).

## 1. Što točno znači svaki proizvoljan fluid
Fiksiramo nu>0, R³, bez sile, X=H^s_sigma(R³), s>5/2 (posebno sadrži glatke brzo opadajuće Clay podatke). Za svaki u0∈X postoji jedinstveni maksimalni jaki tok na [0,T*(u0)); svi predikati niže računaju se na tom ISTOM toku. Glatkoća i vremenski izvodi za t>0; ne zahtijevati više početnih derivacija od H^s. Po potrebi započeti u proizvoljnom pozitivnom vremenu prije T*. Nema umjetnog odabira budućih polja. Na nultom polju rješenje je nula.

U EJ normalizaciji E=||u||²/2, Z=||∇u||²/2, Y=Z', H=Y/(2Z²) za Z>0, F2=ZY'−2Y². E'=-2nu Z, H'=F2/(2Z³). Predikati vrijede na punom Lerayevu toku, sa svim tlakom i povratima. Z=0 u R³ znači u=0, pa je svaki takav nastavak regularan. Za nenultu povijest koja ostvaruje idući rekord nema nule Z na putu. H nije C ili W iz drugih ploča.

## 2. Prva prebrojiva disjunktna particija (sve početne konfiguracije)
Od izabranog stvarnog pozitivnog početnog vremena a definiramo z=Z(a)>0 i t_0=a. t_j je prvi doseg 2^j z; ako ga nema na maksimalnom glatkom toku, t_j=+infty. N je broj završenih uzastopnih udvostručenja. 
- ZERO: u(a)=0.
- R_n: N=n, n=0,1,2,... (svaka povijest s konačno mnogo rekorda).
- R_inf: N=infty.

Ovo je prebrojiva disjunktna particija bez iznimke, ne nabrajanje pojedinačnih polja. Za egzaktni skupovni pokrov od u0 pri ograničenoj početnoj regularnosti, a se može odabrati kanonski, npr. prvi član niza 1,1/2,1/4,... strogo manji od T*; apsolutno vrijeme a nije fiksna pretpostavka preživljavanja. Lokalne H^s teorije jamče da postoji. Alternativno t0=0 za glatke podatke.

**SAFE(R_n), SAFE(ZERO)**: Z(t)<2^(n+1) z nakon početka (prvi doseg sljedeće razine ne postoji). Standardni H¹ kriterij nastavka jakog NS rješenja isključuje konačni T* pri takvoj uniformnoj ogradi. Svi potomci R_n nasljeđuju SAFE. Ovo nije algoritam koji unaprijed može dokazati N=n iz konačnog uzorka. Zatvaranje svake R_n je egzaktno, dokaz da je konkretno početno polje član je zasebna obveza.

R_inf je preostala grana. Ona ne može biti globalno glatka: iz obične energije integral Z na [a,infty) je konačan, pa postoje proizvoljno kasne točke s proizvoljno malim Z. Standardna H¹ procjena Z'≤C nu^(-3) Z³ uz već konačnu E daje mali UZ sigurni bazen (npr. iz integriranja (log Z)'≤C nu^(-3) Z² i bootstrap-a Z≤2Z(a_late)). Konkretno dok Z≤2Z_late, log(Z/Z_late)≤2C nu^(-3)Z_late∫Z≤C nu^(-4)Z_late E_late<log2; prvi dvostruki rekord nemoguć. Boundedness nakon te točke kontradikcija je neograničenim rekordima. Dakle R_inf ekvivalent je finite-time failure za ovaj jaki tok, ali njegova praznina NIJE dokazana. Svako početno polje u R_inf je stvarni kandidat, ne skalarni model.

## 3. Konačna abeceda i prebrojivo stablo bez gubitka beskonačnih repova
Na svakom cijelom I_j=[t_j,t_(j+1)] s konačnim rubovima upišemo bitove:
g_j=1 ako negdje na intervalu Y>0 i F2>0 (stvarna pozitivna regeneracija H na rastu); b_j=1 ako negdje Y>0 i F2<0 (kočenje normalizirane proizvodnje); d_j=1 ako negdje Y<0 (obrat/pad enstrofije). Egzaktne nule mogu imati dodatne zasebne bitove; ove tri egzistencijalne tvrdnje i njihove negacije već tvore potpuni binarni split. Nikakvo ograničenje broja nula/povrataka unutar I_j; endpointi zadržani, za potrošnju integrali po disjunktnim unutrašnjostima. U svakoj ćeliji ostaju stvarni E,Z,H i puni tlak; slova NE definiraju zamjenski PDE.

Jedno slovo od 8 mogućnosti, svaka konačna riječ w∈{0,...,7}^j definira skup P_w svih stvarnih početaka s tim prefiksom I_0,...,I_(j−1). Djeca: 8 sljedećih slova + STOP (sljedeći rekord ne postoji). Prazna riječ pokriva nenulte podatke; STOP je sigurno R_j; svaka podklasa s dokazanom univerzalnom ogradom nasljeđuje se dalje. Na dubini j najviše 8^j formalnih prefiksa; njihova unija po j je prebrojiva. Beskonačne riječi mogu biti neprebrojive, zato ih NE tretiramo kao pojedinačne obveze. Cijeli R_inf grupira se po zajedničkim globalnim predikatima. Nikakav konačni solver na znakovima ne zaključuje da je R_inf prazna.

Zasebna trihotomija svakog znaka EJ, uključujući nule, može se dodati kao dijete, ali samo uz dokaz iscrpnosti i bez dupliciranja istog radnog člana. Prebrojivi skup imena nije dokaz prebrojivosti punih rješenja.

## 4. Egzaktno energetsko sito za R_inf (čuva sve padove)
Za stvarni I_j uvedimo M_j=max_{I_j} H_+>0. Budući da d log Z/dt=2HZ, neto log2=2∫_I HZ≤2 M_j∫_I Z, uključujući sve padove. Zato točna obična energetska knjiga daje
    E(t_j)−E(t_(j+1)) ≥ nu log2/M_j,
    Σ_{j≥0} 1/M_j ≤ E(a)/(nu log2).
Nema novog troška; isti E debit. Za svako fiksno cijelo k≥1 definiramo good_j(k): M_j≤k(j+1)log(j+2). Tada na R_inf nužno
    Σ_{j:good_j(k)} 1/[(j+1)log(j+2)] ≤ k E(a)/(nu log2).
Cijela grana gdje taj zbroj divergira je UNSAT unutar R_inf (bez obzira na sve ostale znakove, podklase, amplitudu, povratke). Ako je ograda M_j≤k(j+1)log(j+2) eventualna, ova grana je UNSAT. Isto za pozitivnu donju gustoću good indeksa (sumacija po dijelovima), ne za proizvoljno rijedak podniz.

Dodatno za linearnu dobru granu M_j≤k(j+1), neka B_m={j:2^m≤j+1<2^(m+1)}, p_m(k)=udio takvih dobrih indeksa u B_m. Svaki B_m doprinosi barem p_m(k)/(2k) u recipročni zbroj. Zato Σ_m p_m(k)≤2k E(a)/(nu log2) i p_m(k)→0. Singularni kandidat mora za SVAKI fiksni linearni prag pobjeći iz njega na udjelu rekorda koji teži 1 u dyadičkim blokovima. Pojedinačni rani signal nije dovoljan; ni povremeno slabljenje. Ova nužnica je o stvarnim record maksimumima, ne proizvoljno odabranim uzorcima.

Neka K_j=max(h0,M_0,...,M_j), h0>0 u fizičkim jedinicama H (bilo koji fiksni pozitivni komparator istih jedinica). K_j je neopadajući. Σ1/K_j<∞; po kondenzaciji Σ_m 2^m/K_(2^m)<∞, te K_j/(j+1)→∞, jer (j/2)/K_j≤Σ_{i=floor(j/2)}^j 1/K_i→0. Ovo ne tvrdi M_j→∞ za svaki j.

## 5. Što mora proizvoditi taj rast iz PUNE dinamike
Izaberemo h0≥H(a)_+ i h0>0, L(t)=log(max(h0,H(t))/h0). Na H>h0,
    L'=F2/(2Z³ H)=F2/(ZY).
Na ostatku L'=0 a.e. (bez dijeljenja pri nulama). Zato definiramo stvarnu pozitivnu regeneraciju
    A(t)=∫_a^t 1_{H>h0} [F2]_+/(ZY) ds,
i stvarni povrat B(t)=∫_a^t 1_{H>h0} [−F2]_+/(ZY) ds.
L(t)=A(t)−B(t) egzaktno, svaka staza na H=h0 tretira se preko chain rule-a. Svi signed povratci ostaju u B. Nisu novi energetski računi. H=Y/(2Z²) točno, F2 s punim Lerayevim j=u_tt. Na svakom I_j:
    K_j ≤ h0 exp(A(t_(j+1))),
    Σ exp(−A(t_(j+1))) ≤ h0 E(a)/(nu log2).
Tako A ima fizički smisao normalizirane akumulacije pozitivne regeneracije, a ne samovoljan parametar. Na R_inf A(t_(j+1))−log(j+1)→+∞ (iz rasta K_j). Ako iz punog operatora dokažemo A(t_(j+1))≤log(j+1)+log log(j+2)+C na harmonijski-log divergentnom skupu indeksa, R_inf je ondje UNSAT. Jači signed cilj kontrolira max_{[a,t_(j+1)]}(A−B) umjesto samog A, tako ne gubi kompenzacijske padove. Dokaz te gornje ograde ostaje OPEN. g_j=0 na svakom dovoljno kasnom I_j također je UNSAT u R_inf: na H>h0 nema pozitivne regeneracije, pa A konačan, što krši recipročni zbroj. Isto vrijedi ako pozitivna regeneracija ima konačnu ukupnu cijenu A.

## 6. Prebrojiva završna struktura obveza
R_inf razdijelimo disjunktno u grane po najmanjem k za koji divergira harmonijski-log good zbroj (ako postoji), i preostali R_hard u kojem za svaki k zbroj konvergira. Sve prve grane UNSAT; za R_hard dodatno obvezno vrijede linearni dyadički uvjet, rast K_j i beskonačna A. Možemo ih spojiti u jedan točan hard predikat; ne tvrditi da su nužne klauzule dovoljne za stvaran NS svjedok. To je JEDNA preostala makro-grana na ovoj osi, ne jedan pojedinačni fluid. Ostaje rezidualna fizička obveza kontrolirati pozitivnu regeneraciju i potpisani povrat iz stvarnih prostornih i vremenskih reakcija (tlak, konvekcija, deformacija, difuzija). Refinement dozvoljen po egzaktnim predikatima samo s preostalim komplementom. Bez proglašavanja R_hard praznim.

CORE: audit pokrova, H¹ bootstrap, znak i denominatore, dyadičke konstante, krajnje rubove i sve kvantifikatore. NEMESIS: iz native history računati M_j samo s rigoroznom ogradom između presjeka; finite-sample max je donja procjena, ne automatska upper bound. GENESIS: tražiti kumulativni signed A−B iz punog F2, zadržati na istoj putanji. Za svaki dokaz člana klase zabilježiti roditelja i potpuni coverage. **Ne dokazujemo globalnu regularnost ovim razvrstavanjem.**

### 7. Konačno sito rekurentnih potpisa (dodatni neovisni skupovni račun)
Kod slova m=g+2b+4d (g,b,d iz §3), za svaki R_inf definira se točno recurrent support S={m: m se pojavljuje na beskonačno mnogo kompletnih I_j}. S je neprazan, a preostala slova pojavljuju se samo konačno mnogo puta. Ima 2^8−1=255 formalnih nepraznih skupova S; to je konačan iscrpan pokrov R_inf, svaki član klase zadržava svoju punu povijest. Od toga 2^4−1=15 skupova bez ijednog g=1 slova su egzaktno UNSAT po §5. Ostaje 240 nužno dopuštenih recurrent supports (NE 240 dokazanih postojećih singularnih klasa). Svi imaju regeneraciju na beskonačno mnogo stvarnih record intervala; i svi moraju proći istu nejednakost iz §4. Novi račun je izvršen enumeracijom svih bitsetova 1..255: {"nonempty":255,"no_g":15,"with_g":240}. Nasljeđivanje 15 UNSAT grana automatsko. Ne umnažati s postojećim G/L/F/W klasama prije stvarne potrebe; njihove identitete i nužnosti zadržati kao dodatne filtre.

### 8. Jači međufazni filter: pad zahtijeva ponovnu aktivaciju na istom rekordu
Na stvarnom I_j imamo Z(t_(j+1))=2Z(t_j), a prije prvog dosega Z<2Z(t_j). Ako d_j=1, odaberimo r unutar I_j s Y(r)<0. Iz Z(r)<Z(t_(j+1)) slijedi postojanje kasnijeg s<t_(j+1) s Y(s)>0. Ako je Y<0 samo na početnom rubu, kontinuitet daje unutarnji r; na završnom rubu prvi doseg ne može imati Y<0. Na prijelazu H od negativne vrijednosti prema pozitivnoj postoji otvoreni dio s H>0 i H'>0 (srednja vrijednost između dva pozitivna nivoa). Dakle g_j=1. Ovo je egzaktno, ne pretpostavlja da svaki pad ima isti uzrok, ne traži fiksno trajanje.
Zabranjena slova su m=4 i m=6 (d=1,g=0). Preostala formalna abeceda {0,1,2,3,5,7} broji 6 slova; no-g slova su {0,2}. Novo sito: 63 neprazna recurrent supports unutar te abecede, od toga 3 bez g=1 UNSAT, 60 preostalih nužno kompatibilnih s ova dva pravila. Od izvornih 255 ukupno 195 otpada (192 s barem jednim nemogućim slovom, 3 bez regeneracije). Brojevi 240 iz prethodnog odjeljka su rezultat slabijeg filtra, NE nova brojka za zbrajanje. Ovo je samo nužno klasifikacijsko sito; svi preostali supports nasljeđuju istu kumulativnu energetsku nužnost, ne moraju biti ostvarivi.