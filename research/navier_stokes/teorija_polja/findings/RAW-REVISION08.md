# DRNAS — RAW REVISION08
## Revizija izvora, životni ciklus, relativna koncentracija i potpisana obnova
13.12.2026. Istraživački dokument. Opća regularnost 3D NS na R³ ostaje otvorena.

### 1. Opseg i provenijencija
Inventurirano 53 lokalnih datoteka: 23 Python (AST), 27 JSON (parsiranje), 2 ZIP (CRC), 1 Markdown. SHA-256 u izlaznom JSON-u. Synthesis06 manifest 24/24 valjan, BC01–14 arhiva 31/31 identična lokalnim datotekama. Provjera integriteta nije dokaz ispravnosti svih prethodnih numeričkih rezultata. Ponovno izračunata statistika iz 52 kompatibilne konfiguracije, 156 serija K>1, 7178 uzoraka, 3370 punih prozora s uzorkovanim završetkom. 52/52 ukupna energija opada, 120/156 serija ima novi rekord; 0 zabilježenih porasta ukupne energije iznad zadane tolerancije. Oštri rez: 31 konfiguracija/90 serija/5834 uzoraka/3259 punih prozora/75 serija s rekordom. Linearni ramp: 13/42/690/8/35. Kvadratni ramp: 8/24/654/103/10. Ne miješati vrste filtra ni normalizacije. Nema točnih duplikata cijelih serija prema hash ključu; povezani ulazi, mreže i prozori nisu neovisni. BC01 (7 konfiguracija, max beta 1.2382137707920622), BC02 (5, max pojačanje 14.658913857096596) i CR06 negativna kontrola (3, max A_net .2566155062863632) čitani zasebno, ne pribrajati statistici kompatibilnih putanja. Nisu ponovljene sve povijesne integracije. U paralelnim granama (TAIL-POOL09, LIFETIME13, REMOTE-COMMUTATOR14, TORUS26, ALIGNMENT-DYNAMICS12, FEED-GATE10, LOCAL24) koristi se prethodno pregledana dokumentacija, ne ponavlja se njihov potpuni binarni audit niti certificira njihova neovisna valjanost. Main nije mijenjan.

### 2. Minimalne egzaktne jednadžbe
Glatki realni solenoidalni neforsirani NS, viskoznost ν>0. Na R³ fizičke L² norme, unitarni Fourier s radijanskim valnim brojem. Na T³ za brojčane rezultate prostorni prosjeci; R³ konstante nisu automatski prenosive. N(u)=-P_Leray[(u·∇)u]. E=||u||²/2, E'=-ν||∇u||². Za ortogonalne solenoidalne blokove u_i, T_ij=-<u_i,(u·∇)u_j> i T_ij=-T_ji. E_i'=sum_j T_ij−ν||∇u_i||². Oštri rep F_K=||P_>=K u||²/2, J_K=<P_>=K u,N>, D_K=||∇P_>=K u||², F_K'=J_K−νD_K; razlika dvaju repova poništava unutarnje tokove. D_K≥2K²F_K. U stvarnom prostornom volumenu vrijedi ∂t e+div((e+p)u−ν∇e)=−ν|∇u|²; rad tlaka i rubna razmjena nisu nestali iz lokalne fizike. Vrtložna cijev nije isto što i frekvencijski pojas.

Za monotoni radijalni ponder W_K∈[0,1], nula do K, jedan od 2K, F_W=<u,Wu>/2, J_W=<Wu,N>, D_W=<∇u,W∇u>; F_W'=J_W−νD_W. B=F_{K/2}, J_B,D_B odgovarajuće veličine. F_{2K}≤F_W≤F_K≤B. Zaliha B je spektralna, nije prostorno izolirana. Za B>0, q=F_W/B i Z=F_W−ρB. Egzaktno:

q'=(J_W−qJ_B)/B−ν(D_W−qD_B)/B.

Z'=J_W−ρJ_B−ν(D_W−ρD_B).

C=J_W−ρJ_B−ν(D_W−qD_B), Z'=C−ν(D_B/B)Z. Zadnja jednadžba je samo rastav prethodne, ne novi konstitutivni zakon. U B=0 vrijedi F_W=Z=0, ne treba definirati q da bi izravna bilanca Z ostala valjana.

### 3. Viskozna kovarijanca i optimalni ponder za Lipschitz kriterij
Na spektru |ξ|≥K/2 uvedi energijsku vjerojatnosnu mjeru dμ=|û|²dξ/(2B), x=|ξ|², q=E_μ W. Tada D_W−qD_B=2B Cov_μ(x,W). Za dva neovisna izvlačenja X,Y iz μ, Cov(x,W)=1/2 E[(X−Y)(W(X)−W(Y))]≥0 zbog monotonosti. Ako je W L-Lipschitz u x, (X−Y)(W(X)−W(Y))≥(W(X)−W(Y))²/L, pa Cov(x,W)≥Var(W)/L.

Stari W_s(x)=clip(sqrt(x)/K−1,0,1)^2 ima L=1/(2K²), stoga q'≤(J_W−qJ_B)/B−4νK²Var(W_s).

Novi W_e(x)=clip((x−K²)/(3K²),0,1) ima L=1/(3K²), stoga q'≤(J_W−qJ_B)/B−6νK²Var(W_e). Najmanja moguća Lipschitz konstanta za bilo koju takvu prijelaznu težinu je ≥1/(3K²) zbog ukupnog skoka 1 na intervalu širine 3K². W_e ostvaruje donju granicu, dakle optimizira upravo ovu kovarijantnu procjenu. To nije dokaz optimalnosti cjelokupnog kriterija nastavka, niti tvrdnja da su varijance ili napajanja za različite W jednaki. W_e≥W_s na prijelazu. W_e je Lipschitz kao funkcija valnog broja (konstanta 4/(3K)), ali sqrt(W_e) nije Lipschitz kod K; raniji komutator za C=sqrt(W) ne prenosi se automatski. Po potrebi derivirati komutator izravno za W.

Za oba filtra na nosaču B vrijedi x≥K²(1/4+15W/4). Za W_s na prijelazu y=|ξ|/K∈[1,2], y²−1/4−15(y−1)²/4 je konkavan i nenegativan na krajevima. Za W_e na prijelazu y²=1+3W_e≥1/4+15W_e/4. Zato ν D_B/B≥νK²(1/2+15q/2). Kada Z>0, q>ρ i λ=νK² d, d=1/2+15ρ/2. Na pozitivnom višku dobivamo
Z'+λZ ≤ J_W−ρJ_B−cνBK²Var(W), c=4 ili 6.
Ograda ne zahtijeva konstantno pozitivnu varijancu. Negativna kontrola: egzaktni periodički posmik u=(A exp(−νk²t) sin(kz),0,0), konvekcija nula, ima energiju samo na |ξ|=k; q=W(k²) je stalan, Var(W)=0 čak i kada 0<q<1. Na R³ glatki solenoidalni Schwartz ulazi u sve užem prstenu daju proizvoljno malu varijancu pri zadanoj unutarnjoj vrijednosti q. Dakle nema stroge pozitivne ograde varijance samo iz q. Ne forsirati univerzalnu dekoherenciju.

### 4. Potpisana memorija pozitivnog viška i novi most
Fiksiraj 0<ρ<1/4, τ=1/(νK²), λ=d/τ. Definiraj egzaktni potpisani izvor Pρ=J_W−ρJ_B−ν(D_W−ρD_B)+λZ. Tada Z'+λZ=Pρ, bez omjera i na nulama. Na Z>0, Pρ=C−(νD_B/B−λ)Z≤C. Neka B*=sup_[0,T) B. Za B*>0 definiraj S_K=(1/B*) sup [∫_s^t exp(−λ(t−r)) Pρ(r) dr]_+, po svim intervalima 0<t−s≤τ čija unutrašnjost ima Z>0 (krajevi smiju biti nula). Ako nema takvih intervala ili B*=0, S_K=0. Normalizacija fiksnom B* je ključna: negativni doprinosi ne smiju se faktorizirati kroz vremenski promjenjiv B. Na svakom pozitivnom izletu Z, pođi od posljednje nule ili od t=0. Podijeli izlet unatrag na pune prozore duljine τ i posljednji skraćeni prozor. Egzaktni integrirajući faktor i geometrijski red daju
sup Z_+≤Z_+(0)+B* S_K/(1−e^(−d)).
S_K≤ A_K (stara CR07 pozitivna akcija s integrandom C_+/B na Z>0), jer Pρ≤C i B≤B*. S_K zadržava povrat, negativne izvore i stvarni višak disipacije. U praksi račun iz stanja nije unaprijed zatvorena procjena; potrebna je apriorna kontrola S_K.

Definiraj M_K=sup_t K F_K(t)/ν². Iz F_{2K}≤F_W≤ρB+Z_+ i B*=2ν² M_{K/2}/K slijedi
M_{2K}≤[4ρ+4 S_K/(1−e^(−d))] M_{K/2}+2K Z_+(0)/ν².
Za H¹ početne podatke početni ostatak teži nuli jer K F_{K/2}(0)→0. Ako na svim dovoljno velikim dyadičkim K vrijedi limsup S_K < (1/4−ρ)(1−e^(−d)), dobijemo uniformnu kontrakciju s korakom dvije oktave (dvije podsekvence). Iteracija daje M_K→0. TAIL-POOL09 uvjetni prag C=5000000π²/412923≈119.509017 na R³ je tada zadovoljen, pa H¹ nastavak slijedi uz njegove pretpostavke. Nije dokazana pretpostavka o S_K za proizvoljne početne podatke.

Za ρ=1/8 d=23/16, prag .095309897613. Za ρ=1/16 d=31/32, prag .116333027216. Maksimiziranje samo desne strane: derivacija nula kad e^(1/2+7.5ρ)=1+7.5(1/4−ρ); lijeva strana strogo raste, desna pada. Jedinstveni maksimum ρ≈.053925793, prag .1167098195. Izbor racionalnog 1/16 daje 22.06% veći prag od 1/8, ali mijenja i aktivni višak i Pρ, stoga ne znači 22.06% jači kriterij na stvarnim poljima. Testovi to potvrđuju.

### 5. Ponovna analiza CRYSTAL07
300 spremljenih stanja, 3944 prozora (uzorkovani krajevi, uzorkovani počeci i odrezani puni početak), samo 16 završetaka s punim viskoznim prozorom, svi na K=8, ν=.05, nijedan puni prozor s neprekidno pozitivnim Z u uzorkovanoj/interpoliranoj rekonstrukciji. 121 uzorak sa Z>0, 21 sa Z>0 i C>0, 1538 uzorkovanih prozora unutar pozitivnih izleta. Stari rezultat 11/12 ispod praga jest rezultat uzorkovanih uglavnom kratkih ili neaktivnih prozora, a ne univerzalne validacije. Na N32 ν=.005 K=4, T=.4, τ=12.5; stara pozitivna akcija iz točne integracije linearno interpoliranog izvora .16773553416, nova potpisana akcija .14778742476, obje iznad .09530989761. Potpisana akcija je oko 11.9% manja, no ne prolazi. Rekonstrukcija nije intervalni certifikat: najveći apsolutni rezidual rekonstruirane potpisane integralne bilance .0003346294. Maksima su samo uzorkovana (pozitivni izleti identificirani iz linearne interpolacije, ne traži se svaki kontinuirani početak/kraj). Nula ne znači da nelinearni tok ne postoji. Varijanca i predznaci potvrđeni u svim 300 spremljenih stanja; iz JSON dijagnostika, ne potpunih Fourierovih polja.

### 6. Dvije nove pune periodičke 3D Fourier–Galerkin integracije
Neovisna advektivna formulacija −P(u·∇)u, usporedba s P(u×curl u), strogi |k_i|<N/3 rez, RK4, inicijalizacija iz CRYSTAL03, seed73, početno napunjen spektar, E0=1. Mreža 24³, ν=.05, dt=.025, T=.15; mreža 32³, ν=.005, dt=.0125, T=.4. Dva filtra, tri reza K=2,4,8: 240 dijagnostika, 3294 prozora; nema punog prozora u novim testovima. Max norma razlike operatora 1.916e−15; max rezidual q' 4.441e−16; max rezidual Z' 6.662e−16. Obje kovarijantne ograde i pozitivne damping margine prolaze u svim primjenjivim uzorcima. N24 E(T)=.72047117994; N32 E(T)=.89316129503. Različite ν i T, nije test prostorne konvergencije. N32 reproducira CRYSTAL07 nisku ν uz zaokruživanje, nije neovisna početna porodica.

Na N32 ν=.005 K4:
|ρ|filtar|pozitivna akcija|potpisana akcija|prag|
|---|---|---:|---:|---:|
|1/8|W_s|.167735534|.147787425|.095309898|
|1/8|W_e|.191863968|.171833448|.095309898|
|1/16|W_s|.221047|.198710|.116333027|
|1/16|W_e|.193200|.166391|.116333027|
Sve ove kombinacije ne zadovoljavaju dovoljan prag na tom konačnom rezu. W_e jača teoretsku konstantu uz varijancu, ali veći ponder prijelaznih frekvencija može povećati akciju; manji ρ podiže prag, ali mijenja višak. Zato filter/ρ ne birati na temelju same konstante, niti naknadno prilagođavati bez holdout testova. Nema potvrđene prostorne konvergencije, vremenske intervalne validacije, niti aproksimacije R³. Ne tvrditi singularnost zbog neprolaska dovoljnog uvjeta.

### 7. Što zadržati kao teoriju, a što kao otvoreni problem
Egzaktne bilance: ukupna energija, potpisani prijenos, kolektivno poništavanje, spektralni i lokalni rad, relativna koncentracija, potpisani višak, vremenski kernel. Zadržati sve ranije negativne kontrole (trenutačna kontrakcija, pozitivno prigušenje, stroga dekoherencija). TAIL-POOL09 ostaje uvjetni most. TORUS26/RENEWAL28 opisuju disipaciju u posebnom kanalu/referenci, ne proizvoljno R³ rješenje; zidna konvergencija i materijalni trag zasebne su obveze. EXIT certifikacija pojedinačnih ulaza zasebna je grana, ne dokaz za sve podatke. Preostala obveza: apriorna kontrola potpisanog izvora na pozitivnim izletima svih dovoljno visokih dyadičkih skala. Jedan kritični ciklus po skali s energijom O(ν²/K), trajanjem O(1/(νK²)) i disipacijskim troškom O(ν²/K) nije isključen konačnim ukupnim budžetom (geometrijski red). Ne pretpostaviti neograničenost ili nemogućnost takvog ciklusa bez dodatne NS dinamike.

### Reprodukcija
U istoj mapi s izvornim JSON i Python datotekama: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python DRNAS_RAW_REVISION08.py` zatim `python DRNAS_RAW_REVISION08_finalize.py`. NumPy/SciPy. Izlaz DRNAS_RAW_REVISION08_results.json s inventurom, izvornom statistikom, novim putanjama i postprocesiranjem. Svaka nova dijagnostika koristi stvarni semidiskretni NS RHS. Eksponencijalni integrali računati su egzaktno za piecewise-linear interpolant u realnoj aritmetici, u praksi double precision; nije egzaktna integralna putanja PDE. Nema native Core pokretanja, novog CI, niti izmjene maina. Neovisne odluke: ρ, novi ponder, 2 kratka testna režima, normalizacija potpisanog prozora s B*. Bez vanjske stručne recenzije.
