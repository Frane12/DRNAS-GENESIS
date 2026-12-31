# Kanonska sortirnica klasa i svih podklasa: bez dvostrukog posla

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak GLOBAL_HIERARCHY_AND_TAIL_LIVENESS, UNIVERSAL_RESPONSE_CLASS_SAT_MATRIX i CERTIFIED_FULL_NS_DATA_ATLAS. Svaka podklasa mora imati preciznu definiciju, obuhvat i dokazni status. Bez novih energetskih rezervi, ¾D₃ netaknuto.

**Prioritet 1 · 31. 12. 2026.** [Obnova H i potpisana bilanca po blokovima](PRIORITY_H_REGENERATION_SIGNED_BLOCKS.md) povezuje rani signal F₂, prve dosege i preostali rad srednje jezgre iz MID-TIME-IBP. Procijeniti potpisani prosjek preko novih logaritamskih razina uz sve povrate i isti energetski račun. To je zajednički zadatak za otvorene klase. Status univerzalne gornje ograde ostaje **OPEN**. [Zadatak za Codex](PRIORITY_H_REGENERATION_SIGNED_BLOCKS.md#zadatak-za-codex).

**H-BLOCK · [izvodi (C1)–(G11)](H_SIGNED_BLOCK_SOURCE_AUDIT.md) · [NEMESIS](h_regeneration/README.md)**

* **DOKAZANO** za glatke prefikse na R³ uz polunorme, izvorne maske i konačan kandidat $T_*$. (C1)–(C3) uključuju početak, prag, izlete i nedovršeni rub. (4) je dovoljan cilj uz prethodne prostorne ograde. (G2)–(G7) ograničavaju ponovljeno korištenje izvora po cijeloj povijesti. Fiksni niski ulaz ni na proizvoljno visokim izlazima sam ne može održati nužni red rasta.
* **UVJETNO** na hipotetskom nizu neograničenih udvostručenja nužno je $\liminf_J \mathcal T_J/\mathfrak D_J\ge1$ za prostorno ograničeni potpisani rad iz (G9). Podklasa s manjim liminf na takvom konačnom singularnom završetku je UNSAT. **OPEN** za omjer barem jedan. To ne zatvara nijednu konkretnu početnu konfiguraciju bez neovisne provjere pretpostavki. Nema novog knjiženja ¾D₃.
* **DOKAZANO / UVJETNO** po (G10)–(G11) na takvoj singularnoj povijesti omjer norme cijelog blokovnog odziva modulo $u,\omega$ i $\mathfrak D_J$ mora težiti beskonačnosti i u $L^\infty_t L^3_x$ i u $L^2_t\mathrm{BMO}_x$. Ograda reda $O(\mathfrak D_J)$ u jednoj normi na beskonačnom podnizu bila bi dovoljna za isključenje. Univerzalna ograda je **OPEN**.
* **NUMERIČKI** periodički konačni prefiksi. Reprodukcija 96³, pulse s izletom u J=1, quick s tri povrata niskog dotoka i izletom u J=2. J=4 na 3D kandidatima ne prolazi prostornu provjeru. Zasebna 2D3C kontrola. [Svi statusi i FAIL](h_regeneration/status.csv).

## 1. Što je klasa, što podklasa

Zadamo domenu R³, ν>0, neforsirani legalni početni prostor X (npr. Schwartz_σ), i stvarni maksimalni jaki tok Sν(t)u₀. Svi funkcionali računaju se iz ISTOG u i punoga tlaka. Nikada ne pretpostaviti da je sign label cijeli prostorni podatak.

Za određeni scope Ω (početni u₀, stvarni presjek, stvarni događaj, eventualni pre-basin rep, terminalni vanjski rep, cijela evolucija, kompaktna početna klasa) i precizne predikate P₁,...,P_n:
    C[Ω;P₁,...,P_n]={z∈Ω : P₁(z)∧...∧P_n(z)}.
Podklasa je točan presjek C∩P ili C∩¬P, odnosno trihotomija C∩{F<0}, C∩{F=0}, C∩{F>0} za stvarni potpis F. Djeca moraju biti iscrpna; nula pripada točno svojoj djeci. Za numeričku ogradu koja siječe granicu znaka zadržati sve kompatibilne djece, ne proglasiti jedno. Za whole-history predikate komplement mora biti točan (¬∀t P=∃t ¬P na ISTOM maksimalnom prefiksu), ne nova arbitrary time path.

**Za sve podklase:** bilo koja definicija mora biti takav skup predikata, a svaki novi split mora imati dokaz da pokriva svog roditelja. Nije potrebno unaprijed enumerirati beskonačno mnogo početnih funkcija; ne mogu se izbaciti nijedna legalna početna polja. Sve vremenske klasifikacije pripadaju punom grafu u, ne usrednjenoj zamjeni dinamike.

## 2. Pravila kanonskog ključa i dokaznog nasljeđivanja

Canonical key = (scope, domain, ν/normalization, kompletna verzija funcionala, kanonski predikati, relevantni full-history/initial proof scope). Čisti sign-label query može se kanonizirati točnim skupom mogućih SAT labels (bitset/sortirani ID), jer je to upravo ta konačna projekcija. Dva upita s istim closure su isti samo U TOJ PROJEKCIJI. Za temporalni ili cijeli fluid scope smiju se spojiti samo ako je dokazana implikacija u oba smjera na stvarnim NS povijestima. Ne spajati pune klase jer imaju iste spektarske norme, sign label, ili isti broj zadovoljenih klauzula.

Za dvije klase A⊆B (dokazan skupovni odnos):
* SAFE(B): univerzalni dokaz za cijeli B ⇒ SAFE(A), nema ponovnog dokazivanja A.
* UNSAT(B): dokaz B=∅ ⇒ UNSAT(A), nema ponovnog traženja.
* Ako roditelj ima konačan ili prebrojiv ISCRPAN pokrov djece i svako dijete SAFE ili UNSAT, roditelj SAFE. Ne tvrditi closure prije dokaza potpunosti pokrova.
* NS-WITNESS(A) dokazuje samo da su A i njezini preci neprazni; ne dokazuje regularnost drugih članova i ne prenosi se automatski u drugo dijete. Ako je svjedok globalno glatki, to je dokaz za njega, ne univerzalni SAFE razred.
* CONDITIONAL(B; dodatni P) zapisuje se kao dokaz podklase B∩P, ne B. OPEN ostaje OPEN. FAIL numeričkog gatea ne znači UNSAT.
* dokaz s jačim premisama nikad ne zamijeniti slabijim bez eksplicitne implikacije. Ako se definicije promijene, provjeriti staru i novu verziju (ne mijenjati definiciju radi boljeg rezultata).
* odvojeno od matematičkog pokrova, deduplikacija simulacija po stvarnom t=0, full-data SHA, ν, domeni, normalizaciji, N, dt, vremenskom prozoru i definiciji promatrača. H² PASS i H⁵ PASS nisu isti gate; novi stroži gate nije duplikat. Jednom validan isti dokaz ponovno uporabiti, ne dvaput knjižiti isti fizički trošak.

Praktično polje za svaki proof node:
    {scope, domain, initialClass, definitionVersion, predicates, parent, coverageProof,
     status, quantifier:forall/exists, proofRef, dependencies, exclusions, openTerm}.
Za svaki result zadržati točan dokaz i njegove hipoteze. CORE provjerava implikacije/UNSAT; GENESIS pokušava dokaz cijelog class; NEMESIS daje stvarne svjedoke i kontratestove; nijedan ne preuzima tuđu universality iz lokalnog PASS-a.

## 3. Osam makro-oblika rekurentnog vanjskog repa

Od prethodnih 210 outside labels c=(G_i,L_j,F_k) definiramo bit-mask m(c):
    4 za G6 (Q′>0), 2 za F4 (S_D>0), 1 za L5 (g_*>0), bitovi se zbrajaju.
Svaka oznaka ima točno jednu od 8 maski. [class_refinement_registry.mjs](class_refinement_registry.mjs) stvarno izvršen; [rezultat i svi kodovi/podkodovi](class_refinement_registry.json).

| maska | potrebni pozitivni sektori | broj outside labels |
|---:|---|---:|
| 0 | nijedan | 120 |
| 1 | peak | 24 |
| 2 | spektralna kompresija | 30 |
| 3 | spektralna + peak | 6 |
| 4 | Q rast | 20 |
| 5 | Q + peak | 4 |
| 6 | Q + spektralna | 5 |
| 7 | sva tri | 1 |

Za stvarnu terminalnu vanjsku povijest definira se točno skup svih maski koje se pojavljuju arbitrarnо kasno (isti t=0, nema safe-basin ulaza). Od 2^8=256 njegovih formalnih podskupova, 38 je UNSAT po liveness nužnici (nedostaje barem jedan od tri bita), 218 ostaje **algebraički dopuštenih** makro-oznaka. Ovo je disjunktna klasifikacija po točno stvarnom recurrent mask set-u. Mnogo učinkovitija od 2^210 full sign recurrent sets za ovu razinu nužnih zakona, no za fizikalni proof potrebno je eventualno dodatno razgranavanje.

Tri maximalna UNSAT repa definirana su samo sa “nedostaje Q-rast”, “nedostaje spektralna kompresija”, “nedostaje peak-rast”. SVE njihove podskupove već pokriva dokaz. Ne ponavljati 209 singleton, 21302 pair itd. zasebno kao novi dokaz.

**Inclusion-minimalni obrasci koji prolaze tri liveness klauzule:**
    {7};
    {1,6}, {2,5}, {3,4}, {3,5}, {3,6}, {5,6};
    {1,2,4}.
Točno osam minimalnih bit-patterns. Na razini punih labels imaju 1 singleton +434 minimalna para +14400 minimalnih trojki. Provjera: minimalni parovi 24·5+30·4+6·20+6·4+6·5+4·5=434; trojka 24·30·20. Svaki SAT skup mora sadržavati barem jedan takav minimalni obrazac. Ovo je samo dedup **nužnih logičkih obveza**. Nije dopušteno zamijeniti veći stvarni rep minimalnim podskupom, jer preostale oznake mogu plaćati regeneraciju, padove i potpisane povratke. Za full proof zadržati cijeli član klase i sve dodatne znakove.

## 4. Prva stvarna zajednička podklasa κ′

U=||u||²,Z=||∇u||²,A=||Lu||², Q=UZ, κ=UA/Z², Y=Z′/2, S_D=−(log √(Z/A))′. Iz pune bilance:
    K′=(log κ)'=2 S_D−2Y/Z−2νZ/U.
Dakle ako Y≥0 i S_D≤0, obavezno K′<0, čak i kad Q′≤0 (jače od samo G6 zabrane). Ako K′≥0 pri Y≥0, F4 je nužna. Nije postavljena hipoteza monotonosti κ. Dodatna trihotomija sign K′ -> exact child label.

Iz 360 nenultih existing labels ×3 formalna κ sign-a, 288 otpada iz ovog strogog odnosa: 792 preostala nužna labels (438 outside,73 outside L5 growth). Ovo je exact finite refinement, ne fizički broj stvarnih putanja. U R³ nultu i single-shell degeneraciju ne pretpostavljamo: nenulti L² nema Fourierovu podršku samo na sferi.

## 5. Zajednička W podklasa — isti rad ne računati dvaput

Neka C=||Λ^(1/2)u||², V=Q−C²>0, W=C V/Q=C−C³/Q; β=1−3C²/Q, a=C³/(UZ²)>0. Iz prethodnoga W izvoda (CORE_VARIANCE_REGENERATION_AUDIT) P_W=a P₂+β P₁, W′/2=P_W−νB, B≥v²Z²/C>0 s v=V/Q. Nadalje C′/2=P₁−νM₃, M₃>0, a obična derivacija W daje točno
    W′=β C′+(C³/Q²) Q′.
Stoga sign P_W mora biti sign zbroja a P₂ i β P₁, sign W′ sign zbroja β C′ i pozitivnog faktora Q′. Nula se ne izbacuje. Ako su dva znaka jednaka ili jedan nula, znak zbroja prisiljen; ako su suprotni, znak može ovisiti o magnitudi i ostaje otvoren. Spoj s P_W>W′/2 i P₁>C′/2 daje dodatne NUŽNE klauzule prije bilo kakve daljnje pretrage.

[audit_kappa_W_class_refinement.mjs](audit_kappa_W_class_refinement.mjs) stvarno izvršava egzaktni cjelobrojni truth-table gate na 262440 formalnih nenultih proširenih oznaka (360 ×3^6 za sign K′,β,P₁,C′,P_W,W′). Rezultat 241440 zabranjenih, 21000 algebraički dopuštenih (9534 safe,11466 outside,1911 outside L5). Ovo nije PDE-realizability SAT niti novih 21000 neovisnih pretraga: odrediti scope i koristiti iste implikacije/deduplikaciju. W nelinearni potpis i viskozna cijena su iz ISTE bilance; ne dodavati W budget uz κ kao nezavisnu rezervu.

Dodatno, za magnitudnu podklasu: Hölder na energetskoj spektralnoj mjeri daje Z³≤C²A, strogo u nenultom R³ L². Zato (C²/Q)κ>1. Ako β≥0 (C²/Q≤1/3), obavezno κ>3; ako κ≤3, β<0. Ovo vrijedi neovisno o vremenskoj dinamici i može filtrirati sljedeće magnitudne podklase, ako ih zaključamo. Ne naslijepo množit sve opcije.

## 6. Što se već zna, što je zadatak

DOKAZANO: cjelovita početna sign-particija, svih 210 vanjskih početnih kodova fizički ostvarivo, globalni svjedoci za 175 kodova (uključujući svih 35 rastućih); ne i globalnost svakog člana. 209 terminalnih singleton outside repova UNSAT i tri maksimalna liveness UNSAT podsupa. U ovoj bilješci: prebrojiva matematička hijerarhija definiranih predikata, egzaktna pravila nasljeđivanja/dedup, osam minimalnih logičkih obveza, konkretne κ/W nužne sign podklase. Nema novog 3DNS runa.

Sljedeći prioritet: iz pune dinamike dokazati univerzalnu ogradu za što veće podklase koje sadrže G6/F4/L5 ponovljivu akciju, uz stvarni κ regeneration i W signed ledger, bez trošenja novih rezervi. Pokriti sve granice nule, sve padove i povratke, puni isti tlak i stvarni t=0. Ako rezultat vrijedi samo na jednoj podklasi, sačuvati ga tamo, zatvoriti roditelja tek iscrpnim dokazom. **Globalna regularnost ostaje OTVORENA.**


## Dodatna dijagnostička os: rani signal / potpisani trzaj (EJ-v1)

[Izvod i klase](EARLY_SIGNAL_GLOBAL_EVENT_CLASSES_AND_JERK_CLOCK.md), [CORE egzaktni registar](early_event_core_registry.json), [NEMESIS skener stvarnih povijesti](early_event_nemesis_archive_scan.py). Ovdje su E,Z polunorme, Y=Z′, Q=Y′, F₂=ZQ−2Y²; ne miješati sa starim oznakama Q=UZ, L5 ili G6. CORE neovisno enumerira 27 formalnih trihotomija, 14 je UNSAT iz egzaktne jednakosti, 13 nužno dopuštenih; njih pet unutar Y>0. To nije broj ostvarivih NS klasa. Kontinuirana pozitivna komponenta koja prelazi od β>2 do β<0 mora proći β=2 pa β=0 (uz povratke). Početna ili odsječena komponenta može biti već u usporavanju, a otvorena se ne proglašava dovršenom. NEMESIS zadržava sve stvarne intervale i maske, puni potpisani saldo promjene Q, vrijeme između događaja i energetski rok samo uvjetno na glatki nastavak. Bez novih energetski rezervi; ¾D₃ netaknuto. Globalna ograda regeneracije H ostaje OPEN.


## Iscrpno stablo stvarnih rekordnih povijesti (REGEN-v1)

[Prebrojivi pokrov i kumulativno energetsko sito](REGENERATION_COUNTABLE_CLASS_COVER.md). Na R³, ν>0, bez sile, za nenulti dopušteni u₀, konačan broj stvarnih udvostručenja Z daje prebrojive SAFE klase R_n; dokazana je H¹ implikacija i da eventualno globalno glatka povijest ne može imati beskonačne rekorde. R_inf ostaje OPEN. Na svakom cijelom rekordu bitovi g (regeneracija H na Y>0), b (kočenje H na Y>0), d (pad Z) daju formalno 8 slova, ali d⇒g egzaktno uklanja dva. Konačni prefiksi i STOP daju prebrojivo stablo; beskonačni repovi ostaju pokriveni posebnim klasama. Od prvotnih 255 formalnih recurrent supports 195 otpada; 60 prolazi samo nužne filtre. Sve dopuštene grane zajednički podliježu Σ1/M_j≤E(a)/(ν log2), M_j=max H_+ na istom stvarnom rekordu. Za svaki fiksni linearni prag udio rekorda s M_j≤k(j+1) po dyadičkim blokovima mora težiti nuli u R_inf. Kumulativni potpisani log H i pozitivna obnova definirani bez dijeljenja pri nulama. Nema dodatnog budžeta, globalna regularnost otvorena.

### Zajednički first-passage filter (FRONT-v1)

[Egzaktna cijena stvarno novih nivoa](COMMON_RECORD_FRONT_HARMONIC_ENERGY_LEDGER.md). Na istom zapisu x=ln(Z/Z_j), ρ=running max x, F={x=ρ,x′>0}; ΔE_j=ν∫_F dρ/H+2ν∫_{I_j\F} Zdt egzaktno, bez dvostrukog računanja. Harmonička brzina h_j=ln2/(∫_F dρ/H)≤M_j; razlomak f_j(B_j) novih log-nivoa s H≤B_j mora zadovoljiti ∑ f_j/B_j≤E(a)/(νln2). Za svaki linearni prag B_j=k(j+1), srednji udio sporih novih nivoa po dyadičkim blokovima je sumabilan; treba nestajati, ne samo imati jedan velik vrh. Na H>h0 potpisana log-regeneracija razdvaja se na (β−2)dρ na fronti i F₂/(ZY)dt izvan fronte; oba su dijela obvezna. Istih 60 nužnih formalnih potpisa dijeli ovu jaču ogradu (nije nova klasifikacija niti univerzalni dokaz). ¾D₃ netaknuto.

### Jedinstveni materijalni potpis (MAT-FRONT-v1)

[Potpisani rad i zajednička ograda](COMMON_MATERIAL_SIGNED_WORK_FRONT_BARRIER.md). n=ω/√(2Z), α=Y/(2Z). F₂/(2Z²)=G−3α², G=||D_t n||²−〈n,∇²p n〉+V+C sa stvarnim viskoznim odgovorom V i materijalnim komutatorom C, svi iz istog u. L=ln(max(h0,H)/h0)=W_net−(3/2)ρ+(3/2)ℓ, W_net=∫_{H>h0}G/α dt−3∫_{H>h0,off front}αdt; ℓ=spori prvi nivoi ≤h0E(a)/ν. Stoga ∫_F exp(−[W_net−(3/2)ρ])dρ≤h0 exp(3h0E(a)/(2ν))E(a)/ν. Svim 60 formalnih rekurentnih potpisa zajednička obveza. Dovoljno bi bilo dokazati W_net≤(3/2)ρ+ln[(2+ρ)ln(2+ρ)]+C na divergentno težinskom skupu prvih nivoa; gornja ograda ostaje OPEN. Radijalna cijena dolazi iz normalizacije, ne nove disipacije, ¾D₃ netaknuto.

### Tri praga kočenja i strože REGEN-v2 sito

[Tri kočnice i 28 otvorenih potpisa](THREE_BRAKING_THRESHOLDS_AND_RECURRENT_CLASS_PRUNE.md). Egzaktno Y′=2Z(G+α²), α′=G−α², H′=(G−3α²)/Z, pa sedam reakcijskih zona na Y>0; za četiri znaka (Y,Y′,α′,H′) 17/81 nužno dopuštenih. Na svakoj dovršenoj komponenti Y>0 s oba rubna Y=0, sva vremena globalnih maksimuma strogo su uređena H→α→Y (ne tvrdi se monotonost između ili da komponenta mora završiti). U REGEN slovima m=g+2b+4d, vremenska analitičnost stvarnoga jakog toka + energija isključuju m=0 (konstantan pozitivan H na otvorenom intervalu). Egzaktno m=5 na j≥1 zahtijeva b=1 prethodnog rekorda, pa otpadaju rekurentni skupovi {5} i {1,5}. Od 255 prvotnih formalnih potpisa 227 otpada, 28 ostaje nužno dopuštenih. Ovo nadomješta slabiju brojku 60, nije novi neovisni prostor klasa. Svi 28 nasljeđuju FRONT i MAT-FRONT jedinstveni uvjet. Gornja ograda W_net−3ρ/2 ostaje otvorena; ¾D₃ netaknuto.

### REGEN-v2 završni endpoint audit (ne globalni dokaz)

[Iscrpno sito, četiri skupine i egzaktan ne-NS kontratest](FINAL_RECURRENT_SIEVE_ENDPOINT_AUTOMATON_AND_FULL_NS_GAP.md). Svih 28 preostalih supports prolazi nužnu (+/0) endpoint automaton konzistentnost, uključujući stvarni m=5=(0,+), pa nema dodatnog opravdanog UNSAT samo iz ovog sign modela. Grane A:1∈S (15), B:1∉S,3∈S (8), C:1,3∉S,7∈S (4), D:S={2,5} (1); iscrpne, disjunktne, bez brisanja drugih slova. Analitički prvi doseg s Y=0 ima lokalno integrabilnu 1/H cijenu; nula nije dokaz singularnosti niti isključenja. Ne-NS skalarni kontrolni rep Z~(T−t)^(-3/4) zadovoljava fizički običan E račun i sve m=1 oznake; izgrađena glatka solenoidalna skalirana povijest s istim E,Z pada na punom Lerayevu operatoru (paritet ⇒ P=0, stvarni Y<0). To ne dokazuje da stvarni m=1 nema singularnog člana, nego da sign/energy sito nije dovoljno. Nastaviti na jedinstvenoj MAT-FRONT gornjoj ogradi, ne lažno proglasiti 28 preostalih praznima. ¾D₃ netaknuto.

### Stvarni curl poništaj i zajednički sat rastezanja (STRETCH-FRONT-v1)

[Egzaktni puni račun](MATERIAL_VORTICITY_CANCELLATION_AND_STRETCHING_BARRIER.md). Δu=−curl ω i div n=0 daju 〈n,ΔS n〉=0 integralno. V+C=ν²||Δn||²+2ν∫S:(BᵀB−BBᵀ)=−νλ′−ν²||Δn||²−2ναλ, B=∇n, λ=||∇n||², σ=〈n,Sn〉=α+νλ. Nonnormalni prostorni komutator ima oba znaka na legalnim R³ ulazima (egzaktni Fourier kontratest i curl cutoff). Za b=(S−σ)n,d=Δn+λn: σ′=R_σ−σ², R_σ=||b||²+2ν〈b,d〉+Q_p; Q_p=(1/2)∫|S|²|n|²−(Z/2)||n||₄⁴−∫∇p·(n×curl n). Ovo je alternativna reprezentacija, ne nova cijena. Normalizirano rastezanje K=σ/Z≥H, J={K>k0}; W_K=∫_J R_σ/σ−ν∫_J λ−3∫_{J\F}α. Egzaktno L_K=W_K−3ρ/2+3ℓ_K/2, ℓ_K≤k0E(a)/ν. Kao i MAT-FRONT, dovoljna zajednička gornja ograda W_K≤3ρ/2+ln[(2+ρ)ln(2+ρ)]+C na divergentno težinskom skupu prvih nivoa, ali ostaje OPEN (K≥H, nije ekvivalent cilju H). Sve 28 klasa dijeli istu obvezu. ¾D₃ netaknuto.

### Dvostruka pohrana i plaćeni donori (DOUBLE-STRETCH-v1)

[Egzaktni visoki preostatak](DOUBLE_STORAGE_SIGNED_HIGH_DONOR_BARRIER.md). μ=σ+νλ=α+2νλ, λ′=−2〈b,d〉−2ν||d||²−2C₀, pa μ′=Q_p+||b||²−σ²−2ν²||d||²−2ν C₀. Na B=μ/Z>h₀ log B′=[Q_p+||b||²−2νC₀−D]/μ−3α, D=ν²||Δn||²+ν²||d||². Iz istog negativnog D plaćeni svi niski i miješani velocity-donor sektori, zajedno s niskim komutatorom, do pomičnog K∝(1+Z/Z_ref)^(3/10); ostatak nakon dijeljenja μ≥h₀Z integrabilan običnom energijom na konačnom T. Nema trošenja D₃. Preostaje potpisani R_hi=Q_hh+||b_h||²−2ν C_h−(ν²/2)||Δn||²−ν²||d||² s punim n i svim receiving frekvencijama. Isti FRONT uvjet na W_hi uz −3α izvan fronte i log-barijeru; gornja ograda R_hi ostaje OPEN za sva 28 formalna potpisa. Dva stvarna prostorna kontratesta zabranjuju naivnu točkastu apsorpciju i pretpostavljenu monotonost; nema globalnog dokaza.

### Sumabilna cijena udaljenog tlačnog prijenosa (PRESSURE-DOWNSHIFT-v1)

[Egzaktna lokalizacija visokog tlaka](PRESSURE_DONOR_DOWNSHIFT_SUMMABLE_RECORD_COST.md). Na J={μ/Z>h₀}, q₀=(aμ)^(1/3), a fiksna dimenzionirana konstanta. Svi hh tlačni izlazi q≤q₀ plaćeni su običnom energijom preko q³ Z_h/μ. Za q>q₀, udaljeni usporedivi par donora s m=max(p,r)≥8q ima stvarni Hessian pressure multiplier reda q² (ne m²), pa je cijena ≤Cq⁵(Z_p+Z_r)/(μ m²). Svi takvi izlazi s q⁵≤aμm² imaju zajednički sumabilan trošak, uključujući sve stvarne povrate i ponavljanja donora kroz rekorde. Točan komplement: q>q₀ i ili m<8q ili q⁵>aμm²; barem jedan donor m>q₀/4. Ne troše se dodatni negativni kvadrati i ne pretpostavlja se tlak negativan. U zajedničkom R_hi samo se Q_hh zamjenjuje potpisanim Q_rem, a deformacija, komutator, difuzija i off-front član ostaju u istom saldu. Gornja logaritamska ograda preostatka OPEN za sva 28 potpisa, ¾D₃ netaknuto.


### Difuzijski tlačni gate za SVE donatorske parove (PRESSURE-CURVATURE-v1)

[Prošireni gate svih parova](PRESSURE_DIFFUSION_WEIGHTED_ALL_DONOR_GATE.md). Za iste visokopropusne maske n_p i X_p=||Δn_p||₂, puni solenoidalni identitet daje ||U_p||₂≤√(2Z)p⁻³X_p i ||∇U_p||₂≤√(2Z)p⁻²X_p. Dvije egzaktne Poissonove reprezentacije daju |Q_(q;p,r)|≤CZ min(q⁵/(p³r³), q³/(p²r²))X_pX_r. Iz starog neplaćenog komplementa uzimamo samo ZA≤c_θ εν²(min(p,r)/max(p,r))^θ, A je taj minimum. Geometrijski q-zbroj (8/7) i sumabilna simetrična matrica svih p,r s rednim zbrojem (1+2^(-θ))/(1−2^(-θ)) daju Σ|Q_diff|≤εν²||Δn||₂². Za θ=1/2, ε=1/8 ostaje negativna 3ν²||Δn||²/8 i cijeli ν²||d||². Gate plaća sve dovoljno visoke usporedive parove i dio neusporedivih: s=min(p,r), m=max(p,r), dovoljno s^(5/2)≥64Zm^(3/2)/(c_θ εν²). Sva tri plaćena tlačna sektora disjunktna; Q_diff se ne tvrdi zasebno vremenski integrabilnim običnom energijom. Presudni zajednički potpisani komplement, visoka deformacija, komutator i povrati ostaju OPEN, sa svim 28 formalnim potpisima. ¾D₃ netaknuto.


### Zajednički zatvoren krajnji donatorski rep (EXTREME-DONOR-v1)

[Potpuni izvod za tlak, deformaciju i komutator](COMMON_EXTREME_DONOR_CAP_PRESSURE_STRAIN_COMMUTATOR.md). Tenzor H s Fourierovom potporom |ξ|≥q ne može se spariti s dva n_{<q/2}; zato |〈n,Hn〉|≤8q⁻²||H||∞ X, X=||Δn||₂. Za svaki stvarni još neplaćeni udaljeni pressure par s=min(p,r)≤m/4 grupiraju se potpisani niži donori po (q,m) prije procjene; q∼m, ortogonalnost daje ||∇V||₂≤√(2Z), pa zajedno s usporedivim parovima |Q_left,ext|≤C_p ZX²/M za max donor shell m≥M. Ista receiver-support karika plaća S_m S_low u sirovom kvadratu deformacije. Radijalni mixed član se zasebno kontrolira: |σ_ext|≤C√Z M⁻⁵ᐟ²X², |σ_mid|≤CM³ᐟ²√Z, pa ||b_h||²≤||b_mid||²+C_b ZX²/M bez inflacije mid kvadrata. |2ν C_ext|≤C_c ν√(Z/M)X². Tri odvojene doze po 1/16 iz preostalih 3/8 kvadrata zakrivljenosti daju zajednički rez M∼max(K,Z/ν²) (dimenzionirane konstante), ostatak R_mid=Q_mid+||b_mid||²−2νC_mid−(3/16)ν²X²−ν²||d||². Svi neplaćeni velocity donori sada su iznad K i ispod M, s punim receiver n i off-front povratima; to nije zabrana stvarnih modova iznad M. Zajednička log-ograda još OPEN za sva 28 potpisa, ¾D₃ netaknuto.


### Zajednički pomični prozor donora i primatelja (DONOR-RECEIVER-v1)

[Potpisani prozor pune evolucije](COMMON_DONOR_RECEIVER_MOVING_WINDOW_SIGNED_LEDGER.md). Preostali T=S_mid²−H_mid ima support ≤4M, ||T||∞≤C Z M³ (tlačni maskirani parovi grupirani po (q,m) sa stvarnim potpisom); ||S_mid||∞≤C√Z M³ᐟ². Za tensor support ≤D, N≥2D, receiver iznad N mora imati drugog iznad N/2, pa greška u kontrakciji n ≤C||T||∞X²/N⁴, u ∇n ≤C||S_mid||∞X²/N². Za N≥8M i N⁴≥C ZM³/(ε²ν²), jedna doza ε=1/16 plaća sve high-touching parove; ostaje 1/8 ν²X² i cijeli ν²||d||². Na suprotnoj strani L=min(N,q₀/4,(b μ√Z)^(2/7)), q₀=(aμ)^(1/3); low-low tlak nula, strain ≤CL³Z i komutator ≤CνL^(7/2)√Z. Dijeljeno μ cijena ≤C_data Z, sumabilna običnom energijom i kroz povrate. Potpisani W_A(f;L,N)=〈P_≤N f,A P_≤N f〉−〈P_<L f,A P_<L f〉 zadržava sve low×middle parove. Puni −σ_mid², X,d i off-front član ne mijenjaju se. Ovo je prozor u gornjoj ogradi, ne filtrirana evolucija ni dokaz minimalne skale. Zajednička log-ograda preostatka OPEN; ¾D₃ netaknuto.


### Egzaktni rekordno normalizirani sat i aktivna komponenta (RECORD-CLOCK-v1)

[First-passage normalizacija punog prozora](FIRST_PASSAGE_RECORD_NORMALIZED_WINDOW_CLOCK.md). Z_R=max_{a≤s≤t}Z(s), ρ=log(Z_R/Z(a)), A=B(Z/Z_R)^(3/2)=μ√Z/Z_R^(3/2), J_R={A>h₀}⊂J. Egzaktno (log A)′=R_exact/μ−3ρ′/2, gdje R_exact je izvorni puni, ne procijenjeni numerator. Na fronti A=B≥H, ℓ_R≤h₀E(a)/ν i ∫_F exp(−L_R)dρ≤h₀E(a)/ν, L_R=log(max(h₀,A)/h₀). Na stvarnim record endpointima točno ∫_{J\J_R}R_exact/μ=3∫_{J\F}α (isti prefiks). Svaka dovršena aktivna komponenta ima signed net=3Δρ/2; ako nema novih nivoa, neto nula, ne znači nula unutarnjeg rada. Zato za trenutno aktivnu komponentu od s(t) dovoljno pratiti L_R=∫_s^t R_exact/μ−3(ρ(t)−ρ(s))/2. U gornjoj ogradi R_window i preostali negativni kvadrati ne mijenjaju se; W_R=∫_{J_R}R_window/μ, nema zasebnog α povratnog člana. Zajednička log-ograda W_R≤3ρ/2+log[(2+ρ)log(2+ρ)]+C na divergentno težinskim first-passage nivoima ostaje OPEN (alternativno samo excess trenutne aktivne komponente). Pravi povrati i potpisani rad nisu brisani, nema tvrdnje da je nova procijenjena integrala uvijek manja. Sva 28 formalna potpisa, ¾D₃ netaknuto.


### Koncentrirajuća jezgra i adjungirani puni trzaj (CORE-SIMILARITY-v1)

[Uvjetni stress-test i egzaktni adjungirani račun](CONCENTRATING_CORE_RECORD_CLOCK_AND_ADJOINT_DEFECT.md). Za stvarni n i svaki konačan prostorni D, f_D=∫_D|n|²≤C_S²|D|^(2/3)λ. Na fronti A≥2νλ/Z pa logaritamski donji zahtjev W_R≥3ρ/2+[log(2ν sup_D(f_D/|D|^(2/3))/(C_S² h₀ Z))]_+−C. Uvjetno Z∼τ^(−β), f₀ maseni udio u radijusu Rτ^γ, 0<β<1, 2γ>β daje λ≥dτ^(−2γ), W_R≥(1/2+2γ/β)ρ−C; parabolic β=γ=1/2 zahtijeva 5ρ/2−C. Na kasnom A≤h₀ onda α≤−νdτ^(−2γ), ne mali prolaz kroz nulu; (6) ograničava trajanje svakog neaktivnog intervala, ne broj. To je nužna uvjetna cijena, ne dokaz postojanja. Za fiksni centar i T, y=(x−x₀)/√(ντ), U=√(τ/ν)u, P=τp/ν, Ω=τω, D=τ∂_t−(x−x₀)·∇/2, J_s=∂_sU=c(D−1/2)u, ∂_sJ_s=c(D−1/2)²u s punim fizičkim j=u_tt. Za L=−Δ+(U+y/2)·∇ izvedene egzaktne potpisane adjungirane bilance lokalnog Ω i J_s s w_s−L*w, lokalnim influx rubom i tlačnim P_s sparivanjem; nikakvo prešućivanje težine ili tlaka. Pineau–Vicol Thm 1.9 vrijedi samo uz Type-I + annulus tlak + kasni mali TRENUTNI similarity defect (ne period-return). Alpöge–Buckmaster Thm 1.1 bi pod svojim profile hipotezama zadovoljio parabolic stress-test, ali javni certificate i interval-check nisu uključeni, neovisna potpuna verifikacija nije obavljena. Veza adjungiranog lokalnog rada s traženom gornjom W_R ogradom OPEN; ¾D₃ netaknuto.


### Fokus srednjeg sektora — udaljeni križni primatelji (MID-CROSS-v1)

[Izvod u istoj potpisanoj bilanci](MIDDLE_WINDOW_NONLOCAL_RECEIVER_CROSS_GATE.md). Za l=P_<L n, h=P_{H<|ξ|≤N}n, H≥8L, A_L=||l||∞, B_L=||∇l||∞, već zadržani križni blok Q_far=2〈l,Th〉−4ν C_mid(l,h). Stvarno grupirani tlačni i strain donori daju ||P_qT||₂≤CZ q^(-1/2) X_{≥q/4}, ||P_q S_mid||₂≤C√Z q^(-2)X_q. Fourier support veže q uz visokog primatelja, pa |Q_far|≤C[ZA_L H^(-5/2)+ν√Z B_L H^(-3)] X_{≥H/32}². Odaberemo H=max(8L,(CZA_L/(εν²))^(2/5),(C√Z B_L/(εν))^(1/3)), ε=1/16 iz već postojeće 1/8 zakrivljenosti, samo za stvarni rep. Za μ∼Z i fiksni ν, L∼Z^(1/3), H=O(Z^(3/5)) nasuprot N∼Z; za opći μ ostaje adaptivni H. To nije rez svih visokih primatelja. R_focus=R_window−Q_far+εν²X_{≥H/32}² ≥ R_window; puni radijalni i d-kvadrat, srednji–srednji parovi, bliski križni parovi ostaju. Jedina meta: gornja zajednička aktivna log-ograda iz RECORD-CLOCK, ne nova rezerva ni nova dekompozicija problema. OPEN za svih 28 formalnih potpisa; ¾D₃ netaknuto.


### Fokus srednjeg sektora — spori izlaz brzih primatelja (MID-OUTPUT-v1)

[Potpisani izvod](MIDDLE_WINDOW_REMOTE_OUTPUT_RECEIVER_GATE.md). Za svaki stvarni još zadržani output q, ||P_q T||∞≤CZq³ i ||P_q S_mid||∞≤C√Z q^(3/2), bez log faktora: usporedivi pressure donori sumiraju se Cauchyjem, neusporedivi grupiraju po q,m i moraju imati m∼q. Za preostali receiver par s maksimumom dyadičkog r, output q≤Q(r)=min(r/8,c(ε²ν²r⁴/Z)^(1/3)) prisiljava drugi receiver s≥r/4. Geometrijski q-zbroj i konačna susjedstva plaćaju zajednički |Q_slow|≤εν²X², ε=1/32 iz još raspoloživog 1/16. Disjunktno od MID-CROSS; ostaje najmanje 1/32 curvature i cijeli d-kvadrat, puna radijalna kontrakcija. R_core=R_focus−Q_slow+εν²X²≥R_focus. U T/komutator interakcijama ostaju q>Q(r), uz prethodne masks. Ne tvrdi se scale-comparability ni globalna regularnost. Sada jedini fokus: kumulativni potpisani R_core/μ kroz istu aktivnu rekordnu komponentu, bez nove rezerve; gornja log-ograda OPEN za 28 formalnih potpisa. ¾D₃ netaknuto.


### Fokus srednjeg sektora — stvarno vremensko pamćenje (MID-RENEWAL-v1)

[Egzaktni Duhamelov dvovremenski saldo](MIDDLE_CORE_CAUSAL_THERMAL_RENEWAL_LEDGER.md). D_R=2+Z_R/Z_ref, θ=8log D_R/(νK²), s=max(a,t−θ), ista trenutna maska P_mid daje u_mid=o+f, o=P_mid e^{ν(t−s)Δ}u(s), f=−P_mid∫_s^t e^{ν(t−v)Δ}P div(u⊗u)(v)dv. Na J_R μ≥h₀Z_R, e_o=||∇o||≤C D_R^(−15/2) za s=t−θ; ako s=a, od fiksnog ranog prefiksa nadalje toplinski faktor e^(−νδK²) pobjeđuje sve polinome Z. Stari/miješani T_o koeficijenti na q imaju ||P_qT_o||∞≤Cq³ e_o(e_o+e_f), strain ||P_qS_o||∞≤Cq^(3/2)e_o (stvarni pressure pair masks). Grupiranje stvarnih manjih primatelja po q,r i orderu, nakon svih MID-CROSS/MID-OUTPUT rezova, daje |B_o|≤C√(1+log(2+N/L))[M³e_o(e_o+e_f)+ν M^(3/2)N²e_o]; |B_o|/μ integrabilno na konačnom vremenu i rep→0, BEZ nove curvature/D₃ doze. R_fresh=R_core−B_o zadržava puni −σ_mid² i negativne kvadrate, fresh-only maskirane T i C. Egzaktno B_t(f,f)=∫∫B_t(V(t,v),V(t,w)), C_t(f)=∫C_t(V), s V stvarni puni Leray source i heat, ne neovisni rekordi. Staro pamćenje ne može dati divergentni doprinos; OPEN je kumulativni potpisani fresh dvovremenski rad kroz istu aktivnu komponentu, ista log-meta, svi povrati i 28 formalnih potpisa. ¾D₃ netaknuto.


### Fokus srednjeg sektora — toplinska Gramova cijena preko svih rekorda (MID-HEAT-GRAM-v1)

[Izvod](MIDDLE_CORE_HEAT_GRAM_HARMONIC_RENEWAL_PRICE.md). Za svježi stvarni f, k=|ξ|, a_t=k exp(−νk²(t−v)) na stvarnom prozoru i masci, g=hat(Λf)=∫a_t Fhat, D=(1−exp(−2νk²ℓ))/(2ν). Egzaktno ∫|Fhat|²=|g|²/D+||Fhat−a_tg/D||². Više prozora imaju zajednički Gram G_ij=exp(−νk²|t_i−t_j|)(1−exp(−2νk² overlap))/(2ν) na dopuštenim modovima; stvarni minimalni zajednički rad g*G^+g, ne pojedinačna suma. Na first-passage ρ, stvarni e^(3ρ/10)≲k≲e^ρ znači za svaki k uniformno ∫1_mask dρ/(1+ρ)≤C_inc. Tonelli/Cauchy daje ∫dρ/(1+ρ)∫k^(-3)|g|²/D≤C_inc∫||Λ^(-3/2)F||²≤C E(a)²/ν; isto za prve rekordne duplikacije sa 1/(1+j), bez disjunktnih time windows. Za svaki fiksni B, η_B=||ΛP_{k≤BZ_R^(1/3)}f||²/(2Z_R) ima konačan ∫η_B dρ/(1+ρ). Univerzalno je isključena trajna pozitivna frakcija svježe mid gradient energije ispod BZ_R^(1/3) na divergentno harmonijskom skupu. P>1/3 cijena Z_R^(1−3p) može biti geometrijski mala; visoki leverage i potpisani fresh T,C,−σ_mid² i negativni kvadrati OPEN. Ostaje ista log-ograda R_fresh/μ, ne novi budžet. ¾D₃ netaknuto.


### Fokus srednje jezgre — cijena trajanja stvarne obnove (MID-ASCENT-v1)

[Izvod](MIDDLE_CORE_LAST_ASCENT_THERMAL_INNOVATION_PRICE.md). Za first doublings M_j→2M_j, s_j zadnji doseg M_j prije t_(j+1), h_j=t_(j+1)−s_j, I_j disjunktni i M_j≤Z≤2M_j neovisno o unutarnjoj nemonotonosti; Σ M_j h_j≤E(a)/(2ν). Zamrznuta stvarna maska P_j≤B_j na oba kraja, g_j=ΛP_j[u(t_(j+1))−e^(νh_jΔ)u(s_j)], η_j=||g_j||²/(2M_j) (nije duži f iz MID-RENEWAL). Puni Fhat=−iΠξ hat(u⊗u) ξ daje |Fhat|≤CkE_j, E_j=E(s_j), pa ||g_j||²≤CE_j²B_j³/ν² min(1,(νB_j²h_j)²). Zato Σ√η_j M_j^(3/2)/(E_j B_j^(7/2))≤CE(a)/ν: trajna pozitivna last-ascent inovacija za B_j≤B M_j^(3/7) je nemoguća na beskonačno nizu. Ako udio endpoint enstrofije u istom P_j≥1/2+δ onda η_j≥(√(1+2δ)−1)², pa za full low-pass svaka singularna putanja nužno izbaci barem asimptotski polovicu enstrofije iz fiksnog B M_j^(3/7). Isti H^(-3/2) Gram action na disjunktnim I_j daje Σ 2η_j M_j/[B_j³ D_j(B_j)]≤A_F, D_j(k)=(1−exp(−2νk²h_j))/(2ν). Za B_j≤B M_j^p i η_j≥δ, beskonačna podgrana h_j≤C M_j^(1−5p) nemoguća. Dvije ograde su posljedice iste energije, ne novi budžeti. Još nema prijenosa amplitude η_j na obvezni potpisani fresh T,C rad i gornju log-ogradu; više frekvencije/dovoljna trajanja i malen udio s velikom polugom OPEN. ¾D₃ netaknuto.


### Fokus srednje jezgre — toplinska cijena i potpisana poluga (MID-LEVERAGE-v1)

[Izravni pokušaj zatvaranja](MIDDLE_CORE_HEAT_RATE_SIGNED_LEVERAGE_BRIDGE.md). Weighted Cauchy s a=k exp(−νk²(t−v)) daje |g|²/D≤2∫_s^t exp(−νk²(t−v))|Fhat|² dv. Q(t)=∫ νk² k^(-3)|g|²/D, ∫Q dt≤2A_F≤C E(a)²/ν kroz SVE vremenske povrate i preklopljene prozore, bez separation. W=∫J_R R_fresh/μ≥3ρ/2−C pa egzaktni signed Stieltjes račun daje ∫J_R R_fresh/[μ(1+ρ)]≥(3/2)log(1+ρ)−C; na singularnoj putanji nužno divergira. R_fresh=B_t(f,f)+ell_t(f)−D_0, D_0 puna radijalna i preostala difuzija ≥ν²X²/32. Na stvarnoj mid masci norm q_t(h)=ν∫k|hhat|²/D; Γ=sup_(q_t=1)(B_t(h,h)+ell_t(h)²/(4D_0)), egzaktna frozen affine gain gornja R_fresh≤ΓQ; h test nije fizička realizacija. Dovoljno Γ≤C μ(1+ρ) ili integrabilnost stvarne ponderirane ΓQ/μ. Puna magnitude procjena daje samo Γ≤C M⁴(1+log(2+N/L))/ν² (commutator koristi stvarni λ²≤X²). To može biti predaleko od log cilja. Nema opravdanja za novi sign zaključak; potrebna stvarna pressure/strain i komutator cancelacija na istoj putanji. OPEN, ¾D₃ netaknuto.


### Fokus srednje jezgre — stvarni trzaj pune sile (MID-TIME-IBP-v1)

[Izvod](MIDDLE_CORE_FULL_SOURCE_JERK_TIME_IBP.md). H=F_t−νΔF=−Π div[F⊗u+u⊗F−2νΣ∂_j u⊗∂_j u]=u_tt−2νΔu_t+ν²Δ²u, s punim tlakom u F. Na istom trenutnom P_mid i ancestor s, ∂_v[P_mid e^(ν(t−v)Δ) F(v)]=P_mid e^(ν(t−v)Δ)H(v); f=b+h, b=ℓ P_mid e^(νℓΔ)F(s), h=∫_s^t(t−v)P_mid e^(ν(t−v)Δ)H(v)dv. Egzaktni dvovremenski potpisani B_t(h,h) s oba delay faktora, oba b-h reda i ell_t(b) rubovi. ||∇b||≤Cℓ M^(5/2)e^(−νK²ℓ)||Λ^(-3/2)F(s)||≤C D_R^(-5) na stvarnom s=t−θ; drugi branch s=a je fiksni izvor s heat attenuation. Svi b-rubovi integrabilni preko originalnih maski i μ, bez nove curvature. Stari q_t norm daje ∫q_t(h)dt<∞ iz zajedničkog H_N+H_ν, a nužna signed divergencija ∫R_H/[μ(1+ρ)]≥1.5log(1+ρ)−C ostaje. Zasebni H_ν per-octave estimate ∫m^(-1)||∇P_m h_ν||²≤Cν^(-1)(∫||∇u||²)(∫||∇P_{≥m/4}u||²)→0, ali nije sumabilnost repova; ne odbacujemo H_N−H_ν mixed tlak/transport. Točno otvoreno: upper signed shared H-kernel, bez novih rezova/rezerve. ¾D₃ netaknuto.


### Fokus srednje jezgre — materijalne zone i puni prostorni izvor (MID-ZONES-v1)

[Egzaktne veze i NEMESIS replay](MIDDLE_CORE_MATERIAL_ZONE_SOURCE_REPLAY.md). Za stvarni marker D_tχ=0, high v=P_Hω, d/dt∫χ|v|²/2=∫χ v·[P_H(Sω)−[P_H,u·∇]ω]−ν∫χ|∇v|²+ν∫Δχ|v|²/2; χ i 1−χ interface se ponište. Iz istog R_fresh=B_t(f,f)+ell_t(f)−D_0, Riesz A_t,b_t daju egzaktni ψ=Πe^(ν(t−v)Δ)P_mid(A_t f+b_t); R_fresh+D_0=∫∫u⊗u:∇ψ. Podijeli actual stress χ(v) i 1−χ(v), ne autonomne zone; cross pressure/transport ostaju, full D_0 samo jednom. Test na ranijem TG archive dt/2 96³,128³,160³ od 35.095 do 38.935, tri byte-exact u kontrolne točke svakog replaya. Coarse 40³ parcels FAIL (kvadratura i negativna interpolirana e), zamijenjeno konzervativnim label transportom upwind/minmod, mass defect≤2.78e−17. Ista početna top20% zona po Z_H nosi 68–72% Z_H; na rezu |k|≥16 Δ(A,B) N96=(+.00014506,+.00108160), N128=(−.00022923,+.00050019), N160=(−.00003388,+.00048240). Na završnom presjeku A material rate<0, B>0 sve 3; upwind isti znaci primary. Native MAC stress flux split s punim pressure work: B source N128 −.00034485→+.00177386, N160 −.00057433→+.00103116, globalni P−D+pressure=Y do 3.66e−18; lokalni pressure nonzero i opposite. Jedno periodic TG polje, numerical REFINE, nema univerzalnog uzroka ili kontinuum certifikata. Sljedeća jedina meta: actual povijesni zone-split ψ na signed R_fresh/R_H i gornja log-ograda; ¾D₃ netaknuto.


### Fokus srednje jezgre — egzaktni vremenski prostorni donori i interface audit (MID-ZONES-ADJOINT-v1)

[Izvod i puni replay](MIDDLE_CORE_SPATIAL_DONOR_EXACT_RK3_ADJOINT.md). Za stvarni marker χ, izvori F_A^s=−Π div(χu⊗u) i F_A^d=Π(χF) imaju razliku −Π[(u⊗u+pI)∇χ], komplement suprotan. D_tχ=0 daje (∂t−νΔ)Π(χu)=F_A^s+Π(p∇χ)−νΠ(2∇χ·∇u+uΔχ), zone nisu autonomne. I=f_A^s−f_A^d, AB_s=AB_d+〈I,f_B^d−f_A^d〉−||I||². Na istom TG 96/128/160, t35.095→38.935, 384 stvarne SSPRK3 faze po mreži, adjoint exact discrete heat R=1−x+x²/2−x³/6, stage weights dt(A²/6,A/6,2I/3); full pressure, endpoint scalar closure≤8.68e−19, projected vector residual≤1.60e−12. Direct fresh AB positive +.000633402,+.000355560,+.000343956, stress AB huge negative −.00713114,−.00962556,−.01394220 dominated interface norm (identity closure 1.74e−18); REJECT naive physical brake interpretation. Direct A-only/B-only algebraic endpoints both negative Δ each across 3 meshes, while total Δ positive; no counterfactual NS simulation. B historical stress source share 46%,38%,28%, distinct from material Δ. N128 upwind confirms cross signs. Same actual adjoint method to apply to full R_fresh/R_H; current test high-band discrete endpoint, numerical REFINE, no continuum/global proof. ¾D₃ netaknuto.


### Fokus srednje jezgre — proizvoljne zone, Hardyjeva puna sila i logaritamski toplinski račun (MID-ZONES-HARDY-v1)

[Analitički izvod](MIDDLE_CORE_ALL_MATERIAL_ZONES_HARDY_HEAT_LEDGER.md). Za fiksnu same-history finite/countable partition χ_i≥0, Σχ_i=1, F_i^s=−Π div(χ_i u⊗u), F_i^d=Π(χ_i F); oboje sumiraju F, exact interface remains. Σ||χ_i u⊗u||_(3/2)²≤||u⊗u||_(3/2)², pa Σ_i∫Q_i^s dt≤C E(a)²/ν kroz sve preklopljene prozore, konstantna neovisno o broju zona ili ∇χ_i. CLMS div–curl u_i=u·∇u_i daje H¹ Hardy≤C||u||₂||∇u||₂, Π H¹→L¹ via CZ atoms, stoga ∫||F||₁²≤C E(a)²/ν s punim tlakom ([Bradshaw–Grujić §2](https://arxiv.org/pdf/1303.0257#page=3)). Ne primjenjivati Hardy na χ_i F; umjesto toga Σ||χ_i F||₁²≤||F||₁² i Riemann–Lebesgue daju G(R)=∫Σ_i sup_|ξ|≥R|hat(χ_i F)|²→0 za stvarnu fiksnu partition. Na current donor mask k≤Ce^ρ, heat-time Tonelli daje Σ_i∫Q_i^d/(1+ρ)≤C∫_(k_min)^(Ce^ρ)G(k)/[k(1+log_+k/k_ref)]dk=o(log(2+ρ)); bez ∇χ ograda. O-modul ne uniforman across endpoint-fitted partitions. Za smooth material χ_i, E_i′=−D_i+J_i, J_i=∫p u·∇χ_i+ν∫e Δχ_i; Σ|∫_b^t J_i|≤2E(b), ponderirana monotonic w(ρ) ≤2E(b)w(b) na svakom contiguous interval i punoj povijesti, ne absolute flux niti high pressure work. Istovjetna signed lower ≥1.5log(1+ρ)−C; dovoljna missing lemma R_fresh≤C μΣQ_i^d+μ(1+ρ)L s ∫L_+<∞, ili odgovarajući integrated signed bound. To još OPEN, ne tvrdi se da amplituda sama jamči znak. ¾D₃ netaknuto.


### Fokus srednje jezgre — legalni R³ kontratest kinetičkog prijenosa (MID-ZONES-TRANSFER-v1)

[CORE egzaktni izvod](MIDDLE_CORE_KINETIC_ZONE_TRANSFER_COUNTERTEST_AND_ADJOINT.md). Periodic seed U=(2sin y,0,cos x−.5cos(x+y)), P_mean=1/4>0, ΔU²_mean=3. Curl-cutoff V_R=curl(η(x/R)A_vec), curl A_vec=U, daje legalni C_c^∞ solenoidalni R³ input, P(V_R)=R³ (1/4)∫η³+o(R³)>0. Amplituda c>ν||ΔV||²/P(V), dva disjunktna translated mirror supports u₀=c[V_+(x)+S V_+(Sx)], S=diag(−1,1,1), daju Z′(0)>0. Stvarna jedinstvena lokalna puna NS evolucija (standard H^s), reflection preserved, plane u_n=0 i ∂_n|u|²=0; oba material halfspaces E_i=E/2,D_i=D/2 pa J_i=0 identično, dok Z i odgovarajući high Z rastu u oba. Exact NS scaling podiže cutoff i positive ΔZ∝λ while E∝λ^-1; samo scale-independent/cross-flux direct suppression opovrgnut, ne data-dependent global log bound. Za heat-adjoint ψ, exact direct zone contraction ∫χF·ψ=[∫χu·ψ]+∫∇χ·[(u·ψ)u+ν(ψ_l∇u_l−u_l∇ψ_l)]; stress split cancels advective interface, leaves −pψ+ν mixed gradients, not scalar J. Φ_τ(v)=∫_(actual active endpoint r≥v,s(r)≤v) ψ(r,v)/[μ(r)(1+ρ(r))]dr, total signed W_weight=∫〈F,Φ〉−∫D_0/weight denom. 〈F,u〉=0 exact, CLMS Hardy–BMO ⇒ W_weight≤C E(a)/√ν (∫||Φ_τ−β_τ u||_BMO²)^(1/2). Dovoljno latter=o(log(2+ρ(τ))) along sequence; nužna log growth na singularnoj putanji. Taj adjoint geometric bound OPEN; ne pretpostavljati samo J kao high-work source. ¾D₃ netaknuto.


### Fokus srednje jezgre — dinamički materijalni kanali i tlačni tok (MID-CHANNELS-v1)

[Izvod i NEMESIS timeline](MIDDLE_CORE_DYNAMIC_MATERIAL_CHANNELS_AND_PRESSURE_FLUX.md). Direct F_j^d=Π(χ_j F), C_(i←j)=∫χ_i∇u_H:∇P_H F_j^d; net local gradient derivative=Σ_j C+ν∫χ_i∇u_H:∇Δu_H+∫χ_i′|∇u_H|²/2, not antisymmetric energy exchange. Pressure piece −Π(χ_j ∇p) sums zero over sources, local nonzero. Full material H derivative (∂t−νΔ)F_j^d=Π[χ_j H+(χ_j′−νΔχ_j)F−2ν∇χ_j·∇F], χ_j′=−u·∇χ_j. Exact pressure kinetic J_p=q(p_in−p_out) with equal instantaneous marker inflow/outflow; no material mass crossing. Same TG material top20%, native 96/128/160, 65 samples each +128 upwind 129 samples. Both high cross channels positive at every sample; B ordinary pressure J_p strictly negative all. N128 B revival [35.755,35.815] while pressure part C_(B←A) becomes more negative; old→B channel rises 1.066e−5, B self falls. Pressure cross turns positive only [36.835,36.895], also after revival in finer upwind (local time shift ~.2). N160 pressure cross flips several times without total cross sign switch, global high Y revival earlier. Reject universal pressure-first/suction-intake marker. Native Z/Y closure≤1.31e−18, pressure flux product≤6.10e−17, numerical REFINE. Exact sign and all return history needed for joint R_fresh upper, remains OPEN, ¾D₃ netaknuto.


### Fokus srednje jezgre — jedinstveni višerazinski tensor (MID-MULTILEVEL-v1)

[Izvod i kompletna matrica](MIDDLE_CORE_MULTILEVEL_SPACE_SPECTRUM_TIME_TENSOR.md). Ordered donor p advects q, F_pq=Π[−u_p·∇u_q], F_(j;p,q)=Π(χ_j F_pq); C^E/Z_(i,j;r,s;p,q)=∫χ_i u_r·P_sF / gradient pairing. Receiver BOTH r,s needed: local cross r≠s only cancels after global spatial sum. Local kinetic antisym exchange at fixed p has exact interface ∇χ_i·[u_p(u_r·u_q)+p_pq u_r+p_pr u_q], gradient pair leaves actual ∂u_p deformation and pressure mixed interface. Native DST/DCT full MAC pair projection, actual 2 spatial regions, bands [0,4),[4,16),[16,∞), 324 signed entries/quantity/sample, pressure separate, storage/viscous/marker full receiver pairs. Same TG 96/128/160 3 knots + N128 17 samples; projected force rel≤1.151e−12, global E antisym≤7.304e−16, Z-rate closure≤2.776e−17, old high matrix reproduce≤4.738e−17. Old A→B high M-M pair at end 93.59%,90.42%,88.83% of signed complete channel, N128 17/17 largest positive pair, sampled integral share 94.43%; pressure M-M sign varies. B local r≠s nonlinear gradient work negative at all 9 knots and 17 dense samples, cancels globally, not a new brake/reserve. Fixed illustrative M not identical to analytic adaptive mid window. Actual space–spectrum–time M-M channel persistence now concrete same-history target; full shared upper OPEN, numerical REFINE. ¾D₃ netaknuto.


### Fokus srednje jezgre — zajednička zonska tenzorska ograda (MID-ZONES-TENSOR-v1)

[Izvod](MIDDLE_CORE_ZONAL_TENSOR_PARABOLIC_BALANCE.md). Za stvarne material χ_i, K_i=(1/2)∫χ_i u⊗u, D_i=ν∫χ_i Σ∂u⊗∂u, J_i=∫χ_i sym(F⊗u), K_i′=J_i−D_i+(1/2)∫(χ_i′+νΔχ_i)u⊗u. Interface ostaje i cancels only summed. Backward heat TEST partition h_i(v)=e^(ν(τ−v)Δ)χ_i(τ), nije materijalna putanja, h_i≥0, Σh_i=1, h_i′+νΔh_i=0. PSD K,D daju Σ_i||∫J_i^h||_*≤2E(a) za proizvoljan broj zona, orijentacijski tensor full pressure (ne absolute-time flux). Za real symmetric B, mI≤B≤MI, H_B=B′+νΔB, ∫〈F,Bu〉≤(M−m)E(a)+(1/2)∫[−uᵀH_Bu]_+, from exact weighted kinetic tensor identity. Za material B=Σχ_iB_i ostaje defect Σχ_iB_i′+Σ(−u·∇χ_i+νΔχ_i)B_i; test heat B=Σh_iB_i s konstantnim B_i has H_B=0; resets may cost jumps. Same original all-history Φ_τ, W≤(M−m)E(a)+H_−(B)+C E(a)/√ν ||Π(Φ_τ−Bu)||_(L² BMO)−∫D_0/[μ(1+ρ)]. No division by u, no zone-count penalty. Suffices first three terms o(log(2+ρ)); still OPEN for actual adaptive middle. Correct numerical precision: B N128 r≠s negative NONLINEAR CZ all 17, full CZ+VZ+MZ derivative positive first 12, negative last 5. No free local brake. ¾D₃ netaknuto.


### Fokus srednje jezgre — konzervativni transport i preostala cirkulacija u prostoru brzina (MID-VELOCITY-CURRENT-v1)

[Izvod i R³ kontratest](MIDDLE_CORE_VELOCITY_SPACE_CIRCULATION_ZONAL_RESIDUAL.md). N=−u·∇u, F=ΠN; exact W_τ=∫〈F,Bu〉+∫〈N,Ψ_B〉−D_τ, Ψ_B=Π(Φ_τ−Bu). Za bilo koju glatku time-dependent common velocity potential G(v,z), 〈N,∇_zG(v,u)〉=−∫u·∇_xG(v,u)=0, uključujući arbitrary symmetric spatially constant A(v)u WITHOUT amplitude/time derivative restriction; applies to N only after pressure-exact split. Physical zone V=Σχ_i∇G_i(v,u), signed interface I_G=Σ∫G_i(v,u)u·∇χ_i=−Σ∫G_i∂_vχ_i for material labels, cancels for common G. m=||N||₁, π=|N|dx/m, d²=∫|Ψ_B−V|²dπ≤Σ_i∫χ_i|Ψ_B−∇G_i|²dπ. ∫m²≤(E(a)²−E(τ)²)/ν EXACT using ordinary energy. Joint W_τ≤(M_B−m_B)E(a)+H_−(B)+∫I_G+sqrt[(E(a)²−E(τ)²)/ν]||d||_L²−D_τ. Optimize same B,G, no extra reserve, no global supremum required. Common potential gradients form closed subspace in L²(π), N/|N| orthogonal; actual nonconservative residual remains. Velocity-space measure u_*(N dx) div_z=0, zone divergence=−u_*(u·∇χ_i dx), but not zero: periodic seed U=(sin y,sin x,sin(x+y)), skew Az=(−z_3,0,z_1) gives mean N·AU=1/2, valid R³ curl-cutoff local NS initial witness ∫N·Au_R~R³/2∫η³>0. OPOVRGNUTO cancellation all velocity functions, no singular witness. Sufficient bounded caloric B and common G with ||d||_L²=o(log(2+ρ)) still OPEN; zone-specific interface keeps signed term. Full equation and pressure preserved, ¾D₃ netaknuto.

### Srednji par i obnova H na rekordima (MID-MM-CYCLE-v1)

[Izvodi i precizan doseg](MIDDLE_CORE_MM_CYCLE_WIDTH_AND_RECORD_PRICE.md) · [ponovni račun](spatial_zone_replay/mm_cycle_audit.py). **DOKAZANO** na R³ za globalnu grupu s dva srednja i jednim visokim modom, uključujući oba povratna položaja, vrijedi $|T|\le G^{3/2}d^{3/2}\min\{(2\pi)^{-1/2},\sqrt{d/s}\}$ uz $G=\|\nabla v\|^2$, $s^2=G/\|v\|^2$, $d^2=\|Lv\|^2/G-s^2$. Nulta grupa obrađena odvojeno. Isto vrijedi za cijeli izvor. **UVJETNO** dovoljna cijena iz kvadratnih momenata i nužne iznimne razine su u §5. Za adjungirani blokovni test vrijede zajedničko poništenje gradijenata funkcija svih pojaseva, jedna energijska mjera i nužnost terminalnog defekta (9) pod navedenom ogradom ostatka. **KONTRATEST** promjena jedne polarizacije pri istom visokom unosu daje suprotne predznake globalne proizvodnje. **NUMERIČKI** 128³ udio 94,434 % odnosi se na A→B. Nakon zonskog zbroja sva tri položaja M,M,V daju 43,202 % globalnog visokog primitka iz M,M. Globalni H negativan 17/17. **OPEN** ostaje ograda stvarnog kumulativnog rada svih povrataka. ¾D₃ netaknuto.


### Fokus srednje jezgre — angularni odziv i prostorna kovarijanca na istom stanju brzine (MID-VELOCITY-FIBRE-v1)

[Izvod i R³ kontratest](MIDDLE_CORE_VELOCITY_FIBRE_ZONE_COVARIANCE_AND_ANGULAR_CURL.md). Keep Ψ=Π(Φ_τ−Bu), m=||N||₁, π=|N|dx/m, a=N/|N|, dP(x,i)=χ_i dπ, z=u(x). Conditional means a₀,ψ₀|z and a₁,ψ₁|z,i give exact signed 〈N,Ψ〉/m=C₀+C_between+C_within with C₀=E a₀·ψ₀, C_between=E(a₁−a₀)·(ψ₁−ψ₀), C_within=E(a−a₁)·(Ψ−ψ₁). Direction variances σ₀²+σ_b²+σ_w²=1 EXACT, response V_b,V_w; no marker gradient introduced, count-independent. For smooth velocity test g, G(z)=∫₀¹z·g(sz)ds, g=∇G+r_g, r_g=∫₀¹ s curl_z g(sz)×z ds; C₀=E a₀·(ψ₀−g+r_g). Actual angular turn m E a₀·r_g=∫∫₀¹ s(u×N)·curl_z g(su), u×N=−|u|³ n×(n·∇)n; bound σ_rot sup_|z|>0 |z||curl_z g|. Pure convective magnitude change produces no mean-state circulation. D²=V_b+V_w+||ψ₀−g+r_g||², one Cauchy with direction budget then W≤(M_B−m_B)E(a)+H_−(B)+sqrt[(E(a)²−E(τ)²)/ν]||D||_L²−D_τ. Count independence exact, bounded cumulative D² sufficient, actual D=o(log(2+ρ)) OPEN. CORE witness: U=(sin y,0,sin x), curl-cutoff V=U near origin, curl N(V)(0)=(-1,0,0). Disjoint copies u₀=V(x−b)+V(−x−b) even, N odd, u₀_*(Ndx)=0 EXACT at t=0 but F₀=ΠN≠0; test Ψ=F₀ gives ||F₀||²>0 solely spatial covariance. Legal full R³ local NS data; not actual late adjoint, zero current not claimed for subsequent times. No global proof, ¾D₃ netaknuto.


### Fokus srednje jezgre — potpisani saldo primopredaje zona (MID-ZONE-HANDOFF-v1)

[Izvod i kompletan numerical audit](MIDDLE_CORE_SIGNED_ZONE_HANDOFF_SHARE_LEDGER.md). Same actual native TG old A/surroundings B, high local gradient Z_i, b=Z_B/Z_H, a=1−b; exact b′=(aY_B−bY_A)/Z_H=R_cross+R_self+R_visc+R_label, cross=(aC_(B←A)−bC_(A←B))/Z_H, self=(aC_BB−bC_AA)/Z_H, visc=(aV_B−bV_A)/Z_H, marker=−L_A/Z_H. 324 saved time knots across 96/128/160 minmod +128 upwind: b′>0, self<0, visc>0, label>0, both raw cross channels>0, kinetic pressure_B<0 all. N128 signed share integral (+.247481−.610183+.277666+.199544)=+.114508, actual b .406191→.520665; N160 .409422→.487166, no >half takeover. Pointwise closure≤1.25e−16, sampled quadrature defects≤3.45e−5, continuum REFINE. N128 cross relative switch35.2754–35.3354 earlier than B absolute revival35.7554–35.8154; N160 global rebound first35.3954–35.4554 before relative cross35.5154–35.5754: no universal first sign. 17 N128 full tensors give M-M integrated normalized relative cross .416526 vs total .246431 =169.02%, M-H −.119115 and L-H −.060707 oppose; prior94.43% refers only A→B gross, different quantities. Analytic any finite/countable zones r_i=Z_i/H, J_(i←j)=(r_jY_i−r_iY_j)/H antisym, sum_j J=r_i′, all signed net group handoffs |∫J_group|≤1, Σ_i|∫w r_i′|≤2w(b) for monotone w=1/(1+ρ) on contiguous interval, no count penalty even with returns. Not absolute temporal transfer, individual cycles, disconnected active sums or amplitude bound. Full unnormalized cumulative high/mid signed leverage OPEN. [Reproduction](spatial_zone_replay/zone_handoff_audit.py). ¾D₃ netaknuto.
