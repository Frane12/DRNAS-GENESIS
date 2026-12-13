# CORE-AUDIT-BRIDGE11 — revizija predznaka, kritičnog praga i najnovijih CORE rezultata

13.12.2026. Ciljana neovisna revizija BRIDGE08–10, završnog RAW-DYNAMIC36 dodatka i novijih GitHub Actions rezultata. Osnovni presjek kampanja: 22:23:16 Europe/Zagreb (21:23:16 UTC); LOCAL-DONOR02 ponovno provjeren u 22:26:02, još 2/6 dovršeno. RESEARCH_ONLY. Ovim radom nije dokazan globalni R³ kriterij za proizvoljne početne podatke. Nije pokrenuta nova DNS, rerun ili automatika.

## 1. Što se mijenja

1. UNIFIED01 brojač predznaka dobiva tri klase i objavljenu toleranciju. Sirovi podaci i potpisani integrali ostaju sačuvani. Sitni roundoff nije nova negativna kontrola.
2. BRIDGE09 dobiva potpuno objašnjenje izlaska iz kvantilne koordinate u naprijed invariantan mali kritični režim. Ulazak u taj režim za proizvoljan podatak ostaje nedokazan.
3. BRIDGE08 precizira početak dyadičke mreže K; BRIDGE10 eksplicitno daje strogu marginu −νB_H/4 u već navedenom dovoljnom režimu.
4. CONCENTRATION02 dobiva završni status 12/12 uz nedostajući 192³ rezultat; povijesni presjek 11/12 ostaje vidljiv.
5. PDF RAW_DYNAMIC36 označava se kao starija sinteza do tog dodatka. Na str. 452 izraz „glatki donor V” zamjenjuje se terminološki s „fiksni spektralni multiplikator V”; izvod ne zahtijeva da clip-multiplikator bude C∞.

Nisu mijenjani fizički operator, početni podaci, vremenski integrator, workflowi, rasporedi ni dokazna memorija. Nova klasifikacija ne pretvara float podatke u rigorozne intervalne ograde.

## 2. Jedinstvene oznake i domena

| Oznaka u ovom auditu | Značenje | Odnos prema starijim oznakama |
|---|---|---|
| E | ||u||₂²/2 | Ukupna kinetička energija uz navedenu mjeru |
| C | ||Λ^(1/2)u||₂²/2 | A u BRIDGE08–10; nije donorski A_K |
| Z | ||Λu||₂²/2 | Nenegativna polovica norme gradijenta; nije potpisani kontrast Z_K |
| B | ||Λ^(3/2)u||₂²/2 | Kritična viskozna norma |
| Pcrit | <Λu,N(u)> | Nije enstrofijski rad ∫ωᵀSω |
| A_K | <u,L_Ku>/2 | Nenegativna donorska zaliha pri fiksnom rezu |
| J_K, d_K, D_K | Visoki nelinearni rad, viskozni rad, d_K−J_K | D_K može imati oba predznaka |
| P_K | J_K−d_K=−D_K | Polje P u donorskim trace zapisima, nije Pcrit |
| Q_p | K E^p | Razlikovati od Q=||Δu||₂² u DNS dijagnostici |

Analitički BRIDGE08–10 koriste fizičke neperiodičke R³ integrale i unitarnu Fourierovu transformaciju, za glatko solenoidalno neforsirano rješenje i potrebnu integrabilnost. Pregledani DNS koristi periodičku kutiju [0,2π]³ i normalizirani prostorni prosjek. R³ Soboljevljeve/Fourierove konstante ne smiju se bez preračuna primijeniti na te prosjeke. Usporedbe u tablicama su periodičke float dijagnostike, ne R³ certifikati.

## 3. Matematička revizija BRIDGE08–10

Izvorni dokumenti na reviziji f497d53f1cfc2d3a0b051a40e57570b049316b5c ponovno su pročitani i neovisno izvedeni. Nije nađena fatalna algebarska pogreška u sljedećim tvrdnjama:

- parni identitet P_v/C=−4∫q_v dμ i Fourierovi prefaktori 1/(√3π), 1/(√5π);
- H(K,t)=h, ∂_(log K)H=−L, L=2∫w(1−w)dα i (log K)'=(P_H−2νB_H)/L;
- 2(C−h)/E≤K≤Z/(2h), B=B_H+K²h;
- |P_H|≤C_* Z√B_H, C_*=2√2 C_S(1/2)C_S(1);
- uz ℓ=L/(2h), B_H≥K²h(1/ℓ−1), te koeficijenti 1/4 i 27/256 u gornjoj ogradi pozitivne brzine rasta K.

### Mali kritični režim

Kvantil K koristi se samo dok C>h. Za cijeli advecting u Hölder i Soboljevljeva ograda daju |Pcrit|≤C_H√C B. Stoga

\[ C'\le -(2\nu-C_H\sqrt C)B. \]

Ako je 0<h<(2ν/C_H)² i C(t*)≤h, neka je α=2ν−C_H√h>0. Prvim prolazom preko granice C=h slijedi naprijed invariantnost i

\[ C(t)+\alpha\int_{t_*}^t B(s)\,ds\le C(t_*). \]

Nastavak se može izvesti bez endpoint-teorema. Iz Z²≤CB i ||u||₆≤C_S(1)√(2Z) slijedi

\[ \int_{t_*}^t\|u\|_6^4\,ds\le4C_S(1)^4\sup C\int B\,ds
\le 4C_S(1)^4C(t_*)^2/\alpha. \]

To je klasični Serrinov režim L⁴_tL⁶_x, 2/4+3/6=1. Nulti podatak obrađuje se zasebno. Oba h izbora iz BRIDGE09/10 zadovoljavaju strogi prag. Nije dokazano da svaki početni podatak ulazi ispod h prije mogućeg konačnog kraja maksimalnog glatkog rješenja. Bibliografski okvir: J. Serrin, Arch. Rational Mech. Anal. 9 (1962), 187–195, https://doi.org/10.1007/BF00253344.

### Preostala obveza

Integral od F_p=(P_H−2νB_H)/L−2pνZ/E identično je log(Q_p(t)/Q_p(t₀)). Njegova pretpostavljena uniformna gornja ograda kriterij je nastavka, a ne samostalan dokaz te ograde. Potreban je dokaz iz početnih podataka i ν, ili dokaz ulaska u mali režim. Nema dopuštenja da se zbroje zasebno izvedene viskozne rezerve koje koriste isti B.

## 4. Aktualni završeni CI rezultati

| Kampanja | Run | Izvorni head | Ishod pri presjeku |
|---|---:|---|---|
| BRIDGE07 | 49163148495 | fefde9009cb0470cee0ea56e7564e653aa250cfa | 9/9 uspješno; 9/9 empirijski tailB screen |
| LOCAL-DONOR01 | 49163093221 | 3731f9cb498152de8f1939c85f421317f2f20a58 | 6/6 uspješno; 0/6 tail screen |
| LOCAL-DONOR02 | 49164207968 | b22b4d3fb3a7eccb676cb4fff77c2c34f851eb71 | 2/6 završeno; oba screen ne prolaze; ostala četiri rade |
| UNIFIED01 | 49165229304 | f497d53f1cfc2d3a0b051a40e57570b049316b5c | 9/9 uspješno: smoke + 8 DNS; tri shear DNS prolaze screen |
| CONCENTRATION02 | 49162247067 | dc2f2e001da6c9dcf015e41d94a5629729d26699 | dovršeno 12/12; 12/12 empirijski tailB screen |

URL pokretanja je https://github.com/Frane12/DRNAS-GENESIS/actions/runs/RUN_ID. Točni job URL-ovi, izvorni JSON sažeci, vremena i hashovi nalaze se u pridruženoj evidence mapi. CI uspjeh znači da je izvođenje završilo prema ugrađenim assertionima; tail_screen_pass=false ne ruši automatski te workflowe.

### BRIDGE07: kratki broj nije plafon memorije

\[ M=\log(C/C_0)-(19/168)\log(E/E_0). \]

| λ | N | τ | Završni M | Završno fizičko t |
|---:|---:|---:|---:|---:|
| 1 | 64 | .18 | .004280023445753 | .04161029406463 |
| 2 | 128 | .18 | .004003785090150 | .007222588109080 |
| 4 | 192 | .18 | .004073496666274 | .001276724038644 |
| 2 | 128 | 1 | .044190058094005 | .03852384224396 |

Dulji λ2 rezultat je 11.037 puta veći od kratkog. Nije potvrđen plafon oko .004. Dugi test nema zaseban par prostornog/vremenskog profinjenja; pri τ=1 memory-clock replay razlika je 2.0924e−7 i max tailB=5.9218e−6. λ4 par N128/192 uz jednakih 48 koraka ima relativnu razliku M .0002664%. λ1 i λ2 parovi istodobno mijenjaju N i broj koraka; ne proglašavati ih izoliranim vremenskim testovima. Obrnuti znak i veća ν daju negativni završni M u kratkom prozoru. Izvor: jobovi 151236523445,151236523471 i ostalih sedam u evidenciji.

### UNIFIED01: stvarna negativnost i roundoff moraju ostati razdvojeni

Početni shear profil isti je konačni trigonometrijski primjer iz RAW-SCHUR35. Na K=2 egzaktno je J=55/4 i d=ν·348285/128. Zato:

| ν | J | d | D=d−J |
|---:|---:|---:|---:|
| .001 | 13.75 | 2.7209765625 | −11.0290234375 |
| .016 | 13.75 | 43.535625 | +29.785625 |

To ponavlja već poznatu egzaktno negativnu kontrolu; nije novo otkriće univerzalnog protuprimjera. Početni znak ne ovisi o točnosti kasnije vremenske integracije. U ν=.001 trace K2 je D<0 u 7/13 uzoraka do t=.03, a D>0 od t=.035. Pozitivni integral P_K iznosi .16666375213863, dok je pozitivni integral I−d nula: postojeća donorska zaliha može platiti pozitivan rad i bez pozitivne obnove. Kvantil KE pada 366.8752268623→362.3776671914. To ne zatvara univerzalni kumulativni budžet.

Kod shear64 na K6 početni min D≈−7.53793e−17 stari brojač ubraja kao negativan događaj. Novi izvještaj koristi tol=1e−12+1e−10·max(|J|,|d|). Negativnost izvan tolerancije, pozitivnost izvan tolerancije i nerazlučeni predznak daju tri klase; raw_negative_reserve_samples i min_D ostaju. K6 prelazi s jednog sirovog negativnog na nula izvan tolerancije i jedan nerazlučeni uzorak u oba ν slučaja. K2 pri ν=.001 zadržava svih sedam negativnih.

Ta tolerancija je samo pravilo izvještavanja u navedenim bezdimenzijskim jedinicama, nije rigorozna pogreška rješenja. Sintaktička provjera i AST usporedba potvrđuju da su svi originalni operatori, diag, kvantil, početni podaci i RK4 petlja nepromijenjeni. Oba originalna summary.json rekonstruirana su točno iz trace; svi nesignovni metrički podaci, sirovi D/P i integrali ostali su identični. Nije izvedena nova DNS.

### Što je razlučeno, a što još nije

Shear pri ν=.016, N48/64 uz isti dt=.001, ima relativnu razliku završnog C 5.4581e−6%; oba empirijska tail testa prolaze. Reverse N64 uz dt=.0025/.00125 ima razliku C 5.6100e−8%, pa se vremenska greška u toj veličini vrlo dobro smanjila. Ipak reverse N48/64/96 ne prolazi strogi prag repa: na N96 tailQ=1.3910%, prema traženih .1%. Dobro slaganje nižih normi ne zamjenjuje kontrolu visokih derivacija.

Za shear ν=.016 dovoljni projected test prolazi samo početni uzorak (1/13). Gornja ograda θ₀+53.146482133261·low_delta raste s .79153 na 5.9522 već pri t=.005, te na 60.5661 pri .06. To znači da je ta dovoljna perturbacijska procjena postala pregruba; ne znači da je dokazano negativno svojstvo stvarnog operatora. Istodobno stvarni uzorkovani D_K2 ostaje pozitivan. UNIFIED01 hstar=C(0)/4 (.9953 reverse, 52.4083 shear) dijagnostički je izbor, a ne potvrđen viskozno mali prag BRIDGE08–10.

### LOCAL-DONOR01/02: kasni lokalizirani znakovi još nisu stabilni

U LOCAL-DONOR01 svih šest testova pada spektralni screen; max tailB≈75–88%. Samo smanjenje dt na 64³ mijenja završni M s .2354446791 na .2290275232 (2.8019% prema finijem rezultatu), a max P_K6 s .2514908973 na .2689852852 (6.5038%). Prostorne razlike još su veće.

U LOCAL-DONOR02 su pri presjeku dovršeni N96/128 uz isti dt=.000625 i T=.08. Rani K4,t=.005 daje P96=.1111192394 i P128=.1107485769. Kasni K6,t=.05 daje P96=+.7604315050 i P128=−.02049119466. Taj kasni predznak nije prostorno konvergiran. Oba dovršena testa imaju max tailB oko 80%. Ne imputirati rezultate nedovršenih N128 s finijim korakom,192+/−,256.

Egzaktno P_K=(I_K−d_K)−A_K' daje (P_K)_+≤(I_K−d_K)_++(−A_K')_+. Izračunata nenegativna razlika tih strana aritmetička je posljedica identiteta. Za dokaz treba neovisna integralna ograda ukupne pozitivne obnove i pražnjenja donora, ne samo novi naziv iste bilance.

## 5. PDF i posebni racionalni certifikati

Priložena kopija RAW_DYNAMIC36 ima 453 stranice, SHA256 9e5b0c87685307c46702c256dcb6744c6b934fcd24b2224e564f417e54c447cd. Detaljno pregledane i renderirane su str. 450–453; pretražen je cijeli tekst radi verzije i novijih naziva. Ovo nije potpuna recenzija svih 453 stranice.

Postojeći RAW-DYNAMIC36 checker iz Git bloba cff64b91ee201dce6c1f3344efc88cc857ce949f ponovno je izvršen racionalnom aritmetikom: 6976 pozitivnih LDL pivota, μ₀=2107/64000,C_K=7837/8 te četiri ista prefiksa .000459,.001055,.002188,.004906. Najmanji pivot 55/1536 nije donja svojstvena granica. Ti su rezultati posebni periodički prefiksi uz konkretne premise; nova negativna RAW rezerva u drugom režimu ne opovrgava ih.

PDF završava na DYNAMIC36 i ne uključuje BRIDGE08–10, PROJECTED42, COMPOSITION01 ni nove DNS kampanje. PROJECTED42 daje manju dovoljnu konstantu 94.3372352822→53.146482133261 (43.6633%), ali time nije automatski produljen nijedan vremenski certifikat. Nova zasebna PDF dopuna ovog audita (osnovnih 6 stranica s presjekom 22:23 i naknadna sedma stranica s presjekom 22:33) opisuje aktualni presjek i ispravak; izvorna duga datoteka ostaje povijesna verzija.

## 6. Paralelne dopune nakon osnovnog presjeka

Main je tijekom audita dobio RAW-GEOMETRY-QUANTILE-COMPOSITION01 (b2caa4ecf30012020b4d95903cff67f47e0efbff) i RAW-LEAK-CLOCK-COMPOSITION01 (04f44498854e9f18104b54ea4255629753e500c3). Oba commita sadrže samo Markdown. Noviji izričito povlači numeričku sekciju prethodnoga iz dokazne evidencije jer nema neovisno provjerljiv zapis izvođenja u dostupnom kontekstu. Četiri lokalna pilota prijavljena u novijem dokumentu nemaju priložen kod/trace u tim commitima; ovaj audit ih označava REPORTED_NOT_REPLAYED i ne miješa ih s provjerenim job logovima. Analitički identiteti ostaju odvojeni od toga. Faktor 4 iz parnog identiteta nije mijenjan ovim auditom.

## 7. Reprodukcija, ograničenja i sljedeća obveza

Evidencija uključuje izvorne JSON sažetke26 jobova (smoke sadrži dva sažetka), završni CONCENTRATION02 job, parametre/headove, dva puna shear trace/summary para i offline audit predznaka. Stari logovi ostaju izvornici; njihova nova klasifikacija po toleranciji ima schema_version 2. Navesti zasebno uspjeh izvođenja, empirijski screen, izolirano profinjenje, rigorozni interval i domenu. Ako je visoki h blok neaktivan, iz nula negativnih uzoraka ne izvoditi aktivno nelinearno prigušenje.

Prioritet je završiti čitanje već aktivnih profinjenih lokaliziranih poslova, a zatim zadržati samo prostorno i vremenski stabilne signed radove. Za globalni most nedostaje a priori kontrola integralnog F_p ili dokaz pravodobnog ulaska C≤h. Ni opadanje E, ni egzaktna redistribucijska bilanca, ni poboljšana lokalna konstanta to sami ne daju.

Izvori: [BRIDGE07](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49163148495), [LOCAL-DONOR01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49163093221), [LOCAL-DONOR02](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49164207968), [UNIFIED01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49165229304), [CONCENTRATION02](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49162247067), izvorni nalazi BRIDGE08–10/RAW-SCHUR35/DYNAMIC36/PROJECTED42/BRIDGE-FEEDBACK-COMPOSITION01 u istoj mapi. Kod, točni podaci i manifest: [evidence/CORE-AUDIT-BRIDGE11](../evidence/CORE-AUDIT-BRIDGE11/README.md).

## Dopuna 13.12.2026. u 22:33:18 Europe/Zagreb — LOCAL-DONOR02 sada 4/6

Ovo ažuriranje ne mijenja ranije vremenski označene presjeke. Naknadno su dovršeni job151239850457 (128³, sign+, dt=.0003125) i job151239850505 (192³, sign−, dt=.000625). Pozitivni 192³ i 256³ pri ovoj provjeri još rade. Sva četiri dovršena posla imaju tail_screen_pass=false. Izvorni novi sažeci i izračuni usporedbe: [donor02_update_2233.json](../evidence/CORE-AUDIT-BRIDGE11/donor02_update_2233.json).

| Isti podatak 128³,+,ν=.002,T=.08 | dt=.000625 | dt=.0003125 | Promjena prema finijem |
|---|---:|---:|---:|
| završni M | 1.1647370812635867 | 1.1645025112239686 | .0201434% |
| max P_K4, u oba slučaja t=.005 | .11074857690201817 | .11072591232883283 | .0204691% |
| memory replay error | .0009319500264608482 | .00002909285017937968 | oko32 puta manje |

Finiji slučaj i dalje doseže max tailB=.7994827562070743 i max tailQ=.8543006961606062. Rani K4 pozitivan rad ostaje u finijim uzorcima t=.0034375–.0065625, uz dodatne uzorke zbog dvostruko manjeg dt; broj uzoraka nije broj neovisnih događaja. Dokazano je bolje vremensko slaganje navedenih opažanja na N128, ne prostorna razlučivost cijelog prozora.

Obrnuti znak na 192³ daje M_final=1.3161997305885618, max P_K4=.10600537173937846, max P_K6=−.05190483605618386; K6 nema pozitivnih uzoraka. Max tailB=.78024484830598, max tailQ=.838936487561271, memory replay error=.012294356626697311. Ovaj obrnuti početni podatak nije prostorno profinjenje pozitivnog N128 podatka. Njegov rezultat ne zatvara postojeći prostorni test.

Izvori: [128³ fine](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49164207968/job/151239850457), [192³ reverse](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49164207968/job/151239850505). Nema novog izvođenja simulacije u ovom auditu.
