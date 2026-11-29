# DRNAS CORE · Pretraga slabo vidljivih pobuda u Yang–Millsovu modelu

Franeova teza ugrađena je kao radna hipoteza da postoje vrlo niske energije koje početni mjerni operator slabo vidi. Modul sam odabire kombinaciju mjerljivih veličina i provjerava je na odvojenom lancu simulacije. U kontrolnom primjeru s unaprijed poznatom slabom pobudom odabir kombinacije vraća njezinu energiju 0,02. U novim SU(2) podacima najbolji odabrani izrazi imaju energiju blizu 3,10. Fizički protuprimjer masenom procjepu ostaje neriješen.

## Uloga CORE-a

Korišten je izvor CORE-a s grane development/drnas-core na reviziji 5725ee74c96b412574c41eded81d7dffec86fc62. Postojeći kernel ima modul za racionalne simetrične operatore, javni ulaz run.py i neovisni operator_verify.py. Ovdje dodani modul ym_search verzije 0.1.0 poziva taj ulaz. Kontroler koristi NumPy/SciPy za numeričko traženje amplituda. CORE proizvodi točne certifikate pozitivnosti racionalnih matrica izvedenih iz podataka. Svi rezultati i certifikati su provjereni zasebnim kontrolama. Puni spektar Yang–Millsove teorije zadržava status NO_CONTINUUM_CERTIFICATE.

## Što se pretražuje

Izraze čini osam osnovnih funkcija. Ako je W normalizirani trag jedne elementarne petlje, prve četiri su znakovi SU(2) reprezentacija χn = Un(W) za n od 1 do 4. Ovdje je χ1 = 2W, χ2 = 4W²−1, a više se funkcije grade rekurzijom. Tri daljnje funkcije su Wz Wz+r za udaljenosti r = 1,2,3. Osma je (Wz² Wz+1 + Wz Wz+1²)/2. Na svakoj ravnini vremena formira se najdulji prostorni val s fazom exp(2πiz/L). Ispituje se jedna linija petlji i prostorno raspoređene disjunktne linije. U potonjem slučaju četiri izbora pariteta poprečnih koordinata imaju vlastite amplitude, a rezultati se usrednjavaju.

Za svaki od 255 nepraznih podskupova automat minimizira Rayleighov kvocijent cᵀDc/(cᵀSc). S je matrica jednakovremenskih korelacija operatora, a D matrica njihovih gradijenata ponderirana s 1−W². U točnom osnovnom stanju Hamiltonijana s električnim i magnetskim koeficijentom jednakim jedan ovaj kvocijent jest energija OΩ iznad osnovnog stanja. U našem konačnom Wilsonovu uzorku on je numerička procjena toga kvocijenta.

Geometrijska ograničenja malih kutija stvaraju točne linearne ovisnosti. Podskup s gotovo singularnom normom odbacuje se. Među valjanim kandidatima bira se onaj s najmanje članova čija je trening energija unutar 0,2 % najboljeg pronađenog rezultata. Sve amplitude i članovi zamrznu se prije čitanja odvojenog lanca. Obje uloge lanaca se zamjenjuju. Dvije zamjene dijele uzorke i njihove rezultate ne tretiramo kao neovisne procjene. Ukupno je ispitano 3060 podskupova, od kojih su 2548 zadovoljila uvjet neovisnosti.

## Novi podaci i rezultat

Korištene su kutije L=4,8,12, vremenska duljina T=32, korak δ=0,25 i Wilsonove sprege βs=δ, βt=2/δ. Za svaku kutiju izvedena su dva lanca od 256 prolaza zagrijavanja i 1024 izmjerena prolaza. Seed je 490000+100L+i, pri čemu je i=0 za uređeni, i=1 za slučajni početak. Matrice se spremaju kao sredine 16 uzastopnih prolaza. Analiza koristi blokove po 64 prolaza. Matrične nesigurnosti, konačna vremenska duljina i korak ograničavaju fizički zaključak. Svi signali su baždarno invarijantni. Pojedina konačna energija u tablici je gornja varijacijska procjena za izabrani operator u granici točnog osnovnog stanja.

Automat je u svih 12 pokušaja odabrao kombinaciju χ1 − približno 0,064 χ2. Relativno poboljšanje prema početnom operatoru χ1 iznosi oko 0,7 % i prenosi se na odvojeni lanac. Parovi udaljenih petlji i više lokalne potencije nisu snizili minimum za dodatnih 0,2 % u ovoj pretrazi.

| L | Raspored | Trening početak | Energija na odvojenom lancu | Statistička standardna pogreška | Poboljšanje (%) |
|---|---|---|---|---|---|
| 4 | linija | uređeni | 3,1120 | 0,0052 | 0,693 |
| 4 | linija | slučajni | 3,1141 | 0,0054 | 0,702 |
| 4 | prostorni | uređeni | 3,1117 | 0,0096 | 0,683 |
| 4 | prostorni | slučajni | 3,1115 | 0,0089 | 0,688 |
| 8 | linija | uređeni | 3,1010 | 0,0022 | 0,696 |
| 8 | linija | slučajni | 3,1054 | 0,0025 | 0,698 |
| 8 | prostorni | uređeni | 3,0910 | 0,0127 | 0,691 |
| 8 | prostorni | slučajni | 3,0994 | 0,0103 | 0,686 |
| 12 | linija | uređeni | 3,1045 | 0,0019 | 0,697 |
| 12 | linija | slučajni | 3,1056 | 0,0016 | 0,698 |
| 12 | prostorni | uređeni | 3,0963 | 0,0088 | 0,696 |
| 12 | prostorni | slučajni | 3,1148 | 0,0124 | 0,686 |

## Ugradnja i testiranje teze

Kontrolni primjer ima tešku pobudu energije 3 i slabu pobudu energije 0,02. Njihovi vektori preklapanja s dvama operatorima su h=(1,1) i w=(1/100,1/5). Prvi operator vidi slabi dio sa svega oko 0,01 % vlastitog početnog signala i daje kvocijent oko 2,9997. Kombinacija (1,−1) poništava teži doprinos i vraća energiju 0,02. CORE provjerava pozitivan racionalni izraz koji potvrđuje energiju tog kontrolnog stanja ispod 0,1. Kontrola je idealna i nema statističkog šuma.

Ispitan je i niz masa 1/j s težinama 2^−j, numerički zadržan kroz 48 članova. Uz jednake relativne preklape svih članova, isti način mjerenja vraća ponderiranu energiju oko 0,693 iako u beskonačnom modelu članovi prilaze nuli. Za guste dijadske mase od 0 do 1 s težinom 2^−j na razini j, zadržane kroz prvih 12 razina, rezultat je 0,5. Time automat bilježi konkretno ograničenje ove metode. Razlikovanje vrlo niskih članova zahtijeva operatore s različitim preklapima s tim članovima ili podatke o vremenskom ponašanju izvan prvog energijskog momenta. Navedeni spektri koriste se kao kontrole osjetljivosti. Spektar fizikalnog uzorka proizlazi iz zadane akcije.

## Što potvrđuju certifikati

Za oba smjera provjere, oba rasporeda i svaku kutiju CORE je dokazao pozitivnu definitnost racionalizirane matrice D−γS za pragove γ=1 i γ=2,5. Time nijedna realna kombinacija u zadržanom konačnom prostoru ne može imati kvocijent ispod praga u toj racionalnoj matrici. Elementi su zaokruženi na 10^−9, uz pohranjenu izvornu matricu u blokovima. Točan dokaz vrijedi za tako zadanu matricu. Statistička nesigurnost i diskretizacija uvjetuju njezinu vezu s fizičkim operatorom. Formalno isključivanje fizičkog spektra zahtijevalo bi još kontrolu tih pogrešaka, cijelog fizičkog prostora i kontinuuma.

## Što još ostaje otvoreno

Pretraga još ne obuhvaća proizvoljne oblike velikih i razgranatih petlji, sve topološke sektore, neograničeni broj zajedničkih pobuda ni limite beskonačnog prostora i nultog razmaka rešetke u istoj fizičkoj skali. Nijedna konačna biblioteka operatora sama po sebi ne može riješiti sva ta pitanja. Ovaj pokušaj povećao je izbor s dvije prethodno zadane mjerne kombinacije na automatsku pretragu nelinearnih funkcija i parova.

## Ponavljanje

Iz korijena paketa pokrenite

    bash core/build.sh
    OPENBLAS_NUM_THREADS=1 python3 core/ym_search/search.py
    OPENBLAS_NUM_THREADS=1 python3 core/ym_search/check_search.py

Potrebni su C++20, razvojna zaglavlja Boost i OpenSSL te Python s NumPy i SciPy. Za novo mjerenje

    cd core/ym_search
    g++ -O3 -std=c++17 sample.cpp -o sample
    ./sample 4 8 491234 .25 0 0 check
    ./sample L 32 SEED .25 256 1024 cold

Posljednji argument može biti hot. Sampler je izveden iz YM41 i pohranjuje 192 stupca u tri simetrične matrice 8×8. Matrice po redu predstavljaju S za liniju, S za prostorni raspored i D za oba. Gradijent se računa analitički, uključujući oba kraja svakog para. Nova mjerenja traže nova imena i zaseban zapis početnih uvjeta.

Prošli su izvorni CORE testovi na 420 formula s tablicom istinitosti, 15 testova operatora, provjere akcije i baždarne invarijantnosti novog samplera te neovisna ponovna provjera svih 25 certifikata. Source manifest bilježi SHA256 datoteka uključenih u paket.

- [Clay Mathematics Institute, Quantum Yang–Mills Theory](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf)
- [Blossier i sur., generalized eigenvalue method](https://arxiv.org/abs/0902.1265)
