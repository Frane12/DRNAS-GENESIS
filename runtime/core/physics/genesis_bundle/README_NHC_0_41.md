# DRNAS GENESIS 0.41.0 — Quantum RG & Stability

Nadogradnja izvornog 0.40.0. Novi `rg2` ulaz ima zasebni egzaktni NHC auditor, NEMESIS i Memory Firewall (21/39 ulaza). Ne predstavlja potpuno dvopetljno računanje Standardnog modela ni dokaz broja generacija.

## Pokretanje
U `DRNAS_GENESIS_0_13`:

```
python run_all.py rg2 example_rg2_sm.json --seconds 10 --memory proof.sqlite
python run_all.py rg2 example_rg2_alternative_four.json --seconds 10
python benchmark_rg2_041.py --part direct
python benchmark_rg2_041.py --part integration
python benchmark_rg_040.py --part direct
python rg2_experiment.py
python rg2_sensitivity.py
```

Egzaktni generator i auditor koriste standardnu Python biblioteku. Testni harness i numeričke putanje traže NumPy i SciPy. Numerički izlazi su istraživački i nikad ne ulaze u NHC memoriju kao dokazi. Manju nadogradnju raspakirati preko čiste verzije 0.40.0. Arhivski moduli nisu uklonjeni. Svi stariji regresijski ciklusi nisu ponovno izvršeni.

## Matematički model

Redoslijed U(1)_Y, SU(2), SU(3). x_i=g_i^2/(16*pi^2), z_k=y_k^2/(16*pi^2). Za nenulte g_i vrijedi beta_gi = g_i^3/(16*pi^2)*(b_i + sum B_ij*x_j - sum D_ki*z_k). Zadana kutija 0<=x,z<=epsilon je ilustrativni prag, ne dokaz perturbacijske točnosti. Koristi se samo fiksni aktivni sadržaj, jedan kompleksni Higgsov dublet i lijevi Weylovi singleti/fundamentali/dualni fundamentali. Dopušteni dijagonalni Yukawini parovi [doublet_index,singlet_index] su disjunktni po singletu i po orijentaciji Higgsove sprege na dubletu. `copies` označava broj identičnih kopija sadržaja, a ne broj stvarnih generacija. Kod certifikata Yukawine sprege dijele vrijednosti po kopijama. Numerički kontrolni SM primjer dopušta različite dijagonalne vrijednosti po kopijama uz odgovarajuću sumu tragova. Nisu obuhvaćene opće matrice miješanja ni dodatne skalarne sprege.

B_ij = -34/3*C_Ai^2*delta_ij + sum Weyl T_i [2 C_j + 10/3 C_Ai delta_ij] + sum complex scalar T_i [4 C_j + 2/3 C_Ai delta_ij]. T_i uključuje multiplicitet ostalih grupa. D za svaki dijagonalni par računa se iz traga Casimira po Weylovim komponentama: D_Y=2*N*d_color*(Y_L^2+Y_R^2), D_2=N*d_color/2, D_3=2*N za obojeni fundamentalni par (inače 0). Generator koristi izravne indekse, auditor dimenzije i Casimirovu relaciju, a treća kontrola iscrpno provjerava sve kutove afine domene. Dijele teorijske pretpostavke; ne izvodimo kvantne dijagrame od prvih načela.

Izvori: JHEP 07 (2020) 071, dodatak A, jednadžbe A.1–A.4, https://inspirehep.net/files/f0d304ad7be409979525d0035594aa08 (baždarna matrica bez Yukawinih korekcija); opća formula Yukawina traga u dodatku A, jednadžba A3, https://findresearcher.sdu.dk/ws/portalfiles/portal/48093203/pdf ; kontrola jednopetljnog Higgsova i top-Yukawina toka https://doi.org/10.1088/1674-1137/43/2/023102 (A1–A3), uz pretvorbu GUT normalizacije. Kontrolni SM b=(41/6,-19/6,-7), B=((199/18,9/2,44/3),(3/2,35/6,12),(11/6,9/2,-26)).

NHC certifikat `RG2_COEFFICIENTS_CERTIFIED` sadrži koeficijente i egzaktne granice reduciranih beta-funkcija. `RG2_SIGN_REFUTED` daje točku s nenegativnom reduciranom SU(2) beta-funkcijom i x2>0 za zadani zahtjev. Rubni slučaj bez takvog svjedoka može ostati UNKNOWN. `RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED` dokazuje da u zadanoj kutiji ne postoji fiksna točka s gY>0 kada je donja granica reduciranog betaY pozitivna; ne isključuje jake ili neperturbacijske fiksne točke. Nije provedena potpuna klasifikacija fiksnih točaka za gY=0.

## Istraživački pokus

Iz certificiranih masenih blokova 0.39/0.40 odabiru se dijagonalni partneri. Četiri punorangirana alternativna spektra čine dva profila naboja i njihove konjugacije boje. Svi koeficijenti na epsilon=0.01: za ALT1 N=3 reducirani beta2 je u [-101/75,-46/75], N=4 u [89/150,257/150]; za ALT2 gornje granice su -371/600 i 128/75, donje iste. SM N=4 u [-148/75,-43/30]; N=5 ima interval oba predznaka. Pri epsilon=0.02 ALT1/ALT2 i dalje imaju negativnu gornju granicu za N=3 i pozitivnu donju za N=4, pri epsilon=0.04 više ne vrijedi ista stroga klasifikacija. Svih 30 postavki (pet spektara, 1–6 kopija) imaju pozitivan donji betaY u kutiji epsilon=0.01.

Numerički tok: dvopetljni baždarni, jednopetljni Yukawa i lambda, dijagonalni ansatz, V=lambda*(H†H)^2 + maseni član. Za Yukawin par y vrijedi (16*pi^2) beta_y/y=3/2*(y^2-y_partner^2)+Tr-3*(Y_L^2+Y_R^2)*gY^2-9/4*g2^2-8*g3^2 (zadnji član samo za obojene). Tr=sum d_color*y^2, Tr4=sum d_color*y^4, sumiranje preko dijagonalnih parova i kopija. (16*pi^2) beta_lambda=24*lambda^2+lambda*(4*Tr-9*g2^2-3*gY^2)-2*Tr4+3/8*(2*g2^4+(g2^2+gY^2)^2). Model zanemaruje pragove, miješanje, višepetljne Yukawine/skalarne korekcije i efektivni potencijal. Broj prolaza ovisi o mreži ulaza i pragovima. Pozitivan lambda nije dokaz fizikalne stabilnosti, negativan lambda nije dokaz kratkog životnog vijeka vakuuma.

Isti ilustrativni početni g=(0.36,0.65,1.16) na 173 GeV, do 10^18 GeV, y0 u {0.05,0.2,0.4,0.6,0.8,0.93}, lambda0 u {0.03,0.126,0.25}; stop pri lambda=0, lambda=1, max(g,y)=sqrt(16*pi^2*epsilon). 324 uparena zadatka DOP853/Radau, 324/324 slaganje po ishodu i toleranciji, maksimalna razlika krajnjeg log-vremena 1.79e-8. Za N=1..6 broj prolaza SM 7,6,4,4,4,4; ALT1 i ALT2 svaki 7,5,4,0,0,0. Na jednoj petlji N=4 ima četiri prolaza po alternativnom profilu; dvopetljni tok zaustavlja svih osam na g3 pragu oko 10^8.22–10^8.26 GeV. Dodatna provjera 24 uparena toka: za epsilon=0.01 osam prekida, za 0.02 i 0.04 svih osam odabranih konfiguracija prolazi u oba slučaja. Zato numerički cutoff ne dokazuje fizikalni maksimum od tri. Na SM top-only kontroli s jednim y_t=0.93 i lambda0=0.126 prvi lambda=0 na ~10^8.53 (1 petlja) odnosno ~10^8.41 GeV (mješoviti 2/1 red); ilustracija, ne precizna SM predikcija.

## Izvršene provjere

6753/6753 novih izravnih, od toga 1016 koeficijenata, 1016 kutnih provjera, 4644 mutacije; 12/12 dispatcher/memorija/NEMESIS; 8804/8804 prethodni RG 0.40 direct; 16/16 dodatni egzaktni certifikati osjetljivosti. Zasebno 324/324 + 24/24 numeričke suglasnosti (osam ponovljenih konfiguracija), ne formalni dokazi. Rezultati `rg2_041_results.json`, `rg2_041_direct_results.json`, `rg2_041_integration_results.json`, `rg2_041_regression_040_results.json`, `rg2_041_flows.json`, `rg2_041_sensitivity.json` i logovi. Testovi nisu međusobno neovisni znanstveni eksperimenti. Potpuna YM/CORE integracija nije dovršena; nova adaptivna politika nije dodana. Nema dokaza da priroda mora imati tri generacije.
