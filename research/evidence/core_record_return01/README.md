# Ograda samo na vremenima novih rekorda

Za glatku neforsiranu 3D putanju na ℝ³ do vremena T uzmimo prethodne E, Z, Q, W, L=1+log₊(Z/Z₀) i nenegativni doprinos velikih skala M. Netrivijalni početni podatak ima Z₀>0. Rad na dopuštenim skalama zadovoljava M≤C₀ Z²L, gdje je C₀=C K₀^(3/2)/√Z₀, te R=[W−M−νQ]₊. Procjena vrijedi i za postupno uključivanje rezova. U periodičnom modelu neke konstante ovise o kutiji.

## Zašto smijemo preskočiti povratak ispod dosadašnjeg vrha

Definiramo H(t)=max_{0≤s≤t} Z(s) i skup aktivnog rasta rekorda A={Z=H, Z′>0}. H je apsolutno kontinuiran na svakom kompaktnom glatkom intervalu: porast na intervalu omeđen je ondje ukupnom pozitivnom varijacijom Z. Na otvorenom skupu Z<H maksimum je lokalno konstantan. Na skupu jednakosti derivacije dviju apsolutno kontinuiranih funkcija podudaraju se gotovo svuda, što slijedi iz deriviranja razlike na točkama gustoće njezina nultog skupa. Zato H′=1_A Z′ gotovo svuda. Putanja koja poraste i ponovno padne ispod starog vrha ne povećava H. Može posredno utjecati na sljedeći rekord kroz evoluciju polja.

Neka Φ′(z)=1/[zL(z)] i Φ(Z₀)=0. Kako je H≥Z₀, vrijedi Φ(H)=log(1+log(H/Z₀)). Iz Z′=W−νQ≤M+R i energije slijedi

    Φ(H(t)) ≤ A₀ + ∫_{A∩[0,t]} R/(ZL) ds,    A₀=C₀ E₀/(2ν).

Kubna enstrofijska ograda uz zadržanu viskoznost glasi Z′≤Bν Z³−νQ/2. Na aktivnim rekordima daje

    D_A = ∫_A νQ/Z² ≤ 2Bν ∫_A Z − 2(1/Z₀−1/H(t)) ≤ Bν E₀/ν,

pri čemu su svi integrali do t. Identitet rubnog člana koristi H′=1_A Z′. Bν ovdje označava pozitivnu konstantu koja ovisi o viskoznosti. Ograda za D_A vrijedi na svakom glatkom prefiksu, bez pretpostavke hipotetskog singulariteta ili gornje ograde za duljinu povratka. Cauchy–Schwarz sada daje

    J_A(t) = ∫_{A∩[0,t]} R²/(νQ L²) ds,
    log(1+log(H(t)/Z₀)) ≤ A₀ + √[(Bν E₀/ν) J_A(t)].

Konačnost J_A do prvog mogućeg konačnog T dovoljna je za H¹ nastavak. Broj, trajanje i ukupni nenegativni trošak epizoda ispod rekorda ne pojavljuju se u ovom kriteriju. U Galerkinovoj aproksimaciji isti argument traži uniformnu procjenu J_A po rezoluciji kako bi se dobila uniformna H¹ ograda na ranom dijelu razvoja. Sama numerička konvergencija triju mreža ne daje takvu procjenu. Numerička detekcija Z=H na uzorcima nije dokaz pripadnosti kontinuiranom skupu A.

## Provjera granice zaključka

U glatkom skalarnom primjeru iz RETURN-END01 vrijedi M=0, Z(t)→∞, ∫νQ/Z²<∞, uz beskonačno mnogo epizoda gašenja i povratka. Na A vrijedi R=Z′, pa ∫_A R/(ZL)=Φ(H)→∞. Iz Cauchy–Schwarza tada nužno slijedi J_A=∞. Stoga ni sužavanje na rekorde ne daje univerzalnu ogradu iz samih korištenih skalarnih bilanci. Otvorena PDE procjena odnosi se na preostalu orijentaciju vrtložnosti i visokofrekvencijsku deformaciju upravo kada se podiže prethodni maksimum.

Tri dodatna nativna zadatka provjeravaju algebru ograđivanja promjene Φ, uključujući mogućnost proizvoljnog troška izvan skupa A. Cauchy–Schwarz, Soboljevljeve procjene i derivacija maksimuma izvedeni su analitički. Ograda koristi osi svojstvenih vektora trenutačne deformacije, bez izdvajanja fiksne koordinatne osi.
