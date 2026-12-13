# COMPOSITE39 — vremenska Gramova ograda i puni generički prvi Picardov član na R³
13.12.2026. Nastavak CORE-COMPOSITE38/37, R3-33/34, SPLIT31 i FIELD-GAUSS-SIGNED30. Polazni main 0d05a807997d520a014c96453cf9a886a8e21dcf. Neforsirani puni NS na R³, ν=.08, unitarni Fourier i fizičke Lebesgueove norme. Nema periodizacije, novog DNS-a, native Corea, izmjene PDF-a, vanjske stručne recenzije ili tvrdnje o općoj regularnosti. Roditeljski analitički argumenti i konstante ostaju premise ovoga računa.

## 1. Gram na cijelom vremenskom panelu
Za konačan zbroj solenoidalnih Gaussovih vrtloga jednake početne širine, realnih racionalnih amplituda, osi i središta, neka v(t)=Σ_i A_i w^(-5/2) [α_i×(x-c_i)] exp(-|x-c_i|²/(2w)), w=1+2νt. F=(v·∇)v, T=v⊗v. Svaki pojedinačni ili križni advekcijski član F_i i tenzorski član T_i ima faktor w^-5, polinom P_i(x,z) s racionalnim koeficijentima, z=1/w, te Gauss exp[-z(|x-m_i|²+o_i)]. Za međuvrtložne parove m_i je sredina središta, o_i=|c_a-c_b|²/4. Jedan ili dva prostorna izvoda primjenjuju se na polinom operatorom ∂_k P−2z(x_k−m_ik)P; Laplace i iteracije zadržavaju isti Gauss.
Za Gram dvaju takvih članova, nakon kompletiranja kvadrata:
< F_i,F_j > = (π/2)^(3/2) z^(17/2) exp[-z(o_i+o_j+|m_i-m_j|²/2)] L_ij(z).
L_ij je racionalni Laurentov polinom, dobiven egzaktno iz produkta polinoma i Gaussovih momenata sredine (m_i+m_j)/2 i varijance 1/(4z). Za monom stupnja k jednodimenzionalno očekivanje je Σ_{r=0}^{floor(k/2)} binom(k,2r) μ^(k-2r)(2r)!/(r! 8^r z^r). Ista formula vrijedi za polinomna tenzorska i derivacijska polja.
Članovi s istim nenegativnim eksponentom λ=o_i+o_j+|m_i-m_j|²/2 egzaktno se zbrajaju PRIJE intervalne evaluacije. Za z∈[1/w_right,1/w_left], nakon izdvajanja z^m s m≤0, preostali polinom ima Bernsteinov razvoj na panelu. Njegova vrijednost između je najmanjeg i najvećeg racionalnog Bernsteinova koeficijenta. Množenje intervalom z^m, monotonom ogradom exp(-λz), z^(17/2) i (π/2)^(3/2), uz sve predznake, daje gornju/donju ogradu kvadrata ukupne norme. Donji kraj se može podići na nulu. Eksp i korijeni uzimaju vanjske racionalne ograde kao u gram38/R3-33. Nije procjena iz vremenskih uzoraka. Izračunate su norme F, ∇F, ΔF, ∇ΔF, Δ²F i T; prve pet ekvivalentne su normama Λ^j F, j=0..4, u L².

## 2. Puni prvi Picardov član za stvarno generičku referencu
p=v+d, d(t)=∫₀ᵗ exp(ν(t-s)Δ)N(v(s),v(s))ds, N(a,b)=−P_Leray[(a·∇)b]. Nema izostavljenih parova niti pretpostavljene refleksijske ortogonalnosti. Puni Leray nije točno evaluiran u Gram matrici: za N(v,v) koristi se kontrakcija ||Λ^j P F||₂≤||Λ^j F||₂. Zbrajanjem h puta cijeloprozorska gornja norma dobiva se prenesena ograda D_j≥||Λ^j d||₂, j=0..4, na cijelom panelu. SPLIT31 cijeloprostorna Fourierova ograda daje M_j≥||∇^j d||∞,F preko sqrt(D_{j+1}D_{j+2}/(2π)), j=0,1,2. Ne pretpostavlja se točkasta ortogonalnost v i d.
A=Σ|A_i| |α_i|. Za v koristimo R3-34 geometrijske ograde V=.607 A w^-2, G=1.733 A w^-5/2, H_v=1.8 A w^-3, s_v=.36788 A w^-5/2. Na lijevom kraju panela one omeđuju cijeli panel. Za p kompresijska strain ograda s≤s_v+M1, Hessijan H≤H_v+M2. Puni rezidual R=p_t−νΔp−N(p,p)=−N(v,d)−N(d,v)−N(d,d), uz r0≥||R||₂, r1≥||∇R||₂, r_-1≥||Λ^-1 R||₂:
r0=V D1+G D0+M0 D1,
r1=2G D1+V D2+H_v D0+M1 D1+M0 D2,
r_-1=(2V+M0)D0.
Zadnja slijedi iz pune tenzorske dualne kontrakcije. Ovo su dokazne gornje ograde punog Picardova reziduala, NE egzaktna Gramova evaluacija samog nelokalnog Picardova reziduala. Egzaktni Gram koristi se za neprojicirani izvor F i T, prije Lerayeve kontrakcije. Nijedan nelokalni tlak nije odbačen.
Iz R3-33/34, a=||u−p||₂,b=||∇(u−p)||₂, A*=min(exp(sh)(a_n+h r0), sqrt(exp(2sh)(a_n²+h r_-1²/(2ν)))) i B*=exp(2sh)(b_n+h(H A*+r1)). Strogo A*B*<2πν² zatvara cijeli prozor, a R3-33 konkavna tangenta zadržava preostalu disipaciju pri obnovi b. Preneseni a,b i D_j ne resetiraju se. Standardna lokalna jaka H¹ egzistencija i kriterij nastavka daju glatki prefiks. Nema pretpostavke postojanja punog rješenja do kraja prije provjere. Ovo je a posteriori racionalna certifikacija odabranih početnih podataka, ne numeričko integriranje PDE.
Na krajevima panela dodatno se evaluira konzervativni SIGNED30 dovoljan kriterij m_* (||v||₂+D0+a)(||∇v||₂+D1+b)/(2ν²) iz Jensenove nejednakosti, s egzaktno Gram-ograđenim normama v; prag 294.8679. Ne zahtijeva ortogonalnost opće korekcije. U ovom ciklusu nema novog netrivijalnog ulaza u globalnu zonu.

## 3. Izvršeni audit
Tri geometrije iz COMPOSITE38 (dva, tri, četiri vrtloga s različitim osima/središtima, uključujući negativnu amplitudu u četverovrtložnom primjeru). 30 panela širine Δw=.02 na w∈[1,1.2], 180 cijeloprozorskih normativnih ograda šest veličina. Provjereno preklapanje s roditeljskim izravnim Gram intervalima za tri norme na dvije širine po geometriji (18 provjera); dodatne racionalne regresije 270 čvorova norme (tri točke puta tri norme puta 30 panela), koristeći istu novu formulu. Nisu neovisna PDE provjera, niti je dokaz panelne ograde izveden iz uzoraka.
Najmanje suženje omjera dviju gornjih ograda (trokutasta panelna ograda / nova Gram panelna ograda) kroz svih 10 panela po geometriji:
| broj | L² izvora | gradijent izvora | L² tenzora |
|---:|---:|---:|---:|
|2|1.85185846|1.81247454|1.71713332|
|3|2.60514811|2.77561806|2.43233152|
|4|3.60077051|3.58477604|3.81966522|
Ovo nije omjer stvarne projicirane norme ili stvarne pogreške PDE. Cijeli raspon širina odgovara toplinskom vremenu do 1.25 pri ν=.08, ali to nije certifikat punog NS do 1.25.
Zasebna puna Picardova kontrola: šest konfiguracija (tri geometrije, zajednički amplitudni faktor 1 ili 1.3), h=.005, T=.1. Svih 120 prozora prihvaćeno, svaki θ<1 provjeren u točnim razlomcima. Decimale približne:
| broj | faktor amplitude | T | a gornji | b gornji | krajnji kritični izraz gornji |
|---:|---:|---:|---:|---:|---:|
|2|1|.1|.01080138843|.04796392169|348.75471995|
|2|1.3|.1|.02418279320|.10966675652|608.62956483|
|3|1|.1|.00639236239|.02749511779|225.83539606|
|3|1.3|.1|.01422835682|.06218571935|390.77668726|
|4|1|.1|.00715734751|.03190443296|196.83131796|
|4|1.3|.1|.01593544826|.07229538573|341.39411079|
Najveći omjer prozorske pogreške A*B*/(2π_lower ν²) svih šest je približno .06631. Dvije osnovne generičke geometrije već su imale dovoljan početni kriterij u COMPOSITE38; potvrđeni kraj ispod praga ne računa se kao novi globalni ulaz. Ostale četiri imaju završnu dovoljnu ogradu iznad praga; to ne znači singularnost, niti da nije moguć drugi ulaz. Nema tvrdnje o globalnosti za pojačane podatke. Ovdje su po prvi put u ovoj grani sve usporedive komponente generičke višekomponentne reference uključene u puni prvi Picardov član, a ne tretirane kao mala početna perturbacija simetrične reference.

## 4. Reprodukcija
Iz evidence/CORE-COMPOSITE39: PYTHONPATH=../CORE-COMPOSITE38:../CORE-COMPOSITE37:../CORE-COMPOSITE36:../CORE-COMPOSITE35:../CORE-GAMMA-R3-33:../CORE-GAMMA-R3-34 python interval39.py. SymPy za egzaktne polinome, Fraction za sve odluke. Izvršeno lokalno. Novi blob 17aaecd40552c00dd845efddaf68608e3062d5fc; SHA256 skripte a929700e10aba161649f370cf9631bcd7fe9dce3b611239db2e624851da5e9b4, JSON e3f4e9b0ae5bf00ba34846c2965ab4659088335e64fa656450b0fac0bcd00b6b. Roditeljski blobovi gram38 dca435098042eccd51412da18c0d4c875333241f, composite37 87c67061928fea1e62ef64c157563277188d6637, composite36 f716c6fc8307e35873563b0ab475a51d0a687c96, composite35 8c85471cc4cfb87738dd7ffe9d50081a51c86a24, r3_33 2a9ee06e4c7b5ae0a21f50c5267d089f372eec48, r3_34 a827402fecec407c722841c7aa932eefcb86d5dd. Sirovi JSON lokalni regenerabilan. Sljedeće: zadržati potpisane Gramove članove i u samom nelokalnom Picardovu rezidualu, ne samo u izvornom N(v,v); dokazno ograditi puni Leray/dualne Gramove integrale i točniji kritični spektralni supremum, pa pokušati netrivijalni vremenski ulaz generičkih pojačanih polja. Opći R³ OPEN.
