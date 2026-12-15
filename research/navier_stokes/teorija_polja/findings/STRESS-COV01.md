# STRESS-COV01 — kutna kovarijanca nelinearne sile i minimalna jezgra

15.12.2026. | EGZAKTNO uz pretpostavke; kriteriji nastavka UVJETNI; globalni R³ OTVOREN. Polazni HEAD 50afa2b30f2b7ac81a93df6b1c997f3269a70271. Izvori [RAW08](RAW-REVISION08.md), [TAIL-RATE02](TAIL-RATE02.md), [NS05](RAW-SHELL-NS05.md), [NS07](RAW-SHELL-NS07.md), [TAIL-POOL09](../../../fluid-theory/source/TAIL-POOL09/FINDING.md), [LIFETIME13](../../../fluid-theory/source/LIFETIME13/FINDING.md), [REMOTE-COMMUTATOR14](../../../fluid-theory/source/REMOTE-COMMUTATOR14/FINDING.md). Nije tvrdnja bibliografske novosti.

## 1. Izvod iz pune sile

Za glatko realno solenoidalno polje v na R³, fizički integrali, unitarni Fourier, T=||v||²₂, R=∫ v⊗v dx (pozitivno semidefinitan, tr R=T). Ovdje T označava trag, ne završno vrijeme. Za k≠0, n=k/|k|, a(n)=nᵀRn, Π_n=I−nnᵀ i N(v)=−Π div(v⊗v). Fourierova transformacija L¹ tenzora i Cauchy daju

    |Nhat(k)|² ≤ (2π)^(-3) |k|² a(n)(T−a(n)).

Doista Π_n (v⊗v)n=(n·v)Π_n v, čiji integral apsolutnih iznosa je ≤ sqrt(a(T−a)). To je univerzalna gornja ograda norme, ne tvrdnja o predznaku. Na k=0 sila u divergencijskoj formulaciji je nula. Pojedinačni smjer daje sqrt(a(T−a))≤T/2. Na jediničnoj sferi vrijedi prosjek a=T/3 i prosjek a²=(T²+2 tr(R²))/15 (dijagonalizacija i sferni momenti 1/5,1/15). Stoga

    A(R)=prosjek a(T−a)=(4T²−2 tr(R²))/15
        = 2T²/9 − (2/15)||R−(T/3)I||_F².
    2T²/15 ≤ A(R) ≤ 2T²/9.

Za svaki radijalni realni H sa ∫₀∞ r⁴ H(r)² dr<∞, Plancherel i sferna integracija daju

    ||H(D)N(v)||₂² ≤ A(R)/(2π²) ∫₀∞ r⁴ H(r)² dr.

T=0 daje nulti izvor. Ograda je izravno primjenjiva i na odsječeni solenoidalni v=ℓ iz NS05, ne treba diferencirati adaptivni G. R je globalni drugi moment brzine, ne lokalni Reynoldsov stres ili nova sila. Dimenzije R,T=L⁵/t², A=L¹⁰/t⁴, integral=L⁻⁵, RHS L⁵/t⁴ kao norma sile na kvadrat. Smjer ili faza nelinearnog rada nije određen R; zamjena v→−v čuva R i N, mijenja znak kubnog rada. Ne pretpostaviti pozitivnu dekoherenciju ili izjednačiti gornju ogradu s izmjerenim radom.

## 2. Dvije primjene iste ograde

RAW08: H=W−ρ1_{|k|≥K/2}−(1−ρ), podrška |k|<2K. Ukupni nelinearni rad nestaje pa J_W−ρJ_B=<H u,N(u)>. Na Z>0, Pρ≤J_W−ρJ_B. Stoga Pρ≤||L_{2K}u||₂ sqrt(A(R)/(2π²) ∫₀^{2K} r⁴H² dr). U RAW08 S_K vrijedi integrirati tu gornju ogradu uz isti eksponencijalni kernel i normalizaciju B*. To je jednostrana zamjena, nije jednakost; ne zadržava povrat niti dovoljno kontrolira visoke skale iz energije (rast K^(1/2) i nepoznat B* na viskoznom prozoru). U NS05 analogno s H=G−G∞, v=ℓ i izlazom <4K. Stvarni potpisani kvadrat NS07 ima prednost nad odbacivanjem gubitaka.

TAIL-RATE02: za v=u, T=2E, H=1_{|k|<K}, A≤(2/9)(2E)²; ||L_K u||≤sqrt(2E). Prva globalna ograda |J_low|≤C_new E^(3/2)K^(5/2), C_new=√2 C_old/3=2√2/(3π√5)=0.1342112322786321. Stara konstanta 2/(π√5) bila je valjana, ali grublja. Istim optimumom, uz pozitivan završni defekt Δ i τ, Y≥c_new Δ^(9/5)E^(-6/5)τ^(-4/5), c_new=c_old (3/√2)^(4/5)=2.8958788225343004. Integralna konstanta 5c_new, druga (prosječna) TAIL-RATE02 ograda neizmijenjena; uzima se maksimum, ne zbroj. Odsutnost defekta nije H¹ nastavak. Eksponenti nepromijenjeni, integrabilnost ne isključuje Δ>0. Bez tvrdnje da je konstanta globalno optimalna.

## 3. Globalna minimalna jezgra i red obveza

Glatka neforsirana NS: u_t=−Π div(u⊗u)+νΔu; div u=0. Tlak rekonstruirati iz −Δp=∂i∂j(u_i u_j) uz domenske uvjete. E'=−ν||∇u||²; ω_t+u·∇ω=Sω+νΔω; Z'=∫ω·Sω−ν||∇ω||². Lokalna bilanca energije uključuje tok tlaka i rubni rad. Prostorni slojevi i spektralne ljuske DOUBLE-LEDGER01 dijele iste globalne E,Z i rad, ne dvije zalihe; komutator ostaje lokalno. RAW08 i NS03–10 jesu dvije uvjetne formulacije spektralne dinamike, ne nezavisni fizički zakoni; normirane akcije, potpuni kvadrat i varijanca slijede iz iste sile. TAIL-GAP/RATE odvajaju jaki L² trag od H¹ nastavka. TAIL-POOL09 i FT31-I daju uvjetne putove, nijedna premisa nije izvedena za sve podatke. Sačuvati negativne kontrole posmika, faze, aktivacije praznih ljusaka, konačnog ponderiranog lifetime troška. Prvi prioritet: apriorna kontrola potpisanog napajanja na kritičnim prozorima jedne putanje (ne nova varijanta samo Δ). Drugi: FT31-I integral Ψ f³G²; nije dokazano ekvivalentan prvoj obvezi. H12 i EXIT_R3 posebni certifikati početnih podataka; ne tvrditi da su univerzalni dokaz. Prediktivni holdout i prostorno/vremenska konvergencija zasebni od identiteta. Razina dokaza ostaje uvjetna, ali uklanjamo suvišno dvostruko računanje, ne nove premise.

## 4. Provjera i provenance

Lokalni check.py stvarno izvršen: 9000 egzaktnih Fraction regresija sferne formule i granica za 3000 nenegativnih trojki svojstvenih vrijednosti; 6 sintetičkih periodičkih 3D solenoidalnih stanja (16³/24³, tri seeda), 18 radova RAW08 (K=2,3,4). Puna nelinearnost s Lerayem, dvije operator formulacije. Max operator defekt 5.446423283125149e−16; max ukupni rad 2.0816681711721685e−17; max prekoračenje kapaciteta 2.649094069013107e−33 (zaokruživanje). Omjer nove/stare lattice ograde .42445999–.47115615; max |J|/nove ograde .000878905. Lattice koristi stvarni zbroj smjerova, ne kontinuumsku sfernu konstantu. Nije DNS evolucija ni uparena prostorna konvergencija; ograde vrlo konzervativne. TAIL-RATE02 CI 49416909609 SUCCESS, 9000 Fraction, 11520 uparenih prozora, bez kršenja, potvrđeno u logu; output ZIP 16819952902 digest iz Actions metapodataka nije neovisno rehashiran. Novi archive worker predviđen za postojeće NS09 checkpointove, ne ponavlja integraciju.

Pregledani GLOBAL_SYNTHESIS (159 čvorova: 57 egzaktnih, 42 uvjetna, 38 numerički potvrđenih, 18 otvorenih, 4 odbačena; oznake autora, ne nova stručna recenzija), 20 zadnjih runova, 30 otvorenih PR-ova prve stranice, 181 workflow datoteka, README, issue #416, RAW08, NS05/07, TAIL-GAP/RATE, TAIL-POOL09, LIFETIME13, REMOTE-COMMUTATOR14, EXIT63_PENDING. Nije bilo aktivnih/queued runova pri provjeri. Native NS-SAT/MathPhy postoje kao odvojene rute; nisu izvršene jer nova lema nema kodiran formalni PDE adapter. Oba 2.6 PDF-a locirana u Library; nije provedena puna nova recenzija. Stariji razgovori identificiraju EXIT66–71, PR 411–413; izvorni potpuni certifikati 2.03/2.22, EXIT68 ZIP i plan 11.12. nisu dobiveni. Parent 6.15R SHA provjeren. H12, FT31-I, EXIT_R3, UNIFORM_SCALE, GLOBAL_R3 OPEN. Bez proof admissiona.


## Završni CI audit
[Run 49426262122](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49426262122) SUCCESS, job 152139300935, 9 archived fields, 27 diagnostics; max operator 2.15464675490507e−15, max energy cancellation 2.1433756318696166e−16, max cap violation 7.217632636526283e−32. Artifact 16826217046 digest from metadata only; [log-derived audit](../evidence/STRESS-COV01/log_review01.json). No new DNS or continuum convergence. R³ OPEN.
