# FIZIKA FIRST — adversarijalni troosni puni 3DNS

Base cec094a92ece80cca0a0816b8a5a6014d980ce0b. Jedan fluid, puna neforsirana 3DNS, sve tri komponente, isti tlak i viskoznost. ¾D₃ netaknuto. GLOBAL REGULARITY OPEN.

## 1. Što znači „najteži”

Bez zadane viskoznosti, skale, domena i dopuštene klase početnih uvjeta nema jedinstvenog apsolutno najgoreg početnog polja. Ovdje razdvajamo (i) maksimalnu početnu proizvodnju na konačnoj spektralnoj klasi, (ii) stvaran rast na punoj putanji, (iii) numeričku vjerodostojnost. Ni cilj optimizatora ni rub spektralne mreže nije fizikalna singularnost.

Periodički DNS s izvorom CORE Mesh/Stage: fizički orthogonalni transform, solenoidna Lerayeva projekcija, rotacijski RHS, native RK4, adaptivni CFL. Periodičko je polje 3D, ne reducirana jednadžba ni proizvoljni predznakovni model. Kinetička energija i enstrofija u periodičkom pokusu su prostorni prosjeci E=⟨|u|²⟩/2, Z=⟨|ω|²⟩/2. Za kompaktne pakete uspoređujemo integrale pomnožene fizičkim volumenom. Definicija P=⟨ωᵀSω⟩, D=ν⟨|Δu|²⟩, Z′=P−D.

## 2. Kontrolirani početni protivnici

1. 12 slučajnih početnih faza u sfernoj spektralnoj klasi |k|≤5. Fiksirana **svaka** energija frekvencijske ljuske, dakle isti E=0.5, Z=4.89255963064659 i početni viskozni trošak za sve. Cijeli dopušteni realni solenoidni Fourierov prostor. Optimiziramo samo početno stanje, nikada evoluciju.
2. Dopuštamo preraspodjelu ljusaka unutar |k|≤8,12,16, uz fiksni isti E i Z. Koristimo egzaktno retraction: a→c exp(β|k|²/2)a, β odredi ciljni Z/E monotonom jednadžbom; c ukupni E. Tangentni gradient odstranjuje smjerove a i |k|²a.
3. Kontrole cikličkih troosnih smicanja: u=(sin(y+β sin z),sin(z+β sin(x+φ)),sin(x+β sin(y−φ))) uz β=0…4 i dvije faze; svaka komponenta nezavisna od svoje prostorne koordinate, pa je polje egzaktno solenoidno prije Fourierove projekcije. TG, ABC i početno slučajno polje. Ove klase imaju isti E, ali ne isti Z; usporediti omjere Z/Z₀, ne tvrditi da su optimizacije pri istim uvjetima ovog drugog tipa.
4. Najjače početno polje puštamo uz ν=10⁻⁵, uz usporedbu istog polja na ν=.1. Svi putevi su neovisni početni pokusi, bez resetiranja unutar jedne putanje.
5. Kontrolni marker je jedna fiksirana početna materijalna oznaka iz kontinuirane trigonometrijske optimizacije lokalnog P. Na svim mrežama istog pokusa ista je oznaka, i prati se istim RK4 podkoracima. Prostorni maksimum odvojeno.

Gradient početne proizvodnje: N=Π(u×ω), ℓ=−Δu, P=⟨ℓ,N⟩. Varijacija po solenoidnom v:

    δP = ⟨−Δv,N⟩ + ⟨ℓ,v×ω+u×curl v⟩,
    grad P = Π[−ΔN + ω×ℓ + curl(ℓ×u)].

Integracija po dijelovima na periodičkom prostoru opravdava formulu. Monotona tangentna pretraga i numerička centralna razlika uz fiksirane norme provjereni u kodu. Ovo je lokalna početna optimizacija unutar odabrane klase, ne certificate optimalnosti.

| Početna klasa | E | Z | P | D/ν | minimalni udio preko tri objektivna tenzora* |
|---|---:|---:|---:|---:|---:|
|Slučajna faza seed 9|0.5|4.89256|0.0145973|134.18778|vidi JSON|
|Fiksne ljuske, K5 seed 9|0.5|4.89256|13.968671|134.18778|.15685|
|Slobodne ljuske, K8|0.5|4.89256|33.481373|269.83314|.17435|
|Slobodne ljuske, K12|0.5|4.89256|58.753571|575.20183|.17049|
|Slobodne ljuske, K16|0.5|4.89256|87.526540|1012.49011|.13678|

* Minimum najmanje vlastite vrijednosti podijeljene tragom za velocity covariance, vorticity covariance i fizički prostorni gradient Gram. Svaki je strogo pozitivan; ne zamjenjuje puni tenzorski saldo. U K16 čist udio vrtložnog tenzora po vlastitim smjerovima je (.18596,.21720,.59684). P nije neovisna troosna suma dijagonalnih izvora; mješoviti članovi su dio jedne kontrakcije.

Reynoldsova prijetnja se vidi i iz praga ν=P/(D/ν) za samo početni znak Z′: K5 .10410, K8 .12408, K12 .10214, K16 .08645. Za ν=.1 na K16 najviša početna proizvodnja već gubi protiv vlastite viskozne cijene. Ne zaključivati budući znak samo iz početne vrijednosti.

## 3. Egzaktni R³ argument o odsutnosti apsolutnog najgoreg

Na torusu uzmi konkretno potpuno troosno polje v=(sin y, ε sin z, sin x−sin(x+y)). Neka a=cos y,b=ε cos z,c=cos x−cos(x+y),d=−cos(x+y). A=[[0,a,0],[0,0,b],[c,d,0]], ω=(d−b,−c,−a), pa P_density=ωᵀAω=−acd+3abc. Prosjek abc je nula, prosjek −acd = 1/4. Za ε=1 sve tri komponente i osi su aktivne, E=1, Z=5/4. To je egzaktan pozitivan kubični primjer.

On ima periodički glatki ograničeni vektorski potencijal B=curl(−Δ)⁻¹v, jer je v solenoidalan i bez sredine. Pomnožiti B glatkim rezom χ_L jednakim 1 na kocki stranice 2πL (L cijeli), 0 izvan jedinične dodatne obloge, s uniformno omeđenim derivacijama i uzeti rotor. Dobiveni v_L je glatko kompaktno R³ polje, egzaktno solenoidno. Unutrašnji P integral je (2πL)^3/4; obloga ima volumen O(L²) i uniformno omeđene gradijente, pa je P(v_L)>0 za dovoljno veliki L. Izaberi jedno takvo polje v i skaliraj njegovu amplitudu za fiksnu frakciju ukupne željene enstrofije.

Definiraj v_ℓ(x)=ℓ^(-1/2)v(x/ℓ). Egzaktno (s integralima na R³):

    E(v_ℓ)=ℓ² E(v);  Z(v_ℓ)=Z(v);
    P(v_ℓ)=ℓ^(-3/2) P(v);  ||Δv_ℓ||₂²=ℓ^(-2)||Δv||₂².

Dodaj drugi udaljeni kompaktni solenoidalni paket w s odvojenim nosačem, preoblikovan amplitudom i prostornom skalom kako bi ukupna E i Z bila točno zadana pozitivna E₀ i Z₀, uz fiksni udio Z(v)<Z₀. Za male ℓ preostali E,Z su pozitivni; ako je E_w,Z_w iz baze, scale L_w²= (E_res Z_w)/(Z_res E_w), amplituda²=Z_res/(L_w Z_w). P i obična disipacija na početku se zbrajaju zbog odvojenih nosača; tlak ostaje globalno spregnut u kasnijoj evoluciji. Doprinos w ostaje omeđen dok ℓ→0.

Zato **sama početna energija i enstrofija ne omeđuju P**. Ali pri fiksnom ν viskozna cijena raste brže: Z′_v = p ℓ^(-3/2)−ν d ℓ^(-2). Za p,d>0 maksimum duž ove jednoparametarske familije pri λ=√ℓ=4νd/(3p), s vodećim netom 27p⁴/(256 d³ ν³). To je točan maksimum po ovoj skali, ne po svim početnim uvjetima. Pri ν→0 se može postići proizvoljno velik početni rast, bez tvrdnje o trajnoj regeneraciji. Na fiksnom ν standardna Soboljeva interpolacija ograniči neto Z′ ≤ Cν⁻³ Z³; ne slijedi globalna regularnost. FIZIKA FIRST: nije dovoljan početni nalet; fluid mora nakon njega sam obnavljati povoljnu konfiguraciju.

## 4. Potpisani puni troosni račun

Native Stages daju E′=−2νZ, Z′=P−D. RK4 istim podkoracima akumulira tri integrala Z,P,D. Na čvorovima:
G=⟨ω⊗ω⟩/2, G′=sym⟨ω⊗D_Euler ω⟩. Odvojeno transport, rastezanje, viskoznost i eksplicitna projekcijska korekcija. Svi mješoviti unosi su sačuvani. Veličina eigmin(G)/tr G govori o istodobnoj aktivnosti svih smjerova.

Na dijagnostički proširenoj FFT kvadraturi (4K+3 u svakom smjeru, puni q do 2K) H=∇²(−Δ)⁻¹ q. P′ = ⟨|Sω|²⟩ − ⟨ωᵀHω⟩ + ν⟨2Δω·Sω+ωᵀΔSω⟩ plus stvarni Galerkinov ostatak. Pravi P′ iz diferenciranog native RHS-a, ne iz pretpostavljene kontinuumske formule. Čuva se svih 9 članova −ω_i H_ij ω_j; ukupno je zbroj svih 9, ne trace te matrice. Kinetički tlačni rad nije taj P′. Rubni spektralni udio je enstrofija na zadnjih 20% Cartesian retained-mode rubova, indikator, ne rigorozna pogreška. Pokusi zaustavljaju kad prijeđe .08; uz sve konačne kontrole oznaka REFINE ako rep/projekcija nisu mali. Nikad ne krstiti zaustavljanje blow-upom.

## 5. Rezultati stvarnih punih evolucija (prve kontrole)

Početni fiksno-E/Z protivnici dobiveni su centralnim razlikama gradienta do oko 10⁻¹⁰ relativno. 12 fiksno-ljuskovnih optimizacija završava u rasponu P=13.9338…13.9687; raspon minimalnog udjela objektivnih smjerova oko .153… .158. Promjena ljusaka povećava rast, ne uklanja niti jednu os. Svi pozitivni iznosi P i stvarni Z′ su odvojeni od stope viskoznog prigušenja.

Screening N32 za 10 početnih polja (ν=10⁻⁴), s rubnim upozorenjem .08: slučajno seed9 ×1.407 do .5, opt seed09/08/01/05 oko ×2.17 do .3; TG ×2.43 do 1.5; ciklički β3 ×1.90 do .8, β4 ×1.64 do .5; ABC ostaje na početnom maksimumu. Upozorene terminalne iznose ne proglasiti konvergiranim. Nisu to svih 12 optimiziranih putanja; selekcija po P.

### Brza prva udvostručenja na ν=10⁻⁵

| Polje | Mreža | interval prvog Z/Z₀=2 | omjer na gornjoj granici | spektr. rub na gornjoj granici |
|---|---|---|---:|---:|
|K8|64³|[.100,.125]|2.259269513|.01588447|
|K8|96³|[.100,.125]|2.263464689|.002116917|
|K8|96³, cap dt i CFL /2|[.100,.125]|2.263464689|.002116917|
|K12|96³|[.050,.060]|2.045542924|.008691060|
|K16|96³|[.030,.040]|2.027553171|.024651960|
|K16|96³, cap dt i CFL /2|[.030,.040]|2.027553174|.024651958|
|K16|128³|[.030,.040]|2.038864973|.008099711|

Ovo su intervali uzorkovanja, ne certificirano točno vrijeme prvog dosega. K8 96³ half cap i half CFL ima 246 koraka do .125 (osnovna kroz .125 približno polovice te brojne gustoće). K16 half time + CFL na 96³ ima 183 koraka kroz .07, osnovni 93; stvarni iznosi u prvoj dvostrukoj točki razlikuju se za 2.6e−9. Prostorna razlika K16 u istom t=.04 oko 0.56%; minimalni udio vrtložnog tenzora u tom trenu ostaje oko .13, nije 1D ili 2D redukcija.

Slučajni isti E,Z, ν i mreža 64³ do t=.1 ima omjer 1.01697348, do .3 1.15089803 (rub 8.41e−5); K8 do .1 na 96³ 1.97014608 uz rub .000477621. K8 96³ ulazi i u drugi rekord [0.225,0.250] s 4.15351 na .25 (rub .05793), nastavlja do 4.67211 na .275 gdje upozorenje .08201 prekida numerički test. Drugi rekord još REFINE. K16 128³ u .08 daje 3.43647 (rub .07908); u .09 3.84703, rub .10465 prekida test. Nije dopušteno tvrditi da bi fluid stvarno došao do sljedećeg udvostručenja iz tih zapisa.

### Cijeli tlak pod najtežom troosnom spregom

K16 u t=0: P=87.52654; P′ = +4356.00027 (96³, ν=10⁻⁵). Geometrija +4132.20232, puni tlak +224.092858, ν −.294913, projekcijski ostatak <1e−10. Pri istom trenutku dijagonalni tlak −11765.45515 i mješoviti +11989.54801 -> ukupno +224.092858. Ne oduzimati/zbrajati dijagonalu dvaput.

Na 96³ pri t=.02 tlak već −6596.8735, geometrija +7638.6305, ν −.62881, projekcijski −68.1987. Pri .04 tlak −17859.6604, dijagonalno −41860.6654, mješovito +24001.0050. Geometrija +19052.8386, ν −1.03228, eksplicitna projekcija −700.4094; stvarni P′ još +491.7365. Zato ukupni rast može trajati dok isti tlak snažno koči njegovu proizvodnju. Rezidual nije nula u drugoj točki; brojke treba usporediti s višom mrežom.

Na K8, 96³, t=.1 tlak −2194.39834, geometrija +2345.98158, ν −.110408, projekcija −1.546038; P′=+149.92679, Z/Z₀=1.97014608. Puni tlak je u t=0 +24.84143. Kontrola 64³ t=.1 daje tlak −2195.68113, isti predznak i blizak iznos, ali grublji rep. Sve tri osi su u zajedničkom potpisu. Projekcijska razlika ne izjednačava se s viskoznošću.

Na najjačoj početnoj oznaci K16 Pₘ(0)=1,639,178.23, qₘ(0)=−29,849.27. Do .02 96³ Pₘ=−1,146,654; 128³ Pₘ=−1,266,380. Do .04 128³ Pₘ=−538,572 (isti lokalni q negativan), dok cijeli fluid P>150 i Z/Z₀>2. Odmak diskretnog maksimuma |ω|² od iste materijalne oznake na 128³ je oko .403 u .04. Lokalni iznosi znatno osjetljiviji na mrežu od globalnog Z; ne zadržavati isti maksimum kao da je jedna čestica niti tvrditi konvergenciju markera.

**Viskozna kontrola istog polja**, ν=.1: K16 odmah Z′<0, kroz .25 Z/Z₀=.130764 (rub 2.82e−5). K8 pri istom ν ima početni Z′>0, ali do .25 omjer .4479. Viša početna koncentracija ne jamči trajniji rast; prirodna fizička cijena skale djeluje u punoj jednadžbi.

### Prvi kompaktni paket kao put prema stvarnom R³

Iz K8 koristi se periodički glatki trigonometrijski vektorski potencijal B=curl(−Δ)⁻¹u, centrira na početnu oznaku i uzima u_c=curl(χ B)=χu+∇χ×B s C∞ radijalnim rezom χ=1 do r=.55, 0 od r=1.5. To je jedan egzaktan konceptualni R³ solenoidalni početni uvjet. U DNS-u ga aproksimiramo Fourierovom projekcijom istog analitičkog paketa u kutiji duljine 2π odnosno 4π, uz istu fizičku rezoluciju (64³,128³); zatim finija 96³ u manjoj kutiji. Sve projekcije zasebno obilježene i gubitak početnog reprezentiranja izmjeren.

| Kutija / mreža | odmak početne projekcije L² | integral E₀ | integral Z₀ | integral P₀ | Z(.08)/Z₀ | rub .08 |
|---|---:|---:|---:|---:|---:|---:|
|2π /64³|.0095483|51.841490|1519.023605|7371.693444|1.526876584|.00677418|
|4π /128³|.0098797|51.841156|1518.833131|7371.788353|1.526925902|.00613153|
|2π /96³|.0025721|51.846133|1522.530222|7360.957933|1.526206373|.00090569|

Pri t=.08 integralni tlak u P′ iznosi −394128.40, −394132.39, odnosno −394055.15. Puni integral P i dalje je pozitivan oko +11520…11544. Ista oznaka u središtu paketa ima na finijoj mreži Pₘ(0)=80644.68, t=.04 Pₘ=−62058.77 (qₘ<0). Pri t=.08 Pₘ=−41540.41, diskretni vrh udaljen od nje .548. Dakle stvarno istodobno lokalno kočenje i globalno napajanje, stabilan predznak preko kontrole kutije i mreže. Lokalni iznosi nisu potpuno konvergirani. Periodički embedding nije izračun na cijelom R³: sljedeći korak je zajedno veća kutija i gušća fizikalna mreža, s rigoroznom ograničenom pogreškom projekcije.

Ovdje nismo koristili pretpostavku da je rast P monotono samokočen. Izgubili bismo upravo mješovite tlakove da smo gledali samo dijagonale ili globalni Z. Globalna regularnost i mogućnost beskonačnog ponavljanja ostaju OPEN.

### Dodatna potvrda punog tlačnog tenzora 128³ i ν=10⁻⁸

| K16 vrijeme/mreža | Z/Z₀ | puni tlačni P′ | dijagonalni | mješoviti | geometrija | ν | projekcija | pravi P′ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|.02/96³ half|1.46638646|−6596.874|−33051.602|+26454.728|+7638.630|−.6288|−68.199|+972.929|
|.02/128³|1.46656505|−6586.708|−32727.904|+26141.196|+7649.626|−.6388|−3.448|+1058.831|
|.04/96³ half|2.02755317|−17859.660|−41860.665|+24001.005|+19052.839|−1.0323|−700.409|+491.737|
|.04/128³|2.03886497|−17711.688|−38300.076|+20588.389|+18936.448|−1.2466|−205.982|+1017.531|

U t=.04 ukupni tlačni dio razlikuje se oko .83%, geometrija oko .61%, projekcijski ostatak se smanjuje faktorom oko 3.4. Pravi P′ je razlika velikih iznosa, još amplitudno REFINE. Predznak ukupnog kočenja i pozitivni križni kanal ostaju. 128³ kroz .04 ima maksimalne apsolutne diskretne ostatke: E saldo 1.46e−11, Z saldo 6.77e−9, zatvaranje svih devet komponenti tenzora G′ 2.46e−12. To nije apriorna pogreška kontinuuma.

Na potpuno istom K16 polju, ν=10⁻⁸ na 96³ do .04 daje omjer Z/Z₀=2.027854904 (ν=10⁻⁵ daje 2.027553171), tlačni P′ −17865.55 i geometrijski +19059.09. Viskozna P′ reakcija se smanjuje na −.001033, ali tlačna reakcija i dalje je snažno negativna. Čak i pri toliko maloj ν tlak nije nestao. I ova usporedba je konačna i REFINE.

Zaključak za trenutnu fizikalnu sliku: velika proizvodnja ne ostaje kod istog lokalnog materijalnog maksimuma. Od inicijalno Pₘ>1.6 milijuna u najjačem primjeru, čestica prelazi u Pₘ<0, ali cijeli fluid nastavlja rasti. To je konkretan razlog za praćenje svih troosnih međusobnih prijenosa, svih novih lokacija i zajedničkog salda; lokalno kočenje nije globalna odluka.

## 6. Reprodukcija

U direktoriju worst_three_axis (skripta automatski traži runtime/core/integration u repozitoriju ili koristi DRNAS_INTEGRATION):

    python worst3d.py opt --out ic --N 24 --K 5 --seeds 12 --iters 70
    python energy_enstrophy_opt.py --ic ic/opt09.npz --N 32 --K 8 --iters 120 --out ic/freeK8.npz
    python energy_enstrophy_opt.py --ic ic/freeK8.npz --N 40 --K 12 --iters 140 --out ic/freeK12.npz
    python energy_enstrophy_opt.py --ic ic/freeK12.npz --N 52 --K 16 --iters 120 --out ic/freeK16.npz
    python mark_ic.py ic/opt09.npz ic/freeK8.npz ic/freeK12.npz ic/freeK16.npz
    python worst3d.py run --ic ic/freeK16.npz --N 128 --nu .00001 --T .04 --dt .0025 --sample .01 --track --pressure --pressure-stride 2 --stop-tail .08 --out run_K16.json
    python compact_packet.py --ic ic/freeK8.npz --box 1 --baseN 96 --out ic/packet_box1_N96.npz
    python compact_packet.py --ic ic/freeK8.npz --box 2 --baseN 64 --out ic/packet_box2.npz
    python worst3d.py run --ic ic/packet_box2.npz --N 128 --nu .00001 --T .08 --dt .0025 --sample .02 --track --pressure --pressure-stride 4 --stop-tail .08 --out packet_box2.json

Datoteke ic/opt09.npz, random09.npz, freeK8.npz, freeK12.npz, freeK16.npz u mainu pinaju stvarna korištena početna polja i iste markere. Kompaktna polja rekonstruiraju se iz istog analitičkog χ i istog trigonometrijskog vektorskog potencijala, ne iz proizvoljnog rešetkastog proxyja. Sirovi zapisi imaju sve matrične članove i time-stamped ledger na pohranjenim čvorovima; nisu spremljeni svi puni 3D vremenski Fourier snapshotovi.

### Dulje održavanje rasta: K5 na 112³

Nisu najbrži i najduže aktivni protivnici ista polja. Na blaže koncentriranom K5 (ν=10⁻⁴), neprekidna ista evolucija kroz sve dolje navedene rekorde:

| t | Z/Z₀ 64³ | Z/Z₀ 80³ | Z/Z₀ 112³ | rub 112³ |
|---:|---:|---:|---:|---:|
|.25|1.98242026|1.98287558|1.98299867|.0001064|
|.35|2.53092791|2.53727059|2.54031322|.0016688|
|.40|2.87671371|2.89400527|2.90339614|.0045163|
|.45|3.30182575|3.34046606|3.36550047|.0106445|
|.50|3.86727383|3.94579830|4.00808218|.0230409|

Na 112³ prva dvostruka vrijednost u [.25,.275], druga u [.475,.50]; na 80³ druga u [.50,.525]. Drugi stvarni diskretni rekord postoji na obje mreže, ali točan trenutak i amplituda još REFINE. U .5 112³ puni tlak u P′=−2312.02277, geometrijski +3126.25540, ν −4.38418, projekcija −78.68767, P′=+731.16077. Svi smjerovi i dalje aktivni (eig udjeli G: .17178,.18609,.64213). Pₘ(0)=9108.007, Pₘ(.5)=−31.451, qₘ(.5)=−51.305. Samo cijeli fluid može objasniti drugi rekord: početna oznaka više ne nosi pozitivni P, iako P_global u t=.5 iznosi +77.605.

Native CORE flow.py iz osnovnog main hasha cec094a92ece80cca0a0816b8a5a6014d980ce0b verificiran jednak lokalno korištenoj implementaciji, osim završnog praznog retka. Korišteni su stvarni Mesh i Stage, nije tvrdnja da je izvršena kompletna autonomous CORE kampanja.

### Završetak 112³ i odluka o vjerodostojnosti

Cijeli planirani horizont t=.55 dovršen (536 native RK koraka), bez resetiranja. Z/Z₀=5.04565542 uz rub .04972750; u .525 omjer 4.45448346 uz rub .03374821. Na istoj mreži t=.55 P=135.736754, pravi P′=1726.267019, puni tlačni dio −3449.495789 i projekcijski −418.261683. E saldo ≤2.41e−11, Z saldo ≤2.64e−8, tenzorska algebra ≤1.02e−12. Dva udvostručenja na 112³ (i na 80³) stvaran su rezultat konačne putanje, ne dokaz konvergencije drugog rekorda, ne singularnost. Kasna projekcija i modalni rep traže novu prostornu kontrolu. U t=.50 112³ ima rub .0230, 80³ .0532, 64³ .0782; pri tome Z/Z₀ raste prema 4.00808, što pokazuje zašto rezolucija mora biti dio fizikalnog zaključka.

**PASS (algebra i početni uvjeti):** ista E,Z pri svim odabranim K, egzaktna solenoidalnost unutar finite space, gradient audit, svih 9 komponenti, potpisani energetsko/enstrofijski račun, egzaktan R³ skalni kontratest apsolutnog najgoreg P pri fiksnim E,Z.  
**PASS (konačni numerički trag):** prvo udvostručenje K8/K16 ne pada s prostorno-vremenskom kontrolom; isti marker gubi pozitivan P uz rast globalnog P u punom troosnom fluidu. Kompaktna aproksimacija prolazi rane kontrole dviju veličina kutije i gušće mreže u manjoj kutiji.  
**REFINE:** drugi i kasniji rekordi, pojedinačna amplituda iste čestice, kasni projekcijski ostatak, potpuno certificirani limit cijelog R³.  
**OPEN:** može li fluid beskonačno održati obnavljanje najgore geometrije. Ne tvrditi da je 87.52654 globalni optimum; to je najjači početni protivnik iz ovoga konačnog pretraživanja. ¾D₃ netaknuto.

ZIP sadrži 30 izvršenih screening/fine zapisa, inicijalna polja, izvore, graf i izvještaj. Veliki projekcijski packet_box2 i packet_box1_N96 početni fajlovi izostavljeni su iz ZIP-a zbog veličine; deterministički se ponovno izrađuju naredbama iz odjeljka 6. Nije spremljena puna vremenska sekvenca volumenskih polja između dijagnostičkih čvorova.
