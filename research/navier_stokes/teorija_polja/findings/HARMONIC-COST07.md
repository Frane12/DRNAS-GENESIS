# HARMONIC-COST07 — koliko kinetičke energije odnosi udvostručenje?

15.12.2026. · [Izvod, definicije i reprodukcija](../evidence/HARMONIC-COST07/README.md) · [Lokalni rezultati](../evidence/HARMONIC-COST07/pilot.json) · [GitHub Actions](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49492373463)

## Koja tvrdnja nedostaje

Za glatki neforsirani nestlačivi 3D tok s ν>0 uzmi Y=‖curl u‖², X=‖Δu‖², E=‖u‖²/2, P=∫ω·Sω i F=P−νX. Na torusu dosljedno koristimo prosjeke. Na R³ traži se dovoljan pad za integracije po dijelovima. Kako je E′=−νY i Y′=2F, pri fiksnom a>0 vrijedi

    ∫ [F]₊/[Y(Y+a)] (−dE) = (ν/2) ∫ [(log(Y+a))′]₊ dt.

Težina na Y=0 definira se kao 0. U prozoru udvostručenja desna strana iznosi najmanje ν log(2)/2. Ova jednakost sama ne kontrolira stvarni pad E.

Za uzastopna prva dostizanja Lₙ=2ⁿ(Y(0)+a), Y(0)>0, uzmi samo završni dio [s,b] između posljednjeg dodira Lₙ i prvog dodira 2Lₙ za Y+a. Uz Hₙ=[F(s)]₊+∫ₛᵇ[F′]₊ i Kₙ=Hₙ/[Lₙ(Lₙ−a)] slijedi **ΔEₙ≥ν/(2Kₙ)** za cijeli prijelaz. Dokaz i dovoljan uvjet po blokovima nalaze se u [izvodu](../evidence/HARMONIC-COST07/README.md#uvjetna-ograda). Ključ ostaje neovisna gornja ograda za Kₙ ili njegove zbrojeve. Empirijski minimum iz konačnog broja prijelaza ne može dati takvu ogradu.

## Kontrola iz CLOCK42

Iz [izvornog koda](https://github.com/Frane12/DRNAS-GENESIS/blob/a6eb8217208c14a01fb9513707abd6683fc2f31d/research/challenges/ns_sat_global_clock42.py) lokalno su provjerene funkcije grids, make_row i replay egzaktnim razlomcima, K=1, amplituda 4. Od 18, 34 i 132 retka redom 4, 11 i 42 zadovoljavaju skalarne uvjete. Nijedan od tih 57 redaka nema konačan pozitivni logaritamski integral. Ovo je aritmetička kontrola. Nisu ponovljeni native SAT i NHC.

Za s=1−t, p=3/4, q=2, ν=1 dobiva se Y=8s^(−3/4), E=8+32s^(1/4), X=4s^(−2), P=X+Y′/2. Na razini Y+a=Lₙ vrijedi Eₙ=8+32(8/(Lₙ−a))^(1/3), pa je

    ΔEₙ = 32[(8/(Lₙ−a))^(1/3) − (8/(2Lₙ−a))^(1/3)].

Trošak je reda 2^(−n/3), ukupno 32. Stoga (n+1)ΔEₙ→0 iako su skalarne bilance zadovoljene. Ovo isključuje dokaz predložene harmonijske ograde samo iz tih uvjeta. Nije konstruirano vektorsko rješenje NS s tim ponašanjem.

## Usporedba u punoj periodičkoj evoluciji

Na ε=0,10, ν=0,0025, a=0,1, N=72 utvrđena su dva prijelaza interpolacijom. Drugi pad E bio je 1,779 puta veći od prvog. Na istom prozoru predznak djelovanja tlaka na P′ se mijenjao. Rezultat se odnosi na tu putanju.

Za odvojeni ulaz ε=0,20 završili su razvoj polja, tri usporedne analize i zajednička provjera. [Zapis izvršenja](../evidence/HARMONIC-COST07/registration.json) i [sažeci](../evidence/HARMONIC-COST07/holdout.json) pohranjeni su uz izvorni kod. Neovisno su provjereni SHA-256 i CRC završnog ZIP-a. Ponovljena obrada istih spremljenih dijagnostika dala je bajtovno jednake tri tablice i usporedbu. Time je provjerena reprodukcija izračuna na istim podacima.

| N | dt | Prvi pad E | Drugi pad E | ∫Bp u drugom prozoru | ∫R u drugom prozoru |
|---|---|---|---|---|---|
| 36 | 0,0125 | 0,00733581 | 0,01242887 | 0,00247749 | −0,02569963 |
| 36 | 0,00625 | 0,00733581 | 0,01242887 | 0,00247750 | −0,02569953 |
| 48 | 0,0125 | 0,00733580 | 0,01240689 | 0,00312253 | −0,00736361 |

Drugi pad energije promijenio se za 0,177 % pri profinjenju mreže i za 4,41·10⁻¹¹ u apsolutnom iznosu pri prepolovljenom vremenskom koraku na 36³. Na 48³ omjer padova iznosi 1,691. U drugom prozoru apsolutna vrijednost integrala ostatka projekcije i dalje je veća od apsolutne vrijednosti integrala tlačnog člana. Ostatak mjeri razliku u cijelom P′, a ne pogrešku samo u tlaku. Fizička uloga tlaka u kasnom prozoru ostaje nerazriješena. Dva prijelaza ne dokazuju harmonijsku ogradu.

**Sljedeći prioritet** je usporediti isti ε=0,20 na 60³ i 72³ pri dt=0,0125, razlučiti ∫Bp i ∫R te tražiti ogradu zbroja Kₙ iz dinamike. Ne zbrajati prijelaze različitih mreža kao dodatne događaje na jednoj putanji. Globalna regularnost ostaje otvorena.


## 15.12.2026. · 6.27R — potpisani odrezani rad, isti RECHARGE-CLOSURE10

**EGZAKTNO (glatki NS), UVJETNO (nastavak), NUMERIČKI (T³), globalni R³ OTVORENO.** Nastavlja #291, #416, PRESSURE-RENEWAL09/SPLIT10, HARMONIC-COST07, RECORD-CLOCK09 i postojeći PR #433. Ne uvodi novi worker, novu evoluciju ni dodatni raspored.

### Zajednička bilanca i revizija predznaka

Fizički R³ s dovoljnim padom ili T³ uz dosljednu normalizaciju, ν>0, E=||u||²/2, Y=||ω||²>0, X=||Δu||², P=<ω,Sω>, F=P−νX, E'=-νY, Y'=2F. Na glatkim prozorima E>0. N=Π(u×ω), V=−Δu−Yu/(2E). <u,N>=<u,V>=0, P=<V,N>, ||V||²=X−Y²/(2E). Za C=<Δ²u,N>, W=||∇Δu||², X'=2C−2νW. Materijalno diferenciranje ω^T(∇u)ω daje P'=||Sω||²−∫ω·Hess(p)ω+νV0 (V0 puni viskozni diferencijal produkcije), jer D_tω=(∇u)ω, D_t∇u=−(∇u)²−Hess p+νΔ∇u i (∇u)ω=Sω. Stoga za b=F/Y² vrijedi b'=(P'−2νC+2ν²W)/Y²−4F²/Y³. Pozitivni 2ν²W ostaje; projekcijski rezidual periodičke truncacije mjeri se posebno, ne naziva se fizičkim tlakom.

Za M≥0, w_M=min(|u|,M)u/|u|, h_M=u−w_M, nula u u=0. Oba su paralelna s u; ne traži se njihova solenoidalnost. P_l=<V,w_M×ω>, P_h=<V,h_M×ω>, P=P_l+P_h, P_l≤M sqrt(Y)||V||. Neka η∈[0,1), μ=(1−η)ν, z=||V||/Y, m=M/sqrt(Y), R_M=(P_h−ηνX)/Y², ell_M=mz−P_l/Y²≥0. Iz X/Y²=z²+1/(2E) slijedi **egzaktni identitet**
    
    b = m²/(4μ) − μ/(2E) + R_M − μ(z−m/(2μ))² − ell_M.

Ne dijeli se s ||V||; valja i za V=0. Svi članovi na fizičkom R³ imaju dimenziju T/L³. Niski i visoki dio označavaju amplitudu brzine, NE Fourierove ljuske. Potpisani R_M može biti negativan. Ni veliki M ni mali relativni kut sami ne dokazuju kontrolu b. Za 0<η<1, jedna dopuštena raspodjela ν je fiksna prije mjerenja.

### Ista rekordna obveza, sada samo potpisani višak

H(t)=max_{s≤t}Y(s), r=log(H/Y0), τ(r)=prvo dosezanje. Na rekordnim razinama a.e. H=Y, dr=2bY dt, b>0. Na traversiranom bloku [L,2L], L>0, J(L)=∫b(τ(r))dr i D(L)=E(τ(L))−E(τ(2L)) zadovoljavaju D J≥ν L²/2, jer je rekordni gubitak (ν/2)∫1/b, a Cauchy daje umnožak. Nema resetiranja na privremenim padovima. Odaberi M0>0 iz početnih podataka (npr. ν sqrt(Y0/(2E0))) i M(r)=M0 sqrt((Y/Y0)(1+r)) na rekordima. C0=M0²/(4μY0). Iz gornjeg identiteta:

    J(L) ≤ C0 (L+3L²/2) + ∫_[L,2L] R_M(τ(r)) dr.

Dovoljna uvjetna meta jest ∫R_M dr≤C1 L² uz istu konačnu C1(u0,ν,T) na neograničenom nizu dosegnutih L. Ne treba pointwise kontrola ni pozitivni dio. Na hipotetskom konačnom H¹ slomu τ(L)→T, D(L)→0 pa J/L²→∞; stoga i **potpisani integral R_M/L²→+∞**. Ne tvrdimo da je ta nužnost nemoguća. Dodatno ograda s kvadratnim i niskim slack članom ostaje jača od njihove eliminacije.

Veza s postojećim PRESSURE-RENEWAL09: za zajedničku valjanu Soboljevljevu konstantu C_S, ||ω||_6≤C_S sqrt(X), H_M=∫(|u|−M)_+³/3, P_h≤C_S(3H_M)^(1/3) sqrt(X)||V||≤C_S(3H_M)^(1/3) X. Za η=1/2, H_M≤ν³/(24 C_S³) implicira R_M≤0 i Y'≤M²Y/ν. Ovo je osam puta veći dovoljni prag u odnosu na raniji ν³/(192 C_S³), uz istu konstantu. Za fiksni M i hipotetski konačni slom mora se dogoditi obnova od H_M=0 do tog praga ako M postavimo iznad trenutačnog maksimuma brzine; inače Gronwall i H¹ nastavak. Raniji test impulsa v²u/|u|, v=(|u|−M)_+, daje H'_M+ν∫v|∇|u||²≤ν^(-1)∫p²v, jer advekcija iščezava i 1−M²/|u|² daje faktor ≤2v. Minimalni tlačni integral po obnovi je ν⁴/(24C_S³), nije stvarna disipacija E. Univerzalna konačnost tog integrala ili rekordnog potpisanog viška ostaje otvorena.

### Provjere i negativne kontrole

- Lokalno 12000 egzaktnih Fraction kontrola identiteta, 9263 s negativnim viškom, 0 kršenja (apstraktna algebra, ne native SAT ni PDE). Reprodukcija: `python ../evidence/HARMONIC-COST07/closure10_check_square.py`.
- [RECORD-CLOCK09](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49500762369) i [geometrijski replay](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49511444094), 60³/72³, 161 stanje po mreži, isti ε=.20, ν=.0025, dt=.0125. Na 72³ prvi i drugi pad energije .006827971889901141, .011101231246144816. Geometrijski bruto kapacitet / oduzeti kvadrat po rekordu: 6.2342099554 / 6.1384316561 i .4758945047 / .4183928241; normirana stvarna akcija .0957782993 i .0575016806. Kvadratni član poništava ~98.46% i 87.92% bruto kapaciteta. Geometrijski defekt 1.066e−14. To je razlog da se ne baca potpisani gubitak.
- [RECHARGE-CLOSURE10 odrezani replay](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49514082158) SUCCESS na oba posla, source `0ac05ed61841dea0e0de60139060c6373f83b4e8`, PR #433 još odvojen od maina. 322 uzorkovana stanja × 4 zamrznuta praga M0 = (1,16,64,256)ν sqrt(Y0/(2E0)), η=.5; 1288 provjera, max defekt 8.591e−14; 17 čvorova po mreži i 2N kvadratura za odrezani nebandlimitirani produkt; max razlika 5.6946e−5 (60³), 1.9189e−5 (72³). 16 izvještaja po blokovima nisu kontinuumski certificirani; nema kršenja radnih algebraičkih tolerancija. Nema nove DNS. Na 72³ za M0 faktor 1 oba potpisana integrala .09660046 i .05923571; faktor 256 u drugom −.00209788 ali grubi niski član 113.55: velik M čini ogradu slabom. Iz toga ne slijedi uniformno C1. Izvorni ulazni ZIP hash provjeren u CI, izlazni SHA iz metapodataka/logova, izlazni ZIP nije neovisno preuzet u ovom ciklusu. [Kontrolna točka](../evidence/HARMONIC-COST07/closure10_checkpoint.json).
- Priloženi DRNAS_Trosak_udvostrucenja.pdf, SHA256 06e8d0bfae85527c1fa63913b1e7b6d485b20639e99d1a7181291c4a7d898dd4: prijavljen jeftiniji drugi prijelaz (2D3C), interval [0.89125312,0.89313248], certifikacijski program nije neovisno izvršen. Ne pretpostavljati monotonost. R³ konačna konstrukcija s promjenom početnog polja ostaje za neovisan lokalizacijski audit; ne predstavlja beskonačan niz na jednom polju. DRNAS_Blokovi_enstrofije.pdf, SHA256 761534111f28b3c9bdda3482f873ef44d8cee47dfd2bc0f0253797b778f24e18: egzaktni blokovski Cauchy i potpisani izvor provjereni iz Y'=2F; prijavljeno treće udvostručenje na 144³, ΔE=.03428025, bez novog CI ili ponavljanja sirovih polja. Skalarnu CLOCK42 kontrolu ne nazivati PDE protuprimjerom.
- Javna vanjska provjera 15.12.: [Alpöge–Buckmaster repo](https://github.com/tristanbuckmaster/navier-stokes) još navodi da certifikat i njegova intervalna verifikacija nisu u repozitoriju; [CMI](https://www.claymath.org/millennium-problems/) navodi NS kao aktivan problem. Ne tretirati prijavljeni neforsirani slom ni DRNAS regularnost kao ustanovljeni rezultat.

**Sljedeći dokazni korak unutar iste grane:** iz punog R³ operatora dobiti uniformnu kontrolu ∫R_M dr na neograničenom nizu blokova, uz PRESSURE-SPLIT10 i potpisane geometrijske gubitke, uključujući predznak tlaka. H12, FT31-I, EXIT63 certifikati i uniformni S_K nisu ovime zatvoreni; native SAT/MATH/NHC izvršenje nije potvrđeno. Binarni 6.27R lokalno verificiran, samo tekst/manifest u mainu; PR workflow ne spajati bez neovisne recenzije.


## 15.12.2026. · 6.28R — kontinuirana apsorpcijska margina, isti RECHARGE-CLOSURE10

**EGZAKTNO (glatki NS), UVJETNO (nastavak), NUMERIČKI (arhivski T³); globalni R³ OTVORENO.**

U prethodnim oznakama E,Y,X>0, V=−Δu−Yu/(2E), w=min(|u|,M)u/|u|, h=u−w, uz nulu kad u=0. Postavi e=1/(2E), z=||V||₂/Y, m=M/sqrt(Y), c=||h||₃||ω||₆/sqrt(X). Budući da V jest solenoidalno, P=<V,u×ω>=P_l+P_h. Hölder daje P_l/Y²≤mz i P_h/Y²≤cz sqrt(z²+e). Koristi X/Y²=z²+e i z sqrt(z²+e)≤z²+e/2, pa
    b ≤ mz−(ν−c)z²−(ν−c/2)e.
Za δ=(1−c/ν)_+ >0 dovršavanjem kvadrata:
    4νδ[b+(ν−c/2)e] ≤ m².
Za δ=0 multiplikativni oblik je trivijalan. Nema dijeljenja s V ili malim F. Na rekordnim usponima s b>0, δ>0 nužno je m²−4νδ(ν−c/2)e>0 i 1/b≥4νδ/[m²−4νδ(ν−c/2)e]≥4νδ/m². Na fizičkom R³ c≤C_S||h||₃, dimenzije c,ν=L²/T, b=T/L³, m²=1/L, e=T²/L⁵. T³ prosjek zahtijeva zasebne norme; ne prenijeti brojčani prag. Odrezivanje je po amplitudi brzine, ne Fourierovim ljuskama. δ nije udio disipacije.

Na r=log(max Y/Y0), τ(r)=prvo dosezanje, uz unaprijed fiksirani M0>0 i M=M0 sqrt((Y/Y0)(1+r)) na rekordima, identitet D≥(ν/2)∫1/b dr daje:
    D_[a,d] ≥ (2ν²Y0/M0²)∫_[a,d] δ(τ(r))/(1+r) dr.
Na hipotetskom konačnom H¹ slomu ponderirani integral od 0 do ∞ mora biti ≤M0²E0/(2ν²Y0), a L⁻¹∫_L^{2L}δ dr→0. Obratno divergencija ponderiranog integrala ili pozitivan limsup srednje margine po neograničenim blokovima isključuje slom. Ovo je kontinuirana verzija ranije binarne good-level kontrole; ne traži fiksni pozitivni razmak od ν na svakoj razini. Sama bilanca ne osigurava divergenciju. Dopušteno je zamijeniti c konzervativnim C_S||h||₃. Za fiksni M i bilo koji θ<1, H_M=||h||₃³/3≤θ³ν³/(3C_S³) daje Y'≤M²Y/[2ν(1−θ)]. Taj prag slijedi i iz prethodne slobodne podjele viskoznosti; θ=1 nije dopušten. PRESSURE-RENEWAL09: obnova od H_M=0 do tog praga mora imati ∫p²(|u|−M)_+ dxdt≥θ³ν⁴/(3C_S³), što nije disipacija kinetičke energije. Univerzalna kontrola margine ili potpisanog R_M ostaje otvorena.

Negativna kontrola: δ=0 daje nultu ogradu, ne singularnost. Velik M smanjuje h i povećava δ, ali cijena se množi s M0⁻²; ne optimizirati prag naknadno kao dokaz. Skalarni CLOCK42 i prijavljeni jeftiniji drugi prijelaz ostaju; skalarni primjer nije PDE rješenje. [Reprodukcija](../evidence/HARMONIC-COST07/check_margin.py): 12000 egzaktnih Fraction kontrola, 6003 pozitivne margine, 5997 nulte, 717 pozitivnih b uz pozitivnu marginu, 632 degeneracije z=0, bez povreda algebraičkih nejednakosti. Fiksni seed 15122026.

[BLOCK-CLOCK10](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49517410416) i [SIGNED-CLOCK11](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49520240001), oba 60/72 SUCCESS. Na 72³ J0=.09578342510528638, J1=.05750095874444734; rekordni gubici .006779797354548284 i .01110123123125708. Za a=0, F>1e-8, na 160 čvorova pozitivni db/dr u 28.125% uzoraka; max=31.495925422547945, min=−.12145567131145737. Kad se cutoff povisi na .01, 159 čvorova i max=12.05081912222572; zato se iz maksimuma s pragom ne zaključuje kontinualna ograda. Maks. normalizirani projekcijski rezidual pada .00172062627→.00056925164. Pozitivan 2ν²W ostaje u punom B' ledgeru.

Postojeći PR #433, [run 49524426473](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49524426473), head a95970e591f94585753ece40797aa04296ad09b9. Oba posla SUCCESS. 322 stanja × 4 zamrznuta praga = 1288 uzorkovanih provjera, max pozitivni diskretni Hölder defekt 2.6358154891946403e−23, multiplikativni defekt 0; bez povrede radne tolerancije. Obje mreže, višekratnici M0=(1,16,64,256)ν sqrt(Y0/(2E0)): brojevi čvorova δ>0 su 0,0,0,62. Na 72³ samo pri 256 u drugom rekordu ponderirani integral .2070794995608386 daje floor .000006445956102052471 prema stvarnom gubitku .011101231246144816; 60³ floor .000006446160212731731. Ograda vrlo slaba, za prva tri praga nula. Maks. N vs 2N razlika ratio .00151504718 (60³), .00021474686 (72³), margine .00009570538 i .00002376827; 17 čvorova po mreži. 16 blok-prag izvještaja bez kontinuumske certifikacije. Izlazni ZIP-ovi nisu neovisno preuzeti; ulazni arhivi SHA provjereni u workflowu. Nije nova DNS niti native SAT. PR #433 nije spojen; postojeće paralelne izmjene netaknute. [Checkpoint](../evidence/HARMONIC-COST07/closure10_checkpoint.json) · [PDF manifest](../RECHARGE_CLOSURE10_MARGIN_PDF_MANIFEST.json).

**Odluka P0:** ostaje ista energetska grana. Dokazati nenestajanje ponderirane margine ili neovisnu kontrolu potpisanog viška na rekordnim blokovima iz punog R³ operatora, ne iz opaženog minimuma. H12, FT31-I, EXIT63, uniformni S_K i globalni R³ nisu zatvoreni.


## 15.12.2026. · 6.29R — potpisana apsorpcija i kritični prag

**EGZAKTNO (glatki NS), UVJETNO (nastavak), NUMERIČKI (T³); globalni R³ OTVORENO.** Isti RECHARGE-CLOSURE10 / P0, bez nove istraživačke grane. Za E,Y,X,P,F,b,V,e,z,w,h,m kao u 6.27R–6.28R postavi γ_M=P_h/(νX), δ_M=max(0,1−γ_M), s=mz−P_l/Y²≥0. Za δ_M>0 iz punog NS vrijedi b=mz−s−νδ_M(z²+e). Dovršenjem kvadrata:

    4νδ_M(b+νδ_M e) ≤ m²,
    m²−4νδ_M(b+νδ_M e)=(m−2νδ_M z)²+4νδ_M s  (δ_M>0).

Za δ_M=0 multiplikativna ograda je trivijalna. Nema dijeljenja s V, δ može biti >1 ako P_h<0. Za rekord b>0, δ>0 nazivnik m²−4ν²δ²e pozitivan je i 1/b≥4νδ/(m²−4ν²δ²e)≥4νδ/m². Cauchy daje γ_M≤||V||₂||h×ω||₂/(νX)≤c_L/ν, c_L=||h×ω||₂/sqrt(X); također γ_M≤(P_h)_+/(ν||V||₂ sqrt(X)) kad V≠0. Zato nova margina dominira Lambovom i pozitivnom potpisanom marginom, pa i normnom Hölderovom marginom. Ovo je dijagnostika stvarnog potpisanog rada, ne neovisna apriorna procjena.

Za H=max Y, r=log(H/Y0), τ prvo dosezanje, na rekordima dr=2bY dt i b>0 a.e. po razini. Za svaki prijeđeni blok i proizvoljan pozitivan mjerljiv prag M:

    D[a,d]≥(ν/2)∫_a^d dr/b(τ(r))≥2ν²∫_a^d δ_M Y/M² dr.

Ne diferencira se prag. Za M=A sqrt(Y), ∫δ_M dr≤A²E0/(2ν²), a za M=A sqrt(Y(1+r)), ∫δ_M/(1+r) dr≤A²E0/(2ν²). Obje su nužne energetske ograde, ne tvrdnje o divergenciji.

**Kritični potpisani prag.** Za fiksni θ∈(0,1) i rekord b>0 neka je M_θ=inf{M≥0:γ_M≤1−θ}. Funkcija γ kontinuirana je u M, ne nužno monotona; γ_0=P/(νX)>1 i γ_M→0 za M→∞, po dominiranoj konvergenciji na glatkom prefiksu. M_θ je pozitivan, konačan, a na prvom prijelazu γ=1−θ. Mjerljivost: skup M_θ≤c određen je minimumom kontinuirane funkcije γ na [0,c]. Stoga D[a,d]≥2ν²θ ∫Y/M_θ² dr. Hipotetski konačni H¹ slom zahtijeva ∫_0^∞Y/M_θ² dr≤E0/(2ν²θ). Za bilo koji fiksni A>0 skup U={r:M_θ≤A sqrt(Y(1+r))} zadovoljava

    |U∩[L,2L]|/(1+2L) ≤ A² D[L,2L]/(2ν²θ) →0.

Pozitivan limsup relativne gustoće U na neograničenim blokovima dovoljan je za nastavak. Obratno, gotovo sve razine velikih blokova hipotetskog sloma zahtijevale bi P_h>(1−θ)νX simultano za sve pragove M≤A sqrt(Y(1+r)). Ovo je nužan uvjet, nije isključen za proizvoljnu R³ putanju. Sobolev: ||h||₃≤||u||₆²/M≤C_u²Y/M, P_h≤C_ω||h||₃X, pa M_θ≤C_ω C_u²Y/[(1−θ)ν]; daje tek donju cijenu reda 1/Y u r, sumabilnu. Kad γ>1−θ, ||h||₃>(1−θ)ν/C_ω, volumen {|u|>M}≤2E/M². Dimenzije R³: M L/T, A L^(−1/2), b T/L³, ν²Y/M² L⁵/T². T³ sredine zasebno. Dodatna vremenska kontrola M_θ na istoj proizvoljnoj putanji ostaje P0.

**Verifikacija.** Lokalno 24.000 egzaktnih Fraction kontrola, seed 15122026, 15.545 pozitivnih margina, 8.455 nultih, 12.418 negativnih visokih radova, 1.788 pozitivnih b uz pozitivnu marginu, 1.294 degeneracije z=0; bez povrede. Četiri početna polja (2D3C kontrola i tri fiksna 3D trigonometrijska polja), N=24,48,96, ν=.0025,.01,.04, M/sqrt(Y)=.03,.1,.3,1,2. 180 trenutnih periodičkih provjera, 45 pozitivnih b, 15 pozitivnih novih margina prema 9 Lambovih (povezane mreže, ne neovisne putanje); max skalirani kvadratni defekt 2.2204207039275856e−16, pozitivni defekt 0, split error 5.551115123125783e−17, max promjena margine 48→96 .001581401370067237. Reprodukcija: `python ../evidence/HARMONIC-COST07/check_signed_absorption.py`. Ovo nije DNS evolucija, native SAT ni kontinuumski certifikat.

**Zajednički saldo i oprez s tlakom.** Run 49530531959 na 60/72³: optimirani potpisani kapacitet pokriva .995539214 i .993109285 stvarne rekordne cijene na 72³, koristi izmjereni rad. Run 49531714938: puni rotacijski izvor, 34 stanja, max defekt linearnosti 1.0547118733938987e−14, max defekt usmjerene derivacije 4.986987971813961e−7. Tlačno poništavanje 99.11% na kraju jednog odrezanog prozora nije kinetička disipacija. Egzaktni materijalni izvod i potpisani kernel memorije G′=S−2r′G dokumentirani u #291 (komentar 7733878582), recipročna ograda i skalirna prepreka u komentaru 7733954558. PHYSICAL-CLOCK12 [49535856880](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49535856880), oba SUCCESS, isti arhivi: na 72³ a=0, integral b′=.04106074882534023, rezidual 1.219829723342336e−9; integrali istezanje .40334985794, Hessian tlaka +.00333819763, viskoznost −.01474543160, −νX′/Y² −.02610013124, normalizacija −.32468164835, projekcija −.00010009555. Na 60³ rezidual 1.3170770724046932e−9. Različit funkcional od odrezanog izvora: nema univerzalnog negativnog predznaka tlaka.

Na 72³ dva prethodna rekordna udvostručenja imaju pad E .006827971889901141 i .011101231246144816. Stari spektralni ledger 49495633293: 8541 uzorkovanih prozora, 30 near-empty opažanja, 0 certificiranih kontinuiranih prozora; nije ponovno izvršen. Ciljani [49536057698](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49536057698) u postojećem PR #433, head 9a2d6a5ab18d5c9204b5b0de0f9d4e6f72f23e4f, 60³ SUCCESS: pozitivni defekt 0, kvadratni 3.949936103776594e−16, dominacija 0; 160 rekordnih čvorova, 84 razriješena i 76 nerazriješenih za konačni panel praga θ=.5, NE kontinuirani prvi prijelazi. Najbolji uzorkovani floor .000000834724771314 i .0000103588477028404 prema stvarnim .006827971891419815 i .011101576359007437. Ograda je bolja od prethodne normne ali vrlo slaba; nije isto što i raniji optimirani kapacitet. Posao 72³ još nije bio završen pri upisu. Bez nove DNS, bez novog modula. [Checkpoint](../evidence/HARMONIC-COST07/closure10_checkpoint.json) · [PDF manifest](../RECHARGE_CLOSURE10_ABSORPTION_PDF_MANIFEST.json). Lokalna PDF verzija 6.29R ima 1320 stranica; binarni PDF/ZIP nisu učitani. Pri upisu sačuvan konkurentni PHYSICAL-CLOCK12 commit 7ca9c55770446aa9e4e1975db20036c41c432644. **P0:** pokušati iz pune materijalne/viskozne dinamike ograničiti M_θ ili dokazati nenestajanje potpisane apsorpcije na dovoljno rekordnih razina. H12, FT31-I, EXIT63 i uniformni S_K nisu zatvoreni.

**Završni saldo CI 49536057698 (isti ciklus):** oba posla SUCCESS. Na 72³ max pozitivni i dominacijski defekt 0, kvadratni 1.8388068845354155e−16; na obje mreže pozitivne margine [1,1,5,91] od 161 čvora, na rekordima [0,0,4,90] od 160. Po mreži 84 razriješena i 76 nerazriješenih čvorova praga θ=.5 unutar konačnog panela (nije certifikat kontinuiranog prvog prijelaza). Na 72³ najbolji uzorkovani floor 8.342103217346514e−7 i 1.0358757750513076e−5; pokriva samo 0.01230% i 0.09331% stvarne rekordne cijene, slično 60³. Novi floor je slab, ne miješati ga s 99% dijagnostičkom ogradom iz drugog potpisanog kapaciteta. 1288 uzorkovanih provjera, 16 necertificiranih blok-prag izvještaja; bez povrede testne tolerancije, nema kontinuumske certifikacije. Logovi pregledani, izlazni ZIP nije neovisno preuzet. PDF 6.29R ostaje snimka trenutka prije završetka oba posla; ne izrađuje se nova verzija samo radi ovog salda. Global R³ OPEN.


## 15.12.2026. · 6.30R — lokalizacija završnog potpisanog tlačnog budžeta

**EGZAKTNO:** lokalna dekompozicija i konačni uklonjivi doprinosi. **UVJETNO:** H¹ nastavak. **NUMERIČKI:** trenutne R³ Gaussove kvadrature i arhivski T³. **GLOBAL R³ OTVORENO.** Isti RECHARGE-CLOSURE10, bez nove grane. Objedinjuje #291 komentare 7734557245, 7734635744, 7735547852, 7735645306. Nije tvrdnja bibliografske novosti (Miao–Wang, Pacific J. Math. 288 (2017), DOI 10.2140/pjm.2017.288.189).

### Minimalni nužni tlačni trošak
Glatko dovoljno opadajuće neforsirano nestlačivo NS na fizičkom R³, ν>0, 0≤t<T<∞, u0∈H^s, s>5/2, Y0>0. E=||u||₂²/2, Y=||curl u||₂², X=||Δu||₂², b=(P−νX)/Y², H=max_{σ≤t}Y(σ), r=log(H/Y0), s=|u| (u sljedećim formulama s označava brzinu), k=k0 sqrt(H/Y0)=A sqrt(H), k0≥||u0||∞. v=(s−k)_+, D_k=∫v|∇s|², H_k=∫v³/3. Za M>k: (s−M)_+≤4(s−k)_+³/[27(M−k)²], oštro pri s−k=3(M−k)/2. Sobolev na v^(3/2): ||(s−M)_+||₃≤C_v² D_k/[3(M−k)²]. Na pragu Mθ gdje P_h=(1−θ)νX, C=C_ω C_v² daje D_k≥3(1−θ)ν(Mθ−k)²/C. Iz 6.29R Mθ²≥4νθ bY, a mjera rekordnih razina s Mθ≤2k je ≤2A²E0/(ν²θ). Drugdje D_k≥(3/2)θ(1−θ)ν² r'/C na rekordnim usponima. Za θ=1/2:

    ∫_0^t D_k dt ≥ 3ν²/(8C) [r(t)−4A²E0/ν²]_+.

Kubični test v² u/s:
    H_k'+2νD_k+ν∫v²s|∇(u/s)|²+k'∫v²=W_k(p),
    W_k(f)=∫_{s>k} f(1−k²/s²)u·∇s.
Bilo koja skalarna funkcija s daje nulti W_k po nestlačivosti. Zato W_k(p)=W_k(Π), Π=p+s²/2 kanonski Bernoullijev tlak. Young W_k(Π)≤νD_k+ν^(-1)∫Π²v. Uz H_k(0)=0:
    A_Π(t)=∫_0^t∫Π²v ≥ 3ν⁴/(8C)[r−4A²E0/ν²]_+.
Ne poistovjećivati tlačnu akciju s kinetičkom disipacijom niti zamijeniti p² s Π² kao identitet.

### Egzaktno uklanjanje udaljenih, sporih i slabo poprečnih izvora
L=u×ω, T_ij=s²δ_ij/2−u_i u_j, L=div T, ||T||_{L¹,F}=sqrt(3)E, ΔΠ=div L, Π=K*L, K(z)=z/(4π|z|³), kontrakcija vektora u konvoluciji. Fiksiraj C¹ radijalni χ(x)=0 za x≤1, χ(x)=3(x−1)²−2(x−1)³ za 1<x<2, χ=1 za x≥2. K_f=χ(|z|/d)K, K_n=(1−χ)K. Integracijom po dijelovima Π_f=Σ_ij (∂_j K_f,i)*T_ij. Vrijedi ||∇K_f||∞,F≤(sqrt(6)+3/2)/(4π d³)≤1/(π d³), stoga |Π_f|≤sqrt(3)E/(π d³). Kako 4k(s−k)_+≤s², ∫v≤E/(2k) i ∫Π_f²v≤3E0³/(2π² k d⁶).

Definiraj perp=|L|/s (nula za s=0). Uz proizvoljne fiksne m0,a0,d0>0 odgovarajućih dimenzija postavi
    m=m0 (H/Y0)^(1/12),
    a=a0 sqrt(Y/Y0)(H/Y0)^(1/12),
    d=d0 (H/Y0)^(-1/12)(1+Y/Y0)^(-1/6).
G={s>m i perp>a}; Π_*=K_n*(1_G L), Π_lo=K_n*(1_{G^c}L), Π=Π_f+Π_lo+Π_*. Nema diferenciranja maske u vremenu ni zahtjeva solenoidalnosti dijelova. ||1_{G^c}L||₂²≤m²Y+2E0 a². Hardy–Littlewood–Sobolev ||K_n*f||₆≤C_I||f||₂ uniformno u d, jer |K_n|≤1/(4π|z|²). ||v||_{3/2}≤(2E0)^(2/3)k^(-1/3). Kako k d⁶=k0 d0⁶/(1+Y/Y0), osnovna bilanca ∫Y≤E0/ν daje dva **konačna** budžeta:
    A_lo≤C_I²(2E0)^(2/3) k0^(-1/3)(m0²+2E0 a0²/Y0) E0/ν,
    A_f≤3E0³/(2π²k0 d0⁶)(T+E0/(νY0)).
Tu A_j=∫_0^t∫Π_j²v. Na hipotetskom konačnom H¹ slomu r→∞, obrnuta trokutna nejednakost u L²(v dxdt) daje
    liminf A_*/r ≥ 3ν⁴/(8C).
Dovoljno je dokazati liminf A_*/r < 3ν⁴/(8C), posebno sublinearni podniz. Potpisani W_k(Π_*) nužno ima liminf ∫W_k(Π_*)/r≥3ν³/(4C), jer se uklonjivi rad apsorbira u ην∫D_k+O_η(1), pa η↓0 nakon liminf. Na rekordima d=O(H^(-1/4)), m∝H^(1/12), a∝H^(7/12) uz fiksne reference. Pi_* zahtijeva istodobno bliske izvore, visoku brzinu i veliku poprečnu vrtložnost. Dimenzije Π=L²/T², m,k=L/T, a=1/T, d=L; A_j i ν⁴=L⁸/T⁴. Udaljeni rez je prostorni, ne Fourierov. Niski/miješani/skalarni/korekcijski izvodi iz ranijih komentara nisu neovisne premise; izravni Bernoulli rez ih zamjenjuje. Preostala vremenska ograda NIJE izvedena.

### Negativna kontrola
Schwartz solenoidalni u=(-y,x,0) exp(-|x|²/2) ima div(u×curl u)=4 u ishodištu, pa Π nije identički nula i ∫Π²|u|>0. NS prostorno skaliranje u_λ=λu(λx): E=E*/λ,Y=λY*,Π_λ=λ²Π(λx). S H=Y i fiksnim referentnim Y_ref, k∝sqrt(Y), ∫Π_λ²(|u_λ|−k)_+=λ²∫Π²(|u|−k/λ)_+ ~ cλ². Uklonjivi trenutni integrandi su O(Y+1)=O(λ), pa lokalni integrand A_* također ~cλ². Nema univerzalne trenutne ograde C(E0,Y_ref,...)Y kroz sva takva stanja s E≤E0. Ovo nije singularna NS putanja niti isključuje povijesnu konstantu iz cijelih fiksnih početnih podataka.

### Verifikacija, zajednički ledger i odluka
[Reprodukcija](../evidence/HARMONIC-COST07/check_local_pressure.py) (lokalni/udaljeni Git blob b03ef8eb53ded2150bee87ae38733827b1d75992) · [sažetak](../evidence/HARMONIC-COST07/local_pressure_summary.json) · [PDF manifest](../RECHARGE_CLOSURE10_LOCAL_PRESSURE_PDF_MANIFEST.json). Lokalno 12000 egzaktnih Fraction kontrola cutoffa i 4k(s−k)_+≤s², 1202 jednakosti, 0 povreda; 36 trenutnih R³ kvadratura na dva solenoidalna Gaussian polja, 3 točke, d=.4/1.1, n=12/24/48. Max apsolutni defekt dviju formulacija Π_f redom 5.32785e−4, 1.12053e−9, 1.40860e−15; max omjer |Π_f|/ograda .025115. Radijalno odrezivanje 12, bez rigorozne kvadraturne pogreške; nije evolucija.
[Run 49536885308](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49536885308), 5/5 SUCCESS. Neovisno preuzeti ZIP joined 16879230072 i fields 16878485602; SHA/CRC oba i 3 unutarnja state SHA valjana. 643 stanja (161+161+321), isti ε=.20,ν=.0025, 36³/48³, dt=.0125/.00625, ne tri neovisna fizička eksperimenta. Pojasevi [0,2),[2,4),[4,∞), advektivni T_ij i rotacijska RHS: max identitetski defekt 5.7463e−17, 0/643 iznad 1e−10; max integrirani band rezidual 1.9385e−10, globalni 1.9766e−11, trace 1.7764e−15. Na 48³ E_start=.51, završne energije [.292253190696,.163305831416,.030842003071], disipacije [.010319283224,.010292708476,.002986983137], transfer 0→1 +.211314328545, povrat 1→0 +.000572656328, 1→2 +.037143132504, 2→0 +.003314146255. Zbroj disipacije .023598974837. Pozitivni i povratni transferi nisu nova energija.
RAW08 K=2,4,8: 7301 uzorkovani pozitivni prozor (1225+1225+4851), 27 near-empty (7+7+13), 0 certificiranih kontinuiranih prozora, 0 opaženih q prijelaza 1/16→1/4. K2 S_sampled_endpoint=.09794545411/.09785715884/.09794545405, max integralni rezidual izvora 2.03046e−6; dt/2 .50406e−6. K4/8 bez takvih prozora, ne znači stvarni S_K=0. Različit broj od prethodnog ledger-a jer K3 i drugi izbor krajeva nisu uključeni. Ne zbrajati ponovljene iste putanje kao neovisne događaje. Na 48³ dva prva Y+a prijelaza ΔE=.007335798026,.012406890149; drugi ∫Bp=.003122526552, projekcijski ostatak −.007363614783. U drugom prozoru uzorkovani ponderirani vremenski integral ispod egzaktne ograde za oko 1.1e−11, razlika kvadrature, ne fizičko kršenje; nema kontinuumske certifikacije. Max projekcijski defekt .04885 još velik. Usporedba N,dt ne daje dokaz R³.
Oba 2.6 Library naslovna isječka, 6.29R, RAW-REVISION08, #416, RADIAL-BUDGET05, EXIT63_PENDING pregledani ciljano; plan 11.12 i puni stari EXIT certifikati nisu pronađeni. 20 posljednjih runova, 196 workflow unosa, prvih 20 otvorenih PR-ova. NS-SAT 49468801264 proof_chain/AUTO/autonomous_research SUCCESS, global_clock42_audit skipped; nije nova native MATH/SAT/NHC provjera. PR #433 ostaje otvoren. Nema nove DNS. CMI [4.12.2026.](https://www.claymath.org/news/millennium-prize-problems-update/) prati javne tvrdnje, [navodi problem Active](https://www.claymath.org/millennium-problems/); [prijavljeni neforsirani slom](https://github.com/tristanbuckmaster/navier-stokes) nije ovim radom neovisno provjeren. P0: vremenska kontrola Π_* na istoj proizvoljnoj R³ putanji; pokušaj iz lokalnog potpisanog napajanja i kutne geometrije. H12, FT31-I, puni EXIT i uniformni S_K OTVORENO. Binarni 6.30R PDF/ZIP lokalni, bez tvrdnje udaljenog binarnog prijenosa.


## 15.12.2026. · 6.31R — harmonijska tlačna obnova i kontrola punog impulsa

**EGZAKTNO:** ponderirani korolar 6.30R, negativna kontrola dviju bilanci i kvantitativni vektorski rezidual. **UVJETNO:** H¹ nastavak. **NUMERIČKI:** ponovni izračun zamrznutih T³ polja. **GLOBAL R³ OTVORENO.** Isti RECHARGE-CLOSURE10 / P0; bez nove teorijske grane. Izvori: #291 komentari 7737066106 i 7737186212, 6.30R main.

### Harmonijski budžet stvarnog tlačnog rada
Zadrži sve pretpostavke i oznake 6.30R: glatki opadajući neforsirani nestlačivi R³ NS, ν>0, 0≤t<T<∞, E′=−νY, H=max Y, r=log(H/Y0), s=|u|, k=A√H, k(0)≥||u0||∞, v=(s−k)₊, H_k=∫v³/3, D_k=∫v|∇s|², C=C_ω C_v². Bernoullijev potencijal Π=p+s²/2=Π_f+Π_lo+Π_*; A_j(t)=∫₀ᵗ∫Π_j²v. Za potpisani W_k(g)=∫_{s>k}g(1−k²/s²)u·∇s vrijedi:
    H_k′+2νD_k+ν∫v²s|∇(u/s)|²+k′∫v²=W_k(Π).
Prethodno D_cum=∫₀ᵗD_k≥c_D[r−r₀]₊, c_D=3ν²/(8C), r₀=4A²E0/ν². Uz w=1/(1+r), w′≤0, na glatkim prefiksima integracija po dijelovima daje
    ∫₀ᵗ wD_k=w(t)D_cum(t)+∫₀ᵗ(−w′)D_cum≥c_D[log(1+r)−r₀].
Ponderiranje kubične bilance zadržava nenegativne članove w(t)H_k(t), −∫w′H_k, kutnu disipaciju i gibanje praga; H_k(0)=0. Stoga ∫wW_k(Π)≥2ν∫wD_k i Youngom ∫w∫Π²v≥ν²∫wD_k. Uklonjive A_f,A_lo konačne su i u mjeri wv dxdt. Obrnuta trokutna nejednakost i |W_k(Π_f+Π_lo)|≤ενD_k+(εν)⁻¹∫v(Π_f+Π_lo)² daju na hipotetskom konačnom H¹ slomu:
    liminf [∫₀ᵗ w A_*′ dt]/log(1+r(t)) ≥ 3ν⁴/(8C),
    liminf [∫₀ᵗ w W_k(Π_*) dt]/log(1+r(t)) ≥ 3ν³/(4C).
U drugoj ogradi prvo liminf, zatim ε↓0. Ovo je korolar, ne neovisni regularnosni put.

Za G={s>m, |L|/s>a}, L=u×ω, lokalnu jezgru K_n(z)=w_d(z) z/|z| iz 6.30R, η=|L|/s, lhat=L/|L| na G, definiraj U(x)=∫_G w_d(x−y)s(y)²dy, U_*=ess sup_{v>0} U(x), B_*=(1/Y)∫_G η(y)²∫v(x)w_d(x−y)[(x−y)/|x−y|·lhat(y)]² dxdy, uz nulu kad nema relevantnog nosača. Cauchy uz pozitivnu težinu i Tonelli daju A_*′≤Q_gY, Q_g=U_*B_* (zadržava orijentaciju izvora prema primatelju). Dimenzije Q_g=L⁵/T³, A_*=L⁸/T⁴, ν=L²/T. Stoga pri hipotetskom slomu:
    liminf [∫₀ᵗ Q_g/(1+r) (−dE)]/log(1+r(t)) ≥ 3ν⁵/(8C).
Konačnost ovog energetiski ponderiranog integrala bila bi dovoljna za nastavak. Nije dokazana. Tlačna akcija nije disipirana kinetička energija; ne smije se dvostruko računati s E.

### Egzaktna negativna kontrola i puni momentum
Na T³ v=(sin y,0,sin x−cos x sin y)=curl A, A=(0,−cos x−sin x sin y,−cos y). Egzaktno normalizirani (E,Y,X,P,⟨−Δv,v×ω⟩)=(5/8,3/2,2,1/4,1/4), ponovno neovisno simbolički provjereno. Za glatku nenegativnu kompaktnu χ≠0, φ=curl[χ(x/R)A] na R³. Periodičko usrednjavanje daje P(φ)=R³[(1/4)∫χ³+o(1)]>0 i ∫(φ₁²−φ₂²)>0 za fiksni veliki R (glavni član v₂=0, korekcije ∇χ reda 1/R). Ovo je analitička lokalizacija, ne prijenos DNS rezultata.
Za u(t,x)=a(t)φ(x/ℓ(t)), konstante e0,y0,x0,p0 su stvarni E,Y,X,P od φ. E=e0a²ℓ³,Y=y0a²ℓ,X=x0a²/ℓ,P=p0a³. c=p0/y0>0,D=ν(x0/y0−y0/(2e0))≥0 po Cauchyju,A0=νy0/e0>0,B=D+A0,q=aℓ. Nametanje E′=−νY i Y′=2(P−νX) daje
    ℓ′=(D−cq)/ℓ, a′/a=[−A0−3(D−cq)]/(2ℓ²).
U satu dσ=dt/ℓ², dq/dσ=q(cq−B)/2. Za q(0)>B/c i z=1/q:
    z=c/B+(z0−c/B)e^(Bσ/2), ℓ=ℓ0e^(−A0σ)(z/z0)², a=1/(zℓ).
z→0 na konačnom σ*=2/B log[c/(c−Bz0)], T=∫₀^σ*ℓ²dσ<∞. z~(c/2)(σ*−σ), ℓ~C1(σ*−σ)²,T−t~C2(σ*−σ)⁵. Zato ℓ~C3(T−t)^(2/5),a~C4(T−t)^(−3/5),Y~C5(T−t)^(−4/5), E→E_T>0. E−E_T~C6(T−t)^(1/5), pa cijene kasnih udvostručenja Y reda 2^(−n/4) jesu sumabilne. Četiri neovisno ponovljena simbolička reziduala obiju bilanci i q,z jednadžbi točno nula.
Kanonski p_φ rješava −Δp_φ=∂ᵢ∂ⱼ(φᵢφⱼ), p_φ→0 u beskonačnosti. Da ∇p_φ nestane izvan kugle koja sadrži nosač, p_φ bi imao kompaktan nosač, a test harmoničkim polinomom x₁²−x₂² dao bi 0=2∫(φ₁²−φ₂²)>0. Dakle C_ext=||∇p_φ||_{L²(izvan kugle)}>0, konačan zbog pada. Puni rezidual R_mom=u_t+(u·∇)u+∇p−νΔu izvan skaliranog nosača jednak je ∇p, uz p=a²p_φ(x/ℓ):
    ||R_mom(t)||₂ ≥ C_ext a²ℓ^(1/2) ~ C7/(T−t).
Slijedi ∫₀ᵀ||R_mom||₂dt=∞. Konstrukcija nije NS rješenje, ne opovrgava regularnost ni 6.30R. Opovrgava dovoljnost dviju globalnih bilanci plus trenutnih prostornih nejednakosti, čak uz kanonsku Poissonovu jednadžbu. Puna vremenska dinamika impulsa je nužna.

### Neovisni audit punog B′ i kubične bilance
Za A=∇u, N=P_Leray(u×ω), F=P−νX, b=F/Y², C_X=⟨Δ²u,N⟩, W=||∇Δu||₂², materijalni D_tω=Aω, D_tA=−A²−Hess p+νΔA poništavaju dva ωᵀA²ω člana:
    P′=||Aω||₂²−∫ωᵀHess(p)ω+ν V0,
    V0=∫[(Δω)ᵀ Aω+ωᵀ AΔω+ωᵀ(ΔA)ω], X′=2C_X−2νW,
    b′=(P′−2ν C_X+2ν²W)/Y²−4F²/Y³.
Za Galerkinovu evoluciju dodaje se DP[u](N_G−N)/Y². Pozitivni 2ν²W se ne izostavlja. Na 27 zamrznutih stanja (9 po slučaju), 2N prostorna kvadratura: max |b′_direktno−zbroj|=2.22045e−16; max |P′ defekt|=4.57967e−16, Y′ 6.66134e−16, X′ 4.26326e−14. Na hold48 tlačni član b′ u [−1.64760e−4,+2.47305e−3], 2ν²W/Y² u [1.22549e−5,4.24927e−3], projekcijski član do −1.96031e−3. Nije univerzalna ograda; oba predznaka tlaka zadržana.
[Reprodukcija B′](../evidence/HARMONIC-COST07/check_bprime_full.py) i [kubični audit](../evidence/HARMONIC-COST07/check_cubic_pressure_budget.py) su byte-identični lokalno izvršenim skriptama. Pokreni ih s dva argumenta: originalni fields ZIP run-a 49536885308 i izlazni JSON; Python NumPy/SciPy/SymPy. ZIP SHA-256 a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1; tri state SHA provjerena. Nema nove DNS.
Za kubični audit fiksno 17 čvorova po slučaju, ukupno 51 stanja, dva praga i dvije kvadrature N,2N (204 testna para). k0 je uzorkovani maksimum na 2N početnog polja, ne rigorozni sup. Za k=k0√(H/Y0) 0 aktivnih čvorova na obje mreže, za dijagnostički k/2 po slučaju 16 aktivnih, 9 pozitivnih i 6 negativnih radova iznad |W|>1e−10, 1 nerazriješen aktivni i 1 prazan. H_k(0) za niži prag ne mora biti nula. Isti predznaci na N,2N, povezane mreže, ne neovisne putanje. Na hold48 uz 96³ W∈[−3.823116e−4,+3.192875e−4], 48→96 max |ΔW|=1.28979e−7. Tlačni IBP defekt 1.38563e−6→1.55632e−7, viskozni 1.20282e−7→1.30035e−8; max projekcijski rad 2.66593e−7. Max algebarski defekt rotacijske bilance na 2N 1.30104e−18; 0 pozitivnih Cauchy defekata u 204 testna para (102 prazna visoki prag, dodatnih 6 praznih niži). Nema novog mjerenja prostorno odrezanog Π_* ili njegovog trajanja, nema kontinuumske certifikacije, ne prenositi R³ konstante na T³ sredine. [Sažetak](../evidence/HARMONIC-COST07/cubic_bprime_summary.json) · [PDF manifest](../RECHARGE_CLOSURE10_HARMONIC_PRESSURE_PDF_MANIFEST.json).

### Bilanca, sinteza i odluka
6.30R arhivski ledger iste putanje: 643 stanja, 7301 uzorkovani pozitivni prozor, 27 near-empty opažanja, 0 opaženih q prijelaza 1/16→1/4, 0 kontinuumskih certifikata. Na 48³ E_start=.51,E_end=.486401025183, ΔE=.023598974837, globalni rezidual 1.97652e−11, band 1.93843e−10; max identitetski defekt 5.74627e−17 i 0/643 iznad 1e−10. Prva dva Y+a udvostručenja koštaju .007335798026 i .012406890149; drugi ponderirani integral ispod egzaktne ograde ~1.1e−11 zbog kvadrature, ne fizičko kršenje. Nema nove populacije prozora. Ponovljeni HARMONIC run 49549386677 5/5 SUCCESS (audit log pregledan), automatski duplikat, ne neovisna evidencija. PR #433 otvoren na 9a2d6a5a18d5c9204b5b0de0f9d4e6f72f23e4f, replay 49536057698 oba SUCCESS, PHYSICAL-CLOCK12 49535856880 oba SUCCESS; izlazni ZIP #433 nije neovisno preuzet u ovom ciklusu.
Ponovni analitički audit RAW08/RECHARGE-ANGLE08: izometrijsko podizanje u (√m_K u,√(1−m_K)u). Toplina smanjuje q jer je kovarijanca |ξ|² i m_K nenegativna. Komponentni Cauchy i dovršenje kvadrata daju ||Q||²≥2B(t)sin²(θ(r)−θ(ρ)); ako početni rep=0, toplinski dio=0, ||Q||²=2B(t). Frekvencijski Duhamel Cauchy daje |Q̂|²≤(1−e^(−2ν|ξ|²(t−s)))/(2ν)∫|Â|². Zato ∫||A||²≥2ν||Q||²≥4νB(t)sin²(θ(r)−θ(ρ)). Ne diferencira se √m_K, stress akcija nije kinetička disipacija. Bez opaženih q prijelaza nema novog numeričkog testa donje granice.
P0 je isti: vremenska kontrola Q_g odnosno potpisanog Π_* iz punog R³ impulsa; harmonijski korolar daje kriterij integrabilnosti u energetskom satu, ne zatvara ga. ODBAČENO: dovoljnost samo E,Y i trenutnih normi. H12, FT31-I, puni EXIT i uniformni S_K OTVORENO. Pregledani main 4247869ecd58a5a528a4b4f01c1da1df0d367e94, 20 posljednjih runova, 196 workflow datoteka, #291, #416, RAW-REVISION08, EXIT63_PENDING, globalna mapa, 6.30R PDF SHA, oba 2.6 naslovna isječka. Plan 11.12 i puni stari EXIT certifikati nisu pronađeni. Nema novog native CORE/MATH/NHC/SAT izvršenja; offline neovisne formule na postojećim CORE poljima. Binarni 6.31R PDF/ZIP lokalni, nije potvrđen upload. Miao–Wang, DOI 10.2140/pjm.2017.288.189; Tran–Yu, DOI 10.1016/j.aml.2016.10.006; CMI 4.12.2026. i aktualni aktivni problemi. Ne tvrdi se bibliografska novost niti globalna regularnost.

## 15.12.2026. · 6.32R — potpisani rad, normalna geometrija i nastanak repa

**EGZAKTNO:** sljedeći identiteti i R³ negativna kontrola. **UVJETNO:** H¹ nastavak. **NUMERIČKI:** zamrznuta T³ polja i odvojeni CI logovi. **GLOBAL R³ OTVORENO.** Isti RECHARGE-CLOSURE10, bez nove kampanje. Pretpostavke glatko neforsirano nestlačivo NS, ν>0, dovoljno opadanje na fizičkom R³, kompaktni glatki prefiksi. Izvori #291 komentari 7737488968, 7737991126, 7738100056, 7738236760, 7738349457, 7738437044, 7738516491 i neovisni audit u ovom ciklusu.

### Jedna vremenska i amplitudna bilanca

Za s=|u|, e=u/s, J=∫(2s|∇s|²+s³|∇e|²), H₃=∫s³/3, fiksne lokalne rezove d,m i kritične potencijale U,V iz #291/7737488968 vrijedi H₃′+ZJ≤fH₃^(1/3), Z=ν(1−ε)−sqrt(3UV)/2, ∫f=K_f<∞ (K_f ovdje vremenski budžet, ne kernel). Za rezervu 0<δ<ν(1−ε), Sδ=∫(δ−Z)J, Sδ*=max(0,sup dosadašnjeg Sδ), M=max H₃, A=H₃(0)+Sδ*: M≤3A/2+K_f^(3/2), δ∫J≤A+K_f(3A/2+K_f^(3/2))^(1/3). Young i integracija. Iz 6.30R ∫J≥3ν²/(4C)[r−r₀]_+, C=Cω Cv², slijedi pri hipotetskom konačnom H¹ slomu liminf Sδ*/r≥3δν²/(4C). Strogo manji liminf dovoljan; može se koristiti stvarni signed lokalni rad umjesto normne kape. Ne koristiti samo krajnju kompenzaciju, nego maksimum prefiksa.
V⁴≤C E₀Y, J≤C Y^(5/4)X^(1/4), Y′+νX≤Cν^(−3)Y³. Fiksni a>0: integracija (−1/(Y+a))′ daje ∫X/(Y+a)²≤C E₀/ν⁵+1/(νa), pa Hölderom ∫(δ−Z)_+J/(Y+a)^(5/4)<∞. Ponder se ne može ukloniti samo tim skalarnim nejednakostima (#291/7738236760, skalarna kontrola, NIJE PDE). Na punom prvom bloku H:L→2L vrijedi ∫Y′/H²=1/(2L), uključujući padove. Ranija dužnost ρₙ≤C(1+n)^(4/3)2^(−5n/3) samo dovoljna, ne nužna, nije univerzalno dokazana.
Fiksni prag a≥a₀≥||u₀||∞, Bₐ=∫(s−a)_+²/2, Eₐ=∫(s²−a²)_+/2. Na regularnoj plohi s=a, n=∇s/|∇s| prema višoj brzini, Φₐ=∫Π u·n dS, Fₐ=∫₀ᵗ Φₐ, Π=p+s²/2. Test (s−a)_+ e daje kumulativni Lₐ=Bₐ+ν∫₀ᵗ∫_{s>a}[|∇s|²+(s−a)s|∇e|²], 0≤Lₐ≤E₀. Coarea Lₐ/a=∫ₐ^∞F_b/b² db. Deriviranje u a ili glatki indikatorski test daje a.e. Fₐ=Rₐ+νaDₐ≥0, Rₐ=Eₐ+ν∫₀ᵗ∫_{s>a}|∇u|², Dₐ=∫₀ᵗ∫_{s=a}|∇s|dS. ∫ₐ^∞F_b/b² db≤E₀/a. Kubični ledger ∫_{a₀}^∞(1−a₀²/a²)Fₐ da≥3ν³/(4C)[r−r₀]_+. Nije drugi sink u E, niti konačnost neponderiranog integrala.
Div u=0 daje ∫_{s=a}u·n=0. Za proizvoljnu skalarnu c(a,t), Pₐ=∫₀ᵗ∫_{s=a}(Π−c)²(e·n)²/|∇s|. Cauchy Fₐ²≤a²DₐPₐ, stoga νFₐ²≤aPₐ(Fₐ−Rₐ), νFₐ≤aPₐ i 4νRₐ≤aPₐ. Ako Dₐ=0 i Pₐ konačan, Fₐ=Rₐ=0; proširene nejednakosti a.e. a.
Pokretni k=a₀√(H/Y₀), v=(s−k)_+, q=e·∇s. W_k(Π_*)=∫v(1+k/s)(Π_*−c(s,t))q jer se skalarnu funkciju brzine može poništiti po div. V_*=∫v(Π_*−c)²(e·n)², n=0 na ∇s=0, D_k=∫v|∇s|². |W_k|≤2√(D_k V_*). Konačni uklonjivi doprinosi 6.30R i kubični budžet daju pri hipotetskom slomu liminf (∫₀ᵗ V_*)/r≥3ν⁴/(8C). Minimizacija po c smanjuje funkcional i čini ga gauge-invarijantnim. Sublinearni podniz dovoljan, ne dokaz univerzalne gornje ograde.

### Puni kut i eliminacija lažne monotonosti

Aᵢⱼ=∂ⱼuᵢ, D_t=∂t+u·∇, F_v=−∇p+νΔu, f=e·F_v=D_t s, g=∇s, G=|g|, n=g/G i cα=e·n na s,G>0. D_t e=(F_v−ef)/s, D_t g=∇f−Aᵀg. Dakle D_t cα=(n−cαe)·F_v/s+(e−cαn)·∇f/G−(e−cαn)·Aᵀn. D_t(cα²)=2cα D_t cα. Bez normalizacije G: D_t q=(F_v−ef)·g/s+e·∇f−(Ae)·g. f=νΔs−e·∇p−νs|∇e|². Posljednji gubitak u brzini ima predznak, njegov gradijent u kutu nema. Raniji #291/7738516491: 8 trenutnih T³ panela, material FD max 3.424e−10, Euler+transport 1.902e−8, sva tri doprinosa imaju oba predznaka. Nije R³ evolucijski test.

### Nova stvarna R³ negativna kontrola i aditivni izvor

K=21/10 u odabranim jedinicama, p=(1,0,0), q₀=(0,2,0), a=(0,1,0), b=(1,0,0), ξ₀=p+q₀. Realan nenegativan paran C∞ Fourierov bump φ_ε s dovoljno malim kompaktnim nosačem (ε<.02). Definiraj û₀(ξ)=P_ξ[a(φ_ε(ξ−p)+φ_ε(ξ+p))+b(φ_ε(ξ−q₀)+φ_ε(ξ+q₀))], P_ξ=I−ξξᵀ/|ξ|². Realno, solenoidalno, Schwartz; Q_Ku₀=0 za Q_K=P_{|ξ|≥K}. Na ξ₀ jedini parovi nosača su p,q₀ i obrnuto. P_{ξ₀}[(a·q₀)b+(b·p)a]=(6/5,−3/5,0), norma²=9/5. Kontinuitet jezgre daje nenulti projicirani doprinos: skalarni produkt u smjeru tog vektora strogo pozitivan za dovoljno mali ε u integralima φ_ε(z)φ_ε(−z); drugi parovi odvojeni. Zato V=Q_K N(u₀)≠0, N=−P_Leray[(u·∇)u]. Glatko lokalno rješenje postoji za ovaj podatak i svaki ν>0. Taylor u H¹ daje h=Q_Ku=tV+O(t²), H_K=||h||₂²/2=A_Kt²+O(t³), A_K=||V||₂²/2>0; viskozni član u h′(0) nula. U=||u₀||∞>0. H_K(t)/(UK∫₀ᵗH_K)=3/(UKt)+O(1), ΔE=νY₀t+O(t²), ν∫₀ᵗ||∇h||₂²=O(t³). Relativni koeficijent nije uniformno ograničen čak na jednom fiksnom glatkom R³ podatku; stvarni prijenos je O(t²). NIJE singularni protuprimjer, ne odbacuje ogradu na fiksnom nenultom trajanju ni RAW08 S_K.
Za l=P_{<K}u, h=Q_Ku: H_K′+ν||∇h||₂²=−<h,(l·∇)l>−<h,(h·∇)l> (dva advektivna člana nestaju po div). R=||h||₂, M=||Q_K P_Leray[(l·∇)l]||₂, a_l=||∇l||∞. R′+(νK²−a_l)R≤M (regularizacija norme pri R=0). To je aditivni izvor, ne relativna stopa; M zahtijeva barem jedan ulaz iz [K/2,K). Integrirajući faktor daje stvarni odgovor i iz nultog repa. Nema univerzalne male memorije M izvedene iz toga.

### Audit, kampanje i globalna odluka

[Reprodukcija](../evidence/HARMONIC-COST07/check_speed_normal_ledger.py) · [sažetak](../evidence/HARMONIC-COST07/speed_normal_summary.json) · [manifest](../RECHARGE_CLOSURE10_SPEED_NORMAL_PDF_MANIFEST.json). Izvor 49536885308, fields ZIP SHA a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1, CRC i 3 unutarnja state SHA potvrđeni. 51 zamrznuto stanje (17 po slučaju), 2 praga × 2 kvadrature =204 provjere, 108 praznih, 96 aktivnih. Cjeloviti Π nulte sredine, ne Π_*. c ponderirani afini fit u s, ne egzaktna uvjetna sredina. 0 pozitivnih Cauchy/variance defekata. hold48 96³ niži prag: ∫A=.03749879052, ∫V0=.01002940612, ∫V=.0002176634805, V/A=.00580455; pozitivan rad .0003204300512, negativan .0003133168681, saldo +.0000071131831. Maksimalni numerički defekt uklanjanja skalara 48→96: 2.07432e−6→2.18835e−7. V/A je dijagnostički omjer na nižem pragu, ovisan o gauge-u nazivnika; ne univerzalno 99,42% prigušenja niti aktivni visoki lokalni Π_*. Trapezi 17 čvorova, ne certifikati. Projekcija i 3/t potvrđeni SymPy. Puni lokalni JSON i PDF/ZIP lokalni, ne uploadani.
CI logovi: SCALE-TRANSFER13 49562855003 4/4 SUCCESS, SCALE-CONCENTRATION14 49565058901 4/4, RAW-SCALE15 49567492118 5/5. RAW15 240 aktivnih od 260 redaka, 174 kršenja kandidatnog poda c=4.2 (tol 1e−6), 184 stroga pada ispod zamrznutog c=3.87 (bez te tolerancije), max split 9.10e−16, max bilanca 9.19e−13. Source-control Tα→1.01015, H/T²→.225 na T³. Re=120 max Y/Y₀≈1.108, bez udvostručenja; CONCENTRATION14 četiri putanje bez udvostručenja. Na 96³ širina .4, [8,12) neto dotok .0001086824258, disipacija .0000559214301, E_start .00001357547295, E_end .00006633646863; max rezidual 4 slučaja 1.812e−13. Neto intervalni predznaci nisu puna T_ij matrica. SCALE13 52 stanja, max neto transfer defekt 1.65e−17, globalni CI rezidual 1.19e−8; ponovna gruba trapezna integracija ljuski max 6.17e−5, rubna ljuska nepotpuna. Novi sažeci ne sadrže kompletne RAW08 q prozore, 0 kontinuumskih certifikata, neodlučivi broj nije moguće enumerirati. Stari ledger 643 stanja, 7301 uzorkovani prozor, 27 near-empty, 0 opaženih q prijelaza 1/16→1/4 nije nova populacija. PR #433 otvoren; 49502512752 60/72 replay logovi SUCCESS, na 72³ prve dvije cijene .00682797189 i .01110123125, max B′ identitetski defekt 1.11e−16, drugi signed B′ −.06923524 uz pozitivni 2ν²W dio .00151785. Binarni izlazi novih CI nisu neovisno preuzeti; lokalni replay jest iz starog verificiranog ZIP-a. Pregledani oba 2.6 naslovna isječka, #416/RAW08, EXIT63_PENDING, 20 runova, 199 workflow datoteka, 20 otvorenih PR. Puni plan 11.12 i povijesni EXIT 2.03/2.22 certifikati nisu pronađeni. Nema novog native SAT/NHC/CORE izvršenja u ovom ciklusu, postojeće kampanje analizirane, bez duplikata. P0 i dalje kontrola centriranog normalnog rada Π_* iz punog impulsa. H12, FT31-I, puni EXIT, uniformni S_K i global R³ OTVORENO.


## 15.12.2026. · RECHARGE-CLOSURE10 — kutno-viskozni dual pozitivnog rada

**EGZAKTNO:** lokalna kinematika i dualna nejednakost. **UVJETNO:** H¹ nastavak uz prethodnu donju rekordnu ogradu 6.30R. **NUMERIČKI:** ponovni izračun iz lokalnog JSON-a 6.32R, bez novih polja. Global R³ OPEN. Isti P0, bez nove kampanje, bez tvrdnje bibliografske novosti.

Zadrži glatko neforsirano nestlačivo R³ NS, ν>0, opadajuće glatke prefikse, s=|u|, e=u/s, v=(s−k)_+, k=A√H, q=e·∇s, G=|∇s|, cα=q/G (0 na G=0), D=∫vG². Definiraj Dtot=2D+∫v²s|∇e|². Na s>k>0, div(se)=0 daje q=−s div e. Rotiraj ortonormirani koordinatni sustav u točki tako da e=e1; iz |e|=1 prvi red ∇e je nula, pa (div e)²=(∂₂e₂+∂₃e₃)²≤2|∇e|². Dakle q²≤2s²|∇e|² i Dtot≥∫vG²[2+v cα²/(2s)]. Faktor 2 je oštar za tu točkastu linearnu algebru; ne tvrdi se realizacija jednakosti duž NS putanje.

W*=W_k(Π*)=∫v(1+k/s)(Π*−c(s,t))q, za bilo koje dopušteno skalarno centriranje c. Ponderirani Cauchy daje

    W*² ≤ 2 Dtot Vsharp,
    Vsharp = ∫ v (Π*−c)² cα² [(1+k/s)²/4]/[1+v cα²/(4s)] ≤ V*.

Integrandi izvan s>k postavljeni na nulu. Faktor u uglatim zagradama ≤1, jer 0<k/s<1; kutna disipacija dodatno smanjuje faktor. Definiraj Qplus=(max(W*,0))²/(2Dtot), 0 kada Dtot=0 (tada W*=0), te mjerljivi radijalni proxy Qrad=(max(W*,0))²/(4D), 0 za D=0. Tada Qplus≤Vsharp≤V*, Qplus≤Qrad≤V*. Nema tvrdnje o poretku Qrad i Vsharp. Qplus je gauge-invarijantan i uključuje stvarno poništenje unutar prostornog integrala, ali ne i između vremena. Dimenzije Qplus, Vsharp: L^8/T^5.

Neka L=∫₀ᵗ Dtot, R=Π_f+Π_lo, A_R=∫₀ᵗ∫vR²≤2(A_f+A_lo)<∞ iz 6.30R, uniformno za t<T. Kubična bilanca H_k'+νDtot+k'∫v²=W*+W_R, H_k(0)=0, H_k≥0, k'≥0. Stoga ∫W*≥νL−√(2LA_R), dok ∫W*≤∫(W*)_+≤√(2L∫Qplus). Za L>0 slijedi

    ∫₀ᵗ Qplus ≥ (1/2)[ν√L−√(2A_R)]_+².

Za L=0 nejednakost trivijalna. Primjenom L≥2∫D≥(3ν²/(4C))[r−r₀]_+ iz 6.30R na hipotetskom konačnom H¹ slomu, r→∞, nužno

    liminf (∫₀ᵗ Qplus)/r ≥ 3ν⁴/(8C).

Ista nužna ograda slijedi za Qrad i Vsharp, pa je strogo manji liminf za bilo koji od njih dovoljan za nastavak. Ovo je redukcija prethodne obveze, ne dokaz univerzalne gornje ograde. Nije drugi kinetički sink. Ne zamijeniti ∫(W*)_+ s (∫W*)_+ bez zasebnog izvoda.

### Lokalni ponovni izračun i provenance

Ulaz lokalni DRNAS_RECHARGE_CLOSURE10_6_32R_reprodukcija.zip, SHA256 a0fe93510d361ae094f9385ce77749d7326cd22dc74a672763ff242d49229b87, član DRNAS_speed_normal_ledger.json (run 49536885308). PDF SHA256 1c82570691d323f4c1f6a17c899ab07f3ac1747661dc551f270036e9a2a9d618 potvrđen prema manifestu. Koristi pohranjeni Wc, D, V, A, ne novi izračun polja. Dijagnostika pune Π i nižeg praga (mult=.5), nije lokalni Π*; 96 aktivnih od 204 svih starih panela, 108 praznih. Max pozitivni defekt Wc²/(4D)−V među aktivnima 0. Na hold48/96: ∫Qrad=2.232109698246095e−6, ∫Wc²/(4D)=2.7295423203892007e−6, ∫V=.00021766348046895997, ∫A=.03749879052022107. Qrad/V=.01025486541627, Qrad/A=.00005952484512914. hold36/36,72 i hold48/48,96 i hold_dt/36,72 integrali Qrad redom 2.2308825136993084e−6, 2.2255213917126155e−6, 2.2342901836512616e−6, 2.232109698246095e−6, 2.230882493444339e−6, 2.225521370101944e−6. Qrad/V u [.01022620,.01026124]. Nisu neovisne putanje, ni dokaz univerzalnog omjera. Dtot i Vsharp nisu izračunati iz arhive jer potrebni puni prostorni podaci nisu u lokalnom reprodukcijskom ZIP-u. Ograda testirana na spremljenom Wc, uz ranije reziduale centriranja; ne certifikat.

Reprodukcija: otvori ZIP preko zipfile.ZipFile, json.loads(z.read('DRNAS_speed_normal_ledger.json')); za svaki case i grid in (N,2*N) filtriraj rows po grid i mult=.5; qplus=[max(0,r['Wc'])**2/(4*r['D']) if r['D']>0 else 0 for r in rows]; numpy.trapezoid(qplus,[r['t'] for r in rows]); analogno integriraj V,A. Za aktivne provjeri Wc²/(4D)−V. Nema nove DNS niti novih kontinuumskih RAW08 prozora. PR #433 otvoren; oba replay posla run 49502512752 potvrđeno SUCCESS (jobs 152396287753 i 152396288236). Nema novog native CORE/NHC izvršenja ni dispatcha. Sljedeća obveza unutar istog P0: iz punog impulsa dobiti povijesnu ogradu ∫Qplus=o(r) ili dovoljnu strogu konstantu, i pri dostupnosti punih polja izračunati Dtot,Vsharp,Qplus za aktivni stvarni prag i lokalni Π*. Ne mijenjati status global R³. Ova tekstualna dopuna ne izrađuje umjetnu novu PDF verziju.


## 15.12.2026. · RECHARGE-CLOSURE10 — vremenski potpisani blokovi i energetski omjer

EGZAKTNO: agregacija potpisanog rada. UVJETNO: kriterij nastavka uz rekordnu donju ogradu 6.30R. NUMERIČKI: ponovno računanje postojećeg uzorkovanog T³ ledgera, ne nova DNS. Global R³ OPEN. Isti P0.

Zadrži L_I=∫_I Dtot, W_I=∫_I W_k(Π*). Definiraj B_I=(W_I)_+²/(2L_I), nula za L_I=0 (W_I=0). Za svaku konačnu podjelu P intervala [0,t] u disjunktne intervale:

    B_[0,t] ≤ Σ_{I∈P} B_I ≤ ∫₀ᵗ Qplus.

Ista prva nejednakost vrijedi pod usitnjavanjem bilo kojeg bloka: (Σ W_i)_+ ≤ Σ(W_i)_+ i ponderirani Cauchy. Nije dopušteno preklapanje intervala. Iz kubične bilance i konačnog uklonjivog A_R slijedi, za L=L_[0,t],

    B_[0,t] ≥ (1/2)[ν√L−√(2A_R)]_+².

Prema tome na hipotetskom konačnom H¹ slomu za bilo koju takvu podjelu (uključujući jednu cjelinu, neovisno o broju blokova):

    liminf B_[0,t]/r(t) ≥ 3ν⁴/(8C).

Ovo opravdava vremensko poništavanje unutar prefiksa, ali samo uz kontrolu prefiksa pri približavanju T; mali saldo na proizvoljnom konačnom kraju ne ograničava raniji maksimum (skalarni primjer dva uzastopna jednaka L s W i −W ima nulti ukupni dual i nenulti prvi).

Veza s energetskim bankrotom: t_j prvo dosezanje H=2^jY0, I_j=[t_j,t_{j+1}], e_j=E(t_j)−E(t_{j+1})=ν∫_{I_j}Y. Pretpostavimo hipotetski slom, stoga postoje sva t_j. S_N=Σ_{j=0}^{N−1}B_{I_j}, r(t_N)=N ln2, te liminf S_N/N ≥ κ=3ν⁴ ln2/(8C)>0. Abelovom sumacijom slijedi Σ B_{I_j}/(j+1)=∞ (za svaki dovoljno veliki N, S_N≥κ' N, 0<κ'<κ). Nasuprot tome Σ e_j≤E0. Stoga bi bilo dovoljno iz punog impulsa dokazati

    B_{I_j} ≤ K(u0,ν,T)(j+1)e_j

za sve dovoljno velike j, ili općenitije konačnost Σ B_{I_j}/(j+1). Kod e_j=0 nema dosegnutog pozitivnog rekordnog bloka; inače omjer postoji. Hipotetski slom zahtijeva limsup B_{I_j}/[(j+1)e_j]=∞, ne da svaki blok ima visok omjer. Ovo je eksplicitna formulacija iste neispunjene vremenske obveze, ne dokaz univerzalnog K. Ne poistovjetiti B s kinetičkom energijom: K ima dimenzije B/energija=L³/T² (r,j bezdimenzijski).

Arhiv: lokalni ZIP 6.32R SHA256 a0fe93510d361ae094f9385ce77749d7326cd22dc74a672763ff242d49229b87, CRC bez pogreške; DRNAS_speed_normal_ledger.json, run 49536885308. Koristi Wc i D, pa B_rad=(∫Wc)_+²/(4∫D), nije B_I za lokalni Π*. Niži prag mult=.5; 17 čvorova po panelu, 6 povezanih panela. Trapez na svakom od 16 uzastopnih intervala; agregiraj susjedne intervale u 1,2,4,8,16 jednakobrojnih blokova, usporedi s trapezom trenutnog Qrad. 30 monotonic/dual provjera, max pozitivni defekt 0 (algebarska provjera na diskretnim vrijednostima, ne kontinuumska). hold48/96: W_net=7.284587797732424e−6, W_positive=.000320553129569367, W_negative_magnitude=.0003132685417716346, ∫D=.09636652180923025. Sume B_rad po 1/2/4/8/16 blokova redom 1.376650790819281e−10, 1.8782770342081842e−6, 1.8812318764470482e−6, 2.018120373571034e−6, 2.1290866878966574e−6; ∫Qrad=2.232109698246095e−6. Omjer cijelog bloka prema ∫Qrad=.00006167487162037778, ne univerzalan. Preostali neto rad ne treba brkati s ranijim W (necentriranim), niti s kinetičkom disipacijom. Nijedan od ovih intervala nije potvrđeni novi rekordni blok za kriterij, Dtot i Π* nisu dostupni. Reprodukcija: filtriraj rows po grid=N ili 2N i mult=.5, za susjedne čvorove izračunaj dW=Δt*(Wc_i+Wc_{i+1})/2, dD analogno; za b∈{1,2,4,8,16} sumiraj uzastopne grupe po 16/b i računaj Σ max(W,0)^2/(4D), s nulom za D=0; usporedi s np.trapezoid(max(Wc,0)^2/(4D),t). Nema novog CORE dispatcha, DNS ni kontinuumskih RAW08 prozora. Prioritet ostaje dokazati povijesnu energetsku ogradu za stvarne rekordne blokove; mali konačni dijagnostički saldo sam po sebi nije dovoljan. Bez nove PDF verzije.


## 15.12.2026. · RECHARGE-CLOSURE10 — izravni adjungirani operator i koherencija energetske cijene

EGZAKTNO: izvod iz lokalnog Bernoullijeva izvora i prostorno-vremenski Cauchy. UVJETNO: kriterij nastavka uz 6.30R. NUMERIČKI: trenutna kvadratura na solenoidalnom R³ Gaussian curl podatku, ne evolucija ni certifikat. Global R³ OPEN. Isti P0.

Zadrži oznake prethodnih odjeljaka, g=div(v²e)=v(1+k/s)e·∇s na s>k, nula drugdje, Π*=K_n*(1_G(u×ω)), K_n=(1−χ(|z|/d)) z/(4π|z|³), χ glatki kubični cutoff 6.30R. Uz adjungirani a_d=K_n^*g vrijedi W*=∫_G ω·(a_d×u). Budući da K_n ima nosač u |z|≤2d, a_d(y)=0 izvan 2d okoline nosača g. G se može zamijeniti G_eff=G∩{dist(y,{s>k})≤2d}, ili ostaviti G za manje oštru faktorizaciju. Definiraj Ω_I=∫_I∫_G_eff |ω_perp|², J_I=∫_I∫_G_eff |a_d×u|², ω_perp=ω−e(e·ω), Y_I=∫_I Y, L_I=∫_I Dtot. W_I je potpisani prostorno-vremenski integral; Cauchy daje W_I²≤Ω_I J_I. Za nedegenerirane blokove:

    γ_I=(W_I)_+²/(Ω_I J_I)∈[0,1],
    f_I=Ω_I/Y_I∈[0,1],
    M_I=J_I/L_I,
    B_I/ΔE_I=γ_I f_I M_I/(2ν).

Ako Ω_I J_I=0, W_I=0, γ_I=0; ako L_I=0 tada g=0 a.e. i J_I=0, definiraj M_I=0. ΔE_I=νY_I. Za dosegnuti rekordni blok Y_I>0. γ uključuje prostorno-vremensko poništenje, ne samo kut u točki. M nije univerzalna konstanta. Kriterij prethodnog odjeljka postaje γ_I f_I M_I≤2ν C(n+1); ne mora svaki faktor zasebno biti mali.

Izravni napad na M: HLS, uniformno u d, daje ||a_d||_3≤C_I||g||_(3/2), jer |K_n|≤1/(4π|z|²). Nadalje ||g||_(3/2)≤2||v||_3^(1/2)D^(1/2), D=∫v|∇s|². Zato

    J_I ≤ 4 C_I² ∫_I ||1_G_eff u||_6² ||v||_3 D dt,
    M_I ≤ 2 C_I² [∫_I ||1_G_eff u||_6² ||v||_3 Dtot dt]/L_I.

Na G_eff je s>m, pa ||1_G_eff u||_6²≤4 C_S²∫_{s>m/2}|∇s|². Interpolacija i Sobolev za v daju ||v||_3≤C_S^(1/2)(∫v²)^(1/4)(∫_{s>k}|∇s|²)^(1/4). To su stvarne amplitude i radijalni gradijenti, ne ukupna vrtložnost. Dodatno ∫|K_n|=3d/2, pa Young daje J_I≤9∫_I d²||1_G_eff u||_∞²||v||_∞ D dt. Ova alternativna ograda zadržava lokalni doseg. U svim izrazima integrali su prostorni na R³, bez prijenosa T³ sredina.

Ako se koriste samo standardni globalni Sobolev i E≤E0, dobiva se M_I≤C E0^(1/4) sup_I Y^(5/4). Na rekordnom bloku I_n, sup Y=2^(n+1)Y0, pa nažalost raste eksponencijalno 2^(5n/4), a potreban je samo linearni rast umnoška γ f M. Dovoljno bi bilo da γ_n f_n≤C'(n+1)2^(-5n/4) uz ovu grubu kapu; to NIJE dokazana dinamika ni nužan uvjet. Lokalna Dtot-ponderirana ograda iznad je preciznija, ali njezina vremenska kontrola ostaje otvorena. Dimenzije M=L^5/T³, M/ν=L³/T², B_I/ΔE_I isto. Pod NS skaliranjem u_λ=λu(λx,λ²t), uz kovarijantne pragove k,m→λk,λm, a→λ²a, d→d/λ, γ,f su invarijantni, M se množi s λ, B_I invariantan, ΔE_I se dijeli s λ. Ne očekivati skalarno univerzalni K neovisno o početnoj skali. Nije protuprimjer za K(u0,ν,T) na istoj putanji.

Lokalna provjera: u=Σ∇φ×a, φ=exp(−Σ b_j(x_j−c_j)²/2), tri trojke (c,b,a): ((0,0,0),(1,1.3,.8),(.2,.6,1)); ((.8,−.4,.3),(1.6,.9,1.2),(1,−.3,.4)); ((−.6,.5,−.4),(.7,1.5,1.1),(−.4,.9,.2)). Analitičke Hessian derivacije φ. Box [-6,6)^3, N=48,64,96, h=12/N, ν=.04, dijagnostički k=.35,m=.25,a=.25,d=.85. G bez dodatnog prostornog ograničenja; kompaktnu jezgru uzorkovati, vrijednost na nuli 0, FFT konvolucija s h³, adjungirani konjugirani Fourierov multiplikator. W na u je negativan, na −u pozitivan (Π* i maska nepromijenjene); γ prikazan za pozitivnu orijentaciju. N=48/64/96 W=−.0254549243261/−.0260631457326/−.0262259053695; γ=.00132416471077/.00134735853257/.00132987137413; f=.824181791182/.819476269449/.817499762581; M=.000449132533477/.000465492235651/.000478650268439; trenutni B/energetska stopa=6.12702359633e−6/6.42454000132e−6/6.50467485783e−6. Max adjungirani apsolutni defekt 4.16334e−17, max faktorizacijski defekt 8.47033e−22, max uzorkovani div L² 3.51803e−16; 0 pozitivnih Cauchy defekata. Diskretna dualnost je algebarska, nije kvadraturna certifikacija; N64→96 relativna razlika γ približno 1.30%, M 2.83%. Bez ispitivanja vremena, pravog rekordnog praga ili uniformnog C. Lokalni script DRNAS_adjoint_pressure_check.py SHA256 1facc4d0704b4bcf2be0993e525f8f50c679b7554d666ef5c343104d9ca4e9bd; JSON SHA256 0d2b9e3019c43db172b7240a35f1acf405dc2257f78d39407cd1615fc9eda8d0. Reprodukcijski kod i puni JSON lokalni, bez tvrdnje udaljenog binarnog prijenosa. Nema novog CORE dispatcha, DNS ni kontinuumskih RAW08 prozora. Prioritet: iz dinamike iste putanje kontrolirati γ f M, a ne proglasiti mali trenutni γ univerzalnim. Bez nove umjetne PDF verzije.


## 15.12.2026. · RECHARGE-CLOSURE10 — sinteza potpisanog rada, kritičnog stresa i geometrije

EGZAKTNO: ekvivalencija konačnosti dvaju ponderiranih troškova pod postojećom konačnom ogradom 6.30R; identitet Lerayjeva rada i Gramova redukcija. UVJETNO: nastavak H¹ po HARMONIC-COST07. Global R³ OPEN. Isti P0, ne nova kampanja.

Na glatkom opadajućem neforsiranom R³ NS prefiksu zadrži k=k0 sqrt(H/Y0), s=|u|, e=u/s, v=(s-k)+, Φ=v²e, H_k=∫v³/3, Dtot=2∫v|∇s|²+∫v²s|∇e|². Na s=0 postavi Φ=0. Za disjunktne rekordne intervale I_n neka L_n=∫_I Dtot, W_n*=∫_I W_k(Π*), W_n=∫_I W_k(Π), A_n=∫_I∫v R², R=Π−Π*. Ograda 6.30R daje Σ A_n≤A_R<∞. Iz g=div Φ i |g|≤2v|∇s| slijedi |W_n−W_n*|≤sqrt(2L_n A_n). Definiraj B_n*=max(W_n*,0)²/(2L_n), B_n^full=max(W_n,0)²/(2L_n), nula za L_n=0 (oba rada tada nula). Pozitivni dio je 1-Lipschitz, stoga

    |sqrt(B_n^full)−sqrt(B_n*)|² ≤ A_n.

Trokutasta nejednakost u ponderiranom ℓ², w_n=1/(n+1), daje Σw_n B_n^full<∞ AKO I SAMO AKO Σw_n B_n*<∞. Isto vrijedi bez pondera. Za parcijalne sume korijeni se razlikuju najviše sqrt(A_R), pa se i prethodna nužna pozitivna donja granica liminf N⁻¹ Σ B_n* pri hipotetskom slomu prenosi na B_n^full. To je ekvivalencija kriterija konačnosti, NE dokaz njegove univerzalne konačnosti, niti tvrdnja da su pojedinačni troškovi jednaki. Puna potpisana kubična bilanca daje

    W_n = H_k(t_end)−H_k(t_start)+ν L_n+∫_I k'(t)∫v² dt.

Dakle ista dovoljna harmonijska meta može se računati iz punih polja i pokretnog praga bez eksplicitne lokalne Bernoullijeve kvadrature. Ne ispustiti potpisani prirast H_k niti k' član. Pri Galerkinovoj evoluciji uključiti ∫⟨N_G−N,Φ⟩dt kao potpisani dodatak desnoj strani kubične bilance; to nije kontinuumski R³ identitet bez ostatka.

Veza s RECHARGE-ANGLE08 i COMPOSITION39: Λ=(-Δ)^(1/2), N=−P[(u·∇)u]=P(u×ω), P Leray. Transport testiran s Φ daje ∫u·∇(v³/3)=0, pa egzaktno W_k(Π)=W_k(p)=⟨N,Φ⟩; dodatno ⟨N,u⟩=0. Definiraj S=||Λ^(−1/2)N||₂² (isti kritični stres kao RECHARGE-ANGLE08) i J_perp=inf_{a∈R}||Λ^(1/2)(PΦ−a u)||₂². Za ||Λ^(1/2)u||₂>0 oduzmi kvadrat skalarnog produkta podijeljen s ||Λ^(1/2)u||₂² od ||Λ^(1/2)PΦ||₂²; kod nultog u rad je nula. Cauchy daje |W_k(Π)|²≤S J_perp. Vremenski ponderirani Cauchy daje

    B_n^full ≤ (1/2)∫_I S J_perp/Dtot dt,

s nulom za Dtot=0 (Φ=0 a.e. uz pad u beskonačnosti). Alternativno B_n^full ≤ (∫_I S)(∫_I J_perp)/(2L_n). HLS i Rieszovi transformi daju ||Λ^(1/2)Φ||₂≤C_H||∇Φ||_(3/2), a |∇Φ|²=4v²|∇s|²+v⁴|∇e|²≤2v(2v|∇s|²+v²s|∇e|²). Hölder daje J_perp≤2 C_H²||v||₃ Dtot. Ovo spaja potpisani tlačni test i spektralni kritični stres bez dvostrukog brojanja energetskog ponora. Ne poistovjećivati longitudinalni tlak s transverzalnim N u normi. Normna ograda gubi predznak; zadržati stvarni W_n za optimalnu vremensku redukciju. Dimenzijska provjera: N=L/T², Λ^(−1/2)N=L^(3/2)/T², S=L⁶/T⁴; Φ=L²/T², Λ^(1/2)Φ=L^(3/2)/T², J_perp=L⁶/T⁴; Dtot=L⁴/T³, S J_perp/Dtot=L⁸/T⁵ i vremenski integral L⁸/T⁴, kao B.

Sinteza starijih ograda: STRAIN-TIME07 (relativna polarizacija može rasti uz pad amplitude, nije izravni protuprimjer za γ); SHELL-CONSERVATION01 (univerzalni strogo pozitivni radijalni udio opovrgnut na T³); RAW-REVISION08 i RECHARGE-ANGLE08 (stvarni prijelazi i kritični stres, konačna energija ga ne ograničava automatski; unaprijed napunjen rep); RADIAL-BUDGET05 (uvjetni potpisani normalizirani primitiv); BRIDGE-DONOR-LOWSTRAIN05 (ponderirani donor i uvjet malog repa); VORTEX-DECAY05 (rubna difuzija). COMPOSITION39 zadržava oba predznaka Hessiana tlaka i Galerkinov ostatak. Nisu neovisne premise koje se mogu automatski zbrojiti do globalnog dokaza. P0: iz pune dinamike na istoj proizvoljnoj R³ putanji ograničiti Σ B_n^full/(n+1), odnosno dovoljan ponderirani integral S J_perp/Dtot ili dokazati dovoljno jaku blokovsku energetsku ogradu. γ f M ostaje korisna lokalna dijagnostika, ali ne zahtijevati monotoni pad γ.

Provjera ovoga ciklusa: 10000 determinističkih racionalnih primjera (Python Fraction, Random(151226)), 119 degeneracija L=0, 0 kršenja pozitivnog dijela ili Gram/Cauchy identiteta. Reprodukcija algebre: za svaki primjer L≥0, a,b racionalni, A≥b²/(2L) kada L>0; testiraj (max(a+b,0)−max(a,0))²≤2LA. Za tri racionalna vektora u,p,z u R⁵ projiciraj p i z ortogonalno na u te testiraj ||p_perp||²=||p||²−(p·u)²/||u||², z_perp·p=z_perp·p_perp i Cauchy. Ovo nisu PDE testovi. Provjereni postojeći lokalni SHA256 adjungiranog koda i JSON-a (podudaraju se s prethodnim zapisom), CRC ZIP 6.32R bez pogreške; raniji 48/64/96 rezultati nisu ponovno simulirani. PR #433 i #431 otvoreni; #423, #419, #420 uvjetni, ne spojeni dokazi. Nisu ponovno preuzeta puna povijesna polja ni certificirani novi kontinuumski prozori. Nema novog CORE dispatcha, DNS kampanje ni PDF verzije.


## 15.12.2026. · RECHARGE-CLOSURE10 — Najbrži volumen / amplitudni rez i lokalni harmonik stupnja 3

EGZAKTNO: zajednički potpisani rad i konačnost uklonjivih dualnih budžeta. UVJETNO: nastavak H¹ po HARMONIC-COST07 i prethodnoj rekordnoj donjoj ogradi. NUMERIČKI: novi lokalni replay postojećih T³ stanja, bez nove evolucije. Global R³ OPEN. Izvor: korisnikov DRNAS_Najbrzi_volumen.pdf, str. 2–7, SHA256 303f7f7091777f411e59c638e41de574b1bac5ac430158b1373ff96d4806b59a. Zadržava se postojeći P0, ne nova kampanja. PDF-ov odabir volumena nije materijalni volumen niti fizičko sabijanje.

Na glatkom opadajućem neforsiranom R³ NS prefiksu, E=||u||₂²/2, Y=||∇u||₂², E'=-νY, H=max Y, k=k0 sqrt(H/Y0), s=|u|, e=u/s, v=(s−k)+, Φ=v²e, Dtot=2∫v|∇s|²+∫v²s|∇e|². Koristi Wfull=−∫Φ·∇p=⟨N,Φ⟩. Za fiksni trenutak definiraj W(a)=−∫_{s>a}u·∇p. Layer cake s (s−k)²/s=∫_k^s(1−k²/a²) da egzaktno Wfull=∫_k^∞(1−k²/a²)W(a)da. Time se najbrži volumen i kubični rad povezuju na istom polju; to ne izjednačava PDF-ov logaritamski kriterij najbržeg volumena s harmonijskim kriterijem.

Za m(t)>0 definiraj u_f=(1−m/s)+u, F=u_f⊗u_f, T_m=u⊗u−F=f(s)e⊗e, f=s²−(s−m)+², s=0 nula. Vrijedi f≤2ms, f'≤2m, radijalna i tangencijalna derivacija T_m po u ortogonalne, operatorna norma ≤2sqrt(2)m. Slijedi ||T_m||₂≤2m||u||₂, ||∇T_m||₂≤2sqrt(2)m sqrt(Y). Za p_m Poissonov tlak T_m, unitarni Fourier i kontrakcija s n⊗n daju
    ||Λ^(-1/2)∇p_m||₂² ≤ ||Λ^(1/2)T_m||₂² ≤ ||T_m||₂||∇T_m||₂ ≤ 8m² sqrt(E0 Y).
Nema diferenciranja m u vremenu. Ovo je AMPLITUDNI, ne Fourierov rez, ne poistovjećivati u_f s visokofrekvencijskim solenoidalnim h.

N0=1/(4π|z|), ∂i∂j∂k N0= pv G_ijk −(δij∂k+δik∂j+δjk∂i)δ0/5, G_ijk=[3(δij n_k+δik n_j+δjk n_i)−15 n_i n_j n_k]/(4π|z|⁴). Svaki kutni polinom je sferni harmonik stupnja 3. Za F=g(s)u⊗u, g=(1−m/s)+², kontaktni član kontrahiran s u jest −(3s²g'+4sg)u·∇s/5; nakon množenja s v²/s integral je nula po div u=0 (primitiva funkcije od s). Ne poništava se kontaktni gradijent sam po sebi. Neka a_near=(pv 1_{|z|<d}G)*F, a_far=(1_{|z|≥d}G)*F, Wnear=−∫Φ·a_near, Wfar analogno. Dakle Wfull=Wnear+Wfar+Wm egzaktno. Kutni harmonici drugih stupnjeva ne doprinose integralima po sferi, ali proizvoljna geometrija može imati nenulti treći harmonik.

HLS ||Λ^(-1/2)a_far||₂≤C||a_far||_(3/2)≤C||F||₁||1_{|z|≥d}G||_(3/2)≤C E0 d^(-2), jer G~|z|^-4. Prethodna sinteza daje ||Λ^(1/2)Φ||₂²≤2C_H²||v||₃Dtot, a ||v||₃≤||u||₃≤C E0^(1/4)Y^(1/4). Zato za Wrem=Wm+Wfar, pri Dtot>0,
    |Wrem|²/(2Dtot) ≤ C||v||₃[m² sqrt(E0 Y)+E0² d^-4].
Na Dtot=0 je Φ=0 i omjer definiran kao nula. Odaberi m=m0(1+Y/Y0)^(1/8), d=d0(1+Y/Y0)^(-3/16), fiksne referentne veličine odgovarajućih dimenzija. Eksponenti 1/4+1/2+2/8=1 i 1/4+4(3/16)=1, pa je Arem=∫₀ᵀ |Wrem|²/(2Dtot)dt≤C∫₀ᵀ(1+Y/Y0)dt≤C(T+E0/(νY0))<∞. Vrijedi na proizvoljnoj istoj glatkoj R³ putanji do hipotetskog prvog konačnog sloma, bez pretpostavke uniformnog maksimuma Y. Arem ima dimenzije L⁸/T⁴, nije drugi kinetički sink.

Za disjunktne rekordne intervale I_n neka L_n=∫_I Dtot, B_n^j=(∫_I W_j)_+²/(2L_n), j=full,near. Pozitivni dio 1-Lipschitz i Cauchy daju
    |sqrt(B_n^full)−sqrt(B_n^near)|² ≤ ∫_I |Wrem|²/(2Dtot)dt.
Stoga Σ B_n^full/(n+1)<∞ AKO I SAMO AKO Σ B_n^near/(n+1)<∞. Isto bez pondera; pri hipotetskom slomu ranija nužna linearna donja ograda parcijalnog zbroja prenosi se na near jer je razlika ℓ² normi korijena ≤sqrt(Arem). Ovo je rigorozna redukcija postojećeg kriterija na potpisani bliski kutni harmonik 3 brzog tenzora, a NE dokaz njegove univerzalne konačnosti. PDF-ov odvojeni nužni prag G≥ln2 u limsup nije automatski dokaz za ovu sumu; ne prenositi T³ podatke na R³. P0: iz pune dinamike odrediti vremensku/skalnu kontrolu upravo tog harmonika, uz oba predznaka, istu putanju i bez reseta.

### Provjera i provenance
Lokalno SymPy: svih 27 kubičnih polinoma homogenog G su harmonijski i neparni, 3 traga nula; dvije derivacijske skalarne formule točne. 10000 egzaktnih Fraction slučajeva m,s>0 (Random(15122026), brojnik 1..999, nazivnik 1..49 za svaku varijablu), 5067 s≤m, 4933 s>m, nula povreda f≤2ms, f'≤2m, 2f²/s²≤8m²; dva eksponenta točno 1. Ovo nisu PDE testovi.
Ponovno korišten lokalni harmonic-cost07-fields.zip iz run 49536885308, SHA256 a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1, CRC bez pogreške; hold48 state SHA 4a7d336b86e917bd11fc22bdfa7a18bf00dfd37b7d895d72c88f7d0bf6b785ef. 3 stanja t=0,2,4, kvadratura 96³, dodatna 144³ na t=2. Dva praga: k=k0 sqrt(H/Y0) i dijagnostički k/2, k0 uzorkovani maksimum 96³. m0=.25k0, d0=.85 (periodičke jedinice), m i d kao gore. Nyquist ravnine dosljedno izuzete u kolokacijskom računu gradijenta tlaka. Fourierov množitelj bliskog pv dijela je 1−15 j₂(|ξ|d)/(|ξ|d)². 8 panela, 3 aktivna uključujući ponovnu kvadraturu iste točke, 5 praznih; 0 pozitivnih Cauchy defekata. Na t=2, niži prag, 96³: Wfull=.000274270659183, Wm=.000258288174623, Wnear=−.000147653428790, Wfar=.000163634978986, kontakt=9.34363e−10. Na 144³: Wfull=.000274272569088, Wnear=−.000147653799700, kontakt=−1.38463e−10. Relativna promjena near 2.51202e−6, max algebarski defekt raspada 1.71414e−19; kontaktni rezidual nije nula u kvadraturi. Puni viši prag neaktivan; nije stvarni rekordni blok. Nema novog integralnog certifikata, DNS ili zaključka o univerzalnom predznaku. Lokalni reprodukcijski kod DRNAS_volume_angular_replay.py SHA256 9b8cf8ebdbdd00ce764f95d74fec9fd6cd6a68c0b44765222e2c659af8af11fe, JSON SHA256 5709adf94fc5a5cbfea7f3062d6e46475b202e2d2e54740178c831fd2afc0515. PR #433 otvoren; postojeći run 49502512752 oba replay posla SUCCESS. Nema novog native CORE dispatcha. Ne ponavljati punu arhivsku evoluciju radi ove provjere. Ne izrađuje se nova PDF verzija u ovom koraku.


### 15.12.2026. · RECHARGE-CLOSURE10 — kombinirana rekordno-trenutna amplitudna ograda (neovisna dopuna)

EGZAKTNO: izravna L²/L¹ dualnost i kombiniranje dviju dopuštenih dekompozicija. UVJETNO: isti kriterij nastavka. NUMERIČKI: trenutna T³ kvadratura. Global R³ OPEN. Konkurentni HEAD 9749ad1c1c5066f97ea8872d8d2235229c7cbb8a već sadrži prethodni dokaz s trenutnim Y; ne ponavljamo ga niti prepisujemo. Ova dopuna poboljšava izbor reza kada rekord H i trenutni Y nisu bliski. Isti dokument DRNAS_Najbrzi_volumen.pdf i isti P0.

Zadrži Φ=v²e, v=(s−k)+, k=k0 sqrt(H/Y0), Dtot, m, d i Wm,Wfar,Wnear iz prethodnog odjeljka. Neka C_S bude valjana homogena R³ Soboljevljeva konstanta ||f||₆≤C_S||∇f||₂. Tada
    ||v^(3/2)||₆² ≤ (9/4) C_S² ∫ v|∇s|² ≤ (9/8) C_S² Dtot.
Hölder i s>k na nosaču v daju
    ||Φ||₂² = ∫v⁴ ≤ ||v³||₃ ||v||_(3/2) ≤ (9/8) C_S² Dtot (2E0)^(2/3) k^(-1/3),
    ||Φ||₁² = (∫v²)² ≤ ||v^(3/2)||₆² (∫v^(3/5))^(5/3)
                ≤ (9/8) C_S² Dtot (2E0)^(5/3) k^(-7/3).
Naime v^p≤s² k^(p−2) za p=3/2,3/5 i s>k; drugu nejednakost daje Hölder s eksponentima 6 i 6/5 na v^(3/2) v^(1/2). Nema pretpostavke male amplitude ili ograničenog maksimuma brzine. Na Dtot=0 slijedi Φ=0 zbog Soboljeva i pada u beskonačnosti.

Plancherel prethodne leme daje ||∇p_m||₂²≤8m²Y. Za G iz prethodnog odjeljka ||G(z)||_F=sqrt(90)/(4π|z|⁴)=C_G/|z|⁴; provjera rotacijom n u treću os, komponente −6 i šest komponenti 3 u brojniku. Stoga ||a_far||∞≤2E0 C_G d^(-4). Izravna dualnost daje
    |Wm|²/(2Dtot) ≤ (9/2) C_S² (2E0)^(2/3) m² k^(-1/3) Y,
    |Wfar|²/(2Dtot) ≤ (9/16) C_S² C_G² (2E0)^(11/3) d^(-8) k^(-7/3).
Ovo su ograde potpisanih radova po apsolutnoj vrijednosti, ne nova disipacija. Integrabilnost slijedi za m_H=m0(H/Y0)^(1/12), d_H=d0(H/Y0)^(-7/48): m_H² k^(-1/3)=m0² k0^(-1/3), d_H^(-8) k^(-7/3)=d0^(-8) k0^(-7/3). Prvi rad plaćen je ∫Y, drugi konačnim T. Dimenzije oba omjera L⁸/T⁵, vremenski integral L⁸/T⁴, ne kinetička energija.

Prethodni frakcijski dokaz neovisno dopušta m_Y=m0(1+Y/Y0)^(1/8), d_Y=d0(1+Y/Y0)^(-3/16). Sada se bez dodatne hipoteze mogu uzeti m=max(m_H,m_Y) i d=min(d_H,d_Y). U svako vrijeme za Wm primijeni odgovarajuću od dviju ograda prema izabranoj vrijednosti m, za Wfar odgovarajuću od dviju ograda prema d; kontaktna nula vrijedi za svaki m, d ne ulazi u kontakt. Nema potrebe diferencirati m,d. Zbroj svih nenegativnih integrabilnih majoranti daje konačni Arem=∫ |Wm+Wfar|²/(2Dtot). Tako smo uklonili širi amplitudni raspon i udaljenije izvore uz najmanji od dva dopuštena dosega bliskog izvora. Na H≫Y može biti korisna nova rekordna ograda, na H≈Y prethodna. Nije nužno da potpisani Wnear točkasto ili po blokovima monotono pada kad su maske uže: poboljšanje se odnosi na domet izvorne dekompozicije, ne predznak rada. Ista Lipschitz-Cauchy ekvivalencija iz prethodnog odjeljka ostaje za kombinirani rez. Dokazni cilj i dalje Σ B_near,n/(n+1)<∞, sada s max/min rezom, ili dovoljan stvarni vremenski budžet. Nema nove grane. Ne izjednačavati k(t) i fizički polumjer najbržeg volumena.

Neovisna lokalna provjera (izvršeno): 27 simboličkih Laplaciana homogenih kubičnih polinoma, 10000 egzaktnih racionalnih provjera kontrakcije kontaktnog člana na traceless gradijentima, 10000 Lipschitz provjera pozitivnog dijela; 0 kršenja; dva eksponenta poništena točno, norma² 90. Kod DRNAS_angular_harmonic_algebra.py SHA256 7ed45338c88a2495416d74f929435f816d42f422c93972927d5aad458c082e4f, JSON 36a6cc60b79bbe271f5b212833ed0f86f035a66150656e1332111cca9af80ee5. Ponovljena samo postojeća kvadratura uz m_H,d_H (ne max/min, koji je analitički zaključak), hold48 t=0,2,4, 96³ i t=2 na 144³. Isti arhiv iz 49536885308, SHA a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1, CRC i unutarnji hash provjereni. 8 panela, 3 aktivna, 5 praznih; stvarni viši prag neaktivan; 0 pozitivnih Cauchy defekata. t=2, niži prag: 96³ Wfull=.000274270659183, Wm=.000248499039281, Wnear=−.000175457515331, Wfar=.000201226696179; kontakt 2.43905e−9. Na 144³ Wnear=−.000175456695986, kontakt −1.03337e−10. Max identitetski split defekt 1.85125e−19; |ΔWnear|=8.19345e−10. To je diskretna dualnost, prostorna kvadratura, ne vremenski certifikat ni nova DNS. Lokalni kod DRNAS_angular_harmonic_check.py SHA256 6b168cca995f8df205bbd51ed7b77c7856b8f86c1de1024860d6c270d0550038, JSON a7391e08a8d749c303946458dee7b8e055215002a69427da9dafac4d235e1f28.

Kontrolna točka: ponovno pročitani stvarni logovi #433, run 49502512752, jobovi 152396287753 (72³) i 152396288236 (60³), oba SUCCESS, artefakti 16861630328/16861370897 (listing, ne novi download). Na 72³ prvi i drugi ΔE .006827971889901/.011101231246145, drugi neto b' integral −.06923524255, pozitivni viskozni_X .001517850775, max B' identitetski defekt 1.11e−16; max instant projekcijski defekt .00547272565 (60³ .01653959945). Razlika trapeza i endpointa u drugom prozoru 1.47e−7. Nije kontinuumski certifikat. Raniji 643-stanja energetski/RAW08 ledger ostaje kanonski, ovdje nema novih q-prijelaza ni novih kontinuiranih prozora; ne izvoditi tvrdnju o nula kršenja RAW08 iz neprovedenog testa. EXIT63_PENDING pregledan, puni stari 2.03/2.22 certifikati nisu pronađeni u ovom ciklusu. Konkurentni CORE DYADIC-BRIDGE16 commit 534dc1f1fb4f414cc966fba6a82f2a0d47c87c85, push run 49590431013 IN_PROGRESS, ne duplicirati; to je paralelna pomoćna spektralna ograda, ne zatvoren globalni most. #433 otvoren. Nema dostupnog izravnog Actions dispatcha ni potvrđenog novog native CORE/MATH/NHC izvršenja u ovom ciklusu. Lokalna provjera koristi stvarne spremljene podatke, ne simulira uspjeh modula.


## 15.12.2026. · 6.35R RECHARGE-CLOSURE10 — jedna posmična jezgra, zajednički amplitudno-spektralni rez

EGZAKTNO: ekvivalencija potpisanih operatora i konačan budžet uklonjivih modova. UVJETNO: nastavak H¹ po HARMONIC-COST07/6.30R. NUMERIČKI: jedna arhivska T³ snimka na dvije kvadrature. Global R³ OPEN. Isti P0, bez nove kampanje. Roditelj 6.34R (main 053c25450a8ccc1062d6ac55b63cdfddd9f2f06e). Konkurentni HEAD 6063b21a733b369e1b3b13c4f8d57a0cbeea848e dodao je samo .github/workflows/core-band-clock17.yml; taj posao ne prepisujemo niti dupliciramo.

Na glatkom neforsiranom nestlačivom opadajućem R³ NS, ν>0, E=||u||₂²/2, Y=||∇u||₂², E′=−νY, H=max_{τ≤t}Y(τ), Y₀>0. Zadrži k=k₀ sqrt(H/Y₀), s=|u|, v=(s−k)₊, Φ=v²u/s, D=2∫v|∇s|²+∫v²s|∇(u/s)|²; nula na s=0. F=g(s)u⊗u, g=(1−m/s)₊², m iz kombiniranog 6.34R reza. F je amplitudno odrezani tenzor, ne Fourierov rep solenoidalnog polja. Definiraj a=v²/s. U fiksnom trenutku div u=0 daje

    u·div F=(g s+g′ s²) u·∇s,  ⟨Φ,div F⟩=∫u·∇G(s)=0, G′=a(g s+g′s²).

Primitiva uz G=0 ispod k opravdava integraciju i na prijelomu reza. Poisson −Δp_F=∂i∂j Fij daje ∇p_F=−P_L div F, P_L longitudinalna i P_T=I−P_L Lerayjeva projekcija. Zato egzaktno

    −⟨Φ,∇p_F⟩=−⟨Φ,P_T div F⟩.

Ne tvrdi se da je tlak transverzalan: jednaki su potpisani integrali na ovom testu. Nema vremenskog deriviranja m ili k.

### Konačan budžet sporih prostornih modova

Neka Q_{≤K} bude oštri Fourierov rez na |ξ|≤K; Q_{>K}=I−Q_{≤K}. Definiraj A_F=P_T div F, W_T^>=−⟨Φ,Q_{>K}A_F⟩. Za svaki operator a s Fourierovim simbolom norme ≤C|ξ| na simetričnim tenzorima vrijedi

    ||Λ^(−1/2)Q_{≤K}a(F)||₂²≤C E₀²K⁴,    ||Q_{≤K}a(F)||∞≤C E₀K⁴.

Dokaz: unitarni Fourier, ||F̂||_F≤(2π)^(−3/2)||F||₁≤(2π)^(−3/2)2E₀, integracija |ξ| po kugli u R³; za drugu ogradu inverzni Fourier. Vrijedi za A_F i bliski pv operator iz prethodnog odjeljka. Prethodne dualne ograde ||Λ^(1/2)Φ||₂²≤C||v||₃D, ||v||₃≤C E₀^(1/4)Y^(1/4) i ||Φ||₁²≤C D(2E₀)^(5/3)k^(−7/3) daju

    |W_low|²/(2D)≤C min(E₀^(9/4)Y^(1/4)K⁴, E₀^(11/3)k^(−7/3)K⁸).

Na D=0 je Φ=0 i omjer 0. Odaberi K=max(K₀(1+Y/Y₀)^(3/16), K₀(H/Y₀)^(7/48)), K₀>0 frekvencija. Prva majoranta integrabilna kad prevladava trenutni rez, jer 1/4+4·3/16=1; druga integrabilna kad prevladava rekordni, jer 8·7/48−7/6=0. Ne kombinirati krive majorante. W_full−W_T^>=W_m+W_T^≤, pa je A_rem=∫₀ᵀ|W_full−W_T^>|²/(2D)dt<∞ iz prethodnog amplitudnog budžeta i ovog dokaza.

Za disjunktne rekordne intervale I_n, L_n=∫_I D, B_n(W)=(∫_I W)₊²/(2L_n), uz nulu kad L_n=0. Pozitivni dio 1-Lipschitz i Cauchy daju

    |√B_n(W_full)−√B_n(W_T^>)|²≤∫_I|W_full−W_T^>|²/(2D).

Stoga je konačnost Σ B_n/(n+1) ekvivalentna za puni rad i W_T^>. Isto za neponderirani zbroj. Ovo je novi ekvivalentni oblik iste otvorene vremenske obveze, ne dokaz univerzalne konačnosti. Dimenzije K=L⁻¹, A_F=L/T², W=L⁶/T⁴, D=L⁴/T³, B=L⁸/T⁴. Kinetička energija ima dimenziju L⁵/T².

### Veza s kutnim harmonikom i RAW08

Za n=ξ/|ξ|, simetrični F̂, a_pv=grad p_F−kontakt iz 6.33R: Fourierov simbol je

    i|ξ|[2P_n F̂ n−3n(nᵀF̂ n−tr F̂/3)]/5, P_n=I−nnᵀ.

Izravno iz kontaktnog simbola −i|ξ|(n tr F̂+2F̂ n)/5. Dva vektora ortogonalna, izotropni dio i čisto poprečni beztragi dio nestaju. Norma operatora na simetričnom Frobeniusovu prostoru točno sqrt(6)/5 puta |ξ|, jer u bazi n=e₃ preostaje (2F₁₃,2F₂₃,F₁₁+F₂₂−2F₃₃)/5. Za kompleksne koeficijente vrijedi primjenom na realni i imaginarni dio. Bliski pv množitelj α(q)=1−15 j₂(q)/q², q=|ξ|d; α(0)=0. Egzaktno 1−α=(15/16)∫_{−1}^1(1−x²)²cos(qx)dx. Gustoća ima masu 1 i drugi moment 1/7, pa 0≤α≤min(2,q²/14). Time vrijedi prethodna ograda niskih modova i za bliski pv. Preostali W_near,high ima isti kriterij konačnosti kao W_full uz prethodne konačne miješane i udaljene budžete. Oštri Fourierov rez nije prostorno lokalna jezgra; ne tvrditi da preostali operator ima kompaktan nosač.

Za W_T^> ostaje samo S_F=∫_{|ξ|>K}|ξ||P_n F̂ n|² dξ, ista algebra kao RAW08 kritični stres, ali amplitudno odrezani F. Cauchy daje B_n(W_T^>)≤C∫_I||v||₃ S_F dt. Nema potrebe dokazivati zasebnu longitudinalnu i posmičnu vremensku ogradu. Ipak nije dokazana konačnost ponderiranog S_F ni B_n, niti se smije prenijeti kontrola punog neodrezanog stresa bez dokaza. P0: kontrolirati potpisani integral W_T^> na istoj proizvoljnoj R³ putanji ili dokazati blokovski energetski bankrot. Fizički: preostaje stvarni nelinearni rad visokofrekvencijskog posmika brzog tenzora, a ne zasebno napajanje tlaka.

### Provjera i kontrolna točka

Lokalno izvršeno 20.000 egzaktnih Fraction kontrola (10.000 simetričnih tenzora, 10.000 traceless gradijenata/transport), bez kršenja; momenti 1 i 1/7, kvadrat norme 6/25 i eksponenti točni. DRNAS_angular_spectral_algebra.py SHA256 785d84f3e374f9ba5c0313921b2d5636ad6c24098115b8a8983297fc2f768eb1; JSON 0fadc3e421ea568320641ace806c64ff7f4fb70efccaea552c1a7f4f496cdeb0. Reprodukcija: Random(15122026), racionalni simetrični 3x3 tenzori, n=e3; provjeri normu²≤6/25 ||F||_F², split i izotropni null. Racionalni jedinični e=(2z,2w,1−z²−w²)/(1+z²+w²), u=se, traceless A=∇u, ds=Aᵀe, g,g′ racionalni; provjeri kontrakciju u·div F=(gs+g′s²)u·ds. Ovo nije PDE test.

Reproducirana jedino stara hold48 putanja, t=2, iz ZIP-a run 49536885308, SHA256 a31d273c3e0fd0c2f2de98314d2d6b9bd61cf1bd575a30e17bf3ce232a70bee1, CRC i unutarnji hash 4a7d336b86e917bd11fc22bdfa7a18bf00dfd37b7d895d72c88f7d0bf6b785ef provjereni. Mreže kvadrature 96³ i 144³, K₀=4, kombinirani m,d,K, dva praga (stvarni viši neaktivan, dijagnostički niži aktivan). K≈4.91356. Pri 144³, niži prag: Wnear=−.0001476537997, Wnear,low=−.0001040058645, Wnear,high=−.00004364793518. W_T^>=−.0001405034869; W_T^≤=.0001564864878. Max split 2.711e−20 za W_T, max ortogonalni rezidual 1.356e−19; transportna kvadraturna razlika 6.892e−10→1.845e−10. Relativna promjena W_T^> .001425%. To je jedna stara snimka, ne nova DNS ni rekordni blok, 2/4 panela prazna. Razdvojiti algebarski defekt od nebandlimitiranog kvadraturnog ostatka. Reprodukcija DRNAS_angular_spectral_closure.py SHA256 34f7c1814593033ceeebd82fc74b7a9ca6108c2cb30ddbd1b6c3925b52cbb861 i JSON 4ca9a381fc5de1a162ca059f14258b1d821ca1f912ba123819d312fa5bb93011, lokalni ZIP.

DYADIC-BRIDGE16 run 49590431013: 4/4 SUCCESS, Re=120/240, ν=.015, 72³/96³. Na 96³ Re240 E0=.15881088017, E(T)=.14471862713, ΔE=.01409225304, Ymax/Y0≈1.17685, nema dosegnutog udvostručenja; maksimalni konačni energetski rezidual svih poslova 6.24741e−12, max split 7.93463e−15. Dovoljni kriterij ρ<1/4 nije zadovoljen ni u jednoj od 16 konfiguracija skala; to nije protuprimjer za regularnost. Na 96³ Re240, K16 max ρ_sample=4249.82, ρ_l1=38915.43; max odnos pozitivnog lhs prema gruboj ogradi 5.4099e−6. Ne ponavljati kampanju. Oznake 120/240 su Re, ne broj koraka. PR #433 run 49502512752 oba SUCCESS; na 72³ dvije cijene .00682797189 i .01110123125, drugi integral b′=−.06923524255, pozitivni viskozni_X=.001517850775, max B′ identitetski defekt 1.11e−16; projekcijski ostatak .00547272565 (60³ .01653959945). Arhive novih CI izlaza nisu neovisno preuzete. Nema novih certifikata RAW08 prozora ni tvrdnje o nula kršenja: prethodni ledger 643 stanja, 7301 uzorkovani prozor, 27 skoro praznih, nula kontinuumskih certifikata; zaseban geometrijski Duhamelov dokaz iz postojeće teorije ponovno pregledan. Bez novih prijelaza ρ→1/4 u ovom ciklusu. EXIT63 ostaje djelomičan uvoz, 2.03/2.22 certifikati nisu pronađeni. Nema izravnog Actions dispatcha ili potvrđenog novog native CORE/MATH/NHC izvršenja; glavni posao je stvarna lokalna provjera i analitički izvod. Inventar 200 .github/workflows unosa, 10 otvorenih PR-ova pregledano, BAND-CLOCK17 run 49599102959 IN_PROGRESS na 6063b21a; ne duplicirati. Izvorni 2.6 očuvan. Lokalni PDF 6.35R 1342 stranice, 511 oznaka, 16 priloga; očuvano svih 1339 prethodnih tekstova, 5 rastera, 510 oznaka, 15 priloga. Nova 3 lista vizualno pregledana. PDF SHA256 ec7f56f253ce7ae31969cf15bd852363f1372ca6d375e4ea9b59bb10c5b257d0; ZIP SHA256 9286cd94faedfbb7402e549d898f2a71a2345c8612cc8e32e30ca378bad33b46, CRC i 6 SHA. Binarni upload nije izvršen. Global R³ OPEN.


## 15.12.2026. · 6.36R RECHARGE-CLOSURE10 — terminalni energetski sat, pojačani rezovi i BAND-CLOCK17 saldo

EGZAKTNO: izravna zamjena varijable iz energetske jednakosti, pojačani uklonjivi dualni budžet, ponderirana kontrola preklapanja pojaseva. UVJETNO: isti kriterij nastavka 6.30R/6.35R. NUMERIČKI: neovisna aritmetička reprodukcija iz šest autentificiranih CI izlaza; ne nova evolucija ni kontinuumski certifikat. Global R³ OPEN. Isti P0, bez nove kampanje. Roditelj 6.35R, HEAD pri provjeri 903321e1c1c0288af092fba82bb30612d6a66af7 (konkurentni LOCAL-POWER18 workflow očuvan).

### Eksplicitno pojačanje reza uz konačan terminalni budžet

Na glatkom opadajućem neforsiranom R³ NS prefiksu do konačnog T, Y₀>0, ν>0, E′=−νY. E_T=lim_{t↑T} E(t) postoji ≥0. Neka R(t)=(T−t)+(E(t)−E_T)/(νY₀)>0, q(t)=R(t)/R(0), dμ=(1+Y/Y₀)dt. R ima dimenziju vremena, q je bezdimenzijski, q′=−(1+Y/Y₀)/R(0), q↓0. Za svaku nenegativnu mjerljivu funkciju w na (0,1] vrijedi točno
    ∫_{t0}^T w(q(t)) dμ = R(0) ∫_0^{q(t0)} w(z) dz.
Ovo nije predviđanje budućeg maksimuma Y, ali T i E_T jesu terminalni podaci iste putanje: izbor je dokazna, nekauzalna redukcija, ne unaprijed operativna ograda iz početnih podataka.

Zadrži Φ, D, k i bazne m_Y,m_H,d_Y,d_H,K_Y,K_H iz 6.34R/6.35R. Za svaku w≥1 s ∫_0^1 w(z)dz<∞ odaberi
    m*=w^(1/2) max(m_Y,m_H),
    d*=min(w^(-1/4)d_Y,w^(-1/8)d_H),
    K*=max(w^(1/4)K_Y,w^(1/8)K_H).
Pri svakom vremenu primijeni majorantu grane koja ostvaruje max/min. U amplitudnom dualnom trošku faktor m² se povećava točno w; za udaljene izvore trenutna majoranta sadrži d^-4, rekordna d^-8; za niske modove K⁴ odnosno K⁸. Svaka stoga dobiva upravo w i ostaje ≤ C w(q)(1+Y/Y₀). Nema vremenskog deriviranja m,d,K; isti Φ,D. Bliski PV operator ima uniforman simbolni bound neovisan o d, pa i za njegove niske modove vrijedi isti dokaz. Za W_high* Lerayjev posmični rad F(m*) pri |ξ|>K*, ostatak W_full−W_high*=W_m+W_low; alternativno za W_near,high* ostatak je W_m+W_far+W_near,low. U oba slučaja
    A_rem(t0,T)=∫_{t0}^T |W_full−W_reduced|²/(2D) dt
               ≤ C R(0)∫_0^{q(t0)} w(z)dz < ∞.
C ovisi o fiksnim referencama, E0,ν,Y0 i prethodnim valjanim normnim konstantama, ne o rezovima nakon izbora w. Nula pri D=0; dimenzija A_rem L⁸/T⁴, nije kinetička disipacija.

Eksplicitni gotovo kritični izbor w(q)=1+1/[q(1+log(1/q))²]≥1, w→∞. Iz z=log(1/q) slijedi ∫_0^{q0} w(q)dq=q0+1/[1+log(1/q0)]. Stoga A_rem(t0,T)≤C R(0){q0+1/[1+log(1/q0)]}→0. Za disjunktne rekordne intervale I_n⊂[t0,T), B_n(W)=(∫_I W)_+²/(2∫_I D), ista pozitivno-dio/Cauchy lema daje
    Σ |√B_n(W_full)−√B_n(W_reduced)|² ≤ A_rem(t0,T).
Ponderirana konačnost (1/(n+1)) ekvivalentna je kao prije; sada se uklonjivi dualni rep približava nuli uz rastuće dodatne faktore amplitude i frekvencije i manji prostorni doseg. Pod hipotetskim slomom i prihvaćenim prethodnim nužnim harmonijskim kriterijem, divergencija mora preživjeti svaki ovako dopušteni terminalni rez. Ne slijedi monotoni pad potpisanog ostatka, niti uniformna kontrola njega samog. w=1/q ima divergentan integral u ovom dokazu; nije opravdano zamijeniti ga proizvoljno bržim faktorom. Ovo je jača redukcija istog P0, nije univerzalna regularnost.

### Ponderirani saldo preklapajućih BAND-CLOCK17 pojaseva

U fizičkom R³ fiksiraj referentnu frekvenciju K_ref>0, K_j=K_ref 2^j, M_j=K_ref 2^(j/2), j≥1. D_j=sup preko dopuštenih vremenskih prozora ν∫∫_{M_j≤|ξ|<K_j}|ξ|²|û|². Svaki je ≤ integral po cijelom vremenu u tom pojasu. Za a=log₂(|ξ|/K_ref) uvjet članstva je a<j≤2a. Ako je skup neprazan, n=floor(a)+1≥1; j≤2n−1, najviše n članova, svaki 1/j≤1/n. Zato Σ_{j≥1} 1_[M_j,K_j)(|ξ|)/j≤1. Tonelli daje
    Σ_{j≥J} D_j/j ≤ ν∫_0^T ∫_{|ξ|≥K_ref 2^(J/2)} |ξ|²|û|² dξdt →0,
    Σ_{j≥1} X_j/(jK_j)≤E0/ν², X_j=K_j D_j/ν².
Vrijedi i za preklapajuće vremenske prozore; NE zbrajaju se gole ugniježđene pojasne disipacije. U R³ X_j je bezdimenzijski; T³ sredine imaju drukčiju normalizaciju. Ova ograda ne daje X_j→0 ni uniformnu kritičnu kontrolu; scalar X_j=2 ima geometrijski sumabilnu stvarnu cijenu 2ν²/K_j i zadovoljava tu vrstu budžeta uz dovoljno početne energije. Nije PDE protuprimjer. Za nesumabilnu cijenu i dalje treba pun potpisani operator.

### Neovisni replay i kontrolna točka

Lokalno izvršene 20.000 racionalnih kontrola (10.000 y za majorante, 10.000 racionalnih a za ponderirano preklapanje, seed 15122026), nula povreda; egzaktne racionalne jednakosti eksponenata; sedam neovisnih skalarnih kvadratura primitiva w, maksimalna apsolutna razlika 2.220446049250313e−16, ne intervalni certifikat. Lokalni kod DRNAS_terminal_clock_audit.py SHA256 db4b5c03a99cfdeb7e28b6792ddfa41f1ffac0a5f64a0d7fb49426fca2f4e5cd, JSON 2f509f4ba777ee0c383529a0927e56f1b8effc7c402977d20a65f0d9f15a87b7.

BAND-CLOCK17 run 49599102959 (head 6063b21a733b369e1b3b13c4f8d57a0cbeea848e) 4/4 SUCCESS. Svih 4 ZIP preuzeto, SHA256 prema listing-u i CRC verificirani: 16909311162 (96,240) 2de857b1f5bdcf6330da52be81a02d1c738f8450812afc4afac81ff214b59873; 16907614703 (96,480) 832eb28a33ab28cfc33cd4598a40e6db3d614497f1480445d6e4869da4f97a28; 16909653837 (128,240) e759779204a7e0e2243dffd6d3ff01bf1b008a9caf6a63915f0ab489cf19222b; 16912255924 (128,480) 5e3685860eafb6de3fec188f992e701edd66c3503a7f7b3f2c7a57b14fdc9102. Sadrže dijagnostički NPZ, ne puna polja. 2166 čvorova, 20 maksimalnih uzorkovanih prozora, 10 punih viskoznih, 20 bez kontinuumske certifikacije. Maksimum piecewise-linear integrala može se tražiti na t_i i t_i−h; neovisni replay svih 20 identičan izlazu, max fizički rezidual prozora 8.37664e−11, max saldo svih čvorova 1.23218e−10, 0/20 aritmetičkih povreda pri toleranciji 1e−8. To ne certificira subkoračnu dinamiku.

Na 96³/128³ pri Re240 gubitak E 15.5092%/15.4880%, Ymax/Y0 1.03382/1.03208; pri Re480 9.28246%/9.27605%, Ymax/Y0 1.41770/1.41461. ν=.015, isto trajanje po Re (T=.2777778 ili .1388889, ne miješati trajanje s DYADIC). Na 128³ Re480 K24, puni prozor [0.023148148148148168,0.1388888888888889], neto J=.06235898418182644, D=.025973472690756557, Δstorage=.03638551151762609, rezidual 2.65562e−11. Pozitivni i povratni neto KORACI .06235898418 i 0, ne isključuje subkoračni povrat. Normalizirana ekspozicija 2770.50375368 (96³ 2805.74573533); inicijalni E razlikuju se ~0.94% među mrežama, dt nije zasebno rafiniran. Pojasevi preklapajući, ne zbrajati. Nema Y udvostručenja na ovim putanjama; nema novih RAW08 q-prozora testiranih, pa ne tvrditi nula RAW08 kršenja. Kanonski prethodni disjunktni ledger 643 stanja / 7301 uzorkovani prozor / 27 skoro praznih / 0 kontinuumskih certifikata ostaje, ne udvostručavati.

PR #433 run 49502512752 oba SUCCESS, otvoren PR head 9a2d6a5ab18d5c9204b5b0de0f9d4e6f72f23e4f. Izlazni ZIP 16861630328 (72³) 07adf201c4092ea7ea82fb737f610bcf57e610179b3a1d29384f60355d46c95a i 16861370897 (60³) 1c381d3d3bf50be4bbbefb15e876c7fae7430f85c9c2bd63d2d8a11a07fec793 sada stvarno preuzeti, SHA/CRC potvrđeni. Iz b=(P−νX)/Y², X′=2C−2νW, Y′=2(P−νX) slijedi b′=(P′−2νC+2ν²W)/Y²−4(P−νX)²/Y³, uključujući +2ν²W/Y², tlak, geometriju, viskoznost i zasebni Galerkinov rezidual. Aritmetički neovisno zbrojeno svih 7 potpisanih dijelova u 4 prozora: max defekt 4.16334e−17, max endpoint razlika 1.47082e−7. Na 72³ drugi ΔE=.011101231246144816, b′ neto −.0692352425468317, pozitivni viskozni_X=.0015178507750593176. Instant projekcijski ostatak .005472725648262872 (60³ .016539599454543613); ne sakrivati. Ovo je audit spremljenih integrala, ne ponovni izračun polja. Lokalni DRNAS_band_clock17_replay.py SHA256 98644ad0801c214cc1d5007191df68fabfa89983ad57d0df5157279e0ca93d58, JSON 4a34f02ea8cab061277f746e15d5edb21b2a5f45021619dbe1bf622f9c2614c7.

Konkurentni LOCAL-POWER18 run 49607265330, 1/4 SUCCESS, 3 aktivna pri provjeri; 96³ Re240 lokalni peak-quad rezidual .06536906 i mean balance residual 2.55109e−7, ne proglašavati dovršenim. Ne duplicirati. Pregledani oba izvora 2.6 u Library (odabrani isječci: mapa i energija, multipoli, vremenski odziv, prethodna ograničenja), 6.35R PDF roditelj, HARMONIC-COST07, GLOBAL_SYNTHESIS, DOCUMENTS, RAW08/#416, EXIT63_PENDING, 12 otvorenih PR-ova, 10 recentnih commitova, šest izlaznih artefakata. Puni EXIT 2.03/2.22 certifikati i plan 11.12 nisu pronađeni; povijesna revizija nije iscrpna. Nema izravne native Actions dispatch radnje niti potvrde novog izvršenja svih CORE/MATH/NHC modula. Nema nove DNS ni kontinuumskog certifikata.

PDF 6.36R lokalno 1345 str., 512 oznaka, 17 priloga, očuvano svih 1342 roditeljskih tekstova, 5 rastera, 511 oznaka i 16 priloga; tri nove stranice vizualno pregledane. PDF SHA256 0f01fc1a11a3ddebc7c1890e42a1db894b9ff3a7a2e0c18bef04666e7f8967b7; dopuna ebdf2713aa865d0210e2b8025ca9b27667687dae4cc8d171fbdebd6516407584; reprodukcijski ZIP 51a9b5763558166e408643d27dd28d5a847f32a76d1a09bf7867008d484134dd, CRC i 10 SHA. Binarni upload nije izvršen. P0 ostaje dokazati konačan preostali potpisani harmonijski rad ili nesumabilnu stvarnu cijenu na istoj proizvoljnoj R³ putanji. Global R³ OPEN.


## 15.12.2026. · 6.37R RECHARGE-CLOSURE10 — efektivni volumen kao izravna rekordna cijena

EGZAKTNO: oštri amplitudni rez četvrtog momenta, uvjetna donja cijena rekordnog bloka, potpisana logaritamska bilanca volumena. UVJETNO: nastavak H¹ pri dokazanoj gustoći dovoljnih volumena. NUMERIČKI: autentificirani replay LOCAL-POWER18 i dva završena VOLUME-BALANCE19 izlaza. Global R³ OPEN. Isti P0, bez nove kampanje. Roditelj 6.36R (355b7ddcbcf1b6c646e3b872c461b6087e14d5f9), main pri pregledu 45db9a5b23e0a728845ab0369fbebf7714299b4d, konkurentni 19/20 workflowi sačuvani. Vezano uz korisnikov raniji V_eff i već poznati Prodi–Serrin L⁸_t L⁴_x kriterij; ne tvrdi se bibliografska novost.

### Most od volumena do nesumabilne cijene
Na glatkom opadajućem neforsiranom nestlačivom R³ NS prefiksu, ν>0, E=||u||₂²/2, Y=||curl u||₂²>0, X=||Δu||₂², P=∫ω·Sω, F=P−νX, b=F/Y². Neka e=|u|²/2, Q=∫e²=||u||₄⁴/4, V=E²/Q. V je participacijski volumen (nije materijalni volumen ni nosač). Koristi H=max Y, r=log(H/Y₀), τ(r)=prvo dosezanje, rekordni dio dr=2bY dt i b>0 gotovo svugdje po dosegnutoj razini.

Za M>0, s=|u|, h=(1−M/s)₊u, w=u−h, nula pri s=0. Iz oštrog skalarnog identiteta 27 x⁴−256(x−1)³=(x−4)²(27x²−40x+16), x≥1, slijedi (s−M)₊³≤27 s⁴/(256M), jednakost s=4M. Kvadratni faktor ima negativnu diskriminantu −128. Za valjanu homogenu R³ Soboljevljevu konstantu C_S s ||ω||₆≤C_S sqrt(X), rotacijski oblik NS daje P=<−Δu,u×ω>. Dva doprinosa P_l=<−Δu,w×ω> i P_h=<−Δu,h×ω> zadovoljavaju P_l≤M sqrt(YX), P_h≤C_S||h||₃ X. Zato za bilo koji 0<η<1 odabir M=(27/64) C_S³ Q/(η³ν³) daje P_h≤ην X. Dovršavanje kvadrata s x=sqrt(X) daje
    F≤M sqrt(YX)−(1−η)νX≤M²Y/[4(1−η)ν].
Optimiziranjem η⁶(1−η), maksimum pri η=6/7, slijedi
    b≤ C_* Q²/(ν⁷Y)= C_* E⁴/(ν⁷ V²Y), C_*=(823543/1048576) C_S⁶.
Konstanta je optimalna za ovaj lanac nejednakosti, ne nužno za NS. Ne treba derivirati M(t). Na nultom rješenju nastavak je trivijalan. Dimenzije R³: Q=L⁷/T⁴, V=L³, Y=L³/T², b=T/L³, ν⁸Y/Q²=L⁵/T².

Za dosegnuti blok [L,2L], stvarni gubitak D[L,2L]=E(τ(L))−E(τ(2L)) uključuje i nerecordne dijelove te
    D[L,2L]≥ν/2 ∫_L^(2L) dr/b(τ(r))
             ≥ν⁸/(2C_*) ∫_L^(2L) V(τ(r))²Y(τ(r))/E(τ(r))⁴ dr.
Ovo je izravna donja cijena iz polja, ne novi nezavisni trošak. Dovoljno je dokazati za neku konstantu A>0 odgovarajućih dimenzija da je skup U_A={r:(1+r)V²Y/E⁴≥A} pozitivne relativne gustoće na neograničenom nizu dosegnutih blokova [L,2L]. Na njemu D≥ν⁸ A |U_A∩[L,2L]|/[2C_*(1+2L)]. Pri hipotetskom konačnom H¹ slomu τ(L)→T, D→0, pa je za svaki fiksni A relativna gustoća U_A nužno →0. Nije potrebno da V uvijek raste. Posebno je dovoljan V≥a E²/sqrt(Y(1+r)) na pozitivnom udjelu velikih rekordnih razina. Alternativno iz r'≤2 C_* Q²/ν⁷ slijedi poznati L⁸_t L⁴_x tip dovoljnog uvjeta ∫Q² dt<∞. Ne uvodi se taj jači vremenski uvjet kao neovisna obveza.

### Potpisana dinamika volumena i negativna kontrola
Iz e_t+u·∇e=−u·∇p+νΔe−ν|∇u|² i div u=0:
    Q'=2∫p u·∇e−2ν∫|∇e|²−2ν∫ e|∇u|²,
    (log V)'=−2∫p u·∇e/Q +2ν∫|∇e|²/Q
                   +2ν(∫e|∇u|²/Q−Y/E).
Transport se poništava egzaktno, tlak ima oba predznaka, selektivna disipacija također nije uvijek pozitivna. Puni rad tlaka na ukupnom E je nula; utjecaj na Q i V može biti nenulti. Promjena u→−u pri istom trenutnom polju ostavlja E,Q,Y,viskozne članove i kanonski p nepromijenjene, mijenja predznak tlačnog člana. To nije vremensko poništavanje NS ni protuprimjer za regularnost. Skaliranje u_λ=λu(λx) daje E_λ=E/λ, Y_λ=λY, Q_λ=λQ, V_λ=V/λ³, Q_λ²/Y_λ=λQ²/Y. Zato se ne može iz E≤E₀ i trenutnog Y samog izvesti univerzalni logaritamski bound Q²/Y≤C(E₀,Y_ref)(1+log(Y/Y_ref)) kroz sva stanja; potreban je podatak o stvarnoj vremenskoj putanji. Ni ova familija nije singularna NS putanja.

### Neovisni replay i kontrolna točka
40.000 egzaktnih Fraction kontrola (10.000 za rez, 10.000 dovršavanje kvadrata, 10.000 optimizacija η, 10.000 pretvorba Q/V), seed 15122026, nula povreda; analitički faktorizirani polinom i optimum, nije PDE test. Lokalni DRNAS_volume_record_audit.py SHA256 17bb97f19b2ada0ea567e826c1f4ce23d7a3468f6b6c73ee549a5ca2cb124f9b, JSON dc3c7e17604b11168359d5aafda83a8b68ef63827635db96b4ccff129f258393.

LOCAL-POWER18 [49607265330](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49607265330) 4/4 SUCCESS, četiri stvarno preuzeta ZIP-a SHA i CRC potvrđeni: 16918021246=97ecd18d6fc79c9208200daff558940edd0da1e8ea5b88cebe42024d879bac63, 16914478284=f9b2d633d144ded99d4903dcdae3a1ac4ce9d0d8be91480eb0e63159a2556f15, 16912228133=b4604b1a3d8a492d796d6bdf5e0bef506a46cb9da00c02396c9905bfc1800fd9, 16912059609=30a15ec7738603ac2b5302714952fe4875c739e5826208847707f4af9eb77522. 196 čvorova, 12 integriranih lokalnih kubnih bilanci, max aritmetički defekt 1.34481e−14, max srednji globalni rezidual 5.73162e−7, max lokalni kvadraturni rezidual .26487918; 0/12 iznad 1e−10 za rekonstrukciju uključujući prijavljeni rezidual, ne 0 fizikalnih reziduala. 192 uzorkovana prijelaza V bez pada, ne kontinuumski certifikat. V(T)/V(0) na 96³/128³ pri Re240=1.58204/1.57918; pri Re480=1.53748/1.53513. Na 128³ Re480 najdisipativnija mala fiksna kocka stranice .3436117: E gustoća 23.1464033→18.1261602, advekcija +43.2520939, tlak −39.5697019, viskozni transport −.8488929, disipacija 7.5291609, Galerkinov rad −.3223009, kvadraturni rezidual −.00228036. To su lokalne prostorne sredine po jedinici gustoće, ne globalni E niti SI bez kalibracije. Globalni E loss .0521649604, Ymax/Y0=1.4146094; nema udvostručenja. Kocke nisu istih stranica na obje mreže, dt nije odvojeno rafiniran. Ne zbrajati preklopljene lokalne volumene.

VOLUME-BALANCE19 [49616908047](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49616908047) 2/4 SUCCESS na 96³, 128³ aktivni pri provjeri. ZIP 16917653422=e48ed27100bc7f4b9d855b5ad42da96e499da77c45dd4b53c6b7c239d948b248, 16916268066=37925941d3b00210336a6acd3046feba65952d4ebdba4f78e61fc1594fc0601b, SHA i CRC verificirani. 194 čvora; neovisna trapezna rekonstrukcija svih 7 kanala max 1.66534e−16; max log-balance error 1.60821e−5, promjena kvadrature 48→96 intervala 4.85272e−5 (ne dt konvergencija), max trenutni identitetski defekt 2.66454e−15. Za Re480 log(V_T/V_0)=.43014524, integrirani tlak +.36357434, difuzija +.09544019, selektivna disipacija −.03039497, numeričke korekcije +.00150960. V=4.9336011→7.5853170 u periodičkoj kocki stranice 2π. Svih 194 uzorkovana tlačna člana pozitivna; PRESSURE-REVERSAL20 testira obrat, 4 aktivna [49620731333](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49620731333), ne duplicirati. Dijagnostički Q_mean²/Y_mean pada 12.59565→2.54555 pri Re480; ne prenositi R³ konstantu na prostorne sredine. Ako se V iz fizičkih integrala izračunava iz sredina, množi se volumenom domene. Isti početni obitelj/putanje kao LOCAL18, ne šest neovisnih fizičkih eksperimenata. Lokalni DRNAS_volume_record_replay.py SHA256 99856fa22fd30a6f6b1b92b6453b1754c6b27d2d1090086494a0098ededac659, JSON 8edf5f0494865d4358bf81a6586522f1f03383c4e4898cdde8bbe9c7ce147216. Nema sirovih polja u novim ZIP-ovima, nema novih RAW08 q-prozora; 12 lokalnih i 2 volumenska integrirana izvještaja bez kontinuumske certifikacije. Kanonski disjunktni ledger 643 stanja / 7301 uzorkovani prozor / 27 skoro praznih / 0 kontinuumskih certifikata ostaje, ne dvostruko računati.

PR433 ponovno iz 6.36R ZIP-a s verificiranim unutarnjim SHA i CRC, četiri prozora: max defekt zbroja 7 članova 4.16334e−17, endpoint 1.47082e−7; uključeno +2ν²W/Y², drugi prozor 72³ ΔE=.01110123125, neto b′ −.06923524255, pozitivni viskozni_X .001517850775, instant projekcijski ostatak .00547272565. Prvi ΔE=.00682797189. Nema nove evolucije. Pregledani oba izvora 2.6 u Library (naslovni izvadci), HARMONIC-COST07, GLOBAL_SYNTHESIS, DOCUMENTS, checkpoint, #416, EXIT63_PENDING, 204 workflow unosa, 20 najnovijih runova, 15 otvorenih PR-ova, raniji razgovori 9.12. o participacijskom volumenu i 15.12. o Prodi–Serrin mostu. Stari 2.03/2.22 certifikati i plan 11.12 nisu pronađeni. Nema izravne native dispatch radnje niti potvrde novog izvršenja svih CORE/MATH/NHC modula. Nema nove DNS ili neovisnog kontinuumskog certifikata.

GLOBAL SYNTHESIS: minimalna jezgra (1) E′=−νY, (2) Y′=2(P−νX), (3) rekordni sat D≥ν/2∫dr/b, (4) kubični odrezani test i ekvivalentni visoki posmični rad, (5) otvorena vremenska gornja ograda ili nesumabilna cijena. Geometrijski/kutni tlak, posmični rad i terminalni rez su redukcije (4), ne dodatne premise. Novi V-most je alternativna dovoljna kontrola (3), a ne nova kampanja ni obavezna nezavisna lema. RAW08, H12, FT31-I i puni EXIT mogu biti pomoćni/posebni ciljevi; ne pretvarati ih u dokazane opće implikacije. Odluka: koristiti potpisani log-volumen i Q²/Y na istim rekordnim putanjama da se pokuša dokazati dovoljna gustoća U_A; ne forsirati monotoni V. P0 i global R³ OPEN.


## 15.12.2026. · 6.38R — potpisani logaritamski pritisak na rekordni blok i egzaktna negativna kontrola

EGZAKTNO: Jensen/Fubini kompozicija 6.37R na istoj putanji, egzaktna periodička negativna kontrola s neplanarnom perturbacijom. UVJETNO: nastavak H¹ pri dokazanoj blokovskoj ogradi. NUMERIČKI: autentificirani replay šest novih izlaza, ne nova evolucija ni R³ certifikat. Global R³ OPEN. Isti P0; nema nove kampanje. Roditelj 6.37R. Pri provjeri novi konkurentni commitovi f1abf8592533f4976e51d40ddcb05e552b173e47 (PRESSURE-EXCESS20) i 1f7b290a4655ac025bb5f497599fe215b413a9bc (ARBITRARY-REVERSAL21); ne prepisivati ni duplicirati.

### Jedna blokovska meta za stvarni potpisani rad
Na glatkom opadajućem neforsiranom R³ NS prefiksu, ν>0, u0 nenula, Y0,Q0>0, definiraj Q=∫e², e=|u|²/2, H=max_{s≤t}Y(s), r(t)=log(H/Y0), τ(r)=prvo dosezanje. A(t)=log(Q(t)/Q0), α(t)=A′=2(P_q−νG−νW_q)/Q, P_q=∫p u·∇e, G=∫|∇e|², W_q=∫e|∇u|². Svi članovi α imaju dimenziju 1/vrijeme; A i r su bezdimenzijski. Q>0 na netrivijalnom glatkom prefiksu. Za dosegnuti blok [L,2L], L>0, D(L)=E(τ(L))−E(τ(2L)), c0=ν⁸Y0/(2 C_* Q0²)>0 s dimenzijom E, C_*=(823543/1048576) C_S⁶ iz 6.37R. Neovisno izračunata optimizacija: (27/64)²/[4(6/7)^6(1/7)]=823543/1048576. Ranija rekordna ograda daje
    D(L) ≥ c0 ∫_L^{2L} exp(r−2A(τ(r))) dr.
Definiraj Abar_L=(1/L)∫_L^{2L} A(τ(r)) dr. Jensenova nejednakost za eksponencijalnu funkciju daje
    D(L) ≥ c0 L exp(3L/2−2 Abar_L).
Dakle dovoljno je da Abar_L ≤ 3L/4 + (1/2)log L + C na neograničenom nizu dosegnutih L, uz isto konačno C. Hipotetski konačni H¹ slom zahtijeva D(L)→0 pa nužno
    Abar_L − 3L/4 − (1/2)log L ≥ (1/2)log(c0/D(L)) → +∞.
Ne zahtijeva se monotoni V, monotoni Q ili kontrola svake rekordne razine; to je agregatni dovoljan kriterij, nije dokazan apriorno. Ne tvrdi se stroga dominacija nad gustoćom U_A iz 6.37R.

Egzaktna kompozicija s potpisanim vremenskim radom: za t≤τ(2L) neka w_L(t)=max(0,min(1,(2L−r(t))/L)). Fubini na konačnom glatkom prefiksu daje
    Abar_L = ∫_0^{τ(2L)} w_L(t) α(t) dt.
Za fiksni t skup r∈[L,2L] s τ(r)≥t ima mjeru L w_L(t); rubne razine imaju nultu mjeru. Fubini vrijedi i za oba predznaka α jer je α integrabilan na tom prefiksu. Težina automatski uključuje cijelu povijest do bloka i sve privremene padove, bez resetiranja. Pojačana nužnost: potpisana normalizirana tlačna pobuda umanjena za oba viskozna gubitka mora u ovom triangularno ponderiranom integralu nadmašiti kritičnu liniju za neograničenu količinu. Ne zbrajati preklopljene blokove kao neovisni E. Ovo je redukcija istog 6.37R kriterija, ne univerzalna ograda α. Skalarnu prepreku pokazuje A(τ(r))=r/2+(p/2)log(1+r), p>1: exp(r−2A)=(1+r)^(-p) je integrabilan i Abar_L−3L/4−.5log L divergira. Nije NS putanja. Potrebna je nova dinamička informacija o punom operatoru, ne još jedna algebarska suma.

### Strogi protuprimjer pretpostavci monotonog volumena na T³
Neovisno izračunati egzaktni Fourierovi koeficijenti nad Gaussian-racionalnim parovima, bez FFT, na kocki 2π s prostornim sredinama. Polje iz PRESSURE-EXCESS20:
    v=(sin y+(3/5)sin(2x)cos y, sin(2x)−(6/5)cos(2x)sin y,0)
      +(1/10)(sin z,cos z,sin x+cos y).
Divergencija točno 0. U p0=0, −Δp=div((v·∇)v), 24 nenulta tlačna moda. Egzaktni E=147/200, Q=30097/40000, P_q=8013/680000, Y=477/100, G=11963/5000, W_q=13031/5000 za amplitudu 1. Za u0=c v, ν=3/200, α(0)=2[c P_q−ν(G+W_q)]/Q, (log V)'(0)=−2νY/E−α(0). Pri c=8 egzaktno α=655812/12791225>0 i (log V)'=−308326149/1253540050<0 (−.245964338355); c=−8 daje α=−5754588/12791225 i (log V)'=319893051/1253540050>0. To je konkretno 3D glatko solenoidalno početno polje; lokalna glatkoća i kontinuitet jamče strogo smanjivanje V na početnom vremenskom intervalu pri c=8. Nije R³ konačnoenergetsko polje (periodički prosjeci), nije vremenski obrat viskoznog rješenja niti protuprimjer globalnoj regularnosti. Osnovno planarno polje bez perturbacije neovisno daje točno svih šest razlomaka iz CI: 29/40,117041/160000,7911/680000,19/4,18923/8000,8139/3200. Egzaktna aritmetika i 10000 racionalnih AM-GM kontrola (seed 15122026), nula povreda; nisu simulacije. Lokalni DRNAS_record_log_volume_audit.py SHA256 1511f1f9742a8d9442ce9a40415101ccac82215155e3865b651961fadcf1a9df i JSON ffdfc4a32b4d48f6c22b7aea083b1c37e53cc874470971082e9c4683429b1caf. Sada je univerzalna monotonost V odbačena barem na T³; ne koristiti je ni kao nedokazanu R³ premisu.

### Novi autentificirani replay i kontrolna točka
Preuzeti i SHA256/CRC neovisno provjereni ZIP-ovi: VOLUME19 128³ Re240 16920737416=6f3b23a550fbb71d2972db5043da7e1fdba2116ebe5561c39799b7507d235652, Re480 16919776218=77a5514a98de2e68b192451a55f4aa27e06187160e43456652292216464a18ed; REVERSAL20 96³ Re240 16922562688=56402d20b6712a792244f450828e9a96da0644a247b253a8b16ae17e818488c8, Re480 16920743103=4736400737be78f70bb6c7e0fb88ae5dbdda5068c5f6a2d50e2d2df900f55456; EXCESS20 96³ sign+ 16924295378=108d78ea4cd3432bf7d01ebfeb84c8cd40f280d0c33a19e89be079030b125eef, sign− 16922077955=e801a42f91235bc021253222a969b0d62849276faae712354b30b6e6545a28be. Sadrže dijagnostike, ne puna polja. 774 čvora; neovisna trapezna rekonstrukcija 7 kanala max 1.11023e−16, max trenutni identitetski defekt 2.22045e−15, max log V endpoint 1.64871e−5, log Q 1.65481e−5, max energetski rezidual iz uzorkovanog Y 2.67461e−6. Nije intervalni certifikat.
Rekordni blokovi unaprijed fiksirani u replayu L=.01,.1,ln2; 4 dosegnuta po komadno log-linearnom interpolantu, 14 nedosegnutih; max Jensen pozitivni defekt 0, max Fubini 1.38778e−17, max stvarni uzorkovani energetski rezidual bloka 9.52440e−7. VOLUME19 128³ Re480 [r=.1,.2], ΔE=.00895465450, ν∫Ydt=.00895470698, Abar=−.18566780104, integrali exp(r−2A)=.16926421763 i Jensen floor .16842756702. Sve su to periodički prostorni prosjeci; ne primjenjivati R³ konstantu niti interpretirati 4 interpolirana bloka kao rekordne udvostručne certifikate. 0/4 aritmetičkih povreda pri toleranciji 1e−10; 4/4 bez kontinuumskog certifikata, 14 nedosegnutih, ne tvrditi nula RAW08 kršenja jer novi q prozori nisu testirani. Dva L bloka na istoj putanji nisu dva neovisna fizička eksperimenta. Lokalni replay DRNAS_record_log_volume_replay.py SHA256 c2d3ff830ee5d1e325b2ddf1c0a90a3d03623885b1206d847601de420e91f191, JSON 175d798e951117ea080a1ca32347b6cef7f69dca40b40b3e7e266cdcf9f16dab.

VOLUME19 run 49616908047 4/4 SUCCESS: 128³ Re240/480 V(T)/V0=1.579175/1.535127, 128³ Re480 ΔE=.05216496036, Ymax/Y0=1.4146094. REVERSAL20 run 49620731333 2/4 SUCCESS (128³ aktivni): 96³ Re480 Vmin/Vreverse0=.7422863, Qmax/Qreverse0=1.1684157, Vfinal/Vreverse0=.99768446, ΔE=.06640476548. Na 96³ Re240 odgovarajući Vmin=.7796535, Vfinal=1.0036520, ΔE=.02469064683. Smjer u→−u inicira novu putanju. EXCESS20 run 49624882051 2/4 SUCCESS (128³ aktivni): 96³ sign+ V(T)/V0=.68120971, Q(T)/Q0=1.39658007, ΔE=1.15817879, Ymax/Y0=1.01855905; sign− V(T)/V0=1.00499543, Q(T)/Q0≈.94628, ΔE=1.16682583. Re≈1052.8933, isti ν=.015, ne zamijeniti Re240/480. Neovisna egzaktna početna vrijednost za sign+ log V′ slaže se s CI unutar 5e−16. ARBITRARY-REVERSAL21 run 49631699348 pri inventaru 3/30 SUCCESS (TG64 Re240/480/960), 6 aktivnih, 21 queued; samo logovi, bez nove neovisne analize cijelog panela. Ne duplicirati. Odvojene evolucijske dt provjere nedostaju; nema novih raw polja.

PR433 ponovno provjereni lokalni ZIP-ovi iz 6.36R (hash i CRC prema 6.36R), 4 prozora, max defekt zbroja 4.16334e−17, endpoint 1.47082e−7; drugi na 72³ ΔE=.01110123125, b′ neto −.06923524255, pozitivni +2ν²W/Y²=.001517850775, max instant projekcijski ostatak .00547272565 (60³ .01653959945). Formula b′=(P′−2νC+2ν²W)/Y²−4(P−νX)²/Y³, potpisani Hessian i geometrija, normalizacija, projekcija nisu izostavljeni; samo audit arhivskih integrala. Prethodni RAW08 ledger 643 stanja / 7301 prozor / 27 skoro praznih / 0 kontinuumskih certifikata ostaje, ne udvostručavati.

GLOBAL SYNTHESIS: 6.37R V-most sada ima alternativnu blokovsku formulaciju kroz jedan potpisani normalizirani log Q, s težinom koja obuhvaća svu stvarnu povijest. Monotona ekspanzija efektivnog volumena NIJE nužna i egzaktno je opovrgnuta za periodičku 3D putanju na početnom intervalu. R³ opća vremenska ograda ostaje otvorena; prioritet pokušati dokazati ograničenje ponderiranog potpisanog tlačnog viška ili postojeći visokofrekvencijski budžet. Oba izvora 2.6 u Library naslovno i sadržajni isječci ponovno nađeni, plan 11.12 i puni EXIT 2.03/2.22 nisu nađeni ciljanim pretraživanjem; pregledani EXIT63_PENDING, 12 otvorenih PR-ova, 10 recentnih commitova, dva nova workflowa i pet relevantnih runova. Nema izravne native dispatch radnje niti potvrde novog izvršenja svih CORE/MATH/NHC. Nema nove DNS pokrenute iz ovog ciklusa, ne ponavljati aktivne kampanje. Vanjski kontekst: CMI https://www.claymath.org/news/navier-stokes-announcement/ (11.9.2026.) opisuje prijavljeni slom kao predmet evaluacije; globalni neforsirani DRNAS dokaz nije ustanovljen. Nije tvrdnja bibliografske novosti. Global R³ OPEN.


## 15.12.2026. · 6.39R — egzaktna R³ negativna kontrola volumena i četvrtog momenta

EGZAKTNO: lokalizacija glatkog periodičkog negativnog primjera u Schwartz solenoidalni početni podatak na R³, uz kontrolu ne-lokalnog gradijenta tlaka. ODBAČENO: univerzalna monotonost V i Q čak na R³. UVJETNI kriteriji 6.37R/6.38R ostaju. NUMERIČKI: trenutna FFT kvadratura lokaliziranog polja i audit postojećih CI logova; nema nove DNS ni intervalnog certifikata. Global R³ OPEN. Isti P0; ne nova kampanja. Roditelj 6.38R, konkurentni e0c7ece7e8aeb4c53b2775b29e4dfea7fd363b98 (DIRECT-CONCENTRATION22) sačuvan.

### Teorem negativne kontrole (nef. NS, fizički R³)

Neka v bude periodičko neplanarno polje iz 6.38R:
    v=(sin y+(3/5)sin(2x)cos y, sin(2x)−(6/5)cos(2x)sin y,0)
      +(1/10)(sin z,cos z,sin x+cos y).
Vektorski potencijal a=( (sin z−sin y)/10, (cos z−cos x)/10,
                         −cos y+(1/2)cos(2x)+(3/5)sin(2x)sin y).
Izravno curl a=v. Za R>0, c>0 uzmi χ_R(x)=exp(−|x|²/(2R²)), u_R=c curl(χ_R a). To je točno solenoidalno Schwartz polje (ne tvrdi se da je samo χ_R v nestlačivo). R, valni brojevi i amplitude izraženi su u fiksnim referentnim jedinicama; neovisno o R. Neka e=|u|²/2, E=∫e, Q=∫e², Y=∫|∇u|², G=∫|∇e|², W_q=∫e|∇u|², P_q=∫p u·∇e, V=E²/Q. Za periodičke v koristimo sredine E_v,Q_v,Y_v,G_v,W_v,P_v. Egzaktni Fourierov audit iz 6.38R ponovno izvršen: E_v=147/200, Q_v=30097/40000, P_v=8013/680000, Y_v=477/100, G_v=11963/5000, W_v=13031/5000.

Neka I_j=∫_{R³}exp(−j|y|²/2)dy=(2π/j)^{3/2}. Pri R→∞, za svako konačno p≥1, ||u_R−cχ_R v||_p=O(R^{3/p−1}); ista procjena za ∇u_R−cχ_R∇v. Slijedi iz formule curl produkta, ograničenih trigonometrijskih polinoma a,v i skaliranja derivacija Gaussa. Za konačne trigonometrijske polinome f, R^{-3}∫χ_R^j f→I_j <f>_{T³} po Riemann–Lebesgueovoj lemi na svakom nenultom modu. Hölder i prethodne procjene daju
    R^{-3}(E_R,Y_R)→c² I_2(E_v,Y_v),
    R^{-3}(Q_R,G_R,W_R)→c⁴ I_4(Q_v,G_v,W_v).
Ovdje W_R označava W_q, ne višu viskoznu normu iz b′.

Tlak zahtijeva poseban dokaz jer se ne smije lokalno preuzeti periodički tlak. Neka T= u⊗u, M(D)T=∇p, gdje je M(ξ)T̂=−iξ(ξᵀT̂ξ)/|ξ|², M(0)=0. M je kontinuiran i na nuli te ||M(ξ)||≤|ξ|. Za svaki fiksni periodički mod ℓ i konstantni tenzor C, Plancherel nakon η=R(ξ−ℓ) daje
    R^{-3} || M(D)(χ_R² exp(iℓ·x) C) − χ_R² exp(iℓ·x) M(ℓ)C ||₂²
       = ∫ |(M(ℓ+η/R)−M(ℓ))C|² |Fourier(χ²)(η)|² dη →0.
Koristi se unitarni Fourier i dominirana konvergencija; majoranta za R≥1 je C'(1+|η|²)|Fourier(χ²)|², integrabilna. Vrijedi i za ℓ=0, čime spori tlak od nultog moda ne ostaje kao lažni vodeći doprinos. Konačan zbroj modova v⊗v i ||u_R⊗u_R−c²χ_R² v⊗v||_{H¹}=O(R^{1/2}) daju
    ||∇p_R−c²χ_R²∇p_v||₂=o(R^{3/2}).
Ne procjenjuje se sam tlak u L∞ niti pretpostavlja kompaktan nosač njegove jezgre. Nestlačivost daje P_{q,R}=−∫e_R u_R·∇p_R. Cauchy, ||e_Ru_R||₂=O(R^{3/2}), ||e_Ru_R−c³χ_R³ e_v v||₂=O(R^{1/2}) i ponderirani prosjek zato daju R^{-3}P_{q,R}→c⁵ I_5 P_v. Ovaj korak je pravi R³ analitički prijenos početnog znaka, nije prijenos konačne DNS putanje.

Na početku lokalnog glatkog neforsiranog rješenja s u_R vrijedi egzaktno α_R=(log Q)′=2(P_{q,R}−ν(G_R+W_R))/Q_R, β_R=(log V)′=−2νY_R/E_R−α_R. Dakle
    α_R→α∞=2[c(4/5)^{3/2}P_v−ν(G_v+W_v)]/Q_v,
    β_R→−2νY_v/E_v−α∞.
Pri ν=3/200, c=16, kako (4/5)^{3/2}>(4/5)²=16/25, egzaktna donja ograda α∞>1553268/12791225>0. Brojčano α∞≈.15929051769, β∞≈−.35398439524. Za svaki dovoljno velik konačni R stoga Q′(0)>0 i V′(0)<0. Lokalna glatkoća i kontinuitet jamče oba znaka na nekom početnom vremenskom intervalu. Nije određen efektivni rigorozni R0 ni duljina tog intervala. Za bilo koji ν>0 uz c=16ν/(3/200) oba predznaka ostaju. NS skaliranje u_λ(x,t)=λu(λx,λ²t) ostavlja ν, smanjuje E0 kao λ^{-1}, a množi početne logaritamske stope s λ². Zato čak proizvoljno mali pozitivni E0 ne jamči monotoni V ili Q niti uniformnu trenutnu ogradu njihovih logaritamskih stopa koja ovisi samo o gornjoj granici E0 i ν. Ovo mijenja početne podatke, ne opovrgava procjenu o cijeloj povijesti jednog fiksnog u0. Nije singularnost ni protuprimjer globalnoj regularnosti. Dimenzije fizičkog E=L⁵/T², Q=L⁷/T⁴, V=L³, α,β=1/T. Nije tvrdnja bibliografske novosti.

### Numerička negativna kontrola i stanje kampanja

Ponovno pokrenut lokalni egzaktni Fourierov audit iz 6.38R (10000 AM-GM kontrola, nula povreda, ne PDE test), zatim nova FFT dijagnostika početnog u_R na velikoj kocki stranice 12R, fizički integrali, c=8, ν=.015, R=1/2/4/8/12, ukupno 7 kvadratura (64³,96³,128³,160³,192³). Prva implementacija dala je NaN jer je uz nuliranje Nyquist derivacija trebalo zaštititi sve nulte nazivnike; odbačena, popravljeno k²[k²=0]=1, svi rezultati konačni. Nema vremenske evolucije, intervalne greške ili rigorozne kontrole periodizacije tlaka. Na R=8 N160/192 log V′=−.12777475908/−.12780552340, razlika 3.07643e−5; R=4 N128/160 razlika 5.55e−17, ne dokaz točnosti. Na R=12 N192 za c=8 log V′=−.16323575061, log Q′=−.03265656220; iz egzaktne homogenosti članova pri udvostručenju c, isti uzorak daje c=16 log Q′=.13438858491 i log V′=−.33028089772. Max RMS div 2.02379e−8 (FFT rub i kvadratura, ne analitička divergencija). Analitički zaključak temelji se na gornjem limesu, ne na ovoj aproksimaciji. Kod DRNAS_R3_localized_volume.py SHA256 3f3de15139631d51b1e28b78c7af7d0e39edf0501f568d78883ff07739657fd9, JSON e193110770d94557aa1fbfbee18543d52ed09bea2815faf1cd0ae07a6f70507d; ovisnost DRNAS_record_log_volume_audit.py SHA256 1511f1f9742a8d9442ce9a40415101ccac82215155e3865b651961fadcf1a9df. Kod i JSON lokalni.

[ARBITRARY-REVERSAL21](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49631699348) 18/30 SUCCESS, 6 in progress, 6 queued pri pregledu. Pročitani svi 18 završni logovi (21 sign-sažetak; predznačni parovi i mreže nisu neovisni fizički ulazi). Najmanji uzorkovani V/V_start=.8267601639 (TG64 Re480), 18/21 sažetaka s Vmin<1, 3/21 bez pada; max |log balance error|=1.84032e−6. ABC64 Re960 sign+ Y_final/Y_start=2.4665885314, E_start−E_final=2.03984673293, Vmin/V_start=.99673360775; to je ukupni saldo evolucije, ne izdvojeni trošak prvog udvostručenja. 21/21 bez kontinuumske certifikacije. Nema neovisnog download-a novih ZIP-ova ni potpunih polja. [REVERSAL20](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49620731333) 3/4 SUCCESS pri pregledu; [EXCESS20](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49624882051) 3/4 SUCCESS, 128³ sign+ CANCELLED; ne automatski ponavljati. [DIRECT-CONCENTRATION22](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49644826740) 3/21 SUCCESS, 4 aktivna, 14 queued pri drugom pregledu. Postojeći posao, ne pokrenut ovim ciklusom; ne duplicirati.

PR #433 ostaje otvoren, run 49502512752 2/2 SUCCESS. Ponovno pročitani lokalni stari 60/72 ZIP-ovi iz 6.36R, CRC valjan; 72³ prvi i drugi ΔE=.006827971889901/.011101231246145. U drugom prozoru potpisani članovi b′ redom istezanje .06546543105, tlak .00033409717, produkcijska viskoznost −.00703825512, nonlinear_X −.01448361951, viscous_X_recovery +.00151785078, normalizacija −.11500191355, projekcija −.00002883336. Zbroj −.06923524255, endpoint −.06923509547; razlika 1.47082e−7. Max trenutni identitetski defekt 1.11e−16; max instant projekcijski ostatak .00547272565 (60³ .01653959945). Nema novog kontinuumskog rekorda; raniji disjunktni ledger 643 stanja / 7301 uzorkovani prozor / 27 skoro praznih / 0 kontinuumskih certifikata ostaje, RAW08 nije testiran na novim q-prozorima.

GLOBAL SYNTHESIS: 6.37R/6.38R dovoljno je kontrolirati kumulativni potpisani log Q na velikim rekordnim blokovima. Sada je univerzalna trenutna monotonost V i nerast Q odbačena i na konačnoenergetskom neforsiranom R³ (ne samo T³), pa takva pretpostavka nije dopuštena. Ne dodaje se nova neovisna lema globalnom dokazu; prioritet ostaje dokazati povijesnu blokovsku ogradu Abar_L≤3L/4+.5 log L+C ili ekvivalentni visoki potpisani budžet. Pregledani oba izvorna 2.6 naslovna izvatka iz Library, EXIT63_PENDING, #416, 20 otvorenih PR-ova, 10 recentnih commitova, šest relevantnih runova. Plan 11.12 i puni EXIT 2.03/2.22 certifikati nisu pronađeni. Nema izravne native Actions dispatch radnje niti potvrde novog izvršenja svih CORE/MATH/NHC. Nema duplicirane DNS. CMI 4.12.2026: https://www.claymath.org/news/millennium-prize-problems-update/; neovisna evaluacija prijavljenih tvrdnji nije DRNAS dokaz. Global R³ OPEN.


## 15.12.2026. · 6.40R — Potpisani visokofrekvencijski log-Q rad

EGZAKTNO: jednostrana redukcija postojećeg volumenskog kriterija na brzi tenzor i visoke frekvencije, uz zadržavanje viskoznosti. UVJETNO: H¹ nastavak iz blokovske ograde. NUMERIČKI: trenutne T³ kvadrature i autentificirani arhivski Galerkin replay. Global R³ OPEN. Isti P0, ne nova kampanja. Roditelj 6.39R. Konkurentni HEAD d1f9c4c023ed8e9632ac1bc0be2a0385ccb162f0 s EVENT-LEDGER26/UNIFIED25/IMPULSE24/GEOMETRIC23 ne mijenja ovaj izvod. Nema tvrdnje o bibliografskoj novosti.

### Visoki log-Q rad uz integrabilne uklonjive doprinose
Na glatkom opadajućem neforsiranom R³ NS prefiksu 0≤t<T<∞, ν>0, E=∫e, e=|u|²/2, Y=∫|∇u|², Q=∫e², G=∫|∇e|², W=∫e|∇u|², P_q=−∫eu·∇p. Uz nenulti početni podatak Y0,Q0>0, E′=−νY, Q′=2(P_q−νG−νW). Definiraj R_Q=Q+Q0, A=log(R_Q/(2Q0)); Q≤2Q0 exp(A), bez dijeljenja s malim Q. r=log(max Y/Y0), τ(r)=prvo dosezanje.

Odaberi m=m0(1+Y/Y0)^(1/2), K=K0(1+Y/Y0)^(1/4)(1+Q/Q0)^(1/8), m0,K0>0 referentnih dimenzija. F=g(s)u⊗u, s=|u|, g=(1−m/s)_+², F=0 na s=0; T_m=u⊗u−F. Pritisak p_m nastaje od T_m, p_F od F. Amplitudni rez nije Fourierov niti su dijelovi brzine nužno solenoidalni. ||T_m||_F≤2ms, ||F||_1≤2E0. Poissonov operator R_i R_j ima konačnu R³ Calderón–Zygmund konstantu C_R za L⁴ tenzore. ||p_m||₄≤2C_R m||u||₄. Integracijom po dijelovima i Hölderom |P_m|=|∫p_m u·∇e|≤4C_R m√Q√G. Za fiksni 0<θ<1 Young daje |P_m|≤θνG+4C_R²m²Q/(θν).

Neka Φ=eu, P_T Lerayjeva projekcija. Na fiksnom vremenu u·div F=(gs+g′s²)u·∇s, pa ⟨Φ,div F⟩=∫u·∇J(s)=0 s J′=(s²/2)(gs+g′s²), primitiva nula ispod m. Nestlačivost i pad opravdavaju poništenje, ne tvrdi se da je tlak transverzalan. ∇p_F=−(I−P_T)div F, stoga P_F=−⟨Φ,P_T div F⟩. Definiraj P_hi=−⟨Φ,Q_>K P_T div F⟩, P_lo analogno za |ξ|≤K (oštri Fourierov rez). Egzaktno P_q=P_m+P_lo+P_hi.

Unitarni Fourier i simbol norme ≤|ξ| daju ||Q_≤K P_T div F||∞ ≤ (2π)^(-3)·2E0∫_{|ξ|≤K}|ξ|dξ=E0 K⁴/(4π²). Budući da ||Φ||₁≤√(2EQ), |P_lo|/R_Q≤√2 E0^(3/2)K0⁴/(4π²√Q0)·(1+Y/Y0), koristeći K⁴=K0⁴(1+Y/Y0)√(R_Q/Q0). Tako
    A′≤2[P_hi−(1−θ)νG−νW]/R_Q + C_rem(1+Y/Y0),
    C_rem=8C_R²m0²/(θν)+√2 E0^(3/2)K0⁴/(2π²√Q0).
∫₀ᵀ C_rem(1+Y/Y0)dt≤C_rem(T+E0/(νY0))=:C_fin<∞. Ovaj rezultat koristi samo dio radijalne disipacije, ne novu kinetičku energiju. Ne tvrdi se da je puni apsolutni P_m/R_Q integrabilan bez apsorpcije. Dimenzije R³: m=L/T, K=L⁻¹, Q=L⁷/T⁴, G,W=L⁵/T⁴, P_q=L⁷/T⁵, C_rem=1/T, A bezdimenzijski. Nema deriviranja rezova.

### Rekordna blokovska obveza
Za dosegnut blok [L,2L], L>0, w_L(t)=clip((2L−r(t))/L,0,1), B_hi(L)=∫₀^τ(2L) w_L(t)·2[P_hi−(1−θ)νG−νW]/R_Q dt. Fubini (6.38R) daje Abar=(1/L)∫_L^2L A(τ(r))dr≤B_hi(L)+C_fin. Iz 6.37R, D(L)≥c0∫ exp(r−2 log(Q/Q0))dr, c0=ν⁸Y0/(2C_*Q0²), C_*=(823543/1048576)C_S⁶. Jer Q≤2Q0exp A, Jensen daje D(L)≥(c0/4)L exp(3L/2−2 Abar). Stoga
    D(L)≥(c0/4)e^(−2C_fin) L exp(3L/2−2B_hi(L)).
Ako je B_hi(L)≤3L/4+(log L)/2+C na neograničenom nizu dosegnutih L uz isto konačno C(u0,ν,T), slijedi pozitivan donji trošak koji proturječi D(L)→0 pri hipotetskom konačnom H¹ slomu. Nužno bi B_hi(L)−3L/4−.5log L→+∞. Ograda B_hi NIJE dokazana. Ovo je jednostrana dovoljna redukcija volumenskog puta, nije ekvivalencija s log Q (Young može izgubiti poništavanje) ni nova neovisna obveza uz kubični put 6.35R. Zadržava se potpis i preostala disipacija. Monotonost V nije pretpostavljena; 6.39R je opovrgava.

### Provjera i kontrolna točka
Lokalni DRNAS_logQ_high_work_audit.py SHA256 7c2a08b8d267858ae4bff465eea666c8e693f70f36a3719b0ba8e179e75ddc9b, JSON 9cdb07037fcd3f60de29e7f209a13c02a5ea3d8bd91e28f6c9f5f1ba3759e3ed. 10000 egzaktnih Fraction slučajeva, po 4 algebarske provjere, nula povreda (Youngov kvadrat, f≤2ms, regularizacija i normalizirana K⁸ ograda); nisu PDE testovi. Dva fiksna solenoidalna trigonometrijska polja (adverse iz 6.38R i miješani kontrolni), oba predznaka, 24³/48³/96³; 12 trenutnih T³ kvadratura. Max apsolutni defekt raspada s kontaktnim kvadraturnim ostatkom 2.62743e−12; integracija po dijelovima 3.28626e−13; 0 Young i diskretnih niskofrekvencijskih povreda. Tlak i posmik bez korekcije imaju max transportni ostatak .219802 na 24³; adverse na 48³ .00418556, na 96³ .000660806. Ne zanemariti nelinearni clipping aliasing; nije kontinuumski certifikat. Na adverse 96³ sign+ P_full=386.1323, P_m=8.73257, P_lo=2546.808, P_hi=−2169.409, kontakt .000660806 (prostorne sredine). Na miješanom sign+ P_hi=267.5445, dakle nema univerzalnog negativnog predznaka. Testiran Young s izmjerenom normom p_m, ne numerička vrijednost R³ C_R.

DIRECT-CONCENTRATION22 run 49644826740: tri stvarno preuzeta ZIP-a SHA256/CRC provjereni 16930743468=018dc19981f3ce10ae233f772ceb5a53d8211c54d142f586738ab42cc9c2acb5, 16934476917=57ba36a922b56931c92de54ea2073ca551f4e4adf8424b49121149b982c24829, 16935362450=9d51d1432e4aec43bc6ea94c88162c6ea2eb317a4689085bbbda9b4923c6b020. Četiri predznačne grane, 1156 uzorkovanih čvorova. Osam dosegnutih od 12 fiksnih blokova L=.1,ln2/2,ln2, 4 nedosegnuta; 0/8 Fubini povreda pri 1e−10, max defekt 1.04084e−17, max uzorkovani blokovski energetski rezidual 1.32284e−5. Max krajnji defekt regulariziranog log Q integrala 7.65734e−8; max ukupni energetski rezidual 2.27628e−5. ABC64 Re960 sign+ Ymax/Y0=3.46781, Qend/Q0=.900772, ΔE=2.52591594; u dosegnutom bloku [ln2/2,ln2] stvarni interpolirani ΔE=.43999556, ν∫Y=.43999340, Abar=.000386455. Random-multiscale Re480 sign+ 64³/96³ Ymax/Y0=2.67013/2.99950, visoki rep enstrofije .529723/.369455; mreže se značajno razlikuju, nema dokaza konvergencije ni odvojene dt provjere. Svi blokovi bez kontinuumske certifikacije, podaci su periodičke sredine. Arhive imaju dijagnostike, ne puna polja. Ne izračunavati R³ konstantu iz tih sredina, ne duplicirati preklopljene blokove. Novi RAW08 q-prozori nisu testirani. Stari 643 stanja / 7301 prozor / 27 skoro praznih / 0 kontinuumskih certifikata ostaje.

PR433 iz lokalnog 6.36R ZIP-a: 4 prozora, max defekt zbroja 4.16334e−17, endpoint 1.47082e−7. Na 72³ drugi ΔE=.01110123125, b′ integral −.06923524255, pozitivni 2ν²||∇Δu||²/Y² +.001517850775; projekcijski ostatak max .00547272565 (60³ .01653959945). Ovo nije nova DNS niti zanemarivanje viskoznog recovery člana.

Kontrolna točka: ARBITRARY-REVERSAL21 30/30 SUCCESS (run 49631699348); DIRECT-CONCENTRATION22 19/21 SUCCESS, 2 aktivna; REVERSAL20 i EXCESS20 oba 3/4 SUCCESS + 1 cancelled; IMPULSE-RESPONSE24 9/10 SUCCESS, 1 aktivan (49648784770); GEOMETRIC-INTEGRAND23 49648202110, UNIFIED-FIELD25 49649696068, EVENT-LEDGER26 49654108754 queued pri pregledu. Nema dispatcha niti potvrđenih zasebnih native CORE/MATH/NHC izvršenja. 211 workflow unosa, 20 otvorenih PR-ova, 12 recentnih commitova. Oba 2.6 naslovna izvatka ponovno nađena; EXIT63_PENDING i #416/RAW08 pregledani; puni 2.03/2.22 certifikati i plan 11.12 nisu pronađeni. Nema iscrpnog audita svih razgovora. Stari izvorni 2.6 ne mijenjati. CMI https://www.claymath.org/millennium-problems/ navodi NS Active, https://github.com/tristanbuckmaster/navier-stokes navodi da certifikat i njegova intervalna verifikacija nisu u repozitoriju; nije neovisna potvrda ni odbacivanje prijavljene tvrdnje. P0: iz pune dinamike kontrolirati B_hi ili postojeći harmonijski kubični kriterij, bez novog duplikata ili pretpostavke monotonosti. Lokalni PDF 6.40R 1357 stranica, 516 oznaka, 21 prilog. SHA256 3d968bb7e98c429b735eb444beb633fd15a5251f4fcede4bb5ce03ce79386e6c, ZIP adae04c39c9f3319dfe1d430ed686ed78b2480427a72298c6758b961eea4cdc0; prethodni sadržaj očuvan, 3 nove stranice vizualno pregledane. Binarni upload nije izvršen. Global R³ OPEN.


## 16.12.2026. · 6.41R — normalna geometrija visokog log-Q rada, bez gubitka potpisanog kvadrata

EGZAKTNO: zamjena visokog Lerayjeva rada longitudinalnim tlačnim radom uz integrabilnu razliku; varijacijsko uklanjanje skalara na plohama jednake brzine i potpisani kvadrat. UVJETNO: nastavak H¹ po 6.37R–6.40R. NUMERIČKI: trenutne T³ kvadrature i neovisna rekonstrukcija autentificiranog arhiva EPSILON-CLOCK27. Global R³ OPEN. Isti P0, ne nova kampanja. Roditelj 6.40R; konkurentni HEAD 12dd53b77c1ec91eab9c4dc2f03b801524230516 (EPSILON-CLOCK27) sačuvan.

### 1. Dvije projekcije istog rada — samo do konačne kumulativne razlike
Na glatkom dovoljno opadajućem neforsiranom NS prefiksu R³, ν>0, 0≤t<T<∞, zadrži e=|u|²/2, E=∫e, Y=∫|∇u|², Q=∫e², G=∫|∇e|², W=∫e|∇u|², R_Q=Q+Q0, Φ=eu. Zadrži m=m0(1+Y/Y0)^(1/2), K=K0(1+Y/Y0)^(1/4)(1+Q/Q0)^(1/8), F=(1−m/|u|)_+² u⊗u iz 6.40R. Neka P_T bude Lerayjeva, P_L=I−P_T longitudinalna projekcija, Q_lo i Q_hi oštri Fourierovi rezovi na |ξ|≤K i >K. Za p_F=R_i R_j Fij, ∇p_F=−P_L div F. Definiraj p_hi=Q_hi p_F, P_hi^L=−<Φ,∇p_hi>=∫p_hi u·∇e, P_hi^T=−<Φ,Q_hi P_T div F> (6.40R). Budući da <Φ,div F>=0 iz primitive funkcije |u| i div u=0,
    P_hi^L−P_hi^T=<Φ,Q_hi div F>=−<Φ,Q_lo div F>.
Za unitarni Fourier, ||Q_lo div F||∞≤E0 K⁴/(4π²) iz ||F||₁≤2E0 i integracije |ξ| po kugli. Zato
    |P_hi^L−P_hi^T|/R_Q ≤ √2 E0^(3/2)K0⁴/(4π²√Q0)·(1+Y/Y0).
Ovo je integrabilno do T po energetskoj bilanci. Uz bilo koji rekordni w_L=clip((2L−r(t))/L,0,1), |B_hi^L(L)−B_hi^T(L)|≤2 C_lo (T+E0/(νY0)), gdje B_hi^j=∫₀^τ(2L) 2w_L[P_hi^j−(1−θ)νG−νW]/R_Q dt, C_lo je gornja konstanta i θ∈(0,1). Stoga je dovoljni kriterij B_hi(L)≤3L/4+.5 log L+C na neograničenom nizu dosegnutih blokova ekvivalentan za dvije projekcije (konstanta C smije porasti). Ne tvrdi se da su visoki radovi točkasto jednaki, da im je predznak isti ili da je visokofrekvencijski tlak transverzalan. Ovo čuva 6.40R kao isti dokazni put.

### 2. Egzaktni potpisani rad i optimalno uklanjanje tlaka na plohama e=const
Postavi γ=|∇e|, n=∇e/γ na γ>0, inače n=0; d=u·n. Definiraj W_ang=W−G/2≥0 po Cauchy, odnosno W_ang=1/2∫|u|⁴|∇(u/|u|)|² na |u|>0 (nulti doprinos drugdje). Za bilo koju skalarnu funkciju f(e,t) s potrebnom integrabilnošću vrijedi ∫f(e,t)u·∇e=0 po div u=0 i primitivnoj funkciji od e. Za općeniti Borel f iz L²(d²dx) identitet se proteže iz glatkih ograničenih funkcija gustoćom u konačnoj pushforward mjeri energije; Cauchy s γ∈L² kontrolira limes. Mjera d²dx je konačna (≤2E). Definiraj z=d[p_hi−f(e,t)], A_f=∫z² i c=(3/2−θ)ν. Tada P_hi^L=∫zγ i za svako vrijeme
    P_hi^L−(1−θ)νG−νW = A_f/(4c)−c∫(γ−z/(2c))²−νW_ang.
To je identitet s oba predznaka, ne procjena niti nova fizička disipacija. Ako je d²dx nulta mjera, rad i A_f su nula; izraz ne dijeli s u, G ili Dtot. U svakom trenutku A_min=min_f ∫d²(p_hi−f(e))² jest ponderirana uvjetna varijanca; minimizator je E_{d²dx}[p_hi|e] u L², definiran do nultih skupova. Za vremensku primjenu može se uzeti bilo koji mjerljiv izbor f, npr. eksplicitni ponderirani afini fit (ako je varijanca e nula, samo sredina). Najbolji f ne zahtijeva diferenciranje reza ni funkcije f u vremenu. Fizički: samo tlačne razlike na plohama iste energije i normalna komponenta brzine mogu napajati četvrti moment. A_f/(4c) je bruto kapacitet, drugi kvadrat stvarni potpisani gubitak kapaciteta, W_ang viskozni kutni gubitak. Ne zbrajati ih kao zasebni E sink. Dimenzije R³: γ=L/T², d=L/T, z=L³/T³, A_f=L⁹/T⁶, c=L²/T, A_f/c=L⁷/T⁵, R_Q=L⁷/T⁴, normalizirani integrand 1/T.

Ako se gubici zadrže, prethodni B_hi^L je egzaktno rekonstruiran. Ako ih odbacimo, dovoljna (jača, ne nužna) meta postaje
    ∫₀^τ(2L) w_L(t) A_f(t)/(2c R_Q(t)) dt ≤ 3L/4+.5 log L+C
na neograničenom nizu dosegnutih L. Ograda NIJE dokazana. Iz 6.40R slijedi stvarni D(L)≥c_* L exp(3L/2−2 B_hi^L(L)) s izmijenjenom pozitivnom konstantom c_*. Ovo nije dodatna neovisna hipoteza uz kubični put niti jamstvo da će bruto varijanca biti dovoljno mala. Zadržati kvadrate u traženju apriornog dokaza; u numerici oni poništavaju gotovo sav bruto kapacitet. Skaliranje i R³ negativna kontrola 6.39R ostaju; ne pretpostavljati monotonost Q ili V. Bibliografska novost nije ustanovljena.

### 3. Reprodukcija, protuprimjer za točkasto izjednačavanje i arhivska bilanca
Lokalni DRNAS_quartic_directional_audit.py SHA256 1a68418be196d83d5b45a17c8664fb1f475896cecc68ee3c261743433a150577, JSON a131cc04ea60b221fe4ef5c3581abbae64ed068bb4e1c20290e7df2ae6bea2db. 10000 egzaktnih Fraction slučajeva, 40000 provjera (potpisani kvadrat, ponderirani minimum i ortogonalnost, radijalno-kutni identitet), bez povreda. Dva fiksna solenoidalna trigonometrijska polja iz 6.40R, oba predznaka, 24³/48³/96³, 12 trenutnih T³ kvadratura. Referentni m0=2,K0=1.5,θ=.5, amplitude 8, ν=.015/.005. Izmjeren samo ponderirani afini f(e), ne egzaktna uvjetna sredina. Max apsolutni defekt kvadratnog identiteta 2.98996e−11, skalirani (uz izmjereni f-transport) 2.85502e−16; max |∫f(e)u·∇e|=3.95799e−13; max IBP 1.19371e−12 i visokog longitudinalno-transverzalnog splita s kontaktnim ostatkom 1.71794e−12. Bez kontaktnog ostatka max .219802 na 24³ (clipping aliasing), adverse 48³ .00418556, 96³ .000660806. 0 pozitivnih varijancijskih i kutnih defekata. Na adverse 96³ sign+: P_hi^L=+376.76254, P_hi^T=−2169.40872, razlika plaćena niskim transportom; to je stvarni diskretni predznačni primjer, ne kontinuumski certifikat. Afini fit smanjuje directional A_f na .5440544 sirovog A_0 (mixed .8031495), ali A_f/(4c)=114600.845, kvadrat=114371.084, νW_ang=86.6243, saldo=143.13694. Dakle preko 99% bruto kapaciteta poništeno; sama pozitivna norma je vrlo slaba. Ne tumačiti kao univerzalni postotak ili fizičku disipaciju. T³ sredine, ne fizički R³ integrali. Nema nove DNS.

EPSILON-CLOCK27 [run 49660793690](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49660793690), job 152958527077 SUCCESS, stvarno preuzet artefakt 16936476661, SHA256 f80f8d1946c91b6190dcaf3286de6746dd62f17bbef994452c16966640ffb3b0, CRC valjan. Neovisno iz CSV-a 22266 čvorova, 90 grana (26 direct, 39 reversal, 12 integrand, 11 unified, 2 event; ponovljene geometrije/mreže nisu neovisni pokusi). Uzorkovani epsilon=∫2ν(G+W)/Q dt nije kinetička disipacija niti dokaz da je epsilon(T) konačan. Ponovljena log Q = Pclock−epsilon+numerička korekcija+rezidual, max rekonstrukcijski defekt 2.22045e−16; max identitet potpisani neto budžet = pozitivni−negativni 3.10862e−15; max stvarni prijavljeni log rezidual 2.20308e−5 (8/90 grana iznad dijagnostičkog 1e−5, ne certifikacijske tolerancije). 16/90 ima uzorkovani Q/Q0>1, 0/90 na završetku; najveći završni omjer .9832380, najveći vršni 1.1861624 (TG64 Re960 reversal sign−, gubitak E/E0=.01953236, Q(T)/Q0=.97057888, pozitivni neto log budžet .17064307, negativni .20046122). U svih 90 srednji Pclock/epsilon<1; nije uniformni zakon niti prognoza poslije završetka. Nema pune mreže u CSV-u, nije moguća nova RAW08 q-provjera ili izračun A_f na tim putanjama. 90/90 bez kontinuumskog certifikata. Stari disjunktni ledger 643 stanja / 7301 uzorkovani prozor / 27 skoro praznih / 0 kontinuumskih certifikata ostaje, novo testirani RAW08 prozori 0, kršenja neodređena.

PR #433 [run 49502512752](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49502512752) 2/2 SUCCESS i ponovno neovisno pročitana dva lokalna izlazna ZIP-a iz 6.36R (60³ SHA 1c381d3d3bf50be4bbbefb15e876c7fae7430f85c9c2bd63d2d8a11a07fec793; 72³ SHA 07adf201c4092ea7ea82fb737f610bcf57e610179b3a1d29384f60355d46c95a; CRC obaju). Četiri prozora, max defekt zbroja 4.16334e−17, endpoint 1.47082e−7. Na 72³ drugi ΔE=.01110123125, b′ neto −.06923524255, +2ν²W_X/Y² integral .001517850775; max trenutni projekcijski ostatak .00547272565 (60³ .01653959945). Uključeni svi predznaci i normalization; ne pretpostaviti negativni recovery. Nema nove evolucije. Analitički ponovno provjeren RAW08 geometrijski argument: toplina smanjuje q monotonim radijalnim filtrom (kovarijanca); izometrijsko podizanje daje donju sin² ogradu, Duhamel Cauchy faktor 1−exp(−2ν|ξ|²Δt)≤1. Akcija stresa nije E disipacija.

Stanje: DIRECT22 21/21 SUCCESS [49644826740]; IMPULSE24 9/10 SUCCESS 1 active [49648784770]; GEOMETRIC23 10/14 SUCCESS, 3 active, 1 queued [49648202110]; UNIFIED25 16/17 SUCCESS, 1 active [49649696068]; EVENT26 5/12 SUCCESS, 2 active, 5 queued [49654108754]; EPSILON27 1/1 SUCCESS. Stanja iz stvarnih job listinga, bez dupliciranja. Dodatno pregledani odabrani svježi logovi, 15 otvorenih PR-ova, 10 recentnih commitova, glavni izvor, oba 2.6 naslovna sadržajna izvatka, #416, RAW08, EXIT63_PENDING, globalna mapa, checkpoint, dokumenti. Puni 2.03/2.22 certifikati i plan 11.12 nisu pronađeni ciljanim pretraživanjem Libraryja; nisu iscrpno pregledani svi razgovori i svi workflowi. Nema izravnog Actions dispatcha ni potvrde zasebnog izvršenja svih native modula. Novi kod i JSON lokalni, bez tvrdnje udaljenog binarnog prijenosa. CMI objava 11.9.2026. https://www.claymath.org/news/navier-stokes-announcement/ opisuje evaluaciju prijavljenog rješenja; vanjske tvrdnje nisu neovisno certificirane ovim radom. Global R³ OPEN.

GLOBAL SYNTHESIS: 6.32R kubični normalni ledger i 6.40R quartic visoki rad sada koriste isti geometrijski mehanizam, ali različite testne funkcije i budžete. Ne uvoditi novu nezavisnu dokaznu obvezu. Ekvivalentni longitudinalni oblik omogućuje točan centrirani tlačni test i zadržava poništavanje. P0: iz pune dinamike na istoj proizvoljnoj R³ putanji ograničiti neto povijesni B_hi (ili izvesti nesumabilnu stvarnu rekordnu cijenu). Za sljedeći replay tražiti puna polja ili spremanje članova z, γ, W_ang po rekordnim prozorima; ne zaključivati A_f iz EPSILON27 skalarnih sažetaka niti ponavljati već završenu DNS bez razloga.


### 16.12.2026. · 6.42R — paketno centriranje u istom potpisanom kvartičnom budžetu

Sinteza starijeg nul-toka kroz zatvorene plohe i centriranja tlaka po paketima s 6.40R–6.41R; ne tvrdnja bibliografske novosti. Isti P0, bez nove kampanje. Polazište main 6c1dadb0810de26dbb0d77233d8b9c1cc6c68df5 (CORE-EVENT-EPSILON-RECORD28-AUDIT već sadrži gauge-invarijantan prag i epsilon identitet; ne duplicirati).

**EGZAKTNO.** Na glatkom dovoljno opadajućem nestlačivom neforsiranom NS prefiksu R³, ν>0, e=|u|²/2, Q=∫e², G=∫|∇e|², W=∫e|∇u|², γ=|∇e|, d=u·∇e/γ (nula kad γ=0), W_ang=W−G/2≥0. p_hi iz 6.40R–6.41R, P=∫p_hi u·∇e. Za regularni a>0, Ω_j povezane komponente {e>a}, Ω_0 komplement. J_j(s)=∫_a^s f_j(q)dq. Divergencija i e=a na granici daju ∫_{Ω_j}f_j(e)u·∇e=∫_{∂Ω_j}J_j(a)u·n=0. Za Ω_0 globalni test s indikatorom e≤a. Isto vrijedi na odvojenoj domeni s u·n=0. μ=d²dx konačna, masa≤2E; proširenje na L² pushforward gustoćom i Cauchyjem s γ. Sume apsolutno konvergiraju. μ=0 daje P=0. Na T³ ne pretpostavljati da svaka pojedinačna zatvorena ploha omeđuje volumen.

f_g=E_μ[p_hi|e], f_c=E_μ[p_hi|e,j], A_i=∫d²(p_hi−f_i)², z_i=d(p_hi−f_i). Koarea: f_c(s,j) je omjer integrala p_hi d²/γ i d²/γ preko Ω_j∩{e=s}; na nultoj mjeri proizvoljan. γ=0 nema μ mase. Sard/Fubini daju fiksni a regularan za gotovo sve t. Mjerljivost: prva racionalna točka komponente, povezanost preko konačnih lanaca racionalnih kugli zatvorenih u {e>a}; uvjeti mjerljivi po kontinuitetu i kompaktnosti. Uvjetna očekivanja u zajedničkoj mjeri d²dxdt po (t,e,j) na iscrpljenju prefiksa daju mjerljive fitove bez diferenciranja granice ili pretpostavke materijalnog identiteta paketa.

Ugniježđene ortogonalne projekcije: A_g−A_c=∫d²(f_c−f_g)²=:G_c≥0. Za c=(3/2−θ)ν, 0<θ<1, M_i=c∫(γ−z_i/(2c))², ∫γz_i=P, stoga M_g−M_c=G_c/(4c). Egzaktno
P−(1−θ)νG−νW=A_c/(4c)−M_c−νW_ang=A_g/(4c)−M_g−νW_ang.
Isti se dobitak uklanja iz bruto kapaciteta i kvadratnog gubitka. Neto rad nije promijenjen, nije nova E disipacija niti izmjena fizikalnog tlaka. A_i,G_c dimenzija L⁹/T⁶, M_i,P L⁷/T⁵, c L²/T, Q L⁷/T⁴. Odbacivanje M_c daje ne slabiju dovoljnu metu ∫w_L A_c/[2c(Q+Q0)]dt≤3L/4+0.5log L+C na neograničenom nizu dosegnutih blokova. **UVJETNO/OTVORENO**, nije dokazana; stvarni potpisani B_hi i kriterij 6.40R ostaju. Ne pretpostavljati univerzalni postotak smanjenja, monotonost Q ili V. Različite konstante paketnih tlakova mogu se ukloniti, ali mali stvarni ostatak nije time dokazan.

**NUMERIČKI — trenutne T³ kvadrature, ne evolucija.** check_packet.py SHA256 15f38b42973629346ef0905a4f1f777376c145fc99d7274acc1692d67dda1284. 10.000 racionalnih konfiguracija, 30.000 egzaktnih algebarskih provjera bez povrede. Četiri mreže 48³/72³/96³/128³, dva odvojena kompaktna polinomna vektorska potencijala, u=curl A, nula na granici nosača, m=.15 K=3 θ=.5 ν=.015, ista kvadratna baza (1,e/10,(e/10)²) globalno i po nosačima (ne egzaktna uvjetna sredina). Na 128³ A_g=.001256176943, A_c=.001227704793, smanjenje 2.26657%; P=.000168601394, saldo −.021111010499. Max ortogonalni defekt 2.31e−17; transportni kvadraturni ostatak .000112662 (48³), 6.26e−12 (96³), 4.28e−18 (128³). Kvadratni identitet nakon uključivanja ostatka ~7e−18. A_c promjena 96→128 3.93%, nema prostornog certifikata. JSON SHA256 eb5aec95b6208b71ac618fe22467441852387cbc4f67887780c387437833955f. Prvi simetrični kontrolni primjer P≈0, zato završni nesimetrični test P≠0. Ne prenositi T³ sredine na R³.

**EVENT-LEDGER26 — reproducirani arhiv, bez dupliciranja DNS.** Run 49654108754, izvorni ZIP 16939734516 (TG64) i 16944441849 (TG96), SHA256 60326bd7d5fd49ea940b6ccb7536128ac78b21accd68fdb8d81109265f53b367 i 18fa42429b061e927bdb7b8ebbbc9bb3a4d46e0c68714e79df0ae18a8d341c6b, CRC valjani. TG direct sign−, Re960, ν=.015, 289+289 čvorova, ista obitelj. L=ln2/2,ln2,2ln2 odabrani prije obrade; 4 dosegnuta i 2 nedosegnuta bloka. Interpolacija log Y i A=log[(Q+Q0)/(2Q0)] linearna u vremenu uz zadržavanje prethodnog rekorda, ne preskakati padove. Izravno A(τ(r)) i Fubini w_L=clip((2L−r(t))/L,0,1) defekt 2.78e−17; max endpoint vs uzorkovani log-Q integral 2.974e−6, kanalni defekt 4.17e−17, energetski rezidual 2.10e−5. Fizički P_original, centrirani P i Galerkin correction odvojeni. Na 96³ tri prva rekordna ΔE=1.05514756,1.27471586,2.48519392; (n+1)ΔE=1.05514756,2.54943172,7.45558176. Na 64³ ΔE=1.06030843,1.28606809,2.53484242. T³ sredine. L=ln2, 96³ Abar=−.12188005217, D=1.27471586, centrirani epsilon integral −.12164073456, numerička korekcija −.00023634829, ostatak −.00000296932. Ymax/Y0=11.57681861, Q(T)/Q0=.7641298783, E(T)/E0=.90417288. Ponovni pozitivni M od τ≈6.82910 do 9.99614 (64³ 6.81567–10.14998). Silazni prijelazi se razlikuju više od bracketa .041667; maksimum repa enstrofije .3483→.2239, još znatan. N128 aktivan, ne duplicirati. Nema nezavisne dt studije, punih polja ni kontinuumskog certifikata; A_c i B_hi ne izračunavati iz skalarnih dijagnostika. replay_event.py SHA256 25fb69e473a4f33204e926875a15f7273af3d10a7c12f299077eaa4afd5b158b; JSON ab031f13079208b8fc2e4b5f486fa96f45a34fa31aaea6831715c956ae330308.

**Kontrolna točka.** PR #433 run 49502512752 2/2 SUCCESS, PR otvoren, ponovno lokalno verificiran CRC/SHA. 72³ drugi ΔE=.01110123125, b′ integral −.06923524255, +2ν²||∇Δu||²/Y² recovery +.001517850775, max trenutni projekcijski ostatak .00547272565 (60³ .01653959945). Četiri prozora, max defekt zbroja 4.16334e−17, endpoint 1.47082e−7. Stari ledger 643 stanja /7301 uzorkovani prozor/27 skoro praznih/0 kontinuumskih certifikata ostaje; novih RAW08 prozora 0, kršenja neodređena. IMPULSE24 10/10, UNIFIED25 17/17, GEOMETRIC23 11/14, EVENT26 10/12, EPSILON27 1/1. Inventar 212 workflow datoteka, pregledani odabrani aktivni poslovi, 15 otvorenih PR-ova, 10 commitova, RAW08/#416, EXIT63_PENDING, oba naslovna izvatka 2.6, stariji razgovori o geometriji. Puni EXIT 2.03/2.22 certifikati i plan 11.12 nisu pronađeni; nije iscrpan povijesni audit. Izravni dispatch nije dostupan; nema nove DNS. Lokalni verificirani PDF/ZIP i SHA u DOCUMENTS.md, reproducibilni kod u ZIP-u, binarni upload nije izvršen. P0: vremenski kontrolirati neto potpisani B_hi ili harmonijski budžet na istoj proizvoljnoj R³ putanji. Global R³ OPEN.


## 16.12.2026. · 6.43R — dvostruki rez: testna koncentracija uz stvarni energetski saldo

EGZAKTNO: nadomjesni kvartični funkcional i uniformna eliminacija sporijih izvora. UVJETNO: H¹ nastavak iz 6.37R–6.40R. NUMERIČKI: trenutni puni NS RHS na T³ i autentificirani replay GEOMETRIC23. Global R³ OPEN. Isti P0, ne nova kampanja. Roditelj 6.42R, polazište caef79d3b6e30e1036340f7515726f23dddbd515; konkurentni CELL-MARGIN-CANCELLATION29 očuvan. Sinteza starijeg fiksnog superrazinskog ledgera 6.32R i kvartičnog 6.40R–6.42R. Bibliografska novost nije ustanovljena.

Na glatkom dovoljno opadajućem nestlačivom neforsiranom NS prefiksu R³, ν>0, 0≤t<T<∞, e=|u|²/2,E=∫e,Y=∫|∇u|²,Q=∫e²,E′=−νY; E0,Q0,Y0>0. Fiksiraj a≥0 (L²/T²) kroz cijeli prefiks do ciljnog rekordnog bloka; dopušten je drukčiji a po bloku, ne vremenski rez unutar prefiksa. v_a=(e−a)_+, Q_a=∫v_a², G_a=∫_{e>a}|∇e|², W_a=∫v_a|∇u|², Φ_a=v_a u, P_a=−<Φ_a,∇p>=∫_{e>a}p u·∇e. Lančano pravilo za Lipschitz pozitivni dio, ∇v_a=1_{e>a}∇e a.e., lokalna bilanca e i div u=0 daju Q_a′=2(P_a−νG_a−νW_a).

    R_a=Q_a+Q0+2aE, A_a=log(R_a/(2Q0)),
    0≤Q−Q_a≤2aE, R_a≥Q+Q0,
    R_a′=2[P_a−νG_a−ν(W_a+aY)].

Za e≥a razlika e²−(e−a)²=2ae−a², za e<a e²≤ae. W_a+aY=∫max(e,a)|∇u|²≥W=∫e|∇u|²: zadržana sva prethodna ponderirana viskoznost i stvarna E bilanca, ne nova kinetička disipacija. Prazan nosač: P_a,G_a,W_a=0, R_a′=−2aνY. R_a L⁷/T⁴, G_a,W_a,aY L⁵/T⁴, P_a L⁷/T⁵.

Isti m=m0(1+Y/Y0)^(1/2), K=K0(1+Y/Y0)^(1/4)(1+Q/Q0)^(1/8), F=(1−m/|u|)_+²u⊗u iz 6.40R. a reže testnu energiju, m izvorni tenzor, K Fourier. p=p_m+p_F. Za 0<θ<1 Calderón–Zygmund L⁴/Hölder/Young daje |P_m,a|≤4 C_R m√Q√G_a≤θνG_a+4C_R²m²Q/(θν). Jer Φ_a je skalarna funkcija |u| puta u, <Φ_a,div F>=0 po primitivnoj funkciji od |u| i div u=0; P_F,a=−<Φ_a,P_T div F>. P_hi,a=−<Φ_a,Q_{>K}P_T div F>. ||Φ_a||₁≤√(2E Q), R_a≥Q+Q0, pa |P_lo,a|/R_a≤C_lo(1+Y/Y0) s istom konstantom 6.41R. Sve neovisno o a; nema vremenskog deriviranja rezova.

    A_a′≤2[P_hi,a−(1−θ)νG_a−ν(W_a+aY)]/R_a+C_rem(1+Y/Y0).
    C_rem=8C_R²m0²/(θν)+2C_lo,
    C_fin=C_rem(T+E0/(νY0))<∞.

Visoki longitudinalni oblik razlikuje se za integrabilni niski transport uniformno po a, paketno centriranje 6.42R dopušteno na aktivnim regularnim superrazinama bez promjene potpisanog rada. Nema monotonosti po a.

r(t)=log(max_{σ≤t}Y(σ)/Y0), τ prvo dosezanje, w_L=clip((2L−r(t))/L,0,1). B_hi,a(L)=∫₀^{τ(2L)} 2w_L[P_hi,a−(1−θ)νG_a−ν(W_a+aY)]/R_a dt. Fubini bez resetiranja daje Abar_L≤A_a(0)+B_hi,a+C_fin, A=log[(Q+Q0)/(2Q0)]≤A_a. Donja cijena 6.37R i Jensen 6.38R daju

    D(L)≥c_* L exp(3L/2−2[B_hi,a(L)+A_a(0)]),
    A_a(0)≤log(1+aE0/Q0).

c_*>0 neovisna o a. Infimum po a dopušten, a=0 vraća 6.40R. Za L≥1, β≥0, a_L=(Q0/E0)L^β, A_a(0)≤β log L+log 2. Dovoljan (NE dokazan) kriterij na neograničenom nizu dosegnutih blokova s uniformnim C(u0,ν,T):

    B_hi,a_L(L)≤3L/4+(1/2−β)log L+C.

Tada D(L) ne ide u nulu, kontradikcija pri hipotetskom konačnom H¹ slomu. Za β>0 testni rad je na sve višim energijama uz eksplicitnu logaritamsku cijenu. Nema pretpostavke da rez automatski poboljšava B_hi, da konačan broj blokova dokazuje kriterij ili da se mora zatvoriti i kubični i kvartični put. P0 ostaje univerzalna vremenska kontrola potpisanog rada ili nesumabilna cijena.

### Provjere i arhivski saldo

Lokalni check_tail.py SHA256 607a5955eb215cc0f828a98a72a0a374a317b2cd6cd4199b340696f9b9bd82b9, JSON 473cc58b883c5ec14dc3935cc390e39047f88ea02e13ed6a72cae41bee3a4718. 6000 racionalnih konfiguracija, 24000 grupa provjera bez povrede nakon popravka pogrešno zapisane pomoćne jednakosti: e²−v²=2ae−a²+(a−e)_+². Dva fiksna solenoidalna trigonometrijska polja adverse/mixed iz 6.41R, oba predznaka, 24³/48³/96³, dodatno adverse+ 128³; ν=.015/.005, a/(Q/E)=0,.5,1,2,4. 65 trenutnih punih NS RHS panela (45 aktivnih,20 praznih), ne evolucija. Nema pozitivnog majorantnog defekta, max energetski rezidual 6.22e−14, diskretni operator split s kontaktom 1.65e−12. Oštar indikator: max |R_a′ iz RHS−formula| 428.6003/33.6846/14.3025 (24/48/96³), 8.6125 na dodatnom 128³; omjer prema Q+R_a .03426/.002692/.001402/.0006884 u simulacijskim jedinicama, relativni rezidual blizu poništenja može biti velik, nema certifikata prostorne konvergencije. Na 128³ adverse+ pri a/(Q/E)=0→.5 visok rad −2169.41→−953.29; uklanjanje negativnog rada nije monotono poboljšanje. Puni izvod je analitički. T³ sredine, ne fizički R³ integrali.

GEOMETRIC23 run 49648202110: stvarno preuzeti 16932224425 (64³ SHA 1b3090ace99cc142bdeefbc3e0ec9357c43ef7c25510e29f19fdb0f4449acf97), 16938300590 (96³ 39a8d823174c958edbbd8bb6809cc64cdda391d0fcaeffc81ad1860a1bc36858), novo dovršen 16950110521 (128³ 652df94dc427acf1d6b2442469cb060b9d5812a7d72a2f2ca3ee602074746da9). Sva tri SHA/CRC potvrđena, 1156 čvorova, 4 povezane grane (64³ oba predznaka), vortex-packets Re480 ν=.015 τ=12. Prvi Y/Y0=2 doseg interpoliran u sve četiri, drugi (=4) nedosegnut. Sign+ 64/96/128³ ΔE prvog prijelaza=.167798230/.165580958/.165208878, max prozor energetski rezidual 2.11e−7 (linearni logY, trapez Y), cijele putanje 2.47e−7. Na 128³ E gubitak .250603228 (7.91%), Ymax/Y0=2.35973683,Qend/Q0=.50749835,Veff(T)/Veff(0)=1.67105857. Maksimalni visoki rep enstrofije sign+ .173809/.081668/.039134; prostorna konvergencija poboljšana, ne certificirana; 128³ fizički log-Q rezidual −.002001985, Galerkin korekcija −.001996061, preostalo −5.92438e−6; max diskretni endpoint log-Q rezidual svih grana 5.94e−6. Nisu neovisne putanje po mreži, nema dt studije. Reprodukcija replay_vortex.py SHA f98a8a181f0847ab795fd820179df3d03519b18415164b53569faca0887b49d6; JSON 5f82c98eef8a95ae0275ac9ab2532bf2ee9a00fb21315ab51a482f2b5b8da072. Arhive nemaju puna polja, ne rekonstruirati B_hi,a/RAW08 iz skalara. Novi q prozori 0 testirani, kršenja neodređena. Stari 643 stanja /7301 prozor/27 skoro praznih/0 kontinuumskih certifikata ostaje.

Kontrolna točka: 212 workflow datoteka, 20 recentnih runova, 15 otvorenih PR-ova, GEOMETRIC23 12/14 (2 aktivna), EVENT26 10/12 (2 aktivna), UNIFIED25 17/17, IMPULSE24 10/10, EPSILON27 1/1; ne duplicirati. PR433 otvoren, ponovno potvrđen CRC/SHA oba stara ZIP-a; 4 prozora, 72³ drugi ΔE=.01110123125, neto b′ −.06923524255, +2ν²||∇Δu||²/Y² +.001517850775, max endpoint defekt 1.47e−7, trenutni projekcijski ostatak .00547272565 (60³ .01653959945). Oba 2.6 naslovna izvatka, #416, EXIT63_PENDING i stariji razgovori ciljano pregledani. Pronađeni povijesni navodi EXIT02/03 i JOINT_HEAT01 T2355/EXIT65, te EXIT03 tekstualni prilog u privatnom povijesnom dokumentu; ne originalni certifikati. 2.03/2.22 nisu neovisno potvrđeni. Nema iscrpnog audita, izravnog dispatcha ili native provjere svih modula. Lokalni verificirani PDF/ZIP i manifest u DOCUMENTS.md, binarni upload nije izvršen. Global R³ OPEN.


## 16.12.2026. · 6.44R — implicitni energetski prag bez cijene pomicanja

Isti RECHARGE-CLOSURE10/P0; polazište 82f27ac44f57edc47a8337765f294fb5c14e2be5, pri integraciji očuvan 4c969f828e0705bbe9305d323ec9e285376fba62 (CORE RECORD-TAIL-GAP31). EGZAKTNO na glatkom dovoljno opadajućem nestlačivom neforsiranom NS prefiksu R³; uvjetni nastavak; numerika T³. Bibliografska novost nije ustanovljena. E=∫e, e=|u|²/2, Q=∫e², Y=∫|∇u|², E′=−νY, ν>0. E,Q>0; nulto rješenje trivijalno.

v=(e−a)₊, Q_a=∫v², U=∫v. Jedinstveni a>0 određen je Q_a=aE; funkcija Q_a−aE strogo opada (derivacija −2U−E), od Q>0 do negativne vrijednosti za dovoljno velik a. Z=aE=Q_a, Q−Q_a≤2aE, pa Q/3≤Z≤Q, Q/(3E)≤a≤Q/E. Volumen {e>a}≤E/a≤3V_eff, V_eff=E²/Q. Najmanje trećina Q ostaje u odrezanom momentu, ne trećina E. Trenutni uzročno određen prag, ne materijalni volumen. Implicitna funkcija lokalno C¹ (glatki prefiks, kvadrat pozitivnog dijela C¹, nazivnik E+2U>0). Nema zahtjeva monotonosti a ili Q.

G_a=∫_{e>a}|∇e|², W_a=∫v|∇u|², P_a=−⟨vu,∇p⟩. Iz lokalne e bilance uz div u=0 i lančano pravilo dQ_a/dt=2(P_a−νG_a−νW_a)−2U a′. Budući da Q_a=aE, Z′=E a′+a E′, eliminiranjem a′:
    (1+2U/E) Z′=2[P_a−νG_a−ν(W_a+a(U/E)Y)].
R=3Z+Q0, A*=log(R/(2Q0)), λ=3/(1+2U/E)∈[1,3]. Q+Q0≤R≤3Q+Q0, 0≤A*(0)≤log2;
    A*′=2λ[P_a−νG_a−ν(W_a+a(U/E)Y)]/R.
Nema zasebnog člana za a′: implicitno je uračunat. R,Q L⁷/T⁴, a L²/T², U,E L⁵/T², P_a L⁷/T⁵, G_a,W_a,aY L⁵/T⁴, λ bezdimenzijski. Fizički izolira brzi dio koji nosi kvartičnu koncentraciju, ne stvara energiju. OPREZ: W_a+a(U/E)Y nije ≥W općenito. Primjer točnog periodičkog rješenja u=A exp(−νt)(cos z,sin z,0): e konstantan, a/e=(3−sqrt5)/2, U/E=1−a/e; W_eff/W=1−(a/e)²<1. Zato NIJE dokaz dominacije nad 6.43R ili ADAPTIVE30.

**Uvjetno.** Ista m,K,F i P_hi,a kao 6.43R. Točkaste ograde |P_m,a|≤θνG_a+4C_R²m²Q/(θν), |P_lo,a|/R≤C_lo(1+Y/Y0) vrijede jer R≥Q+Q0; ne diferenciraju se m,K. θ∈(0,1), A*′≤2λ[P_hi,a−(1−θ)νG_a−ν(W_a+a(U/E)Y)]/R +3 C_rem(1+Y/Y0). r=log(max Y/Y0), τ(x) prvo dosezanje, w_L=clip((2L−r)/L,0,1); B_*(L) integral prvog člana puta w_L od 0 do τ(2L). Fubini bez resetiranja i A=log[(Q+Q0)/(2Q0)]≤A* daju Abar_L≤log2+B_*(L)+3 C_fin, C_fin=C_rem(T+E0/(νY0)). Iz 6.37R–6.38R:
    D(L)≥c_* L exp(3L/2−2 B_*(L)), c_*=(c0/16)exp(−6 C_fin)>0.
Ako B_*≤3L/4+0.5 log L+C na neograničenom nizu dosegnutih blokova s uniformnim C, D(L) ne ide u nulu; kontradikcija pri hipotetskom konačnom H¹ slomu. Ta ograda NIJE dokazana. Alternativni put, ne dodatna obveza. ADAPTIVE30 neovisno daje a(r)=a0 exp(r/2)/(1+r/2) uz ∫a′(r)² exp(−r)dr=a0²/6 i konačan C_move iz stvarne rekordne cijene, uz očuvanu punu W.

**Sinteza s GAP31.** Na istom dosegnutom bloku neka J*=∫w_L A*′dt, J0=∫w_L A′dt. Iz 0≤A*−A≤log3 i Fubinija slijedi J*−J0=mean_record(A*−A)−A*(0)∈[−A*(0),log3−A*(0)]. Puni potpisani log-budžeti razlikuju se za uniformno ograničenu količinu. Ako S*=J*−B_* i S0=J0−B_hi, egzaktno B_*−B_hi=J*−J0−(S*−S0). Kao kod GAP31 eventualno neograničeno poboljšanje mora doći iz razlike potpisanih sporih kanala (uključujući apsorpciju), ne iz same promjene funkcionala. Gornja ograda S* i S0 ne daje apsolutnu kontrolu njihove razlike. Prioritet slow/high ledger, ne još jedna preparametrizacija.

**Numerika.** 5000 dvostaničnih konfiguracija s točnim Q_a=aE: 30.000 egzaktnih provjera, 0 povreda; nije PDE. 12 trenutnih punih NS RHS panela (dva fiksna solenoidalna trigonometrijska polja iz 6.43R, oba predznaka, 24³/48³/96³, ν=.015/.005), T³ prostorne sredine. Z/Q=.39864–.40148; W_eff/W=.78463–.79187. Max |Q_a−aE| 9.10e−13, energetski rezidual 6.22e−14, tlačni split s kontaktom 9.10e−13; implicitna derivacija vs centralna konačna razlika duž trenutnog RHS (h=1e−6, ne evolucija) relativni defekt max 3.87e−7. Indikatorna PDE kvadratura: max |Z′_formula−Z′_direct|/max(1,|Z′_direct|) 3.3429/.52856/.07214 za N24/48/96. Još 7.21% na 96³, ne konvergencijski certifikat. Analitički dokaz ne ovisi o kvadraturi.

EVENT26 run 49654108754, novi TG128 artefakt 16953082091, SHA256 ba206f52b85d806825f3fe2ae93d5625f4fd8a29d6f161335a1cc03e76f074cf; preuzet i CRC/SHA provjeren. Stari TG64/96 ZIP-ovi iz 6.42R ponovno korišteni. 289 novih čvorova (867 ukupno na tri povezane mreže, ne tri neovisna eksperimenta). Re960, ν=.015, τ=12, isti sign−. Na 128³ E(T)/E0=.90457609, Q(T)/Q0=.76678692, Ymax/Y0=11.35999334. Tri prva rekordna ΔE=1.053767974,1.275008393,2.505353178; ponderirano (n+1)ΔE=1.053767974,2.550016785,7.516059534. Na 96³ ΔE=1.055147561,1.274715859,2.485193921. Maks. rezidual 3 prijelaza 128³ 4.289e−5; Fubini defekt na interpolantu 8.33e−17; 2 dosegnuta i 1 nedosegnut blok na 128³ (6/3 ukupno). Maks. visoki rep enstrofije 64/96/128³ .34830/.22390/.13623, i dalje značajan. Nema neovisne dt studije ni kontinuumskog certifikata. GEOMETRIC23 TG128 (job 152913392574) završio; identični E,Q i koraci kao EVENT26 TG128, ne brojiti dvaput. Puna polja nisu u CSV/JSON; ne rekonstruirati B_* ili RAW08 prozore iz njih.

PR433 run 49502512752, oba SUCCESS, lokalna dva stara ZIP-a CRC/SHA potvrđena. Četiri prozora, max defekt zbroja 4.16e−17, endpoint 1.471e−7; 72³ drugi ΔE=.01110123125, b′ neto −.06923524255, pozitivni 2ν²||∇Δu||²/Y² +.001517850775, max trenutni projekcijski ostatak .00547272565 (60³ .01653959945). Analitički audit b′: D_tω=(∇u)ω, D_t∇u=−(∇u)²−Hess p+νΔ∇u; dva kubična člana se poništavaju, ostaje ||Sω||²−∫ω·Hess p·ω+viskozni član; X′=2⟨Δ²u,N⟩−2ν||∇Δu||², b′=(P′−νX′)/Y²−4(P−νX)²/Y³. Predznak recovery pozitivan, ne izbacivati.

Inventar 212 workflow datoteka, 25 recentnih runova, 30 otvorenih PR-ova; GEOMETRIC23 13/14, EVENT26 11/12, po jedan ABC128 aktivan pri pregledu; postojeći NS-SAT research orchestrator 49690745270 proof_chain i autonomous_research SUCCESS, AUTO aktivan pri pregledu. Nema novog dispatcha ni potvrde zasebnih native modula. RAW08: novih q-prozora testirano 0, kršenja neodređena, stari ledger 643 stanja /7301 uzorkovani prozor/27 skoro praznih/0 kontinuumskih certifikata ostaje. Oba 2.6 naslovna izvatka, #416 i EXIT63_PENDING, stariji razgovori 7–15.12. ciljano pregledani; puni EXIT 2.03/2.22, plan 11.12 i iscrpni povijesni pregled nisu dostupni. P0: vremenska kontrola potpisanog visokog rada na istoj proizvoljnoj R³ putanji ili nesumabilna cijena; najprije slow/high ledger i neovisna dt provjera. Global R³ OPEN.


## 16.12.2026. · 6.45R — spori rad bez fiksne apsorpcije

EGZAKTNO: dvostrana kontrola sporih kanala i terminalna subkorijenska razlika neto budžeta. UVJETNO: ista blokovska obveza. NUMERIČKI: arhivske T³ stope. Global R³ OPEN. Polazište 8252111babe8d1c6cbb99715268808d12c0c341f, 6.40R–6.44R, ADAPTIVE30 i GAP31. Nema bibliografske tvrdnje ni nove kampanje.

Na glatkom dovoljno opadajućem nestlačivom neforsiranom R³ NS prefiksu, ν>0, 0≤t<T<∞, e=|u|²/2, E=∫e, Y=∫|∇u|², Q=∫e², G=∫|∇e|², W=∫e|∇u|², R0=Q+Q0, E0,Q0,Y0>0. E′=−νY; G≤2W po |∇e|²≤2e|∇u|². Nulti podatak trivijalan. r=log(max Y/Y0), τ prvo dosezanje, w_L=clip((2L−r)/L,0,1). Integrali do τ(2L), bez reseta.

Isti m=m0 sqrt(1+Y/Y0), K=K0(1+Y/Y0)^(1/4)(1+Q/Q0)^(1/8), F=(1−m/|u|)_+² u⊗u (nula pri u=0), p_m tlak od u⊗u−F. P_hi,a i P_lo,a Lerayjevi potpisani radovi F pri |ξ|>K i |ξ|≤K na Φ_a=(e−a)_+u. P_m,a=−<Φ_a,∇p_m>. Egzaktno P_a=P_hi,a+P_lo,a+P_m,a (6.43R). Definiraj Dg(L)=∫w_L 2νG/R0 dt; M(L)=∫w_L m²dt. M≤m0²(T+E0/(νY0)). Za uncut, fiksni, ADAPTIVE30 ili implicitni test 6.44R koristi odgovarajući R_j≥R0, λ_j=1 ili λ_*=3/(1+2U/E)∈[1,3]. S_j=∫w_L 2λ_j(P_m,a+P_lo,a)/R_j dt (BEZ oduzimanja dijela viskoznosti).

|P_m,a|≤4 C_R m sqrt(Q G_a), G_a≤G, stoga 2|P_m,a|/R_j≤(8 C_R/√(2ν)) m sqrt(2νG/R0). |P_lo,a|/R_j≤C_lo (1+Y/Y0), C_lo=√2 E0^(3/2)K0⁴/(4π²√Q0) (6.40R–6.43R). Ponderirani Cauchy daje za λ_j≤l_j (1 ili 3):
    |S_j| ≤ l_j [ C_m sqrt(M(L) Dg(L)) + 2 C_lo (T+E0/(νY0)) ], C_m=8 C_R/√(2ν).
Ista ograda vrijedi za integral zbroja apsolutnih sporih radova. Dimenzije M=L²/T=dim ν, C_m dim ν^(−1/2), Dg,S_j bezdimenzijski, C_lo=1/T. Nije nova kinetička disipacija; nema fiksnog apsorpcijskog gubitka θ Dg.

Na hipotetskom konačnom H¹ slomu r→∞, τ(2L)→T, w_L→1 na svakom fiksnom t<T; w_L raste s L, Dg neopadajući. Ako Dg omeđen, apsolutni spori budžeti konačni po monotonoj konvergenciji i Cauchyju. Ako Dg→∞, fiksiraj s<T. Spori integral do s uniformno je konačan (glatki prefiks). Ostatak m² ima budžet ≤m0²[(T−s)+(E(s)−E(T−))/(νY0)]→0 kad s→T. Niskofrekvencijski integral apsolutno omeđen. Dijeljenjem s sqrt(Dg(L)), prvo L→∞, zatim s→T, dobivamo:
    ∫ w_L 2λ_j (|P_m,a|+|P_lo,a|)/R_j dt = o(sqrt(Dg(L))).
Vrijedi i za test odabran po bloku, prefiks je uniforman po a. Ne tvrditi O(1): apstraktni model disjunktnih intervala I_n duljine 2^(−n), ∫I_n m²=1/n², ∫I_n d_g=n², konstantne vrijednosti na I_n, daje ∫ m sqrt(d_g)=1 po intervalu; parcijalni S=N, Dg~N³/3, M konačan. Nije NS rješenje.

H_j^net(L) označava potpisani visoki rad s CIJELOM pripadajućom viskoznošću (θ=0), npr. H0^net=∫w_L 2(P_hi−νG−νW)/R0, H_*^net=∫w_L 2λ_*(P_hi,a−νG_a−νW_eff)/R*. Puni fizički J_j=H_j^net+S_j. GAP31 daje J_adapt−J0=O(1) uz konačni trošak pomaka; 6.44R daje J*−J0∈[−A*(0),log3−A*(0)]. Stoga H_*^net−H0^net i H_adapt^net−H0^net imaju O(1) razliku ako Dg omeđen, inače o(sqrt(Dg)); fiksni a analogno s konstantom ovisnom o a. Nije isto za apsorbirane B_hi=H_net+θ∫w_L 2λ_jνG_a/R_j, jer taj dodatak može rasti. Ne odbacivati ga niti proglasiti S iz GAP31 apsolutno integrabilnim. Bez nove definicije koncentracije.

UVJETNO: iz 6.37R–6.40R D(L)≥(c0/4)L exp(3L/2−2 Abar_L), Abar_L=J0=H0^net+S0. Dovoljno na neograničenom nizu dosegnutih L: H0^net(L)+C_m sqrt(M(L)Dg(L))≤3L/4+(log L)/2+C, uniformni C, apsolutno omeđeni niski integral u C. Ako Dg omeđen, dostaje ista ograda za H0^net bez korijena. Ako Dg=O((log L)²), dostaje H0^net≤3L/4+(1/2−ε)log L+C, ε>0, jer je S0=o(log L) ili O(1). Ako Dg=O(L²), dostaje H0^net≤(3/4−ε)L+C. Svi dovoljni uvjeti još su OTVORENI na proizvoljnoj R³ putanji. P0: vremenska kontrola H0^net i Dg na istoj proizvoljnoj R³ putanji ili izravna nesumabilna cijena; ne otvarati novu granu.

### Reprodukcija i kontrolna točka
5000 racionalnih ponderiranih konfiguracija, 20.000 egzaktnih Cauchy/split provjera, nula povreda (nije PDE). Lokalni check_slow_ledger.py SHA256 8e26a74da29a554be449ffda99120ba9bf9921c40ddaed35ebc792aecffa3597, JSON 5894973bec498ada33dee5b93cfd5404d189895dc3ab49e41f8fbd2fabe4d5d5. Kod i izvorni ZIP-ovi u lokalnom reprodukcijskom paketu; nisu novi DNS. Arhiv EVENT26 49654108754, TG64/96/128 artefakti 16939734516/16944441849/16953082091, SHA/CRC potvrđeni, 867 ranije evidentiranih čvorova, 6 dosegnutih i 3 nedosegnuta bloka. T³ sredine. Ponder w iz running max interpoliranog log Y, integracija produkta dviju linearnih funkcija komadnim Simpsonovim pravilom. Na L=ln2, N64/96/128: Dg=.0085358981/.0086527755/.0087154847, Dw=.0120037165/.0120142847/.0120405270, M/m0²=.340587297/.339029851/.338825965. N128 puni potpisani tlak −.100950440, puni saldo −.121706452, endpoint/interpolant −.121784443, fizički rezidual −7.79914e−5. Max 6 blokova |fizički rezidual| .000751079, max aritmetički split 1.11023e−16; W≥G/2 na svim 867 uzorkovanim čvorovima. Zasebna projekcijska korekcija nije uklonjena iz fizičkog reziduala. Nema punih polja za m/K kanale, neovisne dt studije ni kontinuumskih certifikata. Stari TG128 stvarni ΔE=1.053767974/1.275008393/2.505353178, max energetski rezidual 4.289e−5 iz prethodnog replaya; nisu novi prijelazi.

PR433 49502512752 2/2 SUCCESS, svježe pročitan 72³ log: drugi ΔE=.01110123125, b′ neto −.06923524255, +2ν²W_X/Y² +.001517850775, max B′ identitetski defekt 1.11e−16, endpoint 1.47082e−7, trenutni projekcijski ostatak .00547272565. Neovisni analitički audit b′ iz Y′=2F, X′=2<Δ²u,N>−2ν||∇Δu||² zadržava pozitivni recovery. GEOMETRIC23 13/14, EVENT26 11/12; ABC128 aktivni 152913396435 i 152934606020, ne duplicirati. NS-SAT orchestrator 49690745270 proof_chain i autonomous_research SUCCESS, AUTO aktivan. 212 workflow datoteka, 25 recentnih runova, 30 otvorenih PR-ova, RAW08/#416, EXIT63_PENDING, GAP31/ADAPTIVE30, oba 2.6 naslovna izvatka pregledani. Stari EXIT certifikati i plan 11.12 nisu pronađeni; pretraga ranijih razgovora nije uspjela. RAW08 novih prozora testirano 0, kršenja neodređena; stari ledger 643 stanja /7301 uzorkovani prozor/27 skoro praznih/0 kontinuumskih certifikata ostaje. Nema izravnog native dispatcha, novih DNS ni promjene rasporeda. Global R³ OPEN.


## 16.12.2026. · 6.46R — SLOW-HIGH32: razdvajanje projekcije i kvadrature

EGZAKTNO (kontinuumski identitet i konačna Galerkinova bilanca), NUMERIČKI (dva autentificirana CI skalarna replaya), OTVORENO (univerzalni P0). Polazište 466c57ef18918f99a22f2a09b6b06fb0af18b912; CORE-SLOW-HIGH32-AUDIT i 6.45R očuvani. Nema nove kampanje, novog testnog funkcionala ni globalnog dokaza.

Na glatkom nestlačivom u, periodičkom ili dovoljno opadajućem na R³, neka e=|u|²/2, Φ=e u, F_m=f_m(e)u⊗u, f_m=(1−m/√(2e))_+² (m≥0, za m=0 f=1). Prag m prostorno konstantan u pojedinom trenutku. Uz ∇·u=0 vrijedi Φ·div F_m=(e f_m+2e² f'_m)u·∇e=u·∇H_m(e), H'_m=e f_m+2e² f'_m. Integriranjem <Φ,div F_m>=0. Za m>0 primitiv C¹, nema rubnog skoka; nulti podatak trivijalan. Neka M označava samoadjungirani Fourierov maskirani ortogonalni projektor. EGZAKTNO:
    C_M=<Φ,M div F_m>=−<(I−M)Φ,(I−M)div F_m>,
    |C_M|≤||(I−M)Φ||₂ ||(I−M)div F_m||₂.
Prostorna projekcijska korekcija nije nužno kvadraturna pogreška. Nema univerzalnog predznaka; u→−u mijenja znak. Radovi imaju dimenziju Q/vrijeme, 2/R0 i dt daju bezdimenzijski saldo. Periodičke sredine odvojene od fizičkih R³ integrala.

Egzaktna negativna kontrola na [0,2π]³ s prostornom sredinom: u_k=(-1,-1,-1) za k=(2,-1,-1); u_k=(-1,-1,1) za k=(1,0,1); u_k=(-i,0,i) za k=(2,0,2); u_-k=konjugat, ostalo nula. Sve tri k·u_k=0, m=0, M: |k|∞≤2. Racionalna kompleksna konvolucija (realni i imaginarni Fraction) daje doprinose po |k|∞=0,1,2,3,4: 0,0,8,−57,49. C_full=0, C_M=8, C_omitted=−8. Padded FFT 16³ daje 0 i 7.999999999999998. Za dovoljno mali m>0 rezultat ostaje nenulti po F_m→u⊗u u L² i IBP s glatkim MΦ. Protuprimjer odbacuje samo pretpostavku da padding sam uklanja maskirani kontakt; nije protuprimjer globalnoj regularnosti niti mjeri konkretni DNS.

Neka U=u⊗u, Π=Leray, u=M u, ∂t u=−MΠ div U+νΔu (točna konačna Galerkinova dinamika). Q=∫e², G=∫|∇e|², W=∫e|∇u|², P=−<Φ,∇p>, ∇p=−(I−Π)div U. Iz pune bilance Q'=2(P−νG−νW) slijedi za Galerkinov model
    Q'_G/2 = P−νG−νW + <Φ,(I−M)Π div U>.
Ako se umjesto punog tlaka računa P_M=−<Φ,M∇p>, ista bilanca je
    Q'_G/2 = P_M−νG−νW + <Φ,(I−M)div U>.
Zapisi identični, korekcije NISU ista veličina. Djelomično izračunati tlak i puna viskoznost ne uklanjaju izostavljeni advektivni rad. Egzaktno se zatvara konačni model, ne kontinuumska PDE. Za polje |k|∞≤b, e, Φ, div U imaju potpore do 2b,3b,2b; pravilna Fourierova kvadratura sredine s Mgrid>5b točna je za sve neodrezane polinomne produkte ovoga reda. Za odrezani F_m nema konačnog točnog stupnja: pročišćuj koeficijente do 3b, jer Φ nema viših modova. Puna i maskirana verzija računaju se na istom polju; usporedi IBP, kontakt, komplementarni stress i puni PDE ostatak odvojeno od integracije vremena. Ne poništavati C_M umjetno. Postojeći SLOW-HIGH32 bez paddinga ostaje dijagnostika, ne dokazana visokofrekvencijska ograda.

### Arhivski replay: neovisna vremenska rafinacija 64³ (ne prostorna)
Run 49711049700, head a21d3ad9bcf1f9a0b04928cff1c652e3a5505e66. Jobovi 153131584608 i 153131584676 SUCCESS. Artefakti 16959857027 / 16961225243 preuzeti, SHA256 i CRC potvrđeni: 85953d7aa787203027f167eb1551e521e585ff1e3707093372cb611418c4a2eb i cc2c4b3e0efb8002667d47433fa8e808c50b97f5b3d0c01ea5e0ebd4907f5473. TG Re960 ν=.015, seed17, negativni predznak, 289+289 čvorova, 1479 / 2725 koraka. Ista mreža i putanja, ne dva neovisna fizikalna uzorka. Završni Y/Y0 11.35077874576 / 11.35077876864; E/E0 .905459674262 / .905459674232. |Δ(Y/Y0)|=2.2874e−8; puni energetski rezidual/E0 ≈7.2744e−7. Maksimalni normalizirani kontakt za faktor 1 ≈.02352924 (stopa), integrirani kontakt .0019087509836. Integrirani H_net^L −.1046044442804; H_net^T −.0599443660881, razlika −.0446600781923. Integral 2 IBP_high/R0 3.5330653e−7, niskog transporta .0465691824824. Neovisni replay provjerava H_L−H_T=2(IBP+C_M−low)/R0 na 578×3 čvorova, najveći apsolutni defekt 2.493e−14; nula iznad 1e−10 za tu aritmetičku relaciju, ne PDE. H_L≤0 na svih 289+289 čvorova za faktor 1. Pri L=ln2, dt/2: ΔE=1.286068086848, H_net^L=−.015808048656, H_net^T=+.022352662083, S=−.105719845359. Predznak visokog kanala može se razlikovati pri izboru dekompozicije. Puni fizički Abar=−.121527894015; numerička korekcija −.0007481080161, fizički/direct saldo različiti. Preko cijele putanje korekcija ≈−.016722009076, praktički ista pri dt/2; nije dokaz da je isključivo projekcija (postoje i kvadraturni defekti). 4+4 dosegnuta i 1+1 nedosegnuta interpolirana rekordna bloka; preklapajuće blokove ne zbrajati. RAW08 novih prozora nema, kršenja neodređena. Nema kontinuumskih certifikata.

PR433 otvoren, run 49502512752 2/2 SUCCESS. Svježi 72³ log: drugi prijelaz ΔE=.011101231246, B′ integral −.06923524255, pozitivni viskozni recovery +.001517850775, max B′ identitetski defekt 1.11e−16, max projekcijski .00547272565. Za glatko R³ uz ω=curl u, S=sym∇u, P=∫ω·Sω, X=||Δu||₂², F=P−νX, Y'=2F: P'=||Sω||₂²−∫ω·Hess(p)ω+ν∫(2Δω·Sω+ω·ΔSω), X'=2<Δ²u,N(u)>−2ν||∇Δu||₂², B'= (P'−νX')/Y²−4F²/Y³. Zadržava se +2ν²||∇Δu||²/Y², ne odbaciti. U maskiranoj dinamici potreban dodatni projekcijski rezidual.

GEOMETRIC23 14/14, EVENT26 12/12, UNIFIED25 17/17, IMPULSE24 10/10 završeni. SLOW-HIGH32 2/6 glavnih plus smoke; TG96 par aktivan, ABC64 par u redu. NS-SAT 49690745270 i lemma continuation 49714210020 SUCCESS. 213 workflow datoteka, 25 recentnih runova, 30 otvorenih PR-ova, #416, EXIT63_PENDING, 6.45R i CORE-SLOW-HIGH32-AUDIT pročitani. Oba izvorna 2.6 naslova pronađena u biblioteci; pregled starijih razgovora ciljano obnovljen, povijesni certifikati 2.03/2.22, plan 11.12 i puni EXIT binarni lanci nisu pronađeni. Nema punih polja novih CI ZIP-ova (samo skalari), native dispatch zasebnih modula nije izveden. Ne duplicirati aktivan posao. P0 ostaje univerzalni H_net+Dg ili nesumabilna cijena na proizvoljnoj R³ putanji. Za postojeći worker najprije dovršiti TG96/ABC64 parove, pa ako nedostaju polja ciljano sačuvati checkpointove radi auditnog paddinga; ne ponoviti široku matricu. Global R³ OTVORENO.


## 16.12.2026. · 6.47R — odrezano naprezanje i projekcijska korekcija

Polazište main 4ab8f3fafb7fddc17e2d93f00d5bdd06cdab15de, roditelj 6.46R; konkurentni [HALF-BAND audit](CORE-HALFBAND-PROJECTION33-AUDIT.md) očuvan. EGZAKTNO, validacijski dodatak postojećem P0, ne nova dokazna grana.

Na glatkom nestlačivom u na R³ s dovoljnim opadanjem ili periodički, neka e=|u|²/2, Q=∫e², Φ=eu, G=∫|∇e|², W=∫e|∇u|². U=u⊗u, F_m=(1−m/|u|)_+²U (nula u u=0, m≥0 prostorno konstantan), L_m=U−F_m. M_b je ortogonalni kubični Fourierov projektor |k|∞≤b, A=I, Π ili I−Π, Π Leray. Definiraj D_b^A(T)=⟨Φ,(I−M_b)A div T⟩. Integracija po dijelovima i komutacija daju D_b^A(T)=−⟨∇(I−M_b)AΦ,T⟩ i D_b^A(F_m)=D_b^A(U)−D_b^A(L_m).

Za s=|u|, |L_m|_F=s² za s≤m, inače 2ms−m²; stoga ||L_m||_4≤2m||u||_4. Iz ∇Φ=u⊗∇e+e∇u i Höldera ||∇Φ||_{4/3}≤||u||_4(√G+√(W/2)). Kubični M_b ima uniformnu L^p ogradu za 1<p<∞ (produkt intervalnih multiplikatora, Hilbertova/Rieszova ograda i modulacija, Fubini). A je omeđen na L^{4/3} (Rieszovi transformi za Π); neka C_A bude konstanta operatora (I−M_b)A, uključujući dimenzijsku konstantu za komponente tenzora, neovisna o b,m,u. Gradijent uklanja nulti mod. Nije dopušteno zamijeniti kubični projektor oštrom radijalnom kuglom u ovom L^p argumentu.

    |D_b^A(F_m)−D_b^A(U)| ≤ 4 C_A m √Q (√G+√(W/2)).

Oštrije a posteriori: ||L_m||_4 ||∇(I−M_b)AΦ||_{4/3}. Za u=M_b u, l=P_{|k|∞≤b/2}u, h=u−l, polinomni član zasebno zadovoljava |D_b^A(U)|≤||∇(I−M_b)AΦ||₂ (||u||∞+||l||∞)||h||₂, jer izostavljeni dio l⊗l nestaje iz derivacije. Nije točna ista tvrdnja o potpori nepolinomnog F_m. Za m=0 razlika je nula; za m≥||u||∞, F_m=0, razlika je cijeli polinomni rad. Dimenzija m√Q√G=L⁷/T⁵=[Q]/T. Referenca: M. Riesz; Ali Taheri, Function Spaces and Partial Differential Equations, vol. 1, pogl. 7, DOI 10.1093/acprof:oso/9780198733133.003.0007; na R³ jednodimenzionalna Hilbertova ograda uz Fubini.

Vremenska kompozicija: R₀=Q+Q₀, Q₀,Y₀>0, m=m₀√(1+Y/Y₀), 0≤w≤1, M=∫w m²dt, D=∫w 2ν(G+W)/R₀ dt. Q≤R₀ i √G+√(W/2)≤√(3/2)√(G+W) pa Cauchy–Schwarz daje

    ∫ w 2|D_b^A(F_m)−D_b^A(U)|/R₀ dt ≤ (4√3 C_A/√ν) √(M D).

Dopušten je b=b(t) jer ovo je točkasti rad, a ne derivacija pomičnog budžeta. E′=−νY daje ∫₀ᵀ m²dt≤m₀²(T+E₀/(νY₀)); [M]=[ν]. Za jednu istu glatku putanju prije mogućeg konačnog sloma, rekordnu težinu w_L i D(L)→∞, podjela [0,s] i [s,T) daje o(√D(L)), jer je prefiks uniformno konačan, a ∫_s^T m²dt→0. Ako je D(L) omeđen, amplitudni ostatak ostaje integrabilan. Za fiksni glatki prefiks i b→∞, jaka L^{4/3} konvergencija M_b i dominacija daju nestajanje izostavljenog amplitudnog rada. Ovo NIJE uniformna konvergencija proizvoljnih Galerkinovih putanja; uniformna integrabilnost Y ne slijedi samo iz ukupnog budžeta. Nema univerzalne ograde polinomnog D_b^A(U) ni H_net iz ove leme.

NUMERIČKI: ista analitička negativna kontrola HALF-BAND, b=7, modovi (4,−2,−2),(2,0,2),(4,0,4), û=(−1,−1,−1),(−1,−1,1),(−i,0,i), s konjugatima. N=48,64,96, m=0,.25,1,2,4,8, A=I,Π,I−Π: 54 kombinacije, max split defekt 3.553e−14; provjeren izračunljivi Hölder, ne univerzalna konstanta. Za A=Π,m=2: D_U=166/3, D_F=33.07982493,33.08535932,33.09660763; na 96 D_L=22.23672571 i izračunljivi bound 2157.003861. Razlika D_F 64→96 .0112483, nema intervalnog certifikata. Trenutna kvadratura, ne DNS.

SLOW-HIGH32 [run](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49711049700), head a21d3ad9bcf1f9a0b04928cff1c652e3a5505e66. Dva nova SHA/CRC provjerena skalarna ZIP-a, TG96 dt1 id 16963368437, SHA 9e88b3bddb87ed71df235fad0a524fe169b90b25104cf7380f01064e0bd74b09; ABC64 dt1 id 16964458136 SHA 404ae05503306db5901e94337ac95f2505e8da0cd5ea43eac18c540540d801e6. 578 novih čvorova, 1734 mosta i 1734 split provjere, max 4.8941e−14/4.8184e−14, 0 aritmetičkih odstupanja >1e−10. Faktor1 TG96 H_L=−.1126078810, H_T=−.0674132702, S=−.00343681774, numerički A=−.00944296093; ABC64 −.05115413848, −.03854030219, −.00008468712, +.00035146203. TG96 L=ln2 stvarna cijena 1.2747158586, H_L=−.01594754118, H_T=+.02222973258, S=−.10569317990, fizički Abar=−.12164072108, numerički −.00023636177. TG64→96 numerička korekcija −.01672200906→−.00944296093 (43.53% manja apsolutno), završni Y/Y₀ 11.35077875→11.57681861 (1.99% veći); inicijalna peak normalizacija ovisi o mreži, nije strogi fixed-input prostorni test. 7 dosegnutih i 3 nedosegnuta interpolirana bloka, ne zbrajati preklapanje. Maks. relativni energetski rezidual 7.463e−7. Nema punih polja ni kontinuumskih certifikata; iz skalarnih arhiva ne rekonstruirati novu projekcijsku ogradu. RAW08 novih prozora 0, kršenja neodređena.

P0 nepromijenjen: univerzalna ograda potpisanog visokog rada uz viskoznost ili nesumabilna cijena. SLOW-HIGH32 4/6 glavnih i smoke uspješni; TG96 i ABC64 dt/2 aktivni. Dovršiti postojeće parove, po potrebi sačuvati identičan Fourierov checkpoint i auditirati D_U,D_F,D_L i half-band rep na padded mreži >5b, bez ponavljanja široke matrice. PR433 otvoren, run 49502512752 i noviji 49536057698 po 2/2 uspješni; +2ν²||∇Δu||²/Y² u B′ ostaje. 213 workflow datoteka, 25 posljednjih runova, 30 otvorenih PR-ova, #416 i EXIT63_PENDING pregledani; oba naslova 2.6 pronađena u knjižnici. Plan 11.12 i izvorni EXIT certifikati 2.03/2.22 nedostaju; povijesni pregled nije iscrpan. Nije pokrenut zasebni native worker niti duplicirana DNS. Global R³ OTVORENO.

## 16.12.2026 · 6.48R — Fourierova ograda kvadrature odrezanog naprezanja (isti P0)

Baza 7a79640e38efd711b2a73797eb04c401e887c740; nastavlja 6.47R i [konkurentni audit](CORE-CLIPPED-QUADRATURE34-AUDIT.md). EGZAKTNO za fiksno periodičko stanje, NE novi kriterij regularnosti. Na torusu (2π)^3 s prostornim sredinama u je trigonometrijski solenoidalni polinom |k|∞≤b; m≥0 prostorno konstantan. F_m=(1−m/|u|)_+² u⊗u (nula kod u=0), Φ=|u|²u/2, B=∇(I−M_b)AΦ, A=I, Π ili I−Π. B ima potporu |k|∞≤3b. I=−mean(B:F_m), I_N uniformna kvadratura na N³ točaka, B računat bez aliasa. Za N>6b:

    |I_N−I| ≤ ||B||₂ sqrt(24ζ(2)+2ζ(4))/(N−3b)² · ||ΔF_m||₂.
    ||ΔF_m||₂ ≤ √5 ||∇u||₄² + 2 || |u| |Δu| ||₂.

Dokaz prve ograde: F_m∈H², pa Fourierova serija apsolutno konvergira u 3D Cauchy–Schwarzom. Razlika kvadrature je zbroj aliasa k+Nℓ, ℓ≠0, k u potpori B (predznak k može se zamijeniti). Svi indeksi su različiti jer N>6b. Primijeni Cauchy–Schwarz na (k,ℓ) s težinama |k+Nℓ|^{-2} i |k+Nℓ|². Za j=|ℓ|∞≥1 vrijedi |k+Nℓ|≥(N−3b)j; broj takvih ℓ je (2j+1)^3−(2j−1)^3=24j²+2. Parseval daje ||ΔF_m||₂. Pomak mreže mijenja samo faze. Za fizički torus duljine d, b indeks moda, faktor (d/2π)²; za integral umjesto sredine množitelj volumena. Dimenzija [u]^5/L.

Dokaz druge ograde: za s=|u|>m, n=u/s, h=s−m, λ=h/s∈[0,1], F_m=h²n⊗n. Za v=a n+v⊥, c=|v⊥|, matrica D²F_m[v,v] u bazi (n,v⊥/c) ima dijagonale 2a²+2λ(1−λ)c² i 2λ²c², izvan dijagonale (4λ−2λ²)ac; ostalo nula. Degeneracija c=0 izravno. Kvadrat Frobeniusove norme ≤4a⁴+10a²c²+(17/4)c⁴≤5|v|⁴. DF_m[v] ima normu ≤2s|v| jer su radijalni i tangencijalni dijelovi ortogonalni. Na s<m derivacije nula; na s=m>0 F i DF neprekidno iščezavaju, nema površinske delta-mjere, vrijede slabe W²,∞ ograde. m=0 je polinom, uključujući nule. Lančano pravilo za ΔF daje sumu D²F[∂iu,∂iu]+DF[Δu]; Minkowski daje tvrdnju. Ovo je pogreška prostorne kvadrature jednog stanja, ne pogreška evolucije, vremenske integracije, FFT zaokruživanja ni R³ certifikat.

Ista HALF-BAND33 kontrola: modovi (4,−2,−2),(2,0,2),(4,0,4) s koeficijentima (−1,−1,−1),(−1,−1,1),(−i,0,i) i konjugatima, b=7, A=Π, m=2. Egzaktne Gauss-racionalne konvolucije daju ||B||₂²=27572, ||∇u||₄⁴=138752, || |u||Δu| ||₂²=166144. Stroga racionalna gornja ograda aliasa 1928850/(N−21)² iz √27572<167, √(5·138752)<834, 2√166144<816, √(24ζ2+2ζ4)<7 (π<22/7). Za N=48,64,96,128 oštrija realna ograda iz formule je 2422.543,955.129,313.962,154.252; FP kvadrature 33.079825,33.085359,33.096608,33.094441. Stara midpoint ograda na 96³ ≈12388.66; nova ≈39.46 puta manja, ali preširoka za certifikat predznaka. 30000 slučajnih smjerova (FP) max Hessian omjer 2.01104<√5; dokaz ne ovisi o uzorkovanju. Nije nova putanja.

SLOW-HIGH32 run 49711049700, head a21d3ad9bcf1f9a0b04928cff1c652e3a5505e66: smoke i 6/6 evolucija uspješno. Dva nova za neovisni scalar replay artefakta TG96 dt/2 16964729138 SHA256 0e38283fe2a7abf9f53f1bda200189ceca13b366f55d58b22335349b5b5548ef; ABC64 dt/2 16966416303 SHA256 e9bdbf446dd53ebbf032344ba9e70291f67011800b33dd218c5063342e899823. ZIP CRC i hashovi provjereni. 578 čvorova, 1734 bridge i 1734 split provjera; max 3.3973e−14 i 4.8850e−14, nijedan iznad 1e−10. Maks relativni energetski rezidual 7.462494e−7. Samo scalar JSON, nema punih polja. 7 dosegnutih/3 nedosegnuta interpolirana bloka, 21 kombinacija reza, ne neovisni događaji. TG96 L=ln2: cijena 1.27471585896, H_L=−.01594754118, H_T=+.02222973258, S=−.10569317990. ABC64 L=.1: cijena .11063658186, H_L=−.00829143573, S=+.01134503465, Abar=+.00305381293. Negativni ukupni visokofrekvencijski saldo ne daje općenito negativan lokalni saldo. Numerička korekcija TG96 −.00944296094, ABC64 +.00035146203; dt/2 promjena ≤5.7e−12, nije nestala. Usporedba iste putanje s različitim dt, ne dodatna neovisna porodica.

PR #433 ostaje otvoren, run 49502512752 2/2 uspjeh. Ponovno čitani finalni logovi 60/72; na 72³ drugom udvostručenju signed B′ −.06923524255, pozitivni 2ν²W integral +.00151785078, projekcijski integral −.00002883336, endpoint odstupanje 1.47082e−7, max B′ identitetski defekt 1.11e−16; max trenutni tlačni projekcijski defekt .00547272565. Raniji arhiv, ne novi fizički test.

P0 nepromijenjen: univerzalna potpisana ograda H_net + spori ostatak uz punu viskoznost ili nesumabilna cijena na neograničenim rekordima. Validacijska lema ne povećava broj neovisnih dokaznih premisa. Tražiti puna sačuvana Fourierova stanja i istostanje padded kvadraturu, ne ponoviti dt testove. RAW08 novih prozora nije testirano, broj kršenja nepoznat. Globalni neforsirani R³ OPEN. Nema native dispatcha, novog DNS-a ni novog rasporeda. [Kontrolna točka](../evidence/HARMONIC-COST07/closure10_checkpoint.json). Lokalni reprodukcijski paket s izvornim ZIP-ovima, skriptama i SHA zapisom, binarni prijenos nije izvršen.


## 16.12.2026. — 6.49R: puna arhiva hold72 i polinomni alias (postojeći RECHARGE-CLOSURE10)
EGZAKTNO: kvadraturna ograda fiksnog trigonometrijskog polinoma; NUMERIČKI: arhivski T³ Galerkin replay, ne novi DNS; R³ OPEN.

Na [0,2π)³ koristimo srednje L² norme. U=u⊗u, F_m=(1−m/|u|)_+²U, L_m=U−F_m, m≥0 prostorno konstantan, nula kod u=0. u kubično bandlimited b, B=∇(I−M_b)A(|u|²u/2), A=Π ili I−Π, potpora |k|∞≤3b. I=−mean B:F_m. Za N>6b polinom B:U ima maksimalni indeks 5b; uniformna N³ kvadratura njegovog integrala nema aliasa. Pogreška I_N−I je samo kvadraturna pogreška B:L_m.

Za s=|u|>m, n=u/s, v=a n+v_perp, c=|v_perp|, δ=m/s, L_m=(2ms−m²)n⊗n. Derivacija DF_L[v] ima dijagonalu 2ma i izvan dijagonale (2m−m²/s)c; norma ≤2√2 m|v|. D²L_m[v,v] u bazi n,v_perp/c ima dijagonale −2δ(1−δ)c², 2δ(2−δ)c² i izvan dijagonale 2δ²ac. Kvadrat norme ≤20δ²c⁴+8δ⁴a²c²≤20δ²|v|⁴. Za s≤m, L_m=U pa DF≤2m|v| i D²≤2|v|². Prvi derivat kontinuiran na s=m>0, bez površinske delta-mjere; m=0 je L=0. Lančano pravilo: ||∇L_m||₂≤2√2 m√Y; ||ΔL_m||₂≤2√5 ||∇u||₄²+2√2 m√X, Y=||∇u||₂², X=||Δu||₂². Degeneracije c=0, a=0 slijede direktno; derivacije slabe.

h=N−3b, J≥1 cijeli. Alias indeksi k+Nℓ različiti su za različite parove k,ℓ zbog N>6b. Za j=||ℓ||∞≥1, |k+Nℓ|≥hj; broj pomaka 24j²+2. Za j≤J Cauchy–Schwarz s težinama |k+Nℓ|⁻¹, za j>J s |k+Nℓ|⁻². Parseval:
    
    |I_N−I| ≤ ||B||₂ [ √(24J+π²/3)/h · 2√2 m√Y
                     + √(24/J+2/(3J³))/h² · (2√5 ||∇u||₄²+2√2 m√X) ].

Koristimo Σj⁻²≤π²/6 i integralni test za repove. Apsolutna konvergencija slijedi iz H² u tri dimenzije. Minimum sa 6.48R; pri m=0 polinomna kvadratura točna u realnoj aritmetici. Za fizički torus duljine d faktori d/(2π) i kvadrat uz gradijent i Laplacian; sredine nisu fizički R³ integrali. N→∞ za isti polinom nije granica DNS-a. Nema uniformne vremenske ograde ni certifikata predznaka.

**Arhiva i reproducibilnost.** PR433 run 49502512752, artefakt 16858375545, ZIP SHA256 86e31e4d2158b7ccde2254780942ff0ac424a9ee454e1d437d45e3e2c6ffeb10, states SHA256 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3. hold72 b=23 ν=.0025 dt=.0125 eps=.2 T=4, 161 pohranjen kompleksni Fourierov zapis, norm='forward', oblik (161,3,47,47,24), rFFT. Isti polinomi u prvim uzorkovanim Y+.1=2/4 puta početne vrijednosti (indeksi 85,147, t=2.125,3.675) podignuti na 144³ i 192³, oba >6b. Iz Φ izračunati A, komplement M_b, zatim −mean B:F_m za m=0, ν√(Y0/(2E0))√(1+Y/Y0), .5. 24 kombinacije, max split defekt 5.294e−21, E,Y jednaki arhivi u FP. t=3.675 m dinamičan transverzalni rad −4.3769757898e−7 (192³), promjena 144→192 3.1742e−12. Nova ograda 0.00036467894024 prema staroj 0.00069540707791 (−47.56%); na 144³ −59.16%. I dalje preširoka za certifikat predznaka; FFT i evaluacija ograde u FP, ne intervalno. Ovaj test ne predstavlja novu putanju. Kod fixed_state.py, bound.py i JSON u lokalnom reprodukcijskom ZIP-u.

**Jedinstveni ledger iste putanje.** 41/161 stanja (svako četvrto, dijagnostički dt=.1); parni T_ij na 6 stanja (t=0,.8,1.6,2.4,3.2,4). Dva puna prolaza prekinuta vremenskim ograničenjem. Neto 41-čvorna kvadratura iz rotacijskog RHS-a, advektivni RHS neovisno na 6 stanja. E0=.51, E4=.4863996130783, razlika .0236003869217, rezidual Simpson −4.275e−10. Disjunktni pojasevi [0,2),[2,4),[4,8),[8,∞). Neto prijenos −.207425573379,+.173604164897,+.031750715075,+.002070693408; disipacija .010319286957,.010292762995,.002582326027,.000406010515; konačna zaliha .292255110768,.163311437092,.029168372036,.001664693182; max rezidual 3.519e−8. [2,4) pozitivan neto dotok .1833790968 i povrat .0098472286 (piecewise linear, ne Simpson). T_ij antisimetrija i redni zbroj max 2.776e−17, neovisna advektivna/rotacijska RHS max 4.555e−16; kumulativni parni neto redak razlikuje se do .003879 od 41-čvorne kvadrature, ne koristiti kao preciznu vremensku bilancu. Nema dvostrukog brojanja repova.

RAW08: 93 uzorkovana pozitivna Z prozora (K2:78, K3:15), S_sampled_endpoint=.0960901011,.0442364365; 0/93 iznad uvjetnog praga .116333027, 13 gotovo praznih opažanja; K4/8/16 bez pozitivnih prozora (S neodređen); nema opaženog q prijelaza 1/16→1/4, niti punih pozitivnih viskoznih prozora. Max P memorijski rezidual 3.214e−5. Kontinuumskih certifikata 0; kontinuumska kršenja nepoznata. Prethodnih 7301 prozora ne zbrajamo kao neovisne putanje. Interpolirani gubici Y+.1 udvostručenja .0073357977433 i .0124033530161; razlikovati od neodrezanog Y u PR433. PR433 B' audit i pozitivan 2ν²W ostaju nepromijenjeni.

**Sinteza:** P0 ostaje univerzalna kontrola potpisanog visokog rada uz viskoznost ili nesumabilna cijena. Nova lema samo pouzdanija dijagnostika, bez nove neovisne dokazne premise. Paralelni CORE-PHASE-LATTICE35-AUDIT, CORE-TRANSFER-PHASE-P0-BRIDGE i CORE-SPATIAL-TRANSFER-DENSITY-P0-AUDIT očuvani, zadnji most uvjetan. SLOW-HIGH32 6/6 + smoke uspješno; PR433 oba povijesna replay joba uspješna, PR otvoren i konfliktan. Nema novog dispatcha, punih SLOW-HIGH32 polja, povijesnih EXIT certifikata ni iscrpnog arhivskog pregleda. Izvorni 2.6 očuvan. R³ OTVORENO.


## 16.12.2026 — RECHARGE-CLOSURE10: rekordni ponderirani višak fazne memorije

EGZAKTNO: agregatna nejednakost i redukcija postojeće 6.37R/6.38R rekordne cijene, na glatkom neforsiranom R³ NS prefiksu. UVJETNO: nastavak. NUMERIČKI: novi izračun iz 41 prethodno spremljenog T³ dijagnostičkog čvora, bez nove evolucije. Global R³ OPEN. Nastavlja CORE-TRANSFER-PHASE-P0-BRIDGE i 6.49R; nije zasebna kampanja niti tvrdnja bibliografske novosti. Pri pregledu zadnji commit 44efd76bc6e80a470d4abec6633ff59b65280058 (dovršeni spatial relaxation/impulse log audit), očuvan.

### Ista potpisana memorija, ali dopušteni lokalni viškovi

E=||u||₂²/2, Y=||∇u||₂², E′=−νY, F_K=||P_{≥K}u||₂²/2, G_K=||∇P_{≥K}u||₂², J_K=⟨P_{≥K}u,N(u)⟩. Za fiksni K, F_K′=J_K−νG_K. Egzaktno za svako t na glatkom prefiksu:
    M_K(t)=F_K(t)−exp(−2νK²t)F_K(0)
          =∫₀ᵗ exp(−2νK²(t−s)) [J_K−ν(G_K−2K²F_K)] ds.
Dodatni viskozni gubitak je nenegativan. M_K može imati oba predznaka. Nije RAW08 S_K, niti čisti nelinearni rad bez viskoznosti.

K_j=2^j K_0, β=4/3, fiksiraj 0<ρ<2^(−β), definiraj isti trenutak (ne supremume različitih trenutaka):
    ε_j(t)=[M_{K_j}(t)−ρF_{K_{j−1}}(t)]_+, j≥1,
    Zβ(t)=Σ_{j≥1} K_j^β ε_j(t),
    Sβ(t)=Σ_{j≥0} K_j^β F_{K_j}(t).
Za svaki konačni J, F_j≤exp(−2νK_j²t)F_j(0)+ρ F_{j−1}+ε_j. Množenjem s K_j^β i zbrojem, zatim Tonellijem/monotonim limesom:
    (1−ρ 2^β) Sβ(t)≤K_0^β E_0+Σ_{j≥1}K_j^β F_j(0)+Zβ(t).
Početni zbroj konačan jer F_j(0)≤Y_0/(2K_j²) i β<2. Za |ξ|≥K0 vrijedi Σ_{K_j≤|ξ|}K_j^β≥(|ξ|/2)^β; za |ξ|<K0 kontrola E_0. Dakle ||Λ^(2/3)u||₂²≤C_ρ(D0+Zβ), D0=K0^β E_0+Y_0 K0^(β−2)>0 za netrivijalno početno polje. Dimenzije D0,Zβ=L^(11/3)/T². Nulti slučaj trivijalan. Nema dijeljenja praznim repovima. Veći pojedinačni omjeri nisu zabranjeni: njihov ponderirani višak ulazi u Zβ, bez pretvaranja u zasebnu kinetičku disipaciju. Zβ≤Sβ jer 0≤ε_j≤F_j.

### Izravna kompozicija s postojećim energetskim bankrotom

Q=||u||₄⁴/4. Sobolev Hdot^(3/4) i interpolacija između 2/3 i 1 daju Q≤C||Λ^(2/3)u||₂³ sqrt(Y)≤C(D0+Zβ)^(3/2) sqrt(Y). U već izvedenoj 6.37R ogradi b=(P−νX)/Y²≤C_* Q²/(ν⁷Y) stoga
    b≤C_b (1+Zβ/D0)^3, C_b=C(ρ)D0³/ν⁷.
C_b ovisi o početnim podacima, K0,ν,ρ i valjanim R³ Soboljevljevim konstantama, ne o rekordnom indeksu. Na dosegnutim rekordima r=log(max Y/Y0), τ(r)=prvo dosezanje, b>0 a.e. po razini. Za stvarni D(L)=E(τ(L))−E(τ(2L)), prethodni rekordni sat daje
    D(L)≥c ∫_L^(2L) (1+Zβ(τ(r))/D0)^(-3) dr
        ≥c L exp(−3 A_L),
    A_L=(1/L)∫_L^(2L) log(1+Zβ(τ(r))/D0) dr, c=ν/(2C_b)>0.
Jensen na konačnom bloku. Dovoljno je dokazati A_L≤(1/3)log L+C na neograničenom nizu dosegnutih L s uniformnim C; tada D(L)≥c exp(−3C)>0, suprotno D(L)→0 iz konačnog E na hipotetskom konačnom slomu. Ne mora se dokazati kontrakcija svake skale ni uniformna omeđenost Zβ. Nužno pri hipotetskom slomu A_L−(1/3)log L→+∞. Ova blokovska meta slabija je od zahtjeva uniformnog Zβ, nije dokazana. Egzaktno iz osnovnog budžeta već slijedi ∫₀ᵀ Zβ dt≤∫Sβ dt≤C K0^(β−2)E0/ν, koristeći F_j≤Y/(2K_j²); vremenska L¹ kontrola ne daje automatski logaritamski prosjek po rekordima. Ovo identificira istu nezatvorenu dinamiku, ne dokaz regularnosti. Dimenzije C_b=T/L³, c=L⁵/T². T³ sredine se ne prenose na R³ konstante.

### Stvarni arhivski replay (bez novih polja)

Ulaz lokalni DRNAS_RECHARGE_CLOSURE10_6_49R_reprodukcija.zip, SHA256 71446e0e8def0b0065eea899305da5b753314d6db29b915c4d82a898cde4d948, CRC valjan; član ledger.json, state SHA 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3 (isti hold72, artefakt 16858375545 iz postojeće grane #433). 41 uzorkovani čvor 0..4, korak dijagnostike .1, ν=.0025. F1=RAW K2 B; F2,F4,F8 zbrojevi disjunktnih pojaseva, G i J analogno. Za odabrani testni ρ=.25, β=4/3, maksimalni M_K/F_{K/2}(t) na aktivnim uzorcima K2=.4035137340, K4=.1588150313, K8=.05399051862; broj iznad .25 redom 15/41, 0/40, 0/39 (prag aktivnosti parent>1e−12 E0). Omjeri M_K^*/F_{K/2}^* .3869485598,.1562403815,.05399051862; nisu isti kao istovremeni omjeri. Truncirani Zβ za j=1..3 max .189083185014, završni .182800934774, D0=1.53, max Zβ/D0=.123583781055. Konačna agregatna aritmetička ograda 0 pozitivnih defekata na 41 čvoru; ne znači test svih skala. Neovisna Simpsonova kvadratura potpisane memorije na 41 čvoru daje max apsolutni rezidual K1/2/4/8 =1.12322e−7/1.07138e−6/2.10577e−7/1.53028e−7; pri poduzorkovanju na 21 čvor najveći 1.70715e−5, na 11 čvorova 2.70185e−4 (kvadraturna osjetljivost, NE evolucijski dt refinement). E loss .0236003869217, rezidual −4.27477e−10 iz starog ledgera; ne brojiti kao novu fizikalnu putanju. Nema novih RAW08 prozora, kontinuumskih certifikata niti neovisne provjere svih 161 punih Fourierovih stanja u ovom koraku. Stvarna arhiva 391 MB nije dostupna u lokalnom sandboxu ovog koraka, samo provjereni 6.49R dijagnostički ZIP. PR433 ostaje otvoren, SLOW-HIGH32 6/6 plus smoke SUCCESS. Lokalni phase_memory.py SHA256 ca38714f97af48794aeaaf5eb06de2b09d052466de98590d240a2fbf9fcc3805, phase_memory.json 8e3c96d837f92653c7425f680e8908d6e6d9135f692611c6a56fe8951e842682; reprodukcija iz ledger.json: za svaki K izračunati M=F−exp(−2νK²t)F[0], source=J−ν(G−2K²F); Simpson na svakom prefiksu s eksponencijalnom težinom, zatim ε i ponderirani konačni zbroj. Nema tvrdnje o udaljenom prijenosu tih dviju lokalnih datoteka.

Sinteza: postojeći CORE final-log audit navodi 53/53 krajnji pad Q i 52/53 rast Veff u povezanim granama, te 10/10 NS–heat parova s većim Veff u NS; nije neovisni univerzalni dokaz. Sada je precizna obveza unutar P0 ograničiti rekordni log-prosjek viška stvarne potpisane memorije. Ne pokretati duplicirane kampanje. Bez nove kumulativne PDF verzije, rasporeda ili native dispatcha u ovom ad hoc koraku. Global R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: egzaktna dinamika aktivnog viška i koercivno viskozno prigušenje

EGZAKTNO na glatkom neforsiranom R³ prefiksu s ν>0 i dovoljnim Soboljevljevim normama; također na fiksnom periodičkom spektralnom modelu uz njegove konzistentne bilance. UVJETNI kriterij nastavka, NUMERIČKI replay starih čvorova. Isti P0, bez nove kampanje. Baza 587eaf3b8c1680d7322171b3c772693a1b9aee76; konkurentni CORE-ENERGY-BRIDGE-CELL01 (2a5b80d55d7f02be4a712e49b1c08b42f82da494) očuvan, njegove 5 evolucija nisu novi test ovog koraka. Ne tvrdi se bibliografska novost.

### 1. Aktivna bilanca sa svim viskoznim članovima

Neka F_j=||P_{≥K_j}u||₂²/2, G_j=||∇P_{≥K_j}u||₂², J_j=⟨P_{≥K_j}u,N⟩, K_j=2^j K0, β=4/3, 0<ρ<2^(−β), λ_j=2νK_j². F_j′=J_j−νG_j. Definiraj a_j=e^(−λ_j t)F_j(0), g_j=F_j−ρ F_{j−1}−a_j, ε_j=[g_j]_+, Z=Σ_{j≥1}K_j^β ε_j. Postavi U_j=J_j−ρ J_{j−1}, E_ann=F_{j−1}−F_j, G_ann=G_{j−1}−G_j. Egzaktno

    g_j′ + λ_j g_j = U_j − ν V_j,
    V_j = (1−ρ)(G_j−2K_j²F_j) + ρ(2K_j² E_ann−G_ann) ≥ 0.

Prvi zagradjeni član je nenegativan na repu |ξ|≥K_j, drugi na disjunktnoj ljusci K_{j−1}≤|ξ|<K_j (Parseval). Izvod: oduzmi ρ puta roditeljsku bilancu i a_j′, dodaj λ_j g_j; toplinski inicijalni član se poništi. Pozitivni dio je apsolutno kontinuiran, ε_j′=1_{g_j>0}g_j′ a.e., uključujući nultu razinu. Z(0)=0. Nema resetiranja na obnovama niti dijeljenja praznim repovima. Za svaki konačni zbroj i u limesu na dovoljno glatkom kompaktnom prefiksu (apsolutno sumabilne težinske bilance iz visokih Soboljevljevih normi):

    Z′ = J_active − D_active,
    J_active = Σ K_j^β 1_{g_j>0} U_j,
    D_active = ν Σ K_j^β [2K_j² ε_j + 1_{g_j>0} V_j] ≥ 0.

Ovo je bilanca ponderiranog VIŠKA, ne ukupna kinetička disipacija; ugniježđene repove ne brojiti kao neovisni E. J_active može imati oba predznaka. [Z]=L^(11/3)/T², [D_active]=[Z]/T na R³. Oštar rez samo L²/Parseval, bez nedopuštenih Lp multiplikatorskih tvrdnji.

### 2. Koercivni gubitak, neovisan o broju skala

ε_j≤(1−ρ)F_j≤(1−ρ)E. Za bilo koji realni k>0,
    Σ_{K_j≤k} K_j^β ε_j ≤ (1−ρ)E k^β/(1−2^(−β)),
    D_active ≥ 2ν k² Σ_{K_j>k} K_j^β ε_j.
Za Z>0 odaberi k^β = θ Z(1−2^(−β))/[(1−ρ)E], θ=2/(β+2) (maksimizira (1−θ)θ^(2/β)). Slijedi
    D_active ≥ κρ ν E^(−2/β) Z^(1+2/β),
    κρ = [2β/(β+2)] [2/(β+2)]^(2/β) [(1−2^(−β))/(1−ρ)]^(2/β).
Za β=4/3, ρ=1/4, κρ≈.2681406647253962, Z′≤J_active−κρ ν Z^(5/2)/E^(3/2). Vrijedi i za proizvoljan konačni dyadički prefiks s njegovim Z, bez pretpostavke monotone putanje. Z=0 trivijalno, E=0 daje nulto polje; k se ne mora poklapati s mrežom. Nije dokaz da neto J_active podliježe ovoj ogradi. Smanjenje E pojačava donju ogradu pri fiksnom Z.

### 3. Zajednička fizička i rekordna vremenska kontrola

Iz Sβ=Σ_{j≥0}K_j^β F_j, Parseval i geometrijski zbroj daju Sβ≤[2(1−2^(−β))]^(−1)∫|ξ|^β |û|². Hölder između 2E i Y te Z≤Sβ daju za β=4/3
    Z^(3/2)≤sqrt(E) Y/[2(1−2^(−β))^(3/2)],
    ∫_s^t Z^(3/2) dτ ≤ [E(s)^(3/2)−E(t)^(3/2)]/[3ν(1−2^(−β))^(3/2)].
Egzaktna posljedica E′=−νY, bez dodatne premise. Može se dodatno množiti desnu stranu s (1−ρ)^(3/2) koristeći ε_j≤(1−ρ)F_j; numerički replay dolje koristi slabiju ogradu. Fizičko vrijeme nije rekordno vrijeme: ∫Z^(3/2)dt konačan ne implicira A_L≤log L/3+C. Negativna skalarna kontrola Y=(1−t)^(−3/4), E′=−νY s E0>4ν, Z/D0=(1−t)^(−1/12)−1, b=Y′/(2Y²)=(3/8)(1+Z/D0)^3; integral Z^(3/2) konačan ali log(1+Z/D0)=r/9 i A_L=L/6. Nije NS putanja niti protuprimjer NS regularnosti.

Za R=D0+Z (D0>0 iz prethodnog mosta), A_L=1/L∫_L^{2L}log(R(τ(r))/D0)dr. Egzaktno Fubini daje
    A_L=∫_0^{τ(2L)} w_L(t) [J_active−D_active]/R dt,
    w_L=max(0,min(1,(2L−r(t))/L)), r(t)=log(max_{s≤t}Y(s)/Y0).
Dovoljno je dokazati ∫ w_L [J_active−κρν E^(−3/2)Z^(5/2)]/R dt ≤ (log L)/3+C na neograničenom nizu dosegnutih L. Jači točkasti uvjet nije nužan. Stvarna bilanca i prethodna D(L)≥cL exp(−3A_L) zatvaraju sve ostale korake; vremenska ograda potpisanog napajanja ostaje OTVORENA. Ne zamijeniti potpisani rad apsolutnim bez kontrole gubitka. Nema proglašenja globalne regularnosti.

### 4. Arhivska provjera

Stvarno izveden lokalni replay renewal.py SHA256 29a4fbb43a5a8ecdcd7c6f1c665cf7e0ce9522fbd9cd32540b070988a1d1151f, renewal.json SHA256 2c386bd51544bf31a3924a907508d12be0997c2ebddb37ecf18755f3a86917af. Ulaz 6.49R reprodukcijski ZIP SHA 71446e0e8def0b0065eea899305da5b753314d6db29b915c4d82a898cde4d948, CRC OK, state SHA 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3, PR433 hold72, 41 prethodno uzorkovani T³ čvor, ν=.0025, ρ=.25, β=4/3. Nije nova evolucija. Maks aritmetički defekt g′ identiteta 1.0842e−17; V_j, obje spektralne razlike nenegativne na svim 123 kombinacijama skala/čvora. Koercivna donja ograda na 15 aktivnih čvorova: nijedno uzorkovano prekoračenje, najmanji D_active/donja ograda ≈545.13 (ograda preširoka za dokaz ravnoteže). U jedinicama periodičkih sredina Simpson ∫Z_trunc^(3/2)=.0767425954, desna ograda 7.112184739; nisu R³ fizički integrali.

K2: interpolacija g kubičnim Hermiteom s RHS nagibima, neovisni kubični splajnovi U,V. Interpolirana aktivacija t≈2.541086763, pozitivni U integral .08100078263, povrat .001111645785, νV .005798468279, λ ε .001546137026, završni ε=.07254459904, rezidual .00000006750464. Osnovno + dodatno prigušenje čine ≈9.19% neto U, nije prevladalo dovod na ovom prozoru. K4/K8 nemaju pozitivne pohranjene čvorove; interpolirani sitni rani pozitivni režnjevi ovise o poduzorkovanju i gotovo praznim repovima, NE potvrđeni događaji. Sve tri skale ponderirani saldo rezidual 2.34053e−7 (41 čvor), 3.97817e−6 (21), 2.41864e−5 (11). To je osjetljivost dijagnostičke interpolacije/kvadrature, ne evolucijski dt refinement. Ponderirana bilanca 41 čvor: neto J=.201307948302, dodatni νV=.014611226304, osnovni .003896021277, Zfinal=.182800934774. Stari fizički E gubitak .0236003869217, rezidual −4.27477e−10; ne zbrajati sa Z. Bez novih RAW08 prozora, broj kontinuumskih kršenja nepoznat, kontinuumski certifikati 0. Puna 161-stanja arhiva nije lokalno dostupna; ne tvrdi se da je ponovno obrađena.

Konkretni P0 cilj: gornja ograda potpisanog J_active naspram egzaktne disipacije kroz rekordne prozore; korisnija od postulata trajno negativnog toka. Konkurentni ćelijski pilot pokazuje R_h oba predznaka te m=4/m=8 ovisnost, u skladu s odlukom zadržati neto predznak; ne miješati ćelijske i spektralne budžete. Bez nove DNS/CI kampanje, native dispatcha, novog rasporeda ili umjetne kumulativne PDF verzije. Ovo je ad hoc nastavak korisnika, ne duplikat satnog izvještaja. Global R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: kontrola nelinearnog izvora preko aktivnog prigušenja i kritičnog repa

EGZAKTNE analitičke ograde na glatkom neforsiranom R³ prefiksu; UVJETNA blokovska meta nastavka; NUMERIČKI replay starih T³ čvorova. Ista dokazna obveza P0, bez tvrdnje bibliografske novosti. Baza prethodnog izvoda 4996e3be52568656dd1206320e670d1cd288a4ab; pri svježem pregledu HEAD 9d21eac7d6051fec718cf81c23a790a03a02521c, paralelni CHECKPOINT37 i NETWORK02 očuvani, ne duplicirati njihovo izvršenje.

### 1. Zašto pooštriti prag

Zadržavamo definicije prethodnog izvoda K_j=2^j K0, β=4/3, a_j=exp(−2νK_j²t)F_j(0), ε_j=[F_j−ρ F_{j−1}−a_j]_+, Z=Σ_{j≥1}K_j^β ε_j, J_active i D_active (nenegativan) te Z′=J_active−D_active. Nova dovoljna postavka je 0<ρ<2^(−γ), γ=β+2=10/3; konkretno ρ=1/16. To je novi izbor parametra istog funkcionala, ne isti Z kao za ρ=1/4, niti RAW08 funkcional. Nije nužan prag regularnosti.

Neka S_γ=Σ_{j≥0}K_j^γ F_j. Iz F_j≤ρF_{j−1}+a_j+ε_j i D_active≥2νΣ_{j≥1}K_j^γ ε_j slijedi za konačne prefikse pa monotonim limesom:

    (1−ρ 2^γ) S_γ ≤ K0^γ E0 + Σ_{j≥1} K_j^γ a_j + D_active/(2ν).

Na svakom fiksnom t≥t0>0 toplinski početni zbroj omeđen je samo E0,K0,ν,t0 (eksponencijalni rep). Za H=||Λ^(5/3)u||₂², Λ=sqrt(−Δ), disjunktne ljuske daju
    H ≤ 2K0^γ E + 2(2^γ−1)S_γ
      ≤ H_* + C_ρ D_active/ν,
    C_ρ=(2^γ−1)/(1−ρ 2^γ).
Prva nejednakost slijedi zbrojem 2(2K_j)^γ(F_j−F_{j+1}) i doprinosom |ξ|<K0; teleskopiranje, rubni rep nestaje za glatko polje. H_* konačna vremenski uniformna konstanta na [t0,T), iz gornjeg toplinskog zbroja i E0. Za ρ=1/16 C_ρ≈24.53621576 i 1−ρ2^γ≈.3700394751. [H]=L^(5/3)/T², [D_active/ν]=[H]. Na t=0 može se uzeti konačan početni H ako je u0 dovoljno gladak.

Oštrina PRAGA ovog algebarskog argumenta, ne NS praga: za ρ≥q=2^(−γ) konstruiraj konačni niz F_j=q^j (0≤j≤N), F_{N+1}=0, K0=1 u fiksnim jedinicama, a_j≥0. Sve ε_j=0, aktivna disipacija 0; S_γ=N+1. Niz se može realizirati glatkim solenoidalnim Fourierovim paketima s konjugiranom simetrijom unutar disjunktnih otvorenih ljuski, s masama F_j−F_{j+1}; E=1, Y≤2Σ4^(j+1)(F_j−F_{j+1}) uniformno konačan jer 4q<1, H raste barem 2(1−q)N. To nije putanja NS s istim početnim podatkom. Dokazuje samo da E,Y i neaktivnost viška uz stari prag ne kontroliraju višu normu algebarski. Posebno ne odbacuje prethodnu valjanu ρ=1/4 ogradu za H^(2/3).

### 2. Puni nelinearni operator i kritični rep

Na glatkom kompaktnom prefiksu u R³, s=β/2=2/3, uvedi W(t,ξ)=Σ_{j≥1} K_j^β 1_{g_j>0}(1_{|ξ|≥K_j}−ρ 1_{|ξ|≥K_{j−1}}). Za oba nenegativna zbroja vrijedi geometrijska ograda, pa |W|≤|ξ|^β/(1−2^(−β)) jer ρ2^β<1. J_active=⟨Wu,−Π div(u⊗u)⟩ (realni L² produkt), Π Leray. Parseval:
    |J_active| ≤ (1−2^(−β))^(-1) ||Λ^(s+1)u||₂ ||Λ^s(u⊗u)||₂.
Ne koristi se Lp omeđenost oštrog radijalnog multiplikatora. Homogeno frakcijsko Leibnizovo pravilo (Grafakos–Oh, The Kato-Ponce Inequality, DOI 10.1080/03605302.2013.822885) i R³ Soboljevljeva ulaganja L³←Hdot^(1/2), L⁶←Hdot¹ daju |J_active|≤C_β ||Λ^(1/2)u||₂ H. Sve konstante C u analitičkoj ogradi ostaju dokazano konačne, bez izmišljene numeričke evaluacije.

Jači lokalizirani oblik: za fiksni M>0, l=P_{|ξ|<M}u, h=u−l, a_M=||Λ^(1/2)h||₂. U⊗U=h⊗h+l⊗u+h⊗l. Visoki-visoki član daje ||Λ^s(h⊗h)||₂≤C a_M sqrt(H); za ostale članove Leibniz i Fourier Cauchy daju ||l||∞≤C M^(3/2)sqrt(E0), ||Λ^s l||∞≤C M^(s+3/2)sqrt(E0). Prethodni momentni most za isti pooštreni ρ daje ||Λ^s u||₂²≤C_ρ' R, R=D0+Z, D0>0. Zato niski članovi ≤C_M sqrt(R), gdje konstanta ovisi o M,E0,D0,ρ, ne o rekordnom indeksu. Slijedi
    |J_active|≤C a_M H + C_M sqrt(HR)
               ≤ (c_ρ a_M/ν + 1/4)D_active + C a_M H_* + B_M R.
Zadnja nejednakost: H≤H_*+C_ρ D_active/ν, sqrt(x+y)≤sqrt(x)+sqrt(y), Young za sqrt(D_active R), R≥D0; c_ρ=C C_ρ ne ovisi o M, B_M ovisi o M,ν,t0,E0,D0,ρ. [a_M]=[ν]=L²/T, [J_active]=[Z]/T. Ne tvrdi se da je a_M univerzalno mali; fiksni M ne smije se potajno zamijeniti vremenski promjenjivim bez kontrole B_M.

### 3. Jedna preostala potpisana obveza, ne nova kampanja

Iz Z′=J_active−D_active:
    (log R)′ ≤ (c_ρ a_M/ν−3/4) D_active/R + B_M + C H_* a_M/R.
Posljednja dva člana integrabilna su na [t0,T) za konačan hipotetski T: a_M≤(2E0 Y)^(1/4), ∫Y dt≤E0/ν, R≥D0. Početni glatki prefiks [0,t0] doprinosi konačnom C. Raniji Fubini s istim rekordnim w_L i A_L=mean_[L,2L] log(R(τ(r))/D0) daje
    A_L ≤ C_(M,T,u0,ν,ρ,t0) + ∫_{t0}^{τ(2L)} w_L (c_ρ a_M/ν−3/4) D_active/R dt
za dosegnute blokove s τ(2L)≥t0. Dovoljno je dokazati gornju ogradu zadnjeg POTPISANOG integrala ≤(log L)/3+C na neograničenom nizu dosegnutih L. Jači dovoljan oblik zamjenjuje zagradu pozitivnim dijelom. Tada prethodna D(L)≥c L exp(−3A_L) isključuje konačan H¹ slom. Ovaj korak je uvjetna redukcija izvora na kritični visoki rep i normalizirano prigušenje; ne dokazuje tu vremensku ogradu. Uniformno mali a_M za neki fiksni M je jači poznati tip kritičnog kriterija, ne dokazana posljedica E′. E kontrolira ∫a_M dt, ali ne produkt s D_active/R. NS skaliranje u_λ=λu(λx,λ²t) čuva Hdot^(1/2) i smanjuje E s λ, što dodatno upozorava protiv zaključka iz same konačne energije. Global R³ OPEN.

### 4. Lokalni reproducibilni replay

Ulaz postojeći 6.49R reprodukcijski ZIP SHA256 71446e0e8def0b0065eea899305da5b753314d6db29b915c4d82a898cde4d948, CRC OK, state SHA 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3 (hold72 PR433); 41 prethodno uzorkovani čvor 0..4, ν=.0025, prostorne sredine T³. Usporedba ρ=.25 i .0625 na K=2,4,8: aktivni čvorovi 15,0,0 naspram 25,9,0 (svi roditelji na tim čvorovima >1e−12 E0). Za .0625 Zfinal=Zmax=.5313418153165; 41-čvorna Hermite/spline interpolacija aktivnih intervala daje ponderirani J=.5731382349038, D=.04179656802541, rezidual 1.4843811e−7. Poduzorkovani 21/11 čvorova reziduali 3.50386e−6/−9.07407e−6; bez novih dt evolucija. Izravna Simpsonova kvadratura neglatke aktivne maske ima rezidual .005557, zato nije zamjena za aktivne intervale. Dva interpolirana pozitivna podintervala na skali bez pozitivnog čvora, nisu potvrđene aktivacije. Max točkasti identitetski defekt 1.1493e−17. Konačni TRUNCIRANI S_γ (K1/2/4/8) 7.280343563, izračunljiva gornja ograda 27.978938945; nula pozitivnih defekata na 41 čvoru samo za tu konačnu sumu, ne za H svih modova. Iz 6 postojećih parnih T matrica neovisna rekonstrukcija J_active preko razlika težina i antisimetrije, max defekt 5.5511e−17. Kritični rep iz istih F_K,G_K: sqrt(2K F_K)≤a_K≤(2F_K G_K)^(1/4); na završnom čvoru K2 [.8812366,1.1359679], K4 [.4966533,.5764356], K8 [.1632026,.1844923], periodičke sredine, bez prijenosa R³ konstanti ili usporedbe s neizračunatim c_ρ. Algebraic negative control N=8/16/32/64 Sγ=9/17/33/65, Z=0, Y gornja ograda ≤11.947779 u normalizaciji K0=1. Nije NS evolucija. Fizički stari gubitak E=.02360038692173222 (ne zbrajati sa Z), rezidual −4.27477e−10. Lokalni source_audit.py SHA256 c7b4ff31de24dd94d4ee917462a7aeeb0bfdf6cd34cfd9f7f495f356d636b399, source_audit.json a8b481f7e493214cfd4a146a15c4b20961e5f6a4a6176df684bcd9921a7dff0e, reproducirati pozivom python source_audit.py <6.49R zip> <output json>. Nema novih RAW08 prozora, kontinuumskih certifikata, novih punih polja ili DNS evolucija; broj kontinuumskih kršenja nepoznat. Ad hoc korisnički nastavak, bez zasebnog native dispatcha, novog rasporeda, PDF verzije ili duplikata satnog e-maila. Daljnji P0: kontrolirati potpisani kritični višak ponderiran stvarnim prigušenjem, ne forsirati monotoni pad. R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: trajanje kritičnog napajanja i ponderirani broj obnova iz punog nelinearnog operatora

EGZAKTNO na glatkom opadajućem neforsiranom R³ NS prefiksu, ν>0. UVJETNI kriterij nastavka, NUMERIČKI replay starih periodičkih čvorova. Ista postojeća P0 obveza. Baza 821e9387041da6ead07dcc7ee00889b1196505a5; neposredno prije upisa pregledan HEAD dd82089c56d3b0fd4afe05d8ad7893df23083144, paralelni rad na radijalnom toku/impulsnom modelu ostaje očuvan, nije neovisni dokaz ove leme. Bez tvrdnje bibliografske novosti.

### 1. Egzaktni nelinearno-viskozni sat

Zadržavamo K_j=2^j K0, β=4/3, ρ=1/16, a_j=exp(−2νK_j²t)F_j(0), ε_j=[F_j−ρ F_{j−1}−a_j]_+, U_j=J_j−ρJ_{j−1}, V_j≥0 iz prethodnog izvoda. Na {ε_j>0} postavi d_j=νV_j+2νK_j²ε_j>0, χ_j=U_j/d_j (potpisan, može biti negativan), θ_j′=d_j/ε_j≥2νK_j². Egzaktno ε_j′=U_j−d_j i

    (log ε_j)′=(χ_j−1) θ_j′.

Na intervalu [s,t] na kojem ε_j≥δ_j>0: za bilo koji σ∈(0,1],
    2σνK_j²(t−s) ≤ σ∫_s^t dθ_j
       ≤ log(ε_j(s)/δ_j) + ∫_s^t (χ_j−1+σ)_+ dθ_j.
Ako χ_j≤1−σ, trajanje iznad praga je najviše log(ε_j(s)/δ_j)/(2σνK_j²). Općenito, na zatvorenom ciklusu s istim nenultim krajnjim ε vrijedi ∫χ_j dθ_j=∫dθ_j. Trajna obnova zahtijeva potpisanu nelinearnu dozu; ν sam ne dokazuje da će se svaki ciklus zatvoriti. Na ε=0 ne dijelimo; ε′=0 a.e. na nultoj razini.

Zajednički sat prethodnog P0: R=D0+Z, Z=ΣK_j^β ε_j, ω_j=K_j^β ε_j/R, Σω_j≤1. Na kompaktnom glatkom prefiksu, uz prethodne opravdane sumabilnosti,
    (log R)′ = Σ_{ε_j>0} ω_j(χ_j−1)θ_j′.
Pripadajući A_L=∫ w_L(t) Σ ω_j(χ_j−1) θ_j′ dt točno je raniji rekordni prosjek, uključujući oba predznaka i cijelu povijest. Težina poništava dijeljenje u blizini ε=0 kad se koristi izvorni produkt K_j^β(U_j−d_j)/R. Viskozni sat nije fizičko vrijeme niti suma nezavisne kinetičke energije.

### 2. Univerzalna ograda fizičkog trajanja na svim skalama

Za η>0, δ_j=ην²/K_j, T_j(s,t)=|{τ∈[s,t]:ε_j(τ)≥δ_j}|. Na fizičkim R³ integralima η je bezdimenzijski. Budući da ε_j≤(1−ρ)F_j, Parseval i dyadički geometrijski zbroj daju
    Σ_{j≥1} K_j² ε_j ≤ (1−ρ)/2 ∫ Σ_{K_j≤|ξ|}K_j² |û|² dξ ≤ 2(1−ρ)Y/3.
Stoga ην² ΣK_j 1_{ε_j≥δ_j}≤2(1−ρ)Y/3. Tonelli i E′=−νY:
    Σ_{j≥1} K_j T_j(s,t) ≤ 2(1−ρ)[E(s)−E(t)]/(3ην³).
Ograda vrijedi za proizvoljan interval, s preklapanjem događaja na različitim skalama bez dvostrukog energetskog zbrajanja. [Σ K_j T_j]=T/L. Dodatno za kritični rep A(K,t)=||Λ^(1/2)P_{≥K}u||₂², Tonelli daje ∫_0^∞ A(K,t)dK=Y(t); stoga za a_*>0 i k_*(t)=sup{K≥0:A(K,t)≥a_*²} (prazan skup→0) vrijedi ∫_s^t k_* dτ≤[E(s)−E(t)]/(νa_*²). Ovo je fizička mjera trajanja, NE ograda kvadratnog viskoznog sata.

### 3. Puni nelinearni operator ograničava broj ponovnih udvostručenja

N=−Π div(u⊗u), l_j=P_{<K_j}u. Nestlačivost i ukupno ⟨u,N⟩=0 daju točno J_j=−⟨l_j,N⟩=−∫∇l_j:(u⊗u). Dakle
    |U_j|≤2E(||∇l_j||∞+ρ||∇l_{j−1}||∞).
Ne koristi se Lp omeđenost oštrog radijalnog reza. Norme gradijenta Frobenius. Za unitarnu Fourierovu normalizaciju, C_F=(2π)^(-3/2)√(4π/3). Uvedi sve disjunktne dyadičke ljuske K_{i−1}≤|ξ|<K_i, i∈Z, y_i=∫_ljuska |ξ|²|û|², Σ_i y_i=Y. Fourier Cauchy–Schwarz daje ||∇l_j||∞≤C_F Σ_{i≤j}K_i^(3/2)√y_i. Ako p_j=K_j^(−3/2)||∇l_j||∞, diskretna Youngova nejednakost za geometrijski kernel 2^(−3n/2), n≥0, daje ||p||_{ell²}≤C_F √Y/(1−2^(−3/2)). Posljedično ||K_j^(−3/2)U_j||_{ell²(j≥1)}≤2E(1+ρ2^(−3/2)) C_F √Y/(1−2^(−3/2)).

Iz egzaktne aktivne bilance (ε_j′)_+≤|U_j|, pa [(ε_j^(3/2))′]_+≤(3/2)√ε_j |U_j|. Cauchy–Schwarz preko j, s prethodnom ograda ΣK_j² ε_j, daje
    Σ_{j≥1} K_j^(−1/2) [(ε_j^(3/2))′]_+ ≤ C_ren E Y,
    C_ren=3 C_F (1+ρ2^(−3/2))/(1−2^(−3/2)) √(2(1−ρ)/3).
Integracija, E′=−νY, Tonelli:
    Σ K_j^(−1/2) Var_+(ε_j^(3/2);[s,t])
      ≤ C_ren [E(s)²−E(t)²]/(2ν).
Za ρ=1/16, C_ren≈.48729870145 na R³ s unitarnom normalizacijom (realna aproksimacija egzaktne konstante). Za periodičke sredine na (2π)^3 analogni dokaz koristi broj rešetkastih točaka ≤27K_i³ kad K_i≥1 i nulti gradijent moda 0; valjana, šira C_F,T=√27 i C_ren,T≈19.48509978. Ne prenositi R³ konstantu na sredine.

N_j(s,t) broj disjunktnih potpunih uzlaznih prijelaza ε_j od δ_j do 2δ_j, sa svim obnovama (ne brojiti proizvoljno preklopljene prozore). Svaki košta barem (2^(3/2)−1)δ_j^(3/2) pozitivne varijacije. Zato
    Σ_{j≥1} N_j(s,t)/K_j²
     ≤ C_ren [E(s)²−E(t)²]/[2(2^(3/2)−1)η^(3/2)ν⁴].
Ovo je stvarna nova ograda broja obnovljenih napajanja, s punim nelinearnim operatorom i bez postulata o faznom smirivanju. Na svakoj fiksnoj skali konačan broj dvostrukih obnova na cijeloj putanji; ε_j^(3/2) ima i konačnu negativnu varijaciju jer je nenegativna. Na repu vremena s→T obe gornje ograde teže nuli, ali ne isključuju događaje koji migriraju u K→∞. Za globalno postojeću glatku putanju, pri fiksnom K, konačnom broju δ→2δ prijelaza i konačnom trajanju iznad δ slijedi eventualno ε_j<2δ (inače bi ili bilo novih prijelaza ili beskonačno trajanje iznad δ). To ne dokazuje da putanja globalno postoji niti da događaj nužno završava prije hipotetskog konačnog T.

### 4. Točna preostala prepreka

Obje ograde imaju subkritične težine u odnosu na viskozni sat. Skalarni kompatibilni raspored jedan događaj po K_j, T_j=c/(νK_j²), N_j=1: ΣK_j T_j i ΣN_j/K_j² konačni, ali ΣνK_j²T_j divergentan. Može mu se dodijeliti geometrijski sumabilni fizički trošak razmjera ν²/K_j; nije NS putanja, nego provjera da dobivene dvije ograde ne impliciraju nesumabilnost potrebnu P0. Ranija meta A_L≤(log L)/3+C na neograničenim dosegnutim blokovima ostaje otvorena; nova egzaktna kompozicija A_L iz odjeljka 1 pokazuje da treba kontrolirati stvarni potpisani višak u normaliziranom satu, ne samo fizičko trajanje. Ne tvrditi da ∫k_* dt kontrolira ∫k_*² dt. Global R³ OPEN.

### 5. Izveden lokalni arhivski replay

Ulaz postojeći 6.49R reprodukcijski ZIP SHA256 71446e0e8def0b0065eea899305da5b753314d6db29b915c4d82a898cde4d948, CRC OK, state SHA 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3. Hold72 PR433, 41 prethodno uzorkovani T³ čvor, ρ=1/16, ν=.0025. Odabran dijagnostički η=1000 u jedinicama periodičkih sredina, ne R³ univerzalni prag. K2/4/8 margin .003125/.0015625/.00078125; interpolacija g kubičnim Hermiteom s PDE nagibima, neovisni kubični splajnovi U,V. Na K2 od t=1.593724523 do 4 trajanje 2.406275477, ∫dθ=.1190841624, ∫χdθ=4.0779507775, log_gain=3.9588731648, rezidual +6.54974e−6. K4 od 3.243708157 do 4 trajanje .7562918432, ∫dθ=.2303721628, ∫χdθ=2.7125588500, log_gain=2.4821847527, rezidual −1.93446e−6. Oba događaja desno cenzurirana, NE izmjereno ukupno trajanje života. K8 nema opaženog praga. Na 41/21/11 čvorova ponderirana interpolirana okupacija ΣK_j T_j=7.83771833/7.83773340/7.83778140; max apsolutni rezidual normaliziranog sata 6.55e−6/1.014e−4/.001322. To je osjetljivost interpolacije, ne evolucijski dt refinement. Ponderirana pozitivna varijacija .04946351815/.04946329240/.04945842656; 1,1,0 interpolirana potpuna udvostručenja margine, ΣN_j/K_j²=.3125 na sve tri dijagnostičke gustoće. Ograda okupacije 944.0154769, periodička gruba ograda varijacije 91.64004696 i broja 101434.9505; valjane formule, vrlo široke, evaluirane FP. Na svih 41 čvorova nema pozitivnog defekta dvije točkaste algebarske ograde (ΣK² F≤2Y/3 i ε≤(1−ρ)F), min V=4.95e−30; nije kontinuumski certifikat. Kritični a_K uz testni a_*=.5: za K2 21 čvor sigurno iznad, 19 ispod, 1 neodlučiv prema granicama 2KF≤A≤sqrt(2FG); K4 0/38/3, K8 0/41/0. Nije evaluacija neizračunate konstante c_ρ iz prethodne leme. Stari fizički E gubitak .02360038692173222. Reprodukcija lifetime.py SHA256 7ed1c4501a26e59bf751573c4a6899f3a39127c59bd57eaad0e15a6a8ff1658c, lifetime.json SHA256 4e792a6d07807902fc42d1f8292835169b3cc2cccd474cd84b993eb66f979f06; poziv python lifetime.py <6.49R zip> <output json>. Nema novih RAW08 prozora, kontinuumskih certifikata, punih 161 stanja ili DNS. Broj kontinuumskih kršenja nepoznat. Ad hoc korisnički nastavak: bez novog native dispatcha, kampanje, PDF verzije, rasporeda ili duplikata satnog izvještaja. P0 ostaje kontrola potpisanog normaliziranog viskoznog sata. R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: fizikalna gustoća energije po m³, prostorni kontrast i cijena trajanja

EGZAKTNO: lokalna nejednakost na ugniježđenim kockama i globalna višeskalna ograda okupacije na R³; NUMERIČKI: replay prethodno spremljenih T³ maksimuma kocki, bez novih evolucija. Isti P0. Baza 38948b135f6cc33a00fd3f7bbd141625a897ca8c. Pri pregledu HEAD caca2434d13a36c49764d140917d627922d289f5, konkurentni rad o impulsu i početnom jetu očuvan. Ne tvrdi se bibliografska novost.

### 1. Dimenzije i egzaktni lokalni sink

Neka rho_f>0 označava konstantnu masenu gustoću (nije spektralni parametar rho). e= rho_f |u|²/2 [J/m³], E_phys=∫e=rho_f E, Y=∫|∇u|². Za fizikalni tlak p_phys, glatko neforsirano nestlačivo NS daje

    ∂t e + div[(e+p_phys)u − ν∇e] = −rho_f ν|∇u|².

Za fiksnu kocku integrirati cijeli potpisani rubni tok; za pomičnu granicu oduzeti e v_boundary iz toka. Tlak može i napajati i prazniti kocku. Važna preciznost: rho_f ν|∇u|² je lokalni sink Laplacian-forme energetskog ledgera. Fizičko ireverzibilno zagrijavanje u Newtonovom fluidu je 2rho_f ν|S|², S=sym∇u, s viskoznim rubnim tokom −2rho_f ν S u; lokalno se dvije bilance razlikuju divergencijom, globalno su jednake uz opadanje ili periodičke rubove. Nije dopušteno lokalnu ogradu |∇u|² bez korekcije proglasiti ogradom 2|S|² (npr. kruta rotacija). U nastavku D_P je Laplacian-form sink.

Za kocku C stranice ℓ unutar roditeljske kocke P stranice 2ℓ, d_c=mean_C e, d_a=mean_(P\C) e, d_p=(d_c+7d_a)/8. D_P=rho_f ν∫_P |∇u|². Postavi w=sqrt(e). Slabo lančano pravilo daje |∇w|²≤rho_f |∇u|²/2; Cauchy daje ∫_P w≤ℓ³(sqrt(d_c)+7sqrt(d_a)). Stoga ∫_P (w−mean_P w)²≥(7/8)ℓ³(sqrt(d_c)−sqrt(d_a))². Neumannova Poincareova konstanta na kocki stranice 2ℓ je 4ℓ²/π². Kombiniranjem:

    D_P ≥ (7π²/16)νℓ(sqrt(d_c)−sqrt(d_a))²,
    D_P/|P| ≥ (7π²/128)ν ℓ^(−2)(sqrt(d_c)−sqrt(d_a))².

Jedinice su W i W/m³. Vrijedi za svaki položaj djeteta unutar roditelja i u svakom trenutku; nema pretpostavke zajedničkog centra. Ovo nije donja ograda NETO promjene E_P jer rubni tok može nadoknaditi sink. Kada d_c≥4d_p, onda d_a≤d_c/7, pa D_P≥g4 ν ℓ d_c, g4=(7π²/16)(1−1/sqrt(7))²≈1.67073735. Ako dodatno d_c≥η rho_f ν²/ℓ² tijekom intervala trajanja Δt, onda

    ∫ D_P dt ≥ g4 η rho_f ν³ Δt/ℓ
             = g4 η rho_f ν² ℓ θ, θ=νΔt/ℓ².

Za parove prostor-vrijeme s disjunktnim roditeljima u svakom vremenu troškove smijemo zbrojiti i usporediti s E_phys(s)−E_phys(t). Kod ugniježđenih ili preklapajućih roditelja ne zbrajati istu disipaciju, osim uz eksplicitnu kontrolu multiplicitetom. θ nije dokazano uniformno odozdo za svaki prijelaz. Pri polovljenju ℓ, ista E_C daje osam puta veću gustoću; kritični d_c∼ℓ^(−2) daje četiri puta veću gustoću i upola manji E_C. Čak i fiksno pozitivan θ dopušta sumabilni trošak ∼ℓ; ovo samo po sebi ne zatvara P0.

### 2. Višeskalni budžet stvarne prostorne gustoće bez prebrojavanja energije

Na R³, neka K_j=2^j K0, ℓ_j=K_j^(−1) i d_j(t)=sup_x mean_(x+[0,ℓ_j]^3) e(x,t). Definiraj M_j=d_j ℓ_j³/rho_f. Za disjunktne Fourierove ljuske u_i s K_(i−1)≤|ξ|<K_i, i∈Z, y_i=||∇u_i||₂², Σy_i=Y. Unitarnom Fourierovom normalizacijom C_F=(2π)^(-3/2)sqrt(4π/3). Za bilo koju kocku stranice ℓ_j, Minkowski i Parseval/Cauchy daju

    K_j sqrt(2M_j) ≤ Σ_(i≤j) 2C_F 2^(-(j−i)/2) sqrt(y_i)
                       + Σ_(i>j) 2^(1−(i−j)) sqrt(y_i).

Za i≤j koristimo ||u_i||∞≤C_F K_i^(3/2)||u_i||₂ i volumen kocke; za i>j globalni ||u_i||₂≤2sqrt(y_i)/K_i. Granica konačnih Fourierovih zbrojeva valjana je u L² za svaku kocku, a desna strana konvergira po Cauchyju. Supremum lokacije ne ovisi o izboru ljuske; ne pretpostavljamo isto središte kroz skale ili vrijeme. Diskretna Youngova nejednakost i geometrijski kernel daju

    Σ_(j∈Z) K_j² M_j ≤ C_d Y,
    C_d = (1/2)[2 C_F/(1−2^(-1/2)) + 2]^2 ≈ 4.16839635224.

Ekvivalentno Σ_j ℓ_j d_j ≤ C_d rho_f Y. Ovdje zbroj nije zbroj kinetičkih zaliha nego dokazano kontroliran ponderirani funkcional. Tonelli i E_phys′=−rho_f νY:

    ∫_s^t Σ_j ℓ_j d_j(τ) dτ ≤ (C_d/ν)[E_phys(s)−E_phys(t)].

Za fizički kritični prag d_j≥η rho_f ν²/ℓ_j², neka T_j bude ukupna mjera takvih vremena. Tada Σ_j T_j/ℓ_j ≤ C_d [E_phys(s)−E_phys(t)]/(η rho_f ν³). To je prostorna inačica prethodne spektralne okupacije, bez pretpostavke da spektralni rep živi u volumenu ℓ³. Dimenzije: Σ ℓ d je J/m², vremenski integral J s/m². Vrijedi za glatki opadajući NS, točkasti korak već za H¹. Nije ograda Σ νT_j/ℓ_j²; geometrijski niz vremena ∼ℓ_j²/ν ostaje kompatibilan. R³ konstantu NE prenositi na periodičke sredine.

### 3. Stvarni arhivski diskretni replay

Ponovno otvoreni lokalni reprodukcijski ZIP-ovi 6.43R i 6.44R, 6 unutarnjih ZIP-ova GEOMETRIC23-vortex64/96/128 i EVENT26-TG64/96/128; CRC svih 8 ZIP-ova provjeren. Izvorni workflowovi pročitani na commitovima 91e23c9b2234c6fb9e44086492164bc95088fa16 i d1f9c4c023ed8e9632ac1bc0be2a0385ccb162f0: blocks(a,b) koristi ugniježđene fiksne 4/8/16 kocke po osi, energija je zbroj čvorova puta dx³, E i Y prostorne sredine. Arhiv sadrži 7 grana (4 vortex, 3 TG obrat), 2023 vremenska čvora, ne 7 neovisnih početnih stanja. Nema punih koeficijenata ili lokacija odabranih maksimuma.

Na diskretnoj kocki djeteta s b=N/m točaka po osi i roditelju 2b točaka, diskretna Neumannova prva nenulta svojstvena vrijednost za rubno slobodni graf je λ_d=4sin²(π/(4b))/dx². Isti dokaz varijance i nejednakost za razliku normi daju diskretnu ogradu (7/4)ν λ_d ℓ³(sqrt(d_c)−sqrt(d_a))² u jedinicama kinematičke energije. Globalni periodički nearest-neighbor kvadrat razlika ≤ V_box Y spektrom (|exp(ik dx)−1|/dx≤|k|). Zato se diskretna lokalna donja ograda može usporediti s GLOBALNIM ν V_box Y, ne s nepohranjenim lokalnim spektrom. Odabrati dijete s najvećim d_c, koristiti d_a≤(8d_p,max−d_c)/7 i pozitivni dio razlike korijena. Maksimumi roditelja i djeteta nisu nužno na istom mjestu; ovo je konzervativna ograda, ne rekonstruirana stvarna okolina. Uzimamo max dviju ograda, ne zbroj.

4046 skala-čvor provjera, 0 prekoračenja diskretne ograde prema GLOBALNOM sinku uz toleranciju 1e−10 max(1,global), 0 defekata ugniježđenosti d_parent,max≤d_child,max≤8d_parent,max. Maks. apsolutni defekt konzistencije E_cell=d_cell ℓ³ i ukupne E=V_box E_mean 1.09139e−11, Simpson globalni energetски rezidual max 4.34033e−7 (kinematički integrali T³). Integrali max diskretne ograde (Simpson, ne kontinuumski certifikat): vortex+ N128 .06394512477, globalni gubitak 62.16218424; 145/73 čvora .06394809899/.06393734154; TG reverse N128 .20792492759, globalni gubitak 1844.02510907. Maks udio ograde u globalnom trenutnom sinku preko svih 7 grana .003892496. Ograda je vrlo konzervativna. Na N128 vortex+ za ℓ=π/8 max gustoća 239.4260085→127.9629101 (−46.5543%), donja ograda prosječne snage po roditeljskom volumenu 1.87209254→.74131372 (−60.4019%). TG reverse N128 na istom ℓ: 315.43609→259.60304, ograda .63686777→.61718455; najveća gustoća na gruboj ℓ=π/2 istodobno raste 98.73883→114.13097. Nema univerzalnog monotoničnog smirivanja svih kocki. Maks omjer d_child,max/d_parent,max 2.389211; nijedan uzorkovani omjer maksimuma nije ≥4 (ne zaključivati da nijedan pojedinačni roditelj/dijete nema omjer ≥4). Nije test R³, stvarni kontinualni prostorni integrali kocki nisu certificirani. Simulacijske kinematičke jedinice, ne J/m³ ili W/m³ bez skale brzine, duljine, vremena i rho_f.

Lokalni reproducibilni kod density_audit.py SHA256 dab7a26365359673822153a715a054e52a5f6dba617fe3a0fa79cfe395335fa8; density_audit.json SHA256 26c454e6bcafab449504f82118c8457e6c3a20bb71dacd1fb911c83ff97045ad. Izvorni ZIP i JSON hashovi u rezultatu. Ne tvrdi se udaljeni binarni prijenos. Nema novih DNS, RAW08 prozora, kontinuumskih certifikata, rasporeda ili duplikata e-maila. Daljnji P0: kontrolirati potpisani lokalni dotok (tlak + advekcija + viskozni transport) u istim prostor-vremenskim kockama i trajanje kontrasta u kvadratnom viskoznom satu, ne zamijeniti E_C s d_c. Global R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: tent-smoothed maksimalna gustoća i lokalizacija trajanja tlačnog napajanja

EGZAKTNO na dovoljno glatkom opadajućem neforsiranom R³ NS prefiksu; UVJETNA ograda trajanja koncentracije; NUMERIČKI samo trenutni puni T³ operator na Fourierovim polinomima. Isti P0, bez tvrdnje bibliografske novosti. Baza 43c9ad7b5ab3faff0cc06c8df4c2842d5e059a4a; pri pregledu HEAD 463a32cf2a1bbcf26018ab50603bc777300300df. Konkurentni CORE-CONCENTRATION-ENERGY-CLOCK10 koristi globalni kvartični Q i nije dokaz ove lokalne leme. Očuvati oba izvoda, bez dupliciranja kampanja.

### 1. Maksimalna fizikalna gustoća bez pozitivnog difuzijskog dotoka

Neka rho_f>0 konstantna masena gustoća, e=rho_f|u|²/2, E_phys=∫e, Y=∫|∇u|², E_phys′=−rho_f νY. Koristi fizički tlak p. Definiraj b_l=l^(-3)1_{[-l/2,l/2]^3}, phi_l=b_l*b_l=l^(-3)Π_i(1−|z_i|/l)_+, masu jedan i potporu [-l,l]^3. ebar_l(x)=∫phi_l(y−x)e(y)dy, m_l=max_x ebar_l(x). Na glatkom opadajućem netrivijalnom prefiksu m_l>0 i maksimum je dosegnut; na kompaktnom prefiksu uz dovoljnu glatkoću m_l je lokalno Lipschitz, a a.e. derivacija m_l′ ograničena je maksimumom parcijalne vremenske derivacije preko aktivnih centara. Slijedi iz standardnog argumenta diferencijacije maksimuma, ne iz pretpostavke glatke putanje centra. Konvolucija sa glatkim e je prostorno C² iako phi ima rubove.

Iz e_t+div[(e+p)u−ν∇e]=−rho_f ν|∇u|²:
    ∂t ebar_l=A_l(x)+P_l(x)+νΔ_x ebar_l−D_l(x),
    A_l=∫∇_y phi_l(y−x)·u e,
    P_l=∫∇_y phi_l(y−x)·u p=−∫phi_l u·∇p,
    D_l=rho_f ν∫phi_l|∇u|².
Na svakom aktivnom centru ∇_x ebar_l=0 i Δ_x ebar_l≤0. U A_l može se oduzeti bilo koja prostorno konstantna brzina jer ∫e∇phi_l=0; u P_l se ne smije automatski oduzeti brzina, samo konstantni tlak (div u=0). To je Laplacian-form lokalni sink, ne lokalno Newtonovo zagrijavanje bez korekcije divergencije. Sve stope imaju W/m³.

### 2. Eksplicitno prigušenje kontrasta između l i 2l

Za mjeru phi_l distribucije X+Z, X,Z nezavisni uniformni na kocki stranice l, Neumannova Poincareova nejednakost na produktnoj kocki daje Var_phi(f)≤(2 l²/π²)∫phi_l|∇f|²: primijeni Poincare na f(X+Z), oba gradijenta jednaka ∇f. Komponentno za u:
    D_l ≥ (π²ν/l²)(ebar_l−rho_f|ubar_l|²/2).
Ponderirani Cauchy daje rho_f|ubar_l|²/2≤C_2 ebar_(2l), C_2=∫phi_l²/phi_(2l)=(8log2−4)^3≈3.68922446417. U 1D integral je 4∫_0^1(1−z)²/(1−z/2) dz=8log2−4; produkt daje kub. Zato na maksimalnom centru
    D_l ≥ (π²ν/l²)[m_l−C_2 m_(2l)]_+.
Na režimu m_l≥γ m_(2l), γ>C_2, vrijedi D_l≥c_gamma ν m_l/l², c_gamma=π²(1−C_2/γ); za γ=4, c_4≈.766807899039. m_l je stvarni ponderirani prosjek, ne raniji diskretni maksimum nepomične kocke. Budući da phi_l=b_l*b_l, m_l≤sup_x mean_cube_l e; prethodna višeskalna okupacijska ograda vrijedi i za m_l. Ne zbrajati ove dvije dijagnostike kao neovisni E.

### 3. Udaljeni tlak ima konačan normalizirani budžet čak uz izbor sve sitnije skale

Za svaki aktivni centar x, podijeli kanonski R³ tlak p=∂i∂j(-Δ)^(-1)(rho_f u_i u_j) na bliski dio od stresova |z−x|≤R i daleki dio izvora |z−x|>R. R>sqrt(3)l; gradient dalekog tlaka nema kontaktni singularni dio na potpori phi_l. Za n=(y−z)/|y−z| i v=u(z), kontrakcija treće derivacije Newtonova kernela ima brojnik 3|v|²n+6(v·n)v−15(v·n)²n, nazivnik 4π|y−z|⁴. Pisanje v=a n+b, b·n=0 daje kvadrat norme brojnik=36a⁴+9|b|⁴≤36|v|⁴. Zato
    |∇p_far(y)|≤(3rho_f/(2π))∫_(|z−x|>R) |u(z)|²/|y−z|⁴ dz.
Uz d=R−sqrt(3)l>0, Hölder eksponenti 3,3/2 i ||u||_6≤C_S sqrt(Y):
    sup_supp |∇p_far|≤C_p rho_f Y/d²,
    C_p=(3/(2π))(4π/3)^(2/3) C_S².
Koristi ∫_(|w|≥d)|w|^(−6) dw=4π/(3d³). Potpisani daleki rad P_far=−∫phi_l u·∇p_far; stoga |P_far|≤sup|∇p_far| sqrt(2m_l/rho_f). Na kritičnom režimu m_l≥η rho_f ν²/l², η>0:
    |P_far|/m_l ≤ C_far Y l/(sqrt(η) ν d²), C_far=sqrt(2)C_p.
Odaberi fiksnu referentnu duljinu L0>0 i R_l=sqrt(3)l+sqrt(l L0). Tada za svaku skalu i svaki maksimalni centar u kritičnom režimu
    |P_far|/m_l ≤ C_far Y/(sqrt(η)ν L0).
Desna strana integrabilna je stvarnim energetskim gubitkom:
    ∫_(kritični režim) |P_far|/m_l dt ≤ C_far [E_phys(s)−E_phys(t)]/(sqrt(η)rho_f ν² L0).
Vrijedi i za mjerljiv izbor l(t),x(t) kad je režim aktivan; ne znači da je derivacija log m_l(t) pri pomičnoj skali bez člana l′∂_l. Za istodobne skale može se koristiti konveksno ponderiranje, ne neograničen zbroj. R_l→0 kada l→0, ali R_l/l raste, pa ne tvrditi da samo najbliža susjedna kocka napaja jezgru. Dimenzije Y=L³/T², rho_f Y/d²=Pa/m, normalizirani rad=1/T. Nema prijenosa R³ kernela na periodičke podatke.

### 4. Uvjetna ograda trajanja i točna preostala prepreka

Na fiksnoj skali l, intervalu [s,t] na kojem oba uvjeta m_l≥γ m_(2l) i m_l≥η rho_f ν²/l² vrijede, definiraj I_l(t)=sup_(maksimalni centri x)(A_l(x)+P_near,l(x)), P_near s prethodno definiranom R_l. Egzaktne ograde daju a.e.
    (log m_l)′ ≤ I_l/m_l − c_gamma ν/l² + C_far Y/(sqrt(η)ν L0).
Integriranjem:
    c_gamma ν(t−s)/l² ≤ log(m_l(s)/m_l(t)) + ∫_s^t I_l/m_l dt + C_far ΔE_phys/(sqrt(η)rho_f ν² L0).
Ako je I_l/m_l≤(1−σ)c_gamma ν/l² na tom intervalu, 0<σ≤1, dobivamo eksplicitnu gornju ogradu
    t−s ≤ l²/(σ c_gamma ν) [log(m_l(s) l²/(η rho_f ν²)) + C_far ΔE_phys/(sqrt(η)rho_f ν² L0)].
Opći nužni uvjet za dugo održavanje jezgre je velika doza potpisanog bliskog izvora. Nismo dokazali univerzalni uvjet o I_l, niti da će kontrast režim nužno završiti prije hipotetskog sloma. Ograda ne vrijedi preko prekida režima bez segmentiranja. Uz prirodno NS skaliranje u_lambda(x,t)=lambda u(lambda x,lambda²t), m_(l/lambda) raste lambda², kontrast i viskozni sat ostaju isti, E_phys pada 1/lambda. Dakle ovaj korak lokalizira prepreku, ne daje automatski nesumabilnu cijenu za migraciju prema malim skalama. Global R³ OPEN.

### 5. Stvarna lokalna provjera (bez evolucije)

flux_audit.py SHA256 8b6df40398f83dec0bca5c619dcae5b4afc18475ef24b1b45fecfcf18207786f, flux_audit.json SHA256 0d04c926e762b00cae1ac825b53cd54a7ca560011eafec8d7cee58e066788141. Lokalno izvršeno na T³ side 2π, N64, TG i lokalizirani curl tri različito centrirana trigonometrijska potencijala (bandwidth≤8) s obrnutim predznakom, 2 geometrije/3 stanja, 5 l=.35,.7,1,1.3,1.5, dvije ν=.015,.05, rho_f=1 u simulacijskim jedinicama. Nema Fourierovog odrezivanja nelinearnih produktnih modova: najviši kubični indeks 24<32. Tlak i puni NS trenutni operator; derivacija gustoće iz u·u_t neovisno uspoređena s advekcijom, tlakom, difuzijom, sinkom. Tent filter točan Fourierov faktor Π sinc(k_i l/2)^2 sa sinc=sin(x)/x. Coarse 2l<π, ne preklapa se periodička potpora. Numerički maksimumi BFGS iz 12 najviših mrežnih lokalnih maksimuma, nema certificiranog globalnog optimuma. 30 kombinacija, max aps. rezidual 1.3145041e−13; max gradijent na kandidatima 3.11695e−7, najveća svojstvena Hessiana −2.45357e−6, max difuzijski dotok −.00819584435, 0 uzorkovanih prekoračenja dviju ograda uz 1e−8; 8 kombinacija s omjerom≥4, max omjer 4.6153037. Na lokalizirani+ l=1.3 ν=.015: m=17.01188039, m2=4.12528681, advekcija +2.19787597, tlak +.33597659, difuzija −1.12733088, sink 5.03536029, variance ograda 1.40065451, contrast ograda .15704684, tangent −3.62883860. Ista početna forma, trenutni amplitudni faktor 3 pri nepromijenjenom ν: e i viskozni članovi ×9, advekcija i tlak ×27; na istom kandidatu omjer 4.12380548, m=153.10692350, dotok 68.41401917, ukupni lokalni sink+difuzijski izlaz 55.46422047, tangent +12.94979869. Izračun skaliranja, nije nova evolucija niti certifikat globalnog maksimuma. Pokazuje zašto čak visok kontrast nije razlog za univerzalan trenutni negativni znak. 50000 FP smjerova trećeg kernela max norm/6=.99998650, analitički dokaz ne ovisi o uzorkovanju. Nema vremenskog testa trajanja ni numeričke provjere R³ far/near razdvajanja; ne tvrditi 0 kontinuumskih kršenja. Stari 2023 arhivski čvorovi kocki nemaju potrebna tent polja; ne brojiti kao novu validaciju. Ovaj ad hoc korak ne otvara novu kampanju, raspored, native dispatch ili umjetnu PDF verziju. Sljedeća P0 obveza: stvarna potpisana doza I_l/m_l na aktivnim rekordnim intervalima uz promjene skala, bez resetiranja logaritamskog budžeta. R³ OPEN.

## 16.12.2026. · 6.50R — apsorpcija udaljenog tlaka pri kritičnoj gustoći i audit trajanja

EGZAKTNO na glatkom opadajućem neforsiranom R³ NS prefiksu; UVJETNO trajanje; statička numerika R³, arhivski T³. Isti P0. Dopunjuje upravo prethodni tent-smoothed izvod (ne broji ga kao novo neovisno otkriće), ne otvara novu kampanju. Pregledani main 6f92778adef4d211b41b5bd3778d7e290e008816, PR433 i #416, CORE-CONCENTRATION-ENERGY-CLOCK10. Ne tvrdi se bibliografska novost.

### 1. Udaljeni tlak može se apsorbirati već na fiksnom višekratniku skale

Zadržavamo prethodne definicije e=rho_f|u|²/2, phi_l, m_l=max phi_l*e, a=sqrt(3)l, D_l, c_gamma=π²(1−C_2/gamma), C_2=(8log2−4)^3. Na glatkom prefiksu pri kontrastu m_l≥gamma m_(2l), gamma>C_2, D_l≥c_gamma ν m_l/l², uz maksimalni centar i nepozitivni difuzijski dotok. Neka R=a+d, d>0, razdvajanje Poissonova stresnog izvora po |z−x|>R. Za svaku kuglu B_b(y) vrijedi

    ∫_(B_b(y)) e ≤ m_l (4π/3)(b+a)^3,

jer integral konvolucije phi_l*e na B_(b+a)(y) obuhvaća cijelu masu B_b. Layer-cake (nenegativna mjera):

    ∫_(|z−y|≥d) e(z)|z−y|^(-4) dz
    ≤ 4∫_d^∞ r^(-5) ∫_(B_r(y)) e dr
    ≤ (16π/3)(1+a/d)^3 m_l/d.

Uz normu trećeg Newtonova kernela iz prethodnog izvoda i |u|²=2e/rho_f slijedi

    sup_(supp phi_l) |∇p_far| ≤ 16(1+a/d)^3 m_l/d.

Ovo je druga (lokalno-gustoćna) ograda od prethodne globalne C_p rho_f Y/d²; obje vrijede istodobno, može se uzeti minimum. U kritičnom rasponu eta rho_f ν²/l²≤m_l≤M rho_f ν²/l², eta>0, M≥eta fiksan, za d=b l:

    |P_far|/m_l ≤ 16 sqrt(2M) (1+sqrt(3)/b)^3 /b × ν/l².

Koeficijent teži nuli kad b→∞. Za fiksne M, gamma>C_2 odaberi b dovoljno velik da bude ≤c_gamma/2. Na fiksnoj skali l, intervalu [s,t] na kojem vrijede kontrast i kritični raspon, za I_l=sup aktivnih centara (A_l+P_near,l), egzaktno slijedi

    (log m_l)' ≤ I_l/m_l − c_gamma ν/(2l²),
    c_gamma ν(t−s)/(2l²) ≤ log(M/eta)+∫_s^t I_l/m_l dr.

Ako je I_l/m_l≤c_gamma ν/(4l²) a.e. na tom intervalu, t−s≤4 l² log(M/eta)/(c_gamma ν). Općenito ostaje potpisani integral I_l/m_l; ne pretpostaviti njegov znak. Udaljeni rez sada je fiksni višekratnik l, za razliku od sqrt(l L0) u prethodnom bezuvjetno integrabilnom globalnom budžetu, koji ne traži gornji M. Ovo su dvije komplementarne ograde istog dalekog rada, ne dva troška. [P/m]=T^-1, [∇p]=Pa/m, [ν/l²]=T^-1. Razdvajanje izvora primjenjuje se trenutno; promjenjiva l u derivaciji zahtijeva dodatni član. Kod prekida kontrasta ili kritičnog raspona segmentirati; ne zbrajati preklapajuće događaje. Nema univerzalnog trajanja, ne slijedi nesumabilna cijena, nije dokaz P0.

### 2. Stvarno izvedena dodatna verifikacija

Lokalni audit.py SHA256 9ba775bfbed3378f230ec97c8219166d6e9039e3fea49cf221a7eb2c38b6fcf2, audit.json 9fb3464563620e6d5c5a7440ba619177b35769f5b3d7b162bb67fe15b2547f5f. 10001 racionalnih provjera kernel polinoma 36−(9−18s+45s²)=(1−s)(27+45s)≥0, s∈[0,1]; dokaz je faktorizacija. Numerička provjera konstante C_2 integracijom jednog faktora, FP razlika 0. Ponovno očitano 30 prethodnih tent panela (SHA 0d04c926e762b00cae1ac825b53cd54a7ca560011eafec8d7cee58e066788141), max aps. nezavisno presložen rezidual 1.24345e−13, max(D_bound−D) −.00144667. Ista amplifikacija ×3 daje tangent +12.9498 pri kontrastu 4.1238 na numeričkom maksimumu, ne certifikat globalnog maksimuma. Nisu nove DNS.

Nova statička R³ kvadratura: u=(-y,x,0) exp(-|x|²/2), glatko solenoidalno; 3 širine (.2,.5,1), 2 d/l (2,4), 2 položaja. Izravan integral ∇p_far na sfernim koordinatama oko odabranog centra, 24/48 Gauss–Legendre točaka radijalno i polarno, 48/96 azimutalnih, od R do R+12 (rep nije rigorozno omeđen). Analitički ||u||₆²=(6π^(3/2)/(81 sqrt(3)))^(1/3), sup e=1/(2 exp(1)) za rho_f=1; u provjeri gustoćne ograde korišten sup e≥m_l (konzervativno, nije numerički maksimum certificiran). 12 trenutnih usporedbi, najveća razlika kvadratura 2.29947e−11, max omjer prema Hölderovoj ogradi .079499, prema konzervativnoj gustoćnoj ogradi .00882409; 0 opaženih prekoračenja, ne neovisni vremenski test ni kontinuumski certifikat.

### 3. Ledger i globalna sinteza

PR433 run 49502512752 2/2 success, PR otvoren, checkpoint37 run 49744630872 smoke success, 96/128 replay još aktivni pri pregledu, checkpoint36 uspješan. Nema dupliciranja. 6.49R hold72 ZIP 71446e0e8def0b0065eea899305da5b753314d6db29b915c4d82a898cde4d948, state SHA 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3: nova analiza osjetljivosti poduzorkovanja ISTIH 41/21/11 čvorova, ne nova evolucija. T³ prostorne sredine, E gubitak .02360038692173222, 41 čvor globalni rezidual −4.27477e−10. Max pojasni rezidual 3.51901e−8/6.04253e−7/1.23636e−5. Disjunktni pojasevi [0,2),[2,4),[4,8),[8,∞): neto Simpson −.207425573/.173604165/.031750715/.002070693; disipacija .010319287/.010292763/.002582326/.000406011. Pozitivni i povratni neto rad po pojasu linearno (JSON), ne bruto parna razmjena. Šest prethodnih T matrica, max antisimetrija 2.776e−17. RAW08: 93/24/7 uzorkovanih prozora, 0 iznad uvjetnog praga .116333027216 uz toleranciju 1e−10 na svakoj gustoći uzorkovanja; S_K2=.0960901011 sve tri, K3=.0442364365/.0370588603/.0373143004. Na 41 čvoru 13 gotovo praznih skala-čvorova, 0 punih viskoznih prozora, 0 opaženih q:1/16→1/4 prijelaza; K4/K8/K16 nemaju pozitivan prozor, NE 0 kršenja. Kontinuumska kršenja nepoznata, certifikati 0. Max kvadraturni defekt memorije 3.21394e−5. Nema novih punih polja. API popisa workflowa odbijen; neposredni popis runova i poslova čitljiv. Stari plan 11.12. lociran, primarni EXIT ZIP za T2.355 i izvorni 2.03/2.22 certifikati nisu locirani; FT31-I nije ponovno u cijelosti provjeren. Native CORE/NHC/SAT nije pokrenut.

Globalna minimalna jezgra ostaje E′, Y′, rekordni D(L)J(L)≥ν L²/2. Novi rezultat smanjuje lokalni tlakni problem na bliski izvor na kritičnom rasponu, ne uvodi novu neovisnu granu. OTVORENO: univerzalna potpisana doza bliskog advektivnog/tlačnog napajanja i most na J(L)≤C L² na neograničenim blokovima. Proučiti iste rezove na stvarnim poljima CHECKPOINT37 nakon završetka; bez dupliciranja i bez resetiranja. Global R³ OPEN. Lokalni nasljednik 6.50R, 1386 stranica, sačuvan 2.6; binarni prijenos nije izvršen.


## 16.12.2026 — RECHARGE-CLOSURE10: relativna gustoća i afina komponenta, lokalna doza napajanja

EGZAKTNO na glatkom dovoljno opadajućem neforsiranom R³ NS prefiksu, ν>0, konstantna fizikalna masena gustoća rho_f>0; UVJETNO trajanje. NUMERIČKI: trenutni puni T³ operator, ne nove evolucije. Nastavlja 6f92778adef4d211b41b5bd3778d7e290e008816 i 6.50R (7fe6a3f10c25bc1d2212ded8395d081145b29a56); pri pregledu HEAD ac38f3946e0c96c4a4354f396522bfa8c192b681, paralelni PRESSURE-TAIL-ALIGNMENT11 očuvan. Zadržava isti P0, ne uvodi novu neovisnu dokaznu obvezu. Bez tvrdnje bibliografske novosti.

### 1. Iz punog lokalnog NS: relativna gustoća, ne samo ukupna energija

Koristi prethodni tent filter phi_l=l^(-3) Π_i(1−|z_i|/l)_+, masu jedan, potporu [-l,l]^3 i oznaku bar za konvoluciju pri fiksnom l. Neka e=rho_f|u|²/2, v=bar u, w(y)=u(y)−v(x), k_l(x)=rho_f bar(|w|²)/2=bar e−rho_f|v|²/2. Definiraj M=rho_f|v|²/2, G=grad_x v, D_rel=rho_f ν(bar(|grad u|²)−|G|²)≥0. Sve e,k_l,M imaju jedinicu J/m³. G je matrica, ne prethodni globalni skalar G=∫|grad e|²; oznake lokalne ovom odjeljku.

Za svaki x i fiksni l, ∫phi_l w=0, pa iz u_t+u·grad u=−grad p/rho_f+νΔu egzaktno slijedi

    (∂t+v·grad_x) k_l
      = A_rel + P_rel + νΔ_x k_l − D_rel,
    A_rel = ∫ grad_y phi_l(y−x) · (rho_f |w|² w/2) dy,
    P_rel = −∫ phi_l w·grad_y p dy = ∫ p w·grad_y phi_l dy.

Dokaz: k_t=rho_f∫phi_l w·u_t, jer se derivacija v poništava. U advektivnom članu zamijeni w·(u·grad u) s u·grad(|w|²/2), integriraj po dijelovima i rastavi u=v+w. Konstantni v daje −v·grad_x k_l; derivacija v u grad_x k_l ponovno iščezava. Viskozni član je νΔ_x k_l−rho_f ν(bar(|grad u|²)−|grad v|²) diferenciranjem kvadrata. Tlak može imati oba predznaka. Bilo koji prostorno konstantni tlačni gradijent nema izravan neto rad P_rel, budući da je bar w=0. Ovo NIJE tvrdnja da nema rada na M ili ukupnoj bar e. D_rel je razlika Laplacian-form sinkova, ne nova nezavisna fizikalna disipacija niti lokalno Newtonovo zagrijavanje. Ukupni i relativni ledger ne zbrajati.

Na maksimumu kappa_l(t)=max_x k_l(x,t)>0 (dovoljno glatko i opadajuće), v·grad k_l=0 i Δ k_l≤0. Kao ranije, maksimum je lokalno Lipschitz na kompaktnom glatkom prefiksu, a njegova derivacija a.e. omeđena je najvećim parcijalnim tangentom među aktivnim centrima. Maksimalni centri ukupne i relativne gustoće NE moraju biti isti.

### 2. Neafini viskozni gubitak i zajednički Besselov kontrast

Neka q(y)=w(y)−G(y−x), bar q=0 jer je filter centriran. Bar grad_y q=0, bar(|grad q|²)=D_rel/(rho_f ν). Za tent mjeru bar((y_i−x_i)(y_j−x_j))=(l²/6)δ_ij. Definiraj k_aff=rho_f l²|G|²/12. Produktna Neumannova Poincareova ograda iz prethodnog izvoda daje bar(|q|²)≤2 l² bar(|grad q|²)/π². Obrnuti trokut u ponderiranom L² daje egzaktno

    D_rel ≥ π²ν/l² [sqrt(k_l)−sqrt(k_aff)]_+².

Afino polje na potpori može imati k_l=k_aff>0 i D_rel=0; ne smije se tvrditi univerzalno D_rel≥cν k_l/l² bez dodatnog kontrasta. Primjer G=diag(1,−1,0), l=1, rho_f=1, lokalno u=G(y−x), k_l=1/6, D_rel=0. Ovo nije globalna konačnoenergetska NS putanja.

Jača kontrola afine komponente proizlazi iz ORTOGONALNOSTI u L²(phi_(2l)dy). Četiri funkcije phi_l/phi_(2l) i −∂_i phi_l/phi_(2l), i=1,2,3, uzete kao nula izvan potpore phi_l, međusobno su ortogonalne po paritetu. Njihovi kvadrati normi: C_2=(8log2−4)^3 i C_g/l² za svaku derivaciju, C_g=8log2 (8log2−4)^2. U 1D za derivaciju integral je 4/l³∫_0^l (1−r/(2l))^(-1)dr=8log2/l². Bessel komponentno na u daje

    M/C_2 + k_aff/C_a ≤ bar_(2l)e(x),    C_a=C_g/6≈2.206586300648.

Nema dodatnog faktora tri jer su derivacijske funkcije ortogonalne. C_2≈3.689224464172. Ako bar_l e(x)≥γ bar_(2l)e(x), γ≥C_2 i γ>C_a, onda k_aff≤(C_a/γ)k_l: iz Bessela k_aff≤C_a(bar_2l e−M/C_2)≤(C_a/γ)(bar_l e−M). Slijedi

    D_rel ≥ c_rel(γ) ν k_l/l², c_rel(γ)=π²(1−sqrt(C_a/γ))².
    c_rel(4)≈0.653252292463.

Na maksimumu kappa_l ista ograda vrijedi ako kappa_l≥γ m_(2l), γ>C_a (tada je dovoljno k_aff≤C_a m_(2l)). To je uvjet o relativnom maksimumu, ne smije se automatski prenijeti uvjet o maksimumu ukupne gustoće na drugi centar.

Veza s postojećim m_l: m_l=max bar_l e, M≤C_2 bar_2l e, stoga m_l≤kappa_l+C_2 m_(2l). U kritičnim gustoćnim jedinicama a_l=l²m_l, z_l=l²kappa_l:
    a_l≤z_l+α a_(2l), α=C_2/4≈0.922306116043<1.
Na dyadičkim skalama l_j=2^(-j)l0, a_j≤α^j a_0+Σ_(i=1)^j α^(j−i) z_i. Dakle veliki ukupni kritični gustoćni maksimum ne može se neograničeno skrivati samo u zajedničkom gibanju kroz hijerarhiju. Ako a_l≥a_(2l), na maksimalnom centru m_l vrijedi k_l≥(1−α)m_l. To nije tvrdnja da kontrola ovog Morrey-tipa sama zatvara regularnost ili postojeći rekordni kriterij. Skaliranje ne daje nesumabilnu cijenu.

### 3. Jača lokalizacija tlaka i eksplicitna gornja ograda bliskog izvora

P_far je tlak od izvora rho_f u_i u_j izvan kugle B_R(x), R=a+d, a=sqrt(3)l, d>0. Na potpori phi_l i svim segmentima od x do y, udaljenost izvora≥d. P_rel,far=−∫phi_l w·(grad p_far(y)−grad p_far(x)). Cauchy, bar|y−x|²=l²/2:

    |P_rel,far| ≤ l sqrt(k_l/rho_f) sup_supp ||Hess p_far||_op.

Za Newtonov kernel G_N=1/(4πr), ranija kontrakcija treće derivacije na v⊗v ima brojnik f(n)=3|v|² n+6(v·n)v−15(v·n)²n, ||f||≤6|v|². Za bilo koji smjer derivacije jedinične norme, ||Df||≤54|v|²/r (Dn≤1/r, D(v·n)≤|v|/r); derivacija r^(-4) doprinosi najviše 24|v|²/r^5. Dakle kontrakcija četvrte derivacije ≤78|v|²/(4πr^5). Ovo je gruba operatorna konstanta, ne optimum. Hölder 3 i 3/2, homogeni Sobolev ||u||6≤C_S sqrt(Y), ∫_(r≥d) r^(-15/2) dx=(8π/9)d^(-9/2) daju
    sup ||Hess p_far||≤ C_H rho_f Y/d³,
    C_H=(78/(4π))(8π/9)^(2/3) C_S².

Na režimu k_l≥η rho_f ν²/l², odabir d=(l² L0)^(1/3) za fiksnu L0 daje
    |P_rel,far|/k_l ≤ C_H Y/(sqrt(η) ν L0),
    ∫_(režim) |P_rel,far|/k_l dt ≤ C_H ΔE_phys/(sqrt(η)rho_f ν² L0).
Ovo je dovoljni odabrani razmak, ne tvrdnja minimalnosti. Za l<L0 manji je od prethodnog sqrt(l L0), zbog točne eliminacije konstantne tlačne sile. Ograda točkastog rada vrijedi uz mjerljive odabire centara/skala, ali derivacija maksimuma pri pomičnoj skali zahtijeva poseban član; ne prebrojavati preklopljene događaje.

Komplementarno novoj 6.50R lokalno-gustoćnoj ogradi: ∫_(B_r(y))e≤(4π/3)(r+a)^3 m_l. Layer cake daje ∫_(r≥d)e/r^5≤(10π/3)(1+a/d)^3 m_l/d². Iz četvrtog kernela slijedi ||Hess p_far||≤130(1+a/d)^3 m_l/d². Na maksimalnom centru kappa_l, ako kappa_l≥γ m_(2l), onda m_l≤(1+C_2/γ)kappa_l. Ako dodatno kappa_l≤M0 rho_f ν²/l², uz d=b l,
    |P_rel,far|/kappa_l ≤ 130(1+C_2/γ) sqrt(M0)(1+sqrt(3)/b)^3/b² × ν/l².
Ovo pada kao b^(-2), nasuprot b^(-1) kod ukupne gustoće (konstante nisu iste). U fiksnom kritičnom rasponu može se odabrati b dovoljno velik da bude ≤c_rel(γ)/2. Dvije daleke ograde su alternativne za isti rad, ne zbrajaju se.

Za preostali p_near od stresova u B_R, standardna L^(3/2) ograda Rieszova tlačnog operatora daje ||p_near||_(3/2)≤C_CZ rho_f ||u||_(L³(B_R))². Budući da ||grad phi_l||∞≤sqrt(3)/l^4 i div_y w=0, s C=[-l,l]^3+x:
    |A_rel+P_rel,near|
    ≤ sqrt(3) rho_f/l^4 [ (1/2)||w||_(L³(C))³ + C_CZ ||w||_(L³(C)) ||u||_(L³(B_R))² ].
Svi članovi su W/m³; ova gornja ograda koristi puni lokalni kubični moment i Poissonov operator, ne sam E/m³ niti uniformni maksimum brzine. Potpisani stvarni izvor I_rel=sup_aktivni centri(A_rel+P_rel,near) može biti daleko manji. U ovoj apsolutnoj procjeni bliski stres koristi u, ne nedopušteno odrezani w⊗w bez dodatnih rubnih članova. Nije dokazana univerzalna integrabilnost normaliziranog bliskog rada.

### 4. Uvjetno trajanje, bez novog kriterija koji se proglašava zatvorenim

Na fiksnom l intervalu s kappa_l≥γ m_(2l), γ>C_a, kappa_l≥η rho_f ν²/l², globalna daleka ograda daje
    (log kappa_l)'≤ I_rel/kappa_l − c_rel(γ)ν/l² + C_H Y/(sqrt(η)νL0).
Na dodatnom kritičnom gornjem rasponu M0 i fiksnom višekratniku b koji apsorbira pola gubitka:
    c_rel(γ)ν(t−s)/(2l²)≤log(M0/η)+∫_s^t I_rel/kappa_l dt.
Dakle ako je I_rel/kappa_l≤c_rel(γ)ν/(4l²), trajanje≤4l² log(M0/η)/(c_rel(γ)ν). Premisa o bliskom dotoku ostaje OTVORENA, nije izvedena iz E'. Puni NS, relativna varijanca, afina komponenta i daleki tlak sada su eksplicitno razdvojeni; potrebno dokazati kontrolu potpisane bliske doze na istim putanjama i povezati s postojećim rekordnim D(L)J(L)≥ν L²/2. Nema globalnog dokaza.

### 5. Stvarno izvedena trenutna numerička provjera

Lokalni relative_density_audit.py SHA256 2bd64c0b88a68896b78b2400665839d506044a1795beff23a5350b1bece65a9c; relative_density_audit.json SHA256 9b73c4633e603c960a478c1c6a3e82b2b6e1928cacf9ab61d00cd3e5f3d02111. N64 T³, ρ_f=1, iste TG i lokalizirane ± Fourierove početne forme kao flux_audit, dvije geometrije/tri stanja, 5 l=.35,.7,1,1.3,1.5, dvije ν=.015,.05, za svako dva mrežno odabrana centra (max ukupni i max relativni): 60 kombinacija, ne 60 neovisnih stanja. Puni trenutni NS RHS, najviši produktni kubični mod≤24<32, bez trunciranja na ulazni band. Izravno k_t=bar(u·u_t)−v·bar u_t, nezavisna konvolucija kubičnog w pri zamrznutom v, zasebno relativni tlak, transport, difuzija i D_rel. Maks apsolutni defekt 1.31983313e−12, dodavanje umjetnog konstantnog vektora (.7,−1.2,.5) gradijentu tlaka mijenja P_rel za najviše 1.11022302e−14. Maks Bessel LHS−RHS −.05655070814; maks neafini bound−D_rel −3.60525189e−5; parent-only −3.61654872e−5; 16 kombinacija zadovoljava lokalni ukupni kontrast γ≥C_2, maks kontrast bound−D_rel −3.64505167. Nema uzorkovanih prekoračenja tih ograda iznad 1e−8. To su točkaste aritmetičke provjere, ne vremenski kontinuum, ne intervalno certificirani maksimumi, ne nova DNS. Centri odabrani na mreži: gradijent k nije nužno nula, zato je transport zadržan u numeričkom saldu. Nema numeričkog testa R³ Hessian far/near razdvajanja; njegova ograda je analitička.

Primjer lokalizirani+, l=1.3, ν=.015, mrežni relativni maksimum: ukupno ebar=16.742567107, k_l=16.215463414, M=.527103693, k_aff=4.754791639 (afina energija nije ortogonalni dio k_l), bar_2l e=4.114263405, A_rel=.004381157, P_rel=5.224947267, transport −1.721165309, difuzija −1.429363108, D_rel=4.531528440, tangent −2.452728433, defekt −5.28466e−14. Neafina donja ograda .298611273 (6.59% stvarnog D_rel). Na mrežnom maksimumu ukupnog e iste skale: k=15.968808256, A_rel=.827844667, P_rel=1.278185069; različiti centri i dotoci. Svi brojevi u simulacijskim jedinicama, bez SI kalibracije; bez kontinuumske vremenske provjere i novih RAW08 prozora. Kod i JSON lokalni, nije izvršen binarni prijenos. Ad hoc korisnički nastavak: bez novog CI dispatcha, rasporeda ili umjetne PDF verzije. R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: materijalni parovi, radijalno-poprečna dinamika i prostorno-vremenski budžet relativne gustoće

EGZAKTNO na glatkom neforsiranom R³ NS prefiksu, ν>0, konstantna fizikalna gustoća rho_f; UVJETNO trajanje poprečnog režima, NUMERIČKI trenutne T³ provjere. Nastavlja prethodni relativni tent ledger 06896b962044bee13e747f8776cb64b323ac133f i prijašnju Hesseovu ogradu udaljenog tlaka. Pri provjeri HEAD 3e9635f376b0f40564787679803758b85140fa08, CHECKPOINT37 recovery i njegova korekcija sačuvani. Nema novog dispatcha ni tvrdnje o bibliografskoj novosti. Cilj ista P0 obveza.

### 1. Iz golih jednadžbi: materijalna dva mjesta

Za dvije materijalne trajektorije X(t),B(t) prije mogućeg sloma, r=B−X, w=u(B)−u(X), a=−[grad p(B)−grad p(X)]/rho_f+ν[Δu(B)−Δu(X)], p fizički tlak, vrijedi r′=w, w′=a. Konvektivni član nije izostavljen: sadržan je u materijalnoj derivaciji. Na r≠0, w≠0 postavi d=|r|, s=|w|, n=r/d, q=w/s, μ=n·q, v_L=n·w, w_T=w−v_L n. Diferenciranjem:

    d′=s μ=v_L, s′=q·a,
    n′=(w−v_L n)/d, q′=(a−(q·a)q)/s,
    μ′=(1−μ²)s/d+(n−μq)·a/s,
    v_L′=|w_T|²/d+n·a,
    (rho_f |w_T|²/2)′=rho_f w_T·a−rho_f (v_L/d)|w_T|²,
    (r·w)′=s²+r·a.

Posljednji član u poprečnoj energetskoj bilanci prenosi relativnu energiju između radijalnog i poprečnog gibanja: kompresija v_L<0 ga čini pozitivnim, ekspanzija negativnim. U zbroju s radijalnom energijom poništava se. Ne poistovjetiti poprečnu brzinu para s vrtložnošću polja ni njegovu energiju s dodatnom kinetičkom zalihom. Svi energetski izrazi para su rho_f puta kvadrat brzine, jedinice gustoće J/m³. Nema dijeljenja pri w=0 ili r=0; primjenjujemo jednadžbu samo na pozitivnom pragu s,d.

### 2. Egzaktni životni vijek režima geometrije; potreban tlačni/viskozni impuls

Za fiksnu l>0 i pozitivne d_-,d_+,c0, 0<mu0<1, d_- l≤d≤d_+ l i s≥c0 ν/l. Ako μ≤−mu0 na cijelom [t1,t2], d′≤−mu0 c0 ν/l, pa

    t2−t1 ≤ (d_+−d_-)/(mu0 c0) l²/ν.

Ista ograda za trajno udaljavanje μ≥mu0. Ovo je trajanje JEDNOG neprekinutog materijalnog para u zadanom režimu, ne vrijeme života cijelog vrtloga, ne ukupno trajanje nakon izmjena parova. Za poprečni režim |μ|≤mu0, geometrijski član μ′ ima donju ogradu c_geom ν/l², c_geom=(1−mu0²)c0/d_+. Suprotno geometrijskom razdvajanju može raditi diferencijalno ubrzanje.

Na svakom trenutku podijeli izvor kanonskog tlaka oko sredine (X+B)/2, far izvori izvan kugle polumjera d_+ l/2+h, h>0. Na segmentu između materijalnih točaka udaljenost od far izvora≥h. Prethodna analitička Hesseova ograda daje ||Hess p_far||≤C_H rho_f Y/h³. Postavi a_far=−δgrad p_far/rho_f, a_near=−δgrad p_near/rho_f+νδΔu, dakle a=a_far+a_near. Definiraj potpisani otpor geometrijskom udaljavanju

    I_pair=−(n−μq)·a_near/s,
    F_pair=−(n−μq)·a_far/s.

Viskozni diferencijalni član ovdje nije nužno negativan niti lokalna disipacija; zadržava se s predznakom. Kako ||n−μq||=sqrt(1−μ²)≤1, |a_far|≤d_+ l C_H Y/h³, izbor h=(l² L0)^(1/3) (fiksni L0>0) daje

    |F_pair| ≤ C_H d_+ Y/(c0 ν L0),
    ∫_(t1)^(t2) |F_pair| dt ≤ C_H d_+ [E_phys(t1)−E_phys(t2)]/(c0 rho_f ν² L0).

Vrijedi uz pomičnu sredinu jer se dijeli trenutni prostorni izvor, ne diferencira maska. Integriranjem μ′=geom−I_pair−F_pair:

    c_geom ν(t2−t1)/l²
      ≤ 2mu0 + ∫_(t1)^(t2) I_pair dt
          + C_H d_+ ΔE_phys/(c0 rho_f ν² L0).

Ako I_pair≤(1−σ)c_geom ν/l² na cijelom režimu za σ∈(0,1], trajanje je ≤l²/(σ c_geom ν) [2mu0+C_H d_+ ΔE_phys/(c0 rho_f ν² L0)]. Općenito ostaje otvoren kumulativni POTPISANI otpor bliskog tlaka i diferencijalne viskoznosti, uključujući promjenu materijalnih parova. Ne tvrditi da E′ kontrolira taj integral, niti da se svaka koherentna konfiguracija raspada u zadanom univerzalnom vremenu. Uvjeti d≤d_+l,s≥c0ν/l,|μ|≤mu0 nisu izvedeni automatski iz maksimalne relativne gustoće. Ovo je geometrijska redukcija, ne završni P0 dokaz.

Negativne kontrole: točno periodičko neforsirano rješenje u=(exp(−νt)sin y,0,0), konstantan tlak. Materijalni par s y=0,π/2 ima smjer q=(1,0,0) za svako konačno t, iako s=exp(−νt)→0. Dakle relativni smjer može ostati koherentan zauvijek, bez održavanja jakog napajanja. Razmak na podignutom torusu r=((1−exp(−νt))/ν,π/2,0), μ raste od 0, par može izaći iz zadanog prostornog režima. Druga egzaktna lokalna kontrola: u=Ω e_z×x, p=rho_f Ω²(x²+y²)/2; za horizontalni par s=|Ω|d, μ=0, a=−Ω²r. Tlačni kutni član poništava geometrijski član, w·a=0, νδΔu=0. To je globalno afino beskonačnoenergetsko polje na R³, nije dopuštena konačnoenergetska putanja niti protuprimjer regularnosti. Pokazuje da održavanje kuta nije isto što i neto energetsko napajanje, pa se kutna doza ne smije automatski proglasiti disipacijom.

### 3. Gustoća energije i broj kubika: egzaktni prostorno-vremenski budžet

Za postojeći tent filter phi_l, nepromijenjen k_l(x)=rho_f/2[bar |u|²−|bar u|²], vrijedi identitet parova

    k_l(x)=rho_f/4 ∫∫ phi_l(a)phi_l(b)|u(x+a)−u(x+b)|² da db.

Ovo su dva nezavisna mjesta uzorkovana iz istog volumenskog filtra u ISTOM trenutku, ne jedan materijalni par praćen kroz cijelo vrijeme. Neka Y=∫|grad u|². Jensen na segmentu od a do b i translacijska invarijantnost dx daju
    ∫|u(x+a)−u(x+b)|² dx ≤ ∫|(a−b)·grad u(x)|² dx.
Za nezavisne tent pomake kovarijanca razlike je (l²/3)I, jer kovarijanca jednog pomaka iznosi (l²/6)I. Tonelli daje

    ∫ k_l dx ≤ rho_f l² Y/12,
    ∫_(t1)^(t2) ∫ k_l/l² dx dt ≤ [E_phys(t1)−E_phys(t2)]/(12ν).

Vrijedi i za mjerljivo l(t)>0 jer ne diferencira filter; NE zbrajati desnu stranu preko svih l bez dodatne višeskalne kontrole. Na fiksnoj l i za eta>0, Ω_(l,eta)(t)={x:k_l(x,t)≥eta rho_f ν²/l²}, slijedi iz Markovljeve nejednakosti

    ∫_(t1)^(t2) |Ω_(l,eta)(t)| dt ≤ l⁴ ΔE_phys/(12 eta rho_f ν³).

Jedinica m³ s, a k_l ostaje J/m³. Ako je |Ω|≥c l³ tijekom određenog režima, ukupno trajanje tog režima ≤l ΔE_phys/(12 c eta rho_f ν³). Ovo je kontrola količine prostora i trajanja, ne samo najveće vrijednosti u jednoj točki; ne pretpostavlja materijalnost filtra ili nepomično središte. Ne kontrolira maksimalnu gustoću bez donje prostorne mjere. Na torusu s fizičkim integralima i periodiziranim tentom vrijedi isti segmentni dokaz (na podignutoj domeni). Dimenzijski NS skaliranje l→l/λ, u→λu, T→T/λ², E→E/λ dopušta sumabilne cijene na sve sitnijim skalama. Globalni P0 i regularnost R³ OPEN.

### 4. Stvarno izvedena točkasta provjera, ne DNS

Lokalni samostalni pair_lifetime.py SHA256 3a67da3ce0393639c0e60c39b5848ceeea8c73800c09e47504ef6f7d74449af2, pair_lifetime.json SHA256 46ac90d7a62e799a758ff10fc90e9755e019cd1094eff303d1333bc0d36d5ec9. Polazne geometrije iz prethodnog relative_density_audit.py SHA256 2bd64c0b88a68896b78b2400665839d506044a1795beff23a5350b1bece65a9c; ponovno generirane istim formulama. N=64, T³ side 2π, TG i lokalizirani curl ±, bandwidth≤8, puni trenutni tlak i NS RHS s poznatom kvadratnom potporom≤16, bez trunciranja na ulazni band. 3 l=.35,.7,1.3, 24 reproducibilna para po stanju/l (tent pomaci, seed 20261216) oko mrežnog relativnog maksimuma, dvije ν=.015,.05, ukupno 432 kombinacije (216 parova, dva ν), ne nezavisne evolucije. Fourier evaluacija na off-grid točkama. Neovisna centralna razlika uz u(t±h,x±hu(x)) iz u±h u_t i pomaka prvog reda, h=2e−5 i 1e−5, provjerava trenutni tangent, NE evolucijsku konvergenciju. Maks. aps. pogreške μ′,v_L′,(|w_T|²/2)′,(r·w)′ za h=1e−5 redom 5.21656e−6,4.46073e−6,3.57313e−5,3.84098e−6; prethodni h daje približno 4 puta veće. Najveći skalirani defekt s nazivnikom max(1,abs(tangent)) 5.44477e−6. U 352 uzorkovane kombinacije s |μ|≤.5 i s≥ν/l, tlačni kutni doprinos negativan u 295, viskozni u 193, ukupni μ′ negativan u 132. Nisu provjere trajanja ni univerzalnog predznaka. Nema testa far/near R³ razdvajanja na periodičkim poljima.

9 zasebnih statičkih spektralnih/prostornih provjera ∫k_l: nezavisno iz konvolucije i iz Parsevala rho_f/2 Σ(1−|phi_hat|²)|u_hat|² uz fizički faktor volumena (2π)^3; maks aps. defekt 2.84217e−14, Y defekt 5.68435e−14. Omjer stvarnog ∫k_l prema l²Y/12 od .309838 do .970953; nema prekoračenja iznad 1e−9. Nisu novi DNS ili kontinuumski certifikati vremenskog integrala. Točno shear rješenje provjereno analitički, dodatne vrijednosti u JSON; rigid rotation negativna kontrola analitička. Nema novih RAW08 prozora, broj kontinuumskih kršenja nepoznat. Nema novog rasporeda, PDF verzije niti dupliciranja CHECKPOINT37. Sljedeći P0 korak: kontrolirati stvarnu potpisanu blisku dozu uz prebacivanje među materijalnim parovima na istim punim poljima, povezati s postojećim rekordnim D(L)J(L)≥ν L²/2. R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: obnova materijalnih oznaka i gustoćni saldo, višeskalna cijena zamjene

EGZAKTNO na glatkom dovoljno opadajućem neforsiranom R³ NS prefiksu, ν>0, konstantna fizikalna masena gustoća rho_f; NUMERIČKI neovisna trenutna kvadratura postojećih T³ polja. Nastavlja f6e4c0ca3c37fda6a80e452129707548981922a0, relativni tent ledger 06896b962044bee13e747f8776cb64b323ac133f i višeskalni gustoćni bound 43c9ad7b5ab3faff0cc06c8df4c2842d5e059a4a. Isti P0, ne nova kampanja ni tvrdnja bibliografske novosti. Pri provjeri originalni CHECKPOINT37 run 49744630872: smoke success, 96 failure, 128 in_progress; recovery pokrenut u paralelnom radu i očuvan, nije dupliciran.

### 1. Obnova parova bez stvaranja nove energetske zalihe

Na fiksnom l>0 neka phi_l(z)=l^(-3) Π_i(1−|z_i|/l)_+, bar označava konvoluciju pri centru x, v_l=bar u, w(y)=u(y)−v_l(x), k_l(x)=rho_f bar|w|²/2. Razmatraj glatku putanju centra c′=v_l(c,t). Uz materijalnu mapu X(a,t) i očuvanje volumena, jednočlana vjerojatnosna gustoća na početnim materijalnim oznakama a je phi_l(X(a,t)−c(t)), masa jedan. Dvočlana mjera je njezin produkt sa samom sobom. U trenutnim prostornim varijablama definiraj

    g_l(y;x,t)=(u(y,t)−v_l(x,t))·grad_y phi_l(y−x),  B_l(x,t)=∫|g_l|dy.
    ∫g_l dy=0,  ∫(g_l)_+dy=∫(g_l)_−dy=B_l/2.

Ovdje (g)_−=max(−g,0). Derivacija materijalne težine po putanji centra je g_l gotovo svugdje; tent je Lipschitz, bez površinske delta mjere u prvom derivatu. Neka e_w=rho_f|w|²/2. Za B_l>0 definiraj e_ul, e_izl kao sredine e_w s normaliziranim težinama (g)_+, (g)_−. Egzaktno iz relativne bilance:

    A_rel=∫ g_l e_w dy = (B_l/2)(e_ul−e_izl).

Za B_l=0 nema dotoka. Jedinice: B_l [1/s], e_ul,e_izl [J/m³], A_rel [W/m³]. Ovo su ulaz/izlaz TEŽINE prostornog filtra u materijalnim oznakama, ne nužno prijelaz kroz oštru fizičku plohu. Puna relativna gustoća je rho_f/4 dvostruki prosjek |u(y)−u(z)|²; derivacija produktne mjere daje isti A_rel jer ∫phi_l(z)|u(y)−u(z)|² dz=|w(y)|²+2k_l/rho_f i ∫g=0. Preostala materijalna derivacija brzina para daje relativni tlačni rad te νΔ k_l−D_rel iz prethodnog izvoda. Točan identitet ne pretpostavlja statističku neovisnost dinamike dvaju parova; produkt je definicija trenutačnog uzorkovanja.

Za normu ukupne varijacije vjerojatnosnih mjera d_TV=1/2 L¹, brzina varijacije produktne mjere ≤(1/2)∫∫ |g(y)phi_l(z)+phi_l(y)g(z)| dy dz ≤B_l. Prema tome potpuno zamijenjeni parovi (d_TV≥δ>0) na intervalu zahtijevaju ∫B_l(c(t),t)dt≥δ. Ne poistovjetiti TV s kinetičkom energijom. Proizvoljan skok centra ili njegov izbor c′≠v_l ima dodatni član (v_l−c′)·grad phi_l; ovaj bound se odnosi na fizičku izmjenu uz lokalno prosječno gibanje, ne na besplatno premještanje mjernog prozora. Puni tlak i viskoznost zadržavaju se u saldu, a obnova materijalnih oznaka sama ne garantira ni rast ni pad energije.

Komplementarno: za τ_l=bar(w⊗w), J3=rho_f bar(|w|²w)/2, Jp=bar(pw) egzaktno A_rel=−div_x J3−rho_f τ_l:grad v_l i P_rel=−div_x Jp, jer div v_l=0. Na opadajućem polju ili periodički, integral relativnog tlaka kroz sav prostor je nula, integral A_rel=−rho_f∫τ_l:S(v_l)dx. Dakle cirkulacija/redistribucija unutar relativnog polja razlikuje se od konverzije s filtriranim srednjim gibanjem. Lokalni tlak nije nužno malen. Ovdje ne pretpostavljamo da je neto deformacijski rad negativan.

### 2. Analitička ograda brzine zamjene iz stvarne gustoće roditeljskog volumena

Zadržavamo C_2=∫phi_l²/phi_(2l)=(8log2−4)^3 i C_g=8log2 (8log2−4)^2 iz prethodne Besselove leme, ∫|grad phi_l|²/phi_(2l)=3C_g/l². Uz v_(2l)=bar_(2l)u, k_(2l)=rho_f bar_(2l)|u−v_(2l)|²/2, Cauchy daje

    |v_l−v_(2l)|² ≤ 2(C_2−1) k_(2l)/rho_f,
    B_l² ≤ (3C_g/l²) [2k_(2l)/rho_f+|v_l−v_(2l)|²]
           ≤ 6C_g C_2 k_(2l)/(rho_f l²).

Prva ograda koristi phi_l/phi_(2l)−1 u L²(phi_(2l)), čiji je kvadrat norme C_2−1. Druga slijedi iz ponderiranog Cauchyja i varijancije oko v_l u roditeljskom filtru. Ne koristiti neintegrabilnu težinu |grad phi_l|²/phi_l na rubu tent filtra. Ovo je kontrola stvarne zamjene relativnim gibanjem u okolnom volumenu, ne apsolutnim uniformnim driftom. C_2≈3.68922446417, C_g≈13.23951780389, 6C_g C_2≈293.06131785563. Slabi prostorni derivati dovoljni.

Iz prethodne ∫k_(2l)dx≤rho_f (2l)²Y/12 slijedi

    ∫ B_l² dx ≤ 2C_g C_2 Y,
    ∫_s^t ∫ B_l² dx dt ≤ 2C_g C_2 ΔE_phys/(rho_f ν),

s 2C_g C_2≈97.68710595188. Vrijedi za fiksnu l ili prostorno jednaku mjerljivu l(t) jer se ne diferencira filter. Na kritičnom skupu Ω_(l,eta)={x:k_l≥eta rho_f ν²/l²}, eta>0, prethodna okupacija i Cauchy u prostoru-vremenu daju

    ∫_s^t ∫_Ω B_l dx dt ≤ sqrt(C_g C_2/(6eta)) l² ΔE_phys/(rho_f ν²).

Jedinica m³: volumen-ekvivalent obnove težina, NE broj fizičkih čestica ili energija. Budući da div v_l=0, centarska mapa pri fiksnoj l čuva volumen. Za bilo koju mjerljivu obitelj disjunktnih intervala po početnom centru a, cijelih u Ω, na kojima produktna mjera materijalnih oznaka prijeđe d_TV≥δ, broj N(a) zadovoljava ∫ N(a) da≤desna strana/δ. Ne implicira uniformni broj na svakoj pojedinoj trajektoriji.

### 3. Jača zajednička ograda potpunih obnova kroz sve prostorne skale

Neka l_j=2^(-j)l0, m_l=max_x bar_l e. Prethodna višeskalna gustoćna lema daje Σ_j l_j m_(l_j)≤C_d rho_f Y, C_d≈4.16839635224; tent m_l je ≤maksimalne kockaste gustoće jer phi_l=b_l*b_l. Definiraj B_j*=sup_x B_(l_j)(x,t). Kako k_(2l)≤m_(2l),

    Σ_j l_j³ (B_j*)² ≤ 6 C_g C_2/rho_f Σ_j l_j m_(2l_j)
                       = 3 C_g C_2/rho_f Σ_j l_j m_(l_j)
                       ≤ 3 C_g C_2 C_d Y.

Za konačan podskup skala koristimo ≤punom dyadičkom zbroju. Tonelli. Neka I_j bude vremenski skup kad postoji k_(l_j)≥eta rho_f ν²/l_j². Tada Σ_j 1_(I_j)/l_j≤C_d Y/(eta ν²). Cauchy u prostoru indeksa i fizičkom vremenu, te E_phys′=−rho_f νY, daju

    Σ_j l_j ∫_(I_j ∩ [s,t]) B_j* dt
      ≤ C_d sqrt(3 C_g C_2/eta) ΔE_phys/(rho_f ν²).

Za svaku j odaberi bilo koji niz disjunktnih vremenskih intervala unutar I_j∩[s,t], svaki uz vlastitu kontinuiranu putanju centra c′=v_(l_j), na kojima je k_(l_j)(c(t),t) iznad praga i promjena materijalne produktne mjere d_TV≥δ. Neka N_j bude broj takvih potpune-δ obnova. Ne brojiti više istodobnih centara na istoj skali kao jedan događaj niti proizvoljno preklopljene prozore; za prostorne obitelji vrijedi zasebna prethodna integralna ograda. Tada

    Σ_j l_j N_j ≤ C_d sqrt(3 C_g C_2) ΔE_phys/(δ sqrt(eta)rho_f ν²)
                ≈50.4583748147 ΔE_phys/(δ sqrt(eta)rho_f ν²).

Ovo kontrolira sve fiksne dyadičke skale u jednom budžetu, uključujući obnavljanje parova na različitim mjestima. Nema zbrajanja iste kinetičke zalihe ili lokalne disipacije. [Σ l_j N_j]=m. Dokazuje konačan broj δ-obnova na svakoj fiksnoj skali pod navedenim uvjetima, ne konačan ukupan broj preko beskonačno mnogo skala. Jedan događaj po geometrijski padajućoj l_j ima sumabilni trošak Σ l_j; ne zaključivati da je dokazano nemoguće beskonačno mnogo obnova. Niti je svaka energetska obnova nužno δ-promjena oznaka (npr. ista populacija može biti tlačno napajana). Za završetak P0 treba kontrolirati potpisanu energetsku RAZLIKU e_ul−e_izl i relativni tlak na istoj putanji te vezu s rekordnim troškom. Ako je e_ul≤e_izl, A_rel≤0 bez obzira na B_l; obrnut predznak moguć. Konačna brzina zamjene ili ponderiran broj nisu dokaz univerzalnog pada te razlike. R³ OPEN.

### 4. Stvarno izveden numerički replay

Lokalni renewal_audit.py SHA256 2cc394fe7655193a870ac5612de8d78f6f40dae839fedbb470bcc4b5570f2970, renewal_audit.json SHA256 d1e1b37ce040873de13021fb4d5825cd41bcc951e1fcf8f0922d05431589a118. Ulaz relative_density_audit.json SHA256 9b73c4633e603c960a478c1c6a3e82b2b6e1928cacf9ab61d00cd3e5f3d02111, isti TG i lokalizirani curl ± početni trigonometrijski polinomi, isti 30 centara/skala iz prethodne 60-kombinacijske provjere (ν nije parametar trenutnog g). Neovisna evaluacija brzine analitičkim trigonometrijskim formulama, normalizacija na prethodnoj 64³ mreži. Produktna Gauss-Legendre kvadratura na svakoj polovici osi tent potpore, 12 i 20 točaka po polovici. Nema novog NS vremenskog razvoja. Maks aps. defekt ∫g=0 3.55271e−15; defekt A=(B/2)(e_ul−e_izl) 6.03961e−14; razlika A prema prethodnoj neovisnoj Fourierovoj kubičnoj evaluaciji 1.77725e−12, razlika k 2.84217e−14. Maks promjena B pri 12→20 točaka .00635121 (apsolutni integrand nije gladak); nisu intervalne ograde kvadrature. Maks B/analitička gornja ograda .20236275, maks prekoračenje mean-shift ograde −.02243576; 10 pozitivnih, 10 negativnih i 10 numerički gotovo nultih A (prag 1e−8). Nema opaženog prekoračenja tih točkastih ograda; nije provjera trajanja, R³ kontinuuma ili broja TV događaja.

Primjer localized+, l=1.3, mrežni relativni maksimum: B=2.897251061, e_ul=18.840055063, e_izl=18.837030709, A=.004381157344, k=16.215463414, k_(2l)=4.108568686. Relativna razlika ulaza i izlaza ≈.01605%, iako je brzina izmjene velika. Na drugom, mrežnom maksimumu ukupne energije istog polja B=3.355433741, e_ul=19.213305432, e_izl=18.719870168, A=.827844667; odabir centra je bitan. Simulacijske jedinice, bez SI kalibracije. Analitička kontrola u→−u na fiksnom polju: g→−g, B ostaje isti, e_ul/e_izl se zamijene, A mijenja predznak; nije vremenski obrat NS. Nema novih RAW08 prozora niti kontinuumskih certifikata. Kod i JSON lokalni, bez tvrdnje udaljenog binarnog prijenosa. Ad hoc korisnički nastavak: bez novog dispatcha, rasporeda ili umjetne PDF verzije. Sljedeći korak: na stvarnim spremljenim vremenskim poljima provjeriti vezu energetskog kontrasta ulaz/izlaz, napajanja tlakom i rekordnih razina, ne brojiti samo bruto cirkulaciju. Global R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: energetski značajna obnova gustoće i Beltrami negativna kontrola

EGZAKTNO na glatkom dovoljno opadajućem neforsiranom R³ NS prefiksu, ν>0, konstantna fizikalna gustoća rho_f; EGZAKTNA negativna kontrola predznaka na T³. NUMERIČKI: stvarno izveden lokalni replay fiksnih T³ polja i kvadratura točnog rješenja, ne nova DNS. Baza 2646856f157f6fe4789a2ae9714be0143a28d81f, isti P0, ne nova neovisna grana ni tvrdnja bibliografske novosti. Pri provjeri originalni CHECKPOINT37 49744630872: smoke success, 96 failure, 128 in_progress. Ne duplicirati recovery.

### 1. Zašto se trajanje samog pozitivnog predznaka ne smije postulirati

Na torusu stranice 2π u normaliziranim jedinicama postavi U=(sin z,sin x+cos z,cos x), curl U=U, div U=0, ΔU=−U, u=a(t)U, a(t)=a0 exp(−νt), p=−rho_f a²|U|²/2 uz proizvoljnu prostorno konstantnu kalibraciju. To je točno neforsirano NS rješenje, jer je konvekcija gradijent |u|²/2. Za tent filter f=sinc(l/2)², f2=sinc(l)², sinc(s)=sin(s)/s. bar u=afU, |U|²/2=1+sin x cos z i bar(|U|²/2)=1+f² sin x cos z. Dakle k_l=rho_f a²(1−f²) je prostorno konstantan. Iz filtriranja U·grad(|U|²/2)=(cos x sin 2z−sin 2x sin z)/2=:F(x,z), čiji modovi imaju dvije različite frekvencije 1,2 po osima, dobiva se
    P_rel=rho_f a³ f(f2−f²) F, A_rel=−P_rel, D_rel=2ν k_l.
Za l=ν=1, a0=.1, c(0)=(0,0,π/4), c′=afU(c), pomaci x,z po apsolutnoj vrijednosti ≤a0 f/ν<.1 za sva t≥0. Zato F(c)=cos x sin z(cos z−sin x)>0 i f²>f2 (tan(l/2)>l/2). Slijedi A_rel>0, B_l>0 i e_ul−e_izl>0 za svako konačno t, iako k_l eksponencijalno pada i A_rel+P_rel=0. Ovo pobija zahtjev konačnog trajanja samog pozitivnog predznaka na periodičkoj domeni; nije R³ protuprimjer, nije kritični režim jakog napajanja i ne pobija regularnost. Potrebno je pragovati stvarni energetski značajan rad, zadržavajući potpisano poništenje.

### 2. Puni tlak i transport daju kontrolu pozitivne varijacije korijena relativne gustoće

Zadržavamo fizikalni e=rho_f|u|²/2, phi_l tent, v_l(x)=bar_l u, w(y)=u(y)−v_l(x), k_l(x)=rho_f bar_l|w|²/2, κ_l(t)=sup_x k_l(x,t). E_phys=∫e, Y=∫|grad u|², E_phys′=−rho_f νY. Pretpostavimo glatki prefiks s dovoljnim opadanjem i Soboljevljevim normama; κ_l je lokalno Lipschitz, maksimum dosegnut za κ_l>0, a pri κ_l=0 svi lokalni prozori imaju nultu varijancu i u je prostorno konstantan, odnosno nula na R³ s konačnom E. Ograde ne zahtijevaju visok kontrast κ_l/m_(2l), lokalizaciju tlaka ni glatku trajektoriju maksimuma.

Na C=x+[-l,l]^3 treba kontrolirati neponderirani w, jer tent nestaje na rubu. Podijeli C na osam kocki stranice l s centrima z=x+(±l/2,±l/2,±l/2). Na svakoj C_z vrijedi phi_l(y−z)≥1/(8l³), stoga ||u−v_l(z)||²_(L²(C_z))≤16l³κ_l/rho_f. Za svaki par centara x,z definiraj μ_overlap=∫min(phi_l(y−x),phi_l(y−z))dy. Produkt minimuma jednodimenzionalnih faktora daje donju ogradu μ_overlap≥(3/4)^6=:μ0, jer jednodimenzionalni preklop za pomak h s |h|≤l/2 iznosi (1−|h|/(2l))². Integracija |v_l(x)−v_l(z)|² prema toj preklopnoj mjeri i |a+b|²≤2(|a|²+|b|²) daje |v_l(x)−v_l(z)|²≤8κ_l/(rho_f μ0). Minkowski na svakoj kocki, zbroj kvadrata na disjunktnih osam kocki i Holder daju
    ||w||_(L^(3/2)(C)) ≤ C_w l² sqrt(κ_l/rho_f), C_w=4(4+sqrt(8/μ0))≈42.817679405.
Također |v_l|≤||phi_l||_(6/5)||u||6=l^(−1/2)(10/11)^(5/2)||u||6, pa
    ||w||_(L6(C))≤c6||u||6, c6=1+sqrt(2)(10/11)^(5/2)≈2.114379938.
Na R³, kanonski tlak p=rho_f R_i R_j(u_i u_j) zadovoljava ||p||3≤C_P rho_f ||u||6² za konačnu tensor Calderon-Zygmund konstantu C_P. Koristi homogenu Soboljevljevu konstantu C_S s ||u||6≤C_S sqrt(Y). Uz ||grad phi_l||∞≤sqrt(3)/l⁴ i interpolaciju ||w||3³≤||w||_(3/2)||w||6²:
    |A_rel|+|P_rel|
     ≤ sqrt(3)/l⁴ ||w||_(L^(3/2)(C)) [rho_f ||w||_(L6(C))²/2+||p||3]
     ≤ C sqrt(rho_f κ_l) Y/l²,
    C=sqrt(3) C_w C_S²(c6²/2+C_P).
Sve ograde za svaki centar x; C je konačan, ne evaluiramo nepoznate operatorne konstante numerički i ne prenosimo R³ C na T³. [A]=[P]=W/m³. Na maksimumu κ_l difuzija je nepozitivna, transport v_l·grad k_l iščezava i D_rel≥0, stoga
    κ_l′ ≤ C sqrt(rho_f κ_l) Y/l²,
    Var_+(sqrt(κ_l);[s,t]) ≤ C [E_phys(s)−E_phys(t)]/(2sqrt(rho_f)ν l²).
Drugi rezultat slijedi i regularizacijom sqrt(κ_l+ε) pa ε→0; pozitivna varijacija definirana supremumom preko konačnih particija. Ovo je kontrola stvarne relativne gustoće, uključujući ponovno napajanje istih parova i zamjene materijalnih oznaka. Ne zahtijeva TV-promjenu parova.

### 3. Ograda energetskog troška i trajanja jakog izvora

Za bilo koji interval [s,t] s povećanjem κ_l, gornja varijacijska ograda daje stvarnu donju cijenu
    ΔE_phys ≥ (2 sqrt(rho_f) ν l²/C) [sqrt(κ_l(t))−sqrt(κ_l(s))]_+.
Za potpun uzlazni prijelaz κ_l od eta rho_f ν²/l² do 2eta rho_f ν²/l² (eta>0) slijedi ΔE_phys ≥ 2(√2−1)√eta rho_f ν² l/C. Broj takvih disjunktnih obnova na fiksnoj skali je konačan, bez obzira na promjenu centara. Za vremenski disjunktne događaje čak na različitim fiksnim skalama l_j vrijedi
    Σ_events l_j ≤ C ΔE_phys,total/[2(√2−1)√eta rho_f ν²].
Ne zbrajati preklopljene događaje kroz više skala bez dodatnog argumenta; ovo nije isti ledger kao broj TV-obnova. Niti se time dokazuje nesumabilna cijena: l_j=l0 2^(−j) ima konačan zbroj. NS skaliranje u_lambda=λu(λx,λ²t) daje κ_(l/λ),lambda=λ²κ_l, E_phys,lambda=E_phys/λ i trajanje/λ². Cijena ∝l ima upravo to skaliranje. To ne isključuje jači dinamički rezultat na jednoj fiksnoj putanji.

Na režimu κ_l≥eta rho_f ν²/l², definiraj S_l= sup_x [(B_l/2)(e_ul−e_izl)_+ +(P_rel)_+]/κ_l (B=0 doprinos 0). Iz punog bounda slijedi
    ∫_(kritični režim ∩ [s,t]) S_l dr ≤ C ΔE_phys/(√eta rho_f ν² l).
Ako je dodatno S_l≥bν/l², b>0, ukupna mjera TAKVIH vremena ≤ C l ΔE_phys/(b√eta rho_f ν³). Ovo je konačan budžet energetски značajnog pozitivnog izvora po fiksnoj skali, nije ograda trajanja samog predznaka ni konačan kvadratni viskozni sat svih skala. S_l uzima zbroj pozitivnih dijelova i zato ne koristi sva potpisana poništenja.

Kompozicija s postojećim kontrastnim prigušenjem: na neprekinutom intervalu s κ_l≥γ m_(2l), γ>C_a, eta rho_f ν²/l²≤κ_l≤M0 rho_f ν²/l², prethodna lema daje D_rel≥c_rel(γ)νκ_l/l², c_rel=π²(1−sqrt(C_a/γ))². Tada
    (log κ_l)′≤ S_l−c_rel ν/l²,
    t−s ≤ l² log(M0/eta)/(c_rel ν) + C l ΔE_phys/(c_rel √eta rho_f ν³).
Sada ne pretpostavljamo da je bliski dotok manji od disipacije: puni dotok je kontroliran stvarnim energetskim gubitkom, uz pretpostavke režima. Ranija direktna okupacijska ograda također daje subkritičan vremenski budžet; ne tvrdi se da je ova nužno stroža. Za P0 još treba jača, nesumabilna kontrola niza stvarnih koncentracijskih prijelaza i veza s rekordnim D(L)J(L)≥ν L²/2. Global R³ OPEN.

### 4. Stvarno izveden lokalni audit

duration_audit.py SHA256 57765ab7679dabe5f974844f171157d796e54c11cc565dcc004fffab1a6a3dbc, duration_audit.json SHA256 188f6c805a38a7d961f513b026ebca398df75d9e0c7e7d18b8bd935d26be3d5a. Ulazi relative_density_audit.json SHA256 9b73c4633e603c960a478c1c6a3e82b2b6e1928cacf9ab61d00cd3e5f3d02111 i renewal_audit.json SHA256 d1e1b37ce040873de13021fb4d5825cd41bcc951e1fcf8f0922d05431589a118. Isti TG/localized± početni Fourierovi polinomi, 30 starih centara/skala; neovisna evaluacija lokalnih L^(3/2), L6 normi na produktnoj Gauss-Legendre kvadraturi 12/20 po polovici osi; puni periodički tlak iz tensor Poissonova operatora, globalne fizičke norme na 64³/96³ istog stanja. Max razlika kvadrature L^(3/2) .000104356, L6 5.58173e−7, globalnog ||p||3 6.14511e−7; max ratio L^(3/2) prema cover ogradi .177380, L6 prema normnoj .489385. Max omjer |A|+|P| prema direktnoj Holderovoj ogradi s izračunatim normama .00453957, prema široj cover/Holder ogradi .0001370495; 0 opaženih prekoračenja uz 1e−8. Za κ u dijagnostici uzet stari mrežni maksimum, ne certificirani globalni maksimum; R³ Soboljevljeve/Riesz konstante nisu numerički provjerene. Ograda je vrlo konzervativna. Max defect stare neovisne exchange rekonstrukcije 1.74172e−12. Nema novog vremenskog DNS-a.

Točna Beltrami kontrola iz odj.1: analitička evolucija u, samo numerička ODE integracija centra u τ=f a0(1−exp(−νt))/ν te nezavisna Gauss kvadratura na 7 vremena 0,.1,.5,1,2,5,10. Max |A+P| 3.38813e−20, max |k_quad−k_exact| 6.50521e−19, relativni A defekt 2.14856e−16; predznak za sva konačna vremena proizlazi iz analitičkog dokaza, ne uzorkovanja. Pri t=0 A=6.307717e−5, e_ul−e_izl=.001373399, k=.0015471212; pri t=10 A=5.175284e−18 i k=3.188854e−12. Simulacijske jedinice, ne kalibrirani SI. Nema novih RAW08 prozora, kontinuumskih certifikata, nezavisnih PDE evolucija ili punih CHECKPOINT37 polja. Nema novog dispatcha, rasporeda ili umjetne PDF verzije. Sljedeća obveza: spojiti dokaz stvarnih energetskih obnova s nesumabilnim rekordnim troškom; ne pokušavati dokazati konačno trajanje pozitivnog predznaka samog po sebi. Global R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: zajednička višeskalna varijacija stvarne gustoće iz punog NS operatora

EGZAKTNO na glatkom dovoljno opadajućem neforsiranom R³ NS prefiksu, ν>0, konstantna fizikalna gustoća rho_f; NUMERIČKI samo fiksni periodički Fourierovi polinomi. Nastavlja 9b8e16603e2615d1e1bed04e2b57a677303c0df8. Isti P0, bez tvrdnje bibliografske novosti. Cilj je ukloniti prethodnu potrebu da se obnove gustoće na RAZLIČITIM skalama događaju u disjunktnim vremenskim intervalima; ne tvrdi se da je time dokazana nesumabilna cijena. Pri pregledu originalni CHECKPOINT37 run 49744630872: smoke success, 96 failure, 128 in_progress, API daje samo smoke artefakt 16972649403. Recovery već pokrenut u prethodnom paralelnom radu; ne duplicirati.

### 1. Lokalni izvor i pokriće potpore

Neka K_j=2^j K0, l_j=1/K_j za j∈Z, phi_l tent filter prethodnih odjeljaka, v_l=bar_l u, w=u−v_l(x), k_l(x)=rho_f bar_l|w|²/2, κ_l=sup_x k_l(x). E_phys′=−rho_f νY, Y=∫|grad u|². Puni relativni izvor A_l=∫grad phi_l·w rho_f|w|²/2, P_l=∫grad phi_l·w p. Na C=x+[-l,l]^3 može se oduzeti prostorno konstantni tlak bar_l p(x), jer div_y w=0. Postavi U_l(x)=||w||_(L4(C)), V_l(x)=||p−bar_l p(x)||_(L2(C)). Iz ranijeg argumenta pokrića osam kocki i preklopa tent mjera:
    ||w||_(L2(C))≤ C_w l^(3/2) sqrt(κ_l/rho_f),
    C_w=sqrt(8)(4+sqrt(8/μ0)), μ0=(3/4)^6.
Hölder i ||grad phi_l||∞≤sqrt(3)/l⁴ daju
    l² (|A_l|+|P_l|)/sqrt(rho_f κ_l)
        ≤sqrt(3) C_w [ (1/2) l^(-1/2) U_l² + l^(-1/2) V_l/rho_f ].
Koristi κ_l>0; nulti slučaj trivijalno u=0 na R³. To je točkasta kontrola za svaki centar, bez glatkog praćenja maksimuma. Ne zamijeniti ||w||_(L2(C)) ponderiranom normom uz singularnu inverznu tent težinu.

### 2. Brzinske ljuske: zbroj bez faktora broja skala

Unitarnom Fourierovom normalizacijom C_F=(2π)^(-3/2)sqrt(4π/3), neka u_i oštra disjunktna ljuska K_i/2≤|ξ|<K_i, a_i=||grad u_i||₂, Σ_i a_i²=Y. Koriste se samo L² projektori i Bernstein/Cauchy, bez Lp omeđenosti oštrog radijalnog reza. Za i≤j, oscilacija u_i−bar_l u_i između dviju točaka C omeđena je 2sqrt(3)l||grad u_i||∞, ||grad u_i||∞≤C_F K_i^(3/2)a_i. Za i>j, ||u_i||4²≤||u_i||∞||u_i||₂≤4 C_F K_i^(-1/2)a_i², ||phi_l||_(4/3)≤l^(-3/4). Minkowski zato daje
    l_j^(-1/4) sup_x U_(l_j)(x) ≤ A_j,
    A_j = L Σ_(i≤j) 2^(-3(j−i)/2) a_i + H Σ_(i>j) 2^(-(i−j)/4) a_i,
    L=2sqrt(3) 8^(1/4) C_F, H=2sqrt(C_F)(1+8^(1/4)).
Diskretna Youngova nejednakost:
    Σ_j A_j² ≤ L_A² Y,
    L_A=L/(1−2^(-3/2))+H 2^(-1/4)/(1−2^(-1/4)).
Granica konačnih Fourierovih zbrojeva valjana u lokalnom L4 (u∈H1); geometrijski kernel daje apsolutnu sumabilnost svake desne strane. Točna razlika brzina uklanja skoro uniformne niske modove; visoki modovi imaju pad u L4.

### 3. Puni Poissonov tlak: izravni dokaz sumabilne poluderivacije u ljuskama

Neka p_i odgovarajuće tlačne ljuske, b_i=K_i^(1/2)||p_i||₂/rho_f. Za i≤j, ||grad p_i||∞≤C_F K_i^(5/2)||p_i||₂; za i>j koristi globalni L² i ||phi_l||₂≤l^(-3/2). Kao gore,
    l_j^(-1/2) sup_x V_(l_j)(x)/rho_f ≤ B_j,
    B_j = L_p Σ_(i≤j) 2^(-2(j−i)) b_i + H_p Σ_(i>j) 2^(-(i−j)/2) b_i,
    L_p=2sqrt(3)sqrt(8) C_F, H_p=1+sqrt(8).

Poissonov tensor simbol ima Frobeniusovu normu jedan: |p_hat|≤rho_f |(u⊗u)_hat|_F. Za ulazne ljuske a≤b (ovdje a,b cijeli indeksi), produkt u_a⊗u_b ima potporu |ξ|<2K_b i ||u_a⊗u_b||₂≤4 C_F K_a^(1/2)K_b^(-1)a_a a_b. Zbroj izlaznih težina Σ_(i≤b+1) K_i^(1/2)=sqrt(2) K_b^(1/2)/(1−2^(-1/2)). Preko svih uređenih parova, simetrija faktor najviše 2 i Cauchy Σ_b a_(b−n)a_b≤Y:
    Σ_i b_i ≤ C_P Y, C_P=8sqrt(2) C_F/(1−2^(-1/2))².
Dokaz prvo na konačnim ulaznim ljuskama, zatim u→u u L4, produkti u L2, tlak u L2 po Parsevalu i Fatou. Nema pretpostavke lokalnosti tlaka u stvarnom prostoru. To je standardni tip Besov produktne ograde, ovdje eksplicitno izveden za isti funkcional. Posljedično
    Σ_j B_j ≤ L_B C_P Y,
    L_B=L_p/(1−2^(-2))+H_p 2^(-1/2)/(1−2^(-1/2)).
Ne zanemaruje se daleki tlak niti se neovisno zbraja isti tlačni rad više puta bez matematičke ograde.

### 4. Jači zajednički energetski budžet stvarnih obnova

Definiraj S_j=l_j² sup_x (|A_(l_j)|+|P_(l_j)|)/sqrt(rho_f κ_(l_j)). Odjeljci 1–3 daju egzaktne točkaste ograde
    S_j ≤ sqrt(3) C_w (A_j²/2+B_j),
    Σ_j S_j ≤ C_* Y, C_*=sqrt(3) C_w (L_A²/2+L_B C_P).
Konstanta konačna, neovisna o broju skala i K0. [S_j]=[Y]=L³/T². Ograda koristi pune izvore, a potpisani neto rad može biti puno manji. Na maksimumu κ_l difuzija nepozitivna, transport iščezava, D_rel≥0, pa l_j² (sqrt(κ_(l_j)))′_+ ≤ sqrt(rho_f) S_j/2 a.e. Regularizacija korijena kao ranije. Tonelli i E_phys′ daju za proizvoljan interval:
    Σ_j l_j² Var_+(sqrt(κ_(l_j));[s,t])
      ≤ C_* ΔE_phys/(2sqrt(rho_f)ν).
NOVO naspram 9b8e166: jedan budžet za SVE skale, događaji na različitim skalama SMIJU se vremenski preklapati; ne zbrajamo iste fizikalne gubitke, nego summabilnu normnu ogradu iz disjunktnih Fourierovih ljuski. Na svakoj pojedinoj skali računati samo disjunktne uzlazne prijelaze. N_j broj potpunih prijelaza κ_j od η_j rho_f ν²/l_j² do 2η_j rho_f ν²/l_j², s unaprijed fiksnim η_j>0. Tada
    Σ_j sqrt(η_j) l_j N_j ≤ C_* ΔE_phys/[2(sqrt(2)−1)rho_f ν²].
Vrijedi bez identičnog centra kroz vrijeme i bez pretpostavke TV-zamjene parova. Kontrola repa: za j≥J desna strana se može zamijeniti s vremenskim integralom sqrt(3)C_w(A_j²/2+B_j) samo tih skala, koji teži nuli kad J→∞ jer je zbroj integrabilan. Time se dobiva konkretan spektralno razlučen budžet, ne samo globalni Y po svakom kubiku. Nema procjene BRZINE tog nestajanja prema l_J. Jedna obnova po l_j=2^(-j)l0 uz fiksni η ima sumabilni trošak, pa još ne slijedi globalna regularnost. Potrebna je dinamička zabrana kaskade ili jači rekordni budžet na istoj proizvoljnoj R³ putanji; skaliranje NS upozorava protiv bezuvjetne uniformne cijene po događaju iz same E i ν. Ne uvoditi novu kampanju. Global R³ OPEN.

### 5. Izveden lokalni audit

Lokalni multiscale_audit.py SHA256 576bc4dec7a227beae7c7c7471e508c3c6044fc0e7730ae50137e6bccd33a101, multiscale_audit.json SHA256 42cfd4911821a49c0031b7660f495d4aa29f3f80f57198bb867605024bfa0b79. Ponovno generirani isti TG i localized curl ± Fourierovi polinomi prethodnih provjera; N80, T³ side 2π, rho_f=1, ulazni band≤8, tlak band≤16, kvadratni tlak i četvrti brzinski moment band≤32<40, bez trunciranja izvora na ulazni band. Točna box/tent Fourierova multiplikacija u realnoj aritmetici, FP evaluacija na mrežno maksimalnim relativnim centrima. 8 dyadičkih l od 2 do 1/64, tri stanja, 24 kombinacije, ne neovisne putanje. Periodički C_F,T=sqrt(27/(2π)^3) iz broja cjelobrojnih modova za K_i≥1, nulti mod brzine/tlaka isključen; R³ konstante nisu zamijenjene sredinama. Maks relativni omjer prema cover L² ogradi .18682959, prema brzinskom kernelu .06508295, prema tlačnom kernelu .19208425; max |A|+|P| prema izravnom lokalnom Hölderu .00348723, prema široj shell ogradi .00000279398. Max omjer tlačnog ponderiranog zbroja prema C_P Y .00159326. Max tlak covariance/gradient identitetski defekt 8.69527e−13, max Y shell defekt 4.54747e−13. Nema opaženog prekoračenja tih konačnih dijagnostičkih ograda. Ograde su jako široke; ovo ne validira globalne maksimuma ni kontinuumski vremenski broj događaja. Primjer localized±: Y=2439.581619 (fizički integrali u normaliziranim simulacijskim jedinicama), Σ K_i^(1/2)||p_i||₂=169.121603, sum normalized source kroz 8 skala=5.344509, izravni lokalni Holder zbroj=1655.900651. Nema SI kalibracije. Nema novog DNS-a, 161 arhivskih punih stanja ili novih RAW08 prozora; nisu dostupna puna CHECKPOINT37 polja iz promatranog runa pri provjeri. Nema promjene rasporeda ni umjetne PDF verzije. Sljedeći konkretni P0 cilj: na stvarnim vremenskim poljima odrediti brzinu gašenja visokofrekvencijskog repa zajedničkog izvora A_j²/2+B_j u odnosu na l_j i povezati s postojećom rekordnom cijenom, ne ponavljati statičke identitete kao dokaz globalne regularnosti.


## 16.12.2026 — RECHARGE-CLOSURE10: kritična doza disipacije po ljusci i kvantitativni rep gustoće

EGZAKTNE analitičke ograde na glatkom opadajućem neforsiranom R³ NS prefiksu; UVJETNI kriterij nastavka s eksplicitnim dokazom; NUMERIČKI samo fiksna periodička polja i stari grubi ledger. Baza 558c47da896b0078384c48d584341841bbcf1750; isti P0, bez tvrdnje bibliografske novosti. Cilj je brzina gašenja zajedničkog izvora po ljuskama. Originalni CHECKPOINT37 49744630872: smoke success, 96 failure, 128 in_progress pri provjeri. Nema novog dispatcha, ne duplicirati recovery.

### 1. Nestlačivost pojačava lokalnost Poissonova tlaka

Zadržavamo K_i=2^i K0, l_i=K_i^(-1), i∈Z, a_i=||grad u_i||₂ za disjunktne oštre radijalne ljuske K_i/2≤|ξ|<K_i, Σa_i²=Y. b_i=K_i^(1/2)||p_i||₂/rho_f. Za pojedini uređeni ulazni par u_a,u_b (a≤b), p_ab=rho_f ∂i∂j(-Δ)^(-1)(u_(a,i) u_(b,j)). Oba polja su solenoidalna, pa
    -Δ p_ab=rho_f Σ_ij (∂j u_(a,i))(∂i u_(b,j)).
Ako b−a≥3, izlazni Fourierov nosač je 3K_b/8≤|ξ|<2K_b. Parseval, Cauchy za matričnu kontrakciju i Bernstein daju
    ||p_ab||₂/rho_f ≤ (8/3)^2 C_F K_a^(3/2)K_b^(-2) a_a a_b.
Dodatni faktor K_a/K_b u usporedbi s prijašnjim produktnim boundom; ne tvrdi se univerzalni predznak tlaka. Za b−a≤2 ostaje prethodni bound 4C_F K_a^(1/2)K_b^(-1) a_a a_b. Zbrojem izlaznih težina K_i^(1/2), i≤b+1, obje se procjene mogu objediniti:
    Σ_i K_i^(1/2)||P_i p_ab||₂/rho_f
       ≤ C_0 2^(-3(b−a)/2) a_a a_b,
    C_0=16sqrt(2) C_F/(1−2^(-1/2)).
Uzimamo široku konstantu 16 jer 4*2^(b−a)≤16 za bliske ljuske, a (8/3)^2<16 za udaljene. C_F kao prethodno, unitarni Fourier. Nema nedopuštenih Lp oštrih projekcija.

### 2. Kvantitativna repna ograda iz stvarnih ljuski

Fiksiraj 1<α<2 (npr. α=3/2) i J. Definiraj težinu
    w_i=min(1,2^(α(i−J))).
Za j≥J je w_j=1; omjer w_j/w_i≤2^(α(j−i)_+). Koristimo prethodni dokaz S_j≤sqrt(3) C_w(A_j²/2+B_j), A_j i B_j geometrijske konvolucije a_i i b_i, njihove konstante L,H,L_p,H_p iz 558c47d. Diskretna Youngova nejednakost na sqrt(w_j) A_j, odnosno w_j B_j daje
    Σ_j w_j A_j² ≤ L_Aα² Σ_i w_i a_i²,
    L_Aα=L/(1−2^(-(3/2−α/2)))+H 2^(-1/4)/(1−2^(-1/4)),
    Σ_j w_j B_j ≤ L_Bα Σ_i w_i b_i,
    L_Bα=L_p/(1−2^(-(2−α)))+H_p 2^(-1/2)/(1−2^(-1/2)).
Za pressure par u_a,u_b izlaz i≤b+1 ima w_i≤2^α w_b. Zadržavanjem dodatnog low-high poništenja iz odj.1 i koristeći w_b/w_a≤2^(α(b−a)), simetriju faktor ≤2 i Cauchy na sqrt(w_i)a_i:
    Σ_i w_i b_i ≤ C_Pα Σ_i w_i a_i²,
    C_Pα=2^(1+α) C_0/(1−2^(-(3/2−α/2))).
Dokaz prvo na konačnim ulaznim ljuskama, zatim L4 konvergencija brzine, L2 produkata/tlaka i Fatou. Odatle

    Σ_(j≥J) S_j ≤ C_α Σ_i min(1,(K_i/K_J)^α) a_i²,
    C_α=sqrt(3) C_w(L_Aα²/2+L_Bα C_Pα).

Ovo je jača lokalizacija od samog C_*Y. Spore ljuske imaju geometrijski pad s eksponentom α>1, visoke ljuske ostaju s punom težinom. Dimenzije S_j i a_i² = L³/T². Ne dokazuje brzinu gašenja visoke DISIPACIJE; daje egzaktni kernel kojim se ona prenosi u izvor gustoće.

### 3. Kritična doza disipacije po pojedinoj ljusci

Na [0,T), T<∞ hipotetsko maksimalno glatko vrijeme, u0 glatko opadajuće i omeđeno. Neka
    d_i=∫_0^T a_i² dt,  ΔE_i=rho_f ν d_i,  q_i=K_i d_i/ν=K_i ΔE_i/(rho_f ν²).
Iz ukupnog E′=−rho_f νY slijedi Σ d_i≤E_phys(0)/(rho_f ν). ΔE_i je stvarna disjunktna viskozno disipirana energija, NE neto transfer ni ugniježđeni rep. q_i bezdimenzijski.

U prethodnoj varijacijskoj ogradi po jednoj skali l_J² (sqrt κ_J)'_+ ≤sqrt(rho_f) S_J/2 primijeni novi rep:
    sup_(t<T) l_J sqrt(κ_J(t))/(sqrt(rho_f)ν)
       ≤ l_J sqrt(κ_J(0))/(sqrt(rho_f)ν)
           + (C_α/(2ν)) K_J Σ_i w_i d_i.
Identitet težina za i≥J: K_J w_i/K_i=2^(-(i−J)); za i<J: 2^(-(α−1)(J−i)). Ako Qcrit=limsup_(i→∞) q_i<∞, zbroj na i≥I omeđuje (Qcrit+ε)L_q, L_q=2+2^(-(α−1))/(1−2^(-(α−1))). Dio i<I teži nuli kao K_J^(1−α) jer Σ_i d_i<∞ i K_i≤K_I. Početni član teži nuli jer u0 omeđen. Dakle

    limsup_(J→∞) sup_(t<T) l_J² κ_J(t)/(rho_f ν²)
       ≤ (C_α L_q Qcrit/2)².

U posebnom slučaju q_i→0, slijedi uniformno nestajanje kritične relativne gustoće. Ovo je kontrola svih prethodno razmatranih obnova na jednoj putanji, bez zbrajanja iste energije preko skala.

### 4. Izravna veza s nastavkom glatkog rješenja, ne samo kriterij bez dokaza

Prethodna Besselova relacija 06896b9 daje m_l≤κ_l+C_2 m_(2l), C_2=(8log2−4)^3<4, za m_l=max phi_l*e i e=rho_f|u|²/2. U kritičnim gustoćnim jedinicama a_J^dens=l_J² m_J/(rho_f ν²), z_J^dens=l_J² κ_J/(rho_f ν²):
    a_J^dens≤z_J^dens+(C_2/4) a_(J−1)^dens.
Za fiksnu nisku skalu sup a_J^dens konačan iz m_l≤E_phys(0)/l³. Iteracijom i geometrijskim zbrojem
    limsup_J sup_(t<T) a_J^dens ≤ (C_α L_q Qcrit/2)²/(1−C_2/4).
Posebno q_i→0 implicira uniformno nestajanje ukupne kritične gustoće. Nije potrebno postulirati monotono smirivanje.

Dokaz da je dovoljno malo uniformno kritično m_l doista kriterij nastavka: pretpostavimo suprotno konačan H1 slom. Tada ||u||∞ mora biti neomeđen (ako je omeđen, enstrofijska bilanca P≤||u||∞ sqrt(YX), Young i Gronwall daju omeđen H1 i standardni nastavak glatkog rješenja). Odaberi vremena t_n<T prvog dosega sve većih rekorda U_n=||u(t_n)||∞, tako da ||u||∞≤U_n na cijelom prethodnom intervalu. Na [t0,t_n], t0=t_n−γν/U_n²≥0 za velike n. Blaga NS formula s konvektivnim izvorom P(u·grad u) daje za τ>0
    ||grad u(t0+τ)||∞ ≤ C_h U_n/sqrt(ντ)
      + C_k ∫_0^τ ||u||∞ ||grad u(t0+s)||∞/sqrt(ν(τ−s)) ds.
Konstante univerzalne: ∇ e^(νtΔ) P ima L1 kernel ≤C_k/sqrt(νt) jer P=I+∂i∂j(-Δ)^(-1) i ∫_(νt)^∞ ||∂³ G_s||1 ds≤C/sqrt(νt). Nema L∞ omeđenosti samog Leray operatora. Za M(τ)=sup_(0<s≤τ) sqrt(νs)||grad u(t0+s)||∞ dobiva se
    M(τ)≤C_h U_n + π C_k U_n sqrt(τ/ν) M(τ).
Odaberi γ>0 s π C_k sqrtγ≤1/2. Pri t_n:
    ||grad u(t_n)||∞ ≤ C_G U_n²/ν, C_G=2C_h/sqrtγ.
Na točki maksimuma (ili proizvoljno blizu maksimuma uz manji radijus) tada |u|≥U_n/2 na kugli radijusa r_n=ν/(2C_G U_n). Glatko opadanje daje dosegnut maksimum. Odaberi dyadičku l_J s r_n/(2sqrt3)<l_J≤r_n/sqrt3; cijela tent potpora je unutar kugle. Slijedi
    m_(l_J)(t_n)≥rho_f U_n²/8,
    l_J² m_(l_J)(t_n)/(rho_f ν²) ≥ c_rec=1/(384 C_G²)>0.
Kako U_n→∞, J→∞. Kontradikcija s uniformno malom kritičnom gustoćom. Dakle dovoljan kriterij je
    limsup_(i→∞) K_i ΔE_i/(rho_f ν²)
       < 2 sqrt((1−C_2/4)c_rec)/(C_α L_q).
Posebno vrijedi ako ΔE_i=o(rho_f ν²/K_i). Obrnuto, hipotetski konačni slom nužno zahtijeva limsup kritične doze ≥pozitivan univerzalni prag. Ovaj dokaz je uvjetni, ne izvodi q_i→0 iz konačnog ΣΔE_i. Geometrijski niz ΔE_i=c rho_f ν²/K_i ima konačan ukupni budžet uz q_i=c. To je skalarni protuprimjer zaključku iz same energije, ne NS putanja. Pravi preostali P0 zadatak: na jednoj proizvoljnoj R³ putanji kontrolirati q_i, odnosno pokazati dodatnu nelinearnu zabranu održavanja kritične doze u beskonačnom repu. Nije zatvoren globalni dokaz niti dokazana nesumabilna cijena.

### 5. Stvarno izveden audit

Lokalni /mnt/data/drnas_shell_dose/audit.py SHA256 c776223a79608ac56e2c9df4f8fc9e2c45ec3c268696205635acf56646bbdf22, audit.json SHA256 439ffd5944117c101b3e1364591932cbed844056463bb7d9615cd6098b76f6e3. Ponovno generirani isti TG i localized curl ± polinomi na 48³ (ulazni kubični band≤8, produkt≤16), periodički fizički integrali u normaliziranim simulacijskim jedinicama; ne nova vremenska evolucija. Isti 24 prethodna uzorkovana centra/scale iz multiscale_audit.json, provjeren njegov SHA u izlazu. Dva odvojena nisko-visoka para (a=1,b=4) localized±, zapravo jedna geometrija i obrat znaka, ne neovisni slučajevi; tlak iz tensor Poissonova operatora i iz derivacija gradijenata nezavisno rekonstruiran. Max L2 defekt 1.47145e−18, ||p_ab||₂=.0008937985, gornja ograda .039597495, omjer .0225721. 24 ponderirane repne usporedbe α=1.5, max omjer uzorkovanog izvora prema široj ogradi 5.61992e−9, max ponderirani pressure/Besov omjer .000202921. Nema uzorkovanih prekoračenja, ali ograde su vrlo široke; nisu intervalno certificirani maksimumi, nisu R³ numerički test ni provjera kriterija u beskonačnom repu. U periodičkom normaliziranom dokazu korišten C_F,T=sqrt(27/(2π)^3) za K_i≥1 i nulti mod nula; nije korištena R³ konstanta. Primjer točno jedne široke odvojene ljuske nije dokaz analitičkog poništenja; dokaz je odj.1.

Stari hold72 ledger iz 6.49R ZIP (CRC OK, SHA256 zabilježen u audit.json): 41/161 arhivskih čvorova, ν=.0025, prostorne sredine pretvorene množenjem (2π)^3 u integrale, rho_f=1 samo simulacijska normalizacija. ΔE integrirani po pojasevima [0,2),[2,4),[4,8),[8,∞) redom 2.559701332,2.553122058,.640546522,.100710995. Za potpune pojedinačne ljuske [2,4),[4,8) q_i (K_i=4,8) ≈1.633998e6,.8198995e6; zadnji agregat NIJE jedna ljuska i nema njegovog gornjeg K, ne tvrditi asimptotski trend niti usporedbu s neizračunatim R³ pragom. Ukupni stari fizički integral gubitka 5.854081013, globalni rezidual sredina −4.27477e−10. Nema novih RAW08 prozora ili kontinuumskih certifikata. Puna vremenska CHECKPOINT37 polja nisu dostupna ovom auditu. Nema nove kampanje, PDF verzije ili promjene rasporeda. Sljedeći konkretni P0 cilj: na punoj postojećoj vremenskoj arhivi izračunati disjunktne ljuskaste doze q_i i iz potpisanog operatora pokušati dokazati njihov asimptotski pad na jednoj putanji; ne zamijeniti to konačnom numeričkom mrežom. R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: potpisana bilanca ljuski i kriterij rijetkih niskih kritičnih doza

EGZAKTNO na glatkom opadajućem neforsiranom R³ NS prefiksu; UVJETNI kriterij nastavka, stroža logička meta od zahtjeva q_i→0 u svim ljuskama. NUMERIČKI samo ponovna kvadratura postojećeg grubog T³ ledgera. Baza 83272c8b8b164912b2a7e6854cac75a1afe51e0b, isti P0, ne tvrdi se bibliografska novost. Pri pregledu originalni CHECKPOINT37 49744630872 smoke success, 96 failure, 128 in_progress; bez dupliciranja recoveryja.

### 1. Disjunktne ljuske i potpisani transfer

K_i=2^i K0, l_i=K_i^(-1), u_i=P_{K_i/2≤|ξ|<K_i}u. E_i=rho_f||u_i||₂²/2, Y_i=||grad u_i||₂², E_phys=ΣE_i, Y=ΣY_i. Za glatki prefiks:
    T_ik=−rho_f∫ u_i·(u·grad)u_k dx,
    T_ik=−T_ki, T_ii=0,
    E_i′=Σ_k T_ik−rho_f νY_i.
Tlak je ortogonalan solenoidalnim projekcijama; u realnom prostoru ostaje bitan, ali ne treba ga dvaput dodati spektralnom ledgeru. Antisimetrija slijedi integracijom po dijelovima i div u=0. Nema pretpostavke samo susjednog prijenosa. T_ik ima jedinicu W, ne W/m³. Gustoća m_l i κ_l ostaju J/m³.

Za fiksni α∈(1,2), J, w_Ji=min(1,(K_i/K_J)^α), W_J(t)=Σ_i w_Ji E_i(t), D_J(s,t)=Σ_i w_Ji ΔE_i(s,t), ΔE_i=rho_f ν∫_s^t Y_i dr. Egzaktna potpisana bilanca:
    D_J(s,t)=W_J(s)−W_J(t)+∫_s^t Φ_J dr,
    Φ_J=Σ_i w_Ji Σ_k T_ik=1/2 Σ_ik (w_Ji−w_Jk)T_ik.
Na kompaktnom glatkom prefiksu zbrojevi opravdani glatkoćom (ili limit konačnih aproksimacija). Φ_J=−rho_f⟨(I−w_J)u,N(u)⟩ gdje N=−Π div(u⊗u); ukupni ⟨u,N⟩=0. Za fiksni J simbol I−w_J nula iznad K_J, pa Fourier Cauchy daje ||grad(I−w_J)u||∞≤C K_J^(5/2)||u||₂, a |Φ_J|≤rho_f||grad(I−w_J)u||∞||u||₂². Prema tome Φ_J integrabilan do svakog konačnog T uz E_phys≤E0, i W_J(T−) postoji iz bilance i konačne D_J. Nije nužno nula; ne pretpostaviti jaku konvergenciju u L² pri hipotetskom slomu.

### 2. Uklanjanje zahtjeva uniformnog pada svih visokih ljuski

Iz prethodne leme za bilo koji fiksni s<T definiraj
    q_i(s,T)=K_i ΔE_i(s,T)/(rho_f ν²),
    F_J(s,T)=K_J D_J(s,T)/(rho_f ν²)
            =Σ_(i≥J) 2^(-(i−J))q_i + Σ_(i<J)2^(-(α−1)(J−i))q_i.
F_J konačan za svaki J jer ΣΔE_i konačan. Ne poistovjetiti s oštrim repom Σ_(i≥J) ili s q_J. U prethodnom izvodu za κ_l=sup_x k_l(x,t) i b_J(t)=l_J sqrt(κ_l(t))/(sqrt(rho_f)ν) vrijedi
    b_J(t)≤b_J(s)+(C_α/2)F_J(s,T), s≤t<T.
NOVI most na ukupnu gustoću bez spore Besselove rekurzije: neka v_l=phi_l*u, m_l=sup_x bar_l e. Ranija mean-shift lema daje ||v_l−v_(2l)||∞≤sqrt(2(C_2−1)κ_(2l)/rho_f), C_2=(8log2−4)^3. Teleskopiraj do beskonačno velike širine; ||v_L||∞≤||phi_L||₂||u||₂→0 uniformno u t iz E0. Za A_J(t)=l_J² m_(l_J)(t)/(rho_f ν²), iz bar e=k_l+rho_f|v_l|²/2 i sqrt(a+b)≤sqrt a+sqrt b:
    sqrt(A_J(t)) ≤ b_J(t)+sqrt(C_2−1) Σ_(n≥1)2^(-n)b_(J−n)(t).
Za F_J kernel gore neposredno F_(J−n)≤2^((α−1)n)F_J (provjeri svaki i u trima područjima i<J−n, J−n≤i<J, i≥J). Budući α<2:
    sup_(s≤t<T) sqrt(A_J(t)) ≤ I_J(s)+C_eff F_J(s,T),
    C_eff=(C_α/2)[1+sqrt(C_2−1)/(2^(2−α)−1)],
    I_J(s)=b_J(s)+sqrt(C_2−1)Σ_(n≥1)2^(-n)b_(J−n)(s)→0.
Dokaz posljednje tvrdnje: na fiksnom glatkom s, b_i(s)≤l_i||u(s)||∞/(sqrt(2)ν), i za velike l_i alternativno b_i(s)≤sqrt(E_phys(s)/(rho_fν² l_i)) iz phi_l≤l^(-3). Razdijeli sumu na i≥fiksni J0 i i<J0: prvi dio O((1+J−J0)l_J), drugi O(2^(-(J−J0))). Sve serije konačne. Ovo ne traži gornju ogradu pojedinačnih q_i.

### 3. Hipotetski slom zahtijeva kritičnu dozu NA SVAKOM dovoljno visokom rezu

Koristi već izvedenu rekordnu blagu NS procjenu ||grad u(t_record)||∞≤C_G U_record²/ν za dovoljno velike rekorde U=||u||∞. Ako je T konačan slom, U neomeđen. Za SVAKI dovoljno velik J odaberi prvi rekord U_J=ν K_J/(4sqrt(3) C_G); t_J→T i t_J≥s. Tada oko maksimalne brzine |u|≥U_J/2 u kugli radijusa ν/(2 C_G U_J)=2sqrt(3)l_J, koja obuhvaća tent potporu. Zato
    A_J(t_J)≥c_rec=1/(384 C_G²).
Prethodni most daje
    liminf_(J→∞) F_J(s,T) ≥ sqrt(c_rec)/C_eff=:q_*>0,
za SVAKI fiksni s<T ako bi postojao konačan slom. Dakle dovoljan kriterij je liminf F_J(s,T)<q_* (posebno F_J→0 samo na neograničenom podnizu J). To je slabija obveza od q_i→0, ne zahtijeva smirivanje svih ljuski niti uniformni limsup q_i. Ne tvrdi se da je liminf samog q_i dovoljan: susjedne ljuske mogu održavati F_J. Ne zamijeniti redoslijed limita s→T i J→∞.

Za glatko početno stanje u(s), K_J W_J(s)/(rho_fν²)≤K_J^(1−α)Σ_i K_i^α E_i(s)/(rho_fν²)→0 (α>1, H¹ i L²). Iz potpisane bilance i W_J(T−)≥0 slijedi dodatni nužni uvjet sloma:
    liminf_J K_J/(rho_fν²) ∫_s^T Φ_J dt ≥ q_*.
Suficijentno je da ovaj potpisani integral padne ispod q_* na neograničenom nizu J. To je konkretna meta iz punog nelinearnog operatora, ne iz postulata o pozitivnoj kaskadi. Nije opravdano poistovjetiti neto Φ_J s D_J (razlika W_J(s)−W_J(T−)). Iz same E′ slijedi samo ΣΔE_i<∞, što dopušta ΔE_i∝1/K_i i F_J konstantnog reda; ne izvodi se nužna kontradikcija. OTVORENO: dokaz da potpisani normalizirani Φ_J ili F_J ima dovoljno mali liminf na proizvoljnoj R³ putanji. Global R³ OPEN.

### 4. Stvarno izveden lokalni replay

Ulaz 6.49R reprodukcijski ZIP SHA256 71446e0e8def0b0065eea899305da5b753314d6db29b915c4d82a898cde4d948, CRC OK, state SHA 37429d436ebacbe3ae735b41b2fbcd2980d0eb4393b4f1844b20eddc8fde6db3. 41 od 161 spremljenih čvorova hold72, ν=.0025, t=0..4, četiri postojeća disjunktna pojasa [0,2),[2,4),[4,8),[8,∞). Množenje sredina s (2π)^3 daje prostorne integrale u simulacijskim jedinicama, rho_f=1; ne SI kalibracija. Ponovno izračunata Simpson integracija J_i i νY_i, max aps. pojasni rezidual 8.72891e−6 u integralima (stari srednji rezidual 3.51901e−8). Za oštre rezove K=2,4,8, tablica neto ulaz, porast zalihe, disipacija repa:
    2: 51.4519577501, 48.1575852366, 3.2943795749;
    4: 8.3894075930, 7.6481484084, .7412575171;
    8: .5136359418, .4129274990, .1007109949.
Disipirani udio neto ulaza 6.40%,8.84%,19.61%; preostalo je rast zalihe uz mali kvadraturni rezidual. Ne predstavlja neovisne količine za zbrajanje preko ugniježđenih rezova. Oštra normalizirana doza K D_tail/(rho_fν²) 1.054201e6,4.744048e5,1.289101e5. Za α=1.5 iz grubih pojaseva, točni w_Ji unutar agregata [0,2) nisu poznati; uz donju 0 i gornju min(1,(2/K)^α) za taj agregat dobivamo intervale dijagnostičkog F_J: K2 [1.054201e6,1.873306e6], K4 [2.108403e6,2.687597e6], K8 [2.104221e6,2.513773e6]. Ostali pojasevi imaju odgovarajuće gornje K ili w=1. To nisu rigorozni vremenski intervali zbog uzorkovanja, ali pokazuju zašto samo pad oštrog repa nije dokaz pada ponderiranog kriterija. R³ konstante i prag nisu numerički evaluirani. Na 21/11 čvorova max pojasni rezidual .000149885/.00306679, samo osjetljivost kvadrature, ne evolucijski refinement. Na 6 spremljenih T matrica i 3 težine (18 provjera, konstantne unutar četiri agregirana pojasa), max aps. defekt identiteta w·T1 = 1/2 Σ(w_i−w_k)T_ik =7.57727e−15; ne rekonstruira punu matricu svih ljuski. Nema punih novih Fourierovih stanja, RAW08 prozora ili kontinuumskih certifikata. Lokalni shell_flux.py SHA256 eefba10fcaafdac35e60717e4a34a44173c2523a98e0071464714b276ebaa8f2, shell_flux.json SHA256 285d07606491e24ffa25775fec1a930bfbbbfe9a188303c1a5d58f974ab68c55. Izvršiti python shell_flux.py <6.49R zip> <output json>. Bez nove DNS, rasporeda ili PDF verzije. Sljedeći P0: razlučiti potpisanu trijadnu razmjenu koja održava normalizirani integral Φ_J pri svakom rezu; zadržati konačnu zalihu, ne brojiti bruto transfer kao gubitak.


## 16.12.2026 — RECHARGE-CLOSURE10: eliminacija fiksno sporih trijada iz kritične potpisane doze

EGZAKTNO na glatkom opadajućem neforsiranom R³ NS prefiksu, ν>0; UVJETNA redukcija postojećeg kriterija nastavka; NUMERIČKI neovisan replay dva puna spremljena T³ Galerkin stanja. Isti P0, ne nova kampanja niti tvrdnja bibliografske novosti. Paralelni commit 810343549e2882c610b38ca5db6287ed09ea7510 već je izveo jači mean-shift most i liminf kriterij; ne duplicirati slabiju Besselovu konvoluciju. Taj most koristi α∈(1,2) i q_*=sqrt(c_rec)/C_eff>0. Sada precizno razlučujemo koji potpisani transfer mora preživjeti na svim visokim rezovima.

### 1. Kontinuirana težina usporediva s postojećim ljuskama

Za K=K_J i α∈(1,2) uzmi radijalni Fourierov multiplikator w_K(ξ)=min(1,(|ξ|/K)^α). Na ljusci K_i/2≤|ξ|<K_i vrijedi 2^(−α) w_Ji≤w_K≤w_Ji, w_Ji=min(1,(K_i/K_J)^α). Ne uspoređivati predznake dvaju različitih transfera; uspoređuju se nenegativne disipacije. Definiraj
    W_K^c=rho_f <u,w_K u>/2,
    D_K^c(s,t)=rho_f ν ∫_s^t ∫ w_K |ξ|² |u_hat|² dξ dr,
    Φ_K^c=−rho_f <w_K u,(u·grad)u>.
Egzaktno D_K^c=W_K^c(s)−W_K^c(t)+∫Φ_K^c. Tlak/Leray ne daje dodatni spektralni rad jer w_K u solenoidalno. Φ_K^c=rho_f <(1−w_K)u,(u·grad)u> integrabilan do konačnog T za fiksni K, iz Fourierove ograde ||grad(1−w_K)u||∞≤C K^(5/2)||u||₂ i E≤E0. W_K^c(T−) postoji iz bilance, ne pretpostaviti W_K^c(T−)=0. Za fiksni glatki s<T, K W_K^c(s)/(rho_f ν²)→0 iz w_K≤(|ξ|/K)^α i H¹∩L². Ako je T konačan slom, prethodni kriterij 8103435 i usporedba disipacija daju nužno
    liminf_(J→∞) K_J/(rho_f ν²) ∫_s^T Φ_(K_J)^c dt ≥ 2^(−α) q_*.
Sve težine bezdimenzijske, [Φ]=W, K∫Φ/(rho_fν²) bezdimenzijski.

### 2. Točan rastav bez dvostrukog brojanja

Za bilo koji fiksni M>0 neka v=P_{|ξ|<M}u, h=u−v. Oba su solenoidalna. Puni potpisani transfer je
    Φ_K^c = Φ_test + Φ_advected + Φ_advector + Φ_hhh,
    Φ_test=−rho_f <w_K v,(u·grad)u>,
    Φ_advected=−rho_f <w_K h,(u·grad)v>,
    Φ_advector=−rho_f <w_K h,(v·grad)h>,
    Φ_hhh=−rho_f <w_K h,(h·grad)h>.
To je disjunktna algebarska raspodjela testnog, advectiranog i advectirajućeg faktora; nije pretpostavka lokalnosti trijada. Ako je jedan od tri faktora iz fiksnog sporog pojasa, njegova ukupna kritična doza nestaje. Precizno definiraj r_{K,M}(ξ)=min(1,((|ξ|+M)/K)^(α−1)), R_{K,M}=||r_{K,M}(D) grad h||₂. Za K≥M:

(a) Integracijom po dijelovima i Fourier Cauchy,
    K|Φ_test| ≤ C rho_f K^(1−α) M^(α+5/2) ||u||₂³.
(b) Budući K w_K(ξ)≤|ξ| r_{K,M}(ξ),
    K|Φ_advected| ≤ rho_f ||u||₂ ||grad v||∞ R_{K,M}
                 ≤ C rho_f M^(5/2)||u||₂² R_{K,M}.
(c) Neka D_v=v·grad, antisimetričan u L². Tada 2<w_K h,D_v h>=<h,[w_K,D_v]h>. U unitarnom Fourieru komutator ima kernel i(2π)^(-3/2)(w_K(η+p)−w_K(η))(η·v_hat(p))h_hat(η), p=ξ−η, |p|<M. Iz radijalnog Lipschitz/marginalnog derivacijskog bounda (vrijedi i preko loma pri |ξ|=K):
    K|w_K(η+p)−w_K(η)|≤α |p| r_{K,M}(η).
Cauchy po η i integral po p daju
    K|Φ_advector| ≤ C_α rho_f || |p| v_hat ||₁ ||h||₂ R_{K,M}
                  ≤ C_α rho_f M^(5/2)||u||₂² R_{K,M}.
Nema Lp omeđenosti oštrog projektora, samo L² i kompaktna Fourierova potpora v. Puni dokaz za glatki prefiks, ne predznak pojedinog člana. Za fiksni M, r→0 točkasto kad K→∞, 0≤r≤1, a ∫_s^T ||grad h||₂²≤E0/(rho_fν). Tonelli, dominirana konvergencija i Cauchy u vremenu daju ∫R_{K,M}dt≤sqrt(T−s)(∫R²dt)^(1/2)→0. Stoga
    lim_(J→∞) K_J ∫_s^T (|Φ_test|+|Φ_advected|+|Φ_advector|)dt=0.
To je L¹ vremenska kontrola cijelog fiksno sporog ostatka, ne samo neto poništenje. Vrijedi za svaki fiksni M,s. Konstante mogu rasti s M; ne zamijeniti redoslijed limita M,K.

### 3. Jedina preostala kritična doza u ovom putu

Za fiksni K,M, Φ_hhh=+rho_f <(1−w_K)h,(h·grad)h> također integrabilan do T istom argumentacijom kao puni transfer. Na hipotetskom konačnom slomu, za svaki fiksni M>0 i s<T:
    liminf_(J→∞) K_J/(rho_fν²) ∫_s^T Φ_hhh(K_J,M) dt ≥ 2^(−α)q_*.
Dakle ako makar za jedan fiksni M,s taj liminf bude ispod praga, slijedi nastavak. Dijagonalno se može odabrati M(K_J)→∞, M(K_J)/K_J→0 tako sporo da normalizirani L¹ ostatak i dalje ide u nulu: za M_n→∞ iz prethodnog limita odaberi sve veće J_n s ostatkom <1/n za sve J≥J_n i M_n/K_J≤1/n; koristi M_n na [J_n,J_(n+1)). To nije univerzalna apriorna brzina M(K). Preostaje pokazati mali liminf stvarnog h-h-h rada, uz punu viskoznost i konačnu zalihu; nije dovoljno da ||h||₂→0 na fiksnom vremenu. NS skaliranje (u_λ=λu(λx,λ²t), K→λK, M→λM) ostavlja K∫Φ/(rho_fν²) nepromijenjen, premda E→E/λ. Konačna energija i geometrijski sumabilni troškovi stoga ne daju automatski kontradikciju. Stari rekordni D(L)J(L)≥ν L²/2 ostaje alternativna dovoljna formulacija istog P0, ne još jedna obvezna lema. Global R³ OPEN.

### 4. Neovisni replay stvarnih spremljenih polja

Originalni run 49744630872: smoke SUCCESS, 96 failure (omitted_trans indeks 164: −149.06453868178323 naspram −203.09095209228903; dijagnostički assertion, ne singularnost), 128 active. Recovery96 49753901034 job 153271810788 active, bez artefakta pri provjeri. Preuzeti smoke artefakt 16972649403, SHA256 e029db3742b631237c2809bebcb0388baafe827f1becd2b15e9a052c3ed398da, CRC i ulazni kanonski Fourier hash verificirani. To su samo dva postojeća puna N16 stanja (0,8), ν=.015, Re80, τ∈{0,.2}, fizičko simulacijsko trajanje .049492053654569365 (ell²=2E0/Y0). 32³/48³ padded evaluacija ISTIH stanja, ne refinement DNS. Prostorne sredine T³ (rho_f=1 u simulacijskim jedinicama); ne koristiti R³ konstante na tim brojevima.
- Disjunktni pojasevi [0,2),[2,4),[4,8),[8,∞): max antisimetrija T_ij 4.09826e−18, defekt Σ_j T_ij−J_i 6.93889e−18, rotacijski/advektivni puni RHS L² defekt 6.55611e−16; max padded razlika E,Y,J,T,E′ 1.38778e−17. Ukupni neto transfer defekt 5.07261e−18. Točkaste ograde provjerene; nisu certifikat vremenske bilance.
- Dvotočkasti trapez (NE egzaktni integral): neto prijenos −.000497039628/.000449851113/.000047188492/.000000000023033; disipacija .002296650558/.000370437243/.000075847335/.000000000000542; stvarni endpoint ΔE=.002742324066; globalni rezidual 6.11070e−7, max pojasni rezidual 2.28989e−6. Zasebno promjena zalihe: −.002795396815/+.000081703763/−.000028631026/+1.10652e−11. Nema vremenskog uzorkovanja bruto pozitivnog/povratnog rada; ne tvrditi nula kontinuumskih kršenja.
- RAW08 iz punog trenutnog J_B,J_F,D_B,D_F i Pρ, K=2,4,8,16: 4 endpoint usporedbe, 0 opaženih endpoint q:1/16→1/4 prijelaza, 0 punih viskoznih prozora, sva 4 unutarnja intervala neodlučiva, 1 gotovo prazan početni rep K16; kontinuumska kršenja i S_K nepoznati. K2 q .0274251400→.0275693517, K4 ~0→.00036884965. Endpoint ||Q||² (Galerkinski stvarni Duhamel ostatak) za K2 .0011598810148, no geometrijski prijelazni bound nije aktivan. Nema nove validacije lifetime praga. 
- 64 trijadne usporedbe (2 stanja ×2 paddinga ×2 M=2,4 ×8 K=2..256, α=1.5). Maks split 1.61072e−17, komutator 2.16840e−18, high-only cancellation 1.35525e−19; 0 opaženih kršenja usporedbi nenegativnih težina, max grid razlika 4.44089e−16. Isti N16 polinom, visoki K iznad svih modova testira samo algebraičku težinu. Na završnom stanju, M2, K4: puni Φ=.0069028510, Φ_test=−.0047651763, Φ_advected=.0107221250, Φ_advector=.0009056244, Φ_hhh=.00004027788. Doprinosi imaju različite predznake. K4/16/64/256 skalirani neto niski ostatak .02745029/.01547291/.00773646/.00386823, očekivano za fiksno bandlimitirano polje; nije asimptotika singularne putanje.
- PR433 49502512752 oba SUCCESS, PR otvoren, mergeable false; preuzeti 60/72 izlazni artefakti 16861370897/16861630328, SHA256 1c381d3d3bf50be4bbbefb15e876c7fae7430f85c9c2bd63d2d8a11a07fec793 / 07adf201c4092ea7ea82fb737f610bcf57e610179b3a1d29384f60355d46c95a i CRC verificirani. Četiri prozora, max suma potpisanih B′ dijelova−integral 4.16334e−17, max endpoint defekt 1.47082e−7; max trenutni X′ defekt prijavljen 5.68434e−14, B′ 1.11022e−16. Drugi 72³ prijelaz ΔE=.011101231246, +2ν²W/Y² integral .001517850775, neto B′ −.06923524255, max projekcijski ostatak .00547272565 (60³ .01653959945). Ovo je neovisni audit izlaznog ledgera, ne ponovno računanje 161 punog 60/72 polja. Ne spajati konfliktni PR.
- Lokalna reprodukcija: audit.py SHA256 4a55b8a4a8df3b89a3b9e7df1e34b43820a67195f5b7e77b7a58974d84e20b11, audit.json 88adcc59e26e6061440baefb29cfe612ba3dda3d4a879fb2800441e7a1398f58; triad_audit.py SHA256 ffd99d86182fc7475ee6c0e25b81765d0fb887a90069d8aadf4b1774761686a7, triad_audit.json ece8119e6489ab904f2ec55ea554ff1673c6c2bada951758aa77c67f54d352cd. Slabija Besselova kernel kontrola samo dijagnostika, zamijenjena mean-shift mostom 8103435.

Stari izvor sinteze 2.6 ponovno lociran i pregledani relevantni isječci: kolektivna varijanca, geometrijski trošak, numerički višemodni preokreti; ne tvrditi punu novu reviziju svih stranica. EXIT63_PENDING provjeren: izvorni 2.03/2.22/T2.355 certifikati nisu u dostupnim materijalima; binarni uvoz nedovršen. Relevantni vanjski kontekst (ne preuzeti kao dokaz ovog kriterija): Cheskidov–Dai, Regularity criteria for the 3D Navier–Stokes and MHD equations, DOI 10.1017/S0013091525100813, online 26.06.2025; Bradshaw–Grujić, DOI 10.1007/s00205-016-1069-9. Nema novog DNS-a, native CORE/NHC izvršenja ni dupliciranog dispatcha; potpuna 96/128 arhiva još nije dostupna. Sljedeći P0: ciljano razlučiti h-h-h potpisanu trijadnu memoriju na svim postojećim punim checkpointovima, uz zasebnu disipaciju i zalihe, tražiti mali liminf na jednoj R³ putanji. Global R³ OPEN.


## 16.12.2026 — RECHARGE-CLOSURE10: polinomni trijadni koridor i disipacijski ponderirana amplituda

EGZAKTNE analitičke ograde na glatkom opadajućem neforsiranom R³ NS prefiksu; UVJETNI kriterij nastavka, NUMERIČKI samo fiksni periodički Fourierovi polinomi. Nastavlja e16dd837e7cfdf8b9fa54eaead3b5f20b0f8084a i 810343549e2882c610b38ca5db6287ed09ea7510, zadržava 6.51R sintezu. Ne tvrdi se bibliografska novost. Isti P0, ne nova nezavisna grana. Cilj je dati eksplicitne rastuće rezove umjesto prethodnog dijagonalnog M(K), te izolirati konkretnu preostalu amplitudnu obvezu.

### 1. Grupirani trijadni bound s derivacijom najniže frekvencije

K_i=2^i K0, u_i=P_{K_i/2≤|ξ|<K_i}u, U_i=||u_i||₂, a_i=||grad u_i||₂, Y=Σa_i², E_phys=rho_f||u||₂²/2, E_phys′=−rho_f νY. K=K_J, α∈(1,2), w_K(ξ)=min(1,(|ξ|/K)^α). Φ_K^c=−rho_f Re<w_K u,(u·grad)u>. Na glatkom prefiksu rastavi Φ na G_abc za sortirane indekse a≤b≤c: svaka grupa sadrži sve različite uređene permutacije triju faktora (test, advectirani, advector), uključujući jednako indeksirane faktore bez multipliciranja. Ovdje G_abc označava potpisani rad grupe, ne kvartičnu normu G prethodnih odjeljaka.

Za svaku fiksnu advectirajuću ljusku, integracija po dijelovima i div u_d=0 daju antisimetrizaciju test/advectirani faktor. U Fourieru uparen izraz ima razliku simbola w_K(ξ)−w_K(η), gdje ξ=η+p i p je frekvencija advectirajućeg faktora; 1/2 pri zbroju po svim uređenim permutacijama. Nosač zahtijeva c−b≤2 (dovoljna, namjerno široka ograda). Ako a≥J+1, svi faktori su na |ξ|≥K i grupa je egzaktno nula.

Postavi W_c=min(1,(K_c/K)^α), C_F=(2π)^(-3/2)sqrt(4π/3) (unitarni Fourier). Ako najniža ljuska a advectira, vrijedi |w_K(ξ)−w_K(η)|≤8(K_a/K_c) W_c. Za K_a≤K_c/8, segment između visokih vektora ostaje između 3K_c/8 i K_c, i |grad w_K|≤(8/3)α W_c/K_c a.e.; za K_a>K_c/8 dovoljna je razlika ≤W_c. Derivacija na advectiranom faktoru ≤K_c. Ako je a testni ili advectirani faktor, solenoidalnost advectora daje jednakost kontrakcije s jednom ili drugom frekvencijom, tako da derivaciju možemo prenijeti na niski faktor i koristiti ≤K_a. Razlika težina ≤W_c. Fourier L¹ najnižeg faktora (s faktorom konvolucijske normalizacije) ≤C_F K_a^(3/2) U_a, druga dva faktora L². Zbrajanjem najviše šest permutacija slijedi valjana konzervativna ograda
    |G_abc| ≤ C_tri rho_f K_a^(5/2) U_a U_b U_c W_c, C_tri=48 C_F.
To uključuje ponovljene indekse. Nema Lp omeđenosti oštrih radijalnih projektora, samo Parseval i Fourierov Cauchy. Ne postoji univerzalni predznak pojedine trijade. Grupiranjem se uklanja zajednički transport, ne uklanjaju se stvarne deformacije.

### 2. Eksplicitni donji i gornji rez koridora iz ukupne disipacije

Neka U_s=||u(s)||₂, s<T fiksno, ΔE_phys=E_phys(s)−E_phys(T−). M=K_m≤K, L=K_n≥K, E_phys ne raste. Za sve grupe s a≤m:
    Σ_(a≤min(m,b)) K_a^(5/2) U_a ≤ U_s min(M,K_c)^(5/2)/sqrt(1−2^(-5)).
Za c−2≤b≤c vrijedi U_b U_c≤16 a_b a_c/K_c², a Σ_c Σ_(b=c−2)^c a_b a_c≤3Y. Maksimum K W_c min(M,K_c)^(5/2)/K_c² po c je ≤K^(1−α) M^(α+1/2): za K_c≤M izraz raste, za M≤K_c≤K pada jer α<2, iznad K također pada. Stoga
    K/(rho_f ν²) ∫_s^T Σ_(a≤m)|G_abc| dt
      ≤ C_g U_s ΔE_phys/(rho_f ν³) K^(1−α) M^(α+1/2),
    C_g=48 C_F ·16·3/sqrt(1−2^(-5)).
Zbroj je preko sortiranih trojki; integrali do T opravdani nenegativnom majorantom i E′. S M dyadički zaokruženim naniže od K0 (K/K0)^θ, 0<θ<(α−1)/(α+1/2), desna strana teži nuli. Dopušten je i rubni θ=(α−1)/(α+1/2): tada stvarni faktor K W_c min(M,K_c)^(5/2)/K_c² uniformno je omeđen (ovisno o K0), a za svaki fiksni c teži nuli; dominirana konvergencija prema sumabilnom ∫Σ_(c,b) a_b a_c daje nulu. Ovo je eksplicitni polinomni M, jači od prethodnog sporog dijagonalnog izbora.

Za grupe s K_c≥L i nenultim G vrijedi a≤J. Istim postupkom
    K/(rho_f ν²) ∫_s^T Σ_(K_c≥L)|G_abc| dt
      ≤ C_g U_s/ν² · K^(7/2)/L² · ∫_s^T Σ_(K_i≥L/4) a_i² dt.
Za L dyadički zaokružen naviše od K0 (K/K0)^(7/4), faktor je omeđen, a rep integrirane enstrofije ide u nulu iz konačnog ukupnog energetskog gubitka. Na preklopu dviju vanjskih regija koristimo gornji zbroj, u stvarnom rastavu svaku trijadu brojimo jednom. Preostala Φ_mid je potpisani zbroj grupa s M<K_a≤K_b≤K_c<L. Dokazano
    K/(rho_f ν²) ∫_s^T |Φ_K^c−Φ_mid| dt →0.
Jače vrijedi za zbroj apsolutnih grupiranih doprinosa izvan koridora. Za α=1.5 i k=K/K0, granice su M/K0≈k^(1/4) i L/K0≈k^(7/4); širina nije fiksni broj ljuski oko J. Ne tvrditi točkasto iščezavanje svih vanjskih transfera. Prethodna nužna doza hipotetskog sloma daje liminf_J K/(rho_f ν²) ∫Φ_mid≥2^(−α)q_*. Nije dokazana kontradikcija.

### 3. Disipacijski ponderirana kritična amplituda unutar koridora

Definiraj bezdimenzijsku amplitudu σ_a=sqrt(K_a) U_a/ν, r_i=K_i a_i²/ν [1/s], H_Ji=(K/K_i)min(1,(K_i/K)^α). Prethodni F_J(s,T)=∫Σ_i H_Ji r_i dt. Za jednu grupu iz odjeljka 1, uz K_b≥K_c/4:
    K|G_abc|/(rho_f ν²)
      ≤32 C_tri H_Jc 2^(-2(c−a)) σ_a sqrt(r_b r_c).
Uvedi C_c(t)=1_(m<c<n) Σ_(a=m+1)^c 2^(-2(c−a))σ_a(t),
    C_i^*(t)=1_(m<i<n) max_(c=i,i+1,i+2) C_c(t).
Zbroji nad a≤b≤c, c−2≤b, koristi sqrt(r_b r_c)≤(r_b+r_c)/2 i H_J,i+k≤2^k H_Ji za k=0,1,2. Faktor zbroja najviše (1+2+4)/2+3/2=5. Slijedi
    K/(rho_f ν²) Σ_mid |G_abc| ≤ C_A Σ_i H_Ji r_i C_i^*, C_A=160 C_tri.
Ovo je stvarna vremenski ovisna amplituda najnižeg faktora u trijadama, ponderirana stvarnim disipacijskim događajima, ne uniformni supremum svih brzina niti pretpostavljena statistička nekoherencija. Definiraj R_J= (∫_s^T Σ_i H_Ji r_i C_i^* dt)/F_J za F_J>0, inače 0; dopušteno +∞. Iz kontinuirane potpisane bilance D_K^c=W_K^c(s)−W_K^c(T−)+∫Φ_K^c, 2^(−α) F_J≤K D_K^c/(rho_f ν²), nenegativne konačne zalihe W_K^c(T−) te K W_K^c(s)/(rho_f ν²)→0, slijedi
    2^(−α) F_J ≤ o(1)+C_A R_J F_J.
Ovdje o(1) čine početna zaliha i dokazano vanjsko trijadno gašenje; ne dijelimo ako F_J=0. Ako na neograničenom podnizu R_J≤(2^(−α)−δ)/C_A, za neki δ>0, tada F_J→0 na podnizu i slijedi nastavak po kriteriju 8103435. Obrnuto, hipotetski konačni slom zahtijeva liminf_J R_J≥2^(−α)/C_A, jer F_J tada ima strogo pozitivnu donju granicu. Nije nužno da je svaki pojedini σ_a velik, već odgovarajući disipacijski prosjek. Procjena koristi apsolutne grupe i ne iscrpljuje dodatna potpisana poništenja. Ne tvrdi se da ukupna energija ili konačan ∫Y kontroliraju R_J dovoljno malo. Nova konkretna meta: dinamički ograničiti ovaj prosjek ili izravno potpisani Φ_mid. Global R³ OPEN.

### 4. Stvarno izveden numerički audit

Lokalni /mnt/data/drnas_triad_corridor/audit.py SHA256 eb81e9c3237ed820d1fa9812dda01e7b94593d4818ade16ec8ddd7706cb01cdf, audit.json SHA256 fb5c458ff814124d86ce5cf67e4741245be792b5add17e2b28fc1982e2520c0f. Ponovno generirani statički TG i localized curl ± polinomi prethodnih provjera; N40, T³ side 2π, rho_f=1, ulazni kubični band≤8, produkt≤16<20. Periodički fizički integrali u normaliziranim simulacijskim jedinicama, C_F,T=sqrt(27/(2π)^3) iz broja cjelobrojnih modova za K_i≥1. Dvije geometrije, 3 stanja uključujući obrat predznaka, 4 disjunktne radijalne ljuske gornjih K=2,4,8,16, šest rezova K2..64. Izravno iz spektralnih trilinearnih termina, neovisna rekonstrukcija punog i high-only RHS. Prvi lokalni pokušaj imao pogrešan znak u kodu za simetrizaciju već potpisanih termina; assertion otkrio defekt, ispravljen u zbroj t+t^T pri grupiranju, ponovljeni test uspješan. 159 usporedbi (81 vanjski rez, 78 ponderirani amplitudni bound). Max aps. defekt rastava 2.3758773e−14, neponderirana antisimetrija 7.1054274e−15, max grupni omjer prema ogradi 9.7929812e−6, max vanjski omjer 3.6369661e−7, max ponderirani amplitudni omjer 6.4862812e−8; numerički ostatak zabranjenih grupa 1.0935041e−19. Nula opaženih prekoračenja testiranih konačnih ograda nakon korekcije. Ograde vrlo konzervativne. Nema novih PDE evolucija, vremenske provjere R_J, kontinuumskih certifikata niti dokaza asimptotskog ponašanja beskonačnog spektralnog repa. Ne poistovjetiti numeričku provjeru četiri ljuske s dokazom koridora. Nema dupliciranja CI/recovery kampanje, promjene rasporeda ili nove kumulativne PDF verzije u ovom koraku. Sljedeći P0: iz sirovog NS operatora izvesti kontrolu disipacijski ponderirane amplitude ili jače potpisano poništenje unutar preostalog koridora, ne ponavljati eliminaciju već zatvorenih vanjskih pojaseva.


## 16.12.2026 · 6.52R — potpisani rekordni budžet srednje svojstvene vrijednosti

EGZAKTNO na glatkom dovoljno opadajućem neforsiranom nestlačivom R³ NS prefiksu, ν>0; UVJETNO nastavak; NUMERIČKI T³ replay. Isti P0, ne nova neovisna grana. Base main 092d28b9ca4f91c8f42f9ee1ceba1453b958113e (polinomni trijadni koridor), paralelni 3d87e0b i ac85f8c očuvani. Poznati Betchov identitet i literatura kriterija srednje svojstvene vrijednosti (Miller, ARMA 235 (2020), 99–139, DOI 10.1007/s00205-019-01419-z); ne tvrdi se bibliografska novost.

### 1. Egzaktni globalni geometrijski izvor

E=||u||₂²/2 (energija po konstantnoj masenoj gustoći), Y=||∇u||₂²=||ω||₂², X=||Δu||₂², P=∫ω·Sω, S=(∇u+∇uᵀ)/2. E′=−νY, Y′=2P−2νX. Sve norme su fizički prostorni integrali, ne periodičke sredine. Ω=(∇u−∇uᵀ)/2, Ω²=(ω⊗ω−|ω|²I)/4. Integracijom po dijelovima i div u=0, ∫tr((∇u)³)=0; razvijanjem tr(S+Ω)³=tr(S³)+3tr(SΩ²) i tr(S³)=3det S, slijedi P=−4∫det S. Također ||S||₂²=Y/2, ||∇S||₂²=X/2. Ovo nije točkasta jednakost vrtložne produkcije i determinante.

Za λ₁≤λ₂≤λ₃, zbroj nula, β=−2det S/|S|² (0 ako S=0). β=λ₂·2(−λ₁λ₃)/|S|², |β|≤|λ₂|. Egzaktno Y′+2νX=4∫β|S|². Planarna kontrola diag(−a,0,a): β=0; diag(−2a,a,a), a>0: β=2a/3; obrat S→−S mijenja predznak. Lokalne algebarske kontrole, ne R³ putanje. Velika kompresija sama nije dokaz rasta enstrofije.

### 2. Integrabilni rez i kritična apsorpcija

Fiksni ℓ₀>0 iz početnih podataka, L=Y/(νℓ₀), ∫L dt≤E(s)/(ν²ℓ₀) iz E′. q=(β−L)₊; β=min(β,L)+q. Potpisani niski rad ≤2LY, visoki 4∫q|S|². Volumen potpore q≤Y/(2L²) za Y>0; Y=0 daje nulto opadajuće polje. Neka C_S bude valjana homogena Soboljevljeva konstanta na R³, ||S||₆≤C_S||∇S||₂. Ako ||q||₃/₂≤ν/(2C_S²), visoki rad≤νX. Inače definiraj g=2∫q|S|²/(||q||₂ Y^(1/4) X^(3/4)), ili 0 pri nultom nazivniku. Hölder i interpolacija daju 0≤g≤C_S^(3/2), jer ||S||₄²≤C_S^(3/2)Y^(1/4)X^(3/4)/2. Visoki rad=2g||q||₂Y^(1/4)X^(3/4). Young a x^(3/4)≤νx+27a⁴/(256ν³) daje

    Y′+νX ≤ [2L+(27/(16ν³)) g⁴||q||₂⁴ 1_bad]Y,
    bad={||q||₃/₂>ν/(2C_S²)}.

Dimenzije β,L s⁻¹, ||q||₃/₂ kao ν, g bezdimenzijski. Ne primjenjivati R³ konstantu na T³ sredine. Mala kritična norma se apsorbira, ne pretpostavlja se da je univerzalno mala.

### 3. Ista meta energetskog bankrota, sada iz srednje svojstvene vrijednosti

R(t)=g⁴||q||₂⁴ 1_bad/Y. Za b=(P−νX)/Y² slijedi b≤1/(νℓ₀)+27 R/(32ν³). Integracijom log Y bez resetiranja privremenih padova preko prvih dostizanja τ(r),τ(2r), r=log(Y/Y(s)) na rekordima, dμ=−dE=νYdt, D(r)=μ([τ(r),τ(2r)]),

    r ≤ 2E(s)/(ν²ℓ₀)+(27/(16ν⁴))∫_[τ(r),τ(2r)] R dμ,
    D(r) ≥ (16ν⁴/27)[r−2E(s)/(ν²ℓ₀)]₊/R̄_r,

gdje je R̄_r disipacijski ponderirani prosjek R, kad su D,R̄_r pozitivni. Ako R̄_r=0 i r>2E(s)/(ν²ℓ₀), blok je nemoguć. R ima dimenziju Y. Ako R̄_r≤Cr na neograničenom nizu dosegnutih blokova s uniformnim C, D(r) ne može težiti nuli, suprotno konačnom E pri hipotetskom konačnom H¹ slomu. Alternativno je dovoljna ∫_r^{2r}R(τ(z))dz≤C′r² jer tada J(r)≤C″r² i postojeći rekordni Cauchy. Ovo su UVJETNE alternative istog P0, ne nove obavezne neovisne premise. Hipotetski slom zahtijeva R̄_r/r→∞. Iz E′ to ne slijedi jer kontrolira ∫Y, ne R. Nema globalnog dokaza.

### 4. RAW08 geometrijski audit

Na repu P_{≥K/2}, v↦(√m v,√(1−m)v) je izometrija. Toplinski faktor radijalno opada, m raste, pa q toplinski evoluiranog v ne raste (negativna kovarijanca). Cauchy po komponentama daje kut ≥arcsin√r−arcsin√ρ. Za finalni v i toplinsku početnu sliku z, minimiziranje ||v−z||² po ||z|| daje donju ogradu 2B(t)sin² tog kuta; ako z=0 vrijedi trivijalno. Duhamel/Cauchy u vremenu daje ||Q||²≤(2ν)⁻¹∫||A||² (∫ |ξ|² exp(−2ν(t−τ)|ξ|²)dτ≤1/(2ν)). Stresni integral nije disipirana kinetička energija. Egzaktno na glatkom prefiksu; endpoint replay samo kontrola geometrije.

### 5. Stvarno izveden replay 64³/96³ i saldo

Ulazi postojeći TG Re960, ν=.015, 4 stanja po mreži na indeksima 0,164,238,288; SHA256/CRC provjereni 16971649183/16982212996; audit metadata 16982667320. Fourierovi polinomi b=21/31, N>3b za globalne kubične projekcijske identitete. Eigenvalue clipping kvadratura nije polinomna/certificirana. 1479/2105 koraka, N/dt nisu zasebno kontrolirani. Ista putanja, ne dva neovisna ulaza. T³ sredine, bez SI kalibracije.

8 stanja: max Betchov aps. defekt 1.4552e−11, rel. 4.3846e−16; max Y′ defekt 1.4552e−11; 24 odrezana panela, max split 2.9104e−11, nema opaženih prekoračenja niskog rada i volumena na mreži. Odabir L=c sqrt(Y0_mean/2) Y_mean/Y0_mean, c=.25,1,4. c=.25 na 96³: udio visokog rada u potpisanom 2P 17.36%,16.00%,3.94%,1.79%; aktivni volumen 1.72%,2.97%,.483%,.115%. c=1,4 bez aktivnih čvorova. Ne dokazuje vremensko iščezavanje niti R³ prag. Završno 96³ vs 64³ Y +2.11%, P +24.58%, X +54.21%; viši gradijenti nisu konvergirani.

RAW08: 30 susjednih endpoint usporedbi (4 neodređena q zbog gotovo praznog početnog repa); 2 opažena prijelaza K=2 na istoj putanji u dvije mreže. 96³ q .02742514→.28423191, B 77.99177→76.15754, F 2.138935→21.646403, ΔE=1.83423162, νK²Δt=.00845489, ||Q||²=89.16554≥10.90860. 64³ omjer 8.1751, 96³ 8.1739. Nula opaženih kršenja dviju endpoint ograda; svih 30 unutarnjih intervala necertificirano. S_K i kontinuumski broj kršenja nepoznati. Endpoint (Z(t)−e^−λΔt Z(s))/max(B endpoints)=.2513059 uključuje Z<0 početak i nije pozitivni izlet; ne uspoređivati s uvjetnim .116333 pragom. Dvotočkasti Pρ trapez .2046051, defekt −.0467008.

96³ endpoint ΔE=7.48017065; disjunktni pojasevi [0,2),[2,4),[4,8),[8,∞): trapez neto J −41.27784/5.91662/21.00598/14.35524, D .97453/1.30358/2.10515/3.75804. Max trenutna antisimetrija 5.68434e−14 i split 4.26326e−14; globalni vremenski rezidual .66113 (8.84% endpoint gubitka), max pojasni 14.57873: nedovoljno uzoraka za pouzdani vremenski saldo. Bruto parni prijenosi u lokalnom audit.json. Ne zbrajati ugniježđene repove. PR433 60/72 izlazni ZIP CRC/SHA ponovno provjereni: 4 prozora, max suma B′ 4.16334e−17 i endpoint 1.47082e−7, drugi 72³ ΔE=.01110123, pozitivni 2ν²W/Y² integral .001517850775; ostaje projekcijski ostatak .00547272565. PR otvoren, ne spajati konflikt.

INCREMENT39 49766635926 i SHELL43 49769451844 oba 2/2 uspješna, ista polja, ne nove evolucije. SHELL43 max split 5.68434e−14; 96³ završni K8 unweighted recharge 157.58105, diss 63.98113, net +93.59992: ne tvrditi da sva napajanja pobjeđuje viskoznost. 128³ CHECKPOINT37 49744630872 aktivan pri pregledu, 96 recovery 49753901034 uspješan. 30 recentnih runova pregledano; workflow list endpoint odbijen, GitHub direktorij i raniji indeks djelomični; nema novog native NHC/SAT dispatcha. Izvorni 2.6 dokumenti (oba) pregledani odabrani isječci; stari EXIT primarni certifikati nisu pronađeni, plan 11.12 nije ponovno lociran, FT31-I nije u cijelosti auditiran.

Reprodukcija: lokalni audit.py SHA256 53f3aef9b6534230428a098714fb090b9a581c51e8199419f93ed6e657eddfd1, audit.json 34f6b1d936aea3c77c17df421e5806dfb2e3adc9a8c25b5b12276a9d955b7fef. Ulazni ZIP 64³ f58a141d1f119a49856475f808941043a99b2b7428c3e1515475a20278c0b253, 96³ 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739; NPZ 1e0c20d5eb209173ff98b1e2b1abdccec577241ac0bb5197ab9d02eec074aac8 / a44e16547e3a86e34878cc180cf9fc264c1d11c910420dbfe36642a8f06aa6ab. Lokalni nasljednik 6.52R i reprodukcijski ZIP, binarni transfer nije izvršen. Prioritet: iz dinamike kontrolirati R̄_r/r ili postojeći signed corridor liminf na istoj R³ putanji, bez novih neovisnih grana. Global R³ OPEN.


## 16.12.2026 — Minimalna sinteza rekordnog projiciranog operatora

Objedinjenje postojećeg P0, bez nove neovisne premise, nove evolucije ili tvrdnje o bibliografskoj novosti. Roditelj 6.52R; pregledani main 49fe8fbe0000d26936b6cc237692ad3442808fc5, CORE-PRECURSOR-MEMORY47 i postojeći PR433 komentari 7767070011, 7767193059, 7767246063, 7767297614, 7767354936. U nastavku samostalno ponovno izvedena analitička jezgra; nije zasebni NHC certifikat. Stariji odrez β, tlačni izvor i spektralni koridor ostaju pomoćne/alternativne formulacije, ne dodatne nužne leme.

**EGZAKTNO.** Glatki dovoljno opadajući neforsirani nestlačivi R³ NS prefiks, ν>0, E=||u||₂²/2 (po masenoj gustoći), Y=||∇u||₂², X=||Δu||₂², S=sym∇u, N=Π[(u·∇)u]. E′=−νY; Betchov daje Y′+2νX=4∫β|S|², β=−2det S/|S|² (0 pri S=0). κ=sqrt(2/27), ψ=κ|S|, g=ψ−β≥0. Za c=−λ_min(S), d=λ_max(S)−λ₂(S), β=c(c²−d²)/(3c²+d²); g=(κ|S|−c/3)+4cd²/[3(3c²+d²)], oba člana nenegativna. Na S=0 sve se definira nulom. Geometrijski deficit g nije toplinska disipacija.

Za Y(s)=Y0>0 i ℓ0>0 fiksno, Yn=2^nY0, t_n prvo dosezanje Yn nakon s, puni disjunktni blokovi [t_n,t_(n+1)], L_n=Yn/(νℓ0), q=(ψ−L_n)_+, Z=∫q², V=Z^(4/3), U=S/|S| na aktivnoj potpori. Kako ψ²≤2|S|²/27, ∫ψ²=Y/27 i Y≤2Yn, q≤ψ²/(4L_n) daje ||q||₁≤Q*=νℓ0/54. Na granici blokova L raste, V ima nepozitivni skok; nema resetiranja. S_t−νΔS=−sym∇N, pa testiranje s κqU i integracija po dijelovima daje

    Z′/2+ν∫|∇q|²+ν D_geo=κ∫div(qU)·N,
    D_geo=∫_{q>0}qψ|∇U|²≥0.

Na aktivnoj potpori ψ≥L_n>0; izvan nje qU=0. Chain rule a.e./aproksimacija pozitivnog dijela. Tlak uključen kroz Π, nije zanemaren. |∇(qU)|²=|∇q|²+q²|∇U|²≤|∇q|²+qψ|∇U|²; |div(qU)|²≤3|∇(qU)|².

**EGZAKTNA ograda, uvjetni nastavak.** Razdvoji IZLAZNE Fourierove frekvencije N=Nlo+Nhi pri M=M0(1+Y/Yref)^(1/6), M0,Yref>0 fiksni. N=Π div(u⊗u); kompaktna Fourierova potpora niskog reza i ||u⊗u||₁≤2E(s) daju ||∇Nlo||∞≤C M^5 E(s). Nema vremenskog diferenciranja projektora. Piši R_hi=κ∫div(qU)·Nhi sa stvarnim predznakom. Niski rad u izvornom obliku −κ∫qU:sym∇Nlo omeđen je C Q* E(s)M^5. Nash daje ν||∇q||₂²≥a* Z^(5/3), a*=ν/(C_N Q*^(4/3)). Pomnoži s Z^(1/3), pa Young s eksponentima 6 i 6/5 apsorbira niski rad:

    (3/8)V′+(a*/2)Z²+ν Z^(1/3)D_geo ≤ f_E+Z^(1/3) R_hi,
    f_E=C0 M^6,  ∫_s^T f_E≤C0 M0^6[(T−s)+E(s)/(νYref)].

C0 ovisi o fiksnim parametrima, ne o rekordnom indeksu ili budućim maksimumima. Alternativno Cauchy/Young na R_hi daje R_hi≤ν/2(∫|∇q|²+D_geo)+(1/(9ν))∫_{q>0}|Nhi|². Tada s prilagođenim C0 vrijedi (3/8)V′+(a*/4)Z²+(ν/2)Z^(1/3)D_geo≤f_E+Z^(1/3)/(9ν)∫_{q>0}|Nhi|². Potpisani oblik je primaran; kvadratni proxy može izgubiti poništavanje. D_geo i f_E nisu dodatni neovisni energetski računi.

**Rekordni most.** β=min(ψ,L_n)+q−g, pa Hölder, Sobolev i Young daju Y′+νX+4∫g|S|²≤(2L_n+Cβ Z²)Y, Cβ=27 C_S^6/(16ν³). Koristi završni uspon [σ_n,t_(n+1)] od posljednjeg dodira Yn, gdje Y≥Yn. Samo ondje L_n≤Y/(νℓ0); ne pretpostaviti isto na punim blokovima. Za N_r dosegnutih udvostručenja,

    N_r log 2 + P_r ≤ 2E(s)/(ν²ℓ0)+ Cβ Σ_full∫Z²,
    P_r=Σ_final∫(νX+4∫g|S|²)/Y dt ≥0.

Definiraj H_r=Σ_full∫Z^(1/3)R_hi dt i G_r=Σ_full∫Z^(1/3)D_geo dt. Zbrajanjem integralnih bilanci preko nepozitivnih skokova slijedi

    H_r ≥ (a*/(2Cβ))[N_r log 2+P_r−2E(s)/(ν²ℓ0)]_+ + νG_r − 3V(s)/8 − ∫_s^T f_E.

Ne zbrajati preklopljene blokove. Za hipotetski konačni H¹ slom N_r→∞. Dovoljno je dokazati H_r=o(N_r) duž neograničenog niza rekordnih razina (ili odgovarajući strogo manji linearni koeficijent); alternativno sublinearni pozitivni kvadratni proxy. To još NIJE izvedeno iz NS. E′ kontrolira ∫Y, ne visokofrekvencijski potpisani rad. Dimenzije: ψ,L s⁻¹, Q* L³/T, Z i Y L³/T², M L⁻¹, N L/T². Spektralni high-only liminf i 6.52R Rbar/r ostaju alternativni dovoljni putevi. Nhi u ovoj bilanci označava izlazni rez operatora, NE samo hhh trijade; ne izjednačavati te izraze.

**Verifikacijska razina.** Izvodi gore ponovno algebarski pregledani, bez nove numeričke evolucije. Raniji PR komentari bilježe statičke racionalne/periodičke kontrole, nisu neovisno ponovno izvršene u ovom objedinjavanju. 64/96 polja i 6.52R bilanca ostaju referenca; 128 CHECKPOINT37 pri pregledu aktivan. CORE-PRECURSOR-MEMORY47 daje zaseban nužni trošak razmjera ρν²/K po prijelazu, koji može biti sumabilan; ne predstavlja traženu nesumabilnu cijenu. Nema novih RAW08 prozora, kontinuumskih certifikata, dupliciranog dispatcha ili umjetne PDF verzije. Sljedeći P0: kontrola H_r iz punog potpisanog operatora na istoj putanji, uz G_r i stvarnu disipaciju, ne samo apsolutni proxy. Global R³ OPEN.


## 16.12.2026 — Rekordni skok zalihe: potpisana neto bilanca

Revizija postojećeg P0, bez nove neovisne premise. Pregledani HEAD 63b6550616e321dab98aaa20f4419d2c9bf895f3, prethodna sinteza a5ae59bec04a57b233fd28b0b73f73ada0e152a1, PR433 komentar 7767540139, CORE RECORD-BLOCK49 i CHECKPOINT37 record window. Ne ponavljati iste evolucije. 

**EGZAKTNO — sačuvati skokove u teleskopiranju.** U prethodnim oznakama R3, definiraj V_n=Z_n^(4/3), s fiksnim L_n na [t_n,t_(n+1)], V(t_n-) i V(t_n+) iz ISTOG polja pri starom i novom pragu. Za N dosegnutih prijelaza definiraj
    J_N=(3/8) sum_{j=1}^N [V(t_j-)-V(t_j+)] >= 0.
Uključen je završni skok: V(t_N+) samo je evaluacija istog završnog polja s novim pragom, nije pretpostavka dodatnog vremenskog bloka. Za q_L=(psi-L)+ vrijedi q_(2L)=(q_L-L)+, pa
    Z_L-Z_(2L)=int min(q_L,L)[2q_L-min(q_L,L)] >=0.
Ovo je promjena odrezane zalihe, NE disipirana kinetička energija. Nema resetiranja rješenja niti dodatnog energetskog računa. Teleskopiranje je egzaktno:
    (3/8) sum_n [V(t_(n+1)-)-V(t_n+)]=(3/8)[V(t_N+)-V(s+)]+J_N.
Zadržavajući geometrijsku disipaciju i skokove u već izvedenoj Nashovoj ogradi dobiva se
    H_N - nu G_N - J_N >= (a*/(2 C_beta))[N log 2+P_N-2E(s)/(nu^2 ell0)]_+ 
      +(3/8)[V(t_N+)-V(s+)] - int_s^t_N f_E.
Za hipotetski konačni H1 slom nužno liminf_{N->infty}(H_N-nu G_N-J_N)/N >= a* log(2)/(2 C_beta), uz iste fiksne parametre i uvjete prethodne leme. Strogo manji liminf dovoljan je za nastavak. Ovo je slabiji dovoljan uvjet od H_N=o(N), jer se priznaju oba već poznata nenegativna odbitka. Nije dokaz da neto napajanje ima traženu ogradu; nije nova neovisna grana. Dimenzije H,nu G,J,V jednake, [L^4/T^(8/3)] za fizičke R3 integrale. Ne primjenjivati R3 Nash konstantu na periodičke sredine. Ne odbijati Galerkinovu korekciju u kontinuumskoj nejednakosti: ona postoji samo u numeričkom dnevniku. Uvjet za zatvaranje ostaje OTVOREN.

**NUMERIČKI — novo računanje iz stvarnih završnih logova, ne nova evolucija.** CHECKPOINT37 record window run 49777255129, driver blob 23322786e63f81c3d93b18fcb97e4860c26d8466, 64^3 TG Re960 nu=.015, isti arhivski početni NPZ 1e0c20d5eb209173ff98b1e2b1abdccec577241ac0bb5197ab9d02eec074aac8. Jobovi 153351341979 / 153351341892 uspješni; artefakti 16988392459 / 16990030372. Uzorkovani prijelaz 4Y0 -> 8Y0 nakon restarta, prostorne sredine T3, pragovi f=.125 i .25 (točno udvostručenje L), M0=4. Iz Z_end oba panela istog polja izračunat J=(3/8)(Z_.125^(4/3)-Z_.25^(4/3)). Tablica:
| dt scale | H | nu G | J | H-nu G-J | korekcija projekcije | H-nu G-J+korekcija | promjena (3/8)V nakon skoka |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 87.85116977 | 11.45857372 | 50.71312261 | 25.67947343 | -18.14181058 | 7.53766285 | -1.45323944 |
| .5 | 87.85118349 | 11.45857651 | 50.71312090 | 25.67948607 | -18.14181280 | 7.53767327 | -1.45324175 |

Neto H-nu G-J ostaje POZITIVAN. Zaliha nakon podizanja praga pada, iako enstrofija raste 2x; to je posljedica promjene observabla, ne dokaz fizičkog gubitka vrtložnosti. Niski rad -0.24588570 / -0.24588328; ponderirani rezidual pune Galerkinove bilance -0.01486836 / -0.01488082, maksimalni skalirani uzorkovani prostorni defekt .00204462 (f=.125) i .00770390 (f=.25). Nije intervalna tolerancija. Relativni defekt zasebne energetske bilance 7.431e-8 / 1.030e-8; gubitak energije 2.5347929985 / 2.5347927007. Dt konvergencija potvrđena na jednoj mreži, kvadraturna i prostorna pogreška nisu time uklonjene. Penal 1.004778 na punom uzorkovanom prozoru, nije certificiran penal na završnom usponu. Nije primijenjen univerzalni prag, niti je izmjeren broj RAW08 prijelaza (q=F/B) u ovom poslu.

**Neovisna integracija iste putanje:** ispravljeni CORE RECORD-BLOCK49 run 49777187164, job 153350979170 uspješan; 1479 prihvaćenih koraka od početka, fizički integrali T3 (volumen 248.0502134424). Kanonski hash ulaza 605d4c80fca1b409a3d4ea5c7be4c412b466ab30e448cd8e936f1d868b297874 (hash kanonskih Fourierovih koeficijenata, nije NPZ hash). Tri prva uzorkovana udvostručenja imaju cijenu u prostornim sredinama 1.0603066479, 1.2860379197, 2.5347929985. j puta cijena 1.06030665, 2.57207584, 7.60437900 (j=1,2,3). Zadnja cijena odgovara restart dnevniku unutar 2.3e-14 u istim jedinicama; neovisna implementacija dnevnika, NE neovisna fizikalna putanja. Maksimalni apsolutni rezidual normaliziranog rasta 1.657e-7, očekivani net_growth=.25. Formalni R3 rez na ovoj periodičkoj mreži obuhvaća sve modove; deficit .25-B_formal negativan u sva tri bloka (-.00145815,-.00395452,-.00923313), što se ne smije interpretirati kao opovrgavanje ili potvrda kriterija R3. Fiksni dijagnostički rezovi 2,4,8 nisu formalni R3 test. Nema univerzalnog testa nesumabilnosti niti novih certifikata. 

**Kontrolna točka:** 49777255129: 2/3 glavnih jobova uspješna, 96^3 153351341819 aktivan; 49777187164: 1/3 glavnih jobova uspješan, 153350979147 i 153350979184 aktivni; 49744630872: 128^3 153241302944 aktivan, 96 ranije neuspješan/recovery 49753901034 uspješan. 49502512752 oba replay joba uspješna (stari rezultati, bez duplikata). EXIT63_PENDING.md potvrđuje nepotpuni binarni uvoz. Nema potpunog inventara svih workflowa, novog native NHC/SAT izvršenja, neovisnog R3 intervalnog certifikata niti novih RAW08 prozora. Stare certifikate i FT31-I ovaj ciklus nije ponovno verificirao. Sljedeće: istu tablicu izračunati na 96^3 i usporediti fizičku putanju i korekciju, te zadržati J u jedinstvenom P0 ledgeru; ne pokretati dodatne kampanje. Global R3 OPEN.


## 16.12.2026 — Potpisani rang koncentracije i CHECKPOINT37 128³

GLOBAL SYNTHESIS, isti P0, ne nova neovisna grana. Pregledani main 338718f489dab577c47c8387572f132e9156f0eb, HARMONIC-COST07 (blob e5671430e95584d1a7e69bcb09eca731c7d774d9), CORE-RECORD-WINDOW96-AUDIT, PR433 komentari 7769051125, 7769115432, 7769195417, 7769278232, 7769375657, 7769595962 te RAW08 issue416. Izvorna 2.6 dokumenta pronađena u knjižnici i uspoređeni uvodni sažeci: jedan kontinuirani Newtonovski fluid, bez nove sile; potpuni dokumenti i primarni EXIT/FT31 certifikati nisu ponovno auditirani. EXIT63_PENDING ostaje djelomičan tekstualni uvoz.

**EGZAKTNO — potpisani rad bez sferne pretpostavke.** Na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, ν>0, G_ij=∂j u_i, S=sym G, Ω=skew G, π=p/ρ_f, κ²=2/27, ψ=κ|S|, β=−2det S/|S|² (nula na S=0). Definiraj h=ψ²/2, B=(cof G)^T u/3+S∇π−πΔu/2. Piola i div S=Δu/2 daju div B=det G+S:Hess π; tr(S³+SΩ²)=2det S+det G. Iz pune NS jednadžbe slijedi lokalno
    ∂t h+div(uh+κ²B−ν∇h)=βψ²−νκ²|∇S|².
Ovo je bilanca deformacijske gustoće, NE kinetičke energije. Za v>0 i regularni prag k>0 s |{h>k}|=v označi M(v,t)=∫_{h>k} h, A={h>k}, površinu Σ=∂A, m=∫Σ 1/|∇h|, b=∫Σ |∇h|. Pri fiksnom v promjena granice nema dodatnog rada jer h=k na granici i v′=0. Advekcija integrira na nulu. Egzaktno
    M_t=∫_A βψ²−κ²∮Σ B·n−νκ²∫_A|∇S|²−ν b,
    M_v=k, M_vv=−1/m.
Cauchy i izoperimetrija R³ daju b≥(36π)^(2/3)v^(4/3)(−M_vv). Stoga
    M_t−ν(36π)^(2/3)v^(4/3)M_vv ≤ ∫_A βψ²−κ²∮Σ B·n−νκ²∫_A|∇S|².
Razlika b−(36π)^(2/3)v^(4/3)/m je nenegativni geometrijski višak, ne dodatna disipacija uz već puni b. Vrijedi za regularne pragove i intervale na kojima je rang diferencijabilan; kod ploha s pozitivnom mjerom, kritičnih razina i promjene topologije ne pretpostavljati klasičnu diferencijabilnost. Fiksni v nije materijalni volumen. Jedinice M=L³/T², M_t=L³/T³; svi članovi odgovaraju. Za fiksni L postojeća zaliha Z_L=∫(ψ−L)_+² dobiva se kao ∫_0^∞(sqrt(2M_v)−L)_+² dv iz distribucije. Ovo je druga formulacija iste zalihe, ne nova dovoljna ograda.

**EGZAKTNO — zašto kompenzacijska akcija ne zatvara potpisani ledger.** Na regularnoj razini s veličine ψ, v_s=|{ψ>s}|, Fψ=D_tψ, w=Fψ/|∇ψ|, m_s=∫Σ 1/|∇ψ|. Nestlačivost daje v_s′=∫Σ w. Coarea i layer-cake daju pri fiksnom L
    Z_L′/2=∫_L^∞(s−L)v_s′ ds=∫ q Fψ dx,
    ∫Σ Fψ²/|∇ψ|= (v_s′)²/m_s+∫Σ (Fψ−v_s′/m_s)²/|∇ψ|.
Potpisana promjena zalihe vidi samo neto promjenu volumena po razini; velika varijanca izvora na razini nije isto što i neto napajanje, niti viskozna disipacija. Na sferi kvadrupol normalne brzine može imati nulti površinski prosjek. To je kinematička negativna kontrola, ne konstruirani NS protuprimjer za trajanje. Sferne leme u PR433 ostaju UVJETNE, bez univerzalne pozitivne mjere takvih razina. Preusmjeriti prioritet na postojeći potpisani H_N−νG_N−J_N uz stvarni rad i surplus, ne dodavati kvadrat Fψ kao fizičku cijenu. Skalarni rang ne uklanja nepoznati predznak toka B.

**NEOVISNA simbolička kontrola:** točan periodički posmik u=(a exp(−νt)sin y,0,0), na T³ side 2π, h=C cos²y, C=κ²a²exp(−2νt)/4, β=B=0. Za 0<b0<π/2, v=16π²b0, M=8π² C(b0+sin(2b0)/2), rubni b=16π² C sin(2b0), κ²∫_A|∇S|²=16π² C(b0−sin(2b0)/2), m=16π²/(C sin(2b0)). Stvarno izvršeni SymPy simplify četiri izraza M_t+ν(b+bulk), M_v−C cos²b0, M_vv+1/m, bm−(16π²)² vraćaju točno 0. T³ je provjera identiteta, ne primjena R³ izoperimetrije.

**NOVO NUMERIČKI — dovršen CHECKPOINT37 128³, isti ulaz.** Run 49744630872, job 153241302944 success, artifact 16995626801 (85839224 B), service SHA256 79a70a20691c0f8238bfbcfc9732e346b31fac05c891dbb7565ac5ffa53fa1b9, nije ponovno preuzet/rehashed. Stvarni CHECKPOINT37_FINAL log i driver blob 86b01b1a4fbb064daf69fe396467cac3fc9a9a76 pregledani. TG Re960 ν=.015, 2773 koraka, tau_end=12, isti kanonski input hash 605d4c80fca1b409a3d4ea5c7be4c412b466ab30e448cd8e936f1d868b297874 kao recovery96 job 153271810788 (2105 koraka). Driver Q=mean((|u|²/2)²), NE Z deformacije ni enstrofija. Qdot_phys=2(P−D) na fiksnom Galerkinovu polju; Qdot_Gal=2(P−D+C), C=omitted transverse, projection_ratio=C/|P|. Tablica koristi najveću kvadraturu po stanju:
| tau | Y/Y0 96 / 128 | Qdot_phys 96 / 128 | C/|P| 96 / 128 |
|---|---:|---:|---:|
|6.833333|3.183275 / 3.187154|52.193966 / −2.923229|−.0101094 / −.0028712|
|9.916667|7.289712 / 7.282152|702.528413 / −223.391807|−.1133088 / −.0580097|
|12|11.590486 / 11.379063|−10124.965982 / −11687.367100|−.1465545 / −.0839892|

Na 128 završni E=70.5402283804 iz E0=77.9917719653 (gubitak 7.4515435849, prostorne sredine T³, razlika krajeva, ne zasebno integriran rezidual). Na 96 gubitak 7.4801706548. Na 128 završni Q=8302.07508519, Q osnovna vs 272 kvadratura relativno 1.45656e−6, 256 vs 272 oko 2.2e−16; max |U.contact_full| na 4 stanja 4.55e−12, max |F.contact_full| na 272 .0961711, max |F.P_full(256)−F.P_full(272)| .0584465. Ove razlike nisu intervalne pogreške; padded kvadratura ne uklanja Galerkinovu evolucijsku pogrešku. Predznak Qdot na dva međustanja se promijenio između 96 i 128. Ne tvrditi univerzalno smirivanje, prostornu konvergenciju ili dokaz R³. Nije izračunat novi RAW08 prozor ni ledger disjunktnih ljuski iz sirovih polja; broj kršenja i neodlučivih RAW08 prozora nije izmjeren.

**Kontrolna točka:** 49777255129 3/3 glavnih jobova uspješna (96 analiza već u 338718f, ne duplikat); 49777187164 2/3, 96 job 153350979147 aktivan; 49744630872 128 success, stari 96 failure i recovery success; 49502512752 oba replay joba success, stari rezultati. Nema novog dispatcha, novog DNS-a, formalnog NHC ili neovisnog R³ certifikata. Prioritet: iz novog spremljenog 128 polja izvesti usporedivi signed record ledger s istim pragovima i kontrolom projekcije; ne otvoriti paralelnu kampanju dok postojeći 96 record-block nije završen. Provjeriti stvarne RAW08 prozore iz dostupnih vremenskih arhiva kad je moguće. PDF nasljednik nije generiran jer puni binarni izvor i manifest još nisu rekonstruirani. Global R³ OPEN.


## 16.12.2026 — Jedinstveni potpisani tok po razinama i RECORD-BLOCK49 dt kontrola

GLOBAL SYNTHESIS/P0, ručni nastavak istog ciklusa, ne novi istraživački pravac. Provjeren HEAD 5f477fcfc6b878212e0b566b6866571e169e1b7b, PR433 komentar 7769777005 i prethodni rang h=psi²/2. Na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, u postojećim oznakama, neka R=−κ² div ℬ, Φ(s,t)=∫_{psi>s}R dx. Na regularnoj razini Φ=−κ²∮_{psi=s}ℬ·n, ∫R=0 zbog opadanja; to je preraspodjela deformacijske gustoće, NE kinetička disipacija. Pretpostavi R∈L¹ i L>0. Za q=(psi−L)+ vrijedi q/psi=∫_L^∞(L/s²)1_{psi>s} ds (nula na psi=0). Fubini, uz ogradu q/psi≤1, daje EGZAKTNO

    R_L=∫(q/psi) R dx = L∫_L^∞ Φ(s,t)/s² ds.
    Z_L′/2 = ∫q β psi + R_L − ν∫[|∇q|²+q psi |∇U|²].

Druga formula slijedi iz pune polarne dinamike, s chain rule a.e.; L fiksan unutar bloka. Za v=|{psi>L}|>0 na regularnoj razini, M_psi(v)=∫_0^v psi*, ranije izvedeni potpisani rad T_v=∫_{psi>L}R/psi. Razlaganje 1/psi=1/L−∫_L^psi ds/s² daje

    T_v=(Φ(L,t)−R_L)/L,  ∂_L R_L=−T_{v_L} a.e.

Zadnji identitet izravno slijedi diferenciranjem integrala po L, ne zahtijeva diferenciranje gibajuće plohe. Φ(s) može imati skokove na platoima; integralna formula ostaje valjana, klasična dinamika ranga samo na regularnim razinama. Jedinice Φ,R_L=L_length³/T³, T_v=L_length³/T²; slovo L je prag s⁻¹. Jezgra pojednostavljenja: rang h, rang psi i odrezani Z_L dijele ISTU potpisanu preraspodjelu; nisu tri neovisna budžeta. Jezgra R_hi u postojećem P0 može se točno zapisati R_hi=∫q β psi+R_L−R_lo, gdje je R_lo prethodno definiran potpisani niskofrekvencijski rad istog operatora. Kernel L/s² ds ima ukupnu masu 1, pa R_L leži između esencijalnog infimuma i supremuma Φ iznad L (uključujući prazne razine). Iz toga ne slijedi univerzalni predznak; u→−u na fiksnom glatkom početnom polju ostavlja psi i viskozne gubitke, a R i Φ mijenjaju predznak. Ne radi se o vremenskoj reverziji viskoznog NS. Potrebna kumulativna ograda H_N−νG_N−J_N ostaje otvorena. Ne zbrajati ugniježđene volumene kao neovisne fizičke troškove.

**Stvarno izvršena lokalna statička kontrola** (ne nova evolucija): isti analitički T³ solenoidalni polinom iz PR433, ν=.015, N32/48/64, pragovi 98.,90.,75. percentila psi; 9 panela. Iz FFT pune Leray-projekcije, Hess p, det G i S izračunati direktni i sortirani integral. Sortirane diskretne Φ su stepenaste funkcije, integral L/s² je egzaktno evaluiran između čvorova (ne R³ coarea certifikat). Maksimalni apsolutni reziduali: R_L direktno vs sortirano 2.413e−18, T_v direktno vs (Φ−R_L)/L 2.364e−17, neovisna točkasta NS proizvodnja nakon advekcije i tenzorske viskoznosti, ponderirana q, 2.440e−18. N64: R_L za gornjih 2/10/25% je −1.282059984e−5/−9.314517946e−5/−1.826480386e−4 (prostorne sredine); T_v −.0004961424081/−.0018002239034/−.0009132664448. Predznak pri −u slijedi algebarski (nije druga evolucija). Razlike među mrežama nisu intervalni error bound. Reprodukcija: `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/rank_flux_audit.py` (lokalna provjera, ne CORE run).

**NOVO iz stvarnih logova — RECORD-BLOCK49 kontrola dt.** Run 49777187164, job 153350979170 base64 success, job 153350979184 half64 success; artifact 16989780138/16990086800. Identični canonical Fourier input SHA256 605d4c80fca1b409a3d4ea5c7be4c412b466ab30e448cd8e936f1d868b297874, source SHA256 iz loga 6ec4e500a120dfb632b808d3e527feaa713d0874e10f02d4da88870adc201635. 1479/2725 koraka, ν=.015, Re960, tau_end=12. Ovdje D_j=ν∫Ydt (trapezoid, linearno interpolirani prvi prijelazi), ne endpoint ΔE; podijeljeno volumenom T³ 248.0502134424 radi usporedbe. 
| j | D_j base | D_j half | j D_j half | relativna razlika D_j |
|---|---:|---:|---:|---:|
|1|1.060306703669873|1.060306685540943|1.060306685540943|1.710e−8|
|2|1.286038603896270|1.286037998383161|2.572075996766321|4.708e−7|
|3|2.534793186903503|2.534792674730210|7.604378024190630|2.021e−7|

Max half64 |D_j−ΔE_j|/D_j=9.822e−8; max |net_growth−.25|=6.080e−8. Razlika krajnjeg Y/Y0 2.2874e−8, E/E0 −2.9747e−11, max razlika interpoliranih vremena prvog dodira 2.5323e−8. Formalni R³ rez obuhvaća sve modove na T³, .25−B_formal=−.0014581894,−.0039543790,−.0092331385; ne interpretirati kao univerzalni test. Odstupanja su usporedba dviju diskretizacija, ne rigorozna pogreška kontinuuma. N96 job 153350979147 u tijeku pri pregledu. Nema novog dispatcha, novog RAW08 prozora ni broja kršenja RAW08; originalni EXIT/FT31 certifikati i binarni PDF nisu ponovno verificirani. Odluka: prvo završiti postojeću prostornu kontrolu, zatim na raspoloživim punim poljima izračunati Φ i njezin ponderirani doprinos H_N zajedno sa stvarnim sinkovima; bez nove paralelne kampanje. Global R³ OPEN.


## 16.12.2026 — Redukcija na dva visoka ulaza i visoki izlaz

GLOBAL SYNTHESIS/P0, nastavak istog dokaznog puta. HEAD 1e2a7a803151f6d0f6f3f6464fc7c6a54f2f16af; RECORD-BLOCK49 run 49777187164 još 2/3 glavnih poslova, 96 job 153350979147 in_progress pri provjeri. Nije pokrenut novi worker. Uspoređen prethodni signed rank i postojeća Nash/record bilanca (odjeljci 16.12.). EGZAKTNO na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, s kanonskim tlakom i E=||u||₂²/2, Y=||∇u||₂². U fiksnom rekordnom bloku zadrži L_n=Y_n/(νℓ0), q=(ψ−L_n)+, Z=||q||₂², U=S/|S| na aktivnoj potpori, κ²=2/27, ||q||₁≤Q*, a*=ν/(C_N Q*^(4/3)). Na pojedinom vremenu uzmi ortogonalni Fourierov rez v=P_≤K u, w=P_>K u, A=∇v, B=∇w, S_v=sym A. P označava Leray. Definiraj Nww=P div(w⊗w); p_mix i p_ww kanonski tlaci s −Δp_mix=tr(A²+AB+BA), −Δp_ww=tr(B²); Hessian L² identitet slijedi iz Plancherela. Svi rezovi su zamrznuti u trenutnoj algebri, nema vremenskog diferenciranja projektora.

R=−κ∫qU:sym∇P div(u⊗u) je ukupni potpisani nelinearni rad u Z′/2. U materijalnoj formulaciji R=−κ∫qU:[sym(∇u)²+Hess p], gdje sym(∇u)² ovdje znači sym((∇u)(∇u)), NE (sym∇u)²; puni advektivni član integrira na nulu. Piši R_mix=−κ∫qU:[sym(A²+AB+BA)+Hess p_mix]. Budući da ∫κqU:(w·∇S)=∫q w·∇ψ=0, egzaktna kompozicija glasi

    W=−κ∫qU:sym∇P_>M Nww,
    R_out=−κ∫qU:sym∇P_≤M Nww,
    R_adv=−κ∫qU:(w·∇S_v),
    R=W+R_out+R_mix+R_adv.

Predznak R_adv je bitan; ne izostavljati advekciju po miješanim kanalima. R_mix uključuje i niski-niski, i niski-visoki, i visoki-niski gradijentni izvor, s pripadajućim tlakom. Nije tvrđeno da se isti kanali u N pojedinačno poništavaju. Tlačni Hessian L² norma jednaka je normi izvora; |tr(A B)|≤|A||B|, ||AB||_F≤||A||_F||B||_F, ||A||₂+2||B||₂≤sqrt(5Y) ortogonalno. Stoga

    |R_mix|≤2 sqrt(5) κ sqrt(Z Y) ||A||∞
    |R_adv|≤κ sqrt(Z) ||w||₂ ||∇S_v||∞
    |R_out|≤ C κ Q* E(s) M^5.

U unitarnom Fourierovu zapisu ||∇v||∞≤(2π)^(-3/2) sqrt(4π/5) K^(5/2) sqrt(2E(s)), ||∇S_v||∞≤C K^(7/2) sqrt(2E(s)). Posljednja ograda slijedi iz ||w⊗w||₁≤2E(s) i integralnog momenta |ξ|² na kugli M. Stoga pomnoženo sa Z^(1/3):

    Z^(1/3)|R_mix| ≤ C Z^(5/6) Y^(1/2) K^(5/2)
    Z^(1/3)|R_adv| ≤ C Z^(5/6) K^(7/2)
    Z^(1/3)|R_out| ≤ C Z^(1/3) M^5.

Young (12/5,12/7) za prva dva daje ε Z² + Cε Y^(6/7) K^(30/7), odnosno ε Z² + Cε K^6. Young (6,6/5) za treći daje ε Z² + Cε M^6. Izaberi K=K0(1+Y/Yref)^(1/30), M=M0(1+Y/Yref)^(1/6), K0,M0,Yref>0 fiksni s odgovarajućim jedinicama; Y^(6/7) K^(30/7)≤C(1+Y/Yref), K^6∼(1+Y/Yref)^(1/5), M^6∼(1+Y/Yref). Svi ostatci vremenski integrabilni iz E′=−νY, bez budućeg maksimuma Y. Za proizvoljnu željenu ukupnu apsorpciju ε raspodijeli ε/3 na tri člana. Nema univerzalnog negativnog predznaka. Dimenzije R=L_length³/T³; pomnoženi R=L_length⁴/T^(11/3), a* Z² ista; konstante K0,M0,Yref,E(s),ν,Q* nose jedinice.

**DOVOLJNI KRITERIJ (UVJETNO).** Uz ukupnu apsorpciju a*/2 prethodna Nash/record bilanca vrijedi sa H_N^www=Σ_full∫ Z^(1/3) W dt umjesto H_N (raniji R_hi), istim G_N, J_N, P_N i novim integrabilnim f=C(1+Y/Yref):
    H_N^www−ν G_N−J_N ≥ (a*/(2Cβ))[N log 2+P_N−2E(s)/(ν²ℓ0)]_+ + (3/8)[V(t_N+)−V(s+)]−∫f.
Ako hipotetski H¹ slom, nužno liminf (H_N^www−νG_N−J_N)/N ≥ a* log2/(2Cβ). Strogo manji liminf dovoljan je za nastavak. Novi rezultat izdvaja i sve niske ULAZNE frekvencije, ne samo izlazne. Zaista preostaje interakcija dva visoka ulaza s visokim izlazom; pragovi K i M različiti, ne tvrdi se da su tri frekvencije jednake ili da su to samo lokalne trijade. Nije dokazana gornja ograda W; nema ekvivalencije s ranijim dovoljnim kriterijem bez dodatne kontrole apsorbiranog Z². OTVORENO global R³. Povezivanje s energetskim troškom: za fiksni v i regularan rang M_psi, β≤ψ, ∫ψ²=Y/27, stoga ΔE≥27ν[ΔM_psi−∫T_v+ν∫D_v] na tom intervalu, ali predznak i kumulativni učinak T_v nisu kontrolirani; ne zbrajati ugniježđene v kao neovisne troškove.

**STVARNO LOKALNO IZVRŠENO**, ne DNS: `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/triple_high_input_audit.py`, na T³ side 2π, 32/48/64³, analitički solenoidalni polinom i obrnuti predznak, 2 para (K,M)=(1.1,2.1),(1.8,3.1), pragovi 98/90/75 percentila ψ, 36 panela (6 stanja s mrežama, ne 36 neovisnih putanja). Puni FFT projicirani operator, zaseban Hessian iz svake matrice, korekcija advekcije. Maks aps. defekt ukupnog splita 4.46344e−8; puni operator vs materijalni oblik 1.25059e−7 (odrezani test nije bandlimitiran, diskretna advekcijska nula nije egzaktna); matrica materijalnog splita 2.16840e−19. Minimalni margin bound−|R_mix|=.0013014344, bound−|R_adv|=.0001109391 u prostornim sredinama; nema uzorkovanih prekoračenja tih dviju Cauchy/Plancherel ograda. N64 +u K1.1 M2.1 gornjih 2%: R=−1.88193175e−5, W=−1.88442579e−5, R_mix=−2.97196560e−9, R_adv=1.31198503e−9, R_out=2.72255114e−8; −u svi potpisani radovi mijenjaju znak. 6 egzaktnih racionalnih provjera Young eksponenata prošlo. Ovo je statička kontrola identiteta i normi, bez R³ numeričkog testa, integracije vremena, intervalne pogreške ili neovisnog native CORE/NHC certifikata. N96 RECORD-BLOCK49 još aktivan; RAW08 prozori neizmjereni, stari EXIT/FT31 certifikati i binarni PDF nisu ponovno provjereni. Prioritet: iz postojeće arhive vremenski razložiti W, tlak i disipaciju za iste rekordne pragove, ne pokretati duplicirane kampanje. Nema novog rasporeda ili umjetne PDF verzije.


## 16.12.2026 — Prostorno-ljuskasta anatomija visokog operatora

GLOBAL SYNTHESIS/P0, nastavlja postojeći trostruko-visoki kriterij, bez nove kampanje. Baza 1ee2e2799f4f15de5919faeeab84c808b2a52992. Run 49777187164 i dalje 2/3 glavnih poslova, 96 job 153350979147 in_progress pri čitanju. Cilj je razlučiti lokalni rad, bliske jezgre i udaljene izvore tlaka, ne pretpostaviti da je visoki rad a priori mali.

**EGZAKTNO — puni simbol, glatki izlazni rez i prostorno razdvajanje.** Zadrži q=(psi−L_n)+, U=S/|S| na aktivnoj potpori, Z=||q||₂², ||q||₁≤Q*, w=P_>K u iz prethodnog odjeljka i T_ij=w_i w_j. Definiraj A=sym∇P div na simetričnom tenzoru, uz Fourier konvenciju fhat(ξ)=∫exp(−ix·ξ)f(x)dx. Simbol (zbrajanje i,j) je

    A_abij(ξ)=−ξ_j(ξ_b δ_ai+ξ_a δ_bi)/2 + ξ_a ξ_b ξ_i ξ_j/|ξ|².

Prvi dio A^adv je lokalni diferencijalni operator sym∇div, drugi A^p je Hessian kanonskog tlaka s −Δp=∂i∂j T_ij. Njihov zbroj je puni Lerayev operator; nakon filtriranja i advektivni kernel postaje nelokalan. Udaljeni filtrirani adv dio nije fizička advekcija na daljinu. Na simetričnom T može se prvi simbol dodatno simetrizirati u i,j (kao u kodu).

Neka χ∈C_c^∞(R³) bude radijalna, 0≤χ≤1, χ=1 na |ξ|≤1, χ=0 na |ξ|≥2, monotona. Zamijeni oštri izlazni rez P_>M glatkim 1−χ(ξ/M). Razlika je ograničena na M≤|ξ|≤2M; ||T||₁≤2E(s) i integral simbola stupnja dva daju |W_sharp−W_smooth|≤C κ Q* E(s) M^5. Kao prethodni niski izlaz, ponderirana razlika Z^(1/3) može se apsorbirati u ε Z² uz integrabilni ostatak Cε M^6. Nije potrebno diferencirati M(t).

Za λ_j=2^j M, j≥0, postavi φ_j(ξ)=χ(ξ/(2λ_j))−χ(ξ/λ_j). Potpora λ_j≤|ξ|≤4λ_j, Σ_j φ_j=1−χ(ξ/M). Za svaki kanal c∈{adv,p}, definiraj K_j^c=F^−1(A^c φ_j). Iz homogenosti stupnja dva i dimenzije tri,

    K_j^c(z)=λ_j^5 K_*^c(λ_j z),
    |K_j^c(z)|≤C_N λ_j^5(1+λ_j |z|)^−N,

jer je bazni simbol A^c(ξ)[χ(ξ/2)−χ(ξ)] gladak na kompaktnoj prstenastoj potpori, a njegov inverzni Fourier Schwartz. Konstanta vrijedi jednoliko po j,M. Za a≥1, d_j=(a/M)2^(−j/2), η_j(z)=χ(z/d_j), definiraj

    W_j,near^c=−κ∫ q(x) U(x):∫ η_j(x−y) K_j^c(x−y):T(y) dy dx,
    W_j,far^c =−κ∫ q(x) U(x):∫ (1−η_j(x−y)) K_j^c(x−y):T(y) dy dx.

Oznaka :T znači kontrakciju ulaznih indeksa i,j, zatim U kontrahira izlazne a,b. W_smooth=Σ_{j,c}(W_j,near^c+W_j,far^c) egzaktno. Na dovoljno glatkom prefiksu s potrebnim Soboljevljevim normama puni niz konvergira u radu, far niz apsolutno po donjoj ogradi, near niz definiran razlikom. Ne zbrajati apsolutne radove kao fizičku disipaciju. Pri |z|≥d_j imamo λ_j |z|≥a2^(j/2); uz N=12 slijedi

    sup |(1−η_j)K_j^c| ≤ C_12 a^−12 M^5 2^(−j).
    |W_far| ≤ C κ a^−12 Q* E(s) M^5, W_far=Σ_{j,c} W_j,far^c.
    Z^(1/3)|W_far| ≤ ε Z²+C_ε a^(−72/5) M^6.

Zadnja Youngova ograda ima eksponente 6,6/5, uz fiksni Q*, E(s), κ. M=M0(1+Y/Yref)^(1/6) daje integrabilni ostatak E′=−νY; a je fiksan parametar. d_j se smanjuje s j, ali sporije od λ_j^−1, što osigurava sumabilnost. Ne tvrdi se da je far niz numerički mali za a=1 ili da tlak izvan neke jezgre nestaje. Odvojeno, za nefiltrirani kanonski R³ tlak izvora T_B=χ_B T prostorno odvojenog od promatranog područja A za d>0, kernel četvrtog izvoda 1/(4π|x|) daje ||Hess p_B||_(∞,A)≤C d^−5||T_B||₁. Za nekompaktne maske s preklapanjem nema takve pozitivne udaljenosti. Ovo je ista linearna dekompozicija izvora, ne dodatni sink.

**UVJETNI P0 kriterij lokaliziran do bliskih naprezanja.** Raspodijeli ukupnu apsorpciju a*/2 iz početka na ranije mix, adv, low-out, razliku glatkog reza i novi far član. U postojećoj Nash/record nejednakosti ostaje W_near=Σ_{j,c}W_j,near^c, H_N^near=Σ_full∫ Z^(1/3) W_near dt umjesto H_N^www, s istim G_N,J_N,P_N i prilagođenim integrabilnim f=C(1+Y/Yref). Zato hipotetski H¹ slom zahtijeva

    liminf (H_N^near−ν G_N−J_N)/N ≥ a* log(2)/(2 C_beta).

Strogo manji liminf dovoljan je za nastavak uz sve ranije uvjete; univerzalna gornja ograda bliskog rada i dalje OTVORENA. Nema novog neovisnog energetskog računa. Jedinice K_j L^−5, W L³/T³, Z^(1/3)W L⁴/T^(11/3), M^5 Q* E(s) L³/T³. Ova redukcija ne kontrolira punu nelokalnost u u↦w: identificira prostorni izvor naprezanja nakon visokog ulaznog reza, ne kompaktne fizičke vrtloge.

**EGZAKTNO — porijeklo po jezgrama i međuskalnim trijadama.** Za nenegativne težine χ_A(x), χ_B(y) koje tvore particije jedinice (uključujući pozadinu), postavi W_(A←B,j)^c=−κ∫ χ_A qU:[K_j^c*(χ_B T)]. Zbroj po svim A,B,j,c daje W_smooth, a s near/far kernelima daje istu razdiobu po udaljenosti. Dijagonalni A=B označava samodjelovanje označene regije, izvandijagonalni utjecaj izvora B na cilj A, ne nužno čistu interakciju dviju izoliranih vrtložnih cijevi; ovisi o unaprijed definiranoj particiji. Ne pretpostavljati antisimetriju W_(A←B) jer to nije bilanca kinetičke energije. Ako se umjesto prostornih oznaka razdvoje sami visokofrekvencijski ulazi w=Σ_m w_m s disjunktnim prstenovima 2^m K<|ξ|≤2^(m+1)K, T=Σ_(m,n) w_m⊗w_n. Svaki izlaz j dobiva samo trijade ξ=η+ζ, |ξ|∈[λ_j,4λ_j]. Ako m≥n+3, tada 3·2^mK/4≤|ξ|≤9·2^mK/4, pa jako nejednaki ulazi daju izlaz reda veće frekvencije. Ako je izlaz mnogo manji od obaju ulaza, ulazi moraju biti usporedivi i približno suprotni kao valni vektori; to ne znači da su vrtlozi suprotne rotacije. Iz nestlačivosti ξ·what_n(ζ)=η·what_n(ζ), a Leray projekcija Pξ određuje preostalu orijentaciju. Ove razdiobe su dodatne oznake ISTOG rada, ne dodatne cijene. Ne zaključivati o njihovoj malenkosti ili predznaku bez mjerenja/potpunog dokaza.

**STVARNO IZVRŠENA neovisna algebra i statička numerika.** Egzaktni Python Fraction audit sa seed 20261216, 500 nenultih cjelobrojnih ξ i simetričnih racionalnih T: svih 4500 izlaznih komponenti simbola jednako izravnoj Leray projekciji; 3 provjere eksponenata točne. Reprodukcija prostornog audita `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/high_spatial_audit.py`, lokalni SHA256 838e5bdb666f62f47cd936b5d57756442a4056a26afea2c8ce44c01a75ff7dc6; lokalni cjeloviti JSON SHA256 19f883b0084a61098b4c144c96d8788f542f9f18f6e2119d383d76d237cc19be (JSON nije učitan u repo). T³ side 2π, N24/32, polinom i dva sintetička lokalizirana curla različite orijentacije, K=1.5,M=2,a=2, tri odrezana praga (98/90/75 percentila); 12 panela, 2 oblika, 2 mreže, bez nove DNS. Konačna ulazna potpora |ξ|≤3sqrt(3), stres ≤6sqrt(3)<16, izmjereni Fourier tail >16 do 1.168e−17. Tri izlazna pojasa j=0,1,2 rekonstruiraju puni glatki high operator na ovom bandlimitiranom stresu. Odvojeni near/far članovi viših pojaseva, koji bi se ukupno poništili, nisu numerički mjereni. Maks aps. defekt ukupnog prostorno-tlačnog splita 2.399e−18, pojaseva 7.116e−20, 3×3 matrice oznaka 1.356e−20. Ovo su algebarske diskretne kontrole, ne R³ kernel certifikati. Prvi pokušaj N32/48/64 prekoračio je dopušteno vrijeme; nije prijavljen kao završeno izvršenje. Prostorni near/far dijelovi na malim mrežama N24/32 NISU konvergirani (visoki kernel nije dovoljno uzorkovan); primjer dva curla, top 10%: N24 near +4.82822260e−5, far −3.71696658e−5, total +1.11125601e−5; N32 near +1.96621802e−5, far −8.67866728e−6, total +1.09835129e−5. Ne koristiti ove udjele za procjenu stvarne fizičke udaljene sile. N32 dijagnostička matrica oznaka (ciljevi redovi A,B,pozadina; izvori stupci A,B,pozadina; sve ×1e−6, prostorne sredine T³):
    [[0.54307350,−0.31133902,0.86519267],
     [−0.33061319,3.68294856,3.45653884],
     [−0.20763265,−1.22436105,4.50970523]].
Ukupni potpisani rad +10.98351289×1e−6. Ovo su ponderirane regije dvaju sintetičkih curl centara i pozadine, ne fizički certificirane vrtložne jezgre niti udaljeni udjeli. Polinom top10% ukupni rad N32 −5.30223687e−5; oba predznaka su moguća. Nema intervalne tolerancije, vremenskog certifikata, izmjerenog RAW08 prijelaza, reaudita EXIT/FT31 niti punog binarnog PDF-a. Sljedeće: zadržati isti P0, iz arhiviranih 3DNS punih polja i vremena mjeriti konvergirani near rad, razdvojiti usporedive i neusporedive ulazne ljuske te geometrijsku orijentaciju; najprije verificirati kvadraturu kernela i postojeći RECORD-BLOCK49. Global R³ OPEN.


## 16.12.2026 — Zajednički posmični kanal: naprezanje, geometrija, RAW08 i rekordni kriterij

GLOBAL SYNTHESIS/P0, nastavlja postojeći trostruko-visoki i prostorni rastav, ne nova kampanja. Baza b49c4d916c7d964646db5fbb329233aecf01ee8e. Run 49777187164 pri čitanju 2/3 glavnih poslova; 96 job 153350979147 in_progress. Nema novog dispatcha. Sljedeći identiteti su Fourierova/Leray algebra i njihovo spajanje s postojećim kriterijem, bez tvrdnje o bibliografskoj novosti.

**EGZAKTNO — ortogonalna projekcija zajedničkog kanala.** Na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, zadrži q=(psi−L_n)+, U=S/|S| na aktivnoj potpori, Q=qU, Z=||q||₂², w=P_>K u, T=w⊗w, κ²=2/27. Koristi unitarni Fourierov zapis i realni dio kompleksnog Hilbertova skalarnog produkta. Za ξ≠0, n=ξ/|ξ|, P_n=I−n⊗n, definiraj na simetričnim tenzorima
    C_n H=n⊗(P_n H n)+(P_n H n)⊗n.
Za ξ=0 svi ponderirani izrazi nula. C_n je ortogonalna projekcija ranga 2 na simetrične posmične tenzore n⊗a+a⊗n, a⊥n: C_n²=C_n=C_n*, |C_n H|²=2|P_n H n|². Iz prethodnog punog simbola slijedi Ahat(ξ) T=−|ξ|² C_n T/2. Izotropni stres i svi ostali ortogonalni simetrični kanali ne stvaraju taj projicirani gradijent. C_n Shat=Shat zbog div u=0, dok C_n Qhat općenito nije Qhat jer je Q=κ(1−L_n/psi)_+ S moduliran prostorom. To je kompatibilnost simetričnog gradijenta, ne izravan postotak fizičke energije.

Neka σ=1−χ(ξ/M), isti glatki izlazni rez iz prethodne leme. Definiraj a=|ξ| sqrt(σ) C_n Qhat, b=|ξ| sqrt(σ) C_n That, D_s=||a||₂², B_s=||b||₂², c=Re<a,b>/sqrt(D_s B_s) ako je nazivnik pozitivan, inače c=0. Tada EGZAKTNO
    W_smooth=(κ/2) Re<a,b>=(κ/2) sqrt(D_s B_s) c,
    B_s=2∫σ |ξ|² |P_n That n|² dξ=2||sqrt(σ)(D) P div T||₂²,
    |c|≤1.
Isti transverzalni stres pojavljuje se u RAW08 (ondje T=u⊗u, ovdje visokoulazni w⊗w i izlazni rez); ne izjednačavati različite težine, Duhamelovu memoriju i trenutni rad. Negativni c označava negativni rad ovog izvora, ne nužno kinetičku disipaciju. Pri u→−u na fiksnom polju Q mijenja znak, T ne, c i W mijenjaju znak. Nije reverzija viskozne evolucije. Projekcija vrijedi za puni glatki visoki operator; near kernel pomnožen prostornom maskom općenito nije ista Fourierova ortogonalna projekcija. Koristi prethodnu integrabilnu ogradu far samo ako se prebacuje između tih zapisa; ne odbijaj isti rad dvaput.

**EGZAKTNO — zajednički disipativni oslonac.** Zadrži D=D_rad+D_geo=∫(|∇q|²+q psi |∇U|²). Chain rule a.e. daje ||∇Q||₂²=∫(|∇q|²+q²|∇U|²) i D≥||∇Q||₂²≥D_s. Plancherel i ortogonalnost daju potpunu nenegativnu razdiobu:
    D−D_s=L_n∫q |∇U|² + ∫|ξ|² |(I−C_n) Qhat|² + ∫|ξ|²(1−σ)|C_n Qhat|².
Prvi član je postojeća unutarnja orijentacijska razlika, drugi nekompatibilna komponenta odrezanog gradijenta, treći niskoizlazni posmični dio. Nisu dodatna tri fizička sinka; dijelovi istog D. Na aktivnoj potpori q>0 vrijedi psi>L_n>0, pa izbjegavamo singularnost U; za q=0 produži Q nulom. Za fiksni L_n=0 formalno Q=κS, prva i druga razlika nestaju, ali P0 koristi L_n>0. Na fiksnom vremenu ne diferencira se K,M ili σ.

**UVJETNO — izravni rekordni kriterij s koherencijom.** Iz prethodne apsorpcije niskih ulaza/miješanih kanala i niskog izlaza, uključujući prijelaz oštrog u glatki rez, uz proizvoljnu ukupnu apsorpciju a*/4:
    (3/8)V′+ν Z^(1/3)D ≤ Z^(1/3) W_smooth+(a*/4)Z²+f,
    V=Z^(4/3), f=C(1+Y/Yref), ∫_s^T f finite iz E′=−νY.
Ne zahtijeva numerički mali c. Za η=1/4 potpisani kvadrat daje točno
    W_smooth−(ν/4)D_s = −(ν/4)||a−(κ/ν)b||₂² + (κ²/(4ν))B_s.
Oštrije uz stvarni predznak i Cauchy/Young:
    W_smooth−(ν/4)D_s ≤ (κ²/(4ν)) B_s c_+², c_+=max(c,0).
Podijeli postojeći D na (3/4)D+(1/4)D_s+(1/4)(D−D_s), primijeni Nash na 3/4 D_rad i zadrži ostatke. Slijedi
    (3/8)V′+(a*/2)Z²+(3ν/4)Z^(1/3)D_geo+(ν/4)Z^(1/3)(D−D_s)
       ≤ f+(κ²/(4ν)) Z^(1/3) B_s c_+².
Za N dovršenih disjunktnih prvih rekordnih udvostručenja definiraj C_N=Σ∫Z^(1/3)B_s c_+², I_N=Σ∫Z^(1/3)(D−D_s), G_N kao ranije i J_N=(3/8)Σ(V^-−V^+) uključujući završni skok. Isti rekordni most (P_N nenegativni penal na završnim usponima) daje
    (κ²/(4ν)) C_N−(3ν/4)G_N−(ν/4)I_N−J_N
      ≥ (a*/(2Cβ))[N log 2+P_N−2E(s)/(ν²ℓ0)]_+ +(3/8)[V(t_N+)−V(s+)]−∫f.
Dakle za hipotetski konačni H¹ slom liminf neto lijeve strane/N mora biti ≥a*log2/(2Cβ). Konačan C_N kao N→∞ dovoljan je za nastavak, kao i strogo manji liminf neto/N. C_N nije dokazan integrabilan; niti činjenica da je |c|≤1 dokazuje regularnost. Ovo je novi dovoljno jak oblik ISTE P0 obveze, ne nezavisan aksiom ili ekvivalencija svih kriterija. D_geo i I_N djelomično opisuju iste geometrijske gubitke, ali ovdje različite točno razdijeljene udjele D, ne neovisno zbrojene pune gubitke. Dimenzije D_s=L_length/T², B_s=L_length^5/T⁴, W=L_length³/T³; κ² B_s/ν ima jedinice W. E′ kontrolira ∫Y, ne C_N.

**STVARNO IZVRŠENO lokalno, bez DNS.** Reprodukcija `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/shared_shear_audit.py`, git blob 3f6d426638efb289e735ed2cb89093b19f44a88a, lokalni SHA256 d67f2acf076d48405a5f640c944885724fc8b4558e0c726ed7eb0f1a8ff1a565; izlaz JSON SHA256 89f51f4ddcbac4a6291c7c8161f31953b9655ebf8b10ef4ca8914ba27a0d9697 (JSON lokalno, nije učitan). Seed 20261216, 500 racionalnih konfiguracija × šest egzaktnih provjera projekcije, svih 3000 prošlo. Periodički statički audit T³, 25/33/49³ (neparne mreže bez Nyquist ravnine), 2 analitička solenoidalna polja (polinom i dva sintetička lokalizirana curla), 3 kvantilna praga, K=1.5,M=2, ν=.015, 18 panela, ne 18 neovisnih DNS putanja. Max aps. defekt W projekcije 8.8092e−20, B_s−2||sqrt(σ)N||² 1.3878e−17, potpuni kvadrat 2.0655e−17. Min Young margin na oba predznaka (algebarska kontrola −Q) +3.6769e−7, min diskretni ||∇Q||²−D_s +1.0833e−4, min zasebni chain-rule D−||∇Q||² +2.2626e−5. Uzorci |c| od .00887819 do .06243079; D_s/D od .25517 do .44261 (dijagnostika, ne univerzalni udio). Na top10% N49 polinom c=−.04136660, W=−5.28505217e−5, D_s/D=.31532256; dva curla c=+.02361821, W=+1.10076349e−5, D_s/D=.44260369. N25/33/49 polinom c=−.04200187/−.04176996/−.04136660; dva curla +.02391393/+.02368118/+.02361821. Svi integrali su prostorne sredine T³. Max relativna razlika diskretne spektralne ||∇Q||² i zasebne chain-rule kvadrature .133234 zbog odrezanog nebandlimitiranog Q; ne tvrdi se konvergirana geometrijska disipacija ili intervalni certifikat. Nema novih RAW08 prozora, stvarnog vremenskog C_N, reaudita EXIT/FT31 ni punog PDF-a. Sljedeći korak: na postojećim punim vremenskim arhivima mjeriti c,B_s,D_s,D,D_geo i C_N na istim rekordnim blokovima, oba predznaka i kvadraturu; ne proglašavati mali c s dva statička polja univerzalnim zakonom. Global R³ OPEN.


## 16.12.2026 — Dinamika normirane koherencije i usmjerenog naprezanja

GLOBAL SYNTHESIS/P0, nastavlja zajednički posmični kanal 62557c1, uz neovisni statički scaling audit b9bb366 i prostorni RECORD-BLOCK49 audit ddcb4c719180b5f886d12f7550e223062c17a444. Run 49777187164 stvarno 3/3 glavnih jobova SUCCESS; 96 job 153350979147, 2105 koraka, tau_end=12, novi rezultati već zapisani u CORE-RECORD-BLOCK49-SPATIAL96-AUDIT.md, ne brojiti dvaput. Sirova proizvodnja p8 raste iako neto B8 postaje negativniji; stoga ne pretpostaviti monotoni pad c ili njegove amplitude. Nema novog dispatcha.

**EGZAKTNO — dinamička algebra i domene deriviranja.** Na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, u intervalu fiksnog rekordnog praga L>0, N=P div(u⊗u), u_t=νΔu−N, S_t=νΔS−sym∇N. Tlak uključen, jer N=(u·∇)u+∇π. Radi deriviranja vremenski pomičnih rezova zamijeni oštri ulaz glatkim H_K=θ(|ξ|/K), θ C∞, monotona od 0 na r≤1 do 1 na r≥2; v=(1−H_K)u, w=H_K u. Prethodna apsorpcija niskih ulaza ostaje valjana s promijenjenim konstantama: v potpora≤2K, |1−θ|²+|θ|²≤1, w L² kontrakcija, ista egzaktna kompozicija u=v+w. Za izlaz koristi σ=θ(|ξ|/M)², glatki prijelaz u istom prstenu M..2M. Dovoljni rekordni kriterij se ponovno izvodi s tim filtrima; ne tvrdi se identičnost c starog i novog filtra. K=K0(1+Y/Yref)^(1/30), M=M0(1+Y/Yref)^(1/6), K′/K=Y′/[30(Yref+Y)], M′/M=Y′/[6(Yref+Y)]. Ne derivirati oštri pomični rez kao glatki L² operator. Fiksni oštri ulaz dopušten je na intervalu gdje je zamrznut.

Neka Λ=|D| (u Fourierovom zapisu množenje s |ξ|), C=C_n iz prethodne leme, L_M operator s Fourierovim simbolom |ξ|θ(|ξ|/M) C_n, po potrebi s dodatnim fiksnim gornjim rezom |ξ|≤R. Piši Q=F_L(S)=qU, ψ=κ|S|, q=g(ψ), U=S/|S|. Za sirovi odrez g=(ψ−L)+, F_L je Lipschitz; time chain rule a.e. daje, uz proširenje nula u neaktivnom području,
    DF_L(S)[H]=κ[g′(ψ)(U:H)U+(g(ψ)/ψ)(H−(U:H)U)].
Ako je g sirovi odrez, Q_t je L², ali njegova prostorna derivacija može sadržavati singularnost na pokretnoj razini. Zato je sljedeća L² derivacija za sirovi Q rigorozna s fiksnim konačnim gornjim izlaznim rezom R, odnosno za puni izlaz s dovoljno glatkim g_δ (u kodu C², komadni polinom δ(6z³−8z⁴+3z⁵), z=(ψ−L)/δ∈(0,1), nula ispod L, sirovi odrez iznad L+δ). Uz glatke opadajuće podatke Q_δ→Q u H¹ za fiksno t, pa a_δ,c_δ,p_δ konvergiraju pri nenultim nazivnicima, ali konvergencija derivacija ili vremenskog integrala nije dokazana. U sirovoj neograničenoj varijanti ne zanemarivati rubni distribucijski član. Na promjeni L između rekordnih blokova ne pretpostaviti kontinuitet c, p, a ili b; zadrži originalni J_N.

Definiraj T=w⊗w, a=L_M Q, b=L_M T (u Fourierovu prostoru), A=||a||₂>0, B=||b||₂>0, e=a/A, f=b/B, c=Re<e,f>. Koristi realni dio kompleksnog skalarnog produkta u svakoj formuli. Iz pune NS, s r_K=−H_K N+dot H_K u,
    Q_t=DF_L(S)[νΔS−sym∇N],
    w_t=νΔw+r_K,
    T_t−νΔT=r_K⊗w+w⊗r_K−2ν Σ_k ∂k w⊗∂k w,
    a_t=L_M Q_t+dot L_M Q, b_t=L_M T_t+dot L_M T.
Za glatki Q, dodatno Q_t−νΔQ=−DF_L(S)[sym∇N]−νΣ_k D²F_L(S)[∂k S,∂k S]. Za sirovi i ograničeni izlaz koristi izravni Q_t i F_a=a_t+νΛ²a, bez formalnog zanemarivanja Hessiana odrezivanja. Neka F_b=b_t+νΛ²b. Sada EGZAKTNO
    c′ = Re<f−ce,a_t>/A + Re<e−cf,b_t>/B
       = C_heat + Re<f−ce,F_a>/A + Re<e−cf,F_b>/B,
    C_heat=−ν[2 Re<Λ e,Λ f>−c(||Λ e||²+||Λ f||²)].
Λ djeluje po fizičkoj frekvenciji, ne derivira po ξ. Izvori se linearno dijele na nelinearni s punim tlakom, dodatnu viskoznu chain/product korekciju i pomične filtre. Nisu zasebne fizičke disipacije. |c′−C_heat|≤sqrt(1−c²)(||F_a||/A+||F_b||/B); ne slijedi dovoljan znak. Čak i sama zajednička toplina nema univerzalni znak: za apstraktna dva ortogonalna moda s Λ²=diag(1,4), a(0)=(1,1), b(0)=(1,−1), pod čistom difuzijom c(t)=tanh(3νt) raste, iako obje norme padaju; obrat b mijenja znak. Ovo je algebarski primjer toplinskog kanala, ne konstrukcija kompatibilnih Q,T jedne NS putanje. Stvarna dodatna viskozna korekcija nije automatski jednaka C_heat. U jedinicama R³ A=L_length^(1/2)/T, B=L_length^(5/2)/T², c bezdimenzijski, c′ T^−1.

**EGZAKTNO — korisnija meta od samog c.** Definiraj h=Re<e,b>=B c (ako A>0), tada h_+²=B_s c_+²; na A=0 definiraj h=0 za ledger, ali ne tvrdi deriviranje kroz degeneraciju. Na B=0 formula za h′ još vrijedi ako A>0. Bez dijeljenja s B:
    h′=Re<e,b_t>+Re<b−h e,a_t>/A
       =−ν[2 Re<Λ e,Λ b>−h||Λ e||²]+Re<e,F_b>+Re<b−h e,F_a>/A.
Za fiksne rekordne intervale i Z>0, d/dt[Z^(1/3) h_+²]=Z′ h_+²/(3 Z^(2/3))+2 Z^(1/3) h_+ h′, uz Z′ iz pune postojeće bilance. Ovo je stvarni integrand dovoljnog P0 kriterija za sirovi neograničeni kanal; za g_δ ili konačni R to je odgovarajući dijagnostički integrand, ne dokazana uniformna kontrola sirovog kriterija. h nije tlak p. Ostaje dokazati integrabilnost ∫Z^(1/3)h_+² ili dovoljno mali neto rekordni prirast s G_N,I_N,J_N. Čak i statički mali c ne daje ovu kontrolu (b9bb366). c′ nije autonomna skalarna ODE; izvori su puni NS operator i polja. Global R³ OPEN.

**STVARNO IZVRŠENA lokalna statička kontrola** — `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/coherence_clock_audit.py`, git blob eb8d5179f0b0395eaa3002555ca3cc9a9d1601a0, SHA256 0e57e220830e2460d137ce05861f1f7f9b8cace37581241f415d3cc599654584. JSON SHA256 4f4dc228f003f005a12a2b2d8a01d906f8e9d598bbaed216c134fe2a9aedd10b (lokalno, JSON nije učitan). Prvi izvršeni audit izračunao panele ali nije serijalizirao np.int64; ispravljen samo JSON encoder i ponovno izvršen. T³ side 2π, 25/33³ neparne mreže, ν=.015, dva prethodna polinoma (poly, dva lokalizirana curla), oba predznaka u, dva praga oko 90./75. percentila, 32 panela (4 početna polja s predznakom na dvije mreže, ne 32 neovisne putanje). K=1.5, M=2 na snapshotu, Yref fiksiran na početni Y svakog testa, egzaktni Y′ iz punog projiciranog RHS. Raw_bounded: R=7.5, fiksni L i točan odrez na čvorovima izvan praga. Smooth_full: δ=.025 max ψ, svi prikazani modovi. Razlika c′ prema neovisnoj centralnoj razlici u±s u_t, K±s K′, M±s M′, za s=2e−5/1e−5/5e−6: 4.95951e−8/1.23998e−8/3.10658e−9; h′ pogreške 3.70841e−12/9.58599e−13/4.66160e−13. Max defekt C_heat 2.35923e−16, cijeli split 1.33227e−15, derivacija B_s c_+²=h_+² 3.15520e−20, pressure Hessian vs Leray 7.99361e−14. To je provjera trenutnog tangenta, ne evolucija ni R³ intervalni error bound. Svih 16 pozitivnih c panela ima c′>0 i h′>0; svih 16 ima C_heat>0 ali ukupni viskozni c′<0 (uključujući chain/product korekciju). c′ raspon svih 32: .218095..2.058252, |c|≤.06511139. N33 raw_bounded, frac=.10, −poly: c=.045724881, C_NL=1.430806764, C_visc=−.007696079, C_filter=.002945491, c′=1.426056177; h=.00011118808, h′=.00346678164. −curls: c=.006715399, C_NL=.261771993, C_visc=−.003357798, C_filter=.000676330, c′=.259090525; h=.00017364733, h′=.00664151320. Svi integrali prostorne sredine T³. Ne extrapolirati predznak preko vremenskog intervala; ne tvrditi konvergenciju R, δ ili prostorne kvadrature odrezanog Q iz provjere centralne razlike. Nema novih RAW08 prozora, novog DNS-a, formalnog NHC ili EXIT/FT31 reaudita, niti binarnog PDF nasljednika. Prioritet: iz stvarnih postojećih vremenskih arhiva kontrolirati h_+² i trajanje pozitivnog rada, odvojiti geometrijsku chain/product korekciju i promjene praga, pokušati dobiti potrebnu kumulativnu ogradu bez novih neovisnih kampanja.


## 16.12.2026 — Viskozni sat usmjerenog naprezanja i cijena obnove izvora

GLOBAL SYNTHESIS/P0, nastavlja d857b19 i zajednički posmični kanal, ne nova neovisna grana ni nova GitHub kampanja. Provjeren HEAD d857b19d74000203b71c88b90675de424f841814, otvoreni PR433 i komentari 7770178974,7770345901,7770426099 (drugi postojeći dovoljni kriteriji; ne izjednačavati). RECORD-BLOCK49 49777187164 već 3/3 success i audit ddcb4c7, ne ponavlja se. Pregledani noviji završeni runovi 49797718649,49796563901 po metapodacima, ne ponovno auditirani njihovi rezultati. Ovdje ciljana analitička i lokalna vremenska provjera postojećeg c/h kriterija, ne skupa duplicirana DNS.

**EGZAKTNO — potpisani prigušeni kanal.** Zadrži definicije d857b19 na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, fiksni L unutar svakog rekordnog bloka, glatki ulazni i izlazni rez, a,b i F_a=a_t+νΛ²a, F_b=b_t+νΛ²b. Za sirovi odrez Q koristi fiksni konačni gornji izlazni rez ili dokazanu regularnost; alternativno glatki q_delta iz prethodne leme. Pri A=||a||>0, e=a/A, h=Re<e,b>, r=b−he, Re<e,r>=0, μ=||Λ e||²≥M². Iz prethodnog točnog h′ i r-razlaganja slijedi
    h′+d h=J, d=νμ,
    J=J_b+J_a+J_heat,
    J_b=Re<e,F_b>,
    J_a=Re<r,F_a>/A,
    J_heat=−2ν Re<r,(Λ²−μ)e>.
J_b je promjena stresnog izvora NAKON oduzimanja zajedničkog toplinskog dijela (uključuje product/filtre), J_a je promjena smjera primatelja, J_heat razlika frekvencijskog toplinskog slabljenja; nisu tri fizikalne energije. Ako σ_e=||(Λ²−μ)e|| postoji, |J_heat|≤2ν||r||σ_e. Jednofrekvencijski kanal ima σ_e=0. Ne slijedi mali J iz malog c. Ovo nije autonomna skalarna jednadžba. Duhamel: h(t)=exp(−τ)h(s)+∫_s^t exp(−∫_r^t d) J(r)dr, τ=∫_s^t d. Na pozitivnom intervalu gdje J≤(1−η)d h, η∈(0,1], h(t)≤h(s)e^(−ητ); ako h(t)≥H>0, τ≤η^−1 log(h(s)/H). Ako J=0, vrijedi η=1; ne tvrdi se da takvi intervali moraju nastupiti. Donji sat ∫νM²dt na konačnom vremenu je konačan iz ∫Y≤E(s)/ν, pa njegova sama egzistencija ne isključuje slom.

**EGZAKTNO — zajednički faktor s P0 dozom.** M=M0(1+Y/Yref)^(1/6), Z=||q||₂²≤Y/27 (vrijedi i za q_delta≤q jer 6z²−8z³+3z⁴ raste od 0 do 1). Stoga Z^(1/3)≤C_* d, C_*=(Yref/27)^(1/3)/(ν M0²). Za h_+=max(h,0), J_+=max(J,0), J_−=max(−J,0), chain rule i točan kvadrat daju a.e.
    (h_+²)′ + d h_+² + (J_+−d h_+)²/d + 2 h_+ J_− = J_+²/d.
Tako
    ∫_s^t Z^(1/3) h_+² ≤ C_*[h_+²(s)−h_+²(t)+∫_s^t J_+²/d].
Jednakost kvadratnog ledgera vrijedi i na h≤0. Prilikom zbrajanja disjunktnih rekordnih blokova dodaj stvarne pozitivne skokove [h_+²(t_j+)−h_+²(t_j−)]_+; nisu nužno negativni (normiranje a), nisu raniji J_N od V niti fizikalna disipacija. Ako A=0 između intervala, ne dijeli, ne zanemari novu aktivaciju; može se koristiti sljedeća regularizacija. Na glatkim/ograničenim kanalima uniformna ograda zbroja izvora i pozitivnih skokova dovoljan je uvjet za konačnu P0 dozu. Za sirovi neograničeni P0 trebaju uniformnost i opravdani limesi, ne samo svaki fiksni rez. Nijedna nova apriorna konačnost izvora nije dokazana.

**EGZAKTNO — uklanjanje degeneracije A=0.** Za ε>0 s jedinicama A, Aε=sqrt(A²+ε²), eε=a/Aε, hε=Re<eε,b>, rε=b−hε eε (nije općenito okomit), L_M=Λ²−M² ovdje samo pomaknuti spektralni kvadrat, ne raniji posmični operator. Iz derivacije Aε:
    dε=ν M²(2−||eε||²)≥νM²,
    Jε=Re<eε,F_b>+Re<rε,F_a>/Aε−2ν Re<L_M eε,b>+ν Re<eε,L_M eε>hε,
    hε′+dε hε=Jε.
Ne zahtijeva A>0 ili B>0. Isti kvadratni ledger i C_* vrijede za hε,dε,Jε. Na A=0 hε=0; nema umjetnog reseta zbog nultog nazivnika. Sirovi cilj definiraj h=0 na A=0. Na svakom glatkom prefiksu pointwise konvergencija Q_delta→Q u H¹, R→∞, zatim ε→0 (može i diagonalna sekvenca uz odgovarajući redoslijed; na A=0 uzmi ε limes nakon limesa Q,R) daje cilj Fatouom ako postoji jedna uniformna ograda izvora i skokova, po svim potrebnim parametrima i broju blokova. Ne pretpostavlja se uniformna derivacija, ni regularizacijski limes iz jedne numeričke ε vrijednosti. Global R³ OPEN.

**EGZAKTNO — nužna cijena brzog ponovnog napajanja.** Na jednom intervalu (bez skoka praga), iz Duhamelova identiteta u satu τ i Cauchy, s j=J/d:
    ∫_s^t J_+²/d ≥ 2[h(t)−exp(−τ)h(s)]_+²/(1−exp(−2τ)).
Ako h(s)≤ρH, h(t)≥H, 0≤ρ<1,H>0, to daje
    ∫ J_+²/d ≥ 2H²(1−ρ exp(−τ))²/(1−exp(−2τ)) ≥ 2H²(1−ρ²),
jer (1−ρ q)²−(1−ρ²)(1−q²)=(q−ρ)². Za τ↓0 potrebna akcija raste kao H²(1−ρ)²/τ. Ovo je donja cijena u AKCIJI IZVORA, ne u E(s)−E(t), i zato sama ne daje nesumabilni fizički trošak. Zbrajaj samo disjunktne intervale i ne računaj skok praga kao stvarnu obnovu. Jedinice h=L_length^(5/2)/T², d=T^−1, J=h/T, ∫J²/d=h², C_* = L_length T^(1/3), P0 doza L_length^6/T^(11/3). Cilj: kontrolirati potpisani J po punom operatoru na istoj putanji, s viskozno-geometrijskim odbitcima i obnovama; prethodna scaling prepreka b9bb366 ostaje.

**STVARNO IZVRŠENA kratka lokalna vremenska provjera.** Reprodukcija `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/coherence_lifetime_audit.py` git blob 6ae748d1d4584e4daefb0fb586e23aee4e25baee, SHA256 60a0cc8e86779eb6dfc07bcf7333b4786b58bb0269d4741b240cb125b7144670; JSON SHA256 91f25732d91c64356d1ba999a9f9fd286aebf0028da021b1a0277660bf0d55ec lokalno, nije učitan. Izvršeni dealiased Fourier-Galerkin RK4, puni Lerayev nelinearni operator u zadržanim modovima na T³ side 2π, 17³ dt=.01, 25³ dt=.01/.005, T=.08, ν=.015, isto prethodno −poly analitičko početno polje. Nije tri različite geometrije. Fiksni L=.30738407051, glatki delta=.01110232291, Yref=1.35895 (sredina T³, zajednički pragovi iz početnog 25³ polja), gornji izlaz R=5.5, ε=1e−5 u regularizaciji, glatki K,M početno 1.5,2. Nema rekordnog skoka; ovo je kontrolni interval, ne kampanja RECORD-BLOCK49 niti R³ test. Prvi pokušaj streaming exec nije pokrenut; prvi lokalni run zaustavio se na JSON serijalizaciji np.int64; ispravljen encoder, zatim reproducibilno završeno, uključujući stvarni integralni kvadrat i Duhamelov replay. Ukupno 35 uzorkovanih čvorova uključujući početke, ne neovisni testovi. Maks aps. defekt h′+dh−J=5.20417e−18, regularizirani 3.46945e−18; max Z^(1/3)/(C_*d)=.0295966, regularizirani .144651. 35/35 h>0 i J>dh, niti jedan uzorkovan underfeed; ne dokazuje kontinuirani predznak ili dulje trajanje.
| n, dt | h početak | h kraj | ∫J_+²/d | Duhamel donja | τ |
|---|---:|---:|---:|---:|---:|
|17,.01|.00012438982|.00047536867|5.50556406e−6|5.48520757e−6|.02336450|
|25,.01|.00012427295|.00047410600|5.46955410e−6|5.45056723e−6|.02336044|
|25,.005|.00012427295|.00047410600|5.46928412e−6|5.45057039e−6|.02336043|
Na zadnjem: h×3.81504, E=.211975→.21035009673 (−.766554%), Y/Y0=.99331563, c=.05110589→.14565080. J/(dh) na krajevima 108.65846→35.76090. Integral potpisanih J_b=.00033465815, J_a=.00001938660, J_heat=.00000263355; prvi čini 93.83% ukupnog potpisanog integrala, ne sam nelinearni/kinetički rad. ∫Z^(1/3)h_+²=5.13584797e−10, teorijska gornja C_* ograda 4.07806099e−5 (vrlo labava). Izvorna akcija 1.00343335 puta endpoint donje; diskretni kvadratni integralni rezidual −4.86244e−11, max 3 konfiguracije 1.99240e−10. h endpoint residual 3.59419e−9 vs 1.41887e−8 na 25³ dt=.01; energija 1.50987e−9 vs 6.03972e−9; oba su trapezno uzorkovanje, ne intervalni error bound. Razlika akcije 17/25 pri dt=.01 oko .66%, dt promjena na 25 oko .005%; nema pune prostorne/R,delta,ε konvergencije ni testa trajanja rekorda. Sve navedene brojke su prostorne sredine T³, ne R³ fizički integrali. Nema novog GitHub dispatcha, novog RAW08 prozora, NHC/EXIT/FT31 certifikata niti binarnog PDF nasljednika. Sljedeće u istom P0: iz potpunih dostupnih vremenskih polja razdvojiti J_b na puni potpisani nelinearni, product-viskozni i filtarski dio te J_a na geometrijsku obnovu, kontrolirati njihove akcije i skokove bez miješanja s fizičkim E ledgerom. Ograda izvora ostaje otvorena.


## 16.12.2026 — CHECKPOINT37 — stvarni disjunktni energetski prijenos i radijalna rezerva

GLOBAL SYNTHESIS/P0, nastavlja RAW08 i prethodni h-lifetime, bez nove kampanje. Baza 1d045736442233a09a68c67d2a0b13129d078df0. Usporedba s već postojećim SIGNED-GAP63 §1 i SIGNED-RICCATI64: formula 19/8 i kvadratna rezerva nisu nove leme; ovdje je neovisni archive replay OŠTROG donora i izravno povezivanje tog istog viskoznog ledgera sa stvarnim ΔE. Nije preimenovanje H_K ili S_K, niti dokaz bibliografske novosti. PR433 ostaje otvoren (9a2d6a5), pročitan novi komentar 7771311038 o lokalnoj Gaussovoj masi i preostalom signed high-output gateu; nije neovisna potvrda.

**EGZAKTNO — veza s jednim stvarnim energetskim budžetom.** Na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, fiksni K, N=−Π[(u·∇)u], U=1_{|ξ|≥K/2}, W=clip((|ξ|²−K²)/(3K²),0,1), ρ=1/16, B=⟨u,Uu⟩/2, Z=F_W−ρB, V=W−ρU, J_V=⟨Vu,N⟩. Na B>0 uvedi energijsku vjerojatnosnu mjeru μ=U|û|²/(2B), x=|ξ|²/K², q=EμW, R=Eμ[ρ(1−x)_++(1−ρ)(x−4)_+]. Zadržava se identitet GAP63:
    νD_V=νK²[(19/8)Z+6Z²/B+6B Varμ(W)+2BR].
    Pρ=J_V−νK²[(45/32)Z+6Z²/B+6B Varμ(W)+2BR].
Drugi zapis zadržava ORIGINALNI RAW08 d0=31/32; ne mijenja definiciju Pρ, jer 19/8−31/32=45/32. Egzaktno i za negativni Z, ali ukupni D_V≥0 slijedi samo na Z≥0. Dokaz: x(W−ρ)=(1+3W)(W−ρ)+ρ(1−x)_++(1−ρ)(x−4)_+ na nosaču U; usrednjiti, q−ρ=Z/B. Na B=0 svi ponderirani kvadrati i radovi su nula. Isti fizički integrali kao GAP63, energije L⁵/t², snage L⁵/t³. Nije dopušteno još jednom oduzeti variance, shelf ili kvadrat u Pρ.

Budući da V≤(1−ρ)U≤1−ρ, na svakom pozitivnom izletu:
    0≤νD_V≤(1−ρ)νD_B≤(1−ρ)(−E′).
Za disjunktne vremenske prozore I_j na proizvoljnim fiksnim skalama K_j unutar kojih je Z_j≥0, stoga
    Σ_j ∫_{I_j} νK_j²[(19/8)Z_j+6Z_j²/B_j+6B_j Var_j+2B_jR_j]dt ≤ (15/16) E(0).
Za DOVRŠENE pozitivne izlete s Z_j(s_j)=Z_j(t_j)=0, ∫J_{V_j}=∫νD_{V_j}, pa i zbroj tih potpisanih obnova ima isti konačni fizički budžet. Za završetak s pozitivnim Z postoji dodatni endpoint ΔZ, ne smije se odbaciti. Pozitivni dio J_V nije isto što i njegov potpisani integral. Ne zbrajati preklopljene prozore ili ugniježđene repove kao neovisnu disipaciju. Ako q≥ρ+δ, slijedi ∫νD_V≥νK²[(19/8)δ+6δ²]∫B. To je trošak održavanja pozitivnog viška, ne bolja ograda ukupne disipacije od postojećeg izravnog D_B/B. Na kritičnom repu B~ν²/K i viskoznom vremenu ~1/(νK²) cijena je reda ν²/K, geometrijski sumabilna: nije traženi harmonijski trošak rekordnih Y. Nužan je još mehanizam koji povezuje ponovne pozitivne izlete s nesumabilnim rekordnim cijenama ili kontrolira puni signed visoki izvor. Ovaj budžet ne daje uniformnu kontrolu ∫J_+²/d iz prethodnog h-kanala.

**EGZAKTNO — zajednički prijenos, bez dvostrukog računanja.** Za disjunktne solenoidalne blokove u_i, T_ij=−⟨u_i,(u·∇)u_j⟩, T_ij=−T_ji zbog div u=0 i bez rubnog rada; E_i′=Σ_j T_ij−νY_i. Za konstantnu težinu g_i po bloku, J_g=Σ_{i<j}(g_i−g_j)T_ij. Za puni radijalni ponder V vrijedi J_V=−(1/2)⟨u,[V,u·∇]u⟩ (realno, skew-adjoint u·∇), bez deriviranja sqrt(W). Ne zamjenjivati kontinuirani W konstantom po 4 gruba pojasa. Pressure projection cancels in work against divergence-free receiver; pressure in local physical balances remains. Pozitivan međupojasni rad je preraspodjela, nije nova energija.

**STVARNO IZVRŠEN archive replay.** 8 punih spremljenih Fourierovih polja iste Taylor–Green putanje (96 i 128, indeks 0/164/238/288, ν=.015, Re960; T³ prostorne sredine, ne fizički R³). Izvor 96 artifact 16982212996 run 49753901034 SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739, unutarnji NPZ a44e16547e3a86e34878cc180cf9fc264c1d11c910420dbfe36642a8f06aa6ab; 128 artifact 16995626801 run 49744630872 SHA256 79a70a20691c0f8238bfbcfc9732e346b31fac05c891dbb7565ac5ffa53fa1b9, NPZ c0d581c3756da668e712dbccbaebc39757cf9497baecca185db93d3b20f00ebe. Oba ZIP stvarno preuzeta, SHA i CRC provjereni. Ne ponavlja se stari Qdot audit istih checkpointova. Izveden novi transfer ledger na 4 pojasa [0,4),[4,8),[8,16),[16,∞), puna advektivna donorska suma i zasebni konzervativni stres-divergencija na izvornim mrežama, radovi na solenoidalnim primateljima. Max |T+Tᵀ| i |row sum−J_i| oba 5.68434e−14; max relativna razlika neprojiciranog advektivnog/konzervativnog operatora na numerički aktivnoj potpori 5.15767e−15 (support cutoff 1e−28 relativne modalne energije, ne puna norma repa). Max relativni div 3.188e−17. Nema novog vremenskog solvera, neovisne geometrije ili dokazive alias/prostorne konvergencije. Prvi pokušaj streaming exec nije pokrenut. Prva numerička verzija krivo koristila q umjesto ρ u J_F−ρJ_B dijelu C, što je dalo 6 lažnih kršenja Pρ≤C; pronađen i ispravljen prema RAW08 §2, ponovno izvršen cijeli replay. Konačno 24 cut-snapshot panela, 6 Z>0 (0 kršenja Pρ≤C uz aps. toleranciju 1e−11), 4 B=0 i 14 B>0,Z≤0, max radijalni identity defect 1.42109e−14. Nisu 24 neovisna testa, S_K nije izmjeren. Ni jedan od 18 susjednih uzorkovanih cut-intervala nema opažene endpointove q≤1/16→q≥1/4; svih 18 unutarnjih vremenskih prozora neprovjereno, kontinuumski broj kršenja nepoznat, nema punog geometrijskog transition action testa.

| N | ΔE između prvog/zadnjeg polja | q8 zadnje | q16 zadnje | q32 zadnje | Pρ(K8) zadnje | Pρ(K16) zadnje |
|---:|---:|---:|---:|---:|---:|---:|
|96|7.48017065|.14118557|.08672904|.01283563|50.34123065|11.40940534|
|128|7.45154358|.13347104|.07454514|.03033289|43.95339113|7.89891970|
E0=77.99177197 obje mreže; 128 endpoint E=70.54022838 (−9.55427%). Na 128 zadnjem polju pojasne zalihe E_i=40.97444554/20.19715927/7.47640879/1.89221478; J_i=−200.94723629/+48.42139156/+85.89841338/+66.62743135, νY_i=7.91189178/19.64297167/26.18552079/35.91777373. Visoki rep i dalje prima neto energiju iz donora i disipira, ukupna energija opada. Na 128 K8 zadnjem J_V=82.72369993, kvadrat .85777670, variance 13.83486777, shelf 21.24493983, ostatak linearni (45/32)νK²Z, Pρ=43.95339113. Shelf je znatan viskozni kredit, ne samostalni sink. Prostorna osjetljivost Pρ K8/K16 i q32 ostaje velika, ne proglašavati konvergenciju ili univerzalno slabljenje. ΔE je stvarna razlika endpoint energija, ne rekonstruirani integral međupojasne pozitivne/povratne energije; kontinuirani integrali T_ij, S_K i vektorski Duhamel ostaju neizmjereni iz ovog rijetkog arhiva. Nema dvostrukog brojanja 96/128 kao različitih fizičkih slučajeva.

Reprodukcija `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/checkpoint_energy_transfer_audit.py` git blob dca8c205fe0e5c2202d92c95d92c072caf048cda, SHA256 fe0f19552e3affa2354d483dab4ae0d88952dbb374d54670edd395e4cbf2a516; lokalni JSON SHA256 5dea77b5e3789b491328b3d0d8d3fed17532805704d12563a4bc5fa91c3af465. Pokrenuti s oba ZIP-a gore (numpy/scipy). JSON lokalno, nije učitan. Ponovni pregled stvarnog tree: 220 workflow datoteka, latest 15 runova, rulesets prazni, PR433 otvoren. Run 49796563901: 45 iteracija, 1341 ukupno, 0 novih admitted cases, 14 scoped native SAT i 31 UNSAT, 5 material events, proof_chain 6 entailed/1 unknown/1 refuted, registered_nhc_certificate=false, universal UNKNOWN; 49797718649 success conditional norm envelopes, ne R³ dokaz. Nema zasebno potvrđenog pokretanja MATH1–6/MATH-GUARD/NHC/GENESIS/NEMESIS ovim replayem, novog dispatcha ni neovisnog native certifikata. Izvorni 2.6 prisutan u tree, nije promijenjen; stari EXIT2.03/2.22 puni certifikati nisu u ovom ciklusu pronađeni/provjereni; nije napravljen novi potpuni PDF nasljednik jer nije verificiran aktualni binarni roditelj. Djelomičan ciljani audit, ne tvrdi se pregled svih 220 workflowa ili svih razgovora. GLOBAL R³ OPEN. Prioritet ostaje već postojeći P0: iz potpunih vremenskih polja kontrolirati signed source na rekordnim blokovima, ne još jedna varijanta praga. Bez nepotrebnog ponavljanja kampanja.


## 16.12.2026 — Centrirani radijalni sink i harmonijski rekordni most

GLOBAL SYNTHESIS/P0, ručni nastavak 0c41a3299d3b60ed11283402c358055c7f91f58e; bez nove kampanje ili novog energetskog računa. Provjereni posljednji commit o RAW08/GAP63 i postojeći HARMONIC-COST07, uključujući ranije kritične repove i skalirne prepreke. Cilj je povezati upravo radijalnu rezervu s punom enstrofijskom jednadžbom; ne tvrdi se bibliografska novost.

**EGZAKTNO — centrirani multiplikator bez uvjeta Z>0.** Na glatkom dovoljno opadajućem neforsiranom R³ prefiksu, E=||u||²/2, Y=||∇u||², X=||Δu||². Zadrži U=1_{|ξ|≥K/2}, W=clip((x−1)/3,0,1), x=|ξ|²/K², ρ=1/16, V=W−ρU, Z=∫V|û|²/2, D_V=∫|ξ|²V|û|². Neka x0=1+3ρ=19/16. Definiraj D^o_K=D_V−2x0 K²Z. Na nosaču U (x≥1/4) vrijedi

    (x−x0)(W−ρ)=3(W−ρ)²+ρ(1−x)_++(1−ρ)(x−4)_+.

Na x≥4 lijeva je strana ≥(1−ρ)(1−x0/4)x=cρ x, cρ=675/1024. Na x≥x0 gornja je ograda (1−ρ)x. Na 1/4≤x≤x0, ((x0−x)/x)(ρ−W)≤ρ(4x0−1)=15/64≤1−ρ. Množenje s K²U|û|² i integriranje daje

    cρ Y_{≥2K} ≤ D^o_K ≤ (15/16)Y_{≥K/2} ≤ (15/16)Y.

Ovo vrijedi i na negativnim viškovima Z, uključujući B=0. Iz GAP63 D^o_K=K²[6Z²/B+6B Var_mu(W)+2BR] s degeneracijom B=0 jednako nula; Z′+2x0νK²Z=J_V−νD^o_K za fiksni K, ne mijenja RAW08 originalni d0=31/32. Stoga za disjunktne vremenske prozore s jednim odabranim K_j po prozoru, Σ_j ν∫ D^o_{K_j}≤(15/16)Σ_j ΔE_j≤(15/16)E(0). To je točno ponderirani poddio postojećeg sinka, ne dodatna kinetička disipacija uz νY. Ograda ne zahtijeva pozitivne izlete, niti kontrolira apsolutnu vrijednost izvora J_V.

**EGZAKTNO — puna NS enstrofijska ograda preko istog sinka.** Podijeli S=sym∇u=A+B (u ovom paragrafu B je tenzor, ne energija repa), s ortogonalnim oštrim ulazima |ξ|<2K i |ξ|≥2K. Za tracefree G=∇u, ∫det G=0 po Pioli i tr G³=3det G, pa s Ω=skew G, tr(SΩ²)=ω·Sω/4 slijedi Betchov ∫tr S³=−3/4∫ω·Sω. Zato Y′+2νX=−(8/3)∫tr S³. Cikličnost traga daje točni kubični split. Uz a=|A|_F,b=|B|_F, a²+3ab+3b²≤4(a²+b²). Stoga svi članovi s barem jednim niskim ulazom u apsolutnom iznosu nakon faktora 8/3 imaju gornju ogradu (16/3)||A||∞Y, jer ||A||₂²+||B||₂²=Y/2. U unitarnom Fourierovu zapisu, C_F=(2π)^(-3/2) sqrt(4π/3), Bernstein/Cauchy daje ||A||∞≤C_F(2K)^(3/2)sqrt(Y). Oštri rez koristi se samo u L² i za bandlimited niski dio.

Za visokog B vrijedi −(8/3)tr B³=−8det B≤4κ|B|³, κ²=2/27. Homogeni Sobolev (||f||₆≤C_S||∇f||₂) i interpolacija daju integral ≤a_S Y_h^(3/4) X_h^(3/4), Y_h=Y_{≥2K}, X_h=||Δu_h||², a_S=sqrt(2)κ C_S^(3/2). Young s točnim maksimumom po X_h≥0 daje ≤νX_h+27a_S^4 Y_h³/(256ν³)=νX_h+C_S^6 Y_h³/(432ν³). S X_h≤X i radijalnom donjom ogradom dobiva se

    Y′+νX ≤ C_0 K^(3/2)Y^(3/2) + C_2 ν^(-3)(D^o_K)^3,
    C_0=(16/3)2^(3/2) C_F, C_2=C_S^6/(432 cρ³).

Ovdje je tlak u punoj NS bilanci i Betchovoj redukciji, ne pretpostavlja se zanemarivim. Kubični high-only član nije omeđen samom konačnošću E. Dimenzije [D^o]=[Y]=L³/T², [K]=L^-1, obje desne strane L³/T³. Ograde ne prenijeti na prostorne sredine T³ kao R³ konstante.

**UVJETNI HARMONIJSKI KRITERIJ.** Neka Y0>0, Yn=2^nY0, t_n prva dosegnuta razina, I_n=[t_n,t_(n+1)], a [s_n,t_(n+1)] završni uspon od posljednjeg dodira Yn, gdje Yn≤Y≤2Yn. Fiksiraj K_n=K0 (Yn/Y0)^(1/3)(n+1)^(2/3) unutar bloka, K0>0. Fizička mjera dD=−dE=νYdt, ΔE_n=∫_{I_n}dD>0. Definiraj nenegativni udio
    p_n=(1/ΔE_n)∫_{I_n}(D^o_{K_n}/Y)^3 dD ≤(15/16)^3,
s nulom za degeneraciju Y=0. Podijeli prethodnu enstrofijsku ogradu s Y i integriraj samo na završnom usponu; pozitivne gornje ograde se mogu proširiti na cijeli I_n. Egzaktno ∫_ascent Y′/Y=log2, i

    log2 ≤ C_L(n+1) ΔE_n + C_H Yn ∫_{I_n}(D^o_{K_n}/Y)^3 dD,
    C_L=C_0 K0^(3/2)/(ν sqrt(Y0)), C_H=2 C_2/ν^4.
    ΔE_n ≥ log2 / [C_L(n+1)+C_H Yn p_n].

Za svaki neograničeni niz dosegnutih blokova čiji harmonijski zbroj Σ 1/(n+1) divergira i na kojem p_n≤A (n+1)/Yn (A fiksna s jedinicama Y), dobiva se nesumabilna fizička cijena; suprotno konačnom E. Ekvivalentno za ovaj dovoljni kriterij, ako svi rekordi postoje i Σ_n [C_L(n+1)+C_H Yn p_n]^-1 divergira, nema konačnog H¹ sloma. Dijeljenjem s (n+1) i zbrajanjem slijedi nužnost hipotetskog sloma

    Σ_n [Yn/(n+1)] ∫_{I_n}(D^o_{K_n}/Y)^3 dD = ∞.

Konačnost posljednje ponderirane sume dovoljan je uvjet nastavka. Točno je da Σ_n∫(D^o/Y)^3 dD≤(15/16)^3 E(0), ali iz te neponderirane konačnosti ne slijedi potrebna ponderirana konačnost. Primjer skalarne kompatibilnosti: p_n=p*>0 konstantan, ΔE_n=d*/Yn s dovoljno velikim d* zadovoljavaju donju ogradu i imaju konačan zbroj ΔE_n. Ovo nije NS rješenje niti kontraprimjer regularnosti; pokazuje točnu preostalu logičku rupu. Nema dokaza da stvarna NS putanja mora imati p_n≤A(n+1)/Yn, niti da visoki udio nužno pada. Upravo ta dinamička obveza zamjenjuje pokušaj zaključivanja nesumabilnosti samo iz prethodnog radijalnog budžeta. P0 ostaje OPEN. Nije nova istraživačka grana.

**STVARNO IZVRŠENO, archive-only.** `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/radial_record_bridge_audit.py` git blob f46685a7306be7180f18a3d562b2f89bb6dca23f; SHA256 f45ebbbebe7cbcc3ea811b8e9e7240569a63b65837a57b3a4497d634671fabd3, JSON SHA256 72c7f448b6b1f429c2c97a5c93111a9937c496c38ccfe58a211b0bb5b8a2f590 (lokalno). Fraction test na 2000 točnih racionalnih x=a/4, obje univerzalne nejednakosti na njihovim domenama i identitet; broj 6000 u JSON je tri planirane provjere po x, treća se primjenjuje samo za x≥4. Sve primjenjive prošle. Ponovno korišteni 8 TG Fourier checkpointova 96/128 iz artefakata 16982212996 i 16995626801, stvarni ZIP i NPZ SHA odgovaraju prethodnom 0c41a32, CRC provjeren; neovisno preračunat samo novi centrirani multiplikator, bez nove evolucije. 24 panela fiksnih K=8,16,32, prostorne sredine T³. Max defekt D^o vs D_V−2x0K²Z 4.547473508864641e−13, vs nenegativni rastav 1.7763568394002505e−15, min donja/gornja margina 0/489.05633748177945 (nula uz prazne repove). Nema uzorkovanih prekoračenja novih točkastih ograda. Na 128 K8: D^o/Y na četiri stanja .00646323,.128383895,.299720633,.400828939, Y_h/Y 0,.089882844,.278001956,.400607982. Završni D^o/Y za K8/16/32 na 96 .408580201/.174404439/.030352459, na 128 .400828939/.187820794/.041416855. Udio raste na ovom rijetkom uzorku, ne univerzalno slabi. Nema mjerenja p_n pri promjenjivim rekordnim rezovima na kontinuiranim intervalima, nema R³ Sobolevljeva testa, temporalne ili prostorne konvergencije ni dokaza kriterija. Prethodnih 18 RAW08 unutarnjih prozora i dalje neprovjereno. Run 49777187164 već success 3/3, PR433 i dalje otvoren; nema novih dupliciranih DNS, NHC/EXIT/FT31 certifikata ili binarnog PDF-a. Sljedeće: iz postojeće vremenske arhive ili ciljane postojeće record-kampanje provjeriti p_n na punim blokovima i potpisani high-only kubični izvor; iz pune dinamike tražiti ogradu ponderirane sume, ne novu statičku varijantu.


## 16.12.2026 — Energetska zaliha visokog repa i kvadratna bilanca aktivacije

GLOBAL SYNTHESIS/P0, nastavlja 3eb261e i 1a8bb4e; paralelni 20a2d2e957a63e3e170fb1e4240473da946f9f4d pročitan, njegov spectral-escape/signed-clock rezultat očuvan. Bez nove kampanje ili tvrdnje o bibliografskoj novosti. Cilj: kontrolirati kada visoki kubični izvor može nadjačati dio pune viskoznosti i povezati aktivno trajanje s istom stvarnom energetskom bilance.

**EGZAKTNO — energetski prag.** Na glatkom opadajućem neforsiranom R³ prefiksu, za fiksni rez m=2K označi w=P_{≥m}u, E_h=||w||²/2, Y_h=||∇w||², X_h=||Δw||²; H=−8∫det(sym∇w), a_S=√2 κ C_S^(3/2), κ²=2/27, kao u centriranoj lemi. Fourier Cauchy daje Y_h²≤2E_h X_h. Budući H≤a_S Y_h^(3/4) X_h^(3/4) i X≥X_h, za nenulte repove H_+/X≤a_S (2E_hY_h)^(1/4). Prazan rep ima H=0. Stoga 2E_hY_h≤ν⁴/a_S⁴ implicira H≤νX. Radi se o polovici pune viskoznosti u enstrofijskoj bilanci, ne kinetičkoj proizvodnji. Oštrija potpisana verzija iz 1a8bb4e: θ=H_+/(a_S Y_h^(3/4)X_h^(3/4)), f=X_h/X, H_+/X≤a_S θ f (2E_hY_h)^(1/4). Ne tvrdi se da je velika zaliha dovoljna za aktivaciju.

**EGZAKTNO — optimizirani majorant.** Za E_hY_h>0 uvedi R=ν⁴/(2a_S⁴ E_hY_h) i x=ν⁴ X/(a_S⁴ Y_h³)≥R. Tada
    (H−νX)_+ ≤ (a_S⁴/ν³)Y_h³ G(R),
    G(R)=max_{x≥R}(x^(3/4)−x)_+
        =27/256 za R≤81/256,
        =R^(3/4)−R za 81/256<R<1,
        =0 za R≥1.
Za degeneraciju repa desna strana se definira nulom. Maksimum slijedi derivacijom, ili x=t⁴ i maksimiziranjem t³−t⁴ na t≥R^(1/4). Ako se koristi θ,f, zamijeni a_S s a_eff=a_S θ f^(3/4) i R s ν⁴/(2 a_eff⁴ f E_hY_h); nulti θ,f znači nultu aktivaciju. Ovo je dodatni dovoljan majorant, ne ekvivalencija s aktivacijom. Dimenzije R,G bezdimenzijske, 2E_hY_h L⁸/T⁴, H L³/T³.

**EGZAKTNO — veći dopušteni rez za niski dio.** U postojećem točnom kubičnom splitu Y′+2νX=L_m+H, |L_m|≤(16/3)||S_{<m}||∞Y. Fourier Cauchy s momentom ∫_{|ξ|<m}|ξ|² daje ||S_{<m}||∞≤C_{F,1} m^(5/2) sqrt(2E0), C_{F,1}=(2π)^(-3/2)sqrt(4π/5). Koristi normu Frobenius i simetrizacija je kontrakcija. Zadrži i raniju Bernstein ogradu m^(3/2)sqrt(Y), može se uzeti minimum. Na punom prvom record bloku I_n=[t_n,t_(n+1)], Y_n=2^n Y0, uzmi m_n=m0 [(n+1)Y_n/Y0]^(2/5), fiksni m0>0. Na završnom usponu J_n=[s_n,t_(n+1)] vrijedi Y_n≤Y≤2Y_n. Piši dD=νYdt, ΔE_n=∫_{I_n}dD i C_L′=(16/3)C_{F,1}m0^(5/2)sqrt(2E0)/(νY0). Tada
    log2 ≤ C_L′(n+1)ΔE_n + (2a_S⁴/ν⁴)Y_n∫_{J_n}(Y_h/Y)³ G(R)dD.
Slijedi ista uvjetna harmonijska cijena na blokovima gdje je sup_{J_n} E_h≤ν⁴/(4a_S⁴Y_n), ili ako odgovarajući ponderirani aktivni član ima konačan zbroj. Rez raste kao 2^(2n/5), nasuprot starom 2^(n/3), ali potpisani H nije monoton u rezu i ne tvrdi se da je ova verzija bezuvjetno bolja od svih ranijih kriterija. Može se zadržati stari rez s njegovim konstantama. Bez vremenskog deriviranja reza.

**EGZAKTNO — veza s potpisanim stvarnim napajanjem i fizičkim budžetom.** Na J_n za taj fiksni rez vrijedi E_h′=Φ_h−νY_h, Φ_h=−⟨w,Π div(u⊗u)⟩=−∫ ∇P_{<m}u:(u⊗u). Tlak se poništava protiv solenoidalnog primatelja, ne u lokalnoj dinamici. Zaliha je početna E_h(s_n) plus puni potpisani integral Φ_h−νY_h; ako niti jedan takav parcijalni integral ne povisi zalihu iznad praga, H ne može biti aktivan. Definiraj
    Q_n=E_h(s_n)²−E_h(t_(n+1))²+2∫_{J_n}E_h Φ_h dt
        =2ν∫_{J_n}E_hY_h dt≥0.
Budući E_h≤E0, Y_h≤Y i J_n su disjunktni, ΣQ_n≤2E0². Na aktivnom skupu A_n={H>νX} nužno 2E_hY_h>ν⁴/a_S⁴, pa |A_n|≤a_S⁴ Q_n/ν⁵. Iz G≤27/256 i Y≤2Y_n:
    ∫_{J_n}(H−νX)_+/Y dt ≤ (27/64)(a_S⁸/ν⁸)Y_n² Q_n.
Dakle
    log2 ≤ C_L′(n+1)ΔE_n + (27/64)(a_S⁸/ν⁸)Y_n² Q_n.
Konačnost Σ[Y_n²/(n+1)]Q_n dovoljna je za nastavak. No ΣQ_n≤2E0² ne daje potrebnu ponderiranu konačnost. Q_n je kvadratna zaliha/ponderirani fizički sink, nije dodatna energija uz ΔE. Na hipotetskom slomu paralelni 20a2d2e za stari rez pokazuje da Y_h/Y i X_h/X moraju biti blizu jedan u harmonijskom smislu; zato nije opravdano očekivati da će samo ti udjeli dati kontradikciju bez analize potpisane proizvodnje. Čak i skaliranje uλ=λu(λx,λ²t) zadržava E_hY_h u limitu kad m/λ→0 uz Eλ→0; konačna energija ne jamči trenutni mali produkt. Skalarna mogućnost ΔE_n~1/Y_n, Q_n~1/Y_n² ima oba konačna neponderirana zbroja, ali ponderirani Q zbroj divergira. Ovo nije NS rješenje, samo pokazuje preostalu logičku rupu. OTVORENO: univerzalna vremenska kontrola potpisanog H ili ponderiranog Q/aktivne doze na istoj proizvoljnoj R³ putanji. Global R³ OPEN.

**STVARNO izvršena provjera, ne DNS.** `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/tail_reserve_gate_audit.py` blob b8216e284be4df966e15127ad14e97a3e17d1ebf, lokalni SHA256 27684cfbf51a54df8b4e6d0929432dcc08a772838ff1517ac376516b9ab6f92e; JSON SHA256 984254eb209086a2d97082501d42a0dafc592d3de3c18103aa7c0d3fad07fdb7 (JSON lokalno). 5000 racionalnih parova r,t uz t≥r, 10000 Fraction assertions za polinomni maksimum G, sve prošle. Iz arhiva 16982212996 i 16995626801 ponovno pročitan ZIP, CRC, SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739 / 79a70a20691c0f8238bfbcfc9732e346b31fac05c891dbb7565ac5ffa53fa1b9, NPZ hash odgovara 0c41a32. 8 spremljenih TG stanja 96/128, m=8,16,32; 24 panela, 6 praznih na početku. Fizički integrali T³ (množitelj (2π)^3), bez korištenja R³ Soboljevljeve konstante. Nova izravna FFT evaluacija visokog simetričnog gradijenta i potpisanog H=−8∫det S_h; max Cauchy ratio Y_h²/(2E_h X_h)=.9827792411 na nepraznim panelima, max relativni 2||S_h||²−Y_h defekt 5.45581e−16. Aktivna dva panela na završnim stanjima m=8: H/(νX)=1.15527654 (96), 1.11091365 (128); to su stanja nakon trećeg rekordnog bloka, ne opovrgavanje prethodnog 1a8bb4e za prva tri bloka. Završni omjeri m=16: .20502915/.26706532, m=32: .000134685/.004819969. Produkt 2E_hY_h/ν⁴ na 128 završno za m8/16/32: 9.42852e16/1.10137e16/6.10448e14; velik produkt i mali stvarni H mogu koegzistirati. Ne evaluira se R³ prag na periodičkim poljima. Originalna kvadratura: numerički aktivna kubična potpora (rel. modal cutoff 1e−28) max indeks 31/42 na 96/128, 3*max<N, ali to nije certifikat potpunog repa; nema nove prostorne konvergencije ni vremenskog certifikata Q_n. 18 prethodnih RAW08 unutarnjih prozora ostaje neprovjereno. Nema novog dispatcha, NHC/EXIT/FT31 certifikata, ni punog PDF nasljednika. Sljedeća P0 obveza: stvarni signed surplus H−2νX u palinstrofijskom satu i obnova E_h na istim rekordnim putanjama, bez nove neovisne grane.

## 16.12.2026 — P0_MIXED_BAND_RECORD_CLOCK: potpuna miješana bilanca i pomak spektralnog težišta

GLOBAL SYNTHESIS/P0, nastavlja 20a2d2e (spectral escape), 51ced5a (rezerva), 979bbf6 (centrirana varijanca) i paralelni 9f7b745 (internal-cascade donor moment). Usporedba s PR433 komentarom 7773324712: njegov prag rezerve/varijance nije novost ovog odjeljka. Ovdje je novi korak izravna ograda miješanog rada u enstrofiji, signed log-sat visokog repa uz rubni donor i nezavisno preračunavanje četiri nelinearna rada iz arhivskih polja. Nema bibliografske tvrdnje o novosti, novog DNS-a ili neovisne grane.

**EGZAKTNO.** Glatki dovoljno opadajući neforsirani R³ NS prefiks, ν>0. Fiksni M=2K unutar bloka, v=P_{<M}u, w=P_{≥M}u, A=-Δ, e=||w||₂²=2E_h, Y_l=||∇v||₂², Y_h=||∇w||₂², X_h=||Aw||₂². Uređeni par ij označava prvi faktor advector (l=v,h=w); N_ij=(u_i·∇)u_j. Definiraj F_ij=-<w,N_ij>, G_ij=-2<Aw,N_ij>, H=G_hh, G=G_ll+G_lh+G_hl. Egzaktno F_lh=F_hh=0 zbog div v=div w=0 i odsutnosti rubnog rada; F_ll=-<P_{M≤|ξ|<2M}w,N_ll> zbog Fourierove potpore. F_hl=-∫w_i w_j ∂_j v_i pa |F_hl|≤e||∇v||∞. Pritisak se poništava protiv solenoidalnih primatelja w,Aw, nije izostavljen iz lokalnih jednadžbi. Y_h'=H+G−2νX_h, E_h'=F_ll+F_hl−νY_h. U repu bez mase ne dijeliti; G,H,F tada nula u energetskim bilancama. H nije rad kinetičke energije, može biti pozitivan uz F_hh=0.

**EGZAKTNO — miješana enstrofija.** Označi C_F=(2π)^(-3/2)sqrt(4π/3), unitarni Fourier. Cauchy daje ||∇v||∞≤C_F M^(3/2)sqrt(Y_l), ||v||∞≤sqrt(3)C_F M^(1/2)sqrt(Y_l), ||∇²v||∞≤C_F M^(5/2)sqrt(Y_l). Uz ||∇²v||₂≤M sqrt(Y_l), ||w||₂≤sqrt(Y_h)/M i integraciju po dijelovima:
    |G_ll|≤2sqrt(Y_h)sqrt(Y_l)(||∇v||∞+M||v||∞);
    |G_lh|≤2||∇v||∞Y_h  (transport v·∇∇w nema neto rada);
    |G_hl|≤2Y_h(||∇v||∞+||∇²v||∞/M).
Dakle
    |G|≤2 C_F M^(3/2)[(1+sqrt(3))Y_l sqrt(Y_h)+3 sqrt(Y_l)Y_h].
Sve norme tenzora Frobenius/Euclid, samo L² oštri projektor i Bernstein na niskom polju; nema pretpostavljene Lp omeđenosti oštrog kuglastog projektora. [G]=L³/T³. Ova ograda zadržava niski udio, nije tvrdnja o predznaku G.

**EGZAKTNO — signed sat frekvencije.** Ako e>0, μ=Y_h/e, V=X_h−Y_h²/e, vrijedi
    (log e)'=(F_ll+F_hl)/E_h−2νμ,
    (log Y_h)'=(H−2νX_h+G)/Y_h,
    (log μ)'=(H−2νV+G)/Y_h−(F_ll+F_hl)/E_h.
Za bilo koji fiksni rez i interval [a,b] s e>0, stoga
    log(μ(b)/μ(a))+∫F_ll/E_h dt−2ν∫μdt = log(Y_h(b)/Y_h(a))−∫F_hl/E_h dt.
Lijevo rubna obnova mase i pomak srednje kvadratne frekvencije, desno enstrofijski rast i rad miješanog istezanja. Oba predznaka F ostaju. Dimenzije μ=L^-2, V=L/T², svi log-integrali bezdimenzijski; ne poistovjetiti viskoznu dozu 2ν∫μdt s ΔE.

**UVJETNI nužni kriterij hipotetskog konačnog H¹ sloma — bez novog postulata.** Koristi 20a2d2e i isti K_n=K0 (Y_n/Y0)^(1/3)(n+1)^(2/3), M_n=2K_n, Y_n=2^nY0, I_n puni prvi rekordni blok i J_n=[s_n,t_(n+1)] završni uspon, Y_n≤Y≤2Y_n. q_n=sup_Jn Y_l/Y. Raniji dokaz daje Σ q_n/(n+1)<∞ uz konačnu E; izdvoji good blokove q_n≤1/2, komplement ima konačnu harmonijsku težinu. Na good blokovima Y_h≥Y/2>0 te
    |log(Y_h(b)/Y_h(a))−log2|≤−log(1−q_n)≤2q_n.
Iz prethodne miješane ograde |G|/Y_h≤C M_n^(3/2) sqrt(q_n Y). Uz dD=νYdt, ΔE_n=∫_In dD:
    ∫_Jn |G|/Y_h dt ≤ C' (n+1)sqrt(q_n) ΔE_n.
Ista vrsta ograde vrijedi za ∫|F_hl|/E_h, jer ≤2∫||∇v||∞. Zato su obje serije integrala ponderirane s 1/(n+1) konačne, bez pretpostavke monotonosti Y, i bez dvostrukog brojanja energetskih gubitaka. Definiraj B_n^h=∫_Jn (H−2νX_h)/Y_h dt i C_n^μ=log(μ(b)/μ(a))+∫_Jn F_ll/E_h dt−2ν∫_Jn μdt. Na good blokovima:
    Σ |B_n^h−log2|/(n+1)<∞,
    Σ |C_n^μ−log2|/(n+1)<∞.
Dakle na harmonijski gotovo svim rekordnim usponima hipotetskog sloma samointerakcija visokog repa mora održavati potpisani višak NAD VLASTITOM viskoznošću, dok rubni donor F_ll i pomak težišta ispunjavaju drugi signed sat. Ovo ne ograničava sam F_ll/E_h: može biti velik pri malom e. Ako je njegov potpisani integral mali, μ mora rasti kroz taj uspon najmanje za faktor blizu 2, dodatno uz 2ν∫μ. μ se povećava i pri samoj promjeni naviše fiksnog reza na istom polju, ali nije dopušteno teleskopirati samo završne uspone preskačući međuvremena. Bez dokazive temporalne ograde za signed B_n^h ili C_n^μ nema nesumabilnog troška. Široka skalarna transportna kontrola iz 9f7b745 ostaje kompatibilna s ovim računovodstvom; ne predstavlja NS rješenje.

**Kompozicija s prethodnom varijancom (EGZAKTNO, ne zasebna hipoteza).** Za σ=V/X_h, f=X_h/X, na nepraznom repu H_+/X≤f(eY_h)^(1/4)(1−σ)^(1/4) min(a_S,C_H σ^(3/4)), iz 51ced5a i 979bbf6. Na H>2νX nužno eY_h f^4(1−σ) min(a_S^4,C_H^4σ³)>(2ν)^4. Maksimum σ³(1−σ)=27/256 pri σ=3/4; mali i gotovo maksimalni σ mogu zatvoriti gate za zadanu konačnu rezervu, ali nema dokaza da se to nužno događa kroz rekorde. Za R³ L² neprazni rep ne može biti točno poduprt samo na sferi, σ>0; f≤1. Ovo je jači zajednički dovoljan gate, a ne univerzalna mala zaliha.

**STVARNO izvršeno — archive-only.** Oba ista ZIP-a 16982212996/16995626801 ponovno pročitana, CRC, SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739 i 79a70a20691c0f8238bfbcfc9732e346b31fac05c891dbb7565ac5ffa53fa1b9, NPZ hash a44e16547e3a86e34878cc180cf9fc264c1d11c910420dbfe36642a8f06aa6ab/c0d581c3756da668e712dbccbaebc39757cf9497baecca185db93d3b20f00ebe. Izravno preračunate četiri N_ij iz punih u_0/u_164/u_238/u_288, N96 i N128, fiksni M=8,16,32, 24 panela, 18 nepraznih. T³ fizički integrali u simulacijskim jedinicama, bez korištenja R³ konstanti. Nema nove evolucije. Max |F_lh|,|F_hh|=6.52779e−13; max |F_ll−F_edge|=3.63798e−12; H centrirani defekt 1.45519e−11, nezavisna usporedba s prethodnim determinantom rel. 2.33462e−15; varijanca iz centrirane fizičke kvadrature vs Fourier rel. 5.39697e−15 (aps. 1.34111e−7); oba točkasta log-reziduala ≤1.42109e−14. Na završnom N128: F_ll/(F_ll+F_hl)=.75158153/.84579072/.86485486 za M8/16/32, G/H=2.02654/9.61830/349.05599, F/(νY_h)=2.45600/1.85500/1.41217, σ=.665178/.392431/.104815. Na 18 aktivnih panela svih 18 F_ll>1e−10, F_hl 13 pozitivnih i 5 negativnih (tol 1e−10); nema univerzalnog predznaka. H/(2νX) na N128 završno .555457/.133533/.002410, na N96 .577638/.102515/.00006734; 0 opaženih H>2νX među ovim točkama, ali dva H>νX ranije opažena u 51ced5a (različit prag). Ovo nisu kontinuirani blokovi ni dokaz prostorne konvergencije; 18 RAW08 unutarnjih prozora ostaje neprovjereno. Nema novog mjerenja S_K ili punog q-prijelaza. Reprodukcija `evidence/HARMONIC-COST07/mixed_band_clock_audit.py` lokalni SHA256 f91037360bfde13c2a4d8da7c69fba4726dbad990c5737d2db881e0a00ebc464, JSON lokalni SHA256 ac3748b45844d8fbdbcf50184eeba25ad088be4dd88cfa002cef9bf54fa3d33d. Izvorni 2.6 u tree i Library pretraživanju, relevantni naslovni isječak potvrđuje paket kao dijagnostički podsustav; ne tvrdi se puna revizija binarnog PDF-a. EXIT63_PENDING provjeren, puni intervalni certifikati nisu pronađeni. RAW08 #416 i izvor, PR433 zadnji komentari, 220 workflow datoteka inventarizirano, 12 runova ciljano pregledano, RECORD-BLOCK49 i RECORD-WINDOW dovršeni, početni CHECKPOINT37 djelomično neuspješan s već dovršenim 96 recoveryjem. Nema novog dispatcha jer postojeći gusti scalar ledger ne sadrži potrebne sve adaptivne visoke momente, a ovaj audit koristi stvarna već spremljena polja; ne pokretati duplicirani solver bez dopune dijagnostike. Nema neovisnog native CORE/NHC certifikata ili novog binarnog PDF nasljednika. P0: iz istog record worker-a, ako se dopunjava, spremiti F_ll,F_hl,G,H,E_h,Y_h,X_h na istim fiksnim rekordnim rezovima i provjeriti oba signed sata uključujući padove; analitički tražiti ogradu jednog stvarno otvorenog signed sata, a ne ponovno dokazivati sam budžet E. Global R³ OPEN.



## 16.12.2026 — Dvostruko centriranje i fazno razlučivanje potpisanog unutarnjeg rada

GLOBAL SYNTHESIS/P0, nastavlja b1704342 i 979bbf6, očuvan paralelni 0cc5d6ed0b11b4408f32ae6685f24b46dae545aa (vector-bending signed geometry). Ponovno pročitani RAW-CURL-DEFECT30, RAW-MOMENT-GRAM31, RAW-GRAM-TRIAD33 i RAW-TERMINAL-HELICITY29. Gram projekcija, Vandermonde i helični koeficijenti već postoje; ovdje nova kompozicija s centriranom L∞ ogradom 979bbf6 i ciljano fazno razlučivanje istog rekordnog kriterija. Nema bibliografske tvrdnje o novosti.

**EGZAKTNO — zajednički radijalno-helični gate.** Na glatkom opadajućem neforsiranom R³ prefiksu, fiksni visokofrekvencijski rez unutar bloka, w=P_{≥M}u, C=curl, A=−Δ=C² na solenoidalnim poljima. M_j=<w,C^j w>, e=M0, Y_h=M2, X_h=M4. Za e>0, λ=M1/e, μ=Y_h/e, z=Cw−λw, Q=||z||²=Y_h−M1²/e. Za Q>0 definiraj β=(M3−λY_h)/Q, y=Aw−μw−βz, V2=||y||². Q≤Y_h, V2≤V_h=X_h−Y_h²/e; Gram31 daje det(M_{i+j})_{i,j=0..2}=e Q V2. H=2<Aw,w×Cw>=2<y,w×z>, jer w×z okomito na w,z točkasto. Za Q=0 ili V2=0 H=0. U R³ je ne-nulto L² polje s točnim jednim/dva diskretna signed curl eigenvalues nemoguće (potpora mjere nula), ali formula degeneracije korisna na T³. Uvedi η=H/[2||w||∞ sqrt(Q V2)] kada nazivnik >0, inače 0; |η|≤1. To je potpisana kombinirana prostorna i fazna usklađenost, NE samo faza jedne trijade. Iz 979bbf6, ||w||∞≤C (Y_h V_h)^(1/4), slijedi
    H_+ ≤ C_H (Y_h V_h)^(1/4) sqrt(Q V2) η_+, C_H=2C.
Za X_h,Y_h>0, σ=V_h/X_h, q=Q/Y_h, g=V2/X_h, f=X_h/X, stoga
    H_+ ≤ C_H Y_h^(3/4) X_h^(3/4) [σ^(1/4) sqrt(q g) η_+],
    a=σ q² g² η_+⁴ ≤ σ³.
Ovdje g≤σ≤1 i q≤1. Ako je nazivnik nula uzmi a=0. Zadrži minimum s već postojećim centriranim, Sobolev i bending majorantima; ne zbrajaju se sinkovi. Iz optimizacije x^(3/4)−2νx:
    (H−2νX)_+ ≤ (27 C_H⁴/(2048ν³)) Y_h³ f³ a 1_{H>2νX}.
Na J_n, Yn≤Y≤2Yn, dD=νYdt, postojeći signed clock 20a2d2e / 0cc5d6e implicira da je konačnost
    Σ [Yn/(n+1)] ∫_{J_n∩{H>2νX}} f³ σ q² g² η_+⁴ dD
dovoljan kriterij nastavka. Jedinice [Q]=[Y_h]=L³/T², [V2]=[V_h]=[X_h]=L/T², H=L³/T³; svi q,g,σ,η,f bezdimenzijski. Ovo je slabija dovoljna premisa od iste s σ³ umjesto a, ali ne univerzalno dokazana vremenska ograda. Postojeći P0 ostaje OPEN.

**EGZAKTNO — fazni sat trijade, bez prisilne fazne koherencije.** Za zatvorenu trijadu k1+k2+k3=0, x_i=s_i |k_i|, signed curl eigenvalues, fiksni helični gauge h_i, A_i amplituda. Gram-triad33 daje ciklični koeficijent Δ=(x2−x1)(x3−x1)(x3−x2) za test A=−Δ, te T=(h1·(h2×h3)) A1 A2 A3. H=2<Aw,N(w)> uključuje Δ Re T s faktorom svih permutacija i konjugata prema Gram33. Za izoliranu ± trijadnu početnu potporu na normaliziranom T³ točno H=4Δ Re T. Na R³ koristi kontinuirani integral i unitarni Fourierov faktor, a ne ovaj diskretni broj. Na fiksnom rezu stvarna A_i' = −ν|k_i|² A_i + n_i, gdje n_i jest helična komponenta P_{≥M}N(u) iz punog u, uključujući sve druge trijade i miješane donore. Za T (fiksni gauge) vrijedi
    T′+νΣ_i |k_i|² T=(h1·(h2×h3)) Σ_i n_i Π_{j≠i} A_j.
Vrijedi i kroz nultu amplitudu. Na nenultim amplitudama faza Φ=arg(A1 A2 A3) ima Φ′=Im Σ_i n_i/A_i: viskoznost izravno prigušuje amplitude, ali ne daje univerzalni negativni fazni drift. Na R³ primijeni na Fourierovim reprezentantima uz potrebnu točkastu regularnost; nema dijeljenja na nulama ni tvrdnje o autonomnoj jednoj trijadi. Ovaj izvod ne dokazuje da četvrtog reda nelinearni izvor ima potrebnu potpisanu integralnu ogradu.

**EGZAKTNA negativna kontrola faznog zaključka na R³.** Uzmi k1=(1,0,0), k2=(0,2,0), k3=(−1,−2,0), helicities (+,−,+). Oko šest centara ±k_i uzmi međusobno disjunktne dovoljno male Fourierove kugle. Odaberi glatke kompaktne nenegativne bumpove oko +k_i, lokalno glatke jedinične helične eigenvektore s gaugeom zajedničkog normala na centrima, i definiraj negativne kugle kompleksnom konjugacijom za realno polje. Množi treću pozitivnu kuglu s exp(iφ), njezin negativni par s exp(−iφ), ostale ne mijenjaj. Dobivena su Schwartz solenoidalna R³ polja. Sve kvadratne signed curl momente i cijelu radijalnu i heličnu energijsku raspodjelu čuva ista amplituda po frekvenciji. Za dovoljno mali polumjer jedine moguće zatvorene trijadne kombinacije centara su permutacije tri pozitivna ili tri negativna centra (konačan skup ostalih kombinacija ima pozitivan minimalni odmak od nule). Zato H(φ)=Re(exp(iφ) J) s fiksnim nenultim kompleksnim J, gdje su svi faktori permutacija, konjugata i Fourier normalizacije uključeni u J. Nenultost: za izabrane znakove signed vrijednosti 1,−2,√5 su različite, Δ≠0; T_unit=i |k1×k2|(x1+x2+x3)/(2√2|k1||k2||k3|)≠0 u centrima prema Gram33. Kontinuirano heličko jezgro na dovoljno malim kuglama zadržava nenulti potpis odgovarajuće kompleksne komponente, a integral produkta nenegativnih bumpova preko zatvorenih trijada je strogo pozitivan (bumpovi pozitivni oko centara). H stoga može biti nula, pozitivan ili negativan pri istoj raspodjeli. Zajedničko povećanje amplitude obje fazne kontrole množi H s kubom, X s kvadratom, pa na pozitivnom izboru može H>2νX, dok na negativnom ne može. To su različiti početni podaci stvarnih lokalnih glatkih NS rješenja, ne dinamika jedne putanje, ne NS slom i ne opovrgavanje mogućnosti povijesnog kriterija. Nema tvrdnje da svi spektralni uvjetni majoranti ne mogu vrijediti; momenti sami ne određuju potpis.

**STVARNO izvršena statička kontrola.** Reprodukcija `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/phase_audit.py` git blob afe289788471ce241dc38afc4a4123020933a86d, lokalni SHA256 aac67ef42fb35c8d4d2d7f205aa12a45290172773180e2eeb784b9fe7c494e46; JSON SHA256 43543c2968d6230e04a5735a10e46b3f017f0c023729e478f89d67802102d895 (lokalno). 17³/25³ T³ neparne mreže, ista šestmodna potpora gore, amplitudni moduli .6,.8,1.1, znakovi (+,+,+),(+,−,+),(+,+,−), φ=0,π/2,π,−π/2, 24 panela (12 konfiguracija × dvije mreže, ne DNS). Puni Fourier projicirani trenutni operator i tangent pri ν=.015, sve kvadratne produktne frekvencije razlučene, bez evolucije. Max |H−H_tri|=2.22045e−15, |H−2<y,w×z>|=8.88178e−16, aps. Gram determinant defekt 1.27898e−11, triad clock defekt 6.93889e−17 i phase clock defekt 1.23260e−32 (algebarska provjera iz istog trenutnog RHS, ne vremenski certifikat). Min uzorkovana margina 2 max_grid|w| sqrt(QV2)−|H|=.951122, ne certificirani R³ L∞ test. Na 25³ znakovi (+,−,+) u svim fazama e=4.42, E=2.21, Y=17.94, X=81.7, signed helicity=3.57128450555, V_h=8.88470588235, Q=15.05446311774, V2=8.27033977821. H približno 0,+6.48384769108,0,−6.48384769108, puna 2νX=2.451; prva i treća faza nula do numeričkog roundoffa. Svi integrali u prostornim sredinama T³, ne R³ fizički integrali. Nema novih DNS, RAW08 prozora, NHC/EXIT/FT31 certifikata, niti PDF nasljednika. Pri početku ciklusa NEMESIS OpenAI NS audit 01 run 49815176375 in_progress, prethodni RECORD-BLOCK49 i record-window success. Ne duplicirati aktivan posao. OTVORENO: na istoj proizvoljnoj R³ putanji kontrolirati vremenski integral stvarnog fazno-geometrijskog faktora ili neto signed clock, ne izvoditi monotonost iz amplitude. Global R³ OPEN.


## 16.12.2026 — P0_CLIPPED_NEWTON_CLOCK: superlevel lokalna zaliha i konačan budžet inverznog lifetimea

GLOBAL SYNTHESIS/P0, nastavlja 919ce04c (convex vorticity), a88b5e7 (screened energy), 7770e70 (weighted Gaussian nodes), e19811c (phase gate); stvarni parent 7770e702c0b554bc01405477992ca4392493975a. Ovo je kompozicija istog energetskog puta, ne nova kampanja. Prethodni screened form bound i scalar maksimum nisu novost; ovdje se uklanja izbor radijusa R, odsjeca energetski plaćeni niski amplitudni dio i izvodi konačan budžet trajanja ponderiran inverznom zalihom. Bez bibliografske tvrdnje o novosti.

**EGZAKTNO — Newtonova forma odrezane energije.** Glatki dovoljno opadajući neforsirani solenoidalni R³ NS prefiks, ν>0, E=||u||²/2, Y=||curl u||², E'=-νY. Koristi punu omega=curl u=a xi, Q=||omega||₄², Qref>0, q4=log(1+Q/Qref) i source-only adaptivni rez m(t) iz 919ce04c (ne diferencira se). w=P_{≥m(t)}u, A4h=∫a⁴ xi.S_h xi, D4=∫(3a²|grad a|²+a⁴|grad xi|²). V=|w_perp|²+(18/7)|w_parallel|²≤c_v|w|², c_v=18/7, U4=∫V a⁴, alpha=3∫a²|grad a|²/D4, theta=(A4h_+)²/(U4 D4) (nula kod degeneracije), 0≤alpha,theta≤1 iz prethodnog bending dokaza. Za bilo koji b≥0 u jedinici brzine² definiraj V_b=(V-b)_+, k_b=||G*V_b||∞, G(x)=1/(4π|x|). k_b je konačan na glatkom prefiksu iz V_b∈L¹∩L∞. Ako V_b nije identički nula, h=G*V_b>0, -Δh=V_b. Za kompaktni glatki test φ, testiraj tu jednadžbu s φ²/h; dovršetak kvadrata daje ∫V_b φ²/h≤∫|grad φ|². Budući h≤k_b, slijedi ∫V_b φ²≤k_b||grad φ||²; proširenje H¹ gustoćom, trivijalno za V_b=0. Nema potrebe za termom R^-2 niti za radijusom. Pri φ=a² i V≤b+V_b slijedi
    U4 ≤ b Q² + (4/3) alpha k_b D4.
Neka A=(4/3)alpha theta k_b, B=theta b, z=D4/Q² na Q>0. Iz A4h≤sqrt(theta U4 D4):
    (A4h-νD4)/Q² ≤ sqrt(A z²+B z)-ν z.
Ako A≤ν², supremum z≥0 je B/[2(ν+sqrt(ν²-A))] uključujući kritičnu jednakost: s d=sqrt(ν²-A), C=B/[2(ν+d)], (νz+C)²-(Az²+Bz)=(dz-C)². Stoga visoki dio q4' ≤ theta b/[ν+sqrt(ν²-A)]≤b/ν. Za A>ν² sam skalarni majorant je neograničen, ne tvrdi se neograničen stvarni rad. Iz izvornog Younga vrijedi q4'_h≤theta U4/(2ν Q²)≤b/(2ν)+L_b/(2ν), L_b=theta∫V_b a⁴/Q². Nulti Q se rješava kao u 919ce04c. Dimenzije k_b, A, ν²=L⁴/T², B,L_b=L²/T², z=L^-2, q4'=T^-1.

**UVJETNO — potpuni rekordni integral samo na aktivnom superkritičnom skupu.** Na cijelom I_n između prvih dosega Y_n=2^nY0 i Y_(n+1), uz sve padove, odaberi b(t)=c_* (n+1)Y(t), s proizvoljnim fiksnim c_*>0 jedinice L^-1. Ovaj odabir je samo trenutni test, bez b'. Odmah Σ_n 1/(n+1)∫_In b/ν dt≤c_* E0/ν². Niski source-only doprinos već je apsolutno sumabilan iz 919ce04c. Na hipotetskom konačnom H¹ slomu Abelov q4 rekordni saldo divergira. Iz gornjih boundova slijedi da na jedino relevantnom skupu C_n={t∈I_n: A>ν² i A4h>νD4} nužno
    Σ_n 1/(n+1) ∫_{C_n} L_b dt = ∞.
Na ostalim vremenima ili visoki source plaća originalna energija ili je stvarni signed surplus nepozitivan. Konačnost ove serije dovoljan je kriterij nastavka. Točno uklanja cijeli niski amplitudni dio i subkritične izlete; ne pretpostavlja smirivanje, nije opća ograda.

**EGZAKTNO — lifetime visokog fizičkog repa plaćen stvarnom disipacijom.** Definiraj g=(|w|-(1/2)sqrt(b/c_v))_+, M_g=||g||². Za s≥0, a0≥0,
    (s²-a0²)_+ ≤ (4/3)(s-a0/2)_+²
jer na s>a0 razlika puta 3 je (s-2a0)². Stoga V_b≤(4 c_v/3)g². Za g∈H¹(R³), integracija div((y-x)/|y-x|)=2/|y-x| protiv g² i Cauchy daju ∫g²/|y-x|≤||g||₂||grad g||₂ za svaki x (glatka aproksimacija, singularnost integrabilna). Posljedično
    k_b≤c_v/(3π)||g||₂||grad g||₂.
Na A>ν², nužno alpha theta ||g||₂||grad g||₂ > 7πν²/8. Budući ||grad g||²≤||grad w||²≤Y (chain rule, oštri cutoff samo L²), na disjunktnim C_n:
    Σ_n ∫_{C_n} dt/[(alpha theta)² M_g] ≤ 64 E0/(49π² ν⁵).
Ovo je stvaran konačan ponderirani vremenski budžet, ne dodatna disipacija niti konstanta životnog vijeka svake trijade. Na C_n nazivnici su strogo pozitivni. M_g ima jedinicu E, desna strana T³/L⁵. Definiraj dμ=dt/[(alpha theta)² M_g] na C_n. Preostala jedina obveza unutar ove formulacije je kontrola
    Σ_n ∫_{C_n} [(alpha theta)² M_g L_b/(n+1)] dμ.
Dokaz uniforme gornje ograde integranda, ili njegove μ-integrabilnosti, zaključio bi ovaj put. Konačnost μ sama ne daje tu ogradu. NS skaliranje u_λ=λu(λx,λ²t) na različitim glatkim podacima, fiksne referencije i rez m/λ→0, b~Y_λ~λ, daje M_g~λ^-1 i L_b~λ² kad je geometrijski faktor pozitivan, pa produkt može rasti kao λ. Raniji stvarni smooth adverse profil a88b5e7 ima A4>0 i dovoljnim fiksnim povećanjem amplitude može biti aktivan/superkritičan. Ovo je prepreka uniformnoj energy-only točkastoj ogradi preko različitih početnih podataka, ne kontraprimjer vremenskom kriteriju na istoj putanji ili regularnosti. R³ OPEN.

**STVARNO izvršeni audit i popravak kvadrature.** Dva autenticirana arhiva 16982212996/16995626801 ponovno preuzeta, ZIP SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739 / 79a70a20691c0f8238bfbcfc9732e346b31fac05c891dbb7565ac5ffa53fa1b9, NPZ a44e16547e3a86e34878cc180cf9fc264c1d11c910420dbfe36642a8f06aa6ab / c0d581c3756da668e712dbccbaebc39757cf9497baecca185db93d3b20f00ebe, CRC OK. 8 spremljenih TG stanja 96/128 (u_0,164,238,288), 24 source-only M=8/16/32 panela (18 nepraznih); fizički integrali T³, nu=.015. U 48 clipping panela koriste se dijagnostički b=c_v mean(|w|²) puta 1/4 (tj. dva faktora 1 i 4), NE adaptivni rekordni b(t); periodički screened resolvent R=.5, NE Newtonova R³ konstanta. 8724 Fraction provjere clippinga i skalarnog maksimuma prošle, radijalna Gaussian kontrola G*g² u centru .5, cap .5427009409187007. U originalnoj mreži min clipping i screened form margina 0 (prazni), 3 pozitivna A4h od 18 nepraznih, 5 od 48 screen gate>1 (ne kršenja identiteta). Bending identity original-grid relativni defekt max .0794921954: kvintična kvadratura ne smije se proglasiti strojno točnom. Zato je stvarno izvršena dodatna same-state padding provjera završnih 96→160 i 128→224 za 3 M, s direktnim A4h i neovisnim divergence-of-product integralom; max rel. 1.51132e-16, šest panela. Pad mijenja kvadraturu, ne evolucijsku mrežu; ne daje certifikat cijelog repa ili preostalih ranijih 18 panela. Na 128 završno M8/16/32 padded A4h 3.14427247333e11/-9.78285444297e10/-1.48231641870e11; na 96 1.61037684787e11/-1.24535936131e11/-7.84316233051e10. N96/N128 kvintična produkcija još osjetljiva na rezoluciju; ne tvrdi se konvergencija. N128 završno M8 original-grid theta=.0001335912023, udio ∫V_b a⁴/U4=.8129159/.4602908, screened gate=15.60193/9.94403; mala theta sama ne jamči apsorpciju. Sve vrijednosti u simulacijskim jedinicama, bez prijenosa R³ konstante na T³.
Reprodukcija `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/clipped_audit.py` blob 2d956fcb2af0e76d0bcc4e8e77051a7dcd601a2b SHA256 a496f117f0e78bcf3f330531b044610703603d9e96004e0f23b7dfc1bd8079b9; `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/pad_bending.py` blob fb1119aa69ee7ba2afa4d84094b4cd5b48dd7c27 SHA256 378aa32c988a78ea9511abb53fd8bc3b54a2a34ed51b3d900ee17b52a48c1182; lokalni rezultati SHA256 b55b98e3ce5aa8ab6c951c19459905eb68d064001b6750807c4b9e144c62056f i 06472d3e9dc06096b672c5b56fe5b92809eac4010cd36cfedf3d62c24144a2ae. Pokretanje python clipped_audit.py checkpoint96.zip checkpoint128.zip; python pad_bending.py checkpoint96.zip checkpoint128.zip.

**Stvarni energetски ledger (bez dvostrukog brojanja).** Na istih 8 stanja novi disjunktni rezovi [0,8),[8,16),[16,32),[32,∞), puni advektivni donor T_ij i viskozni sinkovi; max |T+T^T|=1.81899e-11, max |ΣJ|=8.64020e-12. Na 128 završno E_i=15173.62963/1854.52480/401.28763/68.07665, νY_i=6834.98976/6495.32402/5504.72899/3404.68245. Neto ulaz u [32,∞) =223.85833+262.49057+4321.64604=4807.99494, sink 3404.68245; nije integrirana obnovljena energija. 24 RAW08 cut-snapshot panela K8/16/32, 4 prazna B (ne dijeliti), završno 128 q=.13347104/.07454514/.03033289 i Pρ=10902.6481/1959.3287/-386.3637. Nema opaženog endpoint q≤1/16→q≥1/4 u 18 susjednih intervala; svih 18 unutarnjih prozora neprovjereno, kontinuumski broj kršenja i S_K nepoznati, ne tvrditi nula stvarnih kršenja ili novi puni lifetime integral. Nema vremena za valjanu punu kvadraturu između četiri spremljena stanja. Zadržava se raniji stvarni vremenski ledger i ne dodaju se ugniježđene doze.

**Operativni audit i globalni prioritet.** Prvih 15 Actions runova pregledano, NEMESIS audit 49815176375 job 153482414775 SUCCESS; stvarno preuzet artefakt 17007852101 ZIP SHA256 c73bb4dd7d26b8d35ea2e1b4bb37ceb3e5b58994534c583ecfdf2306ee287b8f, CRC i summary: 8/8 očekivanih rezultata (6 affine implikacija PROVED, 2 REFUTED, nisu PDE/Lean certifikati). PR433 otvoren, bez mergea; 49502512752 oba replay joba success, ponovno preuzeti 16861630328/16861370897, SHA256 07adf201c4092ea7ea82fb737f610bcf57e610179b3a1d29384f60355d46c95a / 1c381d3d3bf50be4bbbefb15e876c7fae7430f85c9c2bd63d2d8a11a07fec793, CRC OK. Drugi 72³ prijelaz ΔE=.011101231246144816, signed B' integral -.0692352425468317, pozitivni 2ν²W dio .0015178507750593176, endpoint rezidual 1.47082e-7, max točkasti B' defekt 1.11023e-16, projection max .00547272565 (60³ .01653959945). Ovo je ponovno čitanje sažetka, ne novo nezavisno računanje punih 161 polja. 220 workflow datoteka inventarizirano, relevantni RECORD-BLOCK49/RECORD-WINDOW success, RAW08 #416 i EXIT63_PENDING pregledani. 2.6 i plan 11.12 ponovno pronađeni u Library s relevantnim naslovnim isječcima, ne puna nova revizija binarnih PDF-ova; originalni EXIT certifikati 2.03/2.22, puni FT31-I i posljednji potpuni binarni PDF nasljednik nisu neovisno locirani/provjereni u ovom koraku. Ne duplicirati završene ili paralelne poslove; nema novog DNS-a, native CORE/NHC certifikata, rasporeda ili umjetne potpune PDF verzije. Sljedeća P0 obveza je kontrola integrabilnosti stvarnog superkritičnog koncentracijskog produkta prema konačnoj μ, ili jači potpisani povijesni gate na istoj putanji; ne proširivati popis novih neovisnih premisa. Global R³ OPEN.


## 16.12.2026 — RAW08/HARMONIC-COST07: stvarni prijelaz q uz nulti vanjski neto dotok u rep

GLOBAL SYNTHESIS/P0, parent 43961989402bf8b94df4bd8d9b9c4d3eee6bc9d8. Isti postojeći problem #416 i energetskog bankrota, bez nove kampanje ili nove dokazne premise. RAW-REVISION08 §3 već ima egzaktan posmik s konstantnim q, §5–6 ima uzorkovane konačne neprolaske S_K; ovdje je različit rezultat rigorozno postojanje pravog q:1/16→1/4 izleta i strogi neprolazak S_K na stvarnom glatkom NS rješenju, premda nema neto energetskog napajanja roditeljskog repa. Ne tvrdi se bibliografska novost.

**EGZAKTNO na T³ (ne na R³).** Koristi normalizirane prostorne sredine na bezdimenzijskoj kocki stranice 2π; svi parametri u simulacijskim jedinicama. Neforsirani puni nestlačivi 3D NS ima invarijantnu klasu u=(U(y,t),0,W(x,y,t)), U=A exp(−νt)sin y, W=Re(exp(iKx) f(y,t)), K=4, f(y,0)=1. Divergencija i divergencija konvektivnog ubrzanja su nula, tlak može biti prostorno konstantan. Egzaktno f_t=−iKA exp(−νt)sin y f+ν(f_yy−K²f). Ovo nije linearizacija općeg NS, nego točno zatvorena posebna 2.5D klasa s glatkim globalnim rješenjem. U s=At, ε=ν/A, jednadžba je f_s=−iK exp(−εs)sin y f+ε(f_yy−K²f). Odaberi A=150, ν=.015, ε=1/10000. Puni oštri roditeljski rep B=F_(K/2)=||f||²/4, budući da je posmik na |k|=1<K/2, a svi vertikalni modovi na |k|²=K²+j². RAW08 W_e na tom repu ima težinu m_j=min(1,j²/(3K²)); F=Σ m_j |fhat_j|²/4. Skalarni produkt ovdje je sredina po y. Potpisani donor J_B=0 TOČNO, jer je multiplikacija −iK U/A antisimetrična u realnom Hilbertovom produktu; B'=-νD_B≤0, B*=B(0)=1/4. To ne znači da posmik ne radi na redistribuciji unutar repa. q(0)=0. Početna ukupna energija 5625.25 (odabrani jaki posmik, nije mala energija).

**EGZAKTNO — dokaz pravog prijelaza i kršenja konačnog praga.** Uzmimo referencu f^0(y,s)=exp(−iKs sin y) s ||f^0||₂=1. Na s=3, z=Ks=12, Parseval i izravno diferenciranje daju u vjerojatnosnoj mjeri |fhat^0_j|²: E[j²]=z²/2=72, E[j⁴]=z²/2+3z⁴/8=7848. Za x=j², m_j≥x/(x+3K²). Cauchy daje E[x/(x+3K²)]≥(E x)²/(E x²+3K² E x)=72/157>4/9 (nule daju nulti član). Stoga ||sqrt(m) f^0||₂>2/3. Za d=f−f^0, primijeni L² kontrakciju punog viskoznog operatora (imaginarni posmik ne radi na normi) i integriraj rezidual reference. Iz 1−exp(−εs)≤εs, ||f^0_yy||₂≤Ks+K²s² i ||f^0||₂=1:
    ||d(s)||₂ ≤ ε [K s²+K²(s³/3+s)] ≤ 57/2500=δ, 0≤s≤3.
Vrijedi za stvarno beskonačnodimenzijsko periodičko rješenje, bez truncationa, uz standardnu glatku linearnu parabolnu evoluciju. Također ||f||₂≤1 i ||f||₂≥1−δ>0 na cijelom intervalu. Na kraju s=3,
    q≥(2/3−δ)²>.41456>1/4,
    B/B*≥(1−δ)²=.95491984.
Po kontinuitetu postoji prvi t_b s q=1/4 i posljednji prethodni t_a s q=1/16, pa je Z=F−ρB strogo pozitivan u unutrašnjosti tog intervala. Trajanje ≤3/A=.02<1/(νK²)=25/6. Egzaktni RAW08 Pρ=Z'+dνK²Z, d=31/32, i integrirajući faktor daju
    (1/B*)∫_[t_a,t_b] exp(−dνK²(t_b−t)) Pρ dt
        = Z(t_b)/B* = (1/4−1/16) B(t_b)/B* ≥ .17904747.
To je donja ograda samog S_K, ne procjena C_+ ili normalizacija s promjenjivim B. Strogo iznad zamrznutog praga .116333027216 (čak iznad racionalne gornje ograde .125, jer exp(−31/32)>1/3). Dokaz koristi egzaktne racionalne usporedbe. Za integer L≥1, periodičko NS skaliranje u_L(x,t)=L u(Lx,L²t), K_L=LK, daje isto q i S, ali različite početne podatke, viskoznost ista. Ovo opovrgava univerzalnu konačnoskalnu ogradu bez ovisnosti o početnom polju na T³; NE opovrgava limsup uvjet duž jedne fiksne R³ ili T³ putanje, ne daje singularnost, niti tvrdi da se ovakvi događaji mogu ulančati. Nije dopušteno prenijeti periodičku egzistenciju na fizičko R³ bez neovisnog lokalizacijskog dokaza. Za teoriju: konačan B i nulti J_B ne sprečavaju stvarnu kritičnu obnovu unutar B. Stvarni enstrofijski prijenos i povijest geometrije moraju se zadržati; ne koristiti nedokazano pravilo da svaki takav prijelaz zahtijeva pozitivan neto J_B.

**STVARNO izveden reproducibilni numerički audit** (dopuna, ne dokaz gornjeg rezultata). U istom egzaktnom razredu razvijeni realni Fourierovi koeficijenti c_j(s) s c_0(0)=1, c_j'=−(K/2)exp(−εs)(c_(j−1)−c_(j+1))−ε(K²+j²)c_j. DOP853, J=32/48 (65/97 y-modova), max ds=.025/.0125 odvojeni prostorni i vremenski refinement, rtol 2e−13, atol 2e−15; uzorkovanje 3001 čvor, root brentq, Simpson 2001 čvor na prijelazu. Nije opći 3D DNS, niti usmjereno intervalno rješavanje. Najfiniji rezultat t_a=.004082858833538242, t_b=.00817295147464391, B_a=.24947997521288104, B_b=.24877668571803713, F_a=.015592498450805067, F_b=.062194171429509296, q na t=.02=.7423404971041758. ΔE=.6907795497966377, stvarni sink posmika .6900762603017441 i B sink .0007032894948439473 (disjunktni, zbroj je ukupni sink; F sink .00012913744384303482 je ugniježđen, ne dodavati). Neto J_B integral 3.32e−19 (analitički 0), J_F pozitivni integral .046730810422547245, negativni uzorkovani integral 0 (ne kontinuumska tvrdnja). F porast .04660167297870423; memory .046645628572131954; donji S=.1865825142885279 (ne tvrditi globalni maksimum), trajanje u jedinicama τ=.0009816222338653604, K B_b/ν²=4422.696634987326. Najveći apsolutni energetski rezidual od tri konfiguracije 5.50671e−14, B 1.77441e−15, F 4.81115e−17, signed memory 6.24501e−17. Razlika krajnjeg q J32→48 2.22e−16 i dt prepolavljanje 6.66e−16; razlika S donje ograde dt oko 1.05e−15. Max rubna modalna masa na J48 ~9.41e−49; nije intervalni repni certifikat. Tri replay konfiguracije istog ulaza, ne tri neovisna fizička kršenja. Jedan kontinuumski dokazani konačnoskalni neprolazak dovoljnog praga u posebnoj periodičkoj klasi; 18 ranijih RAW08 unutarnjih prozora na TG96/128 još neprovjereno. Nema novih zaključaka za proizvoljne R³ putanje. Reprodukcija `research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/shear_transition.py` git blob a4706604c4584637aa456185f3386fafd56ccb9a, SHA256 7aa9307b1d9b97aa1e86fd2d93a477cbd2f9a4d96d6f4b8922bd451648200213; stvarni lokalni JSON SHA256 d75bd6879edbd729cc67a40bdc401f1a1a536f841741e51cc4a0bdfccb674008. Pokreni python shear_transition.py.

**Globalni audit.** Pregledan HEAD, prethodnih 8 commitova, 15 Actions runova, 220 workflow datoteka, stvarni NEMESIS exact-obligations job 153482414775 run 49815176375 SUCCESS i artefakt 17007852101 (metapodaci; prethodni parent ga je preuzeo i auditirao, ne novi neovisni native certifikat). PR433 otvoren, mergeability još null, oba replays 49502512752 success; ne spajati bez neovisnog audita aktualnog heada. Prethodni puni audit potpisanog B' ledgera očuvan; nije ponovljen isti skupi replay. Pročitani RAW08 #416, RAW-REVISION08, FT31-N, SHEAR-COHERENCE-SCALING-AUDIT, SCREENED-ENERGY i posljednji HARMONIC-COST07, EXIT63_PENDING. Library ponovno pronašla oba 2.6 dokumenta i njihove uvodne isječke (paket dijagnostički podsustav, ne nova sila); plan 11.12, primarni EXIT 2.03/2.22, puni FT31-I i kumulativni binarni PDF nisu ponovno dostupni/verificirani u ovom ciklusu. Nema novog GitHub dispatcha, jer je ovo egzaktan jeftin adversarijalni korak unutar postojeće obveze, i nema novog NHC/intervalnog PDE certifikata, novog rasporeda ili umjetnog PDF nasljednika. Ne mijenjati RAW08 zamrznuti prag retroaktivno. Prioritet: iz iste R³ putanje ograničiti ponavljanje stvarnih prijelaza kroz potpisani unutarnji rad i viskoznu cijenu, uključujući preraspodjelu bez J_B. Global R³ OPEN.
