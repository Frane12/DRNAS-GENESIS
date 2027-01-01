# FIZIKA FIRST — puna troosna kompresija istih materijalnih parova

Base `1c10b02071b0c7b07a6b874c6cb043dfce296f72`, poveznica na korisnikov PDF `DRNAS_Brzina_reorganizacije(1).pdf`, str. 10. Puna periodička neforsirana 3DNS, ν=10⁻⁴, K5 opt09. Egzaktni identiteti vrijede na glatkim prefiksima ℝ³; brojevi su periodički. ¾D₃ netaknuto, GLOBAL REGULARITY OPEN.

## Egzaktan troosni račun

Za dvije početno odvojene stvarne oznake, r=X_+−X_−, d=|r|>0, e=r/d, δu=u(X_+)−u(X_−), δa=Du(X_+)−Du(X_−), i srednju vrijednost duž ravne spojnice:

    β_i=e_i δu_i/d = Σ_j e_i Ā_ij e_j,
    β=Σ_i β_i=eᵀ S̄ e=d'/d,  e'= δu/d−βe,
    β_i'+2ββ_i=(δu_i/d)²+e_i δa_i/d,
    β'+β²=|e'|²−eᵀH̄e+ν eᵀΔS̄e.

Ako je glatko Galerkinovo rješenje i ρ=Du+∇p−νΔu, dodajemo zasebno e_i δρ_i/d. Križne komponente unutar Ā i H̄ računamo sve. U pojedinoj osi e_i(Āe)_i = e_i(S̄e)_i+e_i(Ω̄e)_i, a zbroj rotacijskih članova točno nula. Ne poistovjećujemo β_i s derivacijom logaritma pojedine koordinatne razlike; β_i se zbrajaju u samo jednu β i log d. Kompresija intervala = −∫β = log(d(a)/d(b)); kvadrat β i zakret u jednadžbi ubrzanja nisu dodatna kompresija. Osi e(t) su određene istim parom, ne nametnute. Ω̄ i |e'|² različite su veličine. Puni tlak je neeliminirani globalni Poissonov tlak, ne truncirani Hessian samo u zadržanim modovima.

Za svaku trigonometrijsku komponentu izračunan je egzaktan integral spojnice (u točnosti računanja):

    ∫_0^1 e^{ik·(X_-+θr)}dθ = exp(ik·(X_-+X_+)/2) sinc((k·r)/(2π)).

Isti izraz koristimo za Ā,H̄ i νΔĀ. H ima puni 2K spektar iz q=tr(A²) izračunat na >4K kvadraturi i nije rezan na K. Neovisno su izravno izračunate brzine i akceleracije na krajevima, tlak (egzaktne Fourierove faze cijelog spektra q), viskoznost i ostatak. Ovo eliminira kvadraturni gubitak na spojnici, ali ne i vremensku kvadraturu ni grešku numeričke integracije čestica. `advance.cpp` prati označenu česticu Fourierovo točno i ostale Six-point interpolacijom (ne mijenjamo njegovu shemu). Usporedba krajnjeg log omjera sa Simpsonovim integralom ostaje mjerilo vremenske/interpolacijske pogreške. Nema univerzalnog znaka tlaka, rotacije raspodjele ili pojedinih osi.

## Metodologija i odabir

4097 istih materijalnih oznaka (marker +4096 Sobol), iste početne koordinate za sve mreže. C,N definirani početnim mekim oznakama kao u CORE HANDOVER. Na 80³ samo do prvog spremljenog praga t=.275 (Z/Z0=2.10686) tražimo najkomprimiranije parove po pragovima početnog d≥.2,.4,.8,1.2, |f(a+)−f(a−)|≥.7 za f=C−N, strože C>.5 nasuprot N>.5, te ekspanzijski i unaprijed fiksirani udaljeni kontrolni par. Nakon toga fiksiramo točne ID-ove; nema reselekcije za drugi interval. 80³, 80³ dt/2,CFL/2, 112³. U posebnoj gustoj kontroli od .225 (hash-verificirani stvarni checkpoint 80³ dt/2) do .325 reintegriramo lokalni prozor s dt=.00125, CFL=.1375, uzorci .0025. Iste oznake i isti snapshot, nema umjetnog vraćanja na novo stanje. Krajnja d i β unutar prozora provjerena s referencom; zatim kompozitna kvadratura ne spaja različita polja u novoj evoluciji.

K5-80 Z/Z0 završava 3.945798 (<4), K5-112 završava 4.008082. Prvi prag je unutar [.25,.275], drugi na 112³ unutar [.475,.5]. U nastavku uspoređujemo spremljene čvorove, nikako egzaktno pogođene trenutke prvih rekorda. Na 80 drugi interval je do uzorka blizu drugog praga, ne stvarno dovršen drugi rekord.

## Prospektivni nastavak — kompresija pa razdvajanje

Par ID 986,1034: početna d=.629878188, prvotni odabir .046803072 na .275; na 112³ .047169615. Završetak .363462383 (80³), .363462512 (80³ dt/2), .365524297 (112³). Net kompresija log(d0/d1) 2.59957726 na 80³ half i 2.59177651 na 112³. Drugi interval −2.04972697/−2.04758282 (ekspanzija). Par ID 9,2814 s |∆f|=.84375: 1.462871→.122288→.864600 (80³ half), 1.462871→.122223→.867532 (112³). Pet odabranih jako komprimiranih parova od prvog intervala kasnije se opet razdvajaju. Kontrolni par marker–udaljena oznaka nastavlja blagu kompresiju, net log oko .131 kroz cijelu putanju. Niti jedna konačna selekcija ne predstavlja sve parove; zato dodatni all-pair scan ispod.

Na 80³ half t=.275 β=(+8.922701,+1.272065,−9.112404) po X,Y,Z, zbroj +1.082362. Tlačni doprinos +282.738, viskoznost −.019, projekcijski +.812, zakret² +1113.187. Na 112³ β=(+9.680087,+1.327746,−9.014340), tlak +281.11485, viskoznost −.043564, projekcija −.882351, zakret² +1125.49943. Snažan troosni obrat i miješani potpis potvrđeni; nije tvrdnja da su osi neovisne. Na 80³ half X-diagonala e_x A_xx e_x=+.175111, XZ član +7.893293, XY +.854296: samo dijagonala skriva gotovo sav X odgovor. Na 112³ komponentna dekompozicija S/Ω: S daje (+5.493555,+.709533,−4.209595), Ω daje (+4.186532,+.618213,−4.804745), zbroj Ω ≈0. Neto razmak potpisuje S, rotacija preslaguje komponente.

Gusti prozor potvrđuje minimum uzorkovane d=.046803087 u .275, β prelazi nulu između .2725 i .275 (ne proglašavamo trenutak kontinuumskog minimuma certificiranim). Krajnja razlika gustog anchor replays na .325: max d 3.22e−8, β 1.70e−6. Kompozitna vremenska kvadratura prvog intervala log-kompresije po osima (.633164,.171965,1.797753), drugog (−1.400571,−.406755,−.259142). I₁ ukupni integrirani tlak +12.52167, ν +.01648, projekcija +.18272, zakret² +23.54371, −β² −30.20111; I₂ +9.92570, −.03302, −2.40846, +20.20292, −22.81611. Ovo su dijelovi β′ salda, ne dodaci log-kompresiji. Krajnji log, ne kvadratura, koristi se za glavni nalaz. Za par 0 kompozitni defekt log ≈−.00330 i +.01674, defekt β-salda −.1660, −.1242; još REFINE za točne vremenske integrale. Egzaktni prostorni identiteti na svim čvorovima zatvaraju oko 10⁻¹², što ne čini vremensku kvadraturu egzaktno certificiranom.

## Retrospektivni kontratest — svi parovi

Pregled svih 8.375.656 parova s početnim d≥.2 (od 4097 oznaka), na oba kraja intervala. Broj s log(d0/d1)≥log 2 i log(d1/d2)≥log 2 na 80³: 6520; 112³: 6445. Među 1.661.372 s |∆f|≥.7: 437/430. Među strožim C>.5 nasuprot N>.5 (60856): 0/0. Ovaj izostanak nije teorem za sve parove, oznaka, pragove ili buduću evoluciju. To je diskretna empirijska pretraga i adverzarijalni, naknadno odabrani test; ne miješamo ga s prospektivnom selekcijom. Prvi i drugi najbolji među svim parovima na obje mreže su ID 75,1325: 112³ .928475→.263250→.044816 (log1.260438,1.770533), a među |∆f|≥.7 ID3690,3729: 1.621333→.546077→.136299 (log1.088244,1.387908). Dakle konačna potreba log2 po rastućem rekordu može biti ostvarena već u stvarnoj glatkoj dinamici; to samo po sebi ne vodi proturječju. Štoviše, oba su u t=.5 već u ekspanziji, min uzorak t=.475 i za prvi d_min=.033777: β(t=.5)=+16.105323, po osima (+17.901689,+1.593634,−3.390000). Drugi tada β=+13.972324, (+12.950577,+2.364286,−1.342540), iako neto log kompresija oba intervala pozitivna i veliki. JOJO unutar neto kompresivnog intervala. Kontrola C–N najboljeg para 112³ nije dovoljno duga kompresija oba kraja: log(.54097,.49787). U 80³ drugi interval ispod drugog rekorda, ne prejudicirati pravilo.

## Zaključak prema PDF-u

Nužni uvjet iz (14) pod dodatnom koncentracijskom hipotezom govori o beskonačnoj kumulativnoj kompresiji istog početno odvojenog para. Numerički imamo oboje: jake kompresije s povratkom i parove s dvije uzastopne neto kompresije i ponovno pozitivnim β. Stoga univerzalna mehanička tvrdnja da svaki par nakon prvog rekorda mora prestati s kompresijom je neistina. Fizička meta je kumulativni saldo (14) za isti par kroz sve veće rekorde, uključujući blisko-daleke tlakove, kutno gibanje i ν, ne pojedinačna pozitivna reakcija. Na ℝ³ to nije dokazano; ne tvrdimo da se 2 konačna prirasta mogu beskonačno ponavljati.

## Reprodukcija

`run_native.py` koristi native `evolve.run` i isto opt09 polje iz repozitorija. `select_pairs.py`, `diagnose_pairs.py` (egzaktna Fourier spojnica), `dense_replay.py`, `composite.py`, `scan_two_records.py`, `analyze_pairs.py`, `plot_pairs.py`. Sirovi zapisi: `pair_compression_all.json.gz` (tenzori, pozicije parova, čvorovi i SHA-256 snapshotova, ne punih 3D koeficijenata); priložene identifikacije i svi run.json za ponavljanje. Kontrole na 80 dt/2 i 112, gusti anchor na 80. PASS algebarske i prostorne provjere, numerički predznaci i odabrane putanje; REFINE kontinuum i vremenski integrali, global OPEN. ¾D₃ netaknuto.
