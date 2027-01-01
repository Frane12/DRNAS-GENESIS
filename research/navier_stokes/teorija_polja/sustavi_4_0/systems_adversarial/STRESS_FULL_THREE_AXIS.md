# FIZIKA FIRST — stress test punih 3DNS, standardni i simultani troosni prikaz

Base main 671a12e23be3c510ac4ce2062f5e2567ba1e44ff. Neforsirani periodički puni 3DNS, ν=10⁻⁵, identični Fourierovi početni uvjeti, sve tri komponente, Lerayeva projekcija. Nema zamjena PDE, maske dinamike, umjetnog resetiranja, prisilne energije ili rezanja amplitude. ¾D₃ netaknuto. GLOBAL REGULARITY OPEN.

## Tri razine sloma (ne poistovjećivati)

1. Egzaktno `Π[-(u·∇)u]=Π[u×ω]`. To je ista jednadžba u dvije vektorske forme. Tlak uklanja gradijent kinetičkog potencijala u rotacijskoj formi, ne izbacuje se fizika. Oba ispravna računa imaju iste tri osi i punu spregu.
2. Ako se na N čvorova množe zadržani modovi |k_i|≤K s N≤3K, alias može unijeti lažne solenoidne mode. Pravi gradijent s valnim vektorom ℓ mapiran u a=ℓ−Nn postaje Π_aℓ=Π_aNn, u pravilu nenulti. N>3K dovoljno je za egzaktni zadržani kvadratni produkt. N>4K zasebno je dovoljno za prostorni integral potpunog H_p:ω⊗ω, jer H_p ima spektar do 2K, a ω⊗ω do 2K. Na Galerkinu s egzaktnom kvadraturom E′=−ν∥∇u∥²; konačni broj modova i ta energija daju globalnu egzistenciju ODE-a. To nije dokaz kontinuuma. Čak i pri aliasingu rotacijska forma ima diskretni skalarni identitet ⟨u,Π_K(u×ω)⟩=⟨u,u×ω⟩=0 na istoj kvadraturi (projekcija samoadjungirana i u u zadržanom prostoru). Zato je očuvanje E nužna, ali nedovoljna provjera: krivi solenoidalni modovi mogu prenositi energiju i enstrofiju bez neto stvaranja E.
3. Linearna ekstrapolacija 1/max|ω|, čak i uz odličan R², nije dokaz divergencije. Testiramo i tu lažnu najavu sloma na punoj evoluciji.

## Perturbirani egzaktni kontraprimjer stare Beltramijeve kontrole

Tri oblique moda m=6, k=(6,6,0),(6,0,6),(0,6,6) plus šest solenoidnih, kompleksnih-faznih perturbacija fiksnog seeda17 u parovima ±k. Normalizacija E=.5; ε je norma dodatne komponente prije normalizacije. K=6, N13 nedovoljna kvadratura, N19 ispravna. Fiksni RK4 dt=.0025, bez adaptivnog ublažavanja. Stop kad E/E0>10 ili Z/Z0>50 (dijagnostički prag, ne beskonačnost).

| ε | alias adv: t stop | E/E0 | alias rot: E/E0 na t=1 | relativna greška alias rot cijelog polja prema N19 |
|---:|---:|---:|---:|---:|
| .005 | .5300 | 10.156600 | .998561 | .009066 |
| .05 | .5275 | 10.084391 | .998564 | .090440 |
| .2 | .4975 | 10.462662 | .998598 | .351124 |

Na ε=.05, dt/2 adv se zaustavlja u istom t=.5275, E/E0=10.0843915; potpisana nefizikalna injekcija 4.543086. Solenoidalnost ostaje ~2e−15. Sva 3 ispravna N19 adv/rot parova na t=1 podudaraju se u relativnoj normi do 5.29e−16; dt/2 N19 rot relativna razlika 4.19e−13. Ne proglašavamo alias rot točnim: čim se maknemo od čistog u×ω=0, greška raste unatoč očuvanoj E. Početak je namjerno na K6 rubu; K6 nije kontinuumska kontrola. ε=.05 rot N25/K8 i N37/K12 do t=1 daju Z/Z0=.9997036,1.0114321 i rub .01266,.00888. To su konačni refine, ne dokaz prostorne konvergencije.

## Naš adversarial K5 opt09: stvarni nelinearni rast

Isti arhiv opt09.npz (E=.5,Z0=4.89255963064659,P0=13.96867098084536), ν=10⁻⁵. Sve tri komponente i početni gradijent aktivni. N25/K12 alias, N37/K12 ispravno, N49/K16 ispravno; dt=.004; kontrola dt=.002. Native N80 i N112 počinju iz identičnog originalnog polja (u istim jedinicama, ν=10⁻⁵).

| Račun | t | E/E0 | Z/Z0 | rub enstrofije |
|---|---:|---:|---:|---:|
| N25 adv alias | .568 | 3.478237 | 50.998725 | .650721 |
| N25 adv alias dt/2 | .568 | 3.478363 | 51.000884 | .65072 |
| N25 rot alias | .8 | .998698 | 15.946994 | .634769 |
| N37 adv dealias | .8 | .999454 | 8.754867 | .493221 |
| N37 rot dealias | .8 | .999454 | 8.754867 | .493221 |
| N49 rot dealias | .8 | .999364 | 12.449128 | .253430 |

N25 adv na .568 proizvede +1.239449 nelinearnog nefizikalnog rada. Fizikalni energetski defekt +1.239374, div ~2.65e−15. Z′ i P ne smiju se tumačiti kao kontinuumski fizički saldo na toj mreži. Na istoj K12 mreži N37 adv i rot puni Fourier u na t=.8 relativna pogreška 5.16e−15. N37 rot dt/2 na .6 Z/Z0 4.746878624 prema 4.746878436; fizikalni energetski defekt −4.52e−10 prema −7.63e−9. Prostorno ostaje REFINE (rub kasnih stanja velik). N49 nije kontinuumski certifikat, ali numeričko pucanje N25 advektivne forme ovdje je nedvojbeno nefizikalno.

### Standardni skalarni alarm na ispravnoj putanji

Iz 4 unaprijed zadanih uzoraka .4≤t≤.553 linearan least squares 1/max|ω| daje:
- N25 adv: T_fit=.611919, R²=.994234; dt/2 T=.612016, R²=.994075 (ali putanja već nefizikalna).
- N37 rot: T_fit=.806854, R²=.988537.
- N49 rot: T_fit=.796456, R²=.996726. Stvarna ista Galerkinova putanja prolazi do .8 s max|ω|=131.683, E/E0=.999364. Predviđeni nulti recipročni maksimum nije događaj u punoj numeričkoj putanji. Budući da pozni spektralni rep nije zanemariv, zaključak ne prelazi na stvarnu ℝ³ regularnost.

## Istovjetno stanje, prije nego se putanje razdvoje

Na 6 stanja originalne ispravne N37/K12 rot putanje ponovno računamo *isti* vektor brzine u N25, N37 i N49. Na t=.5:
- N25 adv relativna L² greška RHS prema ispravnoj N49 rot = .487199; N25 rot =1.495414. Sve tri osi obračunate, ne samo trag.
- ‖q−div(adv)‖₂ na zadržanim modovima =33.689526 (N25), na N37 ≈3.0e−14. 
- N37 adv/rot prema N49 ispravnom rot RHS ≈1.18e−15 i 1.26e−15.
- Na N49 (>4K), puni Poissonov Hessian bez reza na K: potpisana tri tlaka u DₜP, −⟨ω_i(Hω)_i⟩, iznose −743.708877,−714.806336,−704.157565, sa svim miješanim H_ij; zbroj jednom. Na N25 aliasirane dijagnostike −842.952562,−839.102353,−715.439926. N37 velocity RHS ispravan ali Hω⊗ω treba veću kvadraturu. Ovo nije kinetički tlačni rad niti integrirani povijesni term iz novog PDF-a.
- Na .6 i .8 vektorski defekti N25 ostaju ogromni, sve ispravne velocity forme ista jednadžba do ~1e−15. Čuvamo 3x3 Gram G, q, puni tlačni miješani tensor, signed energy defect, viskoznost i cijele Fourierove norme.

Novi korisnikov PDF DRNAS_Tlak_i_obnova(1).pdf: pokazuje da težinski uže područje ima pozitivan tlak u povijesnom odzivu i dopunski materijal preokreće ukupni znak. Taj je retarded-projected term različit od ovdje izračunatog trenutnog −ωᵀHω. Ne zbrajati ove dvije dijagnostike, niti rezati dopunsku težinu. Njegovi pragovi hipotetskog singularnog slijeda nisu testirani ovim konačnim periodičkim računanjem.

**PASS**: lažni numerički slom advektivnog under-integrated računa reproduciran uz dt/2 i tri perturbacije; stvarno nelinearni K5 isti slučaj; ispravna adv/rot ekvivalencija, lokalni tlačni tensor te lažni skalarni alarm. **FAIL**: pretpostavka da je sam rotacijski oblik imun na aliasing (dokazano disprotivno); E/div sami nisu certifikat. **REFINE**: prostorni cutoff poznih K5 stanja. **OPEN**: fizikalni blow-up u punom kontinuumu (T³ i ℝ³), bez ikakve globalne tvrdnje.

Reprodukcija: `stress.py N K adv|rot eps dt end nu out.json` (eps<0 učitava originalni K5 opt09); popis u jobs.txt i morejobs.txt; `audit.py` i `summarize.py` nakon vožnji. Svi rezultati JSON, sažetak komprimiran, ne uključujemo velike redundantne binarne timesteps u Git. `native_run.py` koristi postojeći pinned native engine i hash-check arhive. 

## Native refine preko trenutka numeričkog sloma: N80 i N112, isti ν

Obje stvarne putanje iz početka do t=.6 (25 SHA256 provjerenih punih stanja po mreži), CFL≤.275, dt cap .005. Nije promijenjena viskoznost i nema resetiranja. Izravna usporedba standardnog advektivnog RHS-a s native rotacijskim na 4 ista stanja po mreži: relativni L² oko 10⁻¹⁵. 
| t | Z/Z0 N80 | Z/Z0 N112 | rub N80 | rub N112 |
|---:|---:|---:|---:|---:|
| .500 | 3.97022649 | 4.03575290 | .05425 | .02390 |
| .550 | 4.92729790 | 5.09722925 | .09367 | .05160 |
| .575 | 5.64006644 | 5.92974627 | .12558 | .07511 |
| .600 | 6.57493812 | 7.08041181 | .16305 | .10877 |

Na .575, nakon lažnog sloma .568 na N25, N112 E/E0=.999719993, Z/Z0=5.929746, max|ω| na punoj padded 150³ evaluaciji 137.361697. Na .6 E/E0=.999688314, Z/Z0=7.080412, max|ω|=162.035387. Obje native putanje prođu .568 bez nefizikalne injekcije; ukupni E saldo N112 na .6 −6.77e−12, Z saldo −8.41e−9. Prostorni rep pada s refine, ali 10.88% na .6 je velik: ne proglašavati konvergenciju ili stvarni završetak životnog ciklusa.

**Troosno na N112 u t=.575**: za i=x,y,z potpisani P_i=⟨ω_i(Sω)_i⟩=(+62.983336,+63.816781,+64.579101). To je proizvodnja u jednadžbi pojedine enstrofije, ne samo dijagonala S. Svaka sadrži sve j; matrica P_ij se nalazi u zapisu. Viskoznost zasebno: −ν⟨|∇ω_i|²⟩. Izravni izvod iz native RHS-a zatvara sva tri salda Z'_i−P_i+ν⟨|∇ω_i|²⟩ do ≤2.01e−12 kroz osam stanja. Tlačni doprinos drugom sloju (D_tP_i) je (−1394.901369,−1641.631840,−1623.207056), puni H na 150³. Geometrijski |(Sω)_i|² još je veći; ni tlak ni viskoznost ne smiju se zamijeniti skalarnim alarmom. Pozitivna proizvodnja i negativna tlačna reakcija postoje istodobno; ne zaključujemo da tlak već nadvlada cijelu D_tP. REFINE iznosi s cutoffom. Puni izvor q, križni članovi H_ij i S_ij ostaju zajedno, bez ponovnog obračuna. 
