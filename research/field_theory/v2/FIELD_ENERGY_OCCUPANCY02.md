# FIELD-ENERGY-OCCUPANCY02 — energija, volumen, trajanje i kritični prag
10.12.2026. Nastavak EN-CLOCK/EN-BUDGET/EN-ACTIVE.

Neforsirani glatki NS prefiks na R³, ν>0. Ako je |ω|≥a>0 na volumenu najmanje V kroz vremenski interval duljine τ (skup može evoluirati), tada E(s)−E(s+τ)≥ν a² V τ. Za promjenjive skupove vrijedi integralna verzija. E(s) sama nije dovoljna za uniformnu granicu vrha preko svih početnih profila.

Negativna kontrola na R³: iz bilo kojeg nenultog glatkog solenoidalnog početnog Schwartzova polja s nenultom vrtložnošću, lokalno glatko rješenje ima po kontinuitetu pozitivnu aktivnu prostorno-vremensku mjeru iznad nekog a>0. NS skaliranje u_b(x,t)=b u(bx,b²t) pri istoj ν daje E_b=b^(-1)E, ω_b=b²ω, a_b=b²a, V_b=b^(-3)V, τ_b=b^(-2)τ, ν a_b² V_b τ_b=b^(-1)ν a²Vτ. Dakle raste intenzitet dok pada energijski trošak. Različiti glatki ulazi, ne singularna putanja. Pri r~1/b, a~ν/r², V~r³, τ~r²/ν trošak je reda ν²r; geometrijski niz r može imati konačan zbroj troškova. To je skalna kompatibilnost, ne konstrukcija uzastopnih pobuda jedne putanje.

Novi uvjetni most: A(t)=||ω||∞, Veff=||ω||₂²/A² na A>0. Egzaktno −E′=νA²Veff, pa ∫ A dt=(1/ν)∫ [1/(A Veff)](−dE) na regularnom prefiksu. Za θ∈(0,1), Vθ=|{|ω|≥θA}|, Veff≥θ²Vθ. Dovoljno za BKM nastavak na konačnom T jest integrabilnost energetski ponderiranog recipročnog A Veff. Primjer: ako A Veff≥c E^α uz c>0 i α<1, onda ∫_s^T A≤E(s)^(1−α)/(ν c(1−α)). Ako A Veff≥c E i E(T−)>0, ∫ A≤log(E(s)/E(T−))/(ν c). Dimenzije c ovise o α. Bezuvjetnost nije pokazana; skaliranje opovrgava univerzalni pozitivni c neovisan o ulazu za α<1 jer (A Veff)/E^α skalira kao b^(α−1). Bezdimenzionalna dijagnostika R=ν A Veff/E=2νZ/(EA) mjeri energetski gubitak po jedinici vršnog vrtložnog sata; pri skaliranju invarijantna. Pri A=0 na R³, konačna energija i solenoidalnost daju u=0, izdvojiti trivijalan slučaj.

## Stvarni numerički pilot
Šest lokalnih periodičkih 3D pseudospektralnih RK4 integracija, ν=.08, strogi 2/3 cut, fizički integrali na torusima duljine 2π/b. Referentni ulaz (-1.2 sin z,-4 sin x,-4 sin y-4 sin(x+y)), skaliran po NS. Prag a=4b², tmax=.12/b². Izvršena skripta energy_occupancy02.py (izvršena varijanta koristila je ekvivalentni np.trapz). Isti bezdimenzionalni ulaz i različiti fizički torusi; ne neovisna obitelj, ne R³ DNS. N32:
b,E0,Amax,V0,T,integralV,loss,cost,energy_defect
1,3065.900638,13.06974782,207.7026903,.12,24.10018872,82.79016501,30.84824156,.001629224
2,1532.950319,52.27899129,25.96283629,.03,.753130898,41.39508250,15.42412078,.000814612
4,766.475160,209.11596515,3.245354536,.0075,.023535341,20.69754125,7.712060391,.000407306
8,383.237580,836.46386061,.405669317,.001875,.0007354794,10.34877063,3.856030195,.000203653
N48 i prepolovljeni bezdimenzionalni dt: b1 E0=3065.900638,Amax=13.069747818,integralV=24.09806747,loss=82.790165654,cost=30.84552636,defekt=.000407180; b4 E0=766.475160,Amax=209.115965094,integralV=.0235332690,loss=20.697541414,cost=7.711381590,defekt=.000101795. Cost=νa² integralV, cost/loss N32=.3726075623, N48=.3725747632. Razlika integrala volumena .0088%, ali istodobno promijenjeni N i dt; nije odvojena puna konvergencija, niti je R dijagnostika izravno auditirana u tom pilotu. Ograda i skaliranje numerički potvrđeni u navedenom prozoru. Native Core NOT_RUN.

## Sljedeći prioritet
Na postojećim punim arhivskim putanjama izmjeriti A, Veff, Vθ (θ=.25,.5,.75 unaprijed), A Veff, R, ∫A, ∫(−dE)/(A Veff), te korelirati minimum R s lokalnim istezanjem, Hessianom tlaka, viskoznošću i obnovom. Razdvojiti mrežu i dt i uzeti fizičke volumene. Tražiti podatkovno ovisnu pozitivnu ogradu ili integrabilnost recipročnog faktora, ne pretpostaviti minimalni volumen. Provjeriti obje strane i negativne skalne kontrole prije dodavanja u potvrđenu teoriju. Globalna regularnost R³ UNKNOWN.
