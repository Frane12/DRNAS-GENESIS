# FIELD-PRESSURE-CANCELLATION — poništavanje izvora nasuprot prostornim ljuskama
11.12.2026. Nastavak FIELD-PRESSURE-COHERENCE. Četiri nova puna periodička proračuna s novom dijagnostikom. R³ UNKNOWN.

## Egzaktne relacije
g=tr A²=|S|²−|ω|²/2, −Δp=g; H₀=dev Hess p. Fourier multiplikator M(k)=I/3−kkᵀ/|k|², k≠0; ||M(k)||_F²=2/3. Parseval daje ||H₀||₂²=(2/3)||g||₂² na R³ za g∈L² i Newtonovu normalizaciju, ili periodički g nulte srednje vrijednosti. Nema univerzalnog dodatnog smanjenja pune L² norme H₀ samo zbog kutnog poništavanja. Za H_R=K_Rg, f(z)=1−3j₁(z)/z, H_R_hat=M(k)f(|k|R)g_hat. Za ljusku [a,b], operator M(k)[f(|k|b)−f(|k|a)]. H_R i g [s⁻²]. Na T³ zasebno ukloniti srednje vrijednosti deformacijskog i rotacijskog izvora, g_S=|S|²−mean|S|², g_W=−(|ω|²−mean|ω|²)/2. Njihovi odvojeni Poissonovi Hessovi doprinosi nemaju fiksne lokalne predznake. Egzaktno ||g||₂²=||g_S||₂²+||g_W||₂²+2⟨g_S,g_W⟩. Ova relacija nije apriorna kontrola korelacije. Na R³ g_S=|S|², g_W=−|ω|²/2 bez periodičkog centriranja.

Negativna kontrola radijalnog poništavanja: egzaktni periodički NS tok u=e^(−2νt)(sin x cos y,−cos x sin y,0), p=e^(−4νt)(cos 2x+cos 2y)/4, g=e^(−4νt)(cos 2x+cos 2y). Svi nenulti modovi g imaju |k|=2. Stoga H_R=f(2R)H₀ i svaka radijalna ljuska je skalarni višekratnik istog tenzora u svakoj točki. f je rastuća na [0,π], jer je prosjek 1−cos(z y₁) preko jedinične kugle, a derivacija je prosjek y₁ sin(z y₁)≥0. Za R≤π/2 sve ljuske imaju nenegativne koeficijente: ||H_R(x)||_F=Σ||H_shell(x)||_F za svaku podjelu [0,R]. Vrijedi i za integral norme M(r)/r. Nema univerzalnog strogo pozitivnog radijalnog poništavanja. Ovaj primjer je periodički i planarno polje u 3D domeni, ne konačnoenergijski R³ primjer. Nije tvrdnja da su svi 3D tokovi bez poništavanja.

## Izvršeni pokusi
Ponovljeni puni nelinearni nestlačivi Fourier-Galerkin 2/3, RK4, random seed 413 i perturbirani Taylor–Green iz FIELD-PRESSURE-COHERENCE. N32/48, dt=.025, ν=.03, T=.5, t=0,.25,.5. Četiri završena pokusa, bez novog dt-halvinga. Za svaki R=.3,.6,1.2,2.4 sedam intervala [0,R/64], [R/64,R/32], ..., [R/2,R]. Egzaktni Fourier multiplikator na zadržanim modovima; nije izravna kvadratura fizičkih ljuski niti kontinualni certifikat.
Definirani omjeri C_rad=mean_x||H_R||_F / mean_x Σ_j||H_j||_F, C_src=mean_x||H_R||_F / mean_x(||K_Rg_S||_F+||K_Rg_W||_F). 1−C označava relativno poništavanje u prostornoj srednjoj normi, ne energiju. Diskretna suma normi ljuski ≤ integral normi M(r)/r, pa C_rad ne mjeri unutarnje poništavanje unutar svakog pojasa. C_max=max_x||H_R||_F/max_x Σ_j||H_j||_F, nije omjer na istoj točki ili kontinuumski supremum. Srednje vrijednosti izvora uklonjene i 2/3 projekcija kao prethodni solver.

N48 t=.5 (C_src, C_rad, C_max za random / TG, zaokruženo):
|R|random C_src|random C_rad|random C_max|TG C_src|TG C_rad|TG C_max|
|---:|---:|---:|---:|---:|---:|---:|
|.3|.62400|.999903|.999974|.64965|.999892|.999981|
|.6|.64833|.998586|.999612|.67140|.998522|.999747|
|1.2|.70616|.983671|.996258|.73479|.984919|.998316|
|2.4|.73607|.895159|.982196|.82009|.920533|.996746|
N32 t=.5 R=.3 random C_src=.62400638247, C_rad=.99990247686; TG .64964046339, .99989247616. Kvalitativno i kvantitativno slaganje s N48. Sva 4 proračuna: max relativni L² defekt rekonstrukcije ljuski <3e−16; omjer ||H₀||₂/||g||₂ = sqrt(2/3) do zaokruživanja. Ovo su identiteti diskretnog operatora, ne pogreška NS simulacije.
R=.3 N48 poništavanje između izvora ~37.6% random i 35.0% TG; između razlučenih ljuski ~.0097% i .0108%. R=2.4 C_rad pada na .89516/.92053. g RMS random .94797→1.10636, TG 2.03248→1.83082, uz pad ukupne E. Dakle globalna energija ne kontrolira monotonost izvora tlaka.
Sljedeće: evolucija korelacije |S|² i |ω|², prostorno lokalizirana bilanca g, testovi više neovisnih konfiguracija, ν i dulje vrijeme; kontrola aliasinga viših produkata i kontinuumski R³. Ne tvrditi univerzalni mehanizam slabljenja, potpunu konvergenciju, uzročnost ili dokaz regularnosti. Native Core/runtime/automatika nisu mijenjani. Lokalna arhiva DRNAS_pressure_cancellation.zip s kodom i četiri JSON rezultata.
