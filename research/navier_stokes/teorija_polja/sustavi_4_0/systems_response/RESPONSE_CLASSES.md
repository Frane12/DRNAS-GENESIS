# DRNAS — klasifikacija odziva iz punog NS operatora
Datum: 29.12.2026. Referentni izvodi: README.md, ROBUST_CLASS.md. Periodički svjedoci na T³; osnovna relativna bilanca vrijedi i na R³. Globalna regularnost OTVORENA.

## 1. Operator koji klasificira svaki trenutni odgovor

Za proizvoljno glatko solenoidalno referentno polje u i drugi razvoj v iste ν, h=v−u, dobivamo iz pune NS jednadžbe
h_t=−νLh−Π[(u·∇)h+(h·∇)u+(h·∇)h],
H'=−Q_u(h), H=||h||²/2,
Q_u(h)=ν||∇h||²+∫ hᵀS(u)h.

Nelinearnost perturbacije ne odbacujemo iz evolucije. Njezin izravni L² rad egzaktno je nula; utječe na buduću geometriju h. Puni tlak je u Lerayevu operatoru. Uvedimo varijacijsku veličinu

λ(u)=inf_{h≠0, ∇·h=0} Q_u(h)/||h||²

na prostoru H¹ solenoidalnih polja (na torusu nulti srednji tok). To je donji rub kvadratne forme operatora νL+ΠS(u), ne pretpostavljena konstanta modela. Za svaki par stvarnih glatkih evolucija vrijedi H'≤−2λ(u)H i
H(t)≤H(0) exp(−2∫₀ᵗ λ(u(s))ds).

Na svakom glatkom početnom stanju u:
- λ(u)≥0 iff sve glatke dopuštene perturbacije imaju H'(0)≤0. Dovoljno je testirati svaku glatku solenoidalnu smjernicu; H¹ gustoća i omeđeni S(u) proširuju formu.
- λ(u)<0 iff postoji glatka solenoidalna promjena h s H'(0)>0; lokalna stvarna NS putanja iz u+h postoji za glatke podatke. Svako nenulto višekratno skaliranje iste smjernice ima isti predznak H'(0).
- λ(u)>0 daje trenutnu strogu kontrakciju; λ(u)<0 ne znači da svaka promjena raste niti da rast traje. Također |λ(u)−λ(w)|≤||S(u)−S(w)||_{∞,op}; stroge klase su otvorene u odgovarajućoj C¹ topologiji.

Nije dokazano da se λ nužno prije singularnosti promijeni u pozitivan. Za kontinuum je ovo identitet, ne numerički eigenvalue gate.

## 2. Analitički pragovi i zajednički zakon prigušenja

Na T³=(R/2πZ)³, volumenski srednji L², u=(A e^(−νt)sin y,0,0), A≥0. Poincaré (λ₁=1) daje
Q_u(h)≥[ν−A e^(−νt)/2]||h||².

Posebno A≤2ν jamči da je L² udaljenost od referentnog smicanja nerastuća za **svaku**, neovisno o amplitudi, obliku i fazi, mean-zero solenoidalnu promjenu kroz sve zajedničke glatke intervale. Za A>2ν isti zaključak vrijedi od t≥log(A/(2ν))/ν nadalje, bez zahtjeva malog h.

Za negativni smjer uzmi h=(α sin z cos y,β sin z,0). To je glatko, solenoidalno, nultog srednjeg toka. Egzaktno
Q_{u(0)}(h)=ν(α²+β²)/2+Aαβ/4.
Ako α=−β≠0, Q=(ν−A/4)β²<0 za A>4ν.
Dakle iz stvarnog operatora slijedi dostupnost početnog rasta za određenu geometriju, ali isto polje može u smjeru α=0 imati početni pad. Zona 2ν<A≤4ν nije klasificirana ovim dovoljnim pragovima. Ne tvrdimo optimalnost.

## 3. Proizvoljan oblik osnovnog i poprečnog smicanja

Radi dimenzionalne jasnoće pišemo s=νt, U=u/ν, V=v/ν na istoj 2π-domeni; jednadžbe za U,V imaju viskoznost 1. Neka su f₀(y), g₀(z) proizvoljni glatki mean-zero periodički profili, oba nenulta. Fiksiraj dovoljno regularne toplinske evolucije f(s)=e^(s∂yy)f₀, g(s)=e^(s∂zz)g₀. U=(f(y,s),0,0), V=(F(y,z,s),b g(z,s),0) s F(0)=f₀ i
F_s+b g F_y=(∂yy+∂zz)F.

To je egzaktno pun neforsirani NS, bez zatvorenog modela turbulencije; konvekcija ima samo prvu komponentu i divergenciju nula, pa tlak može biti konstanta. Oba rješenja su glatka za svako konačno vrijeme (linearni toplinski i advekcijsko-difuzijski problem), nultog srednjeg toka. Za b≠0 definira se normalizirana udaljenost D_b(s)=||V−U||₂/|b|. Prva tangenta iz stvarnog operatora je F₁=−s g(s) f_y(s). Provjera: (∂s−Δ)F₁=−g f_y, jer faktori ovise o različitim koordinatama. Za r=F−f−b F₁ vrijedi
r_s+b g r_y−Δr=b² s g² f_yy, r(0)=0.
Iz energije i Cauchyja slijedi
||r(s)||₂≤b² I(s),
I(s)=∫₀ˢ τ ||g(τ)²||₂ ||f_yy(τ)||₂ dτ,
|D_b(s)−L(s)|≤|b| I(s),
L(s)=||g(s)||₂ √(1+s²||f_y(s)||₂²).

D_b(0)=||g₀||₂ i H'(0)=−ν ||∇h(0)||₂²<0 u fizičkom vremenu, jer je početna razlika čisto poprečna. Iz normaliziranog operatora, za bilo koje s>0,
L(s)−|b|I(s)>||g₀||₂
jamči naknadni rast iznad početne udaljenosti. Poincaré jamči konačno vraćanje ispod početne udaljenosti i asimptotsko nestajanje apsolutnih polja.

Za svaka dva nenulta oblika f̄₀,g₀ i bilo koje ciljano s>0, stavi f₀=a f̄₀. Toplinski operator nema jezgru na nenultim profilima: ||g(s)||>0, ||(f̄(s))_y||>0. U tangentnom limitu dovoljan je uvjet
a² > (||g₀||²/||g(s)||²−1)/(s²||(f̄(s))_y||²).
Svaki strogi slučaj zatim zadržava rast za dovoljno mali ali nenulti b, iz gornje ograde ostatka. To je beskonačna familija različitih oblika, ne samo sinusna konfiguracija. Formula se ne dijeli s nestajućim b u punoj energiji: normalizacija služi isključivo nenultim perturbacijama; b=0 znači identične putanje.

## 4. Konkretna složena klasa: sve ν>0, raspon amplituda i neovisne promjene geometrije

U bezdimenzionalnoj jednadžbi stavi f₀=a sin(y+φ), g₀=sin(z+θ), gdje a∈[8,12], b∈[0.05,0.2], faze φ,θ proizvoljne (periodičke translacije). Ovaj raspon obuhvaća sve fizičke viskoznosti ν>0 (fizičke amplitude νa i νb). Za oba referentna početna polja dopuštamo dodatne, međusobno neovisne glatke solenoidalne mean-zero promjene q₁,q₂ s ||q_i||₂≤b/1000 u bezdimenzionalnim jedinicama, ili νb/1000 fizički. Nema uvjeta da perturbacije ostanu u smičnom podprostoru.

D̃(s)=||Ṽ(s)−Ũ(s)||₂/b. Na zajedničkom glatkom intervalu:
- |D̃(0)−1/√2|≤2/1000;
- za referentni par L_a(s)²=e^(−2s)/2+a²s²e^(−4s)/4 i |D_b(s)−L_a(s)|≤ba s²/4;
- iz imaginarnog potencijala (ROBUST_CLASS.md), za referentni U vrijedi ||S(U)||op,∞≤6 e^(−s), a za referentni V ≤[(a+ab+b)/2] e^(−s)≤7.3 e^(−s);
- iz relativne energije, |D̃(s)−D_b(s)|≤10^(−3)[exp(6(1−e^(−s)))+exp(7.3(1−e^(−s)))].

Na s=3/200 gornju ogradu računamo s a=12, b=.2; na s=3/10 donju s a=8, b=.2 (L raste s a, a ostatak raste s ab). **Oprez**: za donju ogradu L_a−ba s²/4 nije dopušteno automatski oduzeti ostatak pri a=8 bez monotonosti. Za s=3/10 to je rastuća funkcija a na [8,12]: derivacija a s²e^(−4s)/(4L_a)−bs²/4>0, jer a e^(−4s)/L_a≥8e^(−1.2)/L_12>0.2. Stoga je izbor a=8 valjan.

Za kasni s=8 primjenjujemo Poincaré na stvarna modificirana polja, ne na tangentu. Budući da a/b≤240, vrijedi
D̃(8)≤[(240+√(240²+1))/√2+0.002]e^(−8).

Konzervativne racionalne ograde (intervalski račun 10^(−28), exp do reda 48 i geometrijski ostatak kao u ROBUST_CLASS.md):

| s | ograda za D̃ |
| --- | --- |
| 0 | [0.705106,0.709107] |
| 3/200 | ≤0.704377 |
| 3/10 | ≥0.794133 |
| 8 | ≤0.113861 |

Stoga za svaki član klase s dovoljnim zajedničkim glatkim prefiksom imamo D̃(3/200)<D̃(0)<D̃(3/10) i D̃(8)<D̃(0), odnosno isti slijed pad/rast/pad na fizičkim vremenima s/ν. Sve referentne smične evolucije postoje globalno; za neovisne opće 3D perturbacije eksplicitni L² radijus je uvjet stabilnosti odgovora, ne samostalni dokaz glatke egzistencije. Presjek sa dovoljno malim Hˢ susjedstvom referentnih rješenja može osigurati zajednički konačni interval. Ne tvrdi se predznak H′(0) svih modificiranih polja.

Ovdje je zajednički zakon izveden iz punog fizičkog operatora i zatvara klasifikaciju određenih familija, ne svih fluidnih režima. Nije potrošena nova disipacija, ¾D₃ netaknuto.
