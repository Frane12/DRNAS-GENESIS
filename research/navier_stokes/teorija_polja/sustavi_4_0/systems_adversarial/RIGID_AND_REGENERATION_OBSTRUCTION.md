# DRNAS — apsolutni test rigidne koncentracije i zajednička vorticitetna cijena regeneracije
29.12.2026. Nastavak EXHAUSTIVE_SHAPE_FACTOR.md. Dokaz za definirane klase; **opća globalna regularnost OTVORENA**.

Normalizacija na R³: ||v||₂=||∇v||₂=1, L=−Δ, Dv=(3/2+y·∇)v, A=||Lv||², P=⟨Lv,N(v)⟩, R=a/(ν√ℓ), τ'=ν/ℓ². Egzaktno
v_τ=F_ν(v)+R F_N(v)+w_rig,
F_ν=−(L−1)v+(A−1)Dv,
F_N=N(v)−P Dv,
(ln R)_τ=(RP−A−1)/2.
Za proizvoljnu rotirajuću i translirajuću koordinatnu mapu dodaje se samo generator rigidnog gibanja w_rig=b·∇v+(Ωy)·∇v−Ωv, Ωᵀ=−Ω (predznaci ovise o definiciji koordinatne mape). Rotacije i translacije čuvaju obje normirane norme, A i P. Potrebna je glatkoća i prostorne težine za upotrijebljene generatore. Nema pretpostavke fiksnog eksponenta.

## 1. Invarijantni test nelinearnog tangentnog donora

Neka ω=curl v. Za 0<p<1, ε>0 uvedi funkcional koji ne dijeli s ω:
M_{p,ε}(v)=∫ [ (|ω|²+ε²)^(p/2)−ε^p ]dy,
ℒ_{p,ε,v}(h)=p∫ (|ω|²+ε²)^(p/2−1)ω·curl h dy.

Za glatka brzo opadajuća polja ovo je egzaktni diferencijal M_{p,ε}. Svaka translacija i rotacija ostavlja M nepromijenjen, pa ℒ(w_rig)=0, čak i kada su rigidni generatori linearno ovisni. Ne treba invertirati njihov Gram.

Neka g_ε=|ω|²(|ω|²+ε²)^(p/2−1), J_ε=∫g_ε. Iz curl N(v)=−(v·∇)ω+(ω·∇)v i curl Dv=(5/2+y·∇)ω, inkompresibilnosti i integracije po dijelovima:

ℒ(F_N)=p∫ (|ω|²+ε²)^(p/2−1)ω·[(ω·∇)v] + P[3M_{p,ε}−(5p/2)J_ε].

To je potpisana fizička zakonitost, bez zahtjeva da je tlak pojedinačno malen. Za ω∈Lᵖ, 0<p<1, oba skalarna integranda su između 0 i |ω|^p. Ako je ∇v omeđen, dominirana konvergencija ε↓0 (obrađuje i nule ω) daje
lim ℒ(F_N) = p∫ |ω|^(p−2)ω·[(ω·∇)v]+(3−5p/2)P M_p,
M_p=∫|ω|^p.
Na ω=0 prvi integrand definira se 0. Apsolutni iznos stretching dijela ≤p||∇v||∞ M_p.

## 2. Jači zaključak za rigidni oblik, čak uz rotaciju

Ako F_N leži u prostoru rigidnih generatora v, tada je ℒ(F_N)=0. Ako je ω∈Lᵖ za svako dovoljno malo p>0, ∇v omeđen i vrijede prethodne integracije, M_p>0 (jer ||ω||₂²=1). Slijedi

|P|≤p||∇v||∞/(3−5p/2) →0.

Dakle **P=0**. Ovo je direktna primjena malog-p vorticitetnog argumenta na DRNAS tangentni donor; srodni klasični mehanizam nalazi se u Chae, [Nonexistence of self-similar singularities for the 3D incompressible Euler equations](https://arxiv.org/abs/math/0601060). Ne proglašavamo originalnost tog argumenta.

Sada za fiksni normalizirani oblik modulo translacije i proizvoljne rotacije u(·,t)=amplituda×reskalirani rigidni v, neka Q bude projekcija na komplement svih rigidnih generatora. Iz stvarne evolucije QF_ν+R QF_N=0.
- Ako QF_N≠0, R je konstanta. Bounded R daje bounded ||u||₃≤CνR, pa ESS endpoint kriterij isključuje prvu singularnost; vidi [izvorni rad](https://iopscience.iop.org/article/10.1070/RM2003v058n02ABEH000609).
- Ako QF_N=0, gornji dokaz daje P=0, (lnℓ)_τ=A−1>0, (ln R)_τ=−(A+1)/2<0. Skala se širi; nema kolapsa. Nije potrebno prethodno klasificirati iznimne Gaussove profile.
- Ako QF_N=0 i QF_ν≠0, rigidna povijest nije rješenje ni u jednom trenutku.

Otuda su isključene sve singularne povijesti sa zamrznutim normaliziranim Schwartzovim oblikom, uz proizvoljnu translaciju, rotaciju, amplitudu i skalu. Širenje na druge profile vrijedi uz eksplicitne uvjete male-p integrabilnosti i težina. Ne tvrdi se da proizvoljni stvarni fluid mora biti takvog oblika.

## 3. Kvantitativna cijena **promjene** oblika u širokoj klasi

Sada v nije fiksan. Neka na razmatranom intervalu pripada klasi s uniformnim ogradama
||∇v||∞≤B, ||ω||∞≤B₀ (B₀≥1), ||∇ω||₂≤B₁, ||F_ν(v)||₂≤B₂, |P|≤B₃,
|ω(y)|≤C_m(1+|y|)^(-m) za svaki potreban m (dovoljan uniformni brzo opadajući envelope s m p>3 za odabrani p).
Ograde su pretpostavke klase, ne izvedene iz obične energije. Nema pretpostavke konstantnog oblika ni konstantne brzine.

Za svako fiksno p s m p>3 konvergencije M_{p,ε}→M_p, J_ε→M_p su uniformne u ovoj klasi: na omeđenoj kugli skalarne funkcije konvergiraju uniformno na [0,B₀], izvan kugle dominira integrabilni C_m^p(1+|y|)^(-mp). I M_p≥B₀^(p−2)>0 iz ||ω||₂=1, pa su M_p i M_{p,ε} za dovoljno mali ε uniformno omeđeni odozdo i odozgo. Diferencijal je kontinuiran na L², integracijom curl po dijelovima
||ℒ_{p,ε,v}||_{(L²)*} = ||curl[p(|ω|²+ε²)^(p/2−1)ω]||₂≤C_p ε^(p−2) B₁=:K.
Tako se rigorozno zadržava svaki član kroz nule i povrate.

Ako P≥η>0 u razmatranoj epizodi, izaberi p dovoljno malen da (3−5p/2)η−pB≥2η. Za dovoljno mali fiksni ε (uniformnom konvergencijom i |P|≤B₃) postoji κ>0, neovisan o v i R u klasi, s ℒ(F_N)≥κ.

Iz pune jednadžbe, bez projekcijskog gubitka:
M_{p,ε}'=ℒ(F_ν)+Rℒ(F_N)≥−K B₂+κ R.
Istodobno, jer ℒ poništava svaki rigidni generator,
inf_{w u rigidnom prostoru} ||v_τ−w||₂ ≥ (κ R−K B₂)/K.
To je **nužna unutarnja deformacijska akcija** pri visokom R, a ne dodatna disipacijska rezerva i ne tvrdnja da je nelinearni rad negativan.

Ako R≥R₀≥2K B₂/κ i P≥η na cijelom povezanom intervalu I u toj klasi, onda
∫_I R dτ≤2(M_max−M_min)/κ.
Čak i bez pretpostavke monotonosti R, iz (lnR)'≤B₃ R/2 slijedi ograničen kumulativni logaritamski prirast na toj epizodi. Ako pri svim dovoljno kasnim τ ostaje P≥η i R je neograničen uz omeđeni A (iz ||∇ω||₂≤B₁), nakon dovoljno visokog R rast više ne izlazi ispod praga jer R'=R(RP−A−1)/2>0. Tada neograničen R zahtijeva beskonačan ∫R, što proturječi gornjoj epizodnoj cijeni. Ova grana je uvjetno isključena iz pune dinamike.

## 4. Obuhvaćanje promjena predznaka: cijeli dugi interval, ne samo pozitivni prolazi

U istom uniformno lokaliziranom razredu ne zahtijevamo P≥η. Uvedi stvarni brzi nelinearni sat ds=R dτ. Iz egzaktnog diferencijala, uz fiksni p, dovoljno mali ε, imamo
d_s log M_{p,ε} = (3−5p/2)P + pσ_{p,ε}+e_{p,ε}+ℒ(F_ν)/(R M_{p,ε}),
gdje |σ_{p,ε}|≤B J_ε/M_{p,ε}, |e_{p,ε}|≤(5p/2)B₃|J_ε/M_{p,ε}−1|. Ovdje e nije odbačen, nego uniformno teži 0 pri ε↓0, a J_ε/M_{p,ε}→1. Viscozni član držimo s njegovim stvarnim predznakom; za fiksni ε apsolutno ≤C_{p,ε}/R.

Neka I_j budu proizvoljni povezani intervali (uključuju sve padove, rastove i reaktivacije unutar njih), s inf_{I_j}R→∞, S_j=∫_{I_j}R dτ→∞ i istim uniformnim ogradama oblika. Integracijom cijelog potpisanog identiteta, podijeljenog sa S_j, rub log M ima omeđenu razliku i nestaje u srednjoj vrijednosti. Fiksiraj p i ε, uzmi j→∞, zatim ε↓0, naposljetku p↓0. Dobivamo

**(1/S_j)∫_{I_j} P R dτ →0.**

Ne zahtijeva se P pozitivno, nezavisno ili monotono. Isto iz egzaktne jednadžbe za R i uniformne A ograde slijedi
[log R(t_b)−log R(t_a)]/S_j →0
na takvim intervalima. To isključuje trajnu pozitivnu srednju nelinearnu proizvodnju u brzom satu za kompaktno lokalizirani oblik, ne samo fiksnu geometriju.

Ali sublinearna akumulacija rada još može biti neograničena; ne slijedi uniformna ograda R. Moguće izbjegavanje: sve slabiji srednji P uz dugi brzi sat, rijetke epizode s velikim R, gubitak potrebnih prostornih težina ili rast A, ||∇v||∞ i F_ν. Čuvati sve rubove pri izlazu i ponovnom ulazu u klasu. Nema dokaza da stvarna singularna putanja može ili ne može ostvariti te alternative.

## 5. Što bi stvarna apsolutna singularnost još morala učiniti

Ne može biti samo fiksni profil, ni njegova proizvoljna translacija i rotacija. Za uniformno lokalizirane ujednačene oblike ne može održavati P≥η uz sve veći R, niti pozitivnu srednju P na proizvoljno dugim visokim-R intervalima u brzom satu. Nužno mora izbjeći barem jednu hipotezu tog filtera ili proizvesti neograničen rad sublinearnom akumulacijom. To je točno otvoreni zadatak, ne dokaz globalne nekompatibilnosti svih evolucija. 
Sve iz punog NS, bez novih energetskih rezervi, ¾D₃ netaknuto.
