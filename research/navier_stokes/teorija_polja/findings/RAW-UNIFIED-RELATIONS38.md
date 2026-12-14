# RAW-UNIFIED-RELATIONS38 — potpisani energetsko-geometrijski sat
Datum: 14.12.2026. | RESEARCH_ONLY | R³ OPEN | native CORE NOT_RUN za ovaj novi lokalni panel.
Baza integracije: 02a5c1bb996e0e38f58877a8a1d100ebfd0fbb32. Ne mijenja se solver, dokazna memorija, stari PDF ili prethodni frozen holdout.

## 1. Domena, normalizacija i egzaktni identiteti
Za glatki, neforsirani, nekompresibilni NS na T³=(R/2πZ)³, odnosno glatki dovoljno brzo opadajući u na R³, uz konstantnu ν>0, L² skalarni produkt na torusu je prostorni prosjek. Na R³ koristi se integral. A=−Δ; N=Π(u×curl u), Π Lerayeva projekcija. u'=N−νAu. Ω=curl u. Na T³ je srednja brzina nula u ovom pokusu. Sve veličine u pokusu su bezdimenzijske.

m=||u||²=2E, D=||Ω||²=2Z, J=||Au||², H=<u,Ω>, P=<Au,N>=∫Ω·SΩ (za glatki kontinuum, odnosno odgovarajući Galerkinov identitet uz točnu projekciju/kvadraturu).
E'=−νD, Z'=P−νJ, H'=−2ν<Ω,Au>.
Za m>0:
ρ=D/m=Z/E; η=H/m; W=J/m−ρ²; U=ρ−η²; c=<Ω,Au>/m−ηρ.
ρ'=2P/m−2νW; η'=−2νc.
R=Au−ρu, z=Ω−ηu; ||R||²=mW, ||z||²=mU, <R,z>=mc.
Gram: W≥0, U≥0, c²≤UW. Za U>0, β=c/U, y=R−βz, ||y||²=m(W−c²/U).
Iz <u,N>=<Ω,N>=0 slijedi P=<y,N> i P²≤m(W−c²/U)||N||².
Ako U=0, Ω=ηu, Au=η²u, W=c=P=0; ne dijeliti s U.
Egzaktno dovršenje kvadrata:
2νmρ'=||N||²−||N−2νy||²−4ν²mβc.
Predznak ne slijedi iz pozitivnosti Gramove matrice. Nema zatvaranja preko E,Z bez faze.

## 2. Visokofrekvencijski Gram i razmjena
v=Q_K u s ortogonalnim fiksnim spektralnim rezom, M=||v||², B=||curl v||², h=<v,curl v>, Y=MB−h²≥0.
G=MAv−2h curl v+Bv. D_G=B²+M||Av||²−2h<curl v,Av>.
Y'=2(M<Av,N(v)>+<G,N(u)−N(v)>−νD_G).
Za M>0, d=curl v−(h/M)v, D_G=B||d||²+M||curl d||²≥0. Za M=0 svi članovi nestaju.
Samorastezanje i međuskalski tok su potpisani; D_G≥0 ne daje univerzalni pad Y.

## 3. Nova kompozicija: toplinski sat proizvodnje
H_s=e^(−νsA), F diferencijabilni funkcional na glatkim poljima, fiksni ℓ>0.
Φ_F(u)=∫_0^ℓ F(H_s u)ds; C_F(u)=∫_0^ℓ DF(H_s u)[H_s N(u)]ds.
Lančano pravilo i ∂_s H_s=−νAH_s daju Φ_F'=F(H_ℓ u)−F(u)+C_F.
Za F=P, DP(u)[h]=<Ah,N(u)>+<Au,Π(h×curl u+u×curl h)>.
Stoga, za svako fiksno λ:
Q_λ,ℓ=Z−λE+Φ_P,
Q_λ,ℓ'=P(H_ℓ u)+C_P−ν(J−2λZ).
Integriranjem dobivamo potpisani budžet:
Δ(Z−λE)=−ΔΦ_P+∫(P(H_ℓ u)+C_P−ν(J−2λZ))dt.
Za F=P/E (samo E>0), analogno (ρ+Φ_F)'=F(H_ℓ u)+C_F−2νW.
Ovo je egzaktna kompozicija na glatkom intervalu; nije zatvoreni Lyapunovov kriterij: Φ_F i C_F mogu imati oba predznaka, toplinski rub nije jednak nuli, a λ ne smije varirati bez dodatnog člana −λ'E. Potrebna je apriorna kontrola korekcije i rubova, posebno na R³. U lokalnom testu izvršena je točkasta provjera F=P, ne cjelovita vremenska integracija sata niti numerička provjera F=P/E.

## 4. Integracija postojećih grana, sačuvani neuspjesi
- [RELATIONS37 exact, 31 polje](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49232318719): izvještaj o egzaktnim identitetima, fazni parovi i Gram; neovisni lokalni replay tih racionalnih artefakata nije izvršen ovdje.
- [STRAIN-ADAPT36](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49230274568): broj zatvorenih segmenata izvorni→kompozitni H05-64 80→108, H05-128 101→128, H05-192 128→128; H12-74 4→5, H12-138 8→9, H12-240 10→12, H12-320 12→14. Racionalne ograde lokalnih periodičkih prozora, prema CI zapisima. H12 nije zatvoren. Frozen HOLDOUT33 2/12; naknadno ciljani HOLDOUT35-AUDIT36 6/12 (nije novi slijepi rezultat).
- [RELATIONS37 physical balances](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49232067928): istodobne ograde ∫P>0, Z(t)<Z(0), ρ(t)<ρ(0) H05-128 74/128; H05-192 128/128; H12-240 12/12 i H12-320 14/14 DOSTUPNIH točaka, ne cijeli prozor. H05-192 završni ∫P u [0.0001843,0.0024879] (zaokruženi krajevi, nisu nove egzaktne ograde).
- [GRAM-SIGNED-CLOCK35](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49231913830): pet konfiguracija, log max ledger 2.58e−9; širokospektralni 24³ ne prolazi prostorni screen.
- [GRAM-MOVING-CLOCK36](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49233884775): šest poslova uspješno izvršeno. Iz logova za broad 40³→48³ pri dt=.005, T=.01, integral F .021125329380141→.021125341535178692, Q_edge 8.9263e−5→4.2492e−7. Max full ledger 6.08e−10; max capped ledger 3.68e−10 (među 6 prijavljenih konfiguracija). Ograde i dalje vrlo široke: actual/new cap najviše 4.30e−6. Nije audit svih racionalnih premisa niti dokaz R³.
- [LOCAL38 curvature](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49234092204): 18/36 zapisa kroz 9/500; oba loga daju max Z''<−5.40, prijavljena veličina je max P' (−5.399 odnosno −5.434); min derivacije disipacije pozitivan. Ne izvodi se jedinstvenost nultočke bez provjere svih intervalnih premisa i početnih/krajnjih predznaka. Zasebni trenutni production-vs-dissipation run 49233664650 FAILURE, zamjenski 49233854612 još čekao pri provjeri. Ne miješati s uspjehom curvature.

## 5. Neovisni lokalni numerički panel, izvršen 14.12.
[Izvršivi kod](../evidence/RAW-UNIFIED-RELATIONS38/audit.py), [rezultati](../evidence/RAW-UNIFIED-RELATIONS38/results.json).
Python/NumPy/SciPy, Fourier-Galerkin RK4, realno polje, točna cjelobrojna oznaka k, rez max|k_i|<n/3, Leray, 12 nasumičnih konjugiranih parova (komponente k u [−3,3]), normirano m=1, bez vanjske sile. Seedovi 711,712,713, kontrola u→−u za 711. Mreže 24³/36³, ν=.02,.01,.002, T=.04, dt=.004/.002. Sedam konfiguracija, ne sedam nezavisnih seedova. 327 RK4 stage/end evaluacija. Rezidual punog PDE izvan zadržanog skupa nije certificiran.

| seed / znak | n | ν | dt | ρ(0) | ρ(T) | ∫P | Q-edge max |
|---|---:|---:|---:|---:|---:|---:|---:|
|711 +|24|.02|.004|11.198191396|11.163092749|.0170939953|3.9274e-5|
|711 −|24|.02|.004|11.198191396|11.151691802|.0114402367|3.9527e-5|
|712 +|24|.002|.004|11.956081657|11.974106955|.0114954910|4.1625e-5|
|712 +|36|.002|.004|11.956081657|11.974141231|.0115126758|9.6234e-8|
|712 +|36|.002|.002|11.956081657|11.974141231|.0115126758|9.6163e-8|
|713 +|24|.01|.004|9.715876052|9.714223268|.0144679481|3.4195e-5|
|713 +|36|.01|.004|9.715876052|9.714230594|.0144716650|3.2431e-8|

Max absolute defects E 1.96e-15, Z 2.33e-14, ρ 3.05e-14, η 1.89e-15, high Gram 3.82e-14, square 9.45e-15, div 1.95e-16. Gram PSD and power bound violation max 0. Max integrated four-component ledger defect 4.09e−10. These identities use shared discrete RHS; no claim of independent continuum accuracy. At seed711+ initial state, P clock ℓ=.2, Gauss-Legendre order 12: Φ=.013498820098951383, C=3.2259259946594336, boundary=−.009179197667287059, sampled identity defect rounded to 0; directional finite difference 2.92424e−10. Not a signed bound on C.
Spatial comparison seed712 24³→36³ Δρ=3.42763e−5; at 36³ half dt Δρ=1.06278e−10; seed713 Δρ=7.32604e−6. Q_edge is empirical relative J in outer retained shell, not guaranteed error bound; no predeclared threshold. First local run's shell metric incorrectly reported zero due to float FFT frequencies; rerun after rounding integer k, all published values are corrected. No native solver run here.

## 6. Negativna kontrola i smjer
E i Z padaju u svih sedam konfiguracija, ali seed712 u tri konfiguracije daje rast ρ unatoč padu Z, uz ∫P>0. Na 36³, dt=.002, E=.5→.49904410945381505, Z=5.978040828423824→5.9756246470891, ρ=11.956081656847648→11.974141230980957. Dakle pad E,Z ne jamči pad ρ; ne pretpostavljati univerzalnu monotonost. Znak P(0) se obrne u kontroli 711±, ali oba ∫P su pozitivna. Uvijek čuvati predznake.
Sljedeće: H12 testirati fiksni vremenski prozor uz oštriju ogradu akumulirane gradijentne pogreške; zatim isto početno polje/viskoznost na 48³,64³, odvojena dt i prostorna konvergencija; usporediti potpisani integral C_P s P−νJ i izvesti kontrolu izvan spektralnog reza. Testirati nepristrani novi panel bez naknadnog podešavanja i cijeli viskozni prozor. Globalna uniformna ograda i prijelaz T³→R³ ostaju otvoreni. Novi P-sat nije dokazana univerzalna regularnost niti prijenos u dokaznu memoriju.

## 7. Reprodukcija
Iz direktorija evidence/RAW-UNIFIED-RELATIONS38: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python audit.py results-replay.json. Ovisnosti numpy i scipy. Izvor lokalno pokrenut, očekivani numerički rezultati uz toleranciju platforme; nema bit-identičnosti floating rezultata. Lokalni source SHA256 b4901a3b0077cd6d53a25f008b4c269a034bc8067a87a3c01e7233fcca7d1db9, Git blob 6e983b47b448310da9e176976ace42c7f1e3da3e. Izvorni lokalni results.json SHA256 071c5ea25f5d3d86f7ac4e9dccec2f19c34bd1eea73fd256aede640e7445ab52 (lokalna serijalizacija; repo JSON ponovno serijaliziran, ne tvrdi se isti hash).
