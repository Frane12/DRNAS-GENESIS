# FIELD-GAUSS-SCALE02 — kompresija, selektivna disipacija i vremenski prozor
13.12.2026. · Dopuna [FIELD-GAUSS-SCALE01](FIELD-GAUSS-SCALE01.md).

Status: egzaktni identiteti i dovoljne nejednakosti za glatka nestlačiva neforsirana rješenja na R³ ili T³. Šest novih lokalnih periodičkih Fourier–Galerkin integracija; 206 dijagnostičkih snimki, ne neovisnih uzoraka. Globalni R³ OPEN. Nema native Core/CI izvršenja niti intervalnog certifikata.

## Definicije
Hσ=exp(σΔ/2), vσ=Hσu, E=||u||²/2, F=E−||vσ||²/2, G=||∇u||². σ>0 fiksan, jedinica L². f=F/E za E>0. Σ=Hσ(u⊗u)−vσ⊗vσ, S=sym∇vσ, J=−∫Σ:S. D=ν(G−||∇vσ||²). Egzaktno F'=J−D, E'=−νG, ∫trΣ=2F. Kovarijanca Σ je PSD. Lσ=sup_x(−λ_min(S)), nenegativan zbog tr S=0. Zato J≤2Lσ F. Donja analogna ograda J≥−2F sup λ_max(S). Nije tvrdnja da su maksimumi ostvareni ondje gdje je Σ velika.

## Selektivna disipacija
Definiraj vjerojatnosnu spektralnu mjeru μ=|û|²/(2E) dk (ili normalizirane Fourierove mase na T³). X=|k|², g=1−exp(−σX), f=E_μ[g], D=2ν E E_μ[Xg]. Budući da Xg=−g log(1−g)/σ i funkcija −y log(1−y) ima drugi izvod (2−y)/(1−y)²>0 na [0,1), Jensen daje
D≥(2ν/σ) F log(1/(1−f)).
E>0 i konačan σ daju f<1. F=0 obuhvaćen je bez dijeljenja F; za E=0 rješenje je nula.
Stoga F'≤2F[Lσ−(ν/σ)log(1/(1−f))]. Za F>0 integriranjem dobivamo log(F(t)/F(s)) ≤ 2∫_s^t Lσ −(2ν/σ)∫_s^t log(1/(1−f)). Negativna desna strana dovoljan je uvjet kontrakcije. Iz E≤E0 i −log(1−f)≥f slijedi i logistička ograda F'≤2Lσ F−2ν F²/(σ E0) za E0>0.

## Egzaktni zakon udjela
f'=J/E−2ν Cov_μ(X,g(X)).
Cov=½∫∫(X−Y)(g(X)−g(Y))dμ(X)dμ(Y)≥0, jer je g rastuća. Viskoznost uvijek nepozitivno doprinosi udjelu sitnijih skala, ne samo apsolutnoj energiji. Jednakost u kovarijanci za spektar na jednoj sferi; nema univerzalno pozitivne donje ograde neovisne o spektru. Nelinearni rad može nadvladati ovu selektivnu disipaciju. Znak f' nije znak F'.

## Vremenska ograda iz energije (R³)
Unitarna Fourierova konvencija. Za jedinični e, eᵀSe=eᵀ∇vσ e. Kako je k·û=0, Cauchy–Schwarz uz projekciju e na k^⊥ daje |eᵀSe|≤c σ^(−3/4)√G, c=1/(√60 π^(3/4)). Naime integral kvadrata Fourierova faktora nakon izdvajanja |k|û iznosi (2π)^(-3)∫exp(−σ|k|²) cos²θ sin²θ dk = σ^(−3/2)/(60π^(3/2)). Kutni prosjek je 2/15. Uniformno u e i x, Lσ≤c σ^(−3/4)√G.
Iz E'=−νG slijedi ∫_s^t Lσ≤c σ^(−3/4) sqrt((t−s)(E(s)−E(t))/ν).
Zato log(F(t)/F(s))≤2c σ^(−3/4)sqrt((t−s)ΔE/ν)−(2ν/σ)∫ log(1/(1−f)).
Odbacivanjem posljednjeg nenegativnog gubitka dobiva se gornja eksponencijalna ograda, primjenjiva i na F(s)=0 preko Gronwalla. Zamjenom ΔE≤E(s) može se dobiti apriorna, ali još šira ograda. Za τ=σ/ν kompresijski eksponent je 2c sqrt(ΔE)/(ν σ^(1/4)). Konačna energija i apsolutna neprekidnost integrala G ne daju uniformnu stopu ΔE=o(ν²√σ). Nije dokaz globalne regularnosti. Za T³ i volumni prosjek koristiti diskretni C_T(σ)=½sqrt(Σ_{k≠0} exp(−σ|k|²)) umjesto R³ konstante; u Galerkinu zbroj samo po zadržanim modovima.

## Novi numerički test
[Reprodukcijski kod](../evidence/FIELD-GAUSS-SCALE02/audit.py). Neforsirani puni periodički konvektivni operator, Leray, RK4, strogi komponentni rez |k_j|<N/4. ν=.04, σ=.12, T=.2. Početak FIELD-3-0 b−εw i njegov globalni negativ (isti početni modalni iznosi); N=16, dt=.01/.005; N=24, dt=.005. 206 snimki. Ovo su računi konačnog Galerkinova sustava; nisu kontinuumski certifikati.

| znak | N | dt | E(T) | F(T) | f(T) | J(0) | ∫J (trapezi) |
|---|---:|---:|---:|---:|---:|---:|---:|
| + |16|.01|.549629294241966|.086972299730354|.158238108196733|−2.972702812e−5|.000556255061178|
| + |16|.005|.549629294238914|.086972299729920|.158238108196822|−2.972702812e−5|.000556277678803|
| + |24|.005|.549629294174463|.086972300064052|.158238108823300|−2.972702812e−5|.000556278089842|
| − |16|.01|.549628163807010|.086983060086355|.158258011168615|+2.972702812e−5|.000567711224136|
| − |16|.005|.549628163803958|.086983060085923|.158258011168707|+2.972702812e−5|.000567733889974|
| − |24|.005|.549628163734960|.086983060439848|.158258011832510|+2.972702812e−5|.000567734326222|

E(0)=.5625000625, F(0)=.088680426458523, f(0)=.157654073964699. Maksimalni apsolutni defekti diferencijalnih identiteta: E' 4.17e−17; f' 3.86e−17; F' 1.57e−17. Najmanja Jensenova margina .0012178078846, najmanja kovarijanca .0247637121387. Oba početna polja imaju isti spektar, ali suprotni J(0); u oba slučaja F pada, dok f raste. Izvršeni test ne ograničava sve faze ili proizvoljne podatke.
Gruba vremenska ograda bez disipacijskog člana na N24 daje F(T)≤1.60589 odnosno 1.60610, više od ukupne početne energije .5625; ne daje korisnu numeričku kontrakciju u ovom pokusu. N16 daje oko 1.1525. Pozitivnost margina testirana je samo na uzorcima; eigenvalue maksimum uzorkovan je prostorno. Nije preuzet arhiv 96³–384³ u ovom ciklusu.

## Smjer
Zadržati egzaktni potpisani zakon f i stvarnu prostorno ponderiranu kontrakciju Σ:S umjesto sup L. Tražiti uniformnu kritičnu kontrolu napajanja na vremenskim prozorima i odvojiti utjecaj susjednih skala od udaljenih. Ne pretpostavljati da f ili J moraju opadati; testirati napunjeni rep, male ν i konvergenciju visokih derivacija. Glavni PDF 3.0 i native Core neizmijenjeni.
