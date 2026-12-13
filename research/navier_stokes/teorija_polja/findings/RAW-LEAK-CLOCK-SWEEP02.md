# RAW-LEAK-CLOCK-SWEEP02 — dinamička konkurencija, osam punih periodičkih DNS putanja
13.12.2026. Nastavak RAW-LEAK-CLOCK-COMPOSITION01, RAW-GEOMETRY-QUANTILE-COMPOSITION01, BRIDGE08–10, BRIDGE-FEEDBACK-COMPOSITION01 i RAW-PROJECTED42. Globalna regularnost R³ OPEN.

## 1. Egzaktni zajednički sat
E=||u||²/2, C=||Λ^(1/2)u||²/2, Z=||Λu||²/2, B=||Λ^(3/2)u||²/2, E'=-2νZ, γ=2νZ/E. Za C>h, H=∫w dα=h, w=r²/(r²+K²), L=2∫w(1-w)dα, dα=r|û|²dξ/2. Q=KE, Θ=2(C-h)/Q≤1. B=B_H+K²h. F=(log Q)'=P_H/L−2νB_H/L−γ.
τ_E=log(E0/E), τ_E'=γ. Q(t)/Q(s)=exp(∫[P_H/L−2νB_H/L−γ]dt). Na γ>0, dlog Q/dτ_E=P_H/(γL)−2νB_H/(γL)−1. Preokret Q zahtijeva promjenu predznaka F; to nije neovisna prognoza bez procjene budućih radova.
Fiksni RAW rez k, λ=19νk²/8, z=Z_k/E, a=A_k/E. z'+(λ−γ)z=(J_a+J_c−νR_low−D_k)/E; a'=(I_k−J_H)/E+γa. Kernel exp(−λ(t−s)) E(s)/E(t). Pomični rez zahtijeva dodatnu derivaciju multiplikatora. D_k=d_k−J_H nije ista rezerva kao kvantilni P_H niti kao advectorski R_K. Ne zbrajati disipaciju više puta.
Geometrija: P_v/C=4κ_K; M'=4κ_K−(19ν/84)(B/C−Z/E)−R_K/C, R_K=(149ν/84)B−P_w. B/C≥Z/E. Egzaktni uvjetni kriteriji iz prethodnih radova ostaju, ne univerzalne ograde. Konačni E ne isključuje rast Q.

## 2. Stvarni spremljeni rezultati, pregledani iz lokalnog JSON-a
Puni projicirani periodički nestlačivi 3D NS, rotacijski pseudospektralni N=P(u×curl u), RK4, strogi komponentni 2/3 rez, [0,2π]^3, prostorni prosjek. Zajednički početni Fourierovi modovi 0<|k|²≤16; dvije zadane polarizacije, fazni pomak, E0=1, C0=2.7139683946611632, h=.2 C0 (dijagnostički, bez dokazane malosti), K0≈5.837829298609261. Fiksni RAW k=2, izlazi svakih .01. Nema forsiranja. 272 vremenskih uzoraka preko osam putanja. Tablica iz stvarnog spremljenog rezultata, ne iz ranijih nepotvrđenih poruka. 
|N|dt|ν|sign|T|E(T)|Q(T)/Q0|max Q/Q0|F(T)|max rubni B| max rubni Q4|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|24|.005|.001|+|.24|.9953351578024185|1.5295605744574536|1.5295605744574536|2.0003006064232487|.35846722859496577|.5046513251996494|
|32|.005|.001|+|.24|.9952778252926415|1.58678127305255|1.58678127305255|2.5052208723830747|.2597370521821458|.43772782348823164|
|32|.0025|.001|+|.24|.9952778797721653|1.5867848482694573|1.5867848482694573|2.5052214291315664|.2597412907032193|.4377340809109262|
|48|.005|.001|+|.24|.9952502269271124|1.6130736982555802|1.6130736982555802|2.8185840713341377|.17668247228896705|.3677559767070003|
|32|.005|.02|+|.24|.9122895757168845|1.2733759612937718|1.2733759612937718|1.0169331200314597|.1946044689180699|.3502242271287552|
|32|.005|.001|−|.24|.9952642910161016|1.5979657185861142|1.5979657185861142|2.5695826053173922|.26075848708814553|.43507486666871376|
|32|.005|.08|+|.6|.39435915540329536|.21112232849661455|1|-4.007680375394468|.12181621296386504|.22546171306002621|
|48|.005|.02|+|.6|.7235421613009734|1.2315884994526223|1.3778694516933199|-.8542539858269569|.29509317103112104|.47615383092267094|

Q4 denotes the palinstrophy-like fourth spectral moment, distinct from concentration Q=KE. The largest sampled Q for ν=.02,N=48 occurs at t=.39. F(.38)=+.04402876, F(.39)=−.01795191; linear root estimate .3871, not a certified root. There is also initial decay (F(0)=−.56322860), followed by growth, then decay. ν=.08 sampled Q always falls. ν=.001: final F remains positive, no terminal turnover seen. At N=32 reducing dt changes Qratio by 3.5752e−6; N=32→48 at same dt changes it by .0262924, so spatial convergence not closed. At N=48 low ν, E loss .4749773%, Q growth 61.30737%; finite energy loss does not force Q monotonicity.

## 3. Signed integrated clock (trapezoid, sample spacing .01)
Columns are ∫source, ∫absorption, ∫γ and error ∫F−log(Q(T)/Q0).
|N,ν,dt,sign,T|source|absorption|leak|error|
|---|---:|---:|---:|---:|
|24,.001,.005,+,.24|.43506438514719126|.005653005031026085|.0046762363389869915|-.00024534413859761406|
|32,.001,.005,+,.24|.4726801223819498|.006453498612229363|.004733922776032951|-.0002149068884771954|
|32,.001,.0025,+,.24|.47267993599607216|.0064535585040299|.004733927899551195|-.00021741141235687156|
|48,.001,.005,+,.24|.48987193220293035|.007146152895930363|.004761665030370943|-.00017737399972755918|
|32,.02,.005,+,.24|.4522956668018593|.11907545098504471|.091806491061275|-.0002578860903188207|
|32,.001,.005,−,.24|.47975039798293495|.00648307359204351|.00474758510577869|-.00021165512930465535|
|32,.08,.005,+,.6|.988458234241807|1.6135095372640074|.9304890509907056|-.00022279642143185898|
|48,.02,.005,+,.6|1.3712621837852201|.8395670573124301|.3236000757458864|-.00020974840603846245|

Max sampled |RAW residual| 3.3306690738754696e−16; donor 4.440892098500626e−16; nonlinear energy work 5.551115123125783e−16. Small algebraic defects do not certify PDE convergence. D at fixed k=2 was positive at all sampled points (global minimum .0028152943068859206); this does not force Q to decay. Full-resolution high derivative tails significant. No rigorous time enclosure, continuum R³ transfer, universal sign, or proof-ledger promotion.

## 4. Reproducibility and provenance
[check.py](../evidence/RAW-LEAK-CLOCK-SWEEP02/check.py), commit 276b601960b9242d0c7fac918d4ddf22e465f055. Original local simulator SHA256 1b7b526356bceb82425ae2e704f483dc89c43e806ea6034012b8eac44e10e9da; repo copy changes only driver (all eight cases in one invocation, portable output). Run python check.py with NumPy and SciPy; it writes the full JSON incrementally. Original local eight-run JSON SHA256 734b080f9add806dffe29db7f9c1211549feb88df640bf5540da35ad1b1aaf6b, 229057 bytes. Original file was inspected, but its complete bytes were not transferred to GitHub by the available text interface; summary and reproducible code are committed. No additional DNS run this integration turn. Earlier numerical statements lacking accessible execution records remain unverified. Next: independently refine dt, 64³/96³/128³ or beyond with tail gates and save full Fourier fields, longer low-ν prefixes and donor renewal. Keep signed F integrated, including early decay and late regrowth if any. Do not equate finite samples with universal lifespan.
