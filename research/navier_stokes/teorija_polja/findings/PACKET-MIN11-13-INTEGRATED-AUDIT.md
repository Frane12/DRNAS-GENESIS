# PACKET-MIN11–13 — spektralno napajanje, memorija i nelinearni obrat
12.12.2026. | Dokumentacijski audit; R³ UNKNOWN; neovisna matematička recenzija otvorena. Main baza 4a223fdf45a7b657b92429840fdc251cf97e2623.

## Provenijencija
- MIN11: [CI 48955634647](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48955634647), [izvorni kod i izvod](https://github.com/Frane12/DRNAS-GENESIS/tree/20ba89e7cf93ab8dba1f9b46b4e5e7a70070fb76/research/navier_stokes/teorija_polja/evidence/PACKET-MIN11), head 20ba89e7cf93ab8dba1f9b46b4e5e7a70070fb76, 7 DNS + smoke + native.
- MIN12: [CI 48964635945](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48964635945), [PR 397](https://github.com/Frane12/DRNAS-GENESIS/pull/397), head 60b966d17b5c507bf5139faedd5654d978ae1e33, 8 DNS + smoke.
- MIN13: [CI 48965252962](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48965252962), [PR 398](https://github.com/Frane12/DRNAS-GENESIS/pull/398), head 56146c7f25198fdb820ad01aee2f72ea8b417ea8, 8 DNS + smoke.
- [Strojno čitljivi audit svih MIN13 prijelaza i manifest artefakata](../evidence/PACKET-MIN11-13/audit.json). GitHub digest i veličine su metadata, bajtovi ZIP nisu lokalno hashirani. Audit iz logova; nema nove simulacije ni native Core pokretanja u ovoj integraciji. MIN11 native status SUCCESS nije dokaz PDE tvrdnje.

## Egzaktne relacije i uvjetni most
Glatko nekompresibilno, neforsirano NS, konstantna nu>0, periodički T³ ili dovoljno glatki konačnoenergijski R³ na kompaktnom intervalu postojanja. N=P(u×curl u), L=nu Δu, u_t=N+L. P je Leray; tlak nije odvojen od projekcije. Q_K ortogonalni Fourierov pojas K≤|k|<2K. Periodički DNS je na [0,2π]^3 s volumenski normiranim L², strogim 2/3 rezom, RK4; R³ nema volumensku normu, koristi unitarnu Fourierovu transformaciju.

MIN11: za k≠0, Nhat(k)=−i Σ_{p+q=k}(k·u_p)P_k u_q. A_k=Σ|u_p||u_q|; B_k=Σ|k·u_p| |P_k u_q|/|k|; 0≤|Nhat|/|k|≤B_k≤A_k≤2E. Modalni eta= [A_k/(2E0)] [B_k/A_k] [|Nhat|/(|k|B_k)], nulti nazivnici daju nulu. U cijelom pojasu neka F_K=||N_K||₂, O_K=|| |k| A_k ||₂; chi_K=F_K/O_K. Uz S_K=(Σ_shell|k|²)^(1/2), F_K≤O_K≤min(2E,4√(E E_tail(K/2)))S_K. Na R³ zamijeniti sumu integralom, faktor (2π)^(-3/2), S_K~K^(5/2). Ovo nije donja granica fizičkog radijusa.

MIN12: X_K=||u_K||₂, E_K=X_K²/2, G_K=||∇u_K||₂², J_K=Re<u_K,N_K>. E_K'=J_K−nu G_K egzaktno. Bcap=4√(E E_tail)S_K, q=J_+/(X_K Bcap) ∈[0,1], nula za nulti nazivnik. X_K'+nu K² X_K≤q Bcap gotovo svuda, iz norme i pozitivnog rada. Theta_K(t)=nu K²∫₀ᵗ exp(−nu K²(t−s))q_K(s)ds. Za neforsirani fluid E≤E0:
X_K(t)≤exp(−nu K²t)X_K(0)+(C√E0/nu)√K Theta_K(t) sup_{s≤t}√E_tail(K/2,s).
Uvjetni kriterij: za pojedinačno rješenje i svaki konačni T, lim_{K=2^j→∞} sup_{t<T}√K Theta_K(t)=0. Dokaz implikacije: M_j=sup_{t≤T'} X_{2^j}(t), T'<T; M_j≤X_j(0)+epsilon_j (Σ_{i≥j−1}M_i²)^1/2 uz epsilon_j→0 uniformno u T'. Za s>0 kvadrirati, pomnožiti 2^(2sj), sumirati j≥J, zamijeniti sume; geometrijski zbroj ≤C_s 2^(2si). Uz 2 C_s sup epsilon_j²<1 apsorbirati visoki rep; preostali rub j=J−1 ograničen je E0. Kompaktni glatki prefiksi i početni H^m za svaki potreban m opravdavaju konačnost sume (npr. viša Soboljevljeva norma); dobiva se uniformna H^s ograda i standardni nastavak za s=3. Nije dokaz da NS ispunjava premisu. Neovisna recenzija potrebna. q,Theta,R su bezdimenzijski; nu K² je stopa [1/vrijeme] u fizičkim jedinicama; faktor √K traži konzistentnu referentnu duljinu. Fixed-energy R³ dilatacija u_lambda=lambda^(3/2)u(lambda x) čuva chi na skaliranom pojasu; periodička sinusna kontrola E=.75, chi=.35355339059327373 za K=1,2,4,8,16. Odbacuje se univerzalni trenutni pad chi samo iz E0.

MIN13: R_K=J_K/(nu G_K) kada G_K>0. R'=(J'−R nu G')/(nu G). DN(u)[h]=P(h×curl u+u×curl h). J'=||N_K||²+Re<L_K,N_K>+Re<u_K,Q_K DN(u)[N]>+Re<u_K,Q_K DN(u)[L]>. G'=2Re<−Δu_K,N_K>+2Re<−Δu_K,L_K>. Šest članova daje R'; pri R=1 predznak R' opisuje lokalni prijelaz (nije trajno gašenje). Izravni ||N_K||²≥0; znak obnove nije apriorno fiksiran. M_K=Re<u_K,Q_K DN(u)[N]> je ključna meta. Nelinearna obnova nije sama po sebi dokaz geometrijskog poništavanja: transport, deformacija i tlak još nisu odvojeno auditirani. Pojasevi nisu materijalne jezgre vrtloga.

## Numerički rezultati i negativne kontrole
MIN11, optimizirani N96, nu=.0005, t=.1, potpuni pojasevi:
|K|eta=F/cap_E0|O/cap_E0|chi=F/O|
|--:|--:|--:|--:|
|2|.03474749|.48098958|.07224167|
|4|.01360698|.29130995|.04670963|
|8|.00267457|.10882250|.02457733|
|12|.00081360|.04747146|.01713862|
|16|.00034269|.02425967|.01412578|
K24 nepotpun, izostavljen. Omjer eta(2)/eta(16)≈101.4, fit krajnjih točaka chi~K^(-.785), ne univerzalni eksponent. Uzorkovanje 4 odabrana moda po pojasu nije statistički reprezentativno.

MIN12, N96 isti ulaz, t=.1: K4/8/12/16 kritična memorija √K Theta=2.10038e−6/3.21991e−6/3.43317e−6/4.25851e−6: raste, ne dokazuje asimptotski uvjet. U duljem N64 nu=.005 K8 R=7.855 na .14, −2.334 na .16, ispod 1 na svim kasnijim spremljenim uzorcima do .4; E_total 10.438729→6.586679. MIN12 približna amplitudna kvadratura podcjenjuje X (N96 max relativno .5578%, N48 random prepolovljen dt približno prepolovi apsolutni defekt). Ne koristiti kao certificiranu ogradu. MIN13 RK4-stage energetska knjiga poboljšava energetsku bilancu, ali ne popravlja MIN12 amplitudnu kvadraturu.

MIN13: 13 silaznih i 7 uzlaznih prijelaza; 13/13 silaznih ima −nonlinear_renewal>direct_nonlinear u linearno interpoliranim članovima. Ponavljanja rezolucije/vremena nisu neovisni događaji. N64 nu=.005 K8 silazni interval [.1493051973,.1498336398]; t_linear=.1495134500, R'≈−669.6126. Članovi redom izravni N +7416.6621, izravni L −1.7301, obnova N −8113.0147, obnova L +30.5446, nazivnik N −3.5055, nazivnik L +1.4309. Drugi maksimalni dt daje t_linear=.1495134420, ali lokalni adaptivni korak oko prijelaza praktički identičan; razlika 8e−9 nije neovisan certifikat preciznosti korijena. N64/N96 pri nu=.0005 K4 silazni t≈.07999248/.08056481; nema kontinuumske prostorne konvergencije. Najveći normirani FD defekt 1.2484192556295985e-7; apsolutni shell energetski defekt 2.2278546307763492e-7. FD test potvrđuje diferenciranje diskretne dinamike, ne PDE konvergenciju. U istom adversarijalnom ulazu viši N192/256 već pokazuju znatan odrezani RHS; vidi [prethodni audit](FIELD-ADVERSARIAL-STRESS-COMPLETED.md). Ni mala bilanca ni obrati ne isključuju singularnost.

## Dalje (MIN14 prijedlog, NOT_RUN)
Rastaviti M_K koristeći DN(u)[h]=−P[(h·∇)u+(u·∇)h], h=N. Usporediti advekcijski i deformacijski doprinos, a korekciju P=I−∇Δ^(-1)div računati kao zasebnu dijagnostiku bez dvostrukog brojanja. Za globalni L² rad protiv solenoidalnog u_K, gradientni dio izlaznog Leraya nestaje; unutarnji Leray u h=N ostaje i može promijeniti članove. Odvojiti unutarnju tlačnu korekciju h od izlazne. Testirati sve predznake, uključujući uzlazne prijelaze. Prioritet: dovoljno razlučeni zajednički horizont, nezavisno manji CFL, padding rezidual, korijen s vremenskom ogradom, odvojene R³ analitičke provjere. Ne usvajati znak obnove ili konačni minimalni paket u dokaznu memoriju. Glavni PDF 2.9 ostaje neizmijenjen; ovaj dokument je verzionirana tekstualna dopuna, ne novi PDF.
