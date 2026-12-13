# CORE-SHARP26 — stvarni potpisani rad oštrog i glatkog donora
13.12.2026. Nastavak RAW-REVISION08, CORE-SMOOTH10, REMOTE-COMMUTATOR14, CORE-LOCALITY18, CORE-SCHUR21 i GAMMA-PROP25; pitanje #416. Nema tvrdnje o bibliografskoj novosti. Opća regularnost R³ OPEN.

## Egzaktan aktivni protuprimjer
Na T³=[0,2π]³ s prostornim prosjekom i radijanskim valnim brojem, uz cijeli m≥16, K=2m, ρ=1/16, zadaj p=(m−1,0,0), q=(2,2,0), r=p+q=(m+1,2,0), h=(0,5m,0). Neka u=(1,−1,0)sin(q·x)+e₃[sin(p·x)+sin(r·x)+sin(h·x)]. Solenoidalno, realno, glatko, E=5/4 za svaki m. Uvodimo W=clip((|k|²/K²−1)/3,0,1), U_s=1_{|k|≥m}, U_g=clip((|k|²/m²−1)/3,0,1), B=<u,Uu>/2, F=<u,Wu>/2, V=W−ρU, Z=F−ρB, J=<Vu,N(u)> i P=J−ν<∇u,V∇u>+λZ. Dvije dijagnostike nisu identične veličine.

Horizontalni dio a=(1,−1,0)sin(q·x) ima (a·∇)a=0; vertikalni b nema advekcije jer ∂₃u=0. Puni N=−(a·∇)b je solenoidalni, vertikalan i nije odrezan. Trigonometrijski produkt sin(q·x)cos(p·x) daje koeficijent −(m−1)/2 u r, a sin(q·x)cos(r·x) daje +(m−1)/2 u p; h±q ne podudaraju se s početnim modovima. Stoga J_p=(m−1)/4, J_r=−(m−1)/4, J_q=J_h=0 i ukupni J=0. Svi generirani modovi zadržani su u egzaktnom Fourierovu RHS-u.

p je ispod m, r je između m i K, h je iznad 2K; W(h)=1, W(p)=W(q)=W(r)=0. F=1/4 za oba filtra. B_s=1/2, Z_s=7/32>0; B_g=(1+u_r)/4, Z_g=1/4−ρ(1+u_r)/4>0, u_r=U_g(r)=(2m+5)/(3m²). Iz punog operatora:
J_s=(m−1)/64,
J_g=(m−1)(2m+5)/(192m²),
J_s/J_g=3m²/(2m+5)→∞, J_g→1/96.
Oba su aktivna Z>0. Uz fiksnu nisku komponentu, ukupnu energiju 5/4 i normu visokog dijela sqrt(3/2), stvarni oštri potpisani rad raste linearno u m, dok je glatki ograničen. Time je za ovu periodičku obitelj opovrgnuta uniformna procjena |J_s|≤C||∇a||∞||b||² s C neovisnim o m. ||∇a||∞=4 (operatorska norma), pa je omjer (m−1)/384. Ovo proširuje REMOTE14 negativnu kontrolu samog simbola na stvarni energetski rad u aktivnom višku. Ne opovrgava glatki komutator.

## Različit predznak potpisanog izvora
Odaberi ν=1/(10000m), RAW08 λ_s=(31/32)νK², SMOOTH10 λ_g=(19/8)νK². D_W=25m²/2. Budući da D_U≥0 i Z_s>0, P_s≥J_s−νD_W=(m−1)/64−m/800>0. Za glatki filtar SMOOTH10 daje R=Σ(|k|²−(19/16)K²)V(k)|û|²≥0 član po član. Sam h daje R≥(1215/128)m². Zato P_g=J_g−νR≤(2+5/m)/192−1215m/1280000<0 za m≥16 (prvi član pada, drugi raste; strogo već na m=16). Ako λ_g zamijenimo istim manjim λ_s, P_g se dodatno smanjuje jer Z_g>0. Predznak se dakle mijenja već zbog donorskog filtra, ne samo različite λ.

Ovo je početni trenutak, ne S_K kroz cijeli izlet. Viskoznost i podatak mijenjaju se s m. Nema tvrdnje o fiksnoj putanji ili fiksnoj ν pri m→∞. Polja su 2D3C: a(t) je toplinski prigušeni horizontalni posmik, b je linearni advekcijsko-difuzijski pasivni skalar; za svaki m,ν>0 rješenje je glatko. Nije singularnost. Na R³ ova periodička polja nemaju konačnu fizičku energiju; R³ protuprimjer ili uniformna asimptotska ograda nisu dokazani. Dimenzije: u jedinicama brzine U₀ i duljine L₀, J,P imaju faktor U₀³/L₀ u srednjoj energiji, ν fizički =U₀L₀/(10000m), λ faktor U₀/L₀. Z i B su energija po masi; omjeri bezdimenzijski.

## Neovisna reprodukcija
check.py koristi Fraction i punu sparse Fourier konvoluciju, Lerayevu projekciju, neovisno o gornjem trigonometrijskom izvodu. 245/245 m=16..256,512,1024,4096,16384 prolaze egzaktne identitete, solenoidalnost, realnost, ukupno poništenje, aktivni Z, omjer i predznak oba P, uključujući zajednički λ_s. Nema greške zaokruživanja u odlukama; decimalni prikazi su aproksimacije. Nema vremenske DNS integracije, native CORE pokretanja za ovaj novi nalaz ili nove vanjske recenzije. Python standardna biblioteka: `python check.py`. SHA256 koda 3545a582746876500a03093c26698ec1de308f6b57f346c622b865c0153ef94e; rezultata df3e8ebe5de0520e9107976f531c14e390ee012eb51179c3b51e0d412a3d7289. Git blob koda ee03cf356b147ac532674f7e8dff243d51996868.
|m|J_s|J_g|P_s|P_g|
|---:|---:|---:|---:|---:|
|16|.234375|.01129150390625|.2170384765625|−.00390468114217|
|128|1.984375|.01053714752197|1.84563137207031|−.11097078372985|
|4096|63.984375|.01042047981173|59.5443812538147|−3.87758733643815|
|16384|255.984375|.01041762024397|238.224381250954|−15.5415901931937|

## Kontrolna točka revizije
Početni HEAD 83d8b43b44ea5b2d3ea43e74499661d4fd844c25. Pročitani RAW08 (e010b1754acd6868cc687fc1b16e91d56024e81e), SMOOTH10, LOCALITY18 (da3863ef29709800caafea9b847a4789efb538f6), SCHUR21, REMOTE14, LIFETIME13, INDEX (198abdf97499b9d222711515ccce2775b7941643), EXIT63_PENDING (d385df44d79f0f28a01dc6b661ab0232333f791d), README (CORE 0.41.3, GENESIS, YM, NEMESIS, NHC, Memory Firewall, Research Director). Izlistano 25 otvorenih PR-ova; pregledani #418–420, #422 i EXIT68 #413. Provjerena stvarna izvršenja #418 run 49126112274 (1/1 job), #419 49126373116 (4/4), #420 49127599540 (4/4), #422 49128354714 (1/1), svi SUCCESS. Provjereni native audit logovi #418 i #422. To nije neovisna certifikacija njihovih fizikalnih tvrdnji; nisu ponavljani ni spojeni u main ovim ciklusom. Novi dispatch nije dostupan kroz konektor; odvojeni izvršni MATH1–6/MATH-GUARD nisu inventarizirani. Stvarni native rezultati su ovi raniji poslovi, ne SHARP26.

Library pronašao plan 11.12., izvornu sintezu 2.6 (71 str.) i Intervalna_provjera_016 (9 str.); pročitani početni dijelovi. Razgovori navode genealogiju EXIT02→03/12/24 za 2.03/2.22→2.25/2.48, a EXIT66–69/Intervalna_provjera_016 navode 4.29<t*<4.35 za prag .16 uz računske premise. ZIP-ovi EXIT03/24 i potpuna originalna genealogija s hashovima i PDE adapterom nisu pronađeni u ovoj pretrazi; ne proglašavati potvrđeno. EXIT63 binarni uvoz i dalje pending. Ranije posebne obitelji ne izjednačavati s univerzalnim R³. Ne ponavljati stare DNS, FT31-J arhive već imaju REMOTE14/LIFETIME13 obradu. Sljedeća obveza #416: zadržati glatki U za daleku lokalizaciju, dokazati uniformni potpisani bliski impuls na svim dovoljno visokim skalama fiksne putanje, ne zaključivati lifetime iz predznaka u t=0. Zasebno riješiti full-R³ adapter i terminalni prag posebnog ulaza. Nema promjene dokaznog ledgera.

Lokalni nasljednik PROP25 je 432 str. (430+2); osnovni PDF SHA256 b7ac24cc61c1afc3ebf4fdb57a7752c80938b1019629cd6cbb705ca1a7a33321. Novi PDF SHA256 34a8b486d435292da90e8d8204bd5dce7e96cfff7c285fd97701e67c502b57be; ZIP e4754903675507321e8124082affa90ba27aef6d03a00db2421f9bf8d8dc8d4e. Prethodnih 430 stranica tekstualno identično, tri rendera identična, obje nove stranice vizualno pregledane. Neposredno prije upisa pronađen konkurentni SUPPORT26, HEAD 955d7b220e4d5d63f19d00026b89304452797d73; njegov indeks ostaje. Ne tvrdi se da su sve paralelne PDF grane objedinjene niti da su novi binarni artefakti na GitHubu. Neovisno odabrana 2D3C obitelj, m, ν i dvije dijagnostike za falsifikaciju.
