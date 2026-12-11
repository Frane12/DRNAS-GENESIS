# FT30-GND21 — drugi Picardov član i izravna filtrirana ograda na R³
11.12.2026. | nastavak GND20. Analitički puni neperiodički NS i racionalne gornje procjene pogreške; odvojene periodičke numeričke kontrole. Nije novi certifikat vremena odziva. Globalna regularnost R³ UNKNOWN.

## 1. Analitika
U iz GND15–20, u0=A U, ν=.08, ℓ=.3, X0=(.2,.1,.3). N(v)=P div(v⊗v), P puni Leray na R³. p0=e^(νtΔ)u0, p1=p0−∫e^(ν(t−s)Δ)N(p0) ds, p2=p0−∫e^(ν(t−s)Δ)N(p1) ds. Egzaktno R2=N(p2)−N(p1). Umjesto nove globalne H¹/L² ograde, iz distribucijske blage formulacije punog NS (za glatko rješenje ili Leray–Hopf uz pripadne prethodne premise i zaglađivanje) slijedi za e=u−p1:
Gℓ*(u−p2)=−∫ G_{sqrt(ℓ²+2ν(t−s))}*P div[e⊗p1+p1⊗e+e⊗e] ds.
Za rotor iste formule curl P=curl. Nema periodizacije ili spektralnog odrezivanja u ovom identitetu. Za slabo rješenje, blaga formula nakon Gaussova zaglađivanja slijedi distribucijski iz toplinskog propagatora, jer u⊗u je vremenski lokalno u L∞_t L¹_x; filtrirani kerneli imaju potrebne ograde. Koristi se GND19 r1(s)≥||u−p1||₂ i P1(s)=A V+A²D0 s≥||p1||∞ (konstante GND18/19). Nenormirane L² na R³. 
Neka C0=(4πℓ²)^(-3/4), G0=(2πℓ²)^(-3/2). Za preslikavanje tenzorskog L² u vektorski L∞ norme kernela Gℓ*P div i curl Gℓ*div omeđene su C0/ℓ odnosno sqrt(5/2) C0/ℓ². Dokaz: za jedinični smjer n izlaznog vektora i Frobeniusovu normu tenzora Fourierovi kvadrati multiplikatora su |k|²−(n·k)² odnosno |k|²|k×n|²; integracija prema Parsevalu daje C0² puta odgovarajuće Gaussove momente s varijancom 1/(2ℓ²). Za L¹→L∞ koristimo Fourierovu apsolutnu integraciju multiplikatora, dajući sqrt(3)G0/ℓ i 3G0/ℓ²; za veće efektivne širine ove ograde monotono padaju. Racionalne gornje konstante za ℓ=.3: K_v2=3.044, K_ω2=16.1, K_v1=14, K_ω1=79 (π donja Machinova ograda, provjere potenciranjem). Stoga
E_v(t)=∫[2K_v2 P1(s) r1(s)+K_v1 r1(s)²] ds ≥ ||Gℓ*(u−p2)||∞,
E_ω(t)=∫[2K_ω2 P1(s) r1(s)+K_ω1 r1(s)²] ds ≥ ||curl Gℓ*(u−p2)||∞.
Prva dva tenzorska člana su L², posljednji L¹. Za fiksni A,ℓ i t→0, r1=O(A³t²), glavni doprinos E_ω=O(A⁴t³). Ograda degenerira pri ℓ→0.
Za referentnu putanju Y'=Gℓ*p2(Y), Y(0)=X0=X(0), z≥|X−Y| zadovoljava D⁺z≤L z+E_v. Za H fiksan, ||p2||₂≤P2= A B0+A²(f0 H+K0 H²/2)+integral_0^H g(s) ds, g je GND19 gornja ograda ||R1||₂, jer p2−p1=−∫e^(ν(t−s)Δ)R1(s)ds. L=C0 P2/ℓ i Lw=C0 P2/ℓ² omeđuju prostorne operatorne norme grad Gℓ*p2 i grad curl Gℓ*p2. Za drugi identitet koristi se Gaussov moment (m·k)²|n×k|² ≤ u integralu 1/ℓ⁴, m,n jedinični, iz formule za četvrti moment. Tada |q_u(X)−q_p2(Y)|≤E_ω+Lw z. To je gornja ograda uz točno definirano neperiodičko p2 i njegovu putanju, NE evaluacija njihove središnje vrijednosti. Nije dokaz globalne glatkoće.
 
## 2. Racionalna evaluacija
bounds2.py koristi naslijeđene točne racionalne konstante iz GND18/19 bounds.json/sharp.json; nisu iznova neovisno izvedene ovim radom. Eksponencijal prema gore pozitivnim redom do 19 i geometrijskim ostatkom, racionalni gornji zaokret na 10^-14. Sve integrandske ograde monotone; 500 desnih podintervala za E_v/E_ω; z_{j+1}=exp(Lh)(z_j+h E_v(t_{j+1})) prema gore. Za A=.25,.5,1 i H=.015,.02,.025,.05 izvršeno 12 evaluacija, 6000 podintervala, bez DNS premisa. 
|A|H|C1*r1 (samo pogreška polja p1)|E_ω|z|E_ω+Lw*z|
|---:|---:|---:|---:|---:|---:|
|.25|.02|.000476117079|.0000226220278|2.079056e-8|.00002281799583|
|.5|.015|.002157183248|.00016078148593|1.1031912e-7|.00016286497523|
|.5|.02|.004080782403|.00041795549055|3.7776051e-7|.00042510553741|
|1|.015|.01930694181|.00318506416865|2.13296356e-6|.00326613899446|
|1|.02|.03844622528|.00889810252175|7.78405948e-6|.00919549703092|
|1|.05|.5717694882|.4026540173|.0007595500485|.4331149316|
Ograda drugog iterata uključuje putanju; prethodna C1*r1 u tablici je samo pogreška polja na istoj točki. Pri A=1,t=.015 omjer 5.91, pri A=.5,t=.02 omjer 9.60. To nije omjer stvarnih pogrešaka. Prag 1% q0≈.028128 A, nova ograda pri kratkim vremenima potencijalno korisna, ali pri A=1,H=.05 i dalje vrlo široka. Nedostaje intervalna evaluacija neperiodičkog p2 i Y; ne smije se periodička vrijednost koristiti kao egzaktni centar R³ ograde. Nema novih obostranih certifikata za A=.5/1. 

## 3. Periodička numerička kontrola
Puni nelinearni Fourier-Galerkin RK4, strogi 2/3 rez, GND15 Gaussova periodizacija, ν=.08, ℓ=.3, X0=(.2,.1,.3), H=.05. Duhamelovi integrali u konačnom spektralnom prostoru Simpsonovom kvadraturom: p1 na četvrtinama koraka, p2 na polovici i kraju, referentne putanje RK4. Četiri arhivske putanje GND18 A=.5/1, N32/48, B8, dt=.0025, ne ponavlja se DNS. Dvije nove pune nelinearne DNS kontrole za A=1 (B8,N48,dt=.00125; B12,N48,dt=.0025). Druga fina kontrola A=.5 nije završila u raspoloživom izvršavanju, nije uključena. 
|A|B|N|dt|max greška q heat|p1|p2|završni R1_Q / R2_Q|prvi uzorkovani DNS/p1/p2|
|---:|---:|---:|---:|---:|---:|---:|---|---|
|.5|8|32|.0025|.0133013278|.0004517869|.0000072920|.02175935/.000727196|.0175/.0175/.0175|
|.5|8|48|.0025|.0133019884|.0004520169|.00000731166|.02176112/.000728300|.0175/.0175/.0175|
|1|8|32|.0025|.0538568867|.0036035925|.00011745785|.17386495/.01159668|.015/.015/.015|
|1|8|48|.0025|.0538601399|.0036052210|.00011778019|.17387972/.01161451|.015/.015/.015|
|1|8|48|.00125|.0538601399|.0036052210|.00011778019|.17387972/.01161451|.01375/.01375/.01375|
|1|12|48|.0025|.0538545768|.0036016657|.00011735143|.17384542/.01159040|.015/.015/.015|
R_Q norme ne uključuju kvadraturni defekt i odbačene modove; nisu gornje ograde punog reziduala. 6 završenih evaluacija (4 arhivske, 2 nove DNS), 146 zapisa uključujući početne, 140 nepočetnih plivajućih usporedbi s R³ analitičkom ogradom (100 podintervala za audit), 0 opaženih prekoračenja uz toleranciju 1e-10. Nije dokaz periodizacijske pogreške. Arhivski q identičan (84 zapisa, max razlika 0). Na B8/N48/A1/finiji dt završne L² greške p1=.00437435077, p2=.00019493703 (22.44x). Maksimalna greška q p1/p2 oko 30.61x, toplinska/p2 oko 457.29x; za A=.5 N48 p1/p2 oko 61.82x. Na B12/N48 (dx=.25 kao B8/N32) i finijem dt trend se zadržava, ne dokazuje kontinuumsku konvergenciju. Nema nove geometrije/ν/ℓ. Zasebna CI/Core NOT_RUN.

## Reprodukcija
DRNAS_FT30_GND21_second_picard.zip, 32791 bytes, 23 stavke, CRC PASS, SHA256 a416784d8039eaa5e6edeb85e6bd43590d0f5f2099368e6f2b66bd2daf4680f0. Sadrži bounds2.py/json, naslijeđene bounds.json/sharp.json, picard2.py, audit.py/json, 6 novih JSON/LOG parova i 4 arhivska JSON-a. python bounds2.py; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python picard2.py 48 8 .0025 .5 p2_a05_48.json a05_48.json (analogno ostale arhivske); python picard2.py 48 8 .00125 1 p2_a1_48fine.json; python picard2.py 48 12 .0025 1 p2_a1_B12_48.json; python audit.py. Lokalni ZIP, nije binarno prenesen u GitHub. PDF/runtime nisu mijenjani. Sljedeće intervalno izračunati sam p2 i Y na R³: drugi Duhamelov član s punim Lerayevim projektorom, uključujući njegov nelokalni doprinos unutar p1 u kvadratnom produktu; ne koristiti curl P=curl za uklanjanje P iz unutarnje nelinearnosti. Kontrolirati rep i vremensku kvadraturu. Tek zatim pokušati obostrane certifikate za A=.5/1. R³ UNKNOWN.
