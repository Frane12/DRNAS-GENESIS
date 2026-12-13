# FIELD-GAUSS-SCALE04 — potpisano istezanje vrtložnosti i apsorpcija međuskalskog ostatka
13.12.2026. · Nastavak FIELD-GAUSS-SCALE01–03. Egzaktni identiteti i dovoljne ograde za glatke nestlačive tokove na T³/R³ (periodičnost ili dovoljno opadanje). Dvanaest novih lokalnih Fourier–Galerkin/RK4 integracija, 222 vremenska uzorka. Globalni R³ OPEN. Nema intervalnog certifikata, native Core ni CI izvršenja.

## 1. Potpisani glavni dio
Hσ=exp(σΔ/2), v=Hσu, S=sym∇v, ω=curl v, A=∇v(∇v)^T, Σ=Hσ(u⊗u)−v⊗v. R=Σ−σA≽0 (FIELD-GAUSS-SCALE03, Gaussova kovarijancijska ograda).
F=E−||v||²/2, Gσ=||∇v||², D=ν(||∇u||²−Gσ), Pσ=∫ωᵀSω, J=−∫Σ:S. F'=J−D.
Identitet −∫A:S=Pσ slijedi usporedbom konvektivnog i vrtložnog oblika enstrofijske bilance za solenoidalni v: −<∇v,∇[(v·∇)v]>=−∫A:S, a curl konvektivnog člana daje Pσ. Nije potrebno da v samostalno rješava NS. Stoga J=σPσ−∫R:S. Pσ je potpisan, ne zamjenjuje se pozitivnim dijelom. R je kovarijancijski ostatak, ne PDE rezidual.
Srodna egzaktna razlaganja Gaussova energetskog toka i odnosi između istezanja vrtložnosti i deformacije poznati su iz literature: P. L. Johnson, Phys. Rev. Lett. 124, 104501 (2020), https://doi.org/10.1103/PhysRevLett.124.104501 (i erratum 2021); J. Fluid Mech. 922, A3 (2021). Nema tvrdnje o prvenstvu.

## 2. Apsorpcija ostatka viskoznošću
Parseval daje ∫tr R=2F−σGσ=∫[1−(1+σ|k|²)e^(−σ|k|²)] |û|² dk, odnosno diskretni zbroj na T³.
Za x≥0: 1−(1+x)e^(−x)≤x(1−e^(−x))/2. Dokaz: dvostruka razlika je x−2+(x+2)e^(−x), nula pri x=0, derivacija 1−(1+x)e^(−x)≥0.
Zato ∫tr R≤σD/(2ν). Lσ=sup_x(−λ_min(S)), te −∫R:S≤Lσ∫tr R.
F'≤σPσ−[1−σLσ/(2ν)]D. Ako je σLσ/(2ν)<1, ostatak se može apsorbirati dijelom D, ali Pσ još treba kontrolirati. Na ovim pokusima grubi maksimum ovog koeficijenta prelazi jedan; ne tvrdi se apsorpcija tom grubom ogradom.
Dodatni egzaktni prikaz: B_r=Σ_j (∂_j∇v_r)(∂_j∇v_r)^T, ∂r A_r−ΔA_r/2=−B_r. Iz semigroupa slijedi Rσ=∫_0^σ r H_(σ−r)B_r dr. To objašnjava PSD ostatka i spektralnu težinu traga; ovaj dodatni prikaz nije zasebno numerički testiran u ovom ciklusu.

## 3. Oštrija potpisana svojstvena ograda
Neka ρ1≤ρ2≤ρ3 budu eigenvalues R, λ1≤λ2≤λ3 eigenvalues S. Von Neumannova tragovna nejednakost i tr S=0 daju
−R:S≤−(ρ3λ1+ρ2λ2+ρ1λ3)=(ρ3−ρ2)(−λ1)+(ρ2−ρ1)λ3.
B*=σPσ+∫[(ρ3−ρ2)(−λ1)+(ρ2−ρ1)λ3]dx.
Za svaki prozor [s,t], F(t)−F(s)≤∫_s^t(B*−D)dr. Dovoljan uvjet pada je negativan integral. B* može biti manji od nule. Izotropni dio R ne ulazi u rad. Ograda koristi trenutni puni u i nije apriorno skalarno zatvaranje. Za certifikat treba kontrolirati prostornu i vremensku pogrešku, sve potrebne prozore, potom sve dovoljno fine skale.

## 4. Izvršena numerika
[Reprodukcijski kod](../evidence/FIELD-GAUSS-SCALE04/audit.py), Python/NumPy. Koristi isti generator kao SCALE03: FIELD-3-0 b−εw, obrat u→−u, nasumična superpozicija devet fiksnih valnih vektora seed 20261213. Isti početni koeficijenti na različitim mrežama. ν=.04, σ=.12, T=.2, puni periodički konvektivni operator, Leray, RK4, strogi komponentni rez |k_j|<N/4. N16 dt=.01/.005, N24/N32 dt=.005; dijagnostika svaki drugi korak, trapezi. Norme su volumni prosjeci; neovisnih početnih stanja tri, ne dvanaest. Integracija samo do .2; prirodno Gaussovo viskozno vrijeme σ/ν=3, pa to nisu puni viskozni prozori.

| N | dt | početak | ∫D | ∫J | ∫B* | ∫stara kombinirana SCALE03 ograda |
|---:|---:|---|---:|---:|---:|---:|
|16|.01|base|.00226453|.00055616|.00171260|.01701925|
|16|.01|reverse|.00226522|.00056762|.00172435|.01702234|
|16|.01|random|.01784366|−.00131725|.01049527|.04920693|
|16|.005|base|.00226444|.00055626|.00171262|.01701921|
|16|.005|reverse|.00226514|.00056771|.00172438|.01702229|
|16|.005|random|.01784316|−.00131709|.01049502|.04920611|
|24|.005|base|.00226444|.00055626|.00171231|.01702192|
|24|.005|reverse|.00226514|.00056771|.00172407|.01702514|
|24|.005|random|.01792447|−.00101411|.01071908|.04927858|
|32|.005|base|.00226444085734|.00055625547413|.00171230489276|.01702192934431|
|32|.005|reverse|.00226513669136|.00056771166236|.00172405977620|.01702514024290|
|32|.005|random|.01792463898960|−.00101438753530|.01071931486980|.04927318057343|

12/12 uzorkovanih integrala ∫B*<∫D; N32 pozitivne rezerve .00055213596/.00054107692/.00720532412. Smanjenje prethodne ograde na N32 89.9406%, 89.8734%, 78.2451%. Maksimalni defekti razlaganja J 8.19e−18, enstrofijskog identiteta 5.55e−17, traga R 3.75e−16; najmanja uzorkovana eigenvalue R 6.02398e−5. Minimum margine integrirane po prostoru svojstvene ograde za W=−∫R:S na pojedinačnim snimkama .00574196, minimum σD/(2ν)−∫tr R .0005950833. Koeficijent σLσ/(2ν) na N32 doseže ~1.683/1.684/2.209; gruba apsorpcija nije dokazana. Na random N24→N32 relativna razlika ∫J ~.027%, ali to je samo jedna kratka provjera i ne dokazuje konvergenciju kontinuumu. Ostali zapisi, osobito podslabiji N16, čuvaju se kao negativne kontrole rezolucije.
Svi vremenski integrali su trapezne procjene, ne dokazani intervali. Prolaz nije tvrdnja o kontrakciji svakog međuvremena ni općem R³. Veliki arhiv 96³–384³ nije ponovno preuzet. Glavni PDF i native Core neizmijenjeni.

## 5. Nastavak
Testirati prozore duljine σ/ν, manju ν, više σ i napunjeni rep, uz iste početne modove i nezavisno mijenjanje dt i N. Izvesti aposteriorne ograde kvadrature, rezanja i kontinuumskog reziduala. Zadržati potpisani Pσ, Rσ i viskozni D, ne uvoditi univerzalno slabljenje koherencije. Ključna otvorena obveza: uniformna kritična kontrola svih relevantnih skala i vremena.
