# FT30-GND17 — prvi nelinearni Duhamelov član
11.12.2026. | nastavak GND16. Analitička ograda na R³, periodička numerička evaluacija, bez novog egzaktnog certifikata odziva na R³.

## Analitika
Puni Lerayev projektor P; N(v)=P((v·∇)v). Neka je p0=A exp(νtΔ)U, d=-integral_0^t exp(ν(t-s)Δ)N(p0(s)) ds, p=p0+d, U iz GND16. Egzaktno (∂t-νΔ)d=-N(p0), pa puni rezidual R1=p_t-νΔp+N(p)=N(p)-N(p0)=P((p0·∇)d+(d·∇)p0+(d·∇)d). Ne izostavlja se tlak, ne uvodi se periodizacija u analitičkoj ogradi.
Koristimo Fourierovu konvenciju u(x)=(2π)^(-3) integral exp(ik·x) û(k) dk. M_j=(2π)^(-3) integral |k|^j |Û(k)| dk, B_j=||Λ^j U||₂. Za tri Gaussova potencijala iz GND16, σ>=.65, σ<1, sum |a_i|<4, |k×a_i|<=|k||a_i|. Gaussovi momenti daju M0<=13, M1<=29, M2<=161 (momenti standardnog 3D Gaussa E|Z|²=3, E|Z|⁶=105, Cauchy). Parseval daje B_j<=Σ |a_i| π^(3/4) σ_i^(1/2-j) sqrt(E|Z|^(2j+2)/2^(j+1)), j=0,1,2. Slijede B0<=16, B1<=32, B2<=80. Sve norme su nenormirane na R³. Toplinski multiplikator i P kontrakcije su po modu. Težinska konvolucija i Young:
||d||∞<=377 A²t, ||∇d||∞,F<=2934 A²t, ||d||₂<=416 A²t, ||∇d||₂<=1968 A²t.
Koristi M0 M1=377, M1²+M0 M2=2934, M0 B1=416, M1 B1+M0 B2=1968. S_p<=32A+2934 A²t. Iz triju rezidualnih produkata slijedi ||R1||₂<=37648 A³t+741936 A⁴t². Relativna energijska nejednakost i r(0)=0 daju
||u-p||₂ <= exp(32At+1467 A²t²)(18824 A³t²+247312 A⁴t³).
Ova je ograda za puni neperiodički NS i egzaktno definiran p, uz opravdanost relativne energije (glatko ili Leray–Hopf uz glatku solenoidalnu referencu). Prvi član reziduala O(A³t), a ograda polja O(A³t²) pri t→0 za fiksni A. Ne tvrdi se mala ograda za sve amplitude. Na t=.05 omjer nove i stare konzervativne GND16 L² ograde (512A²t exp(32At)) je .01851 za A=.01, .20322 za A=.1, 119.257 za A=1. Zadnji negativan rezultat: globalne konstante ne daju praktičnu ogradu izvorne amplitude. Povezivanje s GND15 filtriranim putanjama zahtijeva neovisnu kontrolu izračuna p i putanje; egzaktna neperiodička evaluacija d i q nije izvršena. Nema novog racionalnog certifikata vremena odziva.

## Numerička kontrola
Periodizacija istog GND15 U na kutiji B=8, ν=.08, ℓ=.3, X0=(.2,.1,.3), H=.05; puni nelinearni Fourier-Galerkin 2/3 rez. Prvi Picardov član na konačnom prostoru računa se Simpsonovom kvadraturom toplinskog propagatora, putanje za obje reference RK4. Tri A=1 evaluacije koriste već postojeće GND15 DNS tragove (nisu ponovno pokrenute). Jedna nova puna nelinearna RK4 evolucija za A=.1. Svi budući uzorci služe samo ocjeni. ||R1|| u tablici je ||N_Q(p)-N_Q(p0)||, ne uključuje numerički kvadraturni defekt niti odbačene modove; nije gornja ograda punog R³ reziduala.
|A|N|dt|max greška q, toplinska|max greška q, Picard|završni rezidual toplinski/Picard|prvi uzorkovani odziv DNS/toplinski/Picard|
|---:|---:|---:|---:|---:|---:|---|
|1|32|.0025|.05385688666|.00360359254|2.18204765/.17386495|.015/.030/.015|
|1|48|.0025|.05386013990|.00360522101|2.18204809/.17387972|.015/.030/.015|
|1|48|.00125|.05386013990|.00360522101|2.18204809/.17387972|.01375/.030/.01375|
|.1|32|.0025|.00052659581|.00000362343|.02182048/.00017426|.0225/.025/.0225|
104 uzorka (21+21+41+21), uključujući početne i ponovljene; nisu nezavisni eksperimenti. Na A1 najveća greška q smanjena ~14.94x, na A=.1 ~145.33x. Prostorna i vremenska usporedba na A1; A=.1 samo jedna mreža. Poklapanje uzorkovanog prvog 1% odziva ne dokazuje točno vrijeme između uzoraka. Nema tvrdnje o globalnoj regularnosti, kontinuumskoj konvergenciji ili univerzalnom prediktoru.

## Reprodukcija
DRNAS_FT30_GND17_picard.zip, 11858 bytes, CRC PASS, SHA256 217d390857457df3f924b47dfd3ca302b49909b7f5c3fbbfce05a6976cfc9fda. Sadrži picard.py, 4 JSON rezultata i tri izvorna GND15 DNS traga. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python picard.py 32 8 .0025 1 out.json loc8_32.json; analogno 48 .0025 i .00125, loc8_48.json i loc8_48fine.json; python picard.py 32 8 .0025 .1 out.json bez arhivskog argumenta. ZIP lokalno isporučen, binarni GitHub prijenos nije izvršen. Nema zasebnog Core/CI izvršenja. Sljedeće: oštrije prostorne norme stvarnog d i R1, intervalna kontrola neperiodičkog Fourierova integrala i filtrirane putanje za umjerenu amplitudu; zadržati puni Leray i rep. Ne ponavljati tri arhivske putanje bez nove dijagnostike. R³ globalna regularnost UNKNOWN.
