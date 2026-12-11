# FIELD-PRESSURE-COHERENCE — kutna koherencija bliskog izvora tlaka
11.12.2026. Nastavak FIELD-PRESSURE-RADIUS. Egzaktni identiteti, sedam novih periodičkih 3D proračuna, neovisna kvadratura jezgre. R³ UNKNOWN.

## Analitika
Za glatko solenoidalno u bez sile, A=grad u, S=sym A, H=Hess p, g=tr A²=|S|²−|ω|²/2, −Δp=g. H₀=H+gI/3. Za fiksni R>0 definirati K_R g=PV integral_{|z|<R} (3nnᵀ−I)g(x+z)/(4π|z|³) dz, n=z/|z|. Ovo je bliski beztragovni Hessov dio, kontaktni −gI/3 nije uključen. M(x,r)=(1/4π)∫_{S²}(3nnᵀ−I)g(x+rn)dΩ. H_R=∫₀ᴿ M(x,r)dr/r. Samo kutna komponenta stupnja 2 daje M; konstantni, linearni i sferno simetrični izvori daju nula. Ako je g C⁴ lokalno, Taylor i sferni četvrti moment daju M=(r²/5)dev Hess g+O(r⁴), H_R=(R²/10)dev Hess g+O(R⁴). Ostatak ovisi o četvrtim derivacijama, nije apriorna kontrola uniformna kroz moguću singularnost. Iz oduzimanja konstantnog i linearnog člana i ||3nnᵀ−I||op=2 slijedi ||H_R||op≤(R²/2)sup_{B_R(x)}||Hess g||op.
Egzaktni Fourier multiplikator na R³, odnosno na periodički proširenom glatkom g: H_R_hat=(I/3−kkᵀ/|k|²) [1−3j₁(|k|R)/(|k|R)] g_hat; k=0 daje nula. Slijedi iz ∫₀ᶻ j₂(s)ds/s=(1−3j₁(z)/z)/3. Ekvivalentno H_R=H₀−B_R*H₀, B_R normalizirana uniformna mjera kugle. Na T³ za ovaj identitet uzeti H₀ s Fourier zero mode nula, integrirati periodički produženo polje preko euklidske kugle. Ne poistovjetiti s ranijim glatkim rezovima diskretnog periodičkog kernela. Faktor f(z)≥0 i ≤min(2,z²/10) iz prosjeka 1−cos(k·y) preko kugle. To je visokopropusni prostorni operator, ne neovisni rezervoar energije.
Za fiksni R i dovoljno glatka polja:
D_tg=−2tr A³−2S:H+2νtr(A ΔA).
D_t H_R=K_R(−2tr A³)+K_R(−2S:H)+K_R(2νtr(AΔA))+[u·∇,K_R]g.
Komutator = PV integral_{|z|<R} K(z)(u(x)−u(x+z))·∇g(x+z) dz. Isto slijedi materijalnim deriviranjem M pri fiksnim r,n oko pomične točke. Nema pretpostavke lokalnog zatvaranja H ili znaka članova. Ako je R=R(t), dodatni član R' M(x,R)/R; za R(x,t) D_tR. SI H_R,g [s⁻²]; M/r [m⁻¹s⁻²]; H_R' i sva četiri člana [s⁻³]; Hess g [m⁻²s⁻²]. Na periodičkoj domeni (ili odgovarajuće opadanje), 1/2 d_t ⟨|H_R|_F²⟩=⟨H_R:D_tH_R⟩ zbog div u=0. Svaki doprinos [s⁻⁵]; to nije kinetička energija. Nema dokaza da tlačna ili viskozna komponenta ove izvedene kvadratne norme uvijek negativna.

## Numerička provjera
Python NumPy/SciPy, puni nelinearni nestlačivi Fourier-Galerkin 2/3 na T³ 2π, RK4, random seed 413 i perturbirani TG kao prethodni pokusi, E(0)=.5 (prostorna srednja specifična kinetička energija), ν=.03, T=.5. N24/32/48 oba polja dt=.025, dodatno random N32 dt=.0125. Sedam izvršenih pokusa, dijagnostika na cijeloj mreži t=0,.25,.5, R=.15,.3,.6,1.2. Nema novih materijalnih parova ili mjerenja vremena obrata. Izvor g iz projektiranog tr A², g_t iz 2tr(A A_t) sa stvarnim projiciranim NS RHS. K_R egzaktni Fourier multiplikator na zadržanim modovima. Tri produkcijska izvora i advekcija projektirani, dijagnostika viših produkata na istoj mreži može sadržavati aliasing; nije egzaktna kontinuumska evaluacija. Rezidual izvorne g jednadžbe uključuje Galerkin/projekcijske i kvadraturne pogreške; normirani defekt H_R jednadžbe = RMS Frobenius ostatka/RMS materijalne derivacije. Vremenski korak kontroliran samo za random N32. Neovisna 100-točkasta Gauss-Legendre kutna kvadratura i adaptivna radijalna integracija 20 kosinusnih modova (k=1,2,4,8,16; četiri R), max apsolutni defekt zz multiplikatora 9.992e−16; ovo provjerava formulu kernela, ne fizičku pogrešku DNS.
Završni E N48 random .47034271985587917, TG .4586613409282715. Div RMS 1.59e−16/5.20e−16. Izvorni g relativni spektralni defekt N24 random/TG .0193311/.0514700, N32 .00197256/.00853670, N48 .0000396426/.000458901. Za R=.3 relativni H_R defekti N24 .0527810/.150899, N32 .00852354/.04181065, N48 .00023640/.00332950. Random N32 dt=.0125 .00852358. Prostorna konvergencija poboljšava bilancu, nije intervalni certifikat.
N48 pri t=.5:
|R|random RMS H_R / RMS H₀|TG isto|random relativni RMS defekt vodećeg R² člana|TG isto|
|---:|---:|---:|---:|---:|
|.15|.02019008|.01837092|.01581427|.01593615|
|.3|.07769479|.07086456|.06316782|.06300620|
|.6|.26927417|.24851751|.25226642|.24345074|
|1.2|.68361119|.66418307|1.02974201|.92068372|
Omjeri normi nisu udjeli energije, nisu univerzalni kritični radijus.
R=.3, N48, t=.5, prostorni srednjaci H_R:član:
|član|random|TG|
|---|---:|---:|
|−2tr A³|.00684258|.01928266|
|−2S:H|−.00311680|−.01142700|
|2νtr AΔA|−.00194509|−.00420232|
|komutator|.00284988|.01022914|
|izravni H_R:D_t H_R|.00463057|.01388242|
Pri t=.5 svi četiri R imaju iste predznake +,−,−,+ na oba polja. Na t=0 TG predznaci +,+,−,− na svim R (kontraprimjer univerzalnoj negativnosti tlačnog doprinosa i pozitivnosti relativnog transporta u toj dijagnostici). Random N48 RMS H_R pri R=.3 raste .046975→.054997→.070185; TG .084971→.086155→.105933 na t=0,.25,.5, uz opadanje globalne E. Tri uzorka, ne tvrdnja monotonosti između njih. Nema kauzalnog isključivanja članova.
## Reprodukcija i nastavak
Lokalna arhiva DRNAS_pressure_coherence.zip SHA256 6102ac7aef5ba99d91461aef02e2dabddd46b606f2033b72fccde64391fc3b42; sadrži coherence.py, check_kernel.py, 7 JSON rezultata, kernel_check.txt, SHA256SUMS. coherence.py SHA256 eebbd0ea8f2f8878cef0fb3481a9991a8f8b2cbf9b168b2b41653eb3e694033e; check_kernel.py SHA256 151a60db975a912119e8efbfb74f9fa91c1414897772544c4644fe08256b97d9. Pokrenuti python coherence.py N dt random ili tg (N=24/32/48, dt=.025; random N32 i .0125), python check_kernel.py. JSON s tri vremena i četiri R, ne puna spremljena polja. Nema neovisne PDE recenzije, ne tvrdi se novost standardnih identiteta. Nastavak: pratiti kutni stupanj 2 i komutator duž pojedinih parova kroz stvarne obrate, odvojiti rotaciju orijentacije n, adaptivni radijus s punim dodatnim članom; N64/96, dulji interval, više ν i neovisnih sjemenki, preciznija dealiased dijagnostika viših produkata. Analitički tražiti integrabilnu ogradu stvarne kvadrupolne amplitude kroz skale, ne samo Hess g. Nema native Core/runtime ili automatika promjene. Opći R³ UNKNOWN.
