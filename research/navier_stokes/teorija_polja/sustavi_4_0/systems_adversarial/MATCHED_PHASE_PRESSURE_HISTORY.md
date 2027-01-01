# FIZIKA FIRST — isto početno spektralno gorivo, dvije različite povijesti reakcije

Base `73a7c6d33d7c0a208c52d940b406c123227429aa`. Puna neforsirana periodička 3DNS, ν=10⁻⁴, sva tri smjera. ¾D₃ netaknuto, GLOBAL REGULARITY OPEN. Cilj je rekonstruirati fizički mehanizam, ne samo kontrast vrhova.

## Početni uvjeti

K5 opt09 iz izvornog DRNAS (SHA256 f8bf231fd1b631e36d802d90665af2381d60d52ba03dc5b88d4969dff90e1181). Prvo polje = opt09. Drugo se dobiva množenjem svakog vektorskog Fourierovog koeficijenta s −exp(iθ_k). θ_k je deterministička neuniformna fazna perturbacija u [−.75,.75], uz Hermitovu simetriju za k_z=0, referentno kodiranje N32 (identični fizički koeficijenti na 32³ i 48³). Svaki k ima egzaktno isti |a_k|², isti solenoidalni potprostor, isti modalni E i Z; max numerička razlika E modova bez faktora 1/2 =5.21e−18. Biramo negativniji početni P od unaprijed 12 sjemenki (seed11), bez pregledavanja buduće evolucije. Prvo P=+13.968671, drugo P=−10.953038. Ovo nije tvrdnja da su sve ostale fizikalne veličine iste: posebno nisu jednaki prostorni tlak, lokalna geometrija, početna proizvodnja. E=.5, Z0=4.89255963065. Mijenja se samo faza; nijedan kanal tlaka ili viskoznosti se ne isključuje.

## Egzaktan kontinuumski račun i njegova diskretna realizacija

L=∂t+u·∇−νΔ, s=Sω, Ls=−Hω−2νΣ_i(∂_iS)(∂_iω). Na istom stvarnom u, za pasivni U(t,r), naslijeđeni v=U(t,0)ω0 i F=ω−v:

    F=t U(t,0)s0 + ∫_0^t (t−r) U(t,r) [−Hω](r)dr
                 + ∫_0^t (t−r) U(t,r) [−2νΣ_i∂_iS∂_iω](r)dr.

Tlakova povijest je vektor, ne skalarni integral P′. Nije isto što i trenutačni −ωᵀHω u DP; niti dodatni rad u energetskoj bilanci. Sva 3 vektora i svaki mješoviti član ostaju u jednoj ω(t).

Numerika koristi dealiased native CORE Mesh/Stage. U svakom RK stupnju iz stvarnog R=dot u i curl R izravno računamo s_K=P_K(Sω), dot s_K=P_K(S_tω+Sω_t) i T_K=dot s_K+P_K(u·∇s_K)−νΔs_K. Ne određujemo T_K iz H. P_K[-Hω] se izračunava s punim Poissonom na >4K mreži (2K izvori tlaka i puni Hessian, zatim projektirana kubična kontrakcija). V_K=P_K[-2νΣ ∂S∂ω] kvadratno dealiased. R_K=T_K−P_K−V_K eksplicitni ostatak (uključuje Galerkinovu projekciju i komutator). Odvojeno r_w=ω_t−(s_K−P_K(u·∇ω)+νΔω). 

Za svaki izvor P,V,R integriramo L_K z_i=f_i i L_K F_i=z_i istim RK4 stupnjevima. Za početni s_K, z0=U_K s_K(0) i F0=t z0. v=U_Kω0 i ostatak F_rw=∫U_K r_w. Zbroj six vektora vraća ω do greške diskretnog RK lančanog pravila. Dvije neovisne provjere: z0+z_P+z_V+z_R naspram s_K, i svih šest vektora naspram ω. Nema resetiranja brzine ni promjene zakona. Za fizičko razlikovanje projekcijskog ostatka ne pretpostavljamo da je R_K=0 pri konačnom spektru.

Za vektore X_i, G_ij=1/2 sym⟨X_i⊗X_j⟩. G=Σ_ij G_ij, uključujući sve križne članove. A_i=Σ_j G_ij, simetrična potpisana alokacija koja svakom križnom paru daje polovicu u svaki kanal; Σ_i A_i=G. A_P je potpisana interakcija retarded pressure vektora sa sadašnjom ω, ne dopunska enstrofija. 

U globalnom slučaju trace A_P=1/2⟨F_P·ω⟩. Lokalno ista konstrukcija s pozitivnim početnim materijalnim težinama C,N,O_cube iz iste početne kocke i istim početnim oznakama (512 Soboljevih čestica). Zasebna trajektorija svake početne točke u svakom polju; nema relokacije na nove maksimume. Lokalni O_cube nije cijela vanjština. Zasebno analiziramo svih 8 disjunktnih spektralnih sektora κ=4,8 (jedan prag je jedna particija). Puna 6×6 matrica blokova za sve tri vektorske komponente spremljena kao sirovi zapis. Tlak trenutačno u P′ računamo dodatnim neovisnim velocity-only replayem s istom četverostupanjskom shemom i cijelim padded H, uz provjeru E,Z; ne pribrajamo DP i A_P.

## Što ovi pokusi mogu pokazati

Ako se predznak trenutačnog −⟨ωHω⟩ razlikuje od predznaka trace A_P, to pokazuje da se sadašnji i preneseni potpis ne mogu poistovjetiti. To se ne tumači kao namjerna uzročna manipulacija tlakom; retime Duhamelovi vektori ovise o istom stvarnom u. Negativna A_P u nekoj zoni s pozitivnom ukupnom A_P je zajednička interakcija svih kanala. Jedan fluid može proizvoditi tlačni odziv koji koči njegov s, a prethodni tlačni impuls još ima konstruktivnu korelaciju s ω. To nije dokaz beskonačnog ponavljanja. E,Z sami ne određuju tu povijest. 

## Rezultati 32³/48³, kontrola dt/2

| t | Z/Z0 rastući 48³ | Z/Z0 drugi 48³ | DP tlak rastući | DP tlak drugi | A_P globalno rastući | A_P globalno drugi |
|---|---:|---:|---:|---:|---:|---:|
| 0.05 | 1.164808 | .917958 | −90.70516 | +4.35583 | −.004303 | +.020903 |
| 0.10 | 1.350633 | .911517 | −231.76440 | +4.81864 | +.165092 | +.151709 |
| 0.15 | 1.546599 | .981083 | −379.42830 | +18.32140 | +.821806 | +.380892 |
| 0.20 | 1.754388 | 1.122188 | −525.45346 | +23.63333 | +1.948064 | +.702918 |
| 0.30 | 2.224913 | 1.601640 | −862.13041 | −17.65564 | +4.731055 | +1.928781 |

Kod prvog DP tlak je cijelo vrijeme negativan, ali globalna memorijska alokacija prelazi iz negativnog u pozitivni potpis i postaje pozitivno definitna po sve tri funkcionalne osi. U t=.2 eig A_P=(.168365,.879125,.900573). Početna materijalna jezgra u istom trenutku A_P tr=−.497890, N=+.706813, O_cube=+1.792501. Kod drugog polja jezgra u t=.2 A_P=+.007793, N=+.300858, O_cube=+.381619; njen lokalni mali prijelaz treba profiniti. Ta dva toka s identičnim modalnim amplitudama pokazuju različito vrijeme i raspored reakcije. U t=.3 tlak u DP i drugog polja prelazi u minus, a povijesni član još je pozitivan. Ne tvrdi se da je faza trajno fiksni znak ili da tlačni povijesni kanal sam uzrokuje Z rast; potpuni nelinearni s i ostali kanali ostaju.

U t=.3 κ8 s barem jednom sitnom prostornom koordinatom trace A_P=+.75819 / +.74939 (rastući/drugi); XYZ (sve tri sitne koordinate) +.01974 / +.11286. Pokusi pokazuju da slabiji globalni rast može imati veći dotok u vrlo specifičnoj troosnoj konfiguraciji. Kasni fini iznosi još REFINE: 48³ rubni udjeli Z 3.27% i 7.48%; 32³ 9.94% i 20.15%. U drugom polju odnos norme R_K prema tlačnom izvoru P_K u t=.3 na 48³ ≈.945, što je velik diskretni ostatak, nikad se ne skriva u tlaku. U t=.1 odnos .0129; glavni rani rezultati bolje razriješeni. Zasebna 64³ kontrola cilja upravo ovaj problem.

Kontrolirani identitet zbroja vektora u t=.3 na 32³: rel. w defekt 2.36e−7 (rast) i 1.57e−6 (drugi), dt/2 daje 6.57e−8 i 1.94e−7. s defekt analogno 9.06e−8→2.34e−8 i 4.24e−6→5.06e−7. Na 48³ maksimalni w defekt 5.17e−8/6.80e−7; s defekt 2.33e−8/2.30e−6. Puna velocity-only replay E identična, Z razlika ≤2.67e−15 pri svim 7 uzorcima na 48³. To je neovisni numerički check da dijagnostika nije promijenila brzinu. Svi miješani tenzori dostupni u zapisima.

N64 velocity-only kontrola t=.2: direktni DP tlak −525.0110 (rast), +23.8057 (drugi), prema −525.4535 i +23.6333 na 48³. t=.3: −863.5272 i −13.7008, prethodno −862.1304 i −17.6556. Drugi još ima visok R_K/P_K≈.301 u .2 i .736 u .3 na 64³, stoga kasni history amplitudno REFINE. N64 izravna kontrola ne potvrđuje cijeli povijesni tenzor. N64 ciljano povijesno računanje drugog polja do .2 je posebni nastavak. Puni tlačni history na 32³/48³ ima konzistentne glavne potpisane predznake; ne proglašavati izolirani kauzalni zakon ili konačnu sudbinu tih fluida.

## Ponovljivost

`phase_history.py` traži `DRNAS_REPO`, pokrenuti `python phase_history.py --N 48 --which grow --out grow48.json`, isto `--which brake`, N32 i `--dt .0025` za vremensku kontrolu. `direct_pressure.py --N 64 --which grow --out direct_grow64.json` analogno za brake i N48. `analyze_phase.py` i `plot_phase.py` daju tablicu i graf. Sirovi zapisi u `matched_phase_history_all.json.gz` (puni spremljeni 6×6×3×3 tenzori, ne cijeli snapshot brzine), uključene izravne kontrole. FIZIKA FIRST.
