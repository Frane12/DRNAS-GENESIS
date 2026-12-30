# DRNAS — cjeloviti fizikalni refilter i smjer prema globalnoj odluci

30.12.2026. **GLOBAL REGULARITY — OPEN**, embargo ostaje, ¾D₃ netaknuto. Pregled radnog maina 883ac6dc217214056f053ed2b1a6a1b288741f45, glavnog 4.0 opisa, kanonskog registra, ključnih analitičkih i numeričkih karika, novog korisnikova PDF-a "DRNAS_Put_do_globalne_odluke (1).pdf" (18 str.) i THEORY (1).md te events.csv. Ovo je fizikalni i dokazni refilter, ne ponovljena neovisna recenzija svakog ranijeg dokumenta. Usporedba s odabranim izvornim svjetskim radovima; novost nije utvrđena.

## 1. Jedna dinamika, četiri stvarne razine

U neforsiranom R³ pri fiksnom ν>0, stanje je cijeli u, a p se određuje iz istog u:
 u_t=N(u)−νLu, N(u)=−Πdiv(u⊗u), L=−Δ, −Δp=tr((∇u)²).
Promatrači, memorije, rekordi i SAT oznake nisu dodatna fizička stanja.

| Razina | Što zadržati | Što odbaciti |
|---|---|---|
| Energija / nastavak | U′=−2νZ; sigurni UZ i C bazeni; konačan horizont ako se do njega preživi | Pretpostavka glatkog preživljavanja do horizonta; bezuvjetno konačan M₃ |
| Nelinearni prijenos | Potpune helicalne trijade, P₀=0, jednaki signed C rad dvaju znakova; W spektralni rasap; pravi rezovi | Pozitivan ili negativan znak jedne trijade kao globalno pravilo; dvostruko knjiženje W i C |
| Povijest / odziv | Duhamelova stvarna toplinska dob, svježa tri izvora, Gram, invariantni trzaj, rubovi i Q iznad heat minimuma | Nametnuta fazna neovisnost, obvezan redoslijed obrata ili stalni negativan trzaj; beskonačna hijerarhija samo prepisanih funkcionala |
| Prostorna geometrija | Dvotočkasti kompresivni tok K̃, puni tlak, materijalna deformacija, viskozna difuzija, lokalna koncentracija | Pretpostavka da globalni momenti lociraju isti prostorni skup; molekularna granica skale nije aksiom kontinuumske NS |

**Najveći pomak:** možemo egzaktno razlikovati relaxed skalarnu povijest od stvarne NS evolucije, grupirati dozvoljene događaje, eliminirati dio starog i udaljenog rada, izračunati nužne cijene obnove. Ali sadašnji strogi rez još je zajednički signed visoki rad kroz istu putanju ([STRICT_PROOF_DEPENDENCY_CUT.md](STRICT_PROOF_DEPENDENCY_CUT.md)). Nije dovoljno pokazati da svaki događaj košta: cijene moraju imati divergentni zbroj na pravoj eventualnoj singularnoj povijesti ili se kritični rast mora neovisno ograditi.

### Skalni refilter: ovo je točka na kojoj se vrtimo u krug

U=||u||²,Z=||∇u||²,C=||Λ^(1/2)u||²,D=||Λ^(3/2)u||²; D ovdje nije naziv za rezervu ¾D₃. Uz u_λ(x,t)=λu(λx,λ²t) na R³:
- U se smanjuje kao λ^-1, Z raste kao λ, C ostaje isti.
- ∫Z dt i materijalne mase određene običnom energijom gube faktor λ^-1.
- B=∫||Λ^-3/2 N||² dt i termalni višak iz [FULL_NS_THERMAL_RENEWAL_COMPATIBILITY_GAP](FULL_NS_THERMAL_RENEWAL_COMPATIBILITY_GAP.md) skaliraju λ^-2.
- ∫D dt, lokalni r^-1∫_{Q_r}|∇u|² i r^-2∫_{Q_r}(|u|³+|p−(p)_{B_r}|^(3/2)) su kritični (invariantni za fiksnu ν).
Stoga stari trošak koji jest globalno konačan može plaćati sve sitnije događaje. Dimenzijski model r_j=2^-j ima sumabilne ∑r_j,∑r_j², ali kritični doprinos reda 1 po j divergira. To nije konstrukcija NS singularnosti. Pokazuje zašto novi pozitivni kvadrat bez kritične težine ne zatvara dokaz. Za sve tvrdnje zadržati datum, ν, isti u₀, cijelu povijest, i točne granice izvoda.

## 2. Što nam govori svjetska literatura

Ovo su relevantni izvorni radovi, ne tvrdnja da su svi međusobno ekvivalentni. Od CMI-ja je potvrđena i aktualna [službena definicija](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf) i [predavanje Gómez-Serrana, ožujak 2026](https://www.claymath.org/lectures/navier-stokes-existence-or-breakdown/). Standardni problem ne dopušta izbacivanje legalnih glatkih podataka zato što se ne uklapaju u intuitivno kočenje.

| Izvor | Za DRNAS |
|---|---|
| [Taylor 1938, Production and dissipation of vorticity](https://cir.nii.ac.jp/crid/1360855569905635840); [Betchov 1956](https://doi.org/10.1017/S0022112056000317) | Klasična fizika: rastezanje vrtložnih niti, geometrija proizvodnje, veza trećeg i četvrtog reda. Naš globalni Betchov most jest relevantan, ali statističku izotropiju ne smijemo nametati proizvoljnom u₀. |
| [Constantin–Fefferman 1993](https://iumj.org/article/3627/), [Miller 2019, strain middle eigenvalue](https://arxiv.org/abs/1710.05569) | Lokalna koherencija smjera jake vrtložnosti, te srednja svojstvena vrijednost strain tenzora imaju uvjetne regularizirajuće kriterije. Naša spektralna koherencija nije isto što i prostorna koherencija ω. |
| [Waleffe 1992](https://ntrs.nasa.gov/citations/19920038608), [Biferale–Musacchio–Toschi 2012](https://arxiv.org/abs/1111.1412), [Sahoo–Biferale 2018](https://arxiv.org/abs/1709.03713) | Helicalna geometrija trijada i prijenos već su klasični alati; decimated jednadžbe nisu puna NS. Vrijedi usporediti naše POTPUNE signed trijade i istodobnu regenaraciju obaju znakova s kontrolnim decimated modelom, ne izvoditi inverznu kaskadu kao zakon punog polja. |
| [Eyink–Aluie 2009, smooth](https://arxiv.org/abs/0909.2386) i [sharp](https://arxiv.org/abs/0909.2451) | Lokalnost prijenosa uz pretpostavke skaliranja turbulentnih inkremenata; pravilna definicija prostornog i spektralnog toka te poništenje sweeping parova. Te pretpostavke treba tek izvesti za opći NS, ne uvesti Kolmogorovljev spektar kao aksiom. |
| [Chevillard–Meneveau 2006](https://doi.org/10.1103/PhysRevLett.97.174501) | Lagrangeova deformacija i recentna povijest, ne samo trenutni strain. Njihov model tlaka/viskoznosti statistički je closure, a nama treba stvarni puni Hessian tlaka. |
| [Cheskidov–Shvydkoy 2011](https://arxiv.org/abs/1102.1944), [Cheskidov–Dai 2025](https://doi.org/10.1017/S0013091525100813) | Formalno određena disipacijska frekvencija i strogi kriteriji preko vremenskog rada aktivnih ljusaka. Most §4 zadržava njihove pretpostavke i koristi isti DRNAS N. |
| [CKN 1982](https://doi.org/10.1002/cpa.3160350604), [Barker–Prange 2021](https://arxiv.org/abs/2003.06717), [Lei–Ren 2024](https://arxiv.org/abs/2210.01783) | Kritična koncentracija mora se proučiti u prostorno-vremenskim cilindrima, ne samo globalno. Odatle konkretni lokalizirani ciljevi za naše stvarne kompresivne zone. Type I pretpostavke nisu univerzalne. |
| [Grujić 2013](https://doi.org/10.1088/0951-7715/26/1/289), [Albritton–Bradshaw 2022](https://arxiv.org/abs/2110.02187) | Prostorna rijetkost intenzivnih zona može dati regularnost, ali sama geometrijska rijetkost iz obične energije nije automatski skalni proboj; drugi rad daje konkretne protivprimjere preširoj interpretaciji skalne granice. |
| [ESS 2003](https://doi.org/10.1070/RM2003v058n02ABEH000609), [Kenig–Koch](https://arxiv.org/abs/0908.3349), [Tao 2019/2020](https://arxiv.org/abs/1908.04958) | Kritične norme, koncentracijska kompaktnost, krutost i Carlemanova kvantitativna jedinstvenost. Bounded C duž odgovarajućeg niza prema prvom slomu dovoljan je cilj preko Sereginova L³ kriterija. To ne znači da smo već dokazali kritičnu omeđenost. |
| [Lu–Doering 2008](https://iumj.org/article/4718/), [Kang–Yun–Protas 2020](https://doi.org/10.1017/jfm.2020.204), [Protas 2022 pregled](https://arxiv.org/abs/2112.14917), [Hou 2022](https://arxiv.org/abs/2107.06509) | Sustavno optimiranje opasnih stanja umjesto ručnog izbora početka. Kod prvih autora ekstremni numerički rast nije dao slom; Hou ima nasuprotno snažan gotovo singularan numerički rast u posebnoj geometriji. Oba su obvezne kontrole, nijedan nije dokaz globalnog ishoda. |
| [Tao 2016, averaged NS](https://arxiv.org/abs/1402.0290) | Stvarni blowup modificiranog operatora uz energetsku neutralnost; jaka opozicija dokazima koji ne koriste precizni oblik N. Ne dokazuje blowup originalnog NS. [Buckmaster–Vicol 2019](https://annals.math.princeton.edu/2019/189-1/p03) je nejedinstvenost u široj klasi slabih rješenja, ne dokaz sloma iz glatkog neforsiranog početka. |
| [Yu, Invisible Defect Cascades, lipanj 2026](https://arxiv.org/abs/2606.12756), preprint, osobito §§12,14 | Iznenađujuće blizak neovisni smjer: kritično ponavljanje, pressure/flux observability, stretching, prostorne i vremenske maske. Njegov rezultat je uvjetan; nastup koherentnih predznaka, summability i kontrola rasta promatračkih konstanti ostaju hipoteze. Koristan komparator, ne usvojeni dokaz ni dokazana potvrda DRNAS. |

**Prag Miller:** ponovno pročitan [izvorni Proposition 2.6](https://arxiv.org/pdf/1909.09125), K₀E₀<6912π⁴ν⁴, K=U/2, E=Z/2. U našoj konvenciji 27648π⁴ν⁴. Mainov interno auditirani prag 11.038.747,60ν⁴ ≈4,0988 puta TAJ prag, ne nužno najjači rezultat literature. Miller ima i velike gotovo dvodimenzionalne početne klase; ne uspoređivati samo jedan broj i tvrditi da DRNAS pokriva sve poznate klase.

## 3. Novi PDF, THEORY i CSV: kako spojiti bez duplog plaćanja

PDF pp.3–5 daje korisnu iscrpnu alternativu I/J s I=∫Z²,J=∫D u jedinicama ν=1. J²≤I V_A, V_A=∫A/Z, iz D²≤ZA. ρ=Z^(3/2)/√A, pa I=∫ρ² dV_A. Prva grana: I/J ograničen na podnizu, druga: I/J→∞. Obje ostaju otvorene. Za F_h(v)=∫₀^h P₁(H_r v)dr i G_h=dF_h[N] egzaktno diferenciranje F_{b−t} daje −P₁+G_{b−t}. Zato ΔC/2=F_{b−a}(u(a))+∫(G_{b−t}−D). PASS algebra, nije nova nezavisna gornja cijena.

**Neovisna korekcija str.17–18:** W=a²+(|k|−sa)², g=1+s², F=|Ŝ|. Točno ∫WF²=(A−2saD+g a²Z)/2, NE g² a²Z. Uzmimo a=√(A/(gZ)); tada ∫WF²=aD(√g R−s), R=√(ZA)/D. Iz važeće trijadne kutne procjene B=1/(6√2π), weighted Hölder i oštrog HY:
 |P₂|/(B√(ZDA)) ≤ min{1/R, √k_s(√g R−s)^{3/2}/R},
 k_s=27[(1+3s²)(π/2+arctan s)+3s]/64.
Prvi član opada, drugi raste (derivacija ima predznak √g R/2+s). Sjecište s=1/6, R*=(s+k_s^-1/3)/√g=1.1493770336730527; L*=144π² R*² log2=1301.4057718883148, L*/2=650.7028859441574. **Prijavljena konstanta preživljava korekciju formule**, pod prethodno dokazanom kutnom/HY karikom. Iz (log Z)'=2(P₂−A)/Z i |P₂|≤B*ψ√(ZDA), B*=B/R*, ψ≤1, dovršenje kvadrata daje
 J_[a,b]≥(2/B*²)log(Z_b/Z_a)+∫[D(1−ψ²)+(ψ√D−2√(A/Z)/B*)²].
J_(orig)=ν^-1∫D_orig dt. Ovo je ista kritična disipacija; ne zbrajati sa starom cijenom, ni ¾D₃. Helicalni W_±=J/2+ΔC/4 iz neutralnosti heliciteta. Čisti znakovi se ne odbacuju iz W disperzije. Duhamel rezove (4)–(9) i sve konstante na pp.7–11 potrebno je zasebno auditirati, nisu ovdje promovirani u konačni PASS. PDF 35 swirl svjedoka također zahtijeva neovisnu provjeru teorema malog swirla.

**THEORY (1).md:** na pravom u razlikovati Eulerov trzaj j i materijalni D_t²u. Za minimalni translacijski ostatak r=(I−P_trans)u_t vrijedi J_U=ν²A−||N_perp||² i D=||r||², U″/2=D+J_U=−νZ′. Ovdje D znači kvadrat brzine odziva, NE prethodni kritični D! Iz r_t kao linearizacija+c′·∇u (kontrakcija dodatka s r je nula) slijedi D′/2=−Q_u(r). Odgovarajući Γ=Q_u(r)/D+3νZ/U i α=C/√(UZ), θ=νZ/√(UD) daju Δlog C=−½∫Γ+Δlogα+½Δlogθ. Provjerena algebra; donja ograda ∫Γ dovoljna, ali još nije iz fizike univerzalno izvedena. Prijavljen egzaktan Γ<0 primjer i šest lokalnih redoslijeda vrhova dodatni protivnici točkastoj monotonosti; dokaz lokalizacije i Besselovih ciklusa još nisu cijeli neovisno auditirani. Ne koristiti broj jojo ciklusa kao kriterij singularnosti.
**events.csv:** čitanje 47 run ID, 863 indeksirana retka (zadnji nepotpun u tekstualnom izvodu), 269 dostupnih curvature/J_intr/D trojki, max algebraički defekt 4.2633e−14 uz faktor 2 za C,Z; svih 39 dostupnih Z maksimuma J_U<0. Za 31 run s prvim dostupnim C,Z,F3 maksimumima: F3<C<Z 12, C<Z<F3 9, C<F3<Z 10. To su dostupni numerički događaji, ne isključujuća univerzalna klasifikacija. Poželjna su puna native polja/metadata, temporalna certifikacija i prostorni gate; nema novih DNS runova ovdje.

## 4. Konkretan most na svjetski kriterij: cijena aktivne visoke ljuske

Cheskidov–Dai, Theorem 1.3(1), [tekst v6, 2021](https://arxiv.org/pdf/1507.06611), objavljeno 2025: na pravom Leray–Hopf rješenju regularnom prije T, dovoljno je da limsup_{q→∞}∫_{T_q}^T||Δ_q ω||∞dt bude dovoljno malen, gdje T_q odgovara prvom prelasku njihove disipacijske frekvencije (precizno u §3.2). Uzmimo njihovu glatku LP familiju i K=2^q; za NSE r=∞. Ne mijenjati prag ili masku usred dokaza.

Za u_q=Δ_q u, N_q=Δ_q N, Duhamel uz puni tlak, standardni uniformni bandpass toplinski kernel daje ||e^{-νLτ}f_q||∞≤c exp(−c₀νK²τ)||f_q||∞. Dokaz: glatki povećani rez jednak 1 na podršci f_q; skaliraj multiplikator na jediničnu ljusku, konačno mnogo integracija po dijelovima daje L¹ normu polinom u νK²τ puta strogi eksponencijal; smanji c₀. Nije tvrdnja za oštri rez na L∞.

Na hipotetskom T odaberi s_q=T_q−δ_q, δ_q=A₀ log(2+K)/(νK²), za dovoljno velike q s_q>T/2. Iz ordinary U0 i Bernstein, stara memorija u vremenskom integralu nakon T_q je O(√U0 K^(1/2)ν^-1 e^{-c₀νK²δ_q})=o(1) uz dovoljno velik A₀. Fubini toplinskog kernela:
 **∫_{T_q}^T||Δ_q ω||∞dt ≤ o(1)+c/(νK)∫_{s_q}^T||N_q||∞dt.**
Stoga svaka hipotetska singularna putanja ima podniz ljusaka s bezdimenzijskim svježim impulsom I_q=(νK)^−1∫||N_q||∞≥c*>0. Mali limsup I_q dovoljan je za nastavak. Ovo je izveden most na dokazani vanjski kriterij, ne univerzalna mala ograda.

Veži na naš B_q=∫_{s_q}^T||Λ^-3/2 N_q||² i faktor stvarne prostorne koncentracije σ_q(t)=||N_q||∞²/(K³||N_q||²) (0 kad N_q=0):
 I_q ≤ c K²/ν [ B_q∫_{s_q}^T σ_q(t)dt ]^(1/2).
Na nužnom podnizu K⁴ B_q ∫σ_q≥c ν². LP ima ograničeni overlap pa ∑B_q≤c B_global, ne egzaktna disjunktna suma. Produkt je skalno invariantan. Bernstein daje samo σ_q≤c, ne važnu dekoncentraciju. Sada je precizno mjerljiv JEDAN važan nedostatak: prostor i trajanje koncentrirane stvarne sile u zadnjim prozorima, ne samo njezina L² cijena. Ograda koristi apsolutni impuls i može biti presnažna zbog sweeping; u pokretnim koordinatama koristiti točno N_q+c(t)·∇u_q u istoj Duhamelovoj jednadžbi, bez gubitka drifta. Ne sumirati zasebne optimizacije translacije kao fizički budžet. Izveden je samo nužni/suficijentni gate, nije plaćeno iz obične energije.

## 5. Najkreativniji manevar: stvarno viskozno porijeklo vrtložnosti i kritični Gram

Klasični Cauchy/Kelvin opis materijalnih niti nije dovoljan za ν>0, jer difuzija miješa porijekla. [Constantin–Iyer 2008](https://arxiv.org/abs/math/0511067) i [Xiang–Eyink–Zaki 2025](https://doi.org/10.1017/jfm.2025.134) daju točnu stohastičku i adjungiranu reprezentaciju. Potonji demonstriraju adjungirani izračun na turbulentnom kanalu, ne naš R³ teorem. Ideja za DRNAS: ne pretpostaviti dekorelaciju, nego izračunati egzaktnu varijancu stvarnih difuzijskih predaka. Ne dodaje se slučajnost NS jednadžbi.

**Izvod na fiksnom dovoljno glatkom prefiksu [a,b]:** A=∇u (matrica, ne palinstrofija), ω_t+u·∇ω=Aω+νΔω. Za terminalni x, uz isti Wiener W za sve x:
 dX_τ=−u(b−τ,X_τ)dτ+√(2ν)dW_τ, X₀=x,
 M′_τ=M_τ A(b−τ,X_τ), M₀=I.
J=∇_x X zadovoljava J′=−AJ, M=J^-1; det J=1. Po Itô:
 Y_τ(x)=M_τ ω(b−τ,X_τ), dY_τ=√(2ν) M_τ ∇ω(b−τ,X_τ)dW_τ.
Nema dodatnog drift člana, puni u i njegov tlak odredili su sve A i X. Stoga E Y_h=ω(b), h=b−a, a
 Cov(Y_h)=2ν E∫₀^h M_τ ∇ω∇ωᵀ M_τᵀ dτ.
Par nezavisnih realizacija Wienerova gibanja daje tr Cov=½ E|Y_h^{(1)}−Y_h^{(2)}|². To je baš kvadrat razlike stvarnih difuzijskih povijesti, bez pretpostavljene geometrijske neovisnosti. Brownian realizacije nezavisne su za izračun varijance, ne nova nezavisna fizička polja.

**Kritična verzija:** uz zajednički W prostorna korelacija sačuvana je (ne koristiti nezavisni šum po ćeliji). Na glatkim npr. H^s,s dovoljno velik, konačnim prefiksima Itô izometrija u Hilbertovoj normi Hdot^-1/2 daje
 E||Λ^-1/2 Y_h||²−C(b)
 = 2ν E∫₀^h Σ_i ||Λ^-1/2[M_τ(∂_iω)(b−τ,X_τ)]||² dτ
 = V_[a,b]≥0 .
Niske frekvencije: M=J^-1 i det J=1, Piola/curl pullback identitet Y=curl_x[Jᵀ u(b−τ,X_τ)]; analogno za ∂_iω. Time Hdot^-1/2 norma kontrolirana H^1 normom povučenog potencijala, konačnom uz glatke bounded derivatives u,J na kompaktnom prefiksu; Itô izometrija prvo na spektralno odrezanim normama, zatim monotoni limes. Zato C(b)−C(a) = [E||Λ^-1/2 Y_h||²−C(a)]−V_[a,b]. Ako postoji kritični puno deformirano rastezanje, mora pobijediti ovu stvarnu kovarijantnu cijenu. Na τ=0 integrand izometrije je D=||Λ^1.5 u(b)||²; za τ>0 stvarni M se NE može ispustiti. To NIJE nova rezerva uz ∫D ili ¾D₃, nego drugo točno čitanje iste difuzije i iste kritične pohrane. Determinanta 1 ne daje uniformnu kontrolu singularnih vrijednosti M. Bez takve kontrole nije dokazana potrebna kumulativna ograda V ili deformiranog rada.

**Egzaktna osnovna kontrola:** periodički shear u=(a₀e^(-νk²t) sin ky,0,0), ω ima samo z-komponentu. M e_z=e_z, X_y čista difuzija. Prostorni srednjak varijance na intervalu [a,b] je (a₀²k²/2)(e^(-2νk²a)−e^(-2νk²b)), identično enstrofijskom viskoznom gubitku. U kritičnoj verziji isti rezultat podijeljen k, jer zajednički Brownian pomak čuva mod: V=C(a)−C(b). Nema rastezanja. To je egzaktnost formule, ne test opće turbulencije.

Adjungirana praktična inačica za terminalni test φ_b: φ_t+u·∇φ+Aᵀφ+νΔφ=0 unatrag, pa 〈ω(b),φ_b〉=〈ω(a),φ(a)〉. Ovo je linearna adjungirana jednadžba u zadanoj stvarnoj povijesti u, nije nestabilno rješavanje NS unatrag. NEMESIS neka njome locira generatore stvarnog terminalnog vrtloga, potom provjeri varijancu iz iste povijesti; to je prostorni kauzalni komplement spektralnom Gram.

## 6. Jedan istraživački plan, bez nove beskonačne hijerarhije

1. **CORE prvo**: audit novog PDF-a (pp.7–11 sve anizotropne konstante, pp.17–18 corregirani zapis, 35 malih swirl svjedoka), i nezavisno §4–5 ove bilješke. Testirati gdje jedna prostorna maska gubi isti signed rad; svaka derivacija mora imati stvarne rubove.
2. **GENESIS**: na istim C- i Z-rekordima zadržati jednu ciljnu putanju, PDF-ovu A/B podjelu i Γ samo kao stvarni odziv, ne novi budžet. Glavni signed cilj ostaje  ∫G−J ili ∫R−J do istog b;  vanjski cilj je mala kritična aktivna ljuska iz §4. Dokazati jednu dovoljnu rutu, ne paralelno zbrajati nejednakosti. Materijalna varijanca iz §5 može dati novu kontrolu stvarnog izvora samo ako se dokaže skalno invariantna gornja/lower veza s preostalim signed radom. Provjeriti stvarnu geometriju smjera ω, strain, puni Hessian i difuziju zajedno na istim zonama. Pri ω≠0, (D_t−νΔ)|ω|=(ξ·Sξ)|ω|−ν|ω||∇ξ|², ξ=ω/|ω|: jaka koherencija može smanjiti nelokalni stretch, neusklađenost može povećati angularni viskozni gubitak, ali univerzalna apsorpcija NIJE dokazana.
3. **NEMESIS**: na legalnim ranim i dugim punim poljima, te stvarnom C-udvostručenju, po svim aktivnim ljuskama spremati I_q,B_q,σ_q, vremensku dob, CKN lokalne cilindrične količine, Γ, podrijetlo preko adjungiranog ω i njegovu prostornu kovarijancu (shared noise radi critical norme). Usporediti na stvarnom ν, t=0, fiksnom rezu; H²/viši error gate i puni tlak, ne samo diskretna bilanca. Nastaviti i nepovoljne svjedoke; najgori benchmark iz Protasove PDE-optimizacije i Houove geometrije uz jasno razdvajanje domene. Usporediti s Taoovim modificiranim operatorom samo kao negativnim kontrolnim modelom.
4. **Registar**: SAFE/UNSAT prenosi se na svu djecu tek uz univerzalni dokaz; svih 210 početnih kodova dopuštenih ne znači da su sve putanje regularne; finite terminal masks su nužne projekcije, ne konačno mnogo mogućih punih povijesti. Koristiti sve poznate vanjske kriterije kao testove dovoljnog nastavka, ne proglasiti neuspio kriterij singularnošću. R³/Sobolev certifikati ne izvode se samo iz periodičkih DNS.
5. **Što možemo objaviti kao zaseban rezultat nakon stručnog audita**: precizno poboljšanje dovoljnog UZ praga prema istom Millerovu rezultatu, repertoar legalnih kontratestova skalarnih/radijalnih redukcija, signed helicalni i dvotočkasti proračuni te reproducibilni DNS/CORE protokol. Nisu rješenje CMI problema i ne tvrditi povijesnu novost prije samostalne provjere.

### Moj fizikalni sud

Teorija je sada dobra kao kontrolni sustav za cijeli fluid. Nije još zatvoren regulator za sve fluide. Naša najveća rupa nije da ne znamo viskoznost ili tlak, nego da ne znamo **kako stvarna viskozna difuzija i rotacija/deformacija ograničavaju ponavljanje kritično koncentriranih izvora u sve manjim prostorno-vremenskim zonama ISTOG fluida**. Najviše bih ulagao u stochastic/adjoint porijeklo vrtloga i kritični Gram, spojen s mjerenjem aktivne ljuske i lokalnim K̃, umjesto novih deset skalarnih funkcionala. Svi troškovi ostaju u jednoj stvarnoj bilanci. GLOBAL REGULARITY — OPEN.
