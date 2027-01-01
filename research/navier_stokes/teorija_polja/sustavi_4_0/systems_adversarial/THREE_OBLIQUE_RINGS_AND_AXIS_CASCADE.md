# FIZIKA FIRST — tri kosa prstena i prijenos energije po sve tri osi

Base 6b053f1544220c3294602cfb1638f3d2e7422de0. Jedna puna neforsirana 3DNS evolucija bez umjetnog resetiranja. ¾D₃ netaknuto. GLOBAL REGULARITY OPEN.

## 1. Početno fizikalno polje

Tri prstena s centrima (-1.25,0,-.20), (.625,-1.08253175,.25), (.625,1.08253175,-.05) i normalama dobivenim normaliziranjem (1,.2,.3),(-.4,.85,-.45),(-.6,-.75,.65). Za svaki, d=x-c, z=n·d, r²=|d−zn|²:

    R=.72, a=.30, Γ=3,
    ξ=(r²−R²)/(2R), s=(ξ²+z²)/a²,
    f(s)=exp[−1/(1−s)] ako s<1; inače 0,
    ω_ring=Γ C f(s) (n×d)/R,
    C^(-1)=π a² ∫₀¹ f(s) ds.

Glatka kompaktna azimutalna vrtložnost s div ω_ring=0: amplituda ovisi o radijalnoj i aksijalnoj koordinati, ne azimutu. C daje stvarnu cirkulaciju Γ kroz meridionalni presjek, jer dξ=(r/R)dr. Tri ω zajedno daju jedan ω; početna u je Biot–Savart iste sume. To je solenoidalan početni opis konačne energije na R³. Ovdje izvršavamo njegovu Fourierovu projekciju u periodičkoj 2π kutiji uz ν=.005, native CORE Mesh/Stage i RK4. Nije izračun kontinuuma na R³. Početni nosači ne sijeku se na uzorcima. Relativna L² pogreška početnog ω na 48³=.17243,64³=.11118,80³=.07283; sve manje, ali nezanemariva. Ne izjednačavati te tri projekcije s identičnim kontinuumskim početnim stanjem.

Tri spektralno advektirane meke boje i četvrta komplementarna čuvaju particiju, ali zbog projekcije mogu postati negativne, pa nisu striktne pozitivne materijalne mase. Odvojeno slijede stvarne materijalne čestice s pozitivnim početnim toroidalnim kvadraturnim težinama. Iste tri referentne čestice integriraju se i točno iz Fourierovih koeficijenata. Nema resetiranja.

## 2. Egzaktni troosni međupojasni energetski račun

Za disjunktne Fourierove sektore ili ljuske u_A=P_Au, ∑u_A=u, E_A=⟨u_A⊗u_A⟩/2. Definiraj matrične prijenose

    T_{A←B} = −sym ⟨u_A ⊗ (u·∇)u_B⟩,
    H_A = −sym ⟨u_A ⊗ ∇p_A⟩,
    D_A = −ν Σ_l ⟨(∂_l u_A)⊗(∂_l u_A)⟩.

dot E_A = Σ_B T_{A←B}+H_A+D_A (plus eksplicitni numerički ostatak na konačnoj reprezentaciji). Po integraciji po dijelovima i div u=0, T_{A←B}=−T_{B←A} kao puna simetrična matrica, T_AA=0. Za bilo koju uniju finijih sektora F vrijedi Σ_{A∈F,B∉F} T_{A←B}; unutrašnji prijenosi nestaju, nema dvostrukog zbrajanja. Tlačni trag tr H_A=0 za svaki solenoidalni pojas (tlak ipak redistribuira E među komponentama). D_A je negativno semidefinitiran. Sva 3 dijagonalna i 6 mješovitih članova su u istom tenzoru; mješoviti članovi nisu dodatni skalarni energetski izvori. Pozitivnost T po vlastitim smjerovima znači dotok u svim kosim smjerovima velocity komponente. Neto E′ još uključuje tlak i viskoznost.

**Dvije različite stvari:** veličina fizičkog valnog vektora |k| i smjer komponente brzine. Za svaku fiksnu koordinatnu graničnu frekvenciju κ (4,8,12) dijelimo cijeli retained spektar na 8 nepoklapajućih sektora po bitovima 1_{|k_x|≥κ},1_{|k_y|≥κ},1_{|k_z|≥κ}: 000,X,Y,XY,Z,XZ,YZ,XYZ. Svaki fizički k je u jednoj i samo jednoj klasi. Particije za različite κ su odvojene analize, ne aditivne. Posebno |k|≥8 nije isto što i barem jedna koordinata |k_i|≥8.

Native CORE rotacijska brzinska jednadžba zadovoljava dealiasing N>3K. Dodatni advective/pressure/viscosity/projection tenzori integrirani su neovisnim ponavljanjem iste početne putanje, sa svim RK4 podkoracima i identičnim rasporedom. Ring_energy_transfer.py i ring_axis_sectors.py spremaju actual RK-stage integral svih 9 komponenti, ne samo trapez. Parovi po smjerovima na κ=8 i po radijalnim ljuskama spremaju se na čvorovima. To nije dokaz prostorne konvergencije.

## 3. Susret i radijalni energetski JOJO

| t | E 64³ | Z 64³ | E(|k|≥8) 64³ | E(|k|≥8) 80³ | advektivni flux 64³ | advektivni flux 80³ | rub 80³ |
|---:|---:|---:|---:|---:|---:|---:|---:|
|0|.05743503|1.463944|.00587177|.00588629|.00083910|.00084033|.009326|
|.4|.05213336|1.220360|.00411417|.00410974|.00017231|.00017528|.004651|
|.6|.04975792|1.163710|.00355402|.00357225|.00293770|.00308967|.002316|
|.8|.04743661|1.169882|.00381066|.00384716|.00713680|.00715884|.002441|
|1.0|.04503158|1.242730|.00455496|.00456741|.00892546|.00877048|.008896|
|1.2|.04247167|1.306308|.00502748|.00499973|.00760936|.00748408|.033038|
|1.6|.03738408|1.192711|.00438311|.00431690|.00347947|.00337144|.059962|

E_total opada, E_high prvo pada, zatim ponovno raste, pa opet pada kad viskoznost prevlada. Od .6 do 1.2 na 64³ visoki radijalni pojas dobiva egzaktni RK-stage integral advekcije +.004373415592, viskoznost −.002899956828, rezultat +.001473458791; tlak po tragu nula, projekcija ≤1.2e−19. 80³ neto nelinearni trag +.00434847, viskoznost −.00292099, prirast +.00142748; znak robustan. Za cijeli interval [0,1.6] 64³ preneseno +.00716256, viskoznost −.00865122; preko [1.2,1.6] dotok pozitivan +.00215471 ali viskoznost −.00279908, pa se high energija smanji. Energetski JOJO u istoj evoluciji, ne kreacija energije.

Po tri osi na .4, 64³ advective diagonal = (−.000094,−.000316,+.000582), 80³ = (−.000089,−.000342,+.000606). Dva vlastita smjera oba imaju negativan flux unatoč pozitivnom tragu. U .8 i 1.0 sve tri vlastite vrijednosti pozitivne na obje mreže. Za .6→1.2 64³ cumulative T eigen=(.00110040,.00156476,.00170826) i neto promjena E_high eigen=(.00030000,.00050544,.00066802). Puni tlak kroz taj interval ima dijagonalno (−5.1823e−5,−3.1010e−5,+8.28335e−5), nulti trag (2.71e−19). U .8 i 1.0 fine mreže sličan advective odziv, ali pojedini tlačni komponentni iznosi još variraju (u 1.0 i znak x). Kasni t=1.6 najmanja vlastita vrijednost trenutnog T na 64³ +5.00e−5, na 80³ −8.32e−5; ne proglasiti konvergenciju tog marginalnog znaka.

## 4. Daljnja stvarna troosna podjela prostornih skala

Za κ=8, skupine prema broju sitnih koordinata 0,1,2,3 (ne broj velocity komponenti!). Na t=.4 obje mreže pokazuju sve pozitivne prijenose od manje prema više koordinata. Prije toga postoje i pojedini povratni prijenosi. Na t=1.2, 80³, neto prijenos u retke iz stupaca (jedinica 10^-3, zaokruženo):

    receiver/donor      0          1          2          3
    0               0.0000    -5.0730    -1.0675    -0.0642
    1              +5.0730     0.0000    -1.4746    -0.1377
    2              +1.0675    +1.4746     0.0000    -0.0778
    3              +0.0642    +0.1377    +0.0778     0.0000

64³ daje istu strukturu predznaka u ovom uzorku. Koordinatni broj manje/više ne uređuje sve modove po radijalnom |k|; radi se o drugačijem stražaru smjera. Fluid ne mora prolaziti svaki lanac redom 0→1→2→3, izravni 0→2,0→3 su stvarni potpisani dotoci uz susret.

Kumulativno .6→1.2 na 80³, κ=8:
- najmanje jedna sitna koordinata: adv +.0036981774, visk −.0023302847, stvarni prirast +.0013678927;
- najmanje dvije: adv +.0009264183, visk −.0004997006, stvarni prirast +.0004267177;
- sve tri: adv +.0000649607, visk −.0000398879, stvarni prirast +.0000250728.

To su **ugniježđeni rezovi**, ne zbrajaju se međusobno. Za disjunktni XYZ pojas, iako su ukupni adv flux i E neto pozitivni, jedan velocity-vlastiti smjer integriranog advective tenzora i dalje je negativan: eigen (−5.10634e−6,+2.24996e−5,+4.75674e−5). Na 64³ isti znakovi (−5.40722e−6,+1.78535e−5,+4.25572e−5). Male skale u svim prostornim koordinatama nisu isto što i pozitivan dotok po svim komponentama brzine. Za κ=12, XYZ isto ima jedan negativan smjer; za κ=4 XYZ neto advekcija gotovo cijela pojedena viskoznošću. Sve te klase izračunate na istom punom polju.

Closure 64/80³: sektorska RK integralna pogreška do 2.23e−10 / 8.80e−11, antisym 8×8 do 7.81e−18 / 7.38e−18, sum pair vs receiving rate do 3.91e−18 / 4.78e−18. Nema umjetne dvostruke stavke za kosi mod.

## 5. Materijalni fluid i tlačna reakcija

Centroidi mekih advektiranih tagova u N80 prvobitno razmaci 2.2113,2.1702 (zona 1 prema 2,3), pri t=1.2 1.1177,1.0742 i t=1.6 1.0757,1.0204. Ali tagovi imaju negativne dijelove (pri1.2 min−.557), pa se ne tretiraju kao striktne pozitivne materijalne mase. Na N64 u pozitivnoj Lagrangeovoj kvadraturi proizvodnja P po početno označenim prstenovima t=.6 oko (.201,.177,.120), zatim raste u susretu; točne vrijednosti u raw. Ni jedna oznaka nije pomicana na novi maksimum.

U pozitivnoj kvadraturi tlak na tim primateljima računamo preko q cijelog fluida, a izvore rastavljamo u glatke **pozitivne prostorne** Gaussove maske oko stvarnih materijalnih centroida. To nisu strogo iste materijalne izvorne zone; dvije širine .7 i 1.0 služe kao osjetljivost atribucije. Na N64, jača čestična kvadratura 48×16×24 po prstenu, t=.8 puni tlačni doprinos D_tP po prstenu = (−.04682,−.09248,−.17673). Pri t=1.2 = (−.01813,−.01060,+.35245). Grublja nova kvadratura 36×12×16 daje (.06655,−.00866,+.22423), dakle prvi znak nije stabilan; treći prelazi iz kočenja u napajanje na obje jače kvadrature, iznos još REFINE. Pri t=1.2 treći primatelj ima pozitivne doprinose prostornih izvora 1,2,3 i negativan komplement u obje širine: .7 → (+.210704,+.131276,+.093103,−.082637); 1.0 → (+.157504,+.127156,+.079718,−.011931). Zbroj svih 9 komponenti kroz izvore daje puni tlak do 1.78e−15; to nije dokaz kvadraturne konvergencije. Stari grubi čestični smjer dao je sva tri pozitivna u t=1.2, a jača kontrola to ne potvrđuje. Oznaka REFINE je ovdje bitna.

## 6. Veza s priručnikom DRNAS_Cijena_preuzimanja(1).md

Priručnik radi s normaliziranom vrtložnošću na materijalnim oznakama i definira K_z, K_o i Gramovu cijenu, dok ovdje pratimo normaliziranu spektralnu energiju. Ne poistovjetiti te veličine. Egzaktni konačni analog geometrijske ograde: stavi n=u/sqrt(2E) u L², E>0, i za fiksnu disjunktnu spektralnu particiju P_A definiraj m_A=E_A/E=||P_A n||². Tada

    m_A′=2 Re⟨P_A n,P_A n′⟩,
    Σ_{m_A>0} (m_A′)²/(4m_A) ≤ ||n′||².

Dijelimo dalje u tri fiksne komponente u svakom sektoru, m_Ai=(E_A)_ii/E. Ista Cauchyjeva nejednakost daje K_sector ≤ K_sector×component ≤ ||n′||². Nule gotovo svuda, ne izmišljati dijeljenje nulom. Duljina ∫sqrt(K)dt nije energija ni nova viskozna disipacija. Endpoint angle arccos Σ√(m_A(t0)m_A(t1)) je donja ograda duljine. Ovo je promjena spektralne raspodjele, bez interpretacije kao materijalna putanja vrtložnosti. Priručnikova nužna beskonačna cijena za hipotetski slom ne slijedi iz našeg konačnog prstenskog pokusa, niti ovaj spektralni račun daje automatsku gornju ogradu te cijene.

Potpisani izvorni članovi cijene: za normalizirane m_Ai′=Σ_α d_α (advekcija, tlak, ν, projekcija; svaki uključuje derivaciju globalnog nazivnika), K_α=Σ m'_Ai d_α/(4m_Ai). ΣK_α=K; cross-terms sačuvani. Pojedini predznaci mogu biti negativni. K_α nije samostalni pozitivni kvadrat i ne zbraja se s energijom.

U zajedničkom intervalu [0,1.2] (Simpson iz uzorkovanih stopa, ne certificirana vremenska kvadratura):

| κ | duljina samo spektralni sektori 64³ | 80³ | duljina sektor×3 velocity komponente 64³ | 80³ |
|---:|---:|---:|---:|---:|
|4|.19749545|.19773805|.34795450|.34877880|
|8|.15345730|.15266747|.23118341|.23041165|
|12|.10950436|.10683693|.18671111|.18664967|

Za κ8 najveća uzorkovana brzina promjene spektralne raspodjele je oko t=1.0 (susret). Na 80³ K_sector×component u tom trenutku = .08107669: potpisano advekcija +.08025149, tlak +.02979019, viskoznost −.02896499, projekcija ~0. Zbroj do 1.39e−17. Tlak ima nulti energetski trag u svakom sektoru, ali aktivno ubrzava promjenu raspodjele među velocity komponentama. To je konkretan primjer zašto skalarni E propusti važnu geometriju.

**PASS (algebra):** potpuni potpisani radijalni/sektorski saldo, RK stage ordinacija, antisimetrija transfera i nenastajanje dvostruko računatih križnih modova. **Numerički stabilan trag:** susret, rast high energije tijekom ukupnog pada, direkcijsko grupiranje prijenosa, spektralna cijena na 64³/80³. **REFINE:** gusti lokalni tlak pozitivnih materijalnih primatelja, negativne spektralne boje, početna rekonstrukcija, kasni velocity rep. **OPEN:** rigorozni globalni zaključak na R³, moguća neograničena regeneracija. ¾D₃ netaknuto.
