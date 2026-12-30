# DRNAS — zajednička dodatna cijena termalne obnove iz pune nelinearne dinamike

30.12.2026. **GLOBAL REGULARITY — OPEN**, ¾D₃ netaknuto. Nastavak INVARIANT_JERK_JOJO_THERMAL_RECURRENCE.md, uz korisnikov DRNAS_JOJO_analiza.md. Dokaz za stvarne glatke prefikse neforsirane R³ jednadžbe, ν>0. Bez nametanja redoslijeda obrata ili periodičnosti.

## 0. Usklađivanje s novim materijalom

Korisnikov priloženi DRNAS_JOJO_analiza.md navodi periodički Fourier–Galerkin 48³, dt=.01, ν=.03, isti u₀ kao PDF. Prvi F₃ vrh (F₃,C,Z)=(.024393,2.637296,4.309338), drugi (.049787,1.471233,3.809531). Omjer F₃=2.041, C pada 44.21%; najveći uzorkovani C(t)/min_{s≤t}C(s)≈1.1255. Pri t=5 F₃′≈.00367091 i C_{>3}′≈.03811434 pozitivni dok C′≈−.37984316. Nema pravog C udvostručenja. Broj 1.43e−9 je diskretni energetski defekt, ne neodrezana PDE ograda. Datoteka referira zasebni JOJO_4A.md i patch koji nisu dio dostavljenog priloga; ne proglašavati njihove nejednakosti neovisno provjerenima iz sažetka. Noviji Codex screenshot navodi svih šest redoslijeda C,Z,F₃ lokalnih vrhova; provjera konstanti i R³ prijenosa u tijeku. Dakle ovaj dokaz ne ovisi ni o jednom redoslijedu ili o nastupu jojo ciklusa.

## 1. Egzaktni razdvojeni minimum i nelinearni višak

Piši L=−Δ, Λ=√L, N(u)=−Πdiv(u⊗u). Na I=[a,b], h=b−a>0, x=u(a), y=u(b), U_a=||x||². Postojeći konačni budžet:
 B_I=∫_I||Λ^{-3/2}N(u)||²,
 Σ_{disjunktni I} B_I ≤ c U₀²/(2ν)
iz HLS/Sobolev i energije. Puni tlak točno je eliminiran Lerayevim projektorom, ne odbačen kao fizički slobodan član.

Za k≠0, λ=ν|k|², d=exp(−λh), z=yhat−d xhat, definira se pomoćni profil
 bhat_*(t)=[sinh(λ(b−t)) xhat+sinh(λ(t−a)) yhat]/sinh(λh),
 fhat_*(t)=2λ exp(−λ(b−t)) z/(1−d²).
Ovdje je b_* profil, a b desni vremenski rub. Kontinuirana linearna interpolacija u nultom modu; za R³ to je nulta mjera. b_*t+νLb_*=f_*, f_*t=νLf_*.

Minimum termalne akcije pri zadanim rubovima:
 B_min=∫ 2ν |k|^{-1}|z|²/(1−exp(−2ν|k|²h)).
Stvarni g=u−b_* ima nulte rubove. Po svakom k, f_* je eksponencijalni Rieszov reprezentant rubne promjene i ortogonalan na g_t+νLg. Zatim integral mješovitog člana g_t,Lg točno nestaje po vremenskim rubovima. Fubini na nenegativnim izrazima daje
 **B_I=B_min+Q_I, Q_I=∫[||Λ^{-3/2}g_t||²+ν²||Λ^{1/2}g||²].**
Moguća niskofrekvencijska singularnost ne zahtijeva zasebne pretpostavke: rubna akcija i razlika su konačne iz B_I, provjera po k pa Tonelli. Ne proglašavati minimum dopuštenom NS putanjom.

## 2. Puna nelinearna kompatibilnost daje nužni, računljivi dodatni rad

Vremenska Dirichlet Poincaré (konstanta h/π) i Fourierova interpolacija između −3/2 i +1/2:
 ||g||²_{L²_t L²_x}≤(h² A/π²)^{1/4}(D/ν²)^{3/4},
 A=∫||Λ^{-3/2}g_t||², D=ν²∫||Λ^{1/2}g||², A+D=Q_I.
Maksimum A^{1/4}D^{3/4} pri A=Q/4,D=3Q/4.
 Stoga ||g||_{L²_t L²_x}≤c_h√Q_I, c_h=3^{3/8} h^{1/4}/(2π^{1/4}ν^{3/4}).

Točkasto po k, dva nenegativna sinh koeficijenta imaju zbroj ≤1; konveksnost kvadrata daje ||b_*||²≤||x||²+||y||²≤2U_a. Stvarni ||u||²≤U_a. Zato za bilo koji glatki solenoidalni test φ(t,x) s konačnim donjim normama:
 |∫〈f_*−N(b_*),φ〉|
 ≤ |∫〈f_*−N(u),φ〉| + |∫〈N(u)−N(b_*),φ〉|
 ≤ √Q_I [||Λ^{3/2}φ||_{L²_t L²_x}
      +(1+√2)√U_a c_h ||∇φ||_{L²_t L∞_x}].
Druga procjena je integral stvarnog Reynoldsova tenzora u⊗u−b_*⊗b_*, kontroliran s (||u||+||b_*||)||g||; prva je dualnost i egzaktni Q. Isto vrijedi uz nesolenoidalni test ako se cijeli test zamijeni s Πφ. Ne odvajati tlak na umjetno slobodan faktor.

Definiraj M_φ=∫〈f_*−N(b_*),φ〉 i A_φ kao zagradu. Sve se može izračunati iz DVA potpuna rubna polja (uz zadanu ν i trajanje), uključujući stvarni Leray nelinearni odgovor pomoćnog polja. Dobivamo
 **B_I ≥ B_min+sup_φ |M_φ|²/A_φ²**, sup samo po dopuštenim A_φ>0.
Ovo nije novo plaćanje B_I: točno je dodatni Q iz §1. U praksi bilo koji fiksni test daje valjan donji certifikat. Ako Q=0, g=0, pa je pomoćni profil stvarna NS putanja. Obratno, za stvarnu heat-min putanju Q=0. Ako f_*≠0, pomoćni profil nije stvarna NS putanja (§3).

## 3. Jednostavan pozitivan test bez nagađanja predznaka

Odaberi φ=ψ(t)b_*(t), ψ=t−(a+b)/2. Za dovoljno glatka rubna polja normirani test je valjan; uz manje regularna koristiti aproksimaciju ili kompaktne glatke testove. N(b_*) je energetski neutralan bez obzira na to je li b_* rješenje:
 〈N(b_*),b_*〉=0.
L_*(t)=〈f_*,b_*〉 ima derivaciju ||f_*||², jer f_*t=νLf_* i b_*t=f_*−νLb_*. Integracija po dijelovima s primitivnom funkcijom −(t−a)(b−t)/2 daje
 M_φ=∫ψ L_* = ½∫(t−a)(b−t)||f_*||² dt >0 kad f_*≠0.
Dakle za svaki pravi C rast (posebno C(a)=m,C(b)=2m) f_* definitivno nije nula: čisto toplinsko slabljenje ne može povećati C. Iz §2 tada slijedi strogo pozitivan i eksplicitno ocjenjiv Q_I:
 Q_I ≥ (½∫(t−a)(b−t)||f_*||²)² /
 [||ψΛ^{3/2}b_*||_{L²_tL²_x}+(1+√2)√U_a c_h ||ψ∇b_*||_{L²_tL∞_x}]².
Ova provjera radi i kad se znak L_* ne mijenja. Kvadratna cijena §2 generalnija je jer može koristiti sve prostorne nelinearne mismatchove, ne samo energetsku neutralnost. Sup i ovaj posebni test NISU dvije odvojene cijene.

## 4. Egzaktan periodički kontratest i numerička kontrola

Stvarna puna periodička jednadžba u=(exp(−νk²t)cos(k(y−Vt)),V,0), p konstantan. ν=.03,k=4,V=1,h=.4, prostorni srednjaci. N=−V∂_y u. Po dva stvarna rubna Fourierova koeficijenta u b_*:
 B_I≈.04151934541932992, B_min≈.032976915847033536,
 Q_I≈.008542429572296381.
Iz izravne odvojene kvadrature g_t i Λ^{1/2}g: .008542429572296232 (defekt 1.49e−16).
 M_φ≈.028071385828504495, iz pozitivnog vremenskog momenta .028071385828504627,
 Q lower≈.000034978797877667184 (0.409% stvarnog Q).
10 000 Simpson podintervala, dvije realne sinusne komponente, bez numeričke integracije PDE. To je nezavisna numerička kontrola zatvorenih formula egzaktne periodičke putanje, ne certificirana R³ mreža. Profil s konstantnim V na R³ nije konačnoenergijski i ne koristi se kao R³ svjedok.

## 5. Šta ograda rješava i gdje ostaje prepreka

Na svim disjunktnim stvarnim rekordima I_j, uključujući monotone i povratne etape:
 **Σ_j [B_min,j+sup_φ |M_{j,φ}|²/A_{j,φ}²]≤c U₀²/(2ν).**
Jedan stvarni globalni budžet, nema duplikacije prstenova, nema dodatnog D₃. Ovo je univerzalna gornja ograda kumulativne mjerljive nekompatibilnosti minimalnih toplinskih obnova s punom nelinearnom reakcijom. Ona je jača od samog termalnog minimuma: nijedan pravi C-udvostručujući rekord ne ostvaruje njegovu jednakost.

Ali **ne slijedi uniformno pozitivna cijena po C rekordu**. Pod NS skaliranjem u_λ=λu(λx,λ²t) C je invariantan, B i Q skaliraju λ^{-2}. Strogo pozitivan jaz može postati malen na sitnim skalama. Ova provjera već uklanja besplatnu obnovu i daje način da izmjerimo stvarni ostatak, ali ne isključuje brzo sumabilno obnavljanje. Točno otvoreno: zajednički rast normaliziranog mismatcha na istoj eventualnoj singularnoj putanji mora nadmašiti slabljenje pondera. Ne smije se proglasiti univerzalnom gornjom ogradom kritičnog rada. ¾D₃ netaknuto.
