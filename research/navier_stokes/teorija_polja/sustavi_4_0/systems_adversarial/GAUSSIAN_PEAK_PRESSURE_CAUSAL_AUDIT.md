# Zašto stvarni vrh raste: tlak, geometrija, puni materijalni odgovor

30.12.2026. **GLOBAL REGULARITY — OPEN.** Odgovor na zahtjev da se ne promatra samo mogućnost, nego egzaktni uzrok dopuštene reakcije ili razlog zabrane. Ovdje je demonstriran jedan stvarni uzrok iz punog R³ NS polja. Nema novog DNS-a, nema umjetnog tlaka, nema ekstrapolacije lokalnog predznaka na sve vrijeme. ¾D₃ netaknuto.

## 1. Isti stvarni polazni profil

Iz SIGNED_MINIMUM_ACTIVE_SCALE: v_G=G(r(z²−1)e_r+(2−r²)z e_z), G=exp(−(r²+z²)/2). Schwartz bez swirla, osnosimetrično solenoidalno. Njegov curl je ωθ=r z(7−r²−z²)G. Oba u₀^±=±a v_G generiraju jedinstvene globalno regularne NS putanje na R³, poznati no-swirl teorem (https://www.numdam.org/item/CML_2015__7_2_67_0/). Ovo nije nova hipoteza o rješenjima.

Vrhovi |ωθ| imaju s=r²+z²=(11−√65)/2=1.46887112585..., X=r²=Y=z²=s/2. Na v_G α=ξ·Sξ=(Y−1)G≈−.127411492765; geometrijska cijena d=|∇ξ|²−Δw/w=7 točno. Na −a v_G α=a|α_f|, početna log stopa w je a|α_f|−7ν, na +a v_G −a|α_f|−7ν. Vrh je stvarni maksimizator, ne konstruirani uzorak.

## 2. Cijeli tlak iz izvornog profila, ne slobodna vrijednost

Za u=v_G, pravilan cilindrični ∇u (r,θ,z):
    A_rr=(Y−1)(1−X)G, A_θθ=(Y−1)G, A_zz=(2−X)(1−Y)G,
    A_rz=rz(3−Y)G, A_zr=−rz(4−X)G.
Ostali članovi su nula. Tr A=0. Poissonovo pravilo neforsiranog NS:
    −Δp=tr(A²)=Q(X,Y)exp(−X−Y),
    Q=6−6X+2X²−12Y−12XY+2X²Y+6Y²+2XY².
Za u=±a v_G tlak je a²p (isti za oba ulaza).

Koristi inverzni Laplacian p=∫_0^∞ e^{tΔ}(QG²)dt. Gaussov heat integral izražen s b=(1+4t)^−1, v=(1−b)/2, daje (1+4t)^−3/2 exp(−b(X+Y)) puta očekivanje Q pod normalnom raspodjelom sredine bx i varijance v. Potrebni momenti:
    E X*=b²X+2v,
    E X*²=b⁴X²+8v b²X+8v²,
    E Y*=b²Y+v,
    E Y*²=b⁴Y²+6v b²Y+3v².
X* i Y* neovisni su u ovom matematičkom Gaussovu heat integralu (ne pretpostavlja se neovisnost NS modova). Neka Q_b bude Q nakon zamjene ovom očekivanom vrijednošću, uključujući stvarni miješani polinom. U r>0 zbog azimutalne ξ je Hess p_θθ=p_r/r=2 p_X. Promjena b=q² izvodi točan jednodimenzijski integral

    H_p := Hess p_θθ = ∫_0^1 exp(−q²s)[∂_X Q_{q²}−q² Q_{q²}] dq.

Nije izostavljen nelokalni tlak. Inverz je standardni konačnoenergetski Newtonov, nema namještenog harmonijskog dodatka.

**Racionalni intervalni audit**: [audit_gaussian_peak_pressure.mjs](audit_gaussian_peak_pressure.mjs), stvarno izvršen. S korijenom s omeđenim racionalno i polinomom u b, eksp(−s b) omeđen je Taylorovim polinomom reda 20 i uniformnim ostatkom (3/2)^21/21!, svaka monomska integracija je točno 1/(2n+1). Račun koristi BigInt i usmjereno zaokruživanje na 40 decimalnih mjesta. Sljedeće su konzervativne racionalne ograde (ne numerička kvadratura):
    −.122837 < H_p < −.122836,
    .1066 < −H_p−α_f² < .1067,
    H_p≈−.1228367888636,
    α_f²≈.0162336884886.
Ograda ostatka integrala iz eksp faktora <1.20·10^-14, ostale intervalne širine iz racionalnog korijena ostaju u certifikatu. Sve provjere PASS.

## 3. Egzaktan razlog zašto α može dalje jačati

Na istom materijalnom presjeku, puni zakon iz MOVING_PEAK_PRESSURE_COMPATIBILITY:
    D_t α=−α²+|(I−ξξᵀ)Sξ|²−ξ·Hess p ξ
           +ν ξ·ΔA ξ+2ν Sξ·(I−ξξᵀ)Δω/w.
Na azimutalnoj ξ v_G, Sξ=αξ, pa drugi i zadnji član nestaju TOČNO, ne aproksimativno. Ostaje ν ξ·ΔA ξ=ν(Δu)_r/r, ali na navedenom stvarnom vrhu
    (Δv_G)_r/r = [(X−4)(Y−1)+3−6Y+Y²]G
                = (s²−11s+14)G/2 = 0.
Dakle iz same pune jednadžbe, ZA OBA znaka u₀=±a v_G,

    D_t α(t=0,x_peak) = a²(−α_f²−H_p),
    .1066 a² < D_t α < .1067 a².

**MOŽE** se lokalno obnavljati pozitivno rastezanje jer stvarni tlak u smjeru vrtložnosti nadjačava negativni kvadrat. Konkretno p_H negativan, pa −H_p veći od α² više od sedam puta. Ovaj je materijalni rezultat na stvarnom početnom vrhu, ne izvod duž unaprijed namještenog ni budućeg max centra. Čak i pri +a, α počinje postajati manje negativan premda w opada: pozitivan D_tα ne znači automatski pozitivan rast w.

Može se izolirati vrlo udaljeni dio ovog konkretnog uzroka: na istom x_peak za izvor izvan udaljenosti 5 (u duljinskoj normalizaciji v_G) fourth Newton derivative estimate 204/(4π d⁵) daje |H_p,far|≤(204/(4π))U(v_G)/5⁵<.05712 (U=7π^(3/2)/4, √π<2). Zato unutarnji izvor do te udaljenosti zadržava H_p,near<−.065716 i sam nadjačava α_f²<.01624, neovisno o predznaku udaljenog dijela. To je točno određen fizički presjek p iz cijelog u. Ovdje udaljenost 5 NIJE dokaz lokalizacije na R_M; ona je konkretni radijus u ovom profilu. Kritični bliski/intermedijarni sektor na sve sitnijim skalama ostaje za dokaz.

## 4. Ne izgubiti ni zakrivljenost, čak kad je tlak poznat

U no-swirl klasi i gdje w=|ωθ|>0 vrijedi D_t w=α w+ν Lθ w, Lθ=Δ−1/r², d=−Lθw/w. Za trenutni stvarni vrh ∇w=0. Deriviranje CIJELOG quotienta i komutatora, bez resetiranja d:

    [D_t,Lθ] w=−(Δu)·∇w−2∂_i u_j ∂_{ij}w+2u_r w/r³,
    D_t d=−Δα+2 A:Hess w/w−2u_r/r³+ν(d²−Lθ²w/w)
    (na vrhu).

Za v_G pri X=Y=s/2, ∂_r α=−rα, (Δv_G)_r/r=0 ⇒ Δα=2α. Sva polja u ovoj rečenici evaluirana su u t=0 stvarnom presjeku.
    H:= w_rr/w=w_zz/w=−1/X−2/(7−s)−4X/(7−s)²−1,
    w_rz/w=−4rz/(7−s)², w_θθ^{Hess}/w=0,
    A:Hess w/w=−α_f H+4X²G/(7−s)².
Za Lθ²w/w: operator na r z f(s)G je r z G T f, T=4s∂_s²+(14−4s)∂_s+(s−7). Na f=7−s, T f=−s²+18s−63, T²f=−s³+33s²−297s+693. Na korijenu s²−11s+14=0 vrijedi T²f=−41s+385. Stoga za u₀=±a v_G

    D_t d= ±a C_d+ν C_ν,
    C_d=−2α_f+2(−α_f H+4X²G/(7−s)²)−2α_f/X≈−.04893895929435,
    C_ν=49−(−41s+385)/(7−s)≈−9.717902119045.
Član d se ne pretpostavlja rastućim niti konstantom 7 u vremenu. Cijela geometrija iz izvornih derivacija.

Racionalni audit za a=200ν:
| stvarni početni materijalni potpis | −200ν v_G | +200ν v_G |
|---|---:|---:|
| D_t log w /ν | +18.482298553 | −32.482298553 |
| D_tα/ν² | 4264.124015 | 4264.124015 |
| D_t d/ν | +.0698897398 | −19.5056939779 |
| D_t² log w/ν² | +4264.054125 | +4283.629709 |

Posljednja dva geometrijska predznaka i oba druga materijalna izvoda potvrđena su racionalnim intervalima u istom scriptu, a ne razlikama spremljenih vremena. Viskoznost i tlak uključeni u točno jednu signed dinamiku. Uočiti da drugi materijalni izvod može biti pozitivan čak i kad prvi negativan; ne zaključivati da fluid mora doživjeti singularnost, niti da nužno nastaje lokalni obrat. Oba su poznato globalno glatka. Ovo NIJE drugi izvod globalnog maksimuma M; grana maksimuma može se pomaknuti i mijenjati.

## 5. Što se može zaključiti, a što ne

DOKAZANO: postoji stvarni fizički mehanizam koji kratkotrajno održava rastezanje unatoč negativnoj samopovratnoj kontrakciji. Točno ga znamo imenovati kao `−ξ·Hess p ξ` u punom odzivu. Isti tlak može podržati α pri oba različita početna predznaka dok ukupni rast w ima suprotne znakove. Dva izostavljena faktora u sirovom ODE modelu su puna prostorna tlak-geometrijska korelacija i materijalna evolucija zakrivljenosti d (plus promjena aktivnog vrha). Ne znamo radi li se o jedinoj informaciji za globalni problem.

OTVORENO: mora li se kroz čitavu stvarnu povijest održavati potpuni potpis α−νd, ili mora pasti dostatno prije beskonačne kritične koncentracije? Ne smijemo odgovoriti "nemoguće" samo zato što nije nađeno singularno polje. Sljedeći konkretni napad treba nositi `−α² + angular − Hess p + mixed viscosity` zajedno s egzaktnim D_t d i stvarnim rubom zone, ne analizirati ih kao nezavisne inpute. Izvedena kompatibilnost tlaka između skala zadržava cijeli u. Rezerva ¾D₃ netaknuta.

Reprodukcija: `node research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/audit_gaussian_peak_pressure.mjs`. Interni egzaktni algebraički gate PASS; nov neovisni matematički audit obvezan. 
