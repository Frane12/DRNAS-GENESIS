# DRNAS — trzaj, jojo i stvarni vremenski raspored regeneracije

30.12.2026. **GLOBAL REGULARITY — OPEN**, ¾D₃ netaknuto. Uključuje korisnikov dostavljeni 3-stranični PDF "DRNAS_Trzaj_i_jojo(1).pdf" (30.12., periodički test). Povezuje ga s STRICT_PROOF_DEPENDENCY_CUT i JOINT_HELICAL_HARMONIC_FORCE_COST. Nema novog energetskog budžeta. Ovo je analitička provjera identiteta i tabelarnih podataka iz PDF-a, ne ponovljeni DNS niti R³ continuum certifikat.

## 1. Šta stvarna sim pokazuje

Periodički [0,2π)³, ν=0,03, u₀=(2 sin z,0,6 sin x,0,6 sin y) s prostornim srednjacima, glavni 48³ dt=0,02. Ukupni Z vrh t≈4,742165, dok F₃=||P_{|k|>3}u||²/2 raste do t≈6,608 (oko 1,866 kasnije). Na t=5:
    Z_low′=−0,45065, Z_high′=+0,20962, Z′=−0,24103,
    F₃′=+0,00367.
Aritmetički PASS: prvi dva člana zbrajaju se u −0,24103. Sitni pojas raste dok ukupna enstrofija pada; nema univerzalnog zahtjeva da svi pojasevi imaju isti predznak. Drugi visoki vrh 0,049787 prema prvom 0,024393 (omjer 2,041036...). To je stvarna preraspodjela/obnova jednog pojasa kroz konačnu periodičku putanju, ne rast cijelog C do singularnosti.

## 2. Trzaj nije zasebni uvijek negativni mehanizam

Neka v=u_t,j=u_tt (Eulerove derivacije; ne D_t²u). Za Z:
    Z″/2 = ||∇v||²+〈∇u,∇j〉 = P₂′−ν A′.
P₂=〈ω,Sω〉, A=||Lu||². Iz punog materijalnog D_tω=Sω+νΔω i D_tS=−S²−Ω²−Hess p+νΔS, Ωω=0; integrirani transport nestaje:
    P₂′=||Sω||²−∫ω·Hess p ω
         +ν∫[2 Δω·Sω+ω·ΔS ω].
Ovo je egzaktno na glatkom NS. Na Galerkinovoj trajektoriji koja ima puni fizički rezidual f, doda se 2〈curl f,Sω〉+〈ω,S(f)ω〉; ne proglasiti f=0 samo zato što je projektirana ODE riješena.

PDF tablica pri 64³ dt=.02: +1,181867 (rastezanje), +0,072845 (pressure s predznakom), −1,321176 (difuzija u P), −0,378433 (ν A′), −0,000004 (rez), zbroj −0,444901 točno na prikazanoj preciznosti. Pozitivnost tlaka u ovom presjeku znači da tlak nije uvijek brake; upravo ukupni signed saldo odlučuje obrat. Brojevi uz ranija 32³/48³/dt/2 ostaju numerički trag, ne R³ dokaz. 

Za fiksni visok rez K, h=P_{>K}u,F_K=||h||²/2:
    F_K″=||P_{>K}v||²+〈h,P_{>K}j〉
         = Π_K′−ν Z_{>K}′,
uz isti N/Leray, ne pomičnu masku. Na prvom vrhu, dolini i drugom vrhu u PDF-u:
    (+0,065648)−0,090728=−0,025080,
    (+0,059040)−0,032465=+0,026575,
    (+0,087105)−0,122578=−0,035473.
Sva tri imaju negativnu projekciju trzaja, ali u dolini pozitivni kvadrat pobjeđuje. Zato nije dovoljno dokazati negativan jerk pairing sam po sebi. Potrebna je gornja cijena razlike kroz cijelu istu putanju.

## 3. Egzaktni vremenski raspored, uključujući stvarne rubove

Za bilo koju glatku stvarnu skladišnu veličinu F na [a,b], h=b−a, midpoint t₀=(a+b)/2:
    **F(b)−F(a) = h[F′(a)+F′(b)]/2 −∫_a^b(t−t₀)F″(t)dt.**
To je izravno integracija po dijelovima. Za stacionarne krajeve F′(a)=F′(b)=0, ∫F″=0. Ako I=∫[F″]_+=∫[−F″]_+>0, t_+,t_- stvarna težišta tih potpisanih dijelova, tada
    F(b)−F(a)=I(t_-−t_+).
Dakle kasniji prosječni trenutak negativne zakrivljenosti može dati viši sljedeći vrh čak kada je znak samog jerk pairinga negativan na sva tri presjeka. Na PDF podacima I=0,029952, t_−−t_+≈0,847817, produkt 0,025393814784, a tablična ΔF=0,025394, razlika ≈1,85·10^-7 (razumno za zaokružene podatke). Navod o 10^-8 odnosi se na neobrađene snimke koje ovdje nismo imali. Neovisno provjerena algebra, ne raw numerička preciznost. Nema predviđanja budućih trenutaka iz ovih naknadnih težišta. 

Na potpunom stvarnom C rekordu m→2m obično rubovi NISU stacionarni. Ako h_j=|I_j| i E_j=∫Z, h_j≤U_j E_j/m_j², onda primjena istog identiteta na C daje nužno
    |C′(a_j)+C′(b_j)|+∫_{I_j}|C″| ≥ 2m_j/h_j ≥ 2m_j³/(U_j E_j).
Ako bi oba kraja bila stacionarne točke C, tada I_C≥m_j/h_j i rast zahtijeva t_−>t_+. Ali generalno možemo imati velik rubni rukav ili trajni monotoni rast; ne pretpostaviti jojo na svakoj putanji. Ovo je potrebna vremenska cijena, **ne nova nezavisna gornja ograda**.

## 4. Jedna zajednička veza visokih jojo gomilanja s kritičnim C

Na svakoj stvarnoj glatkoj putanji, u bilo kojoj od konsistentnih Fourierovih normalizacija:
    C=∫ |k||û|²=2∫₀^∞ F_K dK.
Svi rezovi K su fiksni tijekom svake derivacije. Na jednom potpunom C rekordu odaberi R=m/(4U_j), tada
    2∫₀ᴿ [F_K(b_j)−F_K(a_j)]dK≤R U_j=m/4,
pa 
    **2∫ᴿ∞ [F_K(b_j)−F_K(a_j)]dK≥3m/4.**
To je pravi zajednički zahtjev za kritični rast; jedan pojas može primati energiju i kad ukupni Z pada, ali da raste C treba sve visokofrekvencijske potpisane ΔF povezat s ISTIM intervalom. Primjenom identiteta §3 na svaki K>R i integracijom:
    2∫ᴿ∞ ΔF_K dK
     = h∫ᴿ∞[F_K′(a)+F_K′(b)]dK −2∫_I(t−t₀)∫ᴿ∞ F_K″dK dt.
Sva preklapanja po K ovdje su TOČNO layer-cake za C, ne nezavisno plaćanje svakog pojasa. Na glatkom prefiksu integrali su konačni; prema T* nije dokazano uniformno integriranje. Stoga neto visoki C rast zahtijeva
    ∫ᴿ∞|F_K′(a)+F_K′(b)|dK +∫_I∫ᴿ∞|F_K″|dKdt ≥3m/(4h).
Nije dodatni budget; to je točna diagnostika izvorne kritične pohrane, s potpisanim integralom važnijim od apsolutnih maksimuma. NEMESIS neka u stvarnim C rekordima mjeri `F_K, F_K′, F_K″` i rubove uz isti u,v,j, puni tlak/residual i quadrature, uključujući negativne povratke. Na lokalnom visokorepnom jojou koristiti stvarne stacionarne točke samo ako su potvrđene, ne domišljati ih.

## 5. Status i integriranje u prioritet

PDF se sada koristi kao valjan **numerički kontratest** univerzalnoj monotonosti pojasa i pretpostavljenom samokočenju samo zbog predznaka trzaja. Egzaktni vremenski identitet i layer-cake C bridge su primjenjivi na svaki stvarni glatki prefiks. Ključna obveza još je upper bound stvarnog kumulativnog signed C rada/kašnjenja kočenja kroz rekord iste putanje, ne pojedinačni primjer. Kod istraživanja treba usporediti hoće li se kočenje dovoljno brzo vratiti kroz sve visoke pojaseve, a ne namjerno nametnuti obrat. **Ne proglašavamo dokaz globalne regularnosti.** ¾D₃ netaknuto.
