# Potpisana regeneracija na jednom toku

Pretpostavke su iz [kritične koncentracije](CONCENTRATION_PROOF.md). Na ℝ³ razmatramo glatke prefikse maksimalnog jakog neforsiranog solenoidalnog rješenja s ν > 0 i konačnom H¹ normom u početku. Pretpostavljamo potrebnu integrabilnost za derivacije i integracije po dijelovima. Računamo nenormirane integrale. Nulto rješenje se odvaja. Za ostala polja Z, I i H su pozitivni odnosno pozitivno definitni na svakom promatranom prefiksu. Za H to slijedi jer L² polje konstantno u jednom smjeru mora nestati. Bez tog uvjeta ostaje tenzorska bilanca, a kod singularnog H ne koristimo izvod kubnog korijena.

## Zajednički gradijent i puna reakcija tlaka

Uz Jᵤ = ∇u, S = sym Jᵤ, Ω = skew Jᵤ, a = |S|, Hₚ = ∇²p, stavimo

    Z = ∫a², I = ∫a³, m = −√6 tr S³, N = ∫m, η = N/I, e = η₊,
    E = ∫|u|²/2, M = −E′ = 2νZ, dμ = M dt,
    Hᵢⱼ = ∫ ∂ᵢS:∂ⱼS, P = tr H, χ = 3(det H)^(1/3)/P,
    C = I^(2/3)/Z, F = χ e², Q = FC = χ (N₊)²/(Z I^(4/3)).

H je Gramova matrica, Hₚ dolazi iz −Δp = tr Jᵤ². Uključimo devijatorske dijelove svih sila. Vrijedi

    𝒟S = U = −dev S² − dev Ω² − dev Hₚ + νΔS,   V = Sₜ = U − u·∇S.

Izotropne komponente prve tri sile zbrajaju se u nulu točkasto. Za svaki simetrični prirast V traga nula derivacije Z,I,N su integrali 2S:V, 3a S:V, −3√6 dev(S²):V. Otuda uz G = χ(H⁻¹/3 − Id/P) i B = −2 Σ Gᵢⱼ ∂ᵢⱼS dobivamo

    δχ[V] = ∫ B:V,
    δQ[V] = ∫ [C e² B − (2Q/Z)S − (4Q/I) aS
                          − (6√6 χ C e/I) dev(S²)]:V.

U N = 0 kvadrat pozitivnog dijela ima izvod nula. Ovaj račun nema recipročnu vrijednost η. Kod S = 0 doprinos kubnih derivacija jednak je nuli. G je jedna matrica u danom trenutku, zajednička svim smjerovima. Integriranjem po dijelovima slijedi δχ[V] = G:H′. Za neadvektivne skalare Z,I,N transport nestaje zbog div u = 0. U H′ ostaje komutator iz 𝒟∂ᵢS = ∂ᵢU − (∂ᵢuₖ)∂ₖS. U kodu se njegov doprinos dobiva oduzimanjem četiri kontrakcije s U od izravnog G:H′ iz Eulerove jednadžbe s viskoznošću. Izravno je H′ᵢⱼ zbroj kᵢkⱼ|k|² Re(û*·ûₜ) u Fourierovu zapisu. Izvan zadržanog spektra polja S nema doprinosa H′ zbog ortogonalnosti. To ne vrijedi za δQ u cjelini.

Za puni tlak globalno su ∫B:Hₚ i ∫S:Hₚ nula jer div div S = 0 i sve prostorne derivacije komutiraju. Zato je jedini globalni tlačni izvor regeneracije

    Π = (χ C/I) ∫ [4e² a S + 6√6 e dev(S²)]:Hₚ .

U obje kontrakcije ostaju svi kosi članovi. Ne vrijedi lokalna ortogonalnost u materijalnoj zoni. Primjerice, poništenje prostornog integrala S:Hₚ ne određuje ni predznak ∫a S:Hₚ ni predznak ∫dev(S²):Hₚ. Označimo zbroj ostalih kontinuiranih izvora s O i R = Q′ = O + Π. U numeričkoj projekciji posebno pridodajemo jedan ostatak do izravnog projiciranog izvoda. Dijelovi u zapisu preko devijatora i cijelih tenzora nisu dva različita izvora.

## Procjena s pomičnim energetskim prozorom

**Rezultat.** Postoji obitelj dovoljnih uvjeta za nastavak u kojima pozitivan dio nastupa nakon prostornog zbroja, zbroja sila i potpisanog integrala kroz vrijeme. Uvjet ne traži monotonost C, F, η ili tlaka.

Na hipotetskom prvom singularnom vremenu T* neka r = E−E*, s = log(r₀/r), y = rC/ν², u = r kao skalarna varijabla u ovom odjeljku. Tada je J(S) = ∫₀ˢ Fy dσ = ν⁻²∫_{r(S)}^{r₀} Q(u) du. Za 0 < δ < 1 odaberimo raniji trenutak τ s r(τ) = min(r₀,r(t)/δ). Definirajmo

    Dδ(t) = ∫_{τ(t)}^t R(v) dv ,     Wδ(S) = ∫₀^{t(S)} [Dδ(t)]₊ M(t) dt .

Pišimo h = −log δ. Za S ≥ h vrijedi točno

    ∫₀^{t(S)} Dδ dμ = ν²[J(S) − δJ(S−h)] − (1−δ) r₀Q₀ .

Za dokaz u drugom članu Q(min(r₀,u/δ)) odvojimo u ≥ δr₀. Na ostatku stavimo z = u/δ. Dobivamo (1−δ)r₀Q₀ + δν²J(S−h). Oduzmemo od prvog člana. Kako je J neopadajuća, slijedi

    ν²J(S) ≤ r₀Q₀ + Wδ(S)/(1−δ).

Član koji smo odbacili na lijevoj strani je δν²[J(S)−J(S−h)] ≥ 0 prije dijeljenja. Iz ranijeg zahtjeva liminf J(S)/S ≥ Γ* > Γ₀ slijedi za svaki fiksni δ

    liminf Wδ(S)/[(1−δ) ν² S] ≥ Γ* ≥ Γ₁ > 524,82278113.

Dovoljan je jedan δ i beskonačan podniz s gornjom granicom Γ₀ = 6·2^(16/3)π^(2/3). Može se čak minimizirati normalizirana desna strana preko svih h ≤ S jer početni član ostaje isti. Slučaj δ = 1/2 označava omjer raspoložive energije. Ovdje nema dodatne cijene log 2 za udvostručenje Z.

### Kompenzacija tlaka i neovisna preostala meta

Neka Pδ i Oδ budu integrali Π i O na tom istom prozoru. Za dva realna broja p,o je

    [p+o]₊ = p₊ + o₊ − min(p₊,o₋) − min(p₋,o₊).

Posljednja dva člana daju točnu vraćenu cijenu nakon poništenja. Za jednostranu provjeru dovoljno je dokazati ∫(Oδ)₊dμ ≤ a (1−δ)ν²S + o(S), ∫(Pδ)₊dμ ≤ b (1−δ)ν²S + o(S) i donju ogradu integrala poništenja ≥ c (1−δ)ν²S + o(S) na istom podnizu, uz a+b−c ≤ Γ₀. Nijedan od tih koeficijenata ne postavljamo iz periodičkih prosjeka. Zasebna korisna varijanta ne traži gornju ogradu svakog velikog izvora. Za prozore s Oδ > 0 i Pδ ≤ 0 vrijedi točno [Dδ]₊ = Oδ [1−|Pδ|/Oδ]₊. Dakle treba kontrolirati samo manjak kompenzacije i preostale prozore, uključujući obrat predznaka. Tako se može tolerirati neograničen ukupni pozitivni rad pojedinih sila uz dovoljno dobro fazno poništenje. **Nema dokaza da tražene granice vrijede za svaki tok.** Sam Dδ može se izračunati i razlikom Q. Ta jednakost služi provjeri, a prepisivanje Q na rubovima samo po sebi ne zatvara gornju ogradu.

### Što je jače od trenutačnog rezanja

Fubini daje Wδ ≤ (1−δ)∫₀^{t(S)} r[R]₊ dt jer se pojedini v ubraja samo za δr(v) ≤ r(t) ≤ r(v). Za δ² prozor je zbroj dvaju uzastopnih prozora s omjerom δ. Nakon pozitivnog dijela i promjene varijable u drugom članu slijedi W_{δ²} ≤ (1+δ)Wδ. Zato se normalizirana ograda ne pogoršava pod udvostručenjem duljine prozora. Oba poboljšanja ostaju valjana kroz proizvoljno mnogo promjena zone, osi i skale. Strogost je moguća već za pozitivnu funkciju koja unutar prozora jednom naraste pa padne. U monotonoj fazi ne treba očekivati poboljšanje. Ne zbrajaju se ograde za različite prozore.

## Konačni interval bez poznavanja budućnosti

Na svakom [a,b] ponovimo račun sa stvarnim u(t) = E(t)−E(b). Donja granica u je nula. Tada

    J_ab = ∫ₐᵇ Q dμ = A + ∫ₐᵇ Dδ dμ/(1−δ),     A = (E(a)−E(b))Q(a),
    A − ∫(−Dδ)₊ dμ/(1−δ) ≤ J_ab ≤ A + ∫(Dδ)₊ dμ/(1−δ).

Ovo je zasebna lokalna provjera. Ne proglašavamo E(b) terminalnom energijom singularnog rješenja. U okviru jedne dionice duž cijelog prozora primjenjujemo istu rezidualnu energiju. Pri sastavljanju dionica nova početna vrijednost ulazi samo kad je integral izrijekom particioniran.

Mjerenje koristi dvije rekonstrukcije. Prva integrira M Q i (E−E(b))R trapezno i Simpsonovim pravilom u fizičkom vremenu. Druga predstavlja Q linearno između susjednih uzoraka energije i obrađuje svaku linearnu dionicu analitički. Svaka sila dobiva prirast prema trapeznoj kvadraturi Rᵢ dt. Razlika do izmjerenog ΔQ jest zasebni potpisani sedmi član, uključujući vremensku diskretizaciju. Spremamo njegov ponderirani L¹ iznos. U prvoj metodi referentni prisilni član šest je projekcijski ostatak. U drugoj se oba ostatka čuvaju odvojeno. Za podjelu na intervale koristimo uniju uᵢ i δuᵢ, a zatim presjek s nulom prije integriranja pozitivnog dijela. Ograde su egzaktne za linearnu rekonstrukciju do zaokruživanja, bez intervalnog certifikata za stvarnu 3DNS putanju.

## Zajednička kvadratna ograda iz sila

Možemo postaviti cilj bez rubnih vrijednosti Q na svim prozorima. Raspodijelimo R linearno u Rⱼ kako je izvedeno iz 𝒟S. Na ℝ³ nema numeričkog ostatka. Uvedimo bⱼ(s) = r²Rⱼ/(ν² M), prošireno nulom za s < 0. Tada uz h = −log δ vrijedi

    Lⱼ(s) = ∫₀ʰ exp(−v) bⱼ(s−v) dv/(1−δ)
          = r(s) ∫_{τ(t)}^t Rⱼ dt / ((1−δ)ν²).

Za jednakost koristimo dt/ds = r/M te r(s)/r(s−v) = exp(−v). Funkcije bⱼ uključuju stanje polja u istom trenutku kada se računa sila. Dovoljno je pretpostaviti lokalnu kvadratnu integrabilnost. Neka je

    Tᵢⱼ(S) = ∫₀ˢ Lᵢ Lⱼ dσ,
    T = 1ᵀ T(S) 1 = ∫₀ˢ (Σ Lⱼ)² dσ.

Prigodna oznaka T ovdje je skalarna kvadratna forma. Ne označava vrijeme sloma. Iz gornje ograde preko Wδ i Cauchyjeve nejednakosti

    J(S) ≤ r₀Q₀/ν² + ∫₀ˢ [Σ Lⱼ]₊ dσ ≤ r₀Q₀/ν² + √(S T).

Prema tome slom zahtijeva liminf T/S ≥ Γ*² za svaki fiksni δ. Dovoljna bi bila gornja granica Γ₀² duž jednoga neograničenog podniza. To je uvjet o zajedničkoj autokorelaciji sila. Nije potreban zaseban konačni limit za svaki element matrice. Za P = L_tlak i O = Σ_{j≠tlak} Lⱼ vrijedi egzaktno

    T = ‖P‖² + ‖O‖² + 2〈P,O〉
      = (‖P‖−‖O‖)² + 2(‖P‖‖O‖ + 〈P,O〉).

Oba člana posljednjeg retka su nenegativna. Time razdvajamo nepodudarnost iznosa od odstupanja od suprotnog smjera u prostoru vremenskih funkcija. Mali relativni kutni nedostatak sam nije dovoljan kada norme rastu. Za predznak tlaka nema pretpostavke. Uvjet može biti stroži od izravne kontrole Wδ jer kažnjava i velika negativna odstupanja. Gornji rezultat je uvjetan. **Ne znamo ograničiti oba člana iz same NS energije i viskoznosti.**

Numerički zapis [work.json](replays/0.46.0/work.json) koristi konačno u i samo prefiks u ≥ u₀/16 svake dionice. To odgovara S = log 16 ≥ h. Spremamo matricu bez faktora ν⁻⁴,

    Gᵢⱼ = ∫_{u₀/16}^{u₀} u Dᵢ(u) Dⱼ(u) du/(1−δ)²,
    J_prefiks ≤ u₀Q(a) + √(log(16) · 1ᵀG1).

G u tom zapisu nije gradijent χ. Dᵢ je razlika odgovarajuće potpisane primitive sile. Za mjerenje su uključeni projekcijski i vremenski ostatak kao dva zasebna stupca. Zbroj prvih pet stupaca prije kvadriranja koristi samo fizikalne izvore. Nema pristup izmjerenom ΔQ. U gornjoj nejednakosti za interpolant ulazi svih sedam. Na svakoj ćeliji integrand je kubni polinom. Zapis provjeravamo integralom u bazi linearnih funkcija i Gaussovom kvadraturom s dva čvora te neposrednim kvadratom zbroja. Nijedan od kvadrata nije dodatni gubitak energije. Konačno u ovisi o već izmjerenom kraju dionice i ne daje procjenu E*.

## Materijalna zona i tlačna reakcija

Za zonu B(t) dobivenu tokom iz B(0) neka su i = a³, ρ = m/i na i > 0 i ρ = 0 na nulama, I_B = ∫_B i i N_B = ∫_B m. Tada je η_B = N_B/I potpisani doprinos cijelom η. Može se razložiti kao (I_B/I)(N_B/I_B) gdje I_B > 0. Prvi je faktor udio kubnog momenta. On ne mjeri volumen. Za svaku silu Uⱼ u materijalnoj derivaciji vrijedi

    δmⱼ = −3√6 dev(S²):Uⱼ,     δiⱼ = 3 a S:Uⱼ,
    η′_{B,j} = (∫_B δmⱼ − η_B ∫ δiⱼ)/I
             = ∫_B (δmⱼ − ρ δiⱼ)/I + (∫_B ρ δiⱼ − η_B ∫ δiⱼ)/I .

Za prvi red koristi se očuvanje volumena pri pomaku oznaka. U drugom retku prvi integral opisuje promjenu lokalnog oblika, drugi promjenu relativnih težina uključujući zajednički nazivnik. Na nuli a oba su integranda definirana bez singularnosti. Za tlak je Uₚ = −dev Hₚ. Poissonova jednadžba koristi cijelo polje, uključujući izvore izvan B. Ova podjela govori gdje se osjeti reakcija. Ne lokalizira izvor tlaka i ne predstavlja evoluciju s uklonjenim tlakom.

Na česticama razlikujemo interpolirani fizički U i izravnu materijalnu derivaciju interpolanta. Potonja je interpolirani projicirani Sₜ plus derivacija interpolacijskih težina za S duž stvarne brzine oznake iz integratora. Njihova razlika uključuje rez spektra, interpolaciju i nekomutiranje produkata s interpolacijom. Vodimo je jednom. Globalno ostaje zasebna razlika η − η_A − η_B − η_C zbog kvadrature čestica. Prikaz zone B kao dviju fiksnih skupina smije se upotrijebiti samo umjesto B u zbroju. Ponovljeni prijelazi predznaka dopušteni su na istom identifikatoru. Usporedba predznaka na krajevima koraka ne određuje točno vrijeme prolaza ni broj neopaženih prolaza.

Za dva kraja s η ≥ 0 postavimo L = χ C i označimo aritmetičku sredinu krajeva crtom. Bez vremenske aproksimacije vrijedi

    ΔQ = overline(η²) ΔL + overline(L) (η_b+η_a) Δ η,
    Δ η = Δ η_A + Δ η_B + Δ η_C + Δ ostatak_uzorkovanja .

Ovo slijedi razvojem razlike dvaju produkata. Kod promjene predznaka prvo upotrijebiti Δ(η₊²) u produktnoj formuli. Izvod iznad daje simetričnu raspodjelu promjene između dva faktora. To nije jedinstvena uzročna dekompozicija. Prijenos predznaka čestica, diferencijalne bilance sila i integrali FC dμ odgovaraju na različita pitanja, pa ih ne zbrajamo.

### Zašto je rotacijski član mogao promijeniti stranu

Za Ω = skew ∇u je Ω² = (ω⊗ω − |ω|² Id)/4. U zapisu pomoću devijatora vrijedi

    U_Ω = −dev(ω⊗ω)/4,
    δm_Ω = (3√6/4) (|Sω|² − |S|²|ω|²/3),
    δi_Ω = −(3/4) |S| ω·Sω,
    δm_Ω − ρ δi_Ω = δm_Ω + (3/4)ρ |S| ω·Sω .

Izvod slijedi kontrakcijom s dev(S²) i S. Kvadrat |Sω|² sadrži sve članove ωᵢωⱼ(S²)ᵢⱼ. Time rotacijska sila može pomoći potpisanom brojniku jedne skupine i kočiti drugu. Osim toga promjena oblika može biti malena dok se relativne težine snažno mijenjaju. Sam znak ne daje identifikaciju zakretanja svojstvene osi, a ovaj izvor nije isto što i izravno zakretanje ω. Za podskupinu D fiksiranih oznaka provjeravamo parcijalni integral deformacije, tlaka i viskoznosti te njegov zbroj s rotacijom. To je račun na istom rješenju. Izostavljanje rotacije iz jednadžbe promijenilo bi i sam tlak.
