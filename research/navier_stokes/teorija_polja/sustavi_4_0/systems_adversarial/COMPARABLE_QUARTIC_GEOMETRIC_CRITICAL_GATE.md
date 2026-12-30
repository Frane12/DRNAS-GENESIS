# DRNAS — usporedivi visoki izvor: direktna kritična geometrijska apsorpcija i stvarni protivnik

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja QUARTIC_DONOR_SWEEPING_CUMULATIVE_CLOSURE i SELECTIVE_HELICAL_HIGH_TAIL_CRITERION. Ne otvaramo novo beskonačno deriviranje. Puni neforsirani 3DNS R³, ν>0. Bez novih energetskih rezervi / ¾D₃ netaknuto. Napad na usporedive i prijelazne izvore daje nove precizne SAFE podklase, ali i egzaktni razlog zašto opća lokalna apsorpcija svježeg F ne prolazi.

## 1. Izravna zajednička geometrija energije i heliciteta, bez F′

U=||u||²,Z=||Λu||²,C=||Λ^(1/2)u||²,M₃=||Λ^(3/2)u||², Q=UZ, v=1−C²/Q, W=Cv. Potpis P₁=〈Λu,N〉, N=−Π div(u⊗u). Iz prethodnih egzaktnih identiteta 〈u,N〉=〈curl u,N〉=0, za svako realno γ,η:
    P₁=〈(Λ−γ I−η curl)u,N〉.
Ovdje se optimizira STVARNO polje u, ne N regresija iz W prethodne leme. Nije nova energija, nego najbolji izbor dvije neutralne kontrakcije. 
Neka h=C_+−C_−=〈u,ω〉, Z_h=Z_+−Z_−. U stvarnom spektru s x=s r, f=|x|:
    Δ_h = min_{γ,η} ||(Λ−γ I−η curl)u||²
        = Z−C²/U − (Z_h−h C/U)²/(Z−h²/U) ≥0.
Ovo je Schurov komplement stvarne radijalno-helicitetne Gram matrice (1,x,|x|) pod kinetičkom spektralnom mjerom. Nenulti R³ L² ima Z−h²/U>0, jer ne postoji nenulto L² polje podržano samo na jednoj sferi potpisanih radijusa. Nulto stanje zasebno. Ako je jedan znak odsutan, Δ_h=0 točno. 
Definiraj W_h=C Δ_h/Z≤W. Iz punog N:
    ||N||₂≤||u||₆ ||∇u||₃ ≤ C_S c_* √Z √M₃,
c_*=(2π²)^(-1/6), C_S standardna prethodno korištena dot H¹→L⁶ Sobolevljeva konstanta. Vektorske/tensor norme slijede primjenom skalarne Sobolevljeve nejednakosti na komponente i Minkowski. Cauchy Z²≤C M₃ daje
    **|P₁| ≤ K_h √W_h M₃**,   K_h=C_S c_*,
    C′ ≤ 2(K_h√W_h−ν) M₃.
Korišten je cijeli potpis N, ne apsolutno zbrajanje novih W i C budžeta.

Ako W_h≤ν²/K_h² na cijelom kasnom glatkom prefiksu, C ne raste ⇒ ESS nastavak ⇒ SAFE. Slabije je dovoljan ∫(K_h√W_h−ν)_+ M₃ konačan. Na svakom stvarnom C-udvostručenju m→2m nužno ∫_{W_h>ν²/K_h²}(K_h√W_h−ν)M₃≥m/2. Ta nužnost vrijedi i za sve usporedive/intermedijarne kvarte zajedno, bez izvođenja višeg reda. Ne tvrdi se univerzalna omeđenost W_h.

**Dva različita chiralna radijusa, ne zahtijevamo mali ukupni W.** Ako oba U_s>0, neka a_s=C_s/U_s, V_s=Z_s−C_s²/U_s. Izaberi affine fit |x| koji prolazi kroz (a_+,a_+) i (−a_-,a_-). Slope η=(a_+−a_-)/(a_++a_-), intercept γ=2a_+a_-/(a_++a_-), pa
    Δ_h ≤ 4(a_-² V_+ + a_+² V_-)/(a_++a_-)².
Oba chiralna radialna pojasa mogu biti oštro koncentrirana oko različitih, čak rastućih radijusa, dok ukupni W nije malen. Gornji kriterij zato zatvara cijelu takvu GLATKU POVIJEST ako ovaj efektivni W_h ostane ispod praga; ne pretpostaviti invariant zbog početne konfiguracije.

## 2. Direktno razgraničenje svih radialnih razmaka kroz lokalne S_K gateove

Koristi dyadički K≤max r_i<2K. Na miješanim trijadama s min≥K/8, cijeli r_i u S_K=[K/8,2K]. Za bilo koji K i presjek t definiraj
    Δ_K(t)=min_{γ,η} Σ_s∫_{S_K}(r−γ−η s r)²|û_s|².
Na rank-deficient mjeri (ili potpuno nultoj) koristiti infimum i nulti slučaj bez dijeljenja; nije problem za stvarno L². Kao u §1 može se izračunati točnim lokalnim momentima. 
Na POTPUNOJ miješanoj trijadi ∑T_i=∑s_i r_i T_i=0. Zato je S_C=Σ_i(r_i−γ−η s_i r_i) T_i za ISTE parametre svih 3 slota. Biraj γ,η optimalne za S_K, ne za svaku fazu ili pojedinačni receiver. 
|T_i|≤4K∏|a|; za rezidualni faktor koristi Fourier L², ostala dva L² i L¹≤c K^(3/2)√U_{S_K}. Time
    |P_{1,comparable,K}| ≤ c K^(5/2)√Δ_K U_{S_K}
                        ≤ c₁ √(Δ_K/K) M_{3,S_K}.
Posljednji korak M_{3,S_K}≥(K/8)^3 U_{S_K}. Konstante su univerzalne (konzervativne), uključujući točno 1/6 i finite sign sum; ne tvrdimo njihovu optimalnost. Ovo vrijedi i za simetrični podsektor trijada unutar stvarnog punog u. Čiste trijade imaju S_C=0.

Ako min<K/8, označi najmanji dyadički L≤r_min<2L, L≤K/8. Druga dva u [K/2,2K]. Za mali suprotni radijus |2r_o Δ|≤2r_o²≤c L²; za mali istosmjerni radijus |2r_o Δ|≤c K², ali geometrija HELICAL_GEOMETRIC_LOW_SLOT_CLOSURE prisiljava determinantni faktor ≤c L/K. 
Niski Fourier L¹≤c L√C_L (C_L=∫_{L≤r<2L} r|û|²). Dva velika L² produkta ≤c K^(-1) C_{S_K}. M₃ u velikom S_K≥c K² C_{S_K}. Stoga:
    |P_{1,odd-low,L,K}|≤c₂ (L/K)^3√C_L M_{3,S_K},
    |P_{1,same-low,L,K}|≤c₂ (L/K)^2√C_L M_{3,S_K}.
Jedinstveni max K i min L, finite oznake slota, bez dvostrukog računanja. Na osnovi kompletnog cikličkog potpisa time je načinjena ISCRPNA alternativa za sav trenutni P₁, pa i međusektor:
    |P₁| ≤ A Σ_K M_{3,S_K} [√(Δ_K/K)+Σ_{L≤K/8}(L/K)^2 √C_L],
za neku fiksnu univerzalnu A [iz gornjih jasnih Fourier konstanti], širi S_K=[K/8,2K] radi zajedničke sheme. Pojasevi imaju konačan overlap ≤5 gotovo svuda. Koriste se puni potpis i iste radijalne norme u svim članovima. U ovoj alternativnoj C ocjeni ne dodavati prethodnu M₃ apsorpciju iz F bilance.

Ako za sve K≥K₀ na kasnom prefiksu uglata zagrada ≤ν/(5A), visoki dio P₁ pokriven je postojećim νM₃. Preostali K<K₀ ukupno omeđen s c K₀^(7/2) U₀^(3/2) (cubic Fourier L²,L²,L¹ i težina K²; geometrijski zbroj na malim K), integrabilno na konačnom vremenu. C bounded⇒regular. Ovo je eksplicitni SAFE predikat na zajedničku lokalnu geometriju svih skala, ne pretpostavka bounded ukupnog C. Primjer običnog dovoljnog setupa: uniformno dovoljno mali kritični C_L na svim visokim dyadičkim pojasevima (poznati kritični Besov-tip mehanizam), jer Δ_K/K≤c Σ_{L~K}C_L i geometrijski suma (L/K)^2, a konačno niski L se gube kad K→∞. Iz toga se ne izvodi da obična energija daje tu uniformnu malenkost. Ta je točno otvorena fizička koncentracija.

## 3. Stvarni protivnik pokušaju univerzalno negativnog usporedivog F

U trenutku kad je u_-≡0, puni NS može aktivirati u_- kroz N_-; ne smije se koristiti decimated jednadžba. Iz identiteta P₁=2〈Λu_-,N_-〉 (nelinearni helicitet) i u_{-,t}=−νLu_-+N_-:
    P₁(0)=0,   C′(0)=−2νM₃(0),
    **P₁′(0)=2||Λ^(1/2)N_-(0)||² ≥0**.
Ovaj izvod koristi se samo kao egzaktni KONTRATEST, ne kao nova dokazna hijerarhija. U τ=0 svaki miješani Ξ je nula; termalni dio Ξ′ time je nula, a jedini preostali F slot može biti upravo novo stvorena suprotna chiralnost n_-. 

Eksplicitni legalni R³ početak s nenultim N_-: dva čista pozitivno-helicalna Fourierova paketa oko p=(1,0,0), q=(0,2,0), uz konjugate oko −p,−q, uske glatke nenegativne Fourier bumpove i solenoidalne helicalne projektore. Oko k=p+q nema drugih nultih kombinacija koja bi dala isti izlaz. U rotacijskom donor paru (p,q) koeficijent r_q−r_p=1; u potpunoj trijadi (p,q,−k) znakovi (+,+,−), signed perimeter 3−√5>0 i površina nenulta, pa helicalna determinantna formula daje strogo nenultu projekciju na minus kod k. Faze se izaberu kontinuirano oko centara; dovoljno uske nenegativne konvolucije čuvaju nenultost. Dobiveno realno solenoidalno Schwartz polje i stvarni lokalni jaki NS, ne formalna trijada.

Za simetrično odabranu kompletnu trijadnu zonu s odd izlazom oko k (konjugati uključeni) sva tri vanjska moda usporediva (radijusi 1,2,√5), i četiri faktora kvartičnog izvora N_- formirani su upravo od ta dva usporediva plus paketa. Stvarni P₁′ iz tog sektora =2∫_O r|N̂_-|²>0. Pozitivnost iste F kontrakcije s fiksnom toplinskom težinom 1/μ opstaje za dovoljno uske pakete: na centrima je μ>0 konstanta i jedini doprinos je pozitivni kvadrat, te svi geometrijski/kompleksni kernels kontinuirani. Prostornom dilatacijom sve radijuse možeš staviti proizvoljno visoko, omjer θ=1/3 ostaje. Za skaliranje amplitude A, upravo taj kvartični F/μ potpis raste kao A⁴, dok postojeći νM₃ kao A². Dakle **univerzalna točkasta apsorpcija tog svježeg kvartičnog izvora samo fiksnim dijelom νM₃ pada na legalnim punim NS počecima**. Nije kontraprimjer globalnoj regularnosti: u t=0 C′ strogo negativan, a toplinski/temporalni integral može dalje kočiti ili obnavljati.

## 4. Reproducibilni gate

[audit_comparable_geometric_critical_gate.mjs](audit_comparable_geometric_critical_gate.mjs) izvršen točnim racionalnim računom: PASS za 509 nedegeneriranih lokalnih/svjetskih spektralnih regresija (od 512 formalnih, tri nultog nazivnika izostavljena prema rank testu), od kojih 99 čisto helicalnih daju rezidual točno nula. Provjerena je Schurova formula i stvarna dvopojasna affine gornja ograda. Nije izvršena nova DNS simulacija; pozitivni kvartični fixture iz §3 je analitička konstrukcija stvarnog početnog podatka.

## 5. Šta je stvarno zatvoreno, šta dalje

Dodatne definirane SAFE podklase: ograničena zajednička geometrijska cijena W_h (s neutralnošću energije i heliciteta), ili odgovarajući uniformni lokalni radijalni gate iz §2. To pokrivanje vrijedi za potpune povijesti bez novih derivata. Sama energija još nije dala uvjet za cijeli neprebrojiv skup početnih polja. §3 pokazuje zašto samo proglasiti usporedive kvartične izvore malim ili negativnim nema veze s punom fizikom. Potrebna je CJELOVITA vremenska gornja ograda stvarne regeneracije (u W/H ili originalnom C i potpisanim povratcima), ne točkasti predznak F. Usporediva četvorka izvan ovih kriterija i međusektor s velikom lokalnom kritičnom koncentracijom ostaju OTVORENI. Nema novog 3DNS runa ni vanjskog neovisnog audita. ¾D₃ netaknuto.
