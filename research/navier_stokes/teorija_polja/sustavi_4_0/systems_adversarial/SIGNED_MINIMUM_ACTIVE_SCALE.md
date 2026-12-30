# Najmanja aktivna skala: potpis početnog polja, zabranjene reakcije i kriterij nastavka

30.12.2026. **GLOBAL REGULARITY — OPEN.** R³, ν>0, bez vanjske sile, puni Leray/NS. Nastavak MOVING_PEAK_LOCAL_ENERGY_BRIDGE i NORMALIZED_RESPONSE_PREDICTION. Izvodi vrijede na stvarnom glatkom prefiksu; bez umjetnih rezervi, ¾D₃ netaknuto. Nema tvrdnje o bibliografskoj novosti.

## 1. Tri različita objekta koja ne smijemo poistovjetiti

Za nenulti u, U=||u||₂², Z=||∇u||₂², A=||Lu||₂², L=−Δ, Λ=√L, C=||Λ^(1/2)u||₂². U fiksnoj početnoj normalizaciji ℓ₀=√(U₀/Z₀), brzinska amplituda a=√U₀/ℓ₀^(3/2), f(y)=u₀(ℓ₀ y)/a, Re=aℓ₀/ν=(U₀Z₀)^(1/4)/ν. Puna evolucija v_s=−Lv+Re N(v), N=−Π[(v·∇)v], s=νt/ℓ₀². Isti Re i potpuni f daju isti bezdimenzijski razvoj dok god rješenje postoji. Nije dovoljan jedan skalar.

(1) R_M=√(ν/M), M=||ω||∞, ω=curl u, difuzijski sat vrha; nije geometrijska debljina. R_M(0)/ℓ₀=1/√(Re ||curl f||∞).
(2) ℓ_D=√(Z/A), stvarna RMS duljina gradijentnog spektra (palinstrofijska skala), ne tvrda najmanja Fourierova valna duljina.
(3) ℓ_η=1/k_η, skala na kojoj ostaje zadan udio η enstrofije. Sama prisutnost malene Fourierove komponente ne znači aktivno nelinearno punjenje. Matematički continuum nema univerzalni tvrdi cutoff; molekularna granica pripada drugom modelu.

## 2. Egzaktan lokalni potpis: zabranjena kombinacija

Na glatkom nenultom vrhu w=|ω|=M, ξ=ω/w, S=sym∇u, α=ξ·Sξ. Definiramo lokalnu geometrijsku disipacijsku skalu

    d=|∇ξ|²−Δw/w≥0,   ℓ_g=d^(−1/2) (∞ ako d=0).

Na vrhu ∇w=0, Δw≤0, pa je d=(|∇ω|²−Δw²/2)/M²≥0. Δw² ovdje znači Laplacian funkcije |ω|². Nema dijeljenja pri ω=0; nul-fluid je zaseban. Iz pune curl NS jednadžbe, bez izostavljanja viskozne komponentne promjene:

    ∂t w/M = α−νd.

Kod više istodobnih maksimuma desni izvod M je maksimum ∂t w preko stvarnih maksimalnih točaka (na glatkom prefiksu uz uniforman pad u beskonačnosti); za gotovo svaki t vrijedi ista formula za odabranu aktivnu maksimalnu granu. Ne namjestiti jedan stalni vrh. Zato

    d(log R_M)/dt=−(α−νd)/2,    M'/M²=α/M−R_M²/ℓ_g².

**Zabranjena kombinacija na aktivnom vrhu:** α≤ν/ℓ_g² uz strogo M'>0. Ako α>0, rast zahtijeva ℓ_g>√(ν/α). Ako α≤0, nulta ili pozitivna difuzijska cijena ne dopušta pozitivan izvod. To nije tvrdnja da sitna struktura sama po sebi ne može postojati; može postojati i upravo se gasiti. Niti α ima poznatu univerzalnu gornju ogradu za sve putanje.

Za zraku u₀=a f(x/ℓ), a>0, ℓ>0, α₀=(a/ℓ)α_f, d₀=ℓ^(−2)d_f. Stoga početni potpis na svim vrhovima f iznosi (a/ℓ)(α_f−d_f/Re). Prag Re=d_f/α_f vrijedi za α_f>0; inače nema početnog pozitivnog rasta na tom vrhu. Predznak f→−f mijenja α_f, ostavlja d_f i |ω| iste. Puni tlak je u evoluciji u, i sam se određuje iz u. Ni pri t=0 ne može se mijenjanjem predznaka u zaključku pretpostaviti vremenski obrat.

## 3. Egzaktni stvarni R³ kontrapar — sve skale jednake, odgovor suprotan

Uzmi prethodno auditirano polje v_G=exp(−(r²+z²)/2)(−x(1−z²),−y(1−z²),(2−r²)z), r²=x²+y². Solenoidalno, Schwartz, osnosimetrično bez swirla, curl jedino ωθ=r z(7−r²−z²)exp(−(r²+z²)/2). Oba u₀^±=±a v_G za a>0 generiraju pune jedinstvene globalno glatke NS putanje iz poznatog no-swirl rezultata, ne iz formalnog ODE modela: [Gallay–Šverák](https://www.numdam.org/item/CML_2015__7_2_67_0/).

Za s=r²+z², najveći |rz|=s/2, pa je maksimum funkcije s|7−s| exp(−s/2)/2. Dva unutarnja kandidata su s_±=(11±√65)/2. Globalan je s₋=1.46887112585..., r²=z²=s₋/2. Strogo: s₊ između 9 i 10 daje vrijednost <15 exp(−4.5)<1, dok već s=1.5 daje 4.125 exp(−.75)>1.375. U svim maksimalnim točkama isti α i d.

Na pozitivnom v_G: α_f=−a_c, a_c=(1−s₋/2)exp(−s₋/2)>0; jer je ω azimutalna, α=v_r/r. Iz |∇ξ|²=1/r² i Laplaciana w (derivacije log w pri vrhu, ∇w=0):

    d_f=6/s₋+4/(7−s₋)+4s₋/(7−s₋)²+2=7.

Algebarska provjera: nakon množenja s₋(7−s₋)² razlika d_f−7 ima brojnik (s₋²−11s₋+14)(21−5s₋)=0. Prag amplitude za rast na −v_G je a/ν>7/a_c≈54.9400987940; ℓ_g(0)=1/√7. Svi predznaci pri a=200ν strogi i bez FP: 1.4<s₋<1.5, a_c>1/12, 200 a_c>7.

Numerički evaluirane egzaktne formule (ne DNS):
| veličina | −200ν v_G | +200ν v_G |
|---|---:|---:|
| M(0)/ν | 389.79490583 | 389.79490583 |
| ℓ_g(0) | 0.3779644730 | 0.3779644730 |
| (log M)'(0)/ν | +18.4822985530 | −32.4822985530 |
| (log R_M)'(0)/ν | −9.2411492765 | +16.2411492765 |

Isti U,Z,C,A, cijeli energetski spektar, |ω|, lokalna geometrijska debljina, ν. Različit puni potpis deformacije. To je dokaz gubitka informacije u normnim opisima, nikad dokaz da samo ta jedna informacija isključuje singularnost.

## 4. Spektralni potpis: stvarno punjenje naspram prisutnosti skale

P_j=⟨Λ^j u,N(u)⟩, M_j=||Λ^(j/2)u||²; M₂=Z,M₄=A. Egzaktno

    (log ℓ_D)' = P₂/Z−P₄/A + ν(M₆/A−A/Z).

Viskozni dio je ≥0 po M₆ Z≥A². Aktivna kontrakcija skale zahtijeva da stvarna nelinearna razlika P₄/A−P₂/Z nadvlada taj difuzijski razmak. Nema automatskog predznaka nelinearnosti.

Neovisna primjena prethodno auditiranih Gaussovih momenata (JOINT_BASIN_GRAM_FEEDBACK): M₂,M₄,M₆/π^(3/2)=63/8,693/16,9009/32; P₂,P₄/[(2/3)^(3/2)π^(3/2)]=−32/27,−416/27. Za ±a v_G viskozni razmak točno 1, nelinearni koeficijent c₀=(1280/6237)(2/3)^(3/2)=.111711359477... . Zato (log ℓ_D)'(0)=ν±a c₀ (znak + za +v_G). Pri a=200ν: −21.3422718954ν za −polje, +23.3422718954ν za +polje. Oba globalna. Ista početna ℓ_D=√(2/11), različita reakcija. Čak i prag početne kontrakcije ℓ_D, a/ν>8.95164112836..., razlikuje se od praga kontrakcije R_M. Ne spajati ih kao isti objekt.

Za stabilnu aktivnu spektralnu duljinu neka μ_t(dξ)=|ξ|²|û|² dξ/Z, φ(r/k)=r²/(r²+k²), η∈(0,1). Jedinstven k_η>0 zadovoljava H=∫φ |ξ|²|û|²=ηZ. Funkcija log k strogo opada (nenulto L² polje), J=∫φ(1−φ)dμ>0. S punim Lerayevim sparivanjem P_φ=⟨Lφ(Λ/k)u,N⟩, A_φ=∫r⁴φ |û|² vrijedi

    (log k_η)' = [P_φ−ηP₂−ν(A_φ−ηA)]/(ZJ).

A_φ−ηA=Z Cov_μ(φ,r²)≥0 jer su oba rastuće funkcije istog r (dvo-radijalna kovarijanca). Znak nelinearnosti je stvarna relativna donacija u visoki rep. Ako J malen, ne procjenjuj inverz samostalno. Bez dijeljenja, za svaki fiksni k: (H−ηZ)'=2(P_φ−ηP₂−ν(A_φ−ηA)) (ovdje φ fiksiran). Ovaj potpis detektira prelazak svih frekvencijskih graničnih vrijednosti, uključujući povrate. Jensen daje k_η²≤(1−η)A/(ηZ), a za oštri enstrofijski kvantil k_η²≤A/(ηZ). Ovo nije tvrda zabrana viših k.

## 5. Čak ni fiksni U,Z,C ne daju minimalnu početnu skalu — stvarne globalne klase

Konstruiraj tri realna parna solenoidalna no-swirl Schwartz polja b_i, svaki U_i=1, disjunktni uski radijalni Fourierovi pojasevi oko i=1,2,3. Fourierov oblik: ψ(r−i)/r puta (I−khat⊗khat)e_z, s realnom glatkom parnom bump funkcijom podržanom u (−ε,ε), nakon normalizacije. Po rotacijskoj i refleksijskoj simetriji fizičko polje osnosimetrično je bez swirla; Fourierov izraz je paran i gladak na podršci udaljenoj od nule. Radijalna energetska gustoća proporcionalna je ψ²; dakle C_i=i, Z_i=i²+var(ψ²) s istom varijancom. Matrica stupaca (1,C_i,Z_i) invertibilna (Vandermonde nakon oduzimanja varijance).

Uzmi f iz druge nenulte annulus familije i f_λ=λ^(1/2) f(λx), λ dovoljno velik da podrška ne preklapa tri b_i. U_fλ=λ^-2 U_f, C_fλ=λ^-1 C_f,Z_fλ=Z_f. Za pozitivne brojeve a_i⁰ fiksiraj cilj (U*,C*,Z*)=Σ_i a_i⁰ (1,C_i,Z_i)+(0,0,Z_f). Riješi linearni sustav za a_i(λ) kako bi nadoknadio prva dva mala dodatka od f_λ. Tada a_i(λ)→a_i⁰ i pozitivni su za dovoljno velik λ. Puno stvarno polje

    u₀,λ=Σ_i sqrt(a_i(λ)) b_i + f_λ

ima točno isti U,C,Z za svaki λ; ne aproksimativno. Sve konfiguracije su globalno regularne iz no-swirl teorema. Visoka početna spektralna valna duljina reda λ^-1; M raste kao λ^(3/2)||curl f||∞ do bounded O(1) dodatka niskih polja; R_M∼λ^-3/4. Vlastiti Reynolds visokog paketa ∝λ^-1/2/ν→0. Za fiksni η<Z_f/Z* čak i enstrofijski kvantil ima k_η reda λ (za soft filter, normirana visokofrekvencijska gustoća pri k=λc zadržava kontinuiranu strogo opadajuću pozitivnu funkciju c, a niski pojasevi nestaju u tom limesu). Dakle ni fiksna značajna spektralna skala ne mora biti uniformno pozitivna kroz ovu klasu.

Puni N(u₀,λ) je neparan jer je u₀,λ paran; Leray čuva paritet. Za svaku parnu radijalnu spektralnu težinu quadratic work ⟨Au,N⟩=0 u t=0, uključujući sve fiksne enstrofijske i druge pojaseve. Dakle nijedan od njihovih nenultih fiksnih pojaseva u t=0 ne dobiva pozitivan neto nelinearni unos; točna početna energijska reakcija viskozno opada. Prisutnost sitne strukture nije rastuća kritična obnova. Ovo je familija različitih stvarnih početaka, NE jedna putanja koja u konačnom vremenu stvara λ→∞.

## 6. Što zaista ne može postojati na pozitivnom glatkom vremenu

Svako glatko solenoidalno konačnoenergetsko polje proizvoljno sitnih ali konačnih struktura može biti legalan početak. Nije svako takvo polje dosežno iz stvarne viskozne evolucije u t>0: prostorna analitičnost glatkih mild rješenja pri pozitivnom t je poznata. [Lemarié-Rieusset, Nouvelles remarques sur l'analyticité des solutions milds des équations de Navier–Stokes dans R³](https://www.numdam.org/articles/10.1016/j.crma.2004.01.015/).

Puni viskozni NS pri svakom pozitivnom regularnom t ima prostorno realno analitičku brzinu i curl. Dakle ne može imati nenulti vrtlog s točno oštrim rubom (curl identički nula na otvorenom vanjskom području, a nenulti unutra); teorem identiteta analitičkih funkcija zahtijeva curl identički nula u cijelom R³. Za solenoidalni L² u to bi dalo u=0. Posebice, bilo koji nenulti kompaktno podržani glatki solenoidalni profil može biti t=0 podatak, ali nije t>0 regularni presjek izvornog viskoznog NS. To je konkretna **nedosežna prostorna konfiguracija**, čak i ako je matematički legalna kao početak. Ovo nije tvrda molekularna skala.

Lokalno u vremenu na svakom regularnom prefiksu može se dobiti pozitivan radijus Fourierove analitičnosti σ>0. Kratak standardni mild dokaz: za s>3/2 koristimo normu ||e^{sqrt(νt)Λ}u||_{H^s}; eksponencijalna težina je submultiplikativna u Fourierovoj konvoluciji, H^s algebra, a toplinski multiplikator s jednom derivacijom između težina sqrt(νt)−sqrt(νr)≤sqrt(ν(t−r)) je ≤const/(sqrt(ν(t−r))). Kontrakcija na dovoljno kratkom intervalu od bilo kojeg H^s presjeka slijedi jer ∫_0^h (νr)^−1/2 dr=2sqrt(h/ν)→0. Svi operatori koriste puni Leray. Na kompaktnom regularnom prefiksu s t≥t0>0, H^s normu možemo omeđiti (nije apriorna buduća ograda), pa se zajednička duljina koraka i σ biraju uniformno. Na takvom prefiksu
    ∫_{|k|>K}|k|²|û|²≤e^(−2σK)||e^{σΛ}∇u||₂².
Ne postoji hard cutoff; postoji eksponencijalno prigušenje repa i zabrana konačne količine gradijentne energije na beskonačnoj frekvenciji na tom prefiksu. Održavanje pozitivne σ do T_max je otvoreno, ne dokazano lokalnom analitičnošću.

## 7. Točno koji nepotpisani član treba preduhitriti

Puna dinamika već sadrži svu informaciju, problem je gubitak u procjeni. Na stvarnim maksimalnim granama α−νd ulazi U JEDNU potpisanu povijest:
    log M(t)/M(0)=∫_0^t [α_active−νd_active] dr (ako M>0 kroz prefiks).
Ne smije se samo zamijeniti s pozitivnim rastućim ODE ili zamrznuti α. Dovoljno bi bilo dokazati uniformno gornje ograničenje cijele desne strane na konačnom maksimalnom prefiksu (tada M bounded i H¹ nastavlja iz Z'≤2M Z). Drugi stvarni kriterij: ako ∫_0^T ℓ_D^(-3)dt<∞, onda iz standardnog |P₂|≤C Z^(3/4) A^(3/4) slijedi
    (log Z)'≤2C sqrt(Z) ℓ_D^(-3/2),
čiji je integral konačan Cauchyjem i običnom energetskom ∫Z≤U₀/(2ν). Z ostaje omeđen, dovoljan jaki nastavak. Nije dokazano da se taj integral može univerzalno ograditi.

Na nenultom materijalnom presjeku A_u=∇u (ne skalarna palinstrofija), D_t=∂t+u·∇,
    D_t A_u=−A_u²−∇²p+νΔ A_u,
    D_t ξ=(I−ξ⊗ξ)(A_u ξ+νΔω/w),
    D_t α=2(D_t ξ)·S ξ+ξ·(−A_u²−∇²p+νΔA_u)ξ.
Puni tlak preko Hessiana i orijentacija zajedno određuju sljedeći odgovor. Na pokretnoj maksimalnoj grani treba dodati razliku brzine grane i materijalne brzine, a pri handoff-u zadržati drugi stvarni vrh; ne nametati glatku jedinstvenu putanju maksimuma. Dodatna geometrijska zakrivljenost d mora se pratiti zajedno. Novi lokalni energetski rub MOVING_PEAK_LOCAL_ENERGY_BRIDGE egzaktno pridružuje nužnu lokaliziranu cijenu tim stvarnim zonama. **Otvoreno:** dokazati zajedničku kumulativnu gornju ogradu potpisanog rasta pri prelasku svih zona/skala. To je konkretna meta, ne tvrdnja da je otkrivena jedinstvena zaboravljena informacija koja bi sama riješila globalni problem.

DOKAZANO: lokalni potpis i zabranjena kombinacija, pragovi na stvarnim Gaussovim poljima, fiksni U,C,Z kontra-klasa, primjer nedosežne pozitivno-vremenske prostorne konfiguracije. Bez novog DNS-a; prikazane decimale su evaluacija egzaktnih formula (strogi predznaci provjereni racionalnim marginama). Potreban neovisni audit, ne tvrditi globalnu regularnost.
