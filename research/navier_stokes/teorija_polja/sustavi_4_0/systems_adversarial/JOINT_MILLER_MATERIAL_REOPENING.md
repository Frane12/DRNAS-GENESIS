# FIZIKA FIRST: Millerova globalna geometrija, lokalna troosna dekoherencija i isti vremenski račun

Neovisni CORE + GENESIS audit korisnikovih PDF-ova **DRNAS_Miller_Obnova(1)** i **DRNAS_Troosna_dekoherencija(1)**. Isti fizički sustav, jedna povijest. Sve tri osi i križni članovi. **¾D₃ netaknuto; GLOBAL REGULARITY OPEN.** Razlikujemo dokaz na glatkim prefiksima ℝ³ od periodičnih Galerkinovih kontrola.

## 1. CORE: PDF Miller — PASS na cijelom analitičkom lancu

Oznake: K=||u||²₂/2, E=||S||²₂=||ω||²₂/2, D=||∇S||²₂, P=−4∫det S. K′=−2νE, E′=P−2νD. R=π√(3/2), c=2/(π√15). Na j-tom rekordu M_j=2^j E₀ i Ω_j={t∈[t_j,t_(j+1)]: E≥M_j}, s uključenim povratcima, vrijedi ∫Ω_j E′/E=log2. Pomični, unutar rekorda zamrznuti rezovi:
 
    ℓ_j^(5/2)=2ν a_j M_j/(c K₀^(3/2)),   L_j=M_j/[6π²ν² δ(1−δ)],  0<δ≤1/2.
    A_j=∫Ω_j (P_m−2ν(1−δ)D_m)/E dt,
    Σ_j [log2−A_j]_+/a_j ≤ 2/3.

CORE neovisno rekonstruirao konstantu niske greške iz ||S_l||∞≤√K ℓ^(5/2)/(π√10) i traceless cof norm |S|²/√6. Visoki rep: (4/√6) C₁³√(ED)√(D_h/L) s C₁³=1/(π√2) iz izvornog [Millerova rada](https://arxiv.org/abs/1909.09125). S q=D_h/D, f=D_m/D, r=D_l/D:

    −1+2√(δ(1−δ)q)=−(1−δ)f−[√((1−δ)q)−√δ]²−(1−δ)r.

Ova kvadratna cijena pripada istom viskoznom saldu, nije nova disipacija. Niski trošak podijeljen s a_j ≤−2/(3K₀^(3/2))∫Ω_j(K^(3/2))′, disjunktni Ω_j daju 2/3. Za a_j=1 čak prvi potpuni rekord traži >log2−2/3; ako ℓ≥L, uzeti ℓ=L i prazan m daje kontradikciju. Ostali a_j samo kad su rezovi ispravno uređeni.

Millerova troosna ograda: M_s,ij=⟨Λ^s(2Se_i),Λ^s(2Se_j)⟩, C=M_−1/2, B=M₁/(2D). Za nenulto ℝ³ polje B,C>0 iz Millerove izometrije normi n×ω; Schurov komplement i dualno pravilo proizvoda daju

    β²=det B λ_min(C,B)/(Rν)²,   |P|≤2νD β.

Stroga pozitivna proizvodnja nakon (1−δ)D_m traži β_m>1−δ (istodobno svi smjerovi u SPD matričnom uvjetu). CORE dodatni protivnik: parno solenoidalno Schwartzovo u ima neparni S i P=0 uz β>0; amplitudno skaliranje povećava β proizvoljno. β nije dovoljna za stvarni rast.

P′=||Sω||²₂−∫ωᵀHω−4ν∫cof S:ΔS je potvrđen (Piola, tragovske jednadžbe, ω-visk izraz ekvivalentan). CORE rekonstruirao egzaktni primjer sa str.7: P=1056, 2D=84444, tlačni dio P′=−12616704/41; C−(84444/125)B=diag(1806/125,1806/125,0). Racionalni A=−142573194228628/44881128351551, P_b=311040000/25409873, V=−4533783628675/178809276301; 9<A+P_b<10. Prijenos Gaussovom lokalizacijom brzine kao curl(χ_L W) potvrđen: M_s vodeći m₂ L³, nelinearni izvodi m₃ L³, linearni m₂ L³, tlak u P′ m₄ L³. Strogi predznaci opstaju. Tlačni dio β′ ovisi o reprezentaciji i nije samostalan fizički rad.

## 2. GENESIS: kontinuirani geometrijski odgovor Millerove osi

Neka λ=λ₁ jednostavna minimalna generalizirana vrijednost, Cn_i=λ_iBn_i, n_iᵀBn_j=δ_ij. λ′=nᵀ(C′−λB′)n. Diferenciranjem:

    λ″=nᵀ(C″−λB″−2λ′B′)n
        −2 Σ_(i>1)|n_iᵀ(C′−λB′)n|²/(λ_i−λ).

Stoga od zakrivljenosti logβ uz trenutačno fiksiranu os oduzimamo egzaktan nenegativni

    R_os=Σ_(i>1)|n_iᵀ(C′−λB′)n|²/[λ(λ_i−λ)].

Ekvivalentno R_os=Σ_(i>1) (λ_i−λ)/λ |n_iᵀ B n′|². To je korekcija **geometrijske ograde**, ne fizički trošak energije. Na višestrukosti koristimo cijeli svojstveni blok, ne dijelimo nulom. Ako je relativni jaz ≥γ kroz interval, ∫R_os≥γ/(b−a) (∫||Π^⊥_B n′||_B)^2. Bez tog jaza nema takve pozitivne ograde. Skaliranje NS čuva β i normalizirano vrijeme, R_os se ne može samostalno pretvoriti u nesumabilan kinetički trošak.

Tlačni smjer u derivaciji M_s je tr(M_s′_p)=0: za 2Ŝ_li=i(k_i û_l + k_l û_i), u_t^p=−ik p̂, kontrakcija dijagonalnih članova s k·û=0. Za svaki fiksni pojas tlačna promjena M_s je traceless anizotropna preraspodjela. Apsolutni kvadrati zasebnih sila NE zbrajaju se: n_iᵀ(C′−λB′)n sadrži advekciju, tlak i viskoznost zajedno.

Na K5 opt09 (SHA256 f8bf231fd1b631e36d802d90665af2381d60d52ba03dc5b88d4969dff90e1181), nova neovisna puna Fourier–Galerkin RK4, ν=.0001, N48 dt=.0025, dt/2; N64 dt=.0025, 45 čvorova svaki. Torus prostorni prosjeci; ℝ³ konstanta nije kriterij za njih. U N64 na .25 (svi modovi):
 
    log b′: adv −3.92841351, tlak +3.85765600, visc −.000082365.
    R-force Gram (adv, tlak, ν):
      [16.03390704, −15.38214580, +.00155295]
      [−15.38214580, 14.77474367, −.00150921]
      [+.00155295, −.00150921, +.00000017]
    Zajednički R_os=.04444677, ne 30.80865.

N48 R=.04981667, dt/2 .04981670. Radne derivacije tragova tlaka relativno ≤2.1e−13. Za pojas [5,15) pri t=0 minimalni jaz nestaje, a u zapisu R_os=0 samo kao placeholder; ne koristiti kao izmjerenu nulu ni u integralima preko te točke.

Fiksni [8,15) na N64: prva i druga procijenjena rekordna vremena .2536148,.5093669 (linearno između uzoraka). P_self integrali −.00200784,−.0089794; međupojasni X +1.1712866,+4.6801902; visc −.0016344,−.0180259. Trapezna bilanca rezidui .000116,.000333; N48/dt/2 potvrđuju znak. Uključivanje [5,8) mijenja predznak P_self. Kasni D rep .42 na .55, prostorno REFINE. To nije test nužnog asimptotskog uvjeta na ℝ³.

## 3. Materijalna troosna dekoherencija — točno razlikovanje pada i ponovnog otvaranja

Na fiksnim materijalnim oznakama s nenegativnim fiksnim težinama: w=ω(X(t),t), a=D_t w, b=D_t²w, G=⟨wwᵀ⟩/2, B_mat=G′=sym⟨waᵀ⟩, B_mat′=⟨aaᵀ+sym(wbᵀ)⟩. (B_{mat}) nije Millerov B. Kada su g_i jednostavne, G=Q diag(g_i)Qᵀ, W=QᵀQ′:

    Qᵀ B_mat Q = diag(g_i′)+[W,diag(g_i)].

Ako g_i′<0 za sve i, D=diag(−g_i′)>0, T=D^−1/2[W,diag(g)]D^−1/2. Po Sylvesterovu zakonu inercije, B_mat<0 ako i samo ako λ_max(T)<1; kosi smjer raste ako i samo ako λ_max(T)>1. Jednakost označava rub, ne pozitivan rast. Ako su g_i degenerirane, obračunati blok G i izravno B_mat, bez singularne rotacije.

Relativna stopa r=λ_max(B_mat,G), za G>0: znak je isti kao λ_max(B_mat), ali uz normalizaciju veličine. Na jednostavnoj maksimalnoj vrijednosti nᵀGn=1:

    r′=nᵀJ n,   J=B_mat′−B_mat G^−1 B_mat.

Pri višestrukosti važe jednostrani izvodi i cijeli maksimalni blok, a r je lokalno Lipschitz. Stoga za r(t₀)<0 ponovno otvaranje zahtijeva

    ∫_(t₀)^t [λ_max(J,G)]_+ ds ≥ −r(t₀).

Ako J≼0 tijekom cijelog preostalog intervala, nema povrata. To je egzaktan *uvjetni* kriterij, ne tvrdnja da fizika jamči J≼0. Za singularni G koristiti izravni B_mat i njegovu evoluciju, ne pseudoinverz preko promjene ranga.

U punoj 3DNS b=−Hω+ν[(ΔS)ω+SΔω+D_tΔω], D_tΔω=Δa−(Δu_k)∂_kω−2(∂_iu_k)∂_ikω. Tlačni dio B_mat′=−sym⟨ω⊗Hω⟩. H=H^0−qI/3, q=|S|²−|ω|²/2. To je isti Hessian cijelog fluida. Za daleki dio |nᵀB′_far n|≤2||H_far||∞√((nᵀGn)tr G) (Cauchy–Schwarz); bliska sprega ostaje otvorena. Projekcijski ostatak u Galerkinu čuvati zasebno. J uključuje i negativni kinematički član B_mat G^−1 B_mat.

## 4. CORE + GENESIS: glatki ℝ³ protivnik nepovratnom lokalnom gašenju

Pokazujemo više od numeričkog povrata. Za ν=1 prvo konstruiramo Stokes vorticity polynomial ω=(F(y,t),G_s(z,t),H_s(x,t)) sa scalar heat polinomima. Realni centri x_i=(i,i,i), i=1,2,3, t=0,1. Propisujemo w_i(0)=e_i, a_i(0)=−e_i; w_i(1)=c_i e_i, c=(1,2,3), a_i(1)=−3/c_i e_i, dodatno a_{1,2}=12. Funkcionali vrijednosti i vremenske derivacije su neovisni na polinomima: primjenom na formalni generator exp(zx) dobije se suma (α_it+νz²γ_it)exp(iz+νtz²)=0; za realni z→+∞ najveći t pa najveći indeks i pa stupanj polinoma izolira jedan član do svih nula. Stoga konačan sustav interpolacije je surjektivan.

Neovisni egzaktni SymPy račun (`reopening_exact.py`): rank 12, odabrani stupnjevi 0,1,2,3,4,5,6,7,8,10,12,14, svi tri heat rezidua 0. Za tri jednake oznake:

    t=0: G=I/6, B_mat=−I/3 (sva tri smjera gube).
    t=1: G=diag(1,4,9)/6, B_mat=−I+2(e₁e₂ᵀ+e₂e₁ᵀ).
    eig B_mat=(−3,−1,+1). Sve tri derivacije g_i′=−1, ali kosi (e₁+e₂)/√2 raste.

Prijenos na punu ℝ³ NS: solenoidalna brzina antiderivativama u=(∫G_s(z)dz,∫H_s(x)dx,∫F(y)dy) ima polynomial vector potential A (za homogeni dio u_n, A_n=−x×u_n/(n+2)). Lokaliziraj početni podatak curl(χ(x/L)A), χ smooth compact cutoff=1 blizu centara. Lokalna toplinska evolucija i derivacije konvergiraju polinomskom predlošku na kompaktima ×[0,1] zbog Gaussovih repova. Fiksiraj dovoljno veliki L, **tek onda** dovoljno mali ε. Za v_ε=u_ε/ε, mild full NS jednadžba = Stokes−ε∫heat Pdiv(v_ε⊗v_ε); visoki H^s i kontrakcija na fiksnom intervalu daju konvergenciju u C^k i materijalne oznake se pomaknu O(ε). G_ε/ε², B_ε/ε² konvergiraju strogim predznacima; mali jednako volumni materijalni ballovi umjesto diskretnih točaka također zadržavaju predznake. Jednadžbe matrica su egzaktne za Stokes model, predznaci za glatki NS. To je full tlak, viskoznost, tri osi, konačna energija.

Ista neovisnost funkcionala vrijedi za proizvoljan **konačan** niz odabranih vremena. Možemo propisati izmjenična gašenja/povrate, a početnu kinetičku energiju učiniti proizvoljno malom (odabirom ε za dani konačni niz). **FAIL** za univerzalan broj lokalnih sign-only JOJO događaja iz gornje ograde početne energije same. Nije konstrukcija jedne beskonačne povijesti, rekordnog rasta E ili singularnosti. Cilj mora biti amplitudno, prostorno i vremenski vezana obnova.

## 5. Periodička reprodukcija druge PDF: ista cijev i nove relativne karike

Neovisno puni Fourier RK4, dealiased, identično početno analitičko polje iz PDF str.6, ν=.035, 3840 oznaka cilindar r=.44, iste ulazne oznake na N40 i N48, dt=.0125. Padded >4K, izravni D_t²ω računan iz u_t,u_tt punog proyectiranog RHS-a i svih advektivnih lančanih članova:
 
    w_tt+(u_t+u·∇u)·∇w+2u·∇w_t+u_i u_j∂_ij w.

5th-order periodička interpolacija; stvarni Galerkinovy r′ u integralu, ne analitička certifikacija kontinuuma. 
- t=2.6 N48 r=−.195826, sve projekcije gube. Na 2.925 r=−.00607, ρ=λmax(T)=.99165. Na 2.95 r=+.022827, ρ=1.032230. Na 3.10 r=.12041, ρ=1.19436; g′=(−.6490,−1.0123,−3.2115). N40 na 3.10 ρ=1.19978, r=.12170, iste negativne glavne derivacije. Na 3.55 je znak r između mreža blizu nule i **REFINE**.
- Na N48 2.6→3.35 relativna stopa raste .2554018; izravni integral r′=.2548118 (trapezni ostatak .000590). Gornji pozitivni kapacitet ∫λmax(J,G)_+=2.18698, veći od zahtijevanog −r(2.6)=.195826. Na N40 rast .24457295, integral .24312407, cap 2.17414. Time je provjera identiteta PASS, univerzalno zatvaranje OPEN.
- To objašnjava zašto cijeli vrtlog gubi energiju i dekoherira, a pojedina koso usmjerena projekcija se ipak obnovi. Nije univerzalan trajni slom vrtložnosti.

## 6. ZAJEDNIČKI GLOBALNI UVJET — isto vrijeme, isti fluid, samo jedan log2

Na glatkom ℝ³ prefiksu uz bilo koju fiksnu Lagrangeovu razdiobu cijelog prostora u disjunktne oznake s konačnim **nenormaliziranim** Gram masama G_a=∫_{zone_a(t)}ωωᵀ/2, transportirano volumen-preserving tokom, E=Σ tr G_a. Ako G_a>0, r_a=λmax(G_a′,G_a), s_a=tr G_a/E, tada

    E′/E=Σ tr G_a′/E = Σ s_a r_a−Σ s_a (r_a−tr G_a′/tr G_a),
    zadnji deficit je ≥0.

Može se uzeti konačna familija i cijela preostala zona, bez prosjeka po beskonačnom volumenu. Na Ω_j odjeljak 1 definira L_j(t)=c√K ℓ_j^(5/2) (niska greška podijeljena E), net_m=(P_m−2ν(1−δ)D_m)/E. Neka

    S_j={t∈Ω_j:E′/E>L_j(t)}.

Tada ∫_{S_j}(E′/E−L_j)≥log2−∫Ω_jL_j≥log2−ε_j, Σ ε_j≤2/3 za a_j=1. Na **svakom** t∈S_j istodobno E′>0, net_m>0, β_m>1−δ i barem jedna materijalna zona ima tr G_a′>0 (time i r_a>0 kad je G_a>0). Ovo je zajednički, vremenski usklađen nužni uvjet, ne dvije odvojene donje ograde koje smijemo zbrajati. Očuvanje svih spojnica i izmjena između zona je implicitno u punom toku; nema reseta. Ako su neke zone na početku rekorda sve-smjerno kočene i kasnije doprinose, r_a(t)≤r_a(t_j)+∫_{t_j}^t[λmax(J_a,G_a)]_+; uključiti i intervale izvan Ω_j, jer povijest ne nestaje. To daje egzaktni zajednički filter, **ne** neovisnu gornju ogradu potrebne obnove.

Dodatno razdijeli srednji pojas na fiksne disjunktne radialne a,b unutar rekorda. Iz det(S_a+S_b)=det S_a+det S_b+cof S_a:S_b+cof S_b:S_a i D_m=D_a+D_b:
 
    A_m=A_a+A_b−4∫Ω_j∫(cof S_a:S_b+cof S_b:S_a)/E.
 
Ako obje vlastite neto proizvodnje ≤0, miješani rad mora dati ≥log2−ε_j. Na ekstremno razdvojenim pojasevima min|k|_b>2max|k|_a, low+low→high član ∫cof S_a:S_b=0 egzaktno; ostaje visoki par s niskim modom, ograda |−4∫cof S_b:S_a|≤(4/√6)||S_a||∞||S_b||²₂. Za susjedne pojaseve zadržati oba. Nema novog trošenja log2 ili ¾D₃.

Sljedeća prava meta: na zajedničkom S_j iz pune jednadžbe kontrolirati amplitudno težinski r_a, J_a i vlastitu/miješanu proizvodnju srednjeg pojasa kroz sve finije rekorde. Konačna sign-only ponavljanja ne daju kontradikciju. 

## 7. Izvršena zajednička K5 putanja: isti čvorovi spektralnog i materijalnog računa

Na identičnom opt09, ν=.0001, N48, N48 dt/2, N64, RK4 do t=.55. Početne tri disjunktne stratificirane materijalne zone oko izvornog marker centra (.5363711,5.5759903,.3314621): kocka stranice .8 (C), ljuska do kocke 2.4 (N), ostatak periodičke kutije (O). Fiksne prostorne **početne** volumenske težine .00206410,.05366655,.94426935, 1024/2048/4096 Sobol oznaka (7168 ukupno). Zone se transportiraju, nisu stalne prostorne ljuske. Interpolacija red 5. Puni spectral ledger iz odjeljka 2 i nova integracija čestica imaju na 23 zajednička čvora **identičnu** globalnu E do bitne preciznosti. Padded >4K. Uz direktni b=D_t²ω, izdvojeni −Hω, ν[ΔSω+SΔω+D_tΔω]; ostatak `b−pressure−visc` zadržan je, uključuje Galerkinovu projekciju i ne koristi se kao fizički rad.

| t (64³) | E/E₀ | r C | r N | r O | tr B_mat C | P_self [8,15) | X [8,15) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .250 | 1.98242 | −4.8400 | +4.5833 | +.5432 | −966.051 | .036196 | +9.7313 |
| .300 | 2.23754 | −.3814 | +4.4344 | +1.1686 | −596.367 | .071357 | +11.4882 |
| .325 | 2.37872 (approx) | +2.3533 | +4.1887 | +1.5270 | −503.218 | .050299 | +12.5975 |
| .350 | 2.53093 | +4.1391 | +4.0591 | +1.8344 | −391.325 | .005356 | +13.8996 |

N48/dt/2 imaju istu kvalitativnu sekvencu; točan trenutak ponovnog otvaranja razlikuje se (.3 već pozitivno na N48). Na N64 t=.325 u C relativni r′=+87.943: aa +448.621, tlak −63.226, visc −.026, ostatak −291.888, kinematički −5.538. Velik ostatak ⇒ **ne tvrditi potvrđen fizikalni iznos zakretanja ili uzrok tog konkretnog povrata**. Na .25 C r′=25.467 s pozitivnim tlačnim +27.873; znak tlačnog dijela promjenjiv. U istom vremenu globalni fini pojas dobiva dominantno X, ne P_self.

Potpisani materijalni log saldo, isti rekordni intervali iz §2, normalizacija s izravnim Fourier E, trapezna kvadratura:
| Mreža | Rekord | C | N | O | zbroj minus log2 |
|---|---:|---:|---:|---:|---:|
|48³|1| −.078169 | +.777580 | −.003880 | +.002384 |
|48³|2| −.014783 | +.634337 | +.079955 | +.006362 |
|64³|1| −.080263 | +.781119 | −.004716 | +.002993 |
|64³|2| −.016083 | +.696831 | +.034814 | +.022415 |

dt/2 N48 reprodukcija pojedinih integrala unutar 5×10⁻⁹. Particijska Gram zatvara se 1.21e−14 na istoj stratificiranoj kvadraturi, ali stvarna particle enstrofija razlikuje se od Fourier integrala do 2.74%; drugi log saldo **REFINE** i prostorni modalni rep velik. Ne izjednačavamo tu točnu algebarsku particiju s potvrđenom kvadraturom kontinuuma. 
**PASS:** egzaktni uvjeti i ℝ³ kontraprimjer; periodički kvalitativni prijenos rasta i repriza kosog otvaranja. **REFINE:** pojedinačni kasni tlačni i viskozni doprinosi, prostorni cutoff, kvadratura oznaka. **OPEN:** kumulativna neovisna gornja ograda na istim S_j i beskonačno preuzimanje na sve višim rekordima.

Reprodukcija: `python miller.py N dt .55 .0001 nN.json`, `python tube.py N .0125 .035 tubeN_low.json`, `python joint.py N dt .55 .0001 jointN.json` (dt/2 nazivi n48half/joint48half). Pinned opt09 iz izvornog maina, ponovno kopirati uz SHA256. Zatim `python reopening_exact.py; python summary.py; python plot.py`. Svi sirovi numerički redovi u `all_results.json.gz`; bez ponovnog računanja log2.

Repo komprimirani zapis je podijeljen u `all_results.json.gz.part00…part04` zbog prijenosa; `cat all_results.json.gz.part* > all_results.json.gz` vraća identične bajtove. U korisničkom ZIP-u već je cijela datoteka. SHA256 i Git blob provjereni. 
