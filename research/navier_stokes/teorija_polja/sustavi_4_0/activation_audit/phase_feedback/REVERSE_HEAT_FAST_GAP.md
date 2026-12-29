# DRNAS 4.1.1 • Obrnuta toplina i uniformni akcijski jaz brzih etapa

**Egzaktni analitički argument na R³; uniforman jaz za fiksnu ogradu rekordnog sata K. Spore etape i globalna regularnost OTVORENE.** Ne koristi 3/4 D3, ne traži konačan ukupni budžet akcije.

Polazište: [HEAT_MINIMUM_PHYSICAL_GAP](HEAT_MINIMUM_PHYSICAL_GAP.md) na d2bc480f8af559a47a22531d9c523fc628b30598. Puni neforsirani 3DNS, L=-Δ, N=-P((u·∇)u), Z=||∇u||² (puna enstrofija), A_j=∫_{I_j}||N||²dt. Potpuna etapa I_j=[t_j,t_{j+1}] počinje prvim dosegom Z_j=2^jZ_0, završava prvim dosegom 2Z_j, pa Z<=2Z_j kroz etapu. Svi padovi uključeni.

## 1. Točno koji rezidual treba nestati da bi se cijena približila 2

Iz prethodnog identiteta,

    A_j/(ν Z_j) - 2 = ∫_{I_j}||u_t-νLu||²dt/(ν Z_j).

Skala k_j=Z_j/ν², u(x,t)=ν k_j v(k_j x,σ), σ=ν k_j²(t-t_j) daje jednadžbu s viskoznošću 1, z=||∇v||²<=2, z(0)=1, z(h_j)=2. Desna strana gornje jednakosti je egzaktno

    e_j := ∫_0^{h_j} ||v_σ-Lv||² dσ.

Nije riječ o zasebnoj sili: v_σ-Lv=N(v)-2Lv na stvarnoj putanji. Ako inf A_j/(νZ_j)=2 na nekoj klasi etapa, tada postoji niz GLATKIH stvarnih NS etapa s e_j→0. Promatrati taj isti potpuni rezidual, ne samo njegovu projekciju na brzinu.

## 2. Lema: stvarni NS i obrnuta toplina ne mogu istodobno vrijediti na otvorenom vremenskom intervalu

**Tvrdnja.** Neka v bude solenoidalno glatko polje na R³ s lokalno uniformnom homogenom H¹ normom i v∈L⁶. Ako na otvorenom vremenskom intervalu istodobno vrijedi

    v_s = Lv,
    v_s + Lv = -P div(v⊗v),

onda v=0. Nije potrebna konačna niti uniformno ograničena L² norma.

**Dokaz.** Smjerom od kasnijeg presjeka prema ranijem prva jednadžba je obična toplina. Uzmi unutarnji presjek s_0 koji ima pozitivan toplinski razmak do nekog kasnijeg presjeka. Označi f=v(s_0). Duhamelova jedinstvenost topline u homogenom H¹ daje v(s_0-r)=e^{-rL}f za 0<=r<ε unutar intervala. Zbog pozitivnog toplinskog razmaka, f̂ i |ξ|f̂ pripadaju L¹: Cauchy–Schwarz uz |ξ|f̂_later∈L² i integrabilnost |ξ|^{-2} e^{-2a|ξ|²} u tri dimenzije. Fiksiramo uobičajenu unitarnu Fourierovu normalizaciju, s konstantom c_F u konvoluciji.

Druga jednadžba tada postaje, za gotovo svaki k≠0,

    ∫ exp(-r(|p|²+|k-p|²)) dμ_k(p)
       = 2|k|² f̂(k) exp(-r|k|²),

gdje je konačna kompleksna vektorska mjera

    dμ_k(p) = -i c_F P_k[(f̂(p)·(k-p)) f̂(k-p)] dp.

Konačnost za gotovo svaki k slijedi iz L¹ konvolucije. Uzme se zajednički skup punog mjerenja za racionalne r iz (0,ε), a zatim kontinuitet daje jednakost za sve r u tom intervalu. Gurnimo μ_k funkcijom a(p)=|p|²+|k-p|² na [0,∞) u mjeru m_k. Svaka razinska ploha a=α je sfera, točka ili prazna, dakle Lebesgueove mjere nula. Apsolutna neprekidnost μ_k po p pokazuje da m_k NEMA ATOMA. Ne pretpostavlja se predznak μ_k; koristi se konačna kompleksna mjera.

Lijeva i desna strana su Laplaceove transformacije konačnih mjera, analitičke za Re r>0. Jednakost na otvorenom realnom intervalu daje jednakost za sve r>0. Jedinstvenost Laplaceove transformacije (po komponentama; npr. preslikavanje x=e^{-a} na [0,1], jednakost svih pozitivnih cjelobrojnih momenata i nultog momenta po r↓0, gustoća polinoma) daje

    m_k = 2|k|² f̂(k) δ_{|k|²}.

Budući da lijeva strana nema atoma, nužno f̂(k)=0 za gotovo svaki k≠0. Eventualna distribucija podržana u k=0 isključena je uvjetom f∈L⁶. Dakle f=0, pa iz toplinske reprezentacije i injektivnosti topline v=0 kroz interval. QED.

Važno: ovo je strogo prostor-vremenski argument. Ne tvrdi se da iz jednog presjeka N=2Lv u klasi samo homogenog H¹ nužno slijedi v=0. Na diskretnoj periodičkoj rešetki razinske plohe mogu nositi atome; gornji dokaz nije izravno periodička tvrdnja. Na R³ se koriste potpune konvolucije, bez odsijecanja donora ili fazne dekorelacije.

## 3. Uniforman dodatak na svim rekordima s fiksnom ogradom sata

Neka je ℓ=log(M/Z₀), dτ=ν^{-3} Z²dt i R skup rastućih rekordnih kontakata. Koristimo postojeći [CLOCK_GAP](https://github.com/Frane12/DRNAS-GENESIS/blob/90d76e93ee5aff5157df37a09203cc1d8d634a51/research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/CLOCK_GAP.md):

    B_j = ∫_{I_j∩R} dτ,
    dℓ = 2 d dτ na R, d=(P(v)-||Lv||²)/z³ <= D_H.

**Teorem (uvjet sektora, konstanta kvalitativna):** Za svaki fiksni konačni K>0 postoji η(K)>0 tako da na svakoj dovršenoj rekordnoj etapi s B_j<=K vrijedi

    A_j >= (2+η(K)) ν Z_j.

Ako sektor nema etapa, tvrdnja je prazna. Ne tvrdi se brojčana vrijednost η(K).

**Dokaz kontradikcijom.** Pretpostavimo niz takvih punih etapa (čak i iz različitih NS rješenja) s e_j→0 iz §1. U svaki presjek ugradimo istu normalizaciju z<=2. U srednjoj polovici rekordnih log-razina [j log2+log2/4, j log2+3log2/4] vrijedi ∫ d dτ=log2/4. Zato postoji rastući kontakt σ_j s d>=log2/(8K)=δ>0. Na njemu je z∈[2^(1/4),2^(3/4)], P(v)>=δ. Iz z'<=2D_H z³<=16D_H slijedi da σ_j ima pozitivnu univerzalnu udaljenost od oba kraja etape (koristimo neto razliku z od rubova, bez pretpostavke monotonosti). Izaberemo fiksnu kraću okolinu [σ_j-a,σ_j+a] i dodatni fiksni prostor u prošlost.

Uniformna z<=2 omogućuje restart i uniformno prostorno zaglađivanje na toj okolini, uključujući ||v||∞ i sve ||∇^m v||₂, m>=1. Točno potrebne homogene procjene, bez L² ograde, dobivaju se prema [RENEWAL §2](https://github.com/Frane12/DRNAS-GENESIS/blob/90d76e93ee5aff5157df37a09203cc1d8d634a51/research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/RENEWAL.md) i [uniformnom analitičkom radijusu](https://github.com/Frane12/DRNAS-GENESIS/blob/90d76e93ee5aff5157df37a09203cc1d8d634a51/research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/record_price/README.md#uniform-analytic-radius-in-record-units). Ukratko, lokalni blagi integral za normu |||ξ|exp(sqrt(r)min(|ξ|,n))v̂||₂ ima nelinearni kernel C(r-s)^(-3/4). Sa z<=2 početna norma je fiksno omeđena, pa prvi-hit bootstrap na dovoljno kratkom r daje uniformnu analitičku normu. Restart prije svakog presjeka unutar odabrane okoline. Sama NS jednadžba daje uniformne vremenske derivacije u lokalnim Soboljevim normama; P je ograničen na L² i H^m.

Neka W=(v·∇)v. Na središnjem presjeku P(v)>=δ daje ||W||₂>=δ/||Lv||₂, stoga uniformno pozitivnu donju ogradu ||W||₂. Istodobno ||W||_{3/2}<=||v||₆||∇v||₂<=C. Zato ||W||₂²<=||W||∞^(1/2)||W||_{3/2}^(3/2) prisiljava točku s |W|>=c(K)>0. Translacijom je stavimo u ishodište, a vrijeme σ_j u nulu.

Iz uniformnog zaglađivanja i lokalne kompaktosti izvučemo podniz koji lokalno konvergira u v i prostornim derivacijama na kraćoj fiksnoj otvorenoj okolini nule. Limit v_* ima ∇v_*∈L² i v_*∈L⁶ po slaboj kompaktnosti/Fatou, te (v_*·∇)v_* nije nula u središtu. Puni nelinearni član prolazi u distribucijskom smislu: W_j je uniformno omeđen u L² i lokalno konvergira, stoga slabo konvergira u L² na konačnoj vremenskoj okolini; Lerayova projekcija je ograničena na L². Linearni članovi također prolaze. Time v_* zadovoljava puni NS, a e_j→0 istodobno daje ∂_s v_*=Lv_* u distribucijama. Uz uniformnu glatkoću limit zadovoljava §2, pa mora biti nula. Kontradikcija s nenultim W_* u središtu.

Zaključuje se strogo pozitivan infimum e_j na klasi B_j<=K, neovisno o početnim podacima, j, ν i dosegnutoj enstrofiji (uz fiksnu normalizaciju). QED.

## 4. Što još nije dokazano

Za sve etape imamo e_j>=0 i pojedinačno strogi jaz kad je ΔZ>0. Ovdje dobivamo uniformni η(K) tek za ograničeni B_j; ne smijemo fiksirati K za sve rekorde. Točan komplement: ako postoji niz stvarnih rekordnih etapa s A_j/(νZ_j)→2, njihov B_j nužno teži beskonačnosti. Takav niz nije konstruiran kao stvarni NS; nije ni isključen ovim argumentom.

Na proizvoljnom konačnom prefiksu s J uzastopnih dovršenih rekorda,

    Σ_{j<J} A_j/(ν Z_j) >= 2J + η(K) N_K(t_J).

Isti A_j, bez dvostrukog računanja, N_K broj etapa s B_j<=K. Ni ova jača donja ograda ne daje sama po sebi gornju ogradu istog zbroja; obična energija kontrolira ν∫Z, ne A_j. Analogno se smije koristiti težina 1/(1+j), ali divergencija po sebi nije kontradikcija.

Ovo je analitički korak; neovisni audit limskog argumenta i Laplaceove mjere poželjan prije vanjske objave zaključka. Nikakva nova simulacija ili empirijska potvrda η(K) nije izvedena. Globalna regularnost ostaje OTVORENA.
