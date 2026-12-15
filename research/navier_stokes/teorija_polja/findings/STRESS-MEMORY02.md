# STRESS-MEMORY02 — niskofrekvencijski potpis vremenski integriranog stresa

15.12.2026. | EGZAKTNO uz navedene pretpostavke; UVJETNA primjena na EXIT; R³ OPEN. Polazni main c7000db7ec248933c7c5a6fcd495b1a5072f98d5. Izvori [STRESS-COV01](STRESS-COV01.md), [RAW08](RAW-REVISION08.md), [TAIL-RATE02](TAIL-RATE02.md), EXIT63_PENDING; kontekst Brandolese–Vigneron (2007), https://arxiv.org/abs/0706.1489. Nije tvrdnja bibliografske novosti.

## Izvod

Glatko realno solenoidalno neforsirano NS na R³, ν>0, 0≤t<T<∞, fizički integrali, unitarni Fourier, E≤E0. N(u)=−Π div(u⊗u). Za r>0, n∈S², D(t,k)=∫₀ᵗ exp(−ν(t−s)|k|²) Nhat(s,k) ds, R(s)=∫u⊗u dx, A_r(t)=∫₀ᵗ exp(−ν(t−s)r²)R(s)ds, A(t)=∫₀ᵗ R(s)ds. Za fiksni centar x0 uvedi Q_r=i(2π)^(3/2) exp(ir n·x0)D(t,rn)/r. Iz pune projekcije Π_n=I−nnᵀ:

    Q_r=∫₀ᵗ exp(−ν(t−s)r²)∫exp(−ir n·(x−x0))(n·u)Π_n u dx ds.

Za realni simetrični A, ||Π_n A n||²=nᵀA²n−(nᵀAn)²; normirani sferni prosjek je (3 tr(A²)−tr(A)²)/15=||dev A||_F²/5, dev A=A−tr(A)I/3. To je stvarni vodeći koeficijent, ne kapacitet STRESS-COV01. Iz |(n·u)Π_nu|≤|u|²/2, fazne razlike i Minkowskog:

    |q_r−||dev A_r(t)||_F/√5|≤H_r(t),
    q_r=(prosjek |Q_r|²)^(1/2),
    H_r=1/2 ∫₀ᵗ exp(−ν(t−s)r²)∫min(2,r|x−x0|)|u|² dx ds.

H_r→0 uniformno za t<T po dominiranoj konvergenciji (∫₀ᵀ∫|u|²≤2TE0); A_r→A uniformno iz 1−exp(−ν(t−s)r²)≤νTr². Zato q_r→||dev A(t)||/√5 uniformno u t<T. Plancherel i radijalna integracija daju ||L_K D||₂²=(1/(2π²))∫₀ᴷ r⁴ q_r² dr, pa

**lim_{K↓0} K^(−5)||L_K D(t)||₂²=||dev A(t)||_F²/(50π²), uniformno za t<T.**

Postoji završni A(T) kao apsolutno konvergentan integral. Integrirani devijator može biti nula čak kad svaki trenutačni nije nula. Ne zamijeniti normu integrala integralom normi kao jednakost. Nije jaka H¹ konvergencija; kontrolira samo najniže izlazne frekvencije nelinearnog Duhamelova člana.

## Eksplicitni ostatak i EXIT

Neka M_j(t)=∫₀ᵗ∫|x−x0|^j |u|² dx ds (ako konačan), B(t)=∫₀ᵗ(t−s)tr R(s)ds. Tada q_r≤||dev A||/√5+rM1/2+νr²B/2. Zadnji član slijedi iz razlike toplinskog faktora. Ako je stres paran oko ISTOG x0 za gotovo svaki s, sinus nestaje i rM1/2 zamijeniti s r²M2/4. Bez parnosti nije dopušteno. Za χ^(−1) normu ∫|k|^(−1)|û(k)|dk, C=4π(2π)^(-3/2), sferni Cauchy daje

**||L_K D||χ−1 ≤ C [K³||dev A||/(3√5)+K⁴ M1/8+νK⁵ B/10].**

U parnom slučaju K⁴M1/8 zamijeniti s K⁵M2/20. Ako dev A(t)=0, ostaje O(K⁴) uz konačni M1 ili O(K⁵) za parni stres i M2. Slobodni toplinski dio e^(νtΔ)u0 i visoki rep ostaju odvojeni; EXIT normalizaciju konvertirati prije usporedbe s 2ν. Ograda za certificirani aproksimant traži zasebno dokazanu pogrešku A,M_j i puni PDE ostatak; taj adapter nije verificiran. Nije ograda RAW08 S_K za K→∞. Izotropni R ne znači nulta sila na svim k, niti predznak rada. Dimenzije A L⁵/t, M_j L^(5+j)/t, B L⁵, Dhat L⁴/t, χ−1 L²/t, K L^−1, ν L²/t. Invarijantno na translaciju uz dosljedan x0. T³ nema kontinuirani K↓0 limit.

## Izvršene lokalne kontrole

6000 egzaktnih Fraction regresija za 3000 pozitivno semidefinitnih matrica. Tri eksplicitna puna solenoidalna R³ polinom-Gaussova polja u=P(x)e^(−|x|²/2), div P=0 i x·P=0: swirl P=(-y,x,0), izotropna ciklička P=(yz(y²−z²),zx(z²−x²),xy(x²−y²)), te njihova mješavina. Fourier cijelog kvadratnog stresa iz Hermiteovih momenata, Leray projekcija, neovisna 28³ Gauss–Hermite kvadratura na dva k po polju, 20×48 kutnih čvorova, 6 radijusa (18 dijagnostika). Max relativni defekt kvadrature 6.752285528936005e−15; sfernog identiteta 1.0741918832168737e−15; 0 prekoračenja ostatka. Mješavina bez parnosti koristi sigurnu M1≤sqrt(T M2). Nije DNS evolucija ni intervalni certifikat.

Sintetička vremenska negativna kontrola: tri uzastopne jedinične dionice ciklički rotiranih swirl stresova, integral R izotropan. Nisu NS putanja. Analitički toplinski faktor za ν=.003 i .08, 12 dijagnostika. Na r=.015625 normalizirani q_r/tr A je 7.7199247612e−8 i 2.0585885536e−6; eksponent približno 2 (D reda r³). Swirl trenutačni q_r/tr R na najmanjem r=.18256304 (limit .18257419); izotropno parno polje .00001191159 (limit 0), i dalje nenulta sila pri r>0. Normalizacije u JSON-u uklanjaju unitarni Fourierov faktor i r. Ograda konzervativna, nije univerzalni gubitak energije. Lokalni source SHA256 8ee4eb986da0efad604bd7246e478aa42bcae26493baba13ae69da71c03ea4eb, JSON 4c8d484a64e2beae1597a94f32324537404feade64865c96ac710dcdb4aba691. [Reprodukcijski kod](../evidence/STRESS-MEMORY02/check.py) registriran za neovisan CI; provjeriti stvarni run. Ne tvrditi byte-identitet lokalnog i udaljenog koda dok se git blob ne provjeri.

## Globalni audit

STRESS-COV01 CI 49426262122 SUCCESS, 27 dijagnostika, 9 arhivskih stanja; max operator 2.15464675490507e−15, max ukupni rad 2.1433756318696166e−16; max prekoračenje kapaciteta 7.217632636526283e−32 (zaokruživanje). Omjer nove/stare lattice ograde .4083968142–.4129493956; max stvarni rad/novi kapacitet .0002265266474. Artefakt 16826217046, SHA256 iz Actions metapodataka, bytes nisu ponovno hashirane. Nije nova DNS evolucija.

Pregledani 20 zadnjih runova, 182 workflow datoteke, 40 prikazanih otvorenih PR-ova, GLOBAL_SYNTHESIS 164 čvora, STATUS, issue416, RAW08, NS01/05, GAP63/RICCATI64/RAMP61, SCALE-PRODUCT55, ACTION21, TAIL-GAP/RATE, STRESS-COV01, EXIT63_PENDING. Stariji razgovori i Library pretraženi, 2.6 sinteza locirana, potpuni EXIT2.03/2.22, plan i novi potpuni certifikati nisu pribavljeni; nije ponovljena cijela recenzija oba PDF-a. FT31-J ne ponavljati, ACTION21 dokumentira 24 polja i prostornu osjetljivost F′. Native NS-SAT/MathPhy konfiguracije postoje; nisu izvršene jer nema formalne kodifikacije ove kontinuumske leme. Bez proof admissiona. Nova relacija komplementarna STRESS-COV01 i EXIT: integrirani devijator kontrolira najniže izlazne frekvencije, no visokofrekvencijska potpisana akcija i lifetime, FT31-I, H12, EXIT_R3, globalni R³ ostaju otvoreni. Sljedeća odluka: ne ponavljati niske rezove bez novog razloga, provjeriti upotrebljivost integrala u stvarnom EXIT adapteru uz verificirane repove; glavni univerzalni prioritet ostaje signed H_K/S_K na rastućim kritičnim skalama. Ovaj korak ne zatvara nijednu globalnu premisu. Lokalni PDF 6.17R: 1289 stranica, 469 knjižnih oznaka; tri nove stranice vizualno provjerene, tri uzorka prethodnika pixel-identical. Binarni prijenos nije izvršen.


## Završni CI audit
[Run 49435240298](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49435240298), job 152170339181 SUCCESS. 6000 Fraction, 18 Gaussian full-space RHS, 12 prescribed memory diagnostics, max quadrature 6.752285528936005e−15, spherical defect 6.445151299301241e−16, zero violations. Output artifact 16829574953 SHA256 from metadata, not independently rehashed. [Audit](../evidence/STRESS-MEMORY02/log_review02.json). STRESS-ANGULAR03 further improves radial cap and derives conditional low-error adapter. No new DNS or EXIT proof.
