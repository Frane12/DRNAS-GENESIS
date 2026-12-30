# Singularni scenarij koji prolazi skalarne identitete, ali pada na punim 3DNS

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak CERTIFIED_FULL_NS_DATA_ATLAS, GLOBAL_HIERARCHY_AND_TAIL_LIVENESS, EXHAUSTIVE_SHAPE_FACTOR. Kontratest pokazuje egzaktno zašto jedan čitav matematički singularni scenarij iz legalnog početka nije puna NS putanja, čak i kad poštuje kinetičku i enstrofijsku jednakost i prolazi najkritičniju SAT oznaku. Nema novog DNS-a; racionalni gate stvarno izvršen. Bez ¾D₃.

## 1. Precizan uvjet kompatibilnosti bilo koje predložene povijesti

Za legalni u₀∈X, neka w(t,x) bude za t<T glatko solenoidalno konačnoenergetsko polje (može biti predloženi singularni kandidat, sa w(0)=u₀). Puni Leray rezidual:
    r(t)=w_t+νLw−N(w),  N(w)=−Π((w·∇)w).
Pravi p određuje se iz w. Svaki pojedini lokalni ili globalni potpis mora se računati iz ovoga ISTOG polja i stvarnog w_t. Nije dovoljan skup skalara koji imaju dozvoljene predznake u svakom presjeku. Za glatke prefikse w je puna NS putanja iff r≡0, uz početak i div w=0. Bez aproksimacija, po jedinstvenosti na glatkom prefiksu.

Ako želimo prebrojivo kompletno logičko sito prostora-vremena, uzeti guste prebrojive familije solenoidalnih prostornih testova ψ_k (u L²_σ) i glatkih kompaktnih temporalnih testova φ_l na svakom racionalnom prefiksu [0,T']⊂[0,T). Svi
    I_{kl} = ∫ φ_l(t)⟨r(t),ψ_k⟩dt
moraju biti nula. Neovisno od označenog broja varijabli, `sum_{kl} 2^(-k-l) min(1,|I_{kl}|²)` je nenegativna potpuna rezidualna dijagnostika na fiksnom prefiksu; nula iff r=0 distribucijski (gustoćom i kontinuitetnošću). Svaki dokazani nenulti witness je fizikalni UNSAT za TU predloženu povijest. To nije algoritamska tvrdnja da možemo odlučiti svaki beskonačni realni predloženi ulaz. Ako kandidat ima nulti puni rezidual na svim glatkim prefiksima, jest stvarna puna evolucija do T i njezin nastavak ostaje pravo globalno pitanje. Nije dopušteno automatski mu pripisati nelegalan početak.

## 2. Legalni t=0 i normalizirana stvarna Gaussova forma

Uz f=−ℓ_g^(3/2) v_G(ℓ_g y)/√U_G, ℓ_g=√(U_G/Z_G)=√(2/9), uz prethodni v_G no-swirl Schwartz. Norme ||f||₂²=||∇f||₂²=1. Oznaka fiksnog normaliziranog oblika *u ovom sintetičkom kandidatu*, ne pretpostavka stvarnog fluida.

Neka A=||Lf||², P=⟨Lf,N(f)⟩, P₄=⟨L²f,N(f)⟩, M₆=||Λ³f||². Iz egzaktnih Gaussovih momenata (JOINT_BASIN_GRAM_FEEDBACK) i prethodnog peak audita:
    A=11/9, P>0, P₄/P=26/9, M₆/A−A=2/9.
Na svim stvarnim vorticity max točkama u f:
    α_f=(ℓ_g^(5/2)/√U_G) a_c, a_c=(1−s₀/2)exp(−s₀/2)>0,
    d_f=7ℓ_g²=14/9, s₀=(11−√65)/2.
P_f≈.00400407028333, α_f≈.00622746840596. Na t=0 ćemo uzeti ν fiksan, R₀=1000, ℓ₀>0 (npr. 1), a₀=ν R₀ √ℓ₀, fizičko početno polje u₀=a₀ℓ₀^(−3/2)f(x/ℓ₀). To je točno stvarni Schwartz solenoidalni početak, no-swirl, poznata globalna regularnost po [Gallay–Šverák](https://www.numdam.org/item/CML_2015__7_2_67_0/) (bez namještanja budućeg rješenja).

## 3. Sintetička singularna povijest koja POŠTUJE OBA EGZAKTNA GLOBALNA SALDA

Fiksiraj C=A+1=20/9, uvedi τ i R(τ)>0 iz točne skalarne ODE:
    R_τ=(R/2)(R P−C), R(0)=1000.
Zapiši y=1/R, y_τ=(C/2)y−P/2. Pošto R₀P>C, y(τ)=P/C+(1/R₀−P/C)exp(Cτ/2) nestaje u konačnom τ_*=(2/C)log(P/(P−C/R₀)). R→∞. Definiramo
    a(τ)=a₀ exp(−τ), ℓ(τ)=a²/(ν²R²),
    t(τ)=∫₀^τ ℓ²/ν dr,
    w(t,x)=aℓ^(−3/2) f(x/ℓ).
Ovo je sintetički test, a ne pravo rješenje koje treba dokazati. U svim t<T=t(τ_*) polje je glatko, solenoidalno, određeno potpuno prostorno i ima upravo legalni početak. Prosječna energija i enstrofija:
    U=a², Z=a²/ℓ², Q=ν⁴ R⁴,
    (log ℓ)_τ=A−1−RP, (log Z)_τ=2(RP−A).
Stoga egzaktno U_t=−2νZ. I Z_t=2(P₂(w)−νA(w)) s pravim P₂(w) potpune nelinearnosti u tom trenutnom w, jer P₂(w)/Z ·dt/dτ=RP, νA(w)/Z·dt/dτ=A. Dakle ovaj kontratest nije samo rješenje grube gornje enstrofijske nejednakosti: poštuje stvarnu enstrofijsku JEDNAKOST potpuno cijelog predloženog polja kroz vrijeme.

Kako τ↑τ_*, y(τ)∼(P/2)(τ_*−τ), ℓ∼const(τ_*−τ)², a→a_*>0. Fizičko vrijeme T konačno, T−t∼const(τ_*−τ)⁵. Z∼const(T−t)^−4/5, M∼const(T−t)^−1, Q→∞. ∫₀ᵀ Z dt konačno upravo iz U. To je matematički potpuno konstruirana singularna koncentracija, a ne hipotetska zamjena samo brojeva.

Statički SAT koji smo do sada zaključali ne eliminira ovu povijest: na svakom t, račun iz P₂(w), Q, A(w) daje G6, iz stvarne lokalne α_f,d_f daje L5 (jer Rα_f>d_f), iz stvarnih P₄,A,M₆ daje F4. R₀=1000 već izvan safe basin i nad svim potrebnim pragovima i R raste. Tako je upravo najkritičniji terminalni singleton G6/L5/F4. NIJE proof globalnosti niti singularnosti; testiramo pune dinamike.

## 4. Prvi egzaktni pad: lokalni vrh ne slijedi stvarnu stopu

Na sintetičkom polju M=a ℓ^(−5/2)M_f. Stvarna derivative kandidata:
    (log M)_τ^{candidate}=−1−(5/2)(log ℓ)_τ
                          =(5/2)RP−(5/2)A+3/2.
Iz full NS curl jednadžbe na tom ISTOM stvarnom prostornom vrhu, pošto su svi vrhovi f jednaki u potpisu:
    (log M)_τ^{NS}=R α_f−d_f.
Razlika:
    Δ_peak=R[(5/2)P−α_f]+[d_f−(5/2)A+3/2].
Zadnja uglata je točno 0 (14/9−55/18+3/2=0). Omjer (5/2)P/α_f=(640/1701)(2/3)^(3/2)/a_c, koji je >4/3. Egzaktne racionalne ograde koriste 1.4<s₀<1.5, 1/12<a_c<.15 (potonje e^.7>2 iz prva četiri Taylorova člana). Dodatne P>1/300, α_f>1/500 slijede iz četvrtih potencija i π<22/7, pa pri R₀=1000 svi početni G6/L5/F4 uvjeti strogo vrijede. Stoga
    Δ_peak > R/1500 >0
na svakom trenutku cijelog kandidata. Približno Δ_peak≈.0037827073 R; dominantni kandidatov koeficijent rasta vrha oko 1.6074 puta veći od stvarnoga. Predznak potvrđen bez tolerancije.

Taj mismatch je prostorno-točkasti kontratest PUNE jednadžbe, ne odstupanje od pojedine simulacije. Na kandidatu r=w_t+νLw−N(w), definiraj normalizirani rezidual
    `rhat(y,τ)=ℓ^(7/2)/(ν a) r(t,ℓ y)`.
Na f-vorticity maksimumu ξ·curl_y rhat/M_f=Δ_peak, jer ∇w_vorticity magnitude=0 i sve dimenzijske pretvorbe su točne. Zbog toga rhat ne može biti 0; čak
    ||rhat||_{H^5} ≥ M_f Δ_peak / C_{5,1}
za valjanu Sobolevljevu curl sup konstantu. Nije samo pad H⁵ ograničenja zbog labavosti procjene: egzaktni rezidual NEPOSTOJEĆEG rješenja ima pozitivan donji bound. Početak je legalan, lažna je njegova predložena budućnost.

## 5. Drugi pad: prava prostorna spektralna evolucija je drukčija

Za kandidata ℓ_D=√(Z/A(w))=ℓ/√A_f. Kandidatova spektralna kompresija u τ satu:
    S_D^{cand}=−(log ℓ_D)_τ=RP−A+1.
Stvarna NS spektralna brzina na istom polju:
    S_D^{NS}=R(P₄/A−P)−(M₆/A−A).
Kako je P₄/A=(26/11)P i M₆/A−A=2/9=A−1,
    S_D^{cand}−S_D^{NS}=−(4/11)RP <0.
Oba spektralna znaka su F4, ali točne stope nisu iste. Dakle statička matrica znakova i dvije globalne jednakosti ne mogu potvrditi isti fizički prostor-vremenski razvoj. Izlaz je strogo UNSAT za ovakav cjelovit singularni kandidat.

Generalni filter za bilo koji fiksni normirani oblik s A,P i promjenjivim R: M_j^{phys}=a²ℓ^(−j)M_j(f). Kandidatov normirani log moment derivat je −2−j(A−1−RP); stvaran NS derivat na istom presjeku je 2R P_j/M_j−2 M_{j+2}/M_j. Ako isti f i promjenjiv R zaista proizlaze iz pune jednadžbe kroz interval, nužno za svaki raspoloživi j:
    P_j/M_j=jP/2,       M_{j+2}/M_j=1+(j/2)(A−1).
Jer koeficijenti afine funkcije u nestalnom R moraju oba odgovarati. J=0,2 prolaze po konstrukciji, j=4 u ovome primjeru pada. Viši momenti iz istog presjeka čine novi family filter, ne tvrdnja da je i kompletan radijalni spektar sam po sebi potpuna PDE informacija (faze i tlak su važni).

## 6. Reprodukcija i logički zaključak

[audit_scalar_singular_history_mismatch.mjs](audit_scalar_singular_history_mismatch.mjs) stvarno je pokrenut, 12 egzaktnih racionalnih provjera PASS: korijenske granice, eksponencijalna donja ograda uz 0.7, donje granice P i α, oba anulirana viskozna konstantna člana, strogo nenulti spatial mismatch, sva tri početna/rastuća praga. Nema novog DNS-a i nema budućih podataka. Eulerian curl rezidual i full spektralni rad su analitički iz stvarnog polja.

DOKAZANO: ovaj idealni singularni scenarij (uključujući proizvoljne početne fizičke skalne ℓ₀) ne slijedi punu 3DNS dinamiku, čak ni u prvom derivatu na t=0. Poznati prethodni rigid shape theorem isključuje i široku opću klasu zamrznutih normaliziranih oblika. Ovdje smo jače pokazali da čak EGZAKTNE dvije skalarne bilance i potpuna postojeća singleton sign matrica mogu propustiti nelegalnu povijest. Nismo odbacili njen legalni početak.

OTVORENO: proizvoljna vremenski promjenjiva geometrija, puni fazni/tlačni odgovor, može li bilo koja legalna početna konfiguracija proizvesti stvarni singularni maksimalni prefiks. Za globalni dokaz treba izvesti `za svaki legalni u₀ i svaku predloženu singularnu w s istim u₀, barem jedna egzaktna full-NS kompatibilnost mora pasti` (ili neovisna dovoljan rigorozni nastavak). To nije izvedeno za sve putanje. Ne tvrditi da PDE singularnost nastaje samo iz greške u modelu dok opći theorem nije dokazan. ¾D₃ netaknuto.
