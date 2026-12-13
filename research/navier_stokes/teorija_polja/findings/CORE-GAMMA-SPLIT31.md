# GAMMA-SPLIT31 — razdvojena L² i gradijentna kontrola, nastavak punog periodičkog NS
13.12.2026. Nastavak APOST30, isti TURN24 podatak i viskoznost ν=307194167423129/40651259904000000. Neforsirani srednje-nulti T³=[0,2π]³, normalizirani prostorni prosjeci, K=2 i V=I. Main prije upisa: b2cc6bdd527ca26bc8a712abb5cd9b83c7d4fdff. Čuva paralelne nalaze. R³ OPEN. Bez tvrdnje o bibliografskoj novosti.

## 1. Dvije diferencijalne ograde umjesto jedne
Za glatku solenoidalnu referencu p s punim rezidualom R=p_t+P_Leray[(p·∇)p]−νΔp, e=u−p, neka a=||e||₂, b=||∇e||₂, d=||Δe||₂. Neka s≥sup_x max(0,−λ_min(S_p)), H≥sup_x||∇²p||F, S_p=sym∇p. Na glatkom prefiksu vrijedi
e_t=νΔe−P_Leray[(p·∇)e+(e·∇)p+(e·∇)e]−R.
L² bilanca: transport p·∇e i samointerakcija e·∇e poništavaju se. Stoga (1/2)(a²)'≤s a²−ν b²+a||R||₂. Na srednje-nultom T³ Poincaré daje b²≥a². Gradijentna bilanca: oba linearna kvadratna rada ograničena su s b², svaki zasebno, Hessijan daje Hab. Samointerakcija ≤||e||∞ b d≤13 b^(3/2)d^(3/2) iz Fourierove ograde APOST29. Young daje ≤(ν/2)d²+(27·13⁴/(32ν³))b⁶. Budući da d²≥b², dijeljenjem dobivamo
a'≤(s−ν)a+r0,
b'≤(2s−ν/2)b+Ha+Cν⁻³ b⁵+r1,
r0=||R||₂, r1=||∇R||₂, C=27·13⁴/32.
Na nuli se koristi gornja Dini derivacija (srednja nula i b=0 impliciraju e=0). To su dovoljne a posteriori majorante, ne egzaktni zakoni zatvoreni samo u a,b. Članovi s,H su gornje Fourierove ograde iz APOST30, ne izmjereni prostorni supremumi stvarne deformacije. Nelinearni rast nije uklonjen iz gradijentne bilance.

## 2. Egzaktni prozorski bootstrap
Na koraku h s polinomskom referencom p=Σ p_i τ^i, puni rezidual R=Σ R_i τ^i (stupanj šest), računaju se odvojeno r0_i≥||R_i||₂ i r1_i≥||∇R_i||₂. Neka β=10⁻⁶ bude strop za b. Uz A=max(s−ν,0), D=max(2s−ν/2+Cν⁻³β⁴,0), f=(1−Ah/16)^(-16), g=(1−Dh/16)^(-16), za Ah,Dh<16 vrijedi
I_j=Σ_i rj_i h^(i+1)/(i+1),
J_a=f[a_n h+Σ_i r0_i h^(i+2)/((i+1)(i+2))],
a_window=f(a_n+I_0), b_window=g(b_n+I_1+H J_a).
Koristi se integral a, a ne samo h sup a. Strogo b_window<β zatvara prvi prolaz, uz početnu H¹ lokalnu egzistenciju, glatku referencu i standardni H¹ nastavak. Na obnovi se posebno dodaju norme skoka δ0 i δ1. Sve vrijednosti prema gore na racionalnu mrežu 10⁻²², bez resetiranja. U kodu se čuva cijelo racionalno stanje, vremena i dvije prenesene ograde. Checkpoint sam nije dokaz: prefiks je reproducibilan iz početnog podatka; učitavanje provjerava hash roditeljskog arhiva i podudaranje vremena i pogrešaka, ali nije nezavisna ponovna validacija svih koeficijenata spremljenog stanja. Ne mijenjati checkpoint bez punog replaya.

## 3. Koncentracija
Za K=2, B=||u||²/2, W=clip((|k|²−4)/12,0,1), q=<u,Wu>/(2B). Koristi se komplementarni nelinearni rad APOST30: C_w=I−W, J(u)=−∫(u⊗u):∇C_w u. Ako ||u||₂≤U, ||p||₂≤P, ||∇C_w p||∞,F≤g_c, D_c²=Σ|k|² C_w(k)², tada |J(u)−J(p)|≤[g_c(U+P)+D_c U²]a. Za d_B=(U+P)a/2, B(p)≥b_p i Bmin=b_p−d_B>0, vrijedi |q(u)−q(p)|≤d_B/Bmin. Viskozna razlika brojnikā q' omeđena je ν[(||∇u||+||∇p||)b+|q(u)−q(p)| ||∇u||²]. ||∇u||≤||∇p||+b. Razlika nazivnika i rezidual referentne stope dodani su kao u APOST30, sada s ||R||₂. Polinom F'_p B_p−F_p B'_p ograđen je na cijelom prozoru. U prvom prozoru zadržava se vremenski faktor a(τ)≤c_a τ,b(τ)≤c_b τ, čime se ne izgubi mali pozitivan početni intercept. Nema zamrznutog γ ili dinamičkog praga.

## 4. Izvršeni rezultati i neovisnost provjere
Prvih pet prozora h=.001, rekonstruirani APOST30 referentni polinomi. Za svaki je ponovno izvršena puna racionalna konvolucija; svih 35 normi H¹ rezidualnih koeficijenata točno se podudara s arhivom, kao i završni q, broj modova te norma skoka. To je ponovni proračun istom implementacijom konvolucije, ne neovisni numerički solver. Nova dva prozora h=.002 (prvi ponuđeni korak, bez odbijanja); puni neodrezani reziduali. Niži referentni koeficijenti se rijede po pragu 10⁻¹⁰, ali rezidual nema rez i skok ulazi u ograde. Sedam prozora jednog odabranog podatka, ne sedam neovisnih početnih uvjeta.

| kraj t | L² ograda | gradijentna ograda | H¹ ograda | donja ograda q' |
|---:|---:|---:|---:|---:|
| .001 |5.008845266e-10|2.545678922e-9|2.594487711e-9|2.978112641e-7|
| .002 |1.715986452e-9|9.007051887e-9|9.169056287e-9|.001505996125|
| .003 |2.896752202e-9|1.570518703e-8|1.597009934e-8|.003014432954|
| .004 |4.196968053e-9|2.321526739e-8|2.359159131e-8|.004522241730|
| .005 |5.568731583e-9|3.147019789e-8|3.195910084e-8|.006029643952|
| .007 |7.078777926e-9|4.199026968e-8|4.258276465e-8|.007490202409|
| .009 |8.729645945e-9|5.379650397e-8|5.450018860e-8|.010484117875|

Decimalni prikazi približni, odluke racionalne. Svih sedam prozora ima q_lower>0. Na .005 H¹ ograda smanjena ~1.77% prema APOST30, ograda q na kraju prozora 5.781558e-9 prema 3.377732e-8 (približno 5.84 puta uža); ograda razlike stopa 5.168855e-7 prema 3.015735e-6. To su ograde, ne mjerenje stvarne pogreške. Na .009 završni q referentne putanje ≈.0868961776570, pogreška q prije skoka ≤9.072344e-9, završno racionalno središte 660 modova. Puni periodički lokalni rast, ne certificirani maksimum, ne globalna regularnost. Puni H¹ rezidual svih sedam koeficijenata korišten je i pri provjeri odvojene L²/gradijentne kontrole.

## 5. Analitički most prema R³ — nije numerički izvršen
Na R³ s fizičkim Lebesgueovim normama i unitarnim Fourierom ne prenositi periodičku Poincaréovu ogradu. Za e∈H², b=||∇e||₂, d=||Δe||₂, Cauchy s težinom α|ξ|²+β|ξ|⁴ daje
||e||∞²≤(2π)^(-3) (α b²+β d²) ∫dξ/(α|ξ|²+β|ξ|⁴)
=(α b²+β d²)/(4π√(αβ)).
Odabirom α/β=d²/b² dobiva se ||e||∞≤√(bd/(2π)); nulti slučajevi trivijalni za H²(R³). Stoga ista dva energetska testa daju
a'≤s a+||R||₂,
b'≤2s b+Ha+[27/(128π²ν³)] b⁵+||∇R||₂.
Nema periodičkih negativnih linearnih članova. Ovo je analitička dovoljna a posteriori ograda za glatku, dovoljno regularnu i opadajuću solenoidalnu referencu, uz lokalno H¹ rješenje i puni rezidual. Dimenzije uz fizičke norme: a L^(5/2)/T, b L^(3/2)/T, s 1/T, H 1/(LT), pa su obje jednadžbe konzistentne. Ne tvrdi se da postoje reference s globalno dovoljnim rezidualom za svaki podatak. Nije evaluiran nikakav R³ podatak, R³ prag koncentracije, niti kontrola γ na R³. Za nenultu B=F_K/2 ili drugi spektralni donor treba ponovno izvesti funkcional q', ne preuzimati periodički K=2,V=I komplement.

## 6. Reprodukcija i kontrolna točka
Iz evidence/CORE-GAMMA-SPLIT31: python split31.py --archive /put/apost30_results.json --steps 7. Koristi sibling APOST30, CONT28, FULL27, PROP25, INTERVAL23 i TURN24 candidate.json. Standardna biblioteka, bez DNS. Arhiv APOST30 SHA256 0b967d4e60e566f227e812b763a6005cb833daddf453babdce13153a97b010d7. Skripta blob 504da27c6ae654e33cad72ae15644b7705083151, SHA256 50ab42b4d9233e2e1e838224eac82c60ac2eb65623044f2b76b79aa2ae0134a7. Izlaz split31_results.json SHA256 9670ea44f251a16f22527771b2ddc87c49e4e60986294443eec5dea618d159b5; checkpoint split31_results_checkpoint.json SHA256 c705e8e2e9c1ace48079f7fb439ccecd44857020e8e18659966fca50fab11e2d. Lokalni paket sadrži cijele rezultate i restart; ne tvrdi se da su binarni paket i sirovi JSON učitani u repozitorij. Nastavak --restart --steps N uz neizmijenjeni izlaz i checkpoint; za nezavisnu provjeru prefiksa pokrenuti od nule. No native Core, nova DNS, PDF izmjena ili vanjska stručna recenzija. Sljedeće: ograditi q'' (H¹ sam po sebi ne kontrolira sve članove druge derivacije), prije prvog obrata koristiti zasebnu H²/H³ ili integralnu vremensku ogradu, te ispitati R³ referencu s provjerenim punim rezidualom. R³ OPEN.
