# Prirodni rekordi: egzaktna nužnost regeneracije punog troosnog tenzora

2027-01-01. Nastavak 8a67052ffb4e5f448b00faaca25dc3c1249462af / 5f9853653da811f7cbc6900634950562a7d46046 / e24306ceda1a6758fc180da4a56d5dce92678a8d. **GLOBAL REGULARITY OPEN. ¾D₃ netaknuto.** Novi rezultat zatvara dotad nedokazanu NUŽNOST: svaki stvarni kasni rekord zahtijeva koncentriranu pohranu aktivnog pozitivnog rastezanja; promjena skale tu pohranu snažno kontrahira i prisiljava stvarni pozitivni kumulativni odziv. Ovo nije gornja ograda koja isključuje slom. Dajemo egzaktne potrebne serije, uključujući neograničenu granu.

## 1. Puna evolucija i stvarni, ne konstruirani recordi

Neka u glatko rješava neforsirani 3D inkompresibilni Navier–Stokes na R³, ν>0, s klasičnim energetskim identitetom i glatkim konačnim prefiksima. A=∇u, S=sym A, ω=curl u, m=|ω|², P=ω·Sω, q=tr(A²), H=∇²p, −Δp=q. Puni D_t A=−A²−H+νΔA. E=||u||²₂/2, Z=||A||²₂/2, D=||∇A||²₂=||Δu||²₂,
E'=−2νZ, Z'=∫P−νD. Tlak ovdje nije uklonjen iz dinamike: puna jednadžba određuje A, a njegova globalna enstrofijska kontrakcija egzaktno je bez izravnog tlačnog izvora. Nema reduciranja na dvije osi.

Za hipotetski konačni slom H¹ enstrofija mora biti neograničena; inače standardna lokalna H¹ egzistencija nastavljuje rješenje. R_j=2^jZ0, t_j prvi doseg R_j, t_{j+1} prvi doseg 2R_j, I_j=[t_j,t_{j+1}]. Svi povrati unutra, Z≤2R_j na cijelom prefiksu do t_{j+1}. X_j=(R_j/ν³)∫_{I_j}Z. Energetski račun Σ X_j/R_j≤E0/(2ν⁴). Posljednji prolaz J_j=[s_j,t_{j+1}], s_j posljednji t≤t_{j+1} s Z=R_j (s_j≥t_j): Z≥R_j na J_j, log Z(t_{j+1})−log Z(s_j)=log2 i (R_j²/ν³)|J_j|≤X_j. Ne brišu se povrati pri kumulativnom računu; J_j služi samo za izvedbu nužnog rasta. ℓ_j=ν²/(2R_j), λ_j=ν/ℓ_j²=(2R_j)²/ν³.

## 2. Uniformna gornja ograda gradijenta na svakom stvarnom kasnom prefiksu

Dokaži ||A(t)||∞≤K λ_j za svaki t∈I_j dovoljno kasno, s univerzalnim K≥1, neovisnim o X_j, povratima i broju rekorda. Ovo koristi obično lokalno toplinsko zaglađivanje, ne rezervu D₃.

Parabolična promjena mjerila v(y,τ)=(ℓ_j/ν)u(ℓ_j y,t_*+ℓ_j²τ/ν) daje ν'=1 i ||∇v||²₂=(2ℓ_j/ν²)Z≤2 prije prvog dosega 2R_j. Iz Soboljeva ||v||₆≤C√2. Na kratkom fiksnom τ∈[0,h] koristimo punu mild jednadžbu s Lerayem Π:
v(τ)=e^{τΔ}v(0)−∫_0^τ e^{(τ−s)Δ}Π div(v⊗v)(s)ds.
Za m≥1, L¹ norma kernela D^m e^{tΔ}Π ≤ C_m t^(−m/2): Π toplinski kernel je I G_t plus drugi izvodi ∫_t^∞G_s ds (znak nije bitan za normu); integral ||D^{m+2}G_s||₁ je konačan za m≥1. Tako ne tvrdimo L∞ omeđenost samog Leraya.

X= sup_{0<s≤h}(||v(s)||₆+s^(1/4)||v(s)||∞).
L⁶ bilinearni član ≤C∫(τ−s)^−1/2 ||v||₆||v||∞ ds≤C h^(1/4)X². L∞ član, nakon množenja τ^(1/4), ≤C τ^(1/4)∫(τ−s)^−1/2 s^-1/2 X² ds≤C h^(1/4)X². Linearno ≤C||v(0)||₆, pa bootstrap na glatkom prefiksu za univerzalno mali h daje X≤C. 
Y=sup_{0<s≤h}s^(3/4)||∇v(s)||∞. Linearno ≤C||v(0)||₆. U gradijentu mild člana podijeli rani s∈[0,τ/2] (dva izvoda kernela, ||v⊗v||∞≤s^-1/2 X²) i kasni s∈[τ/2,τ] (jedan izvod kernela, Π(v·∇v), ||v||∞||∇v||∞≤s^-1 XY). Nakon množenja τ^(3/4) ukupno ≤C h^(1/4)(X²+XY). Smanji h tako da C h^(1/4)X≤1/2; Y≤C. Sve su to konvergentni integrali i bootstrap za već glatko rješenje. 
Za stvarni t∈I_j uzmi t_*=t−hℓ_j²/ν; za dovoljno kasne j ovaj je nenegativan, jer t_j raste do T*>0. Svi prethodni Z≤2R_j, pa prethodni uniformni dokaz vrijedi i na t=t_{j+1}. Vraćanje mjere: ||A(t)||∞≤C λ_j. To ne ograničava λ_j kada R_j→∞; nije globalna regularnost. Bitno: nema pretpostavke sup X_j<∞.

## 3. Nužna koncentracija stvarnog pozitivnog rastezanja, ne samo velike vrtložnosti

Definiraj r=|A|_F i θ=P_+/r³ za r>0, θ=0 u nuli; 0≤θ≤2. Dopušteno je da θ ili P mijenjaju znak/da nestaju; uzimamo samo stvarni pozitivni izvor. Za fiksni ℓ=ℓ_j,
a_j(t)=sup_x ∫_{B_ℓ(x)} θ² r², η_j(t)=a_j/R_j.
Pokrij R³ disjunktnim malim kockama Q side ℓ/4; glatke uvećane kocke Q* unutar kugli polumjera ℓ i s uniformno omeđenim brojem preklopa. Postavi a_Q=∫_{Q*}r², d_Q=∫_{Q*} |∇A|² + ℓ^-2 r². Lokalni Gagliardo–Nirenberg s cutoffom daje
||A||²_{L⁴(Q)} ≤ C a_Q^(1/4) d_Q^(3/4).
Iz Cauchy–Schwarz:
∫_Q P_+ =∫_Q(θr) r² ≤√a_j ||A||²_{L⁴(Q)}.
Hölder pri sumiranju kocaka:
∫ P_+ ≤ C√a_j Z^(1/4)(D+ℓ^-2 Z)^(3/4).
Young s KOEFICIJENTOM ν/4 i (x+y)^(3/4)≤x^(3/4)+y^(3/4):
Z'+(3ν/4)D ≤ C [ν^-3 a_j²+ℓ^-3/2 √a_j] Z
≤ C (R_j²/ν³)(η_j²+√η_j) Z.                                (A)
Zadržane najmanje tri četvrtine u istom enstrofijskom računu; nikakvo trošenje ¾D₃. Nijedna os izdvojena. 
Na J_j integriraj log Z:
log2 ≤ C (R_j²/ν³)∫_{J_j}(η_j(t)²+√η_j(t))dt ≤ C X_j sup_{J_j}(η_j²+√η_j).       (B)
0≤η_j≤16 jer θ≤2 i ||A||²₂≤4R_j. Stoga sup η_j≥c X_j^−2. Ovo je nužnost u SVIM granama. U A, sup X_j<∞, svaki kasni rekord zahtijeva stvarni aktivni koncentracijski udio reda pozitivne konstante. Samo veliki A bez pozitivnog P ne plaća udvostručenje. Nismo pretpostavili da naš tenzor mora stvarati singularni kandidat: to izvodimo u §4–5.

## 4. Most od pozitivnog rastezanja do istog punog troosnog tenzora

𝓕=P sym(ω⊗Sω)+(2/9)q² ω⊗ω, tr𝓕=P²+(2/9)m q²≥0. 
Koristimo λ'_j=K λ_j (K iz §2, dovoljna fiksna konstanta), Φ_j=𝓕/(r²+λ'_j²)^3, f_j=trΦ_j≥0. Normiranje je samo dijagnostika, NE fizička energija ili promjena NS. ℓ_j ostaje prirodni prostorni polumjer; λ'_j ℓ_j²=Kν, λ'_j² ℓ_j³=2K²R_j. Na cijelom kasnom I_j imamo r≤λ'_j.
Neka χ gladak nenegativan radijalno nerastući, χ=1 na B1, supp B2. Definiramo:
b_j(t,x)=ℓ_j^−3∫χ((y−x)/ℓ_j) f_j(t,y)dy,
μ_j(t)=sup_x b_j(t,x), S_j=sup_{I_j}μ_j.
0≤μ_j≤C_χ univerzalno (polinom stupnja šest normaliziran nazivnikom, θ i q/r² omeđeni).
Za x=r/λ'_j∈[0,1] imamo f_j≥θ² x^6/8, pa θ² x²≤ C f_j^(1/3) (θ≤2). Hölder u B_ℓ:
a_j(t)≤C λ'_j² ℓ_j³ μ_j(t)^(1/3)=C K² R_j μ_j(t)^(1/3).
Iz (B) i uniformne gornje ograde μ_j slijedi
log2 ≤ C (R_j²/ν³)∫_{J_j} μ_j(t)^(1/6)dt ≤ C X_j S_j^(1/6),
dakle **S_j≥c X_j^−6**.                                    (C)
Dodatno vrijeme pozitivne pohrane: na J_j odvoji skup gdje μ_j^(1/6)≥(log2)/(2CX_j). Komplement plaća najviše pola log2, pa zbog univerzalne gornje ograde μ_j taj skup ima duljinu ≥cν³/R_j². Nije samo izolirana točka.
U A ovo je dokaz nužne aktivne troosne pohrane na stvarnoj koncentriranoj prirodnoj jezgri kroz stvarni prirodni vremenski prozor, bez pretpostavke o budućoj geometriji.

## 5. Egzaktno kontrahiranje normalizacije na svakom rekordu, neovisno o migraciji jezgre

Na stvarnom prijelazu t_{j+1} λ'_{j+1}=4λ'_j, ℓ_{j+1}=ℓ_j/2 i r≤λ'_j. Isti A (ne resetira se u):
f_{j+1}/f_j = [(r²+λ'_j²)/(r²+16λ'_j²)]³ ≤ (2/17)³ (interpretirano kao f_{j+1}≤... f_j i pri nulama).
Budući da χ neraste s radijusom, mala kugla je sadržana u većoj s istim centrom. Uz sup po svim x:
μ_{j+1}(t_{j+1}) ≤ 8(2/17)³ μ_j(t_{j+1}) = Q μ_j(t_{j+1}), Q=64/4913 < 1/64.        (D)
Znači u toj točno definiranoj dijagnostici lokalna normalizirana pohrana na svakoj novoj skali zadrži najviše 1.303%, čak i ako se centar preseli. Nije nestala fizička energija: riječ je o promjeni iste opservable i prostora promatranja. Ne tvrdimo da se fizička proizvodnja mora odvijati na istim česticama.

## 6. Nužnost pozitivne lokalne regeneracije (svaka grana)

Na I_j biramo centar x(t) koji prati lokalnu srednju brzinu mean_{B2ℓ_j(x)}u. Za svaku krajnju točku x i t moguće je riješiti ovu glatku ODE unatrag po konačnom prefiksu; tako se ne ograničavaju centri supremuma. M_j^loc=ℓ_j^-3∫χ Φ_j. Egzaktno:
d M_j^loc/dt=ℓ_j^-3[∫χ ℛ_j+∫Φ_j (u−x')·∇χ+ν∫Φ_j Δχ],
ℛ_j=(D_t−νΔ)Φ_j=DΦ_j[−A²−H]−νΣ_i D²Φ_j[∂_iA,∂_iA].
Zadržani puni tlak, sve tri difuzijske osi te rubni transport. Definiramo V_j=sup_{svim takvim centrima}∫_{I_j}(d b_j(t,x(t))/dt)_+dt. To je pozitivna stvarna lokalna promjena opservable uključujući dotok i difuzijski rub; ne poistovjećuje se s izoliranom lokalnom proizvodnjom. V_j≤√3 sup∫||dM_j^loc/dt||_F.
Označi B_j=μ_j(t_j). Za bilo koje t∈I_j i bilo koji receiver centar, slijedi μ_j(t)≤B_j+V_j (riješi drift unatrag, pa integriraj samo pozitivne promjene). Iz (D):
B_{j+1}≤Q(B_j+V_j), S_j≤B_j+V_j.
Za svaki kasni početni indeks k i N≥k,
Σ_{j=k}^N V_j ≥ (1−Q) Σ_{j=k}^N S_j−B_k ≥ c(1−Q)Σ_{j=k}^N X_j^−6−B_k.          (E)
Dokaz sumiranjem B_{j+1}≤Q B_j+Q V_j, ili geometrijskim konvolucijama. Ovo je donja ograda stvarnog kumulativnog pozitivnog odziva, sa svim povratima i promjenama centara. Zatvara nedokazanu NUŽNOST iz 8a67052, ne daje još gornju ogradu.
- Svaki hipotetski slom grane A (sup X<∞) mora imati linearnu divergenciju Σ V_j, čak i bez zahtjeva da svi centri budu iste materijalne čestice.
- Jednako vrijedi divergencija za svaku granu B s Σ X_j^−6=∞ (npr. X_j=O((1+j)^p), p≤1/6). Ako se dokaže ΣV_j<∞, sve te grane bile bi isključene.
- Ako X_j raste dovoljno brzo, ΣX_j^−6 može biti konačna. Npr. X_j=2^(j/2) zadovoljava i energetsku seriju (uz konačnu odgovarajuću početnu energetsku konstantu) ΣX_j/R_j. To je ALGE­BARSKI dopušten niz, ne stvaran NS singularni svjedok.

## 7. Još jača nužnost stvarne pozitivne reakcije na cijelom polju (bez prijenosa kao objašnjenja)

Definiraj F_j(t)=sup_x f_j(t,x). Iz §4 i točkaste ograde r≤λ'_j, P_+/r²=θr≤ Cλ'_j f_j^(1/6) (θ bounded), pa ∫P_+≤Cλ'_j Z F_j(t)^(1/6). Time istim log2 argumentom sup_{I_j}F_j≥c X_j^−6, bez dodatnog troška disipacije. 
Trag lančane PDE (D_t−νΔ)f_j=tr ℛ_j. Maksimum princip na glatkom prefiksu daje F_j(t)≤F_j(t_j)+W_j, W_j=∫_{I_j}sup_x (tr ℛ_j)_+dt. Za R³ se standardni maksimum princip primjenjuje na bounded f_j, glatki bounded drift na konačnom prefiksu, uz barijeru/limit prostornog cutoffa. Na istom stvarnom skoku F_{j+1}(t_{j+1})≤Q0 F_j(t_{j+1}), Q0=(2/17)³.
Stoga analog (E): Σ W_j ≥ c(1−Q0)Σ X_j^−6−F_k(t_k). Čak i kad se vrh seli, pasivni transport i difuzija opservable ne mogu sami povećati njezin globalni supremum; potrebna je stvarna pozitivna reakcija iz punog gradijentnog NS (uključujući nelinearnu viskoznu korekciju Φ, ne nezavisni fizički izvor). Ovo NE znači da je pojedinačno tlak, geometrija ili viskoznost pozitivan.
Prethodni (8) plaća nisku geometriju i niski IZLAZ punog tlaka u L∞; 5f98536 plaća udaljeni visoko–visoki tlak u L∞. Možemo ih oduzeti iz W_j gornjim trokutastim procjenama: ako Σ W_j divergira, preostala zajednička pozitivna reakcija mora divergirati. Miješani tlačni ULAZ bio je plaćen na prirodnim tijelima, NE u L∞; kod ovoga globalnog maksimuma ne smije se neopravdano izbrisati. 
Na lokalu primjenjujemo (E) na punu stvarnu promjenu, prethodni CORE zatvara miješani tlak u lokalnoj sredini, ali preostali visok–visok, viskozni odziv i stvarni rubni transport mogu još regenerirati. Nema dvostrukog korištenja iste energije.

## 8. Univerzalna pregrada i precizni preostali zadatak

Neka U_j=Q^(j−k)B_k+Σ_{i=k}^j Q^(j−i)V_i. Iz rekurzije S_j≤U_j. (C) daje X_j≥c U_j^−1/6. Energetska serija zato prisiljava
Σ_{j≥k} 1/(R_j U_j^(1/6)) <∞, te R_j^6 U_j→∞.              (F)
To vrijedi u svim granama, uključujući vrlo nejednolike i duge povrate. Ako U_j=0, (C) je već kontradikcija. Budući da Q<2^−6, npr. dokaz V_j=O(R_j^−6) bi konvolucijom dao U_j=O(R_j^−6), protiv (F) i isključio sve beskonačne rekorde. To nije sada dokazana procjena. Analogno za W_j s Q0.
Raniji dokaz daje apsolutnu ponderiranu prostornu reakciju (λ_j~R_j²), ne uniformnu L∞ niti lokalnu sumu V_j. Na prirodnom volumenu 8a67052 lokalno zatvara ΣV_j ako je proširena koncentracija sumabilna; sada smo dokazali da je trajni nenulti odziv doista nužan u A, pa ta kombinacija zatvara podklasu A s tom dodatnom pretpostavkom. Samo ΣV_j<∞ nije dovoljan za B s Σ X_j^-6<∞. 
Skaliranje u_b=b u(bx,b²t) čuva ν, relativnu geometriju, f i prirodnu lokalnu pohranu; Z_b=bZ, E_b=E/b i vrijeme /b². Zbog toga samo obična globalna energija može platiti niz sve manjih jezgri po cijeni reda 1/R_j. To nije konstrukcija iste beskonačne putanje i nije singularni primjer, nego upozorenje zašto raniji dokaz s R_j² težinom i (F) nisu automatski kontradikcija. 
**PREOSTALA META:** iz jedne iste pune 3DNS evolucije, s punim tlakom i svim rubnim transferima, dokazati gornju ogradu V_j (ili robusne pozitivne reakcije W_j) dovoljnu za sukob s (E)/(F). Prvo napasti A i B sa ΣX_j^−6=∞, zatim preostalu brzu rastuću X-granu. Globalna regularnost ostaje otvorena; ¾D₃ netaknuto. 
