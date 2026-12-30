# DRNAS — globalne klase s rastom i obveznim povratkom enstrofije na R³
30.12.2026. **Egzaktni primjer i opća implikacija. Ne dokazuje globalnu regularnost svih konfiguracija.**
Nastavak PHASE_REACHABILITY_COVER.md. Neforsirani inkompresibilni 3D NS, ista fiksna ν>0. Koristimo U=||u||₂², Z=||∇u||₂², A=||Δu||₂² i P=∫ω·(ω·∇)u dx. Na punom glatkom prefiksu
U′=−2νZ, Z′=2(P−νA).

## 1. Opće pravilo povratka kroz stvarnu fiziku, bez nametnutog preokreta
Za nenulto početno polje s Z′(0)>0, postavimo H=U(0)/(2νZ(0)).
Ako stvarno rješenje postoji glatko kroz H, mora postojati t_c∈(0,H) takav da Z(t_c)<Z(0). Naime, suprotno bi Z≥Z(0) na cijelom intervalu, a zbog strogog početnog rasta i Z>Z(0) na intervalu pozitivne duljine. Tada
2ν∫₀ᴴ Z dt > 2ν H Z(0)=U(0),
protivno nenegativnosti U(H). Možemo odabrati i 0<t_b<t_c s Z(t_b)>Z(0)>Z(t_c). Postoji unutarnji maksimum, ali ne zaključujemo da je jedinstven, da je faza monotona, ili znamo točan trenutak preokreta.

Ovo je univerzalna implikacija za sve stvarne NS evolucije koje prežive taj određeni interval. Nije dokaz da sve takve evolucije dosegnu H. Ako je početni predznak negativan, ne slijedi kasnija monotonost.

## 2. Eksplicitni solenoidalni početni par s dokazanim globalnim nastavkom
Neka r²=x²+y², G=exp(−(r²+z²)/2) i
v=G(−x(1−z²), −y(1−z²), (2−r²)z).
Polje je Schwartz, aksijalno simetrično bez obodne brzine (bez swirla). Iz strujne funkcije ψ=r²zG slijedi v_r=−ψ_z/r, v_z=ψ_r/r; divergencija je nula, uključujući glatko proširenje na os. Jedina komponenta vrtložnosti:
ω_θ=r z(7−r²−z²)G.
Ove su veličine egzaktno provjerene i u Kartezijevim koordinatama.

Za bilo koji realni a, početno stanje a v zadovoljava hipoteze klasične globalne regularnosti aksijalno simetričnog fluida bez swirla. Konkretno, ω_θ∈L¹((0,∞)×R,dr dz), a ω_θ/r je glatka brzo opadajuća funkcija; u₀ je glatko konačnoenergetsko polje. Izvor: Gallay–Šverák, Remarks on the Cauchy problem for the axisymmetric Navier–Stokes equations (2015), Theorem 1.1 i rasprava o klasičnim rezultatima neposredno nakon njega, https://www.numdam.org/article/CML_2015__7_2_67_0.pdf . Njihova vorticity formulacija ne traži predznak ni malu veličinu L¹ početne vrtložnosti za globalnost. U jediničnoj viskoznosti primijeni teorem na početnu brzinu u₀/ν i vrati u(t)=νw(νt). Za glatke konačnoenergetske podatke ovo je stvarna jedinstvena glatka 3D NS putanja, ne usrednjeni model. Posebna simetrija se koristi samo za dokaz globalnosti referentnog centra.

## 3. Egzaktni integralni momenti; audit cijele početne bilance
Uz pune (ne volumenski srednje) R³ integrale:
U(v)/π^(3/2)=7/4,
Z(v)/π^(3/2)=63/8,
A(v)/π^(3/2)=693/16,
P(v)/π^(3/2)=−(32/27)(2/3)^(3/2).
Dva nezavisna izraza za P: vorticity contraction ∫ω·(ω·∇)v, odnosno −∫∂_k v_i ∂_k v_j ∂_j v_i. Oba imaju isti integral. Prvi može ići preko (v_r/r)ω_θ²; drugi zadržava punu konvekciju u bilanci. Projekcija ne mijenja sparivanje s −Δv jer je solenoidalno.

**Reprodukcija egzaktnom aritmetikom:** priložen audit_axisymmetric_gaussian.mjs. Za svaki kartezijev polinom p derivacija pG je (∂_j p−x_j p)G. Kvadratni integrali su polinomski momenti pod exp(−|x|²), kubični pod exp(−3|x|²/2). Nakon izdvajanja Gaussove mase, faktor monoma s parnim stupnjem 2k je (2k−1)!!/(2α)^k u eksp(−αx²); neparni daje nulu. Sve se računa cijelim brojevima i reducira na racionalne razlomke. Audit je izvršen: svih šest momenata točno odgovara gornjim vrijednostima, oba predznaka potvrđena bez kvadrature.

Stavimo C=(32/27)(2/3)^(3/2)>0. Za a>0, u₀^- = −a v, u₀^+=a v:
Z′_−(0)=2a² π^(3/2)(aC−ν693/16),
Z′_+(0)=2a² π^(3/2)(−aC−ν693/16)<0.
Prvi je pozitivan kada a/ν>(693/16)/C≈67.13731. Na primjer, a=100ν. Svi U,Z,A i cijeli Fourierov energetski spektar identični su između ovih dvaju početnih stanja. Razlikuje ih potpisana puna nelinearna proizvodnja. Nijedan od ta dva fluida neće izgubiti glatkoću u konačnom vremenu.

Za rastućeg člana iz §1 sada bez uvjetne pretpostavke postojanja:
H=(7/4)/(2ν·63/8)=1/(9ν).
Dakle, za svaki a iznad praga, t_c<1/(9ν) uz Z(t_c)<Z(0). Strogi početni rast, kasniji povrat i globalna regularnost dokazani su za jednu te istu stvarnu evoluciju. To nije prognoza dobivena iz buduće numerike.

## 4. Opća klasa, perturbacije i proizvoljne početne skale
Iz prethodnog argumenta odmah slijedi šira klasa: svako glatko brzo opadajuće osnosimetrično solenoidalno v bez swirla s P(v)≠0 ima par ±a v pri svim a>νA(v)/|P(v)|. Onaj s pozitivnim a³P raste u t=0, njegov suprotni ne raste, oba ostaju globalno glatka, a prvi strogo pada ispod svoje početne razine prije vlastitog H. P je kontinuiran u dovoljno glatkoj topologiji, pa se izbor v ne iscrpljuje ovim polinomom.

Dodatno, za svaki centar iz §3 biramo stvarna fiksna vremena b,c iz strogog zaključka. Iz PHASE_REACHABILITY_COVER.md i EXHAUSTIVE_CERTIFICATE_COVER.md dobivamo presjek relativno H¹-otvorenih klasa koje jamče globalnost i
Z(b)>Z(0)>Z(c).
Presjek je nenult i sadrži centar. To proširuje klasu na nesimetrične perturbacije, uključujući swirl, bez pretpostavke da one zadržavaju referentnu simetriju. Ne temeljimo otvorenost na Z′(0), koji nije H¹-kontinuiran funkcional; koristimo strogi događaj u fiksnim vremenima. Polumjer i konkretna b,c ovdje nisu numerički certificirani. Zaključak je egzistencijski otvoreni pokrov, ne kvantitativna uniformnost u a.

Fizičko skaliranje NS pri istoj ν,
u_λ(t,x)=λu(λ²t,λx), λ>0,
mijenja U→λ⁻¹U, Z→λ Z, A→λ³A, P→λ³P i Z′→λ³ Z′. Vrijedi H→H/λ². Dobili smo nenulte klase sa svim prostornim skalama: proizvoljno velike početne enstrofije i početne pozitivne stope Z′, a ipak dokazivo globalne i s povratom. Njihova viskoznost nije mijenjana. Ovo ne tvrdi da se isto može izvesti unutar svake fiksne energetske i gradijentne kugle ili da se proizvoljno mnogo rekorda može postići jednim fluidom.

## 5. Granica interpretacije
Ovaj egzaktni R³ kontrapar pokazuje da identičan spektar i trenutni par U,Z ne određuju potpisanu reakciju. Velik rast sam po sebi nije singularnost; globalnost zahtijeva pravu dinamičku kontrolu. Energija jamči povrat samo uz dokazanu egzistenciju do H. Prava otvorena karika ostaje obuhvatiti proizvoljno početno polje bez te ili neke druge zatvorene hipoteze. Nijedna nova disipacija, ni ¾D₃, nije korištena. Embargo ostaje.
