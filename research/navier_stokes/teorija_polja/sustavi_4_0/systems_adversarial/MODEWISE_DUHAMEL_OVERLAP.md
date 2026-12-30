# DRNAS — frekvencijski zasebna Duhamelova dob i zajednički tro-vremenski kernel
30.12.2026. **DOKAZANO: puna negativna norma sile, frekvencijski zasebno plaćanje starog izvora i kontrola preklopa toplinskog filtra. OTVORENO: zajednička svježa kubična kontrakcija.**
Nastavak FRESH_DUHAMEL_REGENERATION_BOUND.md i CORE_VARIANCE_REGENERATION_AUDIT.md. Neforsirani inkompresibilni NS na R³, ν>0, N=−Π div(u⊗u), Λ=√(−Δ), U=||u||₂²,Z=||∇u||₂²,C=||Λ^1/2u||₂²,Q=UZ,V=Q−C²,v=V/Q,W=Cv. α=C³/(UZ²), β=1−3C²/Q. H=ν⁴+W²/4+(ν/4)∫₀ᵗ WB, g=W/H. B je ista puna ne-negativna toplinska cijena iz prethodnog audita, Ω(t) preostali simetričan skup triju frekvencija s l>ℓ(t). Stari plaćeni L₀,H₀ ostaju nepromijenjeni.

## 1. Stvarni izvor ima univerzalno konačnu negativnu normu kroz cijelu povijest
Budući da N=−Π div(u⊗u), za vektore i tenzore u unitarnom Fourierovu prikazu,
||Λ^(-3/2)N||₂≤||Λ^(-1/2)(u⊗u)||₂≤c||u⊗u||_{3/2}=c||u||₃²≤c C_S√(UZ).
Drugi korak je dual prethodno provjerene H^1/2→L³ Sobolevljeve nejednakosti (c=(2π²)^(-1/6)); zadnji interpolacija L²–L⁶. Puni tlak nije zanemaren u normi, Leray je kontrakcija. 
Iz egzaktne obične energije (U²)′=−4νUZ dobivamo kroz svaki stvarni prefiks, čak i prema eventualnom T_max:
**∫₀ᵀ ||Λ^(-3/2)N||₂²dt ≤ (c C_S)² U₀²/(4ν).**
Nismo koristili ∫||N||₂² (ona nije poznata kao konačna). Ovo nije dodatni disipacijski budžet niti se taj iznos oduzima iz H bilance; koristi se samo kao dokazana norma stvarnog izvora. Na bilo kojem fiksnom prefiksu uvedi
E_N(k)=(∫₀ᵀ |k|^-3 |N̂(r,k)|²dr)^(1/2).
||E_N||₂ ima istu uniformnu gornju granicu, uključujući limit na maksimalnom prefiksu po monotonosti.

## 2. Stari faktor različite dobi za svaku frekvenciju, NE uzimati L² različitih presjeka kao jedan
Prethodna zajednička dob za cijelu trijadu određena je najmanjim valnim brojem. Možemo je smanjiti na svakoj frekvenciji bez pretpostavke da su vremena izvora ili frekvencije usporedive. Neka k₀=√(Z₀/U₀)>0, X_k(t)=2+Z(t)/Z₀+|k|/k₀, te
d_k(t)=8 log X_k(t)/(ν|k|²).
Za d_k≤t definiraj po modu
â(t,k)=e^(−ν|k|²t)û₀(k)+∫₀^{t−d_k(t)}e^(−ν|k|²(t−r))N̂(r,k)dr,
b̂(t,k)=∫_{t−d_k(t)}ᵗ e^(−ν|k|²(t−r))N̂(r,k)dr.
Za d_k>t uzmi â=0,b̂=û(t,k) (početni podatak još nije dovoljno star). Na k=0 proizvoljna definicija na skupu mjere nula. Točno u=a+b po punoj Duhamelovoj jednadžbi. Polja a,b realna i solenoidalna, ali nisu zasebna NS rješenja. 
**Kritična razlika:** u(t−d_k,k) uzorkuje različita vremena po frekvenciji i ne smije mu se pripisati L²≤√U₀ kao jednom stanju. Zato se staro polje definira od stvarnog t=0 i procjenjuje već dokazanom normom E_N.

Za svaki k pri d_k≤t, Cauchy u starom Duhamelovu izvoru daje
|∫₀^{t−d_k} e^(−ν|k|²(t−r))N̂(r,k)dr|
≤e^(−ν|k|²d_k)/(√(2ν)|k|) · (∫₀ᵗ |N̂(r,k)|²dr)^(1/2)
≤ X_k^-8 |k|^1/2 E_N(k)/√(2ν).
Početni dio omeđen je s X_k^-8 |û₀(k)|. Ako d_k>t staro polje je nula pa ista ograda vrijedi. Dakle
**|â(t,k)|≤ X_k^-8 [|û₀(k)|+|k|^1/2 E_N(k)/√(2ν)].**
Dovoljni su točno početna energija i jedan negativni normni izvor. Bez duplog brojanja preklopljenih prozora.

Stavimo Y=2+Z/Z₀. Za m=1,2,3 Cauchy po k daje
L_m(a)=(2π)^(-3/2)∫ |k|^m|â|≤C_data (Y^(m+3/2−8)+Y^(m+2−8))≤C_data Y^(m−6),
jer ∫ |k|^(2m+s)(Y+|k|/k₀)^-16 dk skalira kao Y^(2m+s+3−16), s=0 ili1. Za r=0,1/2,1 iz sup multiplikatora ||Λ^r a||₂≤C_data Y^(r+1/2−8). Sve konstante uniformne prema eventualnom T_max. 
Na prefiksu izvan produktnog bazena Q>Q_sig imamo Z≥Q_sig/U₀; α≤√(U₀/Z), |β|≤2, g≤ν^-2. Za istu trilinearnu formu T_Ω iz prethodnog rada sa istim stvarnim α,β,Ω, teleskopski
P_ost−T_Ω(b,b,b)=T_Ω(a,u,u)+T_Ω(b,a,u)+T_Ω(b,b,a).
Ograda miješanih članova iz prethodnog rada (stari min: L₁ uz gradijent i H^1/2 norme drugih; stari jedan od većih: L₂,L₃ uz L² norme drugih) uz u,b norme omeđene stvarnim U,Z i gore dobivenim a daje
**g|P_ost−T_Ω(b,b,b)|≤C_data(1+√Z)(L₁+L₂+L₃)≤C_data Y^(-5/2).**
To plaća sve vremenski stare faktore čak s različitom dobi po modu. Nema derivacije s(t,k), g ili Ω jer dijelimo trenutni potpis, ne evolucijsku jednadžbu.
Zato jedna kumulativna ograda ostaje
log(H(T)/H(0)) ≤ (U₀−U(T))/(2U₀)+C_data T+∫₀ᵀ g[T_{Ω(t)}(b,b,b)−νB/2] dt.
Prethodni L₀,H₀ i νB su zadržani jednom; B i sve težine ostaju iz stvarnog u, a ne iz b.

## 3. Uniformna kontrola stvarnog preklapanja toplinskog filtra
Definiraj za k nenulti b_N(t,k)=∫_{max(0,t−d_k(t))}ᵗ e^(−ν|k|²(t−r))N̂(r,k)dr. Od a,b razlikuje se samo za d_k>t, kad b uključuje i početno toplinsko polje. Iz Cauchy s toplinskom težinom i Tonelli, bez obzira na arbitrarno preklapanje prozora:
|b_N(t,k)|²≤(1/(ν|k|²))∫₀ᵗ e^(−ν|k|²(t−r))|N̂(r,k)|² dr,
∫₀ᵀ |b_N(t,k)|²dt≤(1/(ν²|k|⁴))∫₀ᵀ |N̂(r,k)|²dr.
Primjena na fiksnu prijamnu frekvencijsku granicu K:
**∫₀ᵀ ||Λ^1/2 P_{>K} b_N||₂² dt ≤ ν^-2∫₀ᵀ ||Λ^(-3/2)P_{>K}N||₂² dt.**
Desna strana konačna po §1 i teži nuli kad K→∞, čak za maksimalni prefiks. Na kraju hipotetskog blowa u preostalom sektoru ℓ(t)→∞, pa vremenski integral kritične norme svježeg visokog dijela na kasnim vremenima teži nuli. To je L²_t, ne uniformna točkasta kontrola kritične pohrane. Ne zaključivati iz nje odsustvo kratkih ekstremnih izleta ili finite ∫Z²v³. Ona je točna kontrola termalnog filtra, a ne još jedna disipacijska rezerva.

## 4. Jedan tro-vremenski kernel zadržava stvarne faze i tlak 
Na kompaktnom glatkom prefiksu (po potrebi počinjemo na pozitivnom rezu sa stvarnim početnim rubom, ili konačnim frekvencijskim rezom pa gustoćom) uvrsti sva tri puna Duhamelova faktora u trilinearnu formu T_Ω(b,b,b). Za k+p+q=0, u trenutku t označi radijuse r_i=|k_i|, a vremena izvora s_i, s_* = max(s₁,s₂,s₃). Uključimo početni podatak kao vremenski atom d𝒩_k(s)=N̂(u(s),k)ds+û₀(k)δ₀(ds). U b ulaze točno vremena 0≤s≤t sa s>t−d_k(t); strogo na donjem rubu isključuje atom kad d_k=t. 
Nakon zamjene redoslijeda integracije potpisani rad ∫gT_Ω(b,b,b) je integral stvarne kontrakcije −Re[i(p·d𝒩_q(s₃))(d𝒩_k(s₁)·d𝒩_p(s₂))], s faktorom 1/[2(2π)^1.5], puta skalarni kernel
K_T(k,p,q;s₁,s₂,s₃)
=∫_{s_*}^T 1_{Ω(t)} Π_i 1_{s_i>t−d_{k_i}(t)} 
g(t)[w_t(|k|)−w_t(|p|)] exp(−ν Σ_i r_i²(t−s_i)) dt.
Ako integriramo samo t≥t₀, dodajemo masku 1_{t≥t₀}. Nema zasebnog resetiranja memorije. Redoslijed integralnih kontrakcija opravdan je prvo pri konačnom frekvencijskom rezu, zatim na kompaktnom glatkom prefiksu Fourierovim Sobolevljevim normama; početni rub zadržan je u prethodnoj bilanci.

Za svaka vremena izvora egzaktno vrijedi
exp(−νΣ r_i²(t−s_i))=exp(−νΣ r_i²(s_*−s_i)) exp(−νΣ r_i²(t−s_*)).
Stoga
|K_T| ≤ [sup_{s_*≤t≤T}|g(t)(w_t(|k|)−w_t(|p|))|]/(ν Σ r_i²)
· exp(−ν Σ r_i²(s_*−s_i)).
To je jednom integrirano toplinsko preklapanje sva tri modu, uključujući različite dobi i nesukladne faze. Na istoj trijadi mali razmak vremenskih izvora može biti važan; ako je jedan star pri svojoj frekvenciji, pripadni faktor pada eksponencijalno. Nije nova pozitivna cijena niti tvrdnja o dekorelaciji. Puni potpis u K_T–𝒩 kontrakciji ne smije se zamijeniti zbrojem nezavisnih maksimalnih normi.

## 5. Status i sljedeći napad
DOKAZANO: konačan jedinstveni ∫||Λ^-3/2 N||², modewise starost bez miješanja L² različitih presjeka, omeđena cijela stara trilinearna razlika iz obične energije, uniformna L²_t kontrola preklopljenog toplinskog filtra, zajednički tro-vremenski potpis.
OTVORENO: gornja ograda za potpisani **tro-vremenski kernel sa stvarnom 𝒩⊗𝒩⊗𝒩 faznom kontrakcijom, zajedno s −ν∫gB/2**, makar duž jednog završnog podniza. Kontrola L²_t negativnog izvora ne kontrolira automatski taj kubični rad na rastućim frekvencijama. Potrebna je dodatna strukturna ograda iz N_t i punog Lerayeva odziva. Ne upotrijebiti ∫||N||² kao već plaćenu cijenu niti pretpostaviti vremensko razdvajanje ili kočenje. ¾D₃ netaknuto. Globalna regularnost OTVORENA.
