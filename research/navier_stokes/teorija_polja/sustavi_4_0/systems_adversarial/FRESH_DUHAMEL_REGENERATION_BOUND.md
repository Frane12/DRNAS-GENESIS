# DRNAS — jedinstvena Duhamelova ograda stvarne regeneracije visokih trijada
30.12.2026. **DOKAZANO: uniformno plaćanje svakog vremenski starog faktora na preostalom sektoru. OTVORENO: potpisani rad isključivo svježih triju faktora.**
Nastavak CORE_VARIANCE_REGENERATION_AUDIT.md. Neforsirani R³ NS, ν>0. Isti stvarni u, N=−Π[(u·∇)u], L=−Δ, Λ=√L. U=||u||₂²,Z=||∇u||₂²,C=||Λ^1/2u||₂²,Q=UZ,V=Q−C²,v=V/Q,W=Cv. α=C³/(UZ²), β=1−3C²/Q, a_c=Z/C, 
B=α||(L−a_cΛ)u||₂²+v||Λ^1/2(Λ−a_c)u||₂²+v²Z²/C.
F=W²/4, H=ν⁴+F+(ν/4)∫₀ᵗ WB, g=W/H. Puna izvorna bilanca F′+νWB=WP. Raniji niski i prigušeni visoki sektori su L₀,H₀; oba zadržavamo bez novog računanja. Preostali simetričan skup Ω(t) ima najmanju frekvenciju l>ℓ(t)=max(ℓ₁,ℓ₂), s dokazanim donjim ogradama ℓ≳Z^(3/10) na svim dovoljno velikim presjecima, ℓ≳Z^(1/3) na rastućim Q rekorda iznad praga, ℓ≳Z^(2/5) kad v≥1/2. Na rastućem sektoru vrijedi i M₀≲Z/ν². Ne namećemo međusobno usporedive frekvencije.

Na stvarnom prefiksu prije ulaska u dokazani sigurni bazen Q>Q_sig (ako uđe, nastavak je već dokazan). Zato U≤U₀ i Z≥Q_sig/U₀>0. Nulti fluid je trivijalan. U₀,Z₀,ν i Q_sig su fiksni. Nigdje ne pretpostavljamo buduću regularnost ili konačnost ∫||N||₂².

## 1. Isti trenutni potpis, ista tri polja
Za solenoidalna realna polja f₁,f₂,f₃, pri fiksnim trenutnim α,β i Ω stvarne putanje, uvedimo trilinearno proširenje
T_Ω(f₁,f₂,f₃)= [2(2π)^(3/2)]^-1 ∫∫_Ω [w(|k|)−w(|p|)] (−Re[i(p·f̂₃(q))(f̂₁(k)·f̂₂(p))]) dp dq,
k+p+q=0, w(r)=αr²+βr.
Za f₁=f₂=f₃=u to je točno stvarni P_ost. Nije potrebno da trilinearno proširenje bude pojedinačno simetrično za različita polja; koristi se samo linearitet u njima i izvorna simetrija Ω. 
Za svaki faktor realne konvekcije vrijedi isti bound
|integrand|≤l(2αM₀²+|β|M₀)∏|f̂_i|.
Ako je q najmanji, ||k|−|p||≤|q|; inače se p·f̂₃(q) može pisati −k·f̂₃(q), pa koristi manji |p| ili |k|. Točno prethodna antisimetrija; tlak ostaje u cijelom Duhamelovu razvoju dolje.

## 2. Stari toplinski dio i svježi dio, bez vremenskog reseta
Neka k₀=√(Z₀/U₀), X(t)=2+Z(t)/Z₀+ℓ(t)/k₀, te **stvarna toplinska dob**
d(t)=16 log X(t)/(ν ℓ(t)²).
Kad d(t)≤t, s=t−d(t) i
u_old(t)=exp(−νd(t)L)u(s),
u_new(t)=∫_sᵗ exp(−ν(t−r)L)N(u(r))dr.
Egzaktno u=u_old+u_new. Kad d(t)>t, definiraj u_old=0 i u_new=u: tada početni podatak još pripada nerazdvojenom dijelu. Nema odvijanja zasebne fiktivne NS putanje ili nametnutog restarta. Svi α,β,Ω,g,B ostaju iz originalne putanje, čak i kad računamo T_Ω(u_new,u_new,u_new).

Na Ω svaki faktor ima |k|>ℓ(t). Ovdje možemo označiti visokofrekvencijske restrikcije indeksom H bez deriviranja tih restrikcija/rezova. Iz lineariteta:
P_ost−T_Ω(u_new,u_new,u_new)
= T_Ω(u_old,u,u)+T_Ω(u_new,u_old,u)+T_Ω(u_new,u_new,u_old).
To su tri točna teleskopska člana, svaki sadržava jedan označeni stari faktor; nema sedam nezavisnih maksimalizacija.

## 3. Univerzalna ograda cijelog starog toplinskog dijela
Za m≥0, L_m^{old}=(2π)^(-3/2)∫_{|k|>ℓ}|k|^m |û_old(k)| dk. Iz jedine obične energetske ograde ||u(s)||₂≤√U₀ i punog toplinskog faktora, Cauchy:
L_m^{old}≤c_m√U₀ (νd)^(-(2m+3)/4) exp(−νdℓ²/2).
Dobiva se dijeljenjem eksponenta: jedan dio ≤exp(−νdℓ²/2), drugi Gaussov integral na cijelom R³. Slično za r≥0,
||Λ^r u_old,H||₂≤c_r√U₀ (νd)^(-r/2)exp(−νdℓ²/2).
Uvrsti stvarnu dob: exp(−νdℓ²/2)=X^-8, (νd)^-1/2=ℓ/√(16logX), ℓ≤k₀X. Zato za m=1,2,3 vrijedi L_m^{old}≤C_data X^(m−13/2), a za r=0,1/2,1 visokofrekvencijske norme u_old ≤C_data X^(r−8). Ne pretpostavlja se frekvencijski rep u(s) osim energije.

Provjera trilinearnog miješanog člana T_Ω s jednim starim faktorom h_old i bilo koja druga dva h₁,h₂ iz {u,u_new}:
- ako je stari faktor najmanji, veća dva radija r,s≥M₀/2 pa M₀²≤4rs,M₀≤2√(rs). Cauchy u druga dva moda i prefaktor 1/2 daju ogradu [4α||∇h₁,H||₂||∇h₂,H||₂+|β|||Λ^1/2h₁,H||₂||Λ^1/2h₂,H||₂] L_1^{old};
- ako stari faktor nije najmanji, njegova je frekvencija r_old≥M₀/2. Tada l(2αM₀²+|β|M₀)≤16α r_old³+4|β|r_old². Cauchy na druga dva, prefaktor daje ||h₁,H||₂||h₂,H||₂[8α L_3^{old}+2|β| L_2^{old}].
Sektori su disjunktni (ties se mogu fiksno dodijeliti). Ograda ne zahtijeva znanje predznaka starog člana.

Svi stvarni h₁,h₂ imaju L²≤2√U₀, visokofrekvencijski H¹ gradient ≤√Z+C_data i H^1/2 normu ≤√C+C_data. α≤C/Z≤√(U₀/Z), |β|≤2, g≤ν^-2, C≤√(U₀Z). Uz prethodno Z≥Q_sig/U₀, sva tri miješana člana zbrojeno daju
**g|P_ost−T_Ω(u_new,u_new,u_new)|≤C_data (1+√Z)(L_1^{old}+L_2^{old}+L_3^{old})≤C_data X^-3.**
Kad d>t, razlika je nula. Zato je apsolutni integral cijelog starog dijela uniformno omeđen čak i na eventualnom konačnom maksimalnom prefiksu; konstanta zavisi samo od fiksnih podataka i ν, ne od budućih rekorda ili enstrofije. Stara komponenta može biti ponovno korištena u proizvoljno preklapajućim vremenskim prozorima, no njezin ponderirani doprinos je ovako već ograničen za cijeli prefiks. Ovo plaćanje nije dodatna disipacijska rezerva.

## 4. Jedna zajednička gornja ograda s pravim rubom
Ranije egzaktno (log H)′=g(P_W−3νB/4), ∫g|P_{L₀}|≤1/2 i |P_{H₀}|≤νB/4. Zadržimo ih jednom. Iz §3:
**log(H(T)/H(0)) ≤ (U₀−U(T))/(2U₀) + C_data T
+∫₀ᵀ g(t)[T_{Ω(t)}(u_new,u_new,u_new)−νB(t)/2]dt.**
Ovo je jedinstven potpisani bound koji obuhvaća frekvencijski trag, stvarni toplinski faktor i cijelo vrijeme, uključujući padove. H sadrži cijelu povijest od stvarnog t=0. B se ne redefinira na u_new. Nema zbrajanja već plaćenih viskozni članova; stari toplinski faktor smo ograničili zasebno iz energetske norme.

Na eventualnom konačnom slomu Z→∞ (standardni lokalni H¹ nastavak), ℓ→∞, i d(t)<t za sve dovoljno kasne t. Iz donjih ograda za ℓ i monotonosti log(2+Z/Z₀+ℓ/k₀)/ℓ² u ℓ slijedi stvarna gornja dob:
d(t)≲ log(2+Z/Z₀) Z^(-3/5) na cijelom dovoljno kasnom prefiksu;
d(t)≲ log(2+Z/Z₀) Z^(-2/3) na rastućim Q rezovima;
d(t)≲ log(2+Z/Z₀) Z^(-4/5) kad v≥1/2.
Ostaje regeneracija iz sve kraćeg prozora pune nelinearne sile. Ne tvrdi se da su prozori disjunktni ili da je njihova suma konačna.

## 5. Egzaktna cijena proizvodnje svježeg polja, ali NE novi plaćeni budžet
Za d≤t i svaki |k|>ℓ(t), Fourierov Duhamelov faktor daje
|û_new(t,k)|² ≤ [(1−exp(−2ν|k|²d))/(2ν|k|²)] ∫_sᵗ |N̂(r,k)|² dr.
Dakle
∫_sᵗ ||P_{>ℓ(t)}N(r)||₂² dr ≥ 2ν∫_{|k|>ℓ(t)} [|k|²/(1−e^(−2ν|k|²d))] |û_new(t,k)|² dk ≥2ν||∇u_new,H(t)||₂².
To je realni toplinski Gramov trošak, s fiksnim (po tom prozoru) prijamnim pragom ℓ(t). On je nužan, ali konačnost njegovog zbroja ili ∫||N||₂² **nije** izvedena. Preklapajući prozori ne smiju se platiti kao disjunktni. Ne uzimamo ga kao dodatni disipacijski fond i ne trošimo ¾D₃.

Za dovoljan zaključak bilo bi dovoljno da zajednički integral iz §4, nakon stvarne cijene νB/2, bude odozgo omeđen na nekom nizu T_j→T. Tada H(T_j) omeđen i monotona ∫WB daje konačnost selektivnog ∫Z²v³ i prethodni kriterij nastavka. 
**OTVORENO:** kontrola svježeg kubičnog potpisanog rada T_Ω(u_new,u_new,u_new) zajedno s νB/2 kroz sve preklapajuće prozore. Nije dovoljno da se svaki pojedinačni stari donor istopi; fluid može proizvesti novi donor. Ovo je precizna vremensko-frekvencijska redukcija, ne dokaz da je regeneracija nemoguća. ¾D₃ netaknuto. Globalna regularnost OTVORENA.
