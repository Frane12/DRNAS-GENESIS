# DRNAS — puna povratna dinamika Gramovih donora
30.12.2026. **Egzaktno poništavanje kvadrata sile i rigorozna lokalna provjera korelacije. Kumulativna gornja ograda OTVORENA.**
Nastavak JOINT_BASIN_ESCAPE_GRAM.md. R³, ν>0, N=−Π[(u·∇)u], L=−Δ, Λ=√L. Pišemo M_j=⟨Λ^j u,u⟩, P_j=⟨Λ^j u,N⟩; U=M₀, Z=M₂, C=M₁, D=M₃, A=M₄. P₀=0. Sve na stvarnom glatkom prefiksu; za derivacije višeg reda dovoljno glatka polja, na svakom s>0; ne pretpostavljamo budući nastavak.

## 1. Puna evolucija iste Lerayeve sile
Iz u_t=N−νLu slijedi N_t=DN(u)[N−νLu], DN(u)[h]=−Π[(u·∇)h+(h·∇)u].
Definiraj M=Σ_j (∂_j u·∇)∂_j u, G=(u·∇)u. Produktna formula L G=(Lu·∇)u+(u·∇)Lu−2M daje
L N=DN(u)[Lu]+2Π M,
**N_t+νLN=DN(u)[N]+2νΠ M.**
Puni tlak zadržan je u Lerayu; ne zamijeniti N sirovim G u nelinearnoj reakciji. 
Zato
(1/2)(||N||₂²)' +ν||∇N||₂²=−⟨N,S(u)N⟩+2ν⟨N,M⟩.
Transportna kontrakcija nestaje zbog div u=0, ali deformacija i miješana viskoznost ostaju zajedno, bez pretpostavljenog predznaka. Nije uvedena nova raspoloživa disipacija.

## 2. Egzaktno poništavanje oba nelinearna kvadrata
Deriviranjem P_j i korištenjem prethodne jednadžbe:
P_j′=||Λ^(j/2)N||₂²−2ν⟨Λ^(j+2)u,N⟩+⟨Λ^j u,DN(u)[N]⟩+2ν⟨Λ^j u,M⟩.
Integracija po dijelovima na konvekciji DN daje
⟨Λ^j u,DN(u)[N]⟩=⟨N,(u·∇)Λ^j u−(∇u)^TΛ^j u⟩.
No
(u·∇)Λ^j u=Λ^j G+[u·∇,Λ^j]u,
⟨N,Λ^j G⟩=−||Λ^(j/2)N||₂²,
jer je N=−ΠG, Π komutira s Λ, a N je solenoidalno. Stoga se **cijeli pozitivni kvadrat** iz prvog člana poništava egzaktno s konvektivnim članom. Ovaj se korak gubi ako oba člana procijenimo odvojeno apsolutnim vrijednostima.

Definiraj B_j=[u·∇,Λ^j]u−(∇u)^TΛ^j u. Dobivamo jednu opću formulu
**P_j′=⟨N,B_j⟩+2ν⟨Λ^j u,M⟩−2ν⟨Λ^(j+2)u,N⟩.**

Za dva konkretna donora:
- j=2: B₂=2M−2S(u)Lu po istoj produktnoj formuli. Točno P₂′=2⟨N,M−S Lu⟩+2ν⟨Lu,M⟩−2ν P₄.
- j=1: B₁=[u·∇,Λ]u−(∇u)^TΛu; nelokalni komutator se ne aproksimira lokalnom deformacijom. U PV definiciji Λ f=c₃ PV∫(f(x)−f(y))/|x−y|⁴ dy, [u·∇,Λ]u=c₃ PV∫[(u(y)−u(x))·∇u(y)]/|x−y|⁴ dy. Zadržava se puni smjer, tlak i miješana viskoznost.

Kontrola j=0: B₀=−(∇u)^T u je gradijent, ⟨N,B₀⟩=0. Iz L N formule i derivacije ⟨u,N(u)⟩=0 u smjeru Lu slijedi ⟨u,M⟩=P₂. P₀′=0 zatvara egzaktno. Nije dopušteno iz ove jedne nul-kontrakcije zaključiti P₁′ ili P₂′ negativne.

## 3. Gramova korelacija i amplituda u jednoj stvarnoj putanji
Na nenultom rezu normaliziramo v=u/√U, n=N/√U, m_j=M_j/U. Tada n⊥v, v_t=n−νg₂, g_j=(Λ^j−m_j)v. 
G_ij=⟨g_i,g_j⟩=m_{i+j}−m_i m_j,
m_j′=2(P_j/U−ν m_{j+2}+ν m₂ m_j).
Dakle
G_ij′=m_{i+j}′−m_i′m_j−m_i m_j′.
Ekvivalentno zadržavanje istoga n:
G_ij′=2⟨(Λ^i−m_i)(Λ^j−m_j)v,n−νg₂⟩.
Formula koristi autokovarijancu stvarnog spektra, ne pretpostavku statističke neovisnosti.
Nelinearna amplituda ima prethodni zakon iz §1, a normalizirana sila zadovoljava
n_t=DN(u)[n−νg₂]−νm₂ n
(iz N(√U v)=U N(v), ili direktno s (√U)'/√U=−νm₂).
J_j=⟨g_j,n⟩=P_j/U,
J_j′=⟨(Λ^j−m_j)(n−νg₂),n⟩+⟨g_j,DN(u)[n−νg₂]⟩−νm₂ J_j.
To je kompletan spoj reakcije operatora, obiju projekcija i promjenjivog Gramova oblika. Nijedna projekcijska ili tlačna komponenta se ne resetira.

Za G_11 G_22>0 korelacija ρ=G_12/√(G_11G_22) ima egzaktni izvod
ρ′=[G_12′−(G_12/2)(G_11′/G_11+G_22′/G_22)]/√(G_11G_22).
Na R³ nenulto L² polje ne može imati spektar podržan samo na jednoj ili finitno mnogo sfera (skup Lebesgueove mjere nula), pa su obje varijance i Gramov determinant strogo pozitivni. Nema uniformne odvojenosti od degeneracije. Za procjene koje trebaju uključiti nulti fluid i degenerirajuće granice raditi s nenormiranim G i P_j, bez inverzije.

## 4. Egzaktni protivnik iz prethodnog rada: raste, ali korelacija počinje opadati
Na poznatom polju v_G iz JOINT_BASIN_ESCAPE_GRAM.md za u₀^−=−200ν v_G i u₀^+=+200ν v_G, sačuvana je tablica svih potrebnih M_j i P_j. audit_joint_feedback_gaussian.mjs nadograđuje prethodni egzaktni Fourierov audit. Za v_G:
M_{0,2,4,6}/π^(3/2) = 7/4, 63/8, 693/16, 9009/32;
M_{1,3,5}/π = 32/5, 32, 192;
P_{0,2,4}/[(2/3)^(3/2)π^(3/2)] = 0, −32/27, −416/27;
P_{1,3}/[π/(2√2)] = −5888/8505, −20480/1701.
Ovi su koeficijenti ponovno izvedeni radijalnim momentima točno racionalno, s punom konvekcijom u kontrakciji (Leray se poništava samo u solenoidalnom sparivanju).

ρ(0)≈0.9871733441 kod oba; u₀^− u t=0 zajednički povećava Q i C, dok u₀^+ oba smanjuje. Iz gore izvedenih m_j′, bez numeričke integracije u vremenu, dobiveno je:
- u₀^−: ρ′(0)/ν ∈ [−1.463259, −1.463257].
- u₀^+: ρ′(0)/ν ∈ [+1.463257, +1.463259].
**Predznaci i prikazane granice rigorozno potvrđeni racionalnim intervalima**, s Machinovom formulom i alternativnim redovima za π te cijelobrojno omeđenim korijenima. Nije samo FP64 procjena.
Neovisno: Fourierov polinom v_G je homogen stupnja 3 (komponente proporcionalne i k_x k_z², i k_y k_z², −i(k_x²+k_y²)k_z). Čista toplinska evolucija tada samo reskalira radijalnu distribuciju; normalizirana korelacija između |k| i |k|² ostaje ista. Viskozni dio ρ′ na t=0 je stoga egzaktno nula na ovome profilu. Početna promjena predznaka dolazi od stvarnog nelinearnog odziva. 

Ovo je stvaran lokalni mehanizam slabljenja gotovo usklađenih donora na rastućem primjeru. Ne dokazuje monotono opadanje korelacije za sve fluide niti da ρ′<0 tijekom svih njegovih kasnijih epizoda. Predznak se mijenja na drugom stvarnom početnom stanju s istim spektrom i korelacijom. Čak i opadanje ρ ne bi samo po sebi isključilo rast amplitudnog R i nove regeneracije.

## 5. Kumulativni potpis: precizan zajednički ostatak nakon poništenja
Za fiksan β≥0 zadržavamo W_β=UZ+βC², S_β=U P₂+2β C P₁, B_β=UA+Z²+2β CD. Egzaktno W_β′=2(S_β−νB_β). Koristeći §2,
S_β′ =
4β P₁² −2ν Z P₂−4βν D P₁
+⟨N,U B₂+2β C B₁⟩
+2ν⟨U Lu+2β C Λu,M⟩
−2ν⟨U L²u+2β C Λ³u,N⟩.
Ovdje B₁,B₂ su komutatori iz §2, B_β je skalarna pohranjena cijena iz ovog odjeljka (ne zamijeniti notaciju). Kvadrat 4βP₁² potječe iz derivacije stvarne težine C i **nije** poništeni normni kvadrat N. Mora ostati.
Integriramo istu stvarnu putanju do proizvoljnog T<T_max:
∫₀ᵀ S_β(t)dt=T S_β(0)+∫₀ᵀ(T−t)S_β′(t)dt.
Ovo je egzaktan potpisani triangular-memory zapis pune zajedničke proizvodnje, sa svim početnim rubovima i bez brojanja epizoda. Za nenulte početke kasnijih rezova početni član mora biti stvarni S_β na tom rezu. 

Dovoljna nova meta: na cijelom maksimalnom glatkom prefiksu do hipotetskog konačnog T_max dokazati za fiksni β i δ>0
ν∫₀ᵀ B_β dt − T S_β(0) − ∫₀ᵀ(T−t)S_β′ dt
≥ δν∫₀ᵀ Z² dt − C_data,Tmax.
Tada iz W_β′ bilance i W_β≥0 slijedi konačan ∫Z² i H¹ nastavak. Nije potrebno apsorbirati pojedinačni član S_β′ po apsolutnoj vrijednosti. Potrebna je gornja ograda cijele potpisane deformacije, miješane viskoznosti i termalnog prijenosa, uključujući stvarni rub i 4βP₁². Ograda nije dokazana; posebno nije dopušteno preuzeti raniji negativni vremenski kvadrat kao novu rezervu.

DOKAZANO: puna N dinamika, točno poništavanje oba normna kvadrata, zajednički Gramov izvod, rigorozan lokalni odziv na dva globalno regularna ulaza i potpisani memorijski identitet. 
OTVORENO: uniformni kumulativni deficit kroz čitavu stvarnu povijest izvan oba bazena. Numerička ili lokalna korelacija nije dokaz globalne regularnosti. ¾D₃ netaknuto.
