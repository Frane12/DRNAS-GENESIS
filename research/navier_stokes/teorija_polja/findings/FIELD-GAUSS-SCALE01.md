# DRNAS — objedinjena energija, geometrija, memorija i prostor skala
## FIELD-GAUSS-SCALE01 · 13.12.2026.

**Status:** egzaktni identiteti za glatka nestlačiva rješenja; šest novih periodičkih Fourier–Galerkin/RK4 integracija. Opća regularnost R³ OPEN. Nema native Core admissiona, intervalnog certifikata niti tvrdnje o prvenstvu. Ovaj čitljivi most povezuje FIELD-3-0, BLOCK-CLOSURE01–14, LIFETIME13, TAIL-POOL09, TORUS26, LOOP27 i RENEWAL28; ne zamjenjuje arhiv ni glavni PDF 3.0.

## 1. Polazni fizikalni zakon i konvencije
Gustoća 1, konstantna ν>0, bez vanjske sile. Na T³ s periodičkim uvjetima ili R³ uz odgovarajuće opadanje:
u_t + (u·∇)u = −∇p + νΔu, div u=0, ω=curl u, S=sym∇u.
Leray P daje u_t=−P div(u⊗u)+νΔu=P(u×ω)+νΔu=−2P(Su)+νΔu.
Ovdje je (u·∇)u=2Su−∇(|u|²/2)=∇(|u|²/2)−u×ω.
E=||u||²/2, G=||∇u||², Q=||Δu||², P_ω=∫ωᵀSω.
E'=−νG; G'=2(P_ω−νQ). Norma je fizički integral na R³, a u numeričkim testovima periodički volumni prosjek. Tlak nema globalni neto rad; lokalno ga treba zadržati. Konačna E ne daje uniformnu kontrolu G.

## 2. Legalne permutacije i ortogonalni paketi
B(a,b,c)=∫c·(a·∇)b. Za div a=0, B(a,b,c)=−B(a,c,b), B(a,b,b)=0. Prvi argument se ne može proizvoljno permutirati.
Za disjunktne Fourierove pojaseve Q_i koji pokrivaju spektar, u_i=Q_i u, E_i=||u_i||²/2, T_ij=−B(u,u_j,u_i), D_i=ν||∇u_i||².
E_i'=Σ_j T_ij−D_i, T_ij=−T_ji, Σ_i E_i=E. Za beskonačne sume uzeti odgovarajuću glatkoću ili najprije konačne aproksimacije. Geometrijski faktor J_i=<u_i,Q_i N(u)>=||u_i|| ||Q_i N(u)|| cosθ_i (nenulte norme); nije prostorni kut dvaju vrtloga. Energijske jednadžbe bez dijeljenja normom su primarne. Obrat u↦−u mijenja znak kubnog prijenosa u jednom stanju, ne znači vremensku reverzibilnost viskoznog toka.

## 3. Oštri rep i životni vijek
v=P_{<K}u, w=P_{≥K}u, F_K=||w||²/2.
F_K'=J_gen+J_comp−ν||∇w||²,
J_gen=−<w,(v·∇)v>, J_comp=−∫wᵀS_v w.
D_ex=ν(||∇w||²−K²||w||²)≥0. Efektivni izvor N_K=J_gen+J_comp−D_ex.
F_K(t)=exp(−2νK²(t−s))F_K(s)+∫_s^t exp(−2νK²(t−r))N_K(r)dr.
Vrijedi i pri F_K=0. Za τ=1/(νK²) prethodna zaliha dobiva faktor e^(−2), ne nužno cijela energija (novi izvor može nadoknaditi gubitak).
Za l=P_{<K/2}u, h=P_{[K/2,K)}u, v=l+h, g_K=−P_{≥K}P[(v·∇)h+(h·∇)l]. Interakcija l·l ne stvara frekvenciju ≥K. Postojeći rep može rasti i kad g_K=0.
LIFETIME13 amplitude i potpisani impuls ostaju ekvivalentna dijagnostika gdje je ||w||>0; na nulama raditi s energijom ili normnom integralnom ogradom.
TAIL-POOL09 i FIELD-3-0 imaju uvjetne kriterije nastavka preko repa ili potpisanog rada. Njihove konstante ne prenositi između normnih konvencija; potrebna je uniformna kontrola svih dovoljno velikih K, svih relevantnih vremena. Konačni uzorci ili konačna E ne dokazuju premisu.

## 4. Glatki rez s komplementarnim filtrima
Neka su L,M realni samoadjungirani Fourierovi množitelji s L²+M²=I i L(0)=1. v=Lu, F=||Mu||²/2=E−||v||²/2. Σ=L(u⊗u)−v⊗v, S_v=sym∇v. Filtrirana NS: v_t+(v·∇)v=−∇Lp+νΔv−divΣ.
J=−∫Σ:S_v=−∫devΣ:S_v, F'=J−ν||∇Mu||². Izotropni dio nestaje jer tr S_v=0. Za opći spektralni filtar Σ nije nužno pozitivno semidefinitan. Pozitivnost ni spektralnu prazninu ne pretpostavljati automatski.

### Udaljeni modovi (komplementarno, za filtar M s nulom do K)
M=0 za |k|≤K, linearno raste do 1 na 2K; a=P_{<q}u, b=u−a, q≤K/2. V=Mu.
M[(u·∇)u]=(a·∇)V+R+M[(b·∇)b],
R=[M,a·∇]b+M[(b·∇)a].
Prvi član ima nulti rad. Uz L_a=(2π)^(-3/2)∫|k||â(k)|dk za unitarnu Fourierovu transformaciju, ||R||₂≤(3+q/K)L_a||P_{≥K−q}u||₂; slijedi iz potpore konvolucije i Lipschitzove konstante M. Za q=√(K₀K) normalizirani amplitudni impuls R na viskoznom prozoru nestaje poput K^(−1/4) koristeći E≤E₀. Posredan učinak a nije uklonjen.
Za b=c+d, d=P_{≥H}u, H>4K, c=b−d, definirati J_b=−<Mb,M[(b·∇)b]>, J_c analogno. Integriranje po dijelovima i B(b,b,b)=0 daju J_b=−∫(b⊗b):∇[(I−M²)b]. Budući da (I−M²)b=(I−M²)c i ima potporu ispod 2K, svaki dodatni par s d traži drugog moda iznad H−2K. Za A_K=||∇(I−M²)b||∞ (Frobeniusova norma) vrijedi
|J_b−J_c|≤2A_K||P_{≥H−2K}u||².
Višak disipacije filtriranog repa D_ex=ν(||∇V||²−K²||V||²)≥ν[(H−2K)²−K²]||P_{≥H−2K}u||².
Ako 2A_K≤θν[(H−2K)²−K²], θ<1, onda |J_b−J_c|≤θD_ex. Bernstein daje A_K≤C√E₀ K^(5/2). Može se izabrati dovoljno velik H iz E₀,ν,K; raspon preostalih međuskala i dalje raste s K. Ova ograda nije zatvaranje kaskade. Ne primjenjivati je bez promjene na Gaussov filtar.

## 5. Gaussov filtar: energija kao funkcija skale i vremena
Novi primarni prikaz za fizikalnu sintezu. H_σ=exp(σΔ/2), v_σ=H_σu, E_σ=||v_σ||²/2, F_σ=E−E_σ. σ ima jedinicu L². Komplement M_σ=(I−H_σ²)^(1/2), nema strogu donju frekvenciju. Σ_σ=H_σ(u⊗u)−v_σ⊗v_σ, S_σ=sym∇v_σ.
Pozitivna normalizirana toplinska jezgra ⇒ Σ_σ je kovarijanca i pozitivno semidefinitan tenzor. ∫trΣ_σ=2F_σ. U svojstvenoj bazi S_σ vrijedi Π_σ=−Σ_σ:S_σ=−Σ_i λ_i a_i, a_i≥0, Σ_i λ_i=0. J_σ=∫Π_σ. Nema povlaštene prostorne osi; potpisani prijenos ima oba smjera.
∂σ E_σ=−||∇v_σ||²/2. Zato
∂t E_σ−2ν∂σ E_σ=−J_σ,
E_σ(t)=E_{σ+2ν(t−s)}(s)−∫_s^t J_{σ+2ν(t−r)}(r)dr.
F_σ'=J_σ−ν(G−||∇v_σ||²).
Ovo je egzaktni viskozni pomak parametra skale, ne putanja materijalne čestice. Za σ=K^(−2) vrijedi F_σ≥(1−e^(−1))F_K iz Parsevalova identiteta.

## 6. Novi izvod: tenzor kovarijance iz gradijenta, bez dodatnog postulata
Označimo A_r=Σ_j (∂_j v_r)⊗(∂_j v_r)=∇v_r (∇v_r)ᵀ. Diferencirajmo definiciju Σ_σ po σ, koristimo ∂σ H_σ=ΔH_σ/2 i Laplaceovo pravilo produkta:
∂σ Σ_σ−(1/2)ΔΣ_σ=A_σ, Σ_0=0.
Duhamel u varijabli σ:
Σ_σ=∫_0^σ H_{σ−r} A_r dr.
To daje pozitivnost i trag bez nove konstitutivne jednadžbe. Samoadjungiranost H i H_{σ−r}S_σ=S_{2σ−r} daju ključni potpisani prijenos:
J_σ=−∫_0^σ ∫ A_r:S_{2σ−r} dx dr.
Tako se sva geometrija napajanja računa iz filtriranih gradijenata jednog punog polja. Nije potrebno neovisno evoluirati Σ, pretpostavljati empirijski zakon faze ili uvoditi elastičnu energiju. Ova relacija je egzaktna, ali nije skalarno zatvaranje iz samog E_σ.
Dodatno: −2F_σ||λ_max(S_σ)||∞≤J_σ≤2F_σ||−λ_min(S_σ)||∞. Preciznija lokalna verzija zadržava trΣ_σ kao težinu. Iz energije i Cauchy–Schwarza na R³ slijedi ||∇v_σ||∞≤√3/(4π^(3/4))√(2E₀) σ^(−5/4) uz unitarnu Fourierovu transformaciju. Ta gruba ograda je singularnija od viskozne stope ~ν/σ, pa sama ne osigurava dominaciju viskoznosti na sitnim skalama. Sljedeća meta je potpisani rad A_r:S_{2σ−r} u pomičnom vremenskom prozoru, uz zadržavanje viška disipacije.

## 7. Torus: fizikalni primjer, ne dokaz za R³
Razlikovati ukupnu E, energiju poremećaja Eδ=||u−U||²/2, prostorno lokalnu Eφ i spektralni rep F. Za dva glatka toka s istim uvjetima, w=u−U:
Eδ'=−∫wᵀS_U w−ν||∇w||² (uz isti Brinkmanov zid dodati −η^(−1)∫χ|w|²).
Poremećaj može rasti na račun osnovnog toka iako ukupne energije padaju. E(u)−E(U)=Eδ+<U,w>. TORUS26 koristi penalizirani zid, LOOP27 vrh poremećaja nije prostorno konvergirao. Ne poistovjetiti povratak energije s obilaskom čestice. U idealnom fiksnom no-slip kanalu E≤E₀exp(−2νλ₁t) na intervalu postojanja. Na T³ vrijedi analogno za nultu sredinu, na R³ nema univerzalne pozitivne spektralne praznine. LOCAL25 egzaktni prstenasti azimutalni mod nije opća toroidalna DNS.

## 8. Nova reproducibilna provjera (izvršeno lokalno)
[Python kod](../evidence/FIELD-GAUSS-SCALE01/audit.py). Pokrenuti python audit.py uz NumPy. Šest integracija, T=.1, ν=.04, σ=.12, N=24/32, dt=.005/.0025. Dva fiksna početna trigonometrijska polja: FIELD-3-0 b−εw i nasumična superpozicija solenoidalnih modova |k|≤3 (seed 381045), isti modovi na obje mreže. Puni konvektivni nelinearni operator + Leray + RK4, strogi komponentni rez |k_j|<N/4 kako bi se kvadratni produkti računali bez aliasinga i izvan zadržanih modova. Dvanaest Gauss–Legendre čvorova po σ, trapezna vremenska kvadratura. Uzorci t=0,.05,.1 za tenzorske provjere.

| Početak | N | dt | E(T) | F_σ(T) | J_σ(T) | defekt karakteristike |
|---|---:|---:|---:|---:|---:|---:|
| FIELD-3-0 | 24 | .005 | .5560371500853077 | .08768972098620831 | .002811642798112536 | 8.09071e−9 |
| FIELD-3-0 | 24 | .0025 | .5560371500852103 | .08768972098619149 | .002811642798146706 | 2.02269e−9 |
| FIELD-3-0 | 32 | .0025 | .5560371500852108 | .08768972098619165 | .002811642798146684 | 2.02269e−9 |
| random | 24 | .005 | .48296578570278625 | .18325895421576865 | .007351169399245878 | 4.51076e−8 |
| random | 24 | .0025 | .48296578569915727 | .18325895421408078 | .00735116940147788 | 1.12772e−8 |
| random | 32 | .0025 | .48296577450734895 | .1832589230307063 | .007350419450644454 | 1.12877e−8 |

Maksimumi nad 18 snimki: trag kovarijance 4.45e−16; filtrirana energetska bilanca 1.65e−17; rekonstrukcija Σ iz A_r 2.34e−15 (maksimalna komponentna greška); potpisani integral rada preko skala 1.05e−17. Najmanja svojstvena vrijednost kovarijance na uzorcima >.00158. Na istoj mreži prepolovljeni dt smanjuje defekt karakteristike ~4× (trapezna kvadratura). Na random polju J(T) se između N24 i N32 razlikuje relativno ~0.0102%; F ~0.000017%. Ne tvrdi se stroga prostorna konvergencija, niti se ti defekti odnose na kontinuumski PDE. Prvi neispravni pilot random generatora iz fizičkih mreža odbačen je za usporedbu rezolucija jer nije čuvao iste koeficijente; završni generator to ispravlja.
Arhivske brojke iz ranijih zapisa nisu nove neovisne provjere. Veliki arhivski raw 96³–384³ u ovom ciklusu nije ponovno preuzet, nema novih CI ni native Core izvršenja. Prethodna izvješća i PDF ostaju izvor svojih vlastitih rezultata.

## 9. Smjer za nastavak i reviziju dokumenta
1. Primarni opis: NS → energija/kovarijanca → geometrijski potpisani rad → viskozna memorija → životni ciklus.
2. Oštri rep i kompaktni glatki rez koristiti za dokazne ograde; Gaussov filtar za egzaktni pozitivni tenzor i spajanje prostorne skale s vremenom.
3. Na spremljenim istim početnim modovima testirati komponente A_r:S_{2σ−r} kroz pune prozore, negativne kontrole faza, već napunjeni rep i slabije ν. Kontrolirati rezidual i visoke derivacije; ne ocjenjivati samo E.
4. Izvesti uniformnu kritičnu ogradu iz početnih podataka (otvoreno), ne iz buduće izmjerene putanje.
5. U glavnom PDF-u razlikovati standardne NS identitete, nove kombinacije, numeričke provjere i otvorene premise; bez tvrdnje da je globalna regularnost dokazana. Literatura za kasniji pregled: Eyink/Aluie, Localness of energy cascade in hydrodynamic turbulence; filtrirani stres i toplinski semigroup. Ovaj zapis ne utvrđuje prvenstvo.

