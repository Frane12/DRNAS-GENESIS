# DRNAS — globalni rječnik početnog oblika, intenziteta i prognoze
30.12.2026. **Egzaktne sličnosti i robusne klase pune NS dinamike; globalna regularnost OTVORENA.**
Nastavak PHASE_REACHABILITY_COVER.md i AXISYMMETRIC_GLOBAL_PHASE_CLASS.md. R³, ν>0, bez sile, U=||u||₂², Z=||∇u||₂², A=||Lu||₂², L=−Δ, N(u)=−Π[(u·∇)u]. Svi izvodi vrijede na stvarnom glatkom prefiksu.

## 1. Potpuni početni bezdimenzijski objekt
Za svaki nenulti dopušteni u₀ ∈ H^s_σ(R³), s>5/2, stavimo
a=√U₀, ℓ=√(U₀/Z₀), R=a/(ν√ℓ)=(U₀Z₀)^(1/4)/ν.
Z₀>0 jer nenulto L² polje ne može biti prostorno konstanta. Definiramo f(y)=ℓ^(3/2)u₀(ℓy)/a. Tada ||f||₂=||∇f||₂=1. Nulti fluid je zasebna trivijalna klasa.

**Ovo je početno normiranje, fiksno kroz cijeli prefiks.** Ne redefiniramo sat ili duljinu tijekom prognoze. Točna rekonstrukcija
u(t,x)=aℓ^(−3/2) v(s,x/ℓ), s=νt/ℓ²,
daje
v_s=−Lv+R N(v), div v=0, v(0)=f.
Leray čuva puni tlak; nema filtriranja ili promjene NS zakona. Obratno, svaka takva stvarna normalizirana putanja rekonstruira istu fizičku putanju do njezina maksimalnog vremena.

Stoga je potpuni bezdimenzijski početni objekt (R,f). Ako su ta dva objekta jednaka do fiksnih prostornih izometrija (Qf(Qᵀ(y−y₀)), Q ortogonalan), jedinstvenost daje točno jednaku bezdimenzijsku putanju do maksimalnog vremena; fizičke se skale rekonstruiraju. To vrijedi i za različite fizičke ν kad R,f ostanu isti. Ne tvrdi se obrat da identičan pojedinačni opažaj implicira isti oblik. Zajednički spektar, U,Z,R bez potpisane geometrije nisu dovoljni, kao što dokazuju egzaktni Gaussovi sign-twin primjeri.

## 2. Univerzalna vremenska zabrana, neovisna o početnom obliku
U ovom satu za svaki početni oblik i R vrijedi egzaktno
d||v||₂²/ds = −2||∇v||₂²,
||v(0)||₂²=||∇v(0)||₂²=1.
Dakle na svakom regularnom prefiksu S,
∫₀ˢ Z_v(σ)dσ≤1/2.
Za svaki q>0, ukupna duljina vremena sa Z_v≥q iznosi najviše 1/(2q), uključujući sve reaktivacije, jer q·meas{Z_v≥q}≤∫Z_v. Ne brojimo isti energetski gubitak dvaput.

Posebno, ako Z_v′(0)>0 i putanja postoji glatko kroz s=1/2, onda postoji 0<b<c<1/2 tako da Z_v(b)>1>Z_v(c). Ako bi Z_v≥1 za čitav interval, strogi početni rast daje ∫₀^(1/2) Z_v ds>1/2, kontradikcija. Bezdimenzijska gornja granica trajanja prve neprekidne aktivacije iznad početne Z ne ovisi o R, spektru, smjeru, obliku ili broju vrtloga. Na fizičkom satu je ℓ²/(2ν)=U₀/(2νZ₀). 

Jedna te ista formula može se primijeniti na proizvoljan stvarni kasniji rez t₀ s njegovim stvarnim U,Z; ne slijedi da svaki rez ima novu neovisnu energetsku rezervu. Za zbrajanje više epizoda mora se koristiti originalna fizička bilanca s disjunktnim intervalima. Povrati mogu biti proizvoljno brojni i kratki; ova formula ne ograničava broj rastućih rekorda niti jamči preživljavanje prve satnice.

## 3. Egzaktni potpisani odgovor na cijeloj zraci intenziteta
Za glatki f neka P(f)=⟨Lf,N(f)⟩. Na nultom rezu normalizirani odgovor je
Z_v′(0)/2=R P(f)−A(f).
Ovo je potpuni fizikalni potpis prvog izvoda, ne tvrdnja da ostali funkcionali ili kasniji izvodi imaju isti znak.
- P(f)≤0: svaki R≥0 daje strogi početni pad, A(f)>0.
- P(f)>0: egzaktni prag R_c=A(f)/P(f); ispod njega pad, iznad rast, na njemu prvi izvod nula.
Cijela zraka f fiksno, R proizvoljno, obuhvaćena je ovim potpisom. Za proizvoljnu konfiguraciju primjenjuje se isti zakon, ne zahtijeva poseban model. U slučaju nule ne dijelimo s nulom.

Za zahtjev za sljedeći potpis uvedi F_R(f)=−Lf+RN(f)=g_R i puni drugi izvod
Z_v″(0)/2 = ||∇g_R||₂² + ⟨Lf, −Lg_R+R DN(f)[g_R]⟩.
Razvoj po R daje C₀+R C₁+R² C₂ s
C₀=2||L^(3/2)f||₂²,
C₁=−3⟨L²f,N(f)⟩−⟨Lf,DN(f)[Lf]⟩,
C₂=||∇N(f)||₂²+⟨Lf,DN(f)[N(f)]⟩.
DN(f)[h]=−Π[(f·∇)h+(h·∇)f]. Niti jedan miješani tlačno-transportni član nije uklonjen. Na R_c treba provjeriti cijelu ovu kontrakciju. Nema pretpostavke globalne konveksnosti ili univerzalnog predznaka C₂.

## 4. Jedna stroga prognoza za cijelu klasu oblika I intenziteta
Uzmimo glatku referencu w(s), 0≤s≤T, jedan R_* i puni rezidual r_*=w_s+Lw−R_*N(w). Uzmi interval 0≤R_-≤R≤R_+, R_+>0, δ=max(|R_−−R_*|,|R_+−R_*|). Za stvarni lokalni v i h=v−w:
h_s+Lh=R[DN(w)h+N(h)]−r_R, r_R=r_*+(R_*−R)N(w).
Dakle promjena intenziteta dolazi iz istog bilinearnog operatora, nije dodatna fizička sila u stvarnom fluidu.

Uzmimo b=R_+||S(w)||_{∞,op},
B=R_+[2||∇w||_{∞,op}+C_S||∇²w||₃],
ρ=||r_*||₂+δ||N(w)||₂,
K=C_S^(3/2). Kao u ROBUST_BASIN_REACHABILITY.md, za sve početne promjene ||h₀||₂≤d, ||∇h₀||₂≤e slijede zajednički enclosures
D(s)=exp(∫₀ˢb)[d+∫₀ˢ exp(−∫₀^q b)ρ(q)dq],
E(s)=exp(2∫₀ˢB)[e²+2∫₀ˢ exp(−2∫₀^q B)ρ(q)²dq],
uz bootstrap
R_+ K(D(T)²E(T))^(1/4)<1/2.  (I_R)
Dokaz: kinetički saldo −R⟨h,S(w)h⟩−⟨h,r_R⟩, gradijentni saldo ≤B Z_h+R K(U_h Z_h)^(1/4) A_h+(1/4)A_h+ρ². Pod (I_R) ostaje A_h/4 na lijevoj strani enstrofijske bilance Z_h′/2; isti bootstrap kao izvorni dokaz, H¹ kriterij nastavka. D,E su ograde pogreške, nisu dodatna fizička disipacija. Sve klase imaju zajednički dokazani glatki prefiks kroz T bez pretpostavljanja stvarne budućnosti.

Sada za svaki njihov član
L_Z(s)=max(0,||∇w(s)||₂−√E(s)) ≤ √Z_v(s) ≤ ||∇w(s)||₂+√E(s)=H_Z(s).
Bilo koja stroga fazna nejednakost iz PHASE_REACHABILITY_COVER.md certifikabilna je ovim jednim parom funkcija, ne po pojedinačnim konfiguracijama. Na primjer, za normalizirane početne članove, L_Z(b)>1 i H_Z(c)<1 dokazuju zajednički rast-povrat. Ako je T≥1/2 i L_Z(b)>1 za b<1/2, pozitivna margina tog presjeka zajedno s energijom daje barem jedan pad ispod 1 u (0,1/2), ne nužno poslije istoga b. Za zaključak da pad dolazi poslije b, dovoljno je još dokazati da Z_v≥1 sve do b (nije potrebna monotonost), ili izravno H_Z(c)<1 za c>b.

**Terminalni zakon:** Ako još
(||w(T)||₂+D(T))(||∇w(T)||₂+√E(T)) < 1/(4K² R_+²), (II_R)
svaki član ulazi u siguran bazen vlastitog R i glatko se nastavlja zauvijek. Za R=0 to je toplinska evolucija. Isti fizički bazen u prethodnom skaliranju, ne nov energetski kriterij.

**Obuhvatnost:** svaki stvarni regularni prefiks pri R=R₀>0 i obliku f koji ima strogi otvoreni fazni događaj u C([0,T];H¹) pripada nekoj takvoj klasi, otvorenoj u (R,H¹) relativno na dopuštene oblike. Aproksimiramo stvarni prefiks referencom s punim rezidualom→0 kao u EXHAUSTIVE_CERTIFICATE_COVER.md, odaberemo R_*=R₀ ili racionalno blizu, δ→0 (||N(w)||₂ ostaje omeđen), d,e→0, te dobivamo D(T),√E(T)→0. Stroga margina događaja ostaje. Ako član jest globalno regularan, odaberemo T nakon strogog ulaska u njegov siguran bazen, R_+→R₀, pa prolazi i (II_R). To je egzaktno proširenje općeg pokrova na variranje intenziteta, geometrije i fizičkih skala. Ne daje certifikat za hipotetski singularni prefiks preko njegova T_max.

## 5. Direktni ulazni algoritam bez podataka poslije t=0
Za svaki f dovoljno glatkog H^s uzme se cijeli kompaktni interval R izvan točke R_c, s marginom m=inf_R|RP(f)−A(f)|>0 i jednim predznakom. Za svako R u njemu razvijamo **istu polinomsku referencu u parametru**, ne pojedinačna simulacijska polja:
w_R(s)=f+s g_R, g_R=−Lf+R N(f).
Puni rezidual
r_R(s)=s[Lg_R−R DN(f)[g_R]]−R s²N(g_R).
Za 0≤s≤1, bira se konačna uniforme C s ||r_R(s)||₂≤Cs: funkcije koeficijenata su polinomi u R na kompaktnom intervalu, sve norme iz početnog f i punog prostornog operatora. Bira se i zajedničko b*,B* za sve reference. Uz d=e=T², imamo D(T)=O(T²), √E(T)=O(T^(3/2)), uniformno u R. Za dovoljno mali T prolazi (I_R). 

Budući da ||∇w_R(T)||₂²=1+2[RP(f)−A(f)]T+||∇g_R||₂²T², zajednički strogi potpis reference je reda T, veći od O(T^(3/2)) pogreške. Slijedi zajednički dokaz rasta ili pada Z_v(T) u odnosu na početno Z_v(0) za sve R iz intervala i sve dopuštene početne perturbacije u H¹ radijusima d,e. Kod normaliziranih f članova Z_v(0)=1; za ostale primjenjujemo obje ograde. Nije nužno da perturbirani članovi imaju isti izvod u t=0. Svaki pojedini R s nenultim prvim potpisom pripada barem jednom ovakvom intervalu. R_c ne smije biti izrezan iz opće teorije.

Za R=R_c, ako je drugi izvod nenula, koristi kvadratni jet w_R=f+s g_R+s²/2[−Lg_R+R DN(f)g_R]. Njegov puni rezidual je O(s²). D(T)=O(T³), √E(T)=O(T^(5/2)) uz d=e=T³, dok je strogi potpis gradijentnog kvadrata reda T². To opet daje certifikabilni endpoint događaj. Viši jetovi: za glatki f, h₀=f,
(j+1)h_{j+1}=−Lh_j+R∑_{i=0}^j B_N(h_i,h_{j−i}),
B_N(a,b)=−Π[(a·∇)b].
h_j su polinomi u R stupnja do j. Jet reda m ima puni rezidual O(s^m) (ako početno polje ima potrebne prostorne norme), enclosures s √E(T)=O(T^(m+1/2)) uz e=d=T^(m+1). Ako je prvi nenulti Taylorov koeficijent Z reda ≤m, stroga fazna margina nadjača pogrešku. Svi nulti koeficijenti do nekoga reda znače UNKNOWN; ne pretpostavljamo analitičnost u t=0 i ne zaključujemo jednakost budućnosti iz beskonačnog formalnog jeta. Na grani s malom nelinearnošću jake ograde mogu dokazati sigurni bazen, a drugdje prognoza mora nositi stvarnu punu povijest.

## 6. Provjereno i otvoreno
Algebra normalizacije, oba izvoda, energetska satnica i rezidualni bootstrap ovdje su analitički provjereni. Konkretni C,b*,B*, numerički radijusi i intervali za proizvoljan ulaz nisu implementirani kao računalni intervalski verifikator. Ne iznosi se tvrdnja o novosti metode a posteriori stabilnosti (raniji primarni izvori u PHASE_REACHABILITY_COVER.md). Preostaje univerzalno dokazati ulazak cijelog dopuštenog prostora u siguran bazen prije gubitka glatkoće, ili naći stvarni kontraprimjer. Svi stari FAIL ostaju, ¾D₃ netaknuto.
