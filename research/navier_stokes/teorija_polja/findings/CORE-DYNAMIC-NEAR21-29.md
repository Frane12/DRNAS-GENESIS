# CORE-DYNAMIC-NEAR21–29 — spektralni rad, životni vijek, donori i koherencija
13.12.2026. Nastavlja [NEAR18](CORE-DYNAMIC-NEAR18.md) i [NEAR19–20](CORE-DYNAMIC-NEAR20.md). Egzaktne relacije za dovoljno glatki neforsirani nestlačivi NS (ν>0 osim Euler kontrole), na R³ uz dovoljan raspad ili T³. Brojčani pokusi su periodički, konačnomrežni Galerkin/RK4 ili posebna invariantna klasa; bez univerzalnog admissiona, R³ OPEN. Ovaj zapis čuva sažetke i provenijenciju lokalnih izlaza, ne cjelovite JSON datoteke.

## NEAR21 — zajednička dyadička ograda
J_K=B_K q'_K, F_K=∫[J_K]_+ dt. Iz komplementarnog multiplikatora M_K iz NEAR20 (potpora |ξ|<2K, |M_K|≤1), razlaganja na disjunktne dyadičke pojaseve P_j, d_j=||∇P_j u||₂, Bernstein i Hölder daju F_{2^k}'/2^{k/2}≤C||u||₃² Σ_{j≤k+O(1)}2^{(j-k)/2}d_j (F' označava trenutačni pozitivni rad). Young l¹*l², Minkowski i ||u||₃²≤C||u||₂||∇u||₂ (na T³ nulta sredina) daju Σ_k F_{2^k}²/2^k≤C E₀³/ν². Stoga F_{2^k}/2^{k/2}→0; ne slijedi F_K→0. Deset lokalnih N24/N32 putanja, 610 vremenskih snimki; široka ograda, jaka uzbuda osjetljiva na rez. Izlazi near21_n24.json, near21_n32.json.

## NEAR22 — stvarni potpisani prijenos
H_r=||P_{≥r}u||₂²/2, Π_r=<P_{≥r}u,N(u)>, D_r=ν||∇P_{≥r}u||₂². H'_r=Π_r−D_r. W_K=clip((|ξ|²−K²)/(3K²),0,1). Layer-cake daje J_K=(3K²)⁻¹∫_{K²}^{4K²}Π_{√s}ds−q_KΠ_{K/2}−B_K D_K, D_K je normalizirana selektivna disipacija iz NEAR18, ne D_r. Za regularni interval ∫Π_r dt→0 zbog repova energije i integrirane disipacije; ne tvrdi nestanak pozitivnog rada. Devet integracija, 324 vremenska uzorka, rezidual identiteta oko 9.44e−16; fazni obrat mijenja prijenos. Skaliranje uλ(x,t)=λu(λx,λ²t) na R³ daje Eλ=E/λ, trajanje τ/λ², trošak E/λ. Konačna energija ne isključuje hipotetski niz sve manjih ciklusa.

## NEAR23–24 — nepovratni trošak zatvorenog ciklusa
Za H_r(t₁)=H_r(t₀), ∫[Π_r]_+−∫[−Π_r]_+=∫D_r≥2νr²∫H_r. Za nepreklapajuće cikluse na istoj skali Σ h_i τ_i≤E₀/(2νr²) ako H_r≥h_i tijekom i-tog ciklusa. Nema univerzalnog pozitivnog minimuma energije ili trajanja.
NEAR23: šest integracija posebnog 2,5D polja u=(0,2exp(−νt)cos x,w(x,y,t)); udjeli disipacije ciklusa za ν=0,.0001,.001,.005,.01 približno 0%,.54%,5.24%,23.41%,42.92%; Euler negativna kontrola, ne opći 3D dokaz.
NEAR24: 11 integracija slučajnih solenoidalnih 3D polja; 6055 uzorkovanih disipativnih ograda, max integralni rezidual ~1.52e−6. Seed3 r=3, ν=.025: odabrani zatvoreni ciklus N48 dt=.01 gubi 98.1716% pozitivnog prijenosa; N24 dt=.02:98.1593%, N32 dt=.02:98.1715%, N32 dt=.01:98.1708%. To je rafiniranje jedne dijagnostike, ne svih polja niti univerzalni gubitak ciklusa. Arhiv near24_full3d_evidence.zip.

## NEAR25 — trajanje obnove i granica troška
a=P_{<r}u, b=P_{≥r}u. |Π_r|≤||∇a||∞||b||₂(||a||₂+||b||₂)≤C r^(5/2) E₀√H_r (R³ Bernstein; T³ r≥1 uz odgovarajuću konstantu). Za porast h₀→h₁, τ≥2(√h₁−√h₀)/(C r^(5/2)E₀); ∫D_r≥4ν(h₁^(3/2)−h₀^(3/2))/(3C E₀√r). Izvod druge ograde koristi (H^(3/2))'≤(3/2)C r^(5/2) E₀ H; vrijedi i uz nemonotonost između krajeva. Za vremenski nepreklapajuće obnove na raznim skalama Σ (h₁^(3/2)−h₀^(3/2))/√r≤3C E₀²/(4ν). Ne zatvara beskonačan niz skala. Lokalni audit NEAR24: 6055 uzoraka i 40 ciklusa/obnova; široke granice, bez nove integracije.

## NEAR26–27 — fizičko napajanje i memorija
H'_r=<b,P_{≥r}N(a)>−∫b·(b·∇)a−D_r. Advekcija b poljem a i samoadvekcija b se poništavaju. N(a)=−P_Leray(a·∇a). Izravni donor p=P_{≥r}N(a), f=||p||₂; y=||b||₂; σ=−∫b·(b·∇)a/y². Za y>0, y'≤f−(νr²−σ)y. Integrirajući faktor daje y(t)≤y(0)exp(−∫κ)+∫₀ᵗ f(s)exp(−∫ₛᵗκ)ds, κ=νr²−σ, uz integrabilne koeficijente i tretman nula.
l=P_{<r/2}u, d=a−l. P_{≥r}N(l)=0 po Fourierovoj potpori. Stoga f≤L||d||₂, L=r||â||₁+|||ξ|l̂||₁, za Fourierovu konvoluciju (normalizacija u C). ||d||₂²=y_{r/2}²−y_r². Ako κ>0 i H_r/H_{r/2}>L²/(L²+κ²), slijedi H'_r<0. Ne slijedi pad samog omjera. NEAR26: 6 integracija, 432 uzorka; max defekt bilance 1.11e−16. NEAR27: 6 integracija, 432 uzorka; gruba donja/upper predikcija ne prepoznaje 73 opažena pada, potpisana oštrija prepoznaje 59 od 73. Koristi dijagnostike istog polja, ne neovisnu prognozu.

## NEAR28 — negativna kontrola učinkovitosti
Za y,f,L||d||₂>0, γ=<b,p>/(yf), η=f/(L||d||₂), κ_eff=(D_r+∫b·(b·∇)a)/y². Egzaktno y'=γη L||d||₂−κ_eff y, |γ|≤1, 0≤η≤1. Nule treba obraditi nedijeljenim energetskim identitetom. Oštrija ograda f≤||â||₁||∇d||₂+|||ξ|l̂||₁||d||₂ slijedi iz a·∇a=l·∇l+a·∇d+d·∇l.
U namjerno fazno usklađenom polju s istim Fourierovim oblikom na r=2,4,8 η≈.09651277 pri t=0; dakle prethodno opaženi pad η u slučajnim poljima nije univerzalan. 4 vremenske integracije + 2 početne evaluacije do N96, 106 uzoraka. Na r=2, T=.1, H₀=.02, pozitivna faza H_T≈.02824997, negativna ≈.01207575. Gornja ograda kapaciteta uža 29.29% u konstruiranom primjeru. Nije dokaz da se koherencija mora gubiti s K.

## NEAR29 — egzaktna evolucija usklađenosti
Novi izvod 13.12.2026. Definiraj e=b/y, h=p/f, γ=<e,h>, y=||b||₂, f=||p||₂, za y,f>0. Iz NS, b_t=P_{≥r}u_t, a_t=P_{<r}u_t, p_t=−P_{≥r}P_Leray[(a_t·∇)a+(a·∇)a_t]. Stoga
e_t=(I−e⊗e)b_t/y, h_t=(I−h⊗h)p_t/f,
γ'=⟨e_t,h⟩+⟨e,h_t⟩,
|γ'|≤√(1−γ²)(||e_t||₂+||h_t||₂).
Kut θ=arccos γ ima |θ(t)−θ(s)|≤∫ₛᵗ(||e_t||₂+||h_t||₂)dv (sferna udaljenost/nejednakost trokuta, uključujući ±1). Ovo ograničava koliko se brzo koherencija može promijeniti; ne daje donju granicu dekoherencije. Ako γ(0)=1, γ'(0)=0, γ''(0)=−||e_t(0)−h_t(0)||₂² kada su dovoljno glatki. Za trajni negativni znak γ(0)=−1 analogno γ''(0)=||e_t(0)+h_t(0)||₂². Usklađeni donori mogu se održati; nema dokaza da gube koherenciju dovoljno brzo.
Novi lokalni pokusi: 4 integracije iz NEAR28 početne obitelji r=2, amp=1, T=.2, bez slučajnih novih početnih polja; 104 snimke. Početno E=.525625,H=.02.
| N | dt | ν | faza | γ(T) | E(T) | H(T) | promjena kuta | integral gornje brzine |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|24|.01|.025|+1|.9926059905506945|.5140791627079355|.037301315267890614|.12168105320324497|.12442101991306703|
|32|.005|.025|+1|.9926059905234098|.5140791627043889|.03730131526856242|.12168105342803082|.12441396647919085|
|24|.01|.025|−1|−.9809859085095074|.514719293018039|.00621515092258613|.19531848268687657|.1975340648390653|
|24|.01|.1|+1|.9935502123143368|.48119170445635784|.03141855653176121|.11363743158700862|.11619729280055843|
Min točkaste slack −3.44e−16 (zaokruživanje). Max razlika centrirane FD procjene γ' i egzaktno evaluirane γ' na N32 + fazi 1.475e−5; N24 5.611e−5. Integrali trapezni, bez intervalnog certifikata. N i dt istodobno mijenjani. Stvarni rezultat: γ ostaje .9926 nakon T=.2, dok H raste ~86.5% uz pad E. Viša ν ne mora smanjiti γ; smanjuje H u ovom primjeru. Cilj dalje: kontrolirati zajedničko usmjereno napajanje γf i donorsku energiju kroz vrijeme, ne pretpostaviti univerzalni pad γ ili η. Testirati neovisne slučajne 3D polja, unaprijed napunjene visoke modove, neovisno N/dt rafiniranje.

## Provenijencija lokalnih podataka
SHA256 (lokalno pročitane datoteke, ne tvrdnja da su binarni izlazi ovdje učitani):
- near21_test.py 2cd3099c66b875e9ee46df19f500dc235164e038c105fd0803efbb5facb59939
- near22_physics.py bd6d3dc81911be3b1da6cc50e07868c5d96163f5c64b6f6fb0fe8f2a6b842de5
- near23_cycle.py 789a2ccce533f507783cc2f307d5b601e31535dbfcc5642af35d15960ca32281
- near24_full3d_evidence.zip 48fd070c487584ec7c3b92caf33417a5fe7b299476d47386fada60844df70ce3
- near25_cycle_audit.py 4b423cdf02cf3221f0eee4183973b1ee9497dd7a2b6e840c8217c36328198929
- near26_donor.py 26221fbfbb99cf91d6ba2aa08c85f8dfbe3c17d289681f2835151816a7e3e415
- near27_chain.py 1784d5ce8c8579e482178444e85daa1fc9b1c6d748c476f76651e47804308334
- near28_eta.py 00e8f6e12d4fb7e39d117a7c1a79e66b9613350a33ae7f1797e8f85aeac5e0d2
- near28_eta.json a98321847e43ac0011dc7e338b63c8632428b62db736024236756ca61e0bdc55
- near29_alignment.py b496858fc51fb2a81616969177d1df4b2d915dfc8328ff0584da5aa026887fe0
- near29_alignment.json 3e0fe72de3b15d4f26bcb055f1ac6251c567eeffc2ba15f0efd3138c890bd1e4
Nema nove native CORE provjere, nema izmjene PDF-a, nema globalnog teorema.
