# PERTURBATION-ALIGNMENT-01 — orijentacija, spektar i obnova
11.12.2026. | EGZAKTNI IDENTITETI uz glatkoću; NUMERIČKI PILOT; otvoren opći budžet.
 
## Konvencije i dokaz
Na R³ (uz odgovarajuće opadanje) ili torusu uzmimo glatka solenoidalna rješenja u,v neforsiranog NS, iste viskoznosti ν>0. w=v-u, W=||w||₂²>0, n=w/√W, L=Leray. A0=∇u, S=sym A0, Ω=skew A0. Točna razlika: w_t=H w+J w, gdje H=νΔ-L S, J=-L[(v·∇)+Ω], na solenoidalnom prostoru. H simetričan, J antisimetričan za zamrznuti trenutak. Ne zanemariti nelinearni w·∇w: uključen je u v.
 
a=-<n,S n>, m=||∇n||₂², g=(log||w||₂)'=a-νm. n_t=(H-g)n+Jn. Zato g'=A+B+C, A=2||(H-g)n||₂²≥0, B=2<(H-g)n,Jn>, C=-<n,S_t n>. R=-(B+C)/A kada A>0; R>1 znači usporavanje stope rasta, ne nužno gašenje perturbacije. g=0 zaseban prag. 
m'=2<(-Δ-m)n,-L(v·∇n)>+2<(-Δ-m)n,-L(n·∇u)>-2ν(||Δn||₂²-m²). Posljednja varijanca nenegativna. Svi izrazi su trenutačni, bez zatvorenog budućeg modela.
 
## Novi korak: C — razlaganje promjene osnovnog polja
∂t S=-(u·∇)S-S²-Ω²-Hess p+νΔS, Δp=-tr[(∇u)²].
C=C_adv+C_quad+C_p+C_ν, s članovima <n,(u·∇)S n>, <n,(S²+Ω²)n>, <n,Hess p n>, -ν<n,ΔS n>. Za Galerkin treba filtrirati kvadratne produkte, pritisak i advekciju u istoj maski. Identitet ne daje potpis pojedinačnih članova.
 
## Reprodukcijski pilot (lokalni, ne native Core)
Periodička kutija [0,2π]^3, prostorni prosjeci, FFT 2/3 maska max|k_j|<N/3, Leray, RK4 Δt=0.025; T=2. Početni TG=(sin x cos y cos z,-cos x sin y cos z,0); ABC=(sin z+0.7 cos y,0.8 sin x+cos z,0.7 sin y+0.8 cos x). Normirati u na RMS 1. w0 je Leray projekcija (sin(y+z)+0.3 cos(2z),cos(x+z)+0.2 sin(2x),sin(x+y)+0.4 cos(2y)), normirana na RMS 10^-4. Integrirati u i w zajedno: B(a,b)=L[a×curl b]; u_t=B(u,u)+νΔu; w_t=B(u,w)+B(w,u)+B(w,w)+νΔw. Uključiti realne FFT produkte i masku na svim nelinearnim članovima.
 
t=2, TG; zaokruženo:
| N | ν | A | B | C | g' | C_adv | C_quad | C_p | C_ν |
|---|---|---|---|---|---|---|---|---|---|
|24|0.04|0.5871|-0.7160|-0.0611|-0.1901|0.1968|0.1510|-0.1730|-0.2359|
|32|0.04|0.649156|-0.776365|-0.067007|-0.194216|0.221746|0.148579|-0.180613|-0.256720|
|32|0.01|1.910442|-1.913945|0.139411|0.135908|0.769838|0.003843|-0.395592|-0.238677|
 
Osam pokusa nove dijagnostike: 16³ TG ν=.04,.01 i ABC ν=.01; 24³ TG ν=.04,.01 i ν=.04 s Δt=.0125; 32³ TG ν=.04,.01. Max apsolutni defekt C razlaganja na uzorkovanim vremenima 2.50e-16. To je diskretna bilanca, ne certifikat kontinuuma. Prostorna konvergencija pojedinih članova ne prolazi prag 2%, osobito ν=.01. Negativna kontrola univerzalnog usporavanja: g'>0 u TG ν=.01 pri t=2. Kod ν=.04 g' prelazi iz pozitivnog u negativan između t=1 i 1.25, g ostaje pozitivan. Sirovi podaci i kôd nisu još dodani ovim commitom; tablica i parametri omogućuju ponavljanje. 
 
## Sljedeća uska obveza
Ne poistovjetiti rast perturbacije s koncentracijom osnovnog toka. U C_adv i B postoji zajednička transportna struktura: razložiti B na advekciju i rotaciju, izvesti kombinirani član s C_adv (uključiti Leray i komutatore, ne odbaciti ih). Zasebno kontrolirati Hessian tlaka, viskoznost i fiksne fizičke ljuske. Prvo konvergencija N, Δt kroz obrat; potom usporedba na odvojenim geometrijama. U skladu s planom dovršetka, ne proglašavati globalni kriterij bez apriornog kritičnog budžeta za osnovni tok. EXIT01 Fourierove ograde nisu automatski L² ograde.

## Analitičko spajanje transporta (nastavak, bez nove numeričke provjere)
Označimo P=Leray, Q=I-P, J_adv=-P(v·∇), B_adv=2<(H-g)n,J_adv n>. Na kontinuumu za glatka polja i bez rubnih doprinosa:
 
B_adv+C_adv = 2ν Σ_ij ∫ (∂i n · ∂j n) ∂i v_j dx
 - 2<Q(Sn),Q((v·∇)n)> - <n,((w·∇)S)n>.
 
Dokaz: <n,J_adv n>=0; integracija po dijelovima daje 2<S n,(v·∇)n>=-<n,((v·∇)S)n>. U produktu dviju projekcija pojavljuje se korekcija -2<Q(Sn),Q((v·∇)n)>. Viskozni dio dobiva se integracijom po dijelovima i div v=0. C_adv koristi u, pa v-u=w ostavlja posljednji član. U periodičkom Galerkinu dodatno pratiti učinak spektralnog rezanja; ne koristiti kontinuumski identitet kao diskretni certifikat bez korekcije. U lineariziranom režimu w→0 uz kontrolirane gradijente nestaje posljednji član, ali ne nužno projekcijska korekcija ili deformacija gradijenta perturbacije. Ovo je egzaktno pregrupiranje, ne zatvoren zakon predvidljivosti. Sljedeća dijagnostika: kvantificirati korekciju P i gradijentni viskozni član na prostorno konvergiranim poljima.

## LERAY-02 — razlika tlaka i protuprimjer potpisu (11.12.2026)
Za div u=div w=0 vrijedi div((u·∇)w)=div((w·∇)u)=Σij ∂i u_j ∂j w_i. Stoga Q((u·∇)w)=Q((w·∇)u) za Q=I-P, uz odgovarajuće rubne uvjete. ∇(p_v-p_u)=-2Q((u·∇)w)-Q((w·∇)w).
Za n=w/||w||₂, normalizirani tlak π=(p_v-p_u)/||w||₂; ukupna projekcijska korekcija u A+B u odnosu na neprojicirane H,J iznosi -2<Q(Sn),Q((v·∇)n+(n·∇)u)>=2<Q(Sn),∇π>. U Galerkinu uključiti i odbačene solenoidalne modove.
 
PROTU PRIMJER univerzalnom predznaku: na [0,2π]^3 s prostornim prosjekom u=(0,sin x,0), n=√(2/5)(1,-2,0)sin(2x+y), w=εn. Oba su solenoidalna, ||n||₂=1, (w·∇)n=0. Za ne-normalizirani n, Sn=c cos x sin(2x+y), c=(-1,1/2,0), (u·∇)n=d sin x cos(2x+y), d=(1,-2,0). Modovi q+=(3,1,0), q-=(1,1,0); inner product Q(Sn),Q(adv) = [(q+·c)(q+·d)/|q+|²-(q-·c)(q-·d)/|q-|²]/8=-1/16. Normalizacijom -1/40. Zato -2<Q(Sn),Q(adv)>=+1/20. Točno za glatki periodički početni podatak; ne tvrditi protuprimjer globalnoj regularnosti niti R³ konačnoenergetskom slučaju.
 
NUMERIČKI PILOT: prethodni TG/ABC generator, RK4, T=2, uzorci 0,.5,1,1.5,2. Sedam pokusa: TG ν=.04 N=16,24,32 dt=.025 i N=24 dt=.0125; TG ν=.01 N=24,32 dt=.025; ABC ν=.01 N=24 dt=.025. Na dvostrukoj mreži rekonstruirani puni kvadratni produkti bez aliasinga. Razdvojeni puni Q, odbačeni P, filtriranje C_adv i povratni w·∇S. Maks. apsolutni defekt spojenog transportnog identiteta 1.46e-16; A+B projekcijski identitet 3.33e-16.
 
| N | ν | B_adv+C_adv | visk-grad | Q korekcija | odbačeni P | C_adv rezanje | feedback |
|---|---|---|---|---|---|---|---|
|24|.04|-.47527033|-.14865092|-.30401726|.01178333|-.03438242|-3.0604e-6|
|32|.04|-.50160715|-.18384974|-.31299754|.00240540|-.00716197|-3.2997e-6|
|24|.01|-.82607351|-.05815563|-.82840277|.46689356|-.40638357|-2.5097e-5|
|32|.01|-1.09720465|-.11549079|-1.06384819|.22692162|-.14475201|-3.5276e-5|
 
Zaključak: Q korekcija negativna u ovim pilotima, ali nema univerzalnog negativnog predznaka. Prostorna konvergencija nije dovoljna (TG ν=.01 posebno); diskretni defekt nije dokaz kontinuumske točnosti. Vremensko polovljenje N=24 ν=.04 mijenja ukupni spojeni član za 2.51e-8 pri t=2. Sirovi podaci lokalno, nisu učitani ovim commitom. Sljedeća uska meta: geometrijski kut gradijentnih polja Q(Sn) i Q((v·∇)n), uvjet predznaka kroz obnovu i odnos s pozitivnim A, bez pretpostavke univerzalnog prigušenja. Opći kritični budžet osnovnog toka ostaje otvoren.

## LERAY-03 — egzaktna kvadratna ograda projekcijske korekcije
11.12.2026. | EGZAKTNI IDENTITET uz glatkoću; NUMERIČKI PILOT.
X=Q(Sn), Y=Q(Ωn), Z=Q((w·∇)n). Iz LERAY-02 slijedi Q((v·∇)n)=X+Y+Z. Normalizirani gradijent razlike tlaka je -2(X+Y)-Z. Ukupna projekcijska korekcija u A+B (ne cjelokupni učinak tlaka) iznosi Pi_p=-2<X,2X+2Y+Z>=||Y+Z/2||²-||2X+Y+Z/2||². Posljedično Pi_p≤||Y+Z/2||²; u tangentnom režimu Z=0, Pi_p≤||Q(Ωn)||²≤||ω||∞²/4 za ||n||₂=1. Zadnja ograda koristi ||Ω||op=|ω|/2, nije apriorna kontrola osnovnog toka. Za sam transport Pi_adv=0.5||Y+Z||²-2||X+(Y+Z)/2||². Predznak oba člana ovisi o geometriji; prethodni egzaktni protuprimjer ostaje važeći. Nema općeg negativnog predznaka.
 
Reprodukcija: isti TG/ABC generator i solver kao LERAY-02, dvostruka mreža za pun Q, RK4 T=2. Šest dovršenih pokusa. Pri t=2:
| N | ν | geometrija | dt | pozitivni kvadrat | negativni kvadrat | Pi_p | g' |
|---|---|---|---|---|---|---|---|
|24|.04|TG|.025|.32395727|.93199745|-.60804018|-.19009170|
|32|.04|TG|.025|.32921857|.95521972|-.62600115|-.19421599|
|24|.01|TG|.025|1.21480047|2.87163371|-1.65683324|.14400851|
|32|.01|TG|.025|1.36604092|3.49377737|-2.12773645|.13590783|
|24|.01|ABC|.025|.08408500|.27274226|-.18865726|.05638933|
|24|.04|TG|.0125|.32395725|.93199742|-.60804017|-.19009167|
30 vremenskih uzoraka: maksimalni L² defekt Q identiteta 8.92e-16, apsolutni defekt obje kvadratne bilance 2.22e-16. Sve uzorkovane Pi_p negativne; nije univerzalni zaključak. U TG ν=.01 Pi_p negativna i g'>0, dakle samo ovaj član nije dovoljan za obrat. Prostorna razlika Pi_p N24→32 pri t=2 (nazivnik N32) 2.87% za ν=.04 i 22.13% za ν=.01, ne prolazi prag 2%. Polovljenje dt za N24 ν=.04: apsolutna razlika Pi_p 1.03e-8 pri t=2. N40 nije dovršen u ovom izvršenju. Kôd i sirovi podaci lokalno, nisu učitani ovim commitom. Sljedeća meta: usporediti pozitivni kvadrat s preostalim članovima g', posebno A, uz prostornu konvergenciju kroz obnovu. Ne širiti na nove prediktore prije toga. Nije dokaz R³ regularnosti.
