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
