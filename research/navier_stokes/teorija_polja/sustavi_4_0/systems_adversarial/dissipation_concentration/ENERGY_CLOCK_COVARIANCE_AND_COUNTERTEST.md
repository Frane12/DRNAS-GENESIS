# FIZIKA FIRST: energijski sat, brzina koncentracije i prepreka

Nastavak 88b2c02541d95c68c45a179056699adca8b6340c.
Unforced incompressible 3DNS na R³, ν>0. Svi računi na smooth prefixu.
**PASS:** točna potpisana koncentracijska kovarijanca, kritični energijski prag i analitički kontratest.
**FAIL:** univerzalni trenutni zakon samokočenja koncentracije.
**OPEN:** univerzalna kumulativna ograda iz pune 3DNS. ¾D₃ netaknuto.
Ovo nije globalni dokaz niti rezultat pune DNS integracije; dolje je egzaktan početni RHS i neovisna kvadratura njegovih momenta.

## 1. Kovarijanca stvarnog izvora nije zasebna energija

d=2ν|S|², M=∫d, ρ=d/M, I=∫d^{3/2},
C=I^{2/3}/M, dμ=M dt=−dE.
Iz prethodnog rada: (D_t−νΔ)d=g,
g=−4ν tr(S³+SΩ²+SH)−4ν²|∇S|².
Definiraj r=g/d na {d>0}, a w=√d/(I/M);
E_ρ[w]=1. Tada egzaktno
  (log C)′ = Cov_ρ(w,r) − (ν/2) [∫|∇ρ|²/√ρ]/[∫ρ^{3/2}].
Jer Cov_ρ(w,r)=∫√d g/I−∫g/M.
Na mjestima d=0 definiciju integrala čitamo preko d (regularizacija),
bez dijeljenja polja sile nulom. Na skupu S=0 a.e. je ∇S=0
(pa je i g=0 a.e.); pojedinačne nule ne pridonose integralu.
Kovarijanca je linearna u stvarnim potpisanim g komponentama,
nije još jedan proizvod energije. Pritisak ostaje puni nelokalni H,
ne pretpostavljamo njegov znak. Eksplicitno:
g_S=−4ν tr S³,
g_Ω=−4ν tr(SΩ²),
g_p=−4ν tr(SH),
g_ν=−4ν²|∇S|².
Njihove kovarijance zbroje se točno jednom. Posebni prostorni difuzijski
član je negativan, ali normalizirani g_ν može imati različit znak.
Ista jednadžba u energetskom satu: d(log C)/dμ=(Cov−diff)/M.
Puni tenzor D=2νS² i njegova promjena ostaju kao u prethodnom radu.
Samo pozitivna korelacija između postojećeg intenziteta i relativnog
izvora može nadjačati eksplicitni negativni difuzijski član.

## 2. PASS: kritični prag preostalog energetskog budžeta

Pretpostavi konačno maksimalno vrijeme T, E_*=lim_{t↑T}E(t),
r_E(t)=E(t)−E_*>0 za t<T, r_E′=−M.
Uvedi r_0=r_E(t₀) i C₀=C(t₀). Ako na repu postoji α<1 tako da
  log(C(t)/C₀) ≤ α log(r_0/r_E(t)) + K,
onda
  ∫_{t₀}^T C dμ ≤ C₀ e^K r_0/(1−α) <∞.
Prethodni kriterij isključuje slom. Dovoljno je dokazati nejednakost
na kumulativnoj potpisanoj brzini, ne zahtijevati da ona drži pointwise.
Jedan jači, pointwise dovoljan oblik:
 (Cov_ρ(w,r)−diff) ≤ α M/r_E.
Član r_E ne mora biti poznat unaprijed za matematičku nužnost.
Kritični α=1 sam nije dovoljan; s logaritamskim popravkom
 C≤const/[r_E (log(e r_0/r_E))^{1+δ}], δ>0,
integral je opet konačan. Model C~1/r_E daje logaritamsku divergenciju,
samo skalarni benchmark, ne stvarna NS singularnost.
Nužno na eventualnoj singularnoj evoluciji
 limsup_{t↑T} log(C/C₀)/log(r_0/r_E) ≥1,
i nema prethodno navedene subkritične gornje ograde.
Isti argument vrijedi za potpisani Millerov C₂ (kad je nula koristi
direktno gornju ogradu umjesto logaritma).
Skaliranje: C~L^{-1}, r_E~λ^{-1} pod NS skaliranjem, C r_E invariant;
prag uspoređuje istu fizičku količinu kroz vrijeme.
Ne dobivamo tu gornju ogradu iz samog identiteta E′=−M.

## 3. NEMESIS: egzaktan periodički mehanizam bez tlaka

Usporedna kontrola na T³ (period 2π):
 U(y)=sin y, f(y)=−a(sin y−sin³ y/3), f′=−a cos³ y,
 W(x,y)=ε cos(x+f(y)), a>0, ε>0,
 v=(U(y),0,W(x,y)).
Solenoidno, zero mean, tri komponente gradijenta i svi miješani elementi.
Ovo je 2D3C kontrola, NIJE R³ dokaz sam po sebi.
A ima nenulte A₁₂=U′, A₃₁=W_x, A₃₂=W_y;
tr A²=0, p=0 uz nulti mean.
Puna NS dinamika ostavlja podklasu: U_t=νU_yy,
 W_t+U W_x=ν(W_xx+W_yy). Bez Eulerovog resetiranja.
Na početku θ=x+f(y), c=cos y,
 h=2|S|²=c²+ε² sin²θ(1+a²c⁶), d=νh.
Eulerova materijalna promjena h:
 D_t W_x=0, D_t W_y=−U′W_x, D_t U′=0,
 g_E=D_t h=−2U′W_x W_y=2a ε² c⁴ sin²θ.
To je čist, potpisan troosni križni mehanizam, ne skalarni model.
λ₁<0<λ₃; det S=U′W_xW_y/4≤0, pa je λ₂≥0,
strogo >0 gdje c sinθ nije nula. Dakle prisutan je i Millerov
konstruktivni signed podudio s dvije pozitivne osi deformacije.
Ovo ne zahtijeva tlačno napajanje, kamoli tlačnu protureakciju.

Eulerov dio (log C)′ na početku:
 A_ε−B_ε, A_ε=⟨√h g_E⟩/⟨h^{3/2}⟩,
 B_ε=⟨g_E⟩/⟨h⟩. ⟨ ⟩ uniformni prostorni prosjek.
Dominated convergence za ε↓0 (a fixed):
 A_ε/ε²→a ⟨|cos y|⁵⟩/⟨|cos y|³⟩=4a/5,
 B_ε/ε²→a ⟨cos⁴ y⟩/⟨cos² y⟩=3a/4.
Stoga A_ε−B_ε=(a/20)ε²+o(ε²)>0 za sve dovoljno male ε.
Egzaktan dokaz znaka, nije argument iz aproksimacije uzoraka.
Pri množenju brzine s faktorom λ, Eulerov log rate množi se λ,
a viskozni log rate ostaje isti za fiksnu ν.
Dakle na dovoljno jakom polju pozitivan puni NS koncentracijski rate
prevladava nad konačnom viskoznom korekcijom. Kinetička energija
istovremeno opada: E′=−M<0.

Neovisna deterministička 2D kvadratura (sredina ćelije; ne time stepping).
Za a=1, ε=.1, N=256,512,1024:
 A−B = .000526277673410, .000526277671598, .000526277671541.
Viskozni koeficijent (množi ν) = −.003731535046, −.003723167133,
 −.003722125107. Eulerovo svojstvo znaka rigorozno je iznad za male ε;
 ove decimale su kontrola momenta, ne intervalno certificirani predznak
 za konkretni ε. Za ε=.05, N=1024, A−B=.000126704581386,
 viskozni koeficijent −.000922079357535.
Za kontrolu kvadrature, neka b=U″²+W_xx²+2W_xy²+W_yy².
Viskozni materijalni saldo (D_t−νΔ)h=g_E−2νb.
Log rate viskoznosti per ν:
  −2⟨√h b⟩/⟨h^{3/2}⟩ − (1/2)⟨|∇h|²/√h⟩/⟨h^{3/2}⟩
   +2⟨b⟩/⟨h⟩.
∇h računa se po x i y fiksnih koordinata, ne pri fiksnom θ.
W_xx=−ε cosθ, W_xy=−ε f′cosθ,
W_yy=−ε(f″sinθ+f′²cosθ). f″=3a cos² y sin y.
Ta kontrola nije vremenski DNS pokus.

## 4. PASS: prijenos na punu R³ klasu

Neka V bude glatki periodički vektorski potencijal v, postoji jer je
v solenoidalno i nultog srednjeg moda (Fourier: V̂=i k×v̂/|k|²).
Izaberi nenultu nenegativnu χ glatku kompaktnu masku u R³.
 χ_R(x)=χ(x/R), v_R=curl(χ_R V)=χ_R v+∇χ_R×V.
v_R glatko, kompaktno, solenoidno; sve 3 prostorne osi, konačna energija.
To su početni podaci pune R³ NS, bez izvanjske sile. Uvećaj u_R=λv_R.
Veličine O(R^{-1}) u uniformnim normama imaju kompaktan oslonac
O(R³); sve fiksne derivacije A_R i viših redova imaju vodeći član
λχ_R A i rezidual O(λ/R). Definiraj a_m=∫χ^m>0.
q_R=tr A_R²=O(λ²/R) jer je tr A²=0 za kontrolu,
||q_R||₂=O(λ²R^{1/2}), ||H_R||₂≤||q_R||₂ preko Fourierovog Poisson operatora
(kompletna Frobenius norma). Stoga
 |∫ |S_R| S_R:H_R|≤|| |S_R|S_R||₂ ||H_R||₂=O(λ⁴R²),
 |∫ S_R:H_R|≤O(λ³R²) (u stvari ∫S:H=0).
Ovo ne eliminira tlak iz fizičke R³ evolucije, samo kontrolira njegov
stvarni početni doprinos relativno prema vodećim volumenskim članovima.
Spore maske × periodičke funkcije prosječe se u granici R→∞
(Riemannovi zbrojevi ili Fourier/Riemann-Lebesgue).
Nakon normaliziranja, Eulerov log-concentration rate ide prema
 λ [(a₄/a₃) A_ε−(a₃/a₂) B_ε].
Po Cauchy a₃²≤a₂a₄ => a₄/a₃≥a₃/a₂.
A_ε>B_ε>0 => koeficijent je strogo pozitivan.
Viskozni dio ograničen je uniformno O(ν) u R za fiksni ε,a,χ:
svi potrebni gradijenti S_R=O(λ) na O(R³),
M~νλ²R³, I~ν^{3/2}λ³R³;
|∇d|²/√d≤8ν√d |∇S|² uklanja singularni zapis blizu nula.
Najprije λ dovoljno velik uz ν, potom R dovoljno velik:
 (log C_R)′(0)>0, uz E_R′(0)<0, konačnu E_R(0), sve tri osi,
stvarni nelokalni R³ tlak. Stroga nejednakost ostaje za mali glatki
solenoidalni perturbacijski troosni susjed (kontinuitet punih momenta).
Ne tvrdimo da cijela putanja ima isti znak ili da je singularna.
Ovo je fizički dopušten početni kontraprimjer uniformnom trenutnom
samokočenju i bilo kojoj univerzalnoj apsorpciji pozitivnog
koncentracijskog izvora samo tlačnim kočenjem i difuzijom.
Čista energija nikako ne zabranjuje privremeni rast koncentracije.

## 5. Što ostaje

Tražiti gornju ogradu potpisanog integrala
 ∫ [Cov_ρ(w,r)−diff] dt
na istoj evoluciji, s prethodnom poviješću, dovoljno ispod kritične
energijske stope iz §2, eventualno samo odgovarajućim record blokovima.
Običan znak nije dovoljan; §4 ga točno ruši.
Sljedeći stvarni K5 test: C, C₂, matrica K, svi 4 signed Cov člana,
difuzija, C′ i ∫ C dμ na native record intervalima; kontrola punog
pressure RHS nasuprot Galerkin projekciji i prostorni rep.
Nije izvršena long DNS kampanja u ovom koraku.
