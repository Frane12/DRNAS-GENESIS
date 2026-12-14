# SIGNED-RICCATI64 — zadržavanje kvadratne radijalne rezerve
14.12.2026. | Egzaktna skalarna implikacija uz premise; uvjetni R³ kriterij; univerzalna premisa OPEN. Ne tvrdi se bibliografska novost.
Polazište 63152d36d7ff951f4f24e84879651bee50ef31bf; SIGNED-RAMP61, SIGNED-GAP63, TAIL-POOL09, LIFETIME13, VISCOUS-RICCATI01 (drugačiji omjer), issue #416. Ista glatka donorska težina, ρ=1/16, ν>0, fizički R³, realni solenoidalni glatki neforsirani NS na konačnom [0,T), H^s podatak s>5/2, unitarni Fourier. Bez novih PDE pretpostavki osim istog limsup praga za H_K.

## 1. Izvod iz pune radijalne bilance
U,W,V,B,Z,h i g točno kao GAP63; neka d=19/8, r=exp(-d). J_V=J_a+J_b. Iz GAP63:
Z'+dνK²Z=J_a+f-6νK² Z²/B-2νK² B Eμ g,
f=J_b-6νK² B Varμ(h), Eμ g≥0.
B=0 daje Z=0, bez dijeljenja. Ovdje zadržavamo kvadratni gubitak koji je GAP63 odbacio; varijanca je već uključena u f, ne smije se ponovno računati.
Na Z>0, B* = sup_[0,T) B >0, β=K B*/ν², θ=νK²t, z=KZ/ν², F=(J_a+f)/(ν³K), pa
dz/dθ + d z + 6z²/β ≤ F.
Sve veličine u ovoj skalarnoj jednadžbi su bezdimenzijske. B* je konačan na svakoj fiksnoj skali zbog energije; nije pretpostavljen uniformni plafon β. Uspoređujemo samo pozitivne izlete.

## 2. Potpisana Riccatijeva memorija
Neka p_K=H_K+ε_K M_{K/4}, pri čemu H_K i ε_K točno iz RAMP61 (isti izvor f, stari eksponencijalni kernel d0=31/32, svi pozitivni sufiksi duljine ≤1 u θ). GAP63 sufiksna konveksnost jamči da je svaki integral F s kernelom d, na takvom prozoru, ≤p_K. Daleki |J_a| već je plaćen u ε M; ne traži se F≥0.
Homogeni tok y'+d y+6y²/β=0 na y≥0 ima egzaktno r_l=exp(-d l),
Φ_l(x;β)=r_l x/[1+(6/(dβ))(1-r_l)x].
Za stvarni z na pozitivnom izletu, na prozoru [s,t] duljine ≤1, uz y(s)=z(s)≥0, na {z>y} imamo (z-y)'+d(z-y)≤F, jer z²−y²≥0. Ako je z(t)>y(t), uzmi posljednju nulu razlike u [s,t]; cijeli završni sufiks ima z>y≥0 i stoga je dopušten H_K prozor. Integrirajući faktor daje z(t)≤Φ_(t-s)(z(s);β)+p_K. Ako z(t)≤y(t), isto vrijedi jer p_K≥0. Nema pretpostavke predznaka F; samo kontrola ukupnog integrala na jednom fiksnom prozoru NIJE dovoljna, potrebna je obitelj svih sufiksa. Ne koristiti sampled prozore kao rigoroznu zamjenu.
Neka X_K=sup z_+, z0=(K/ν²)Z_+(0). Za svako pozitivno završno vrijeme uzmi puni prozor duljine 1 unutar istog izleta, ili skraćeni od njegova početka (nula ili θ=0). Φ_1 je rastuća u x, a skraćeni homogeni tok ≤z0. Stoga
X_K ≤ max(Φ_1(X_K;β), z0)+p_K,
X_K−Φ_1(X_K;β) ≤ p_K+z0.
Za β=0, X_K=0. Svaki fiksni X_K konačan iz energije. Analitički Φ_1 rastuća u β; ∂_x Φ_1=r/[1+(6/(dβ))(1-r)x]^2≤r<1; x−Φ_1 raste. Ovo je stvarni nelinearni kredit, ne zamjena drugog izvora.

## 3. Uvjetni visokoskalni most
Na istoj dyadičkoj sekvenci M_K=K sup F_K/ν², β≤2M_{K/2}, X_K≤M_K, M_{2K}≤M_{K/2}/4+2X_K iz F_{2K}≤ρB+Z_+. Za h_*=limsup H_K konačan, ranija linearna GAP63 indukcija već daje L=limsup M_K konačan. Zato ε_K M_{K/4}→0; z0→0 iz H¹ početnog podatka. X=limsup X_K≤L, a L≤L/4+2X, tj. X≥3L/8. Ako L=0, kriterij repa automatski prolazi. Inače, po podsekvenci koja ostvaruje X, koristimo β≤2(L+δ) eventualno, monotoni Φ i δ↓0:
h_*≥X−Φ_1(X;2L)≥(3L/8)[1-r/(1+(9/19)(1-r))].
Dakle, TAIL-POOL09 sa C2=5000000π²/412923 daje **dovoljan** uvjet
limsup H_K < C2*(3/8)*28*(1-r)/(28-9r), r=exp(-19/8).
Egzaktna stroga nejednakost, aproksimacija 41.900062942342245, stari GAP63 40.64735520761762 (+3.08189236%), RAMP61 27.805691555080045. U odnosu na GAP63 faktor je točno 28/(28-9r)>1. Nema novog redefiniranja H_K, nema dodatnog DNS podatka i nema tvrdnje da H_K zadovoljava bilo koji od pragova. Ako h_* nije konačan, ova indukcija ne daje uniformnu kontrolu; scalar recurrence permits arbitrary large h_*. Rezultat nije nužan kriterij, niti dokaz optimalnosti. I dalje otvorena univerzalna kontrola stvarnog J_b, FT31-I integral, EXIT_R3 i zasebni H12. Normalizacije T³ nisu unesene u ovaj kriterij.

## 4. Reprodukcija i granice
Lokalno izvršen check64.py, SHA256 b77b9d56757498a146662e2da3763f118e6ac633ec83215c5fa5539f77b240fa: 52001 egzaktnih Fraction kontrola, bez kršenja. 20000 kontrola toka/monotonosti, 32000 diskretnih signed-kick/sufiksnih kontrola, jedna stroga racionalna provjera poboljšanja uz serijski omotač exp(d). Decimalni prag s π je prikaz, ne intervalno certificirana vrijednost π. Diskretne sekvence su apstraktne regresije, ne PDE dokaz. Dokaz je usporedba iznad. Nema novog DNS-a, native CORE dispatcha ili vanjske stručne recenzije. CI registriran za istu jeftinu neovisnu reprodukciju; status se mora naknadno provjeriti.

## 5. Širi audit i odluka
Indeks: ../evidence/SIGNED-RICCATI64/review_index.json. GAP63 je SUCCESS i već potpuno dokumentiran u konkurentnom commitu 63152d36d7ff951f4f24e84879651bee50ef31bf; bez dupliciranja. Najvažniji povijesni nalazi:
- COMPOSITION39, GRAM-TAIL37 već integrirani; broad40 fine: gotovo sav neto C u tom pokusu iz high-high, ne opći zakon; analitički cap oko 1820 za C=.00573 nije zatvoren.
- #431 RESIDUAL-LIFT48–50 i TAIL51: puni vanjski rezidual, toplinski lift može pogoršati endpoint; čak 97.98% kvadrata residual-tail51 endpointa J15 izvan potpore. Lokalni ZIP-ovi nisu neovisno pribavljeni; PR ne spajati na temelju narativa.
- #428 CROSS-DUAL38 exact-head CI 8/8, 10000 fixtures, četiri potvrđene affine implikacije i četiri refutacije. JOINT40 na grani: niži RMS rezidual uz viši RMS pogreške na oba seed-a; neovisna potpuna intervalna provjera nije obavljena. U H12 birati po certificiranom carried-error budgetu, ne samo po normi reziduala ili skrivenoj istini.
- #419 LIFETIME19 tri native uvjetne implikacije, tri negativne kontrole; T=3.25 postojeći DNS arhivi, weighted occupation nije uniforman lifetime. #422 SCHUR21 dvije native implikacije/tri refutacije; #427 CROSS-BLOWUP01 četiri/dodatnih sedam refutacija, nema vanjskog certificiranog profila. Nisu nove PDE potvrde.
- #374 FT31-J 4/4 CI; tri zamrznuta t=9.1 polja već reproducirana u GAP63. Sačuvati prostornu osjetljivost. #413 EXIT68: W2 izlazna usporedba i zaokruživanje otvoreni. Stari EXIT2.03/2.22 paketi nisu pronađeni ponovnom ciljnom Library pretragom; ne recertificirati.
- MODAL62 69.5625/128 ostaje najbolji uvjetni H1 prefiks; ne ponavljati ista skalarna profinjenja. H12 prioritet su izvanpotporni signed residual i faza, plus oba izvorna donorska uvjeta. Ne tvrdimo pregled svakog od 1238 runova/više od 100 PR-ova: ovo je inventar i ciljani audit relevantnih izvora. Sljedeći znanstveni prioritet je stvarna visoko-visoka potpisana akcija i neovisne premise; ova relativno mala dodatna analitička rezerva nije razlog za beskonačno ugađanje pragova. Bez proof admissiona, novog rasporeda ili binarne PDF verzije ovim upisom.
