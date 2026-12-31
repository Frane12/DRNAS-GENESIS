# DRNAS — Jedan terminalni fluid: pasivna varijanca, dvovremenski tlak i zajednički Gram

31.12.2026. **GLOBAL REGULARITY — OPEN; A i B OPEN; ¾D₃ netaknuto.** Nastavak [opće Poissonove i adjungirane bilance](MIDDLE_CORE_GENERAL_POISSON_ZONE_REGENERATION.md), [A/B pripreme](MIDDLE_CORE_AB_PREPARATION_PRESSURE_AND_MATERIAL_CIRCUIT.md), [Codexa](MIDDLE_CORE_PRESSURE_LOG_JOINT_WORK_AUDIT.md) i [terminalnog refiltera A](MAIN_PHYSICAL_REFILTER_A_SPECTRAL_TERMINAL_CLOCK.md). Ovdje nije uveden novi stvarni fluid. Pasivne slike su testovi na istom stvarnom driftu.

## 1. Jedan terminalni propagator, bez proizvoljnog resetiranja zona

Na glatkom prefiksu \(\partial_tu+u\cdot\nabla u-\nu\Delta u=-b,\ b=\nabla p\), neka \(K_{T,t}=U(T,t)\) bude skalarni forward pasivni transport-difuzija s istim stvarnim u, komponentno. Markov je kontrakcija L^p i konzervira integral; \(K_{T,t}^*\) je unatrag povučena terminalna maska iz prethodnog izvještaja. U limitu sve finijih terminalnih zona stavimo
\[
a(t)=K_{T,t}u(t),\quad g(t)=K_{T,t}b(t),\quad C(t)=\frac14\|a(t)\|_4^4,\quad P_c(t)=\tfrac12\|a(t)\|_2^2.
\]
Oznaka C ovdje je kvartična energija središta, nije \(C=\|\Lambda^{1/2}u\|²\) drugih izvoda. Duhamel i kompozicija stvarnih propagatora daju \(a'(t)=-g(t)\). Stoga
\[
C'=-\langle q(a),g\rangle=-\langle K_{T,t}^*q(a),b\rangle,\qquad P_c'=-\langle a,g\rangle,\quad q(v)=|v|²v.
\]
\(\int u\cdot b=0\) daje zajednički relativni kinetički rad \(-P_c'\); neovisno o broju zona. Kod finog kontinuumskog završnog reza \(P_c(T)=E(T)\).

**Terminal može biti hipotetski singularno vrijeme \(T_*\).** Za svako fiksno regularno t<T_*, \(z(s)=U(s,t)f\) s \(f\in L²\cap L^\infty\) ima \(\|z(s)\|_\infty\le\|f\|_\infty,\ z\in L²_s H¹_x\) po običnoj pasivnoj energiji. Kako je \(u z\in L²_sL²_x\) (stvarna energija u je konačna), \(z_s=-\operatorname{div}(uz)+\nu\Delta z\in L²H^{-1}\). Standardna Hilbertova vremenska trace jednakost daje jaki L² trag pri T_*, bez pretpostavke regularnosti u T_*. Interpolacija s L∞ daje jaki L^p, 2≤p<∞. Ovo definira \(K_{T_*,t}\) za u(t), b(t) i svako takvo izvorno polje. Kompozicija i Duhamel prelaze u limes. Na svakom regularnom kompaktnom prefiksu a je apsolutno kontinuiran, \(a'=-K_{T_*,t}b(t)\). Nema potrebe redefinirati terminal na svakom rekordu, pa nema skrivene promjene rubnih uvjeta.

## 2. Nova oštra skala buduće varijance i tlačnog rada u A

Za fiksni izvor t, \(z(s)=U(s,t)u(t)\), \(w(s)=u(s)-z(s)\) rješava stvarnu pasivnu jednadžbu s izvorom \(-b\), w(t)=0. L² kontrakcija i energija:
\[
\|w(s)\|_2\le B_{t,s}:=\int_t^s\|b(r)\|_2dr,\quad
\nu\int_t^T\|\nabla w\|_2²ds\le\int_t^T \|b(s)\|_2B_{t,s}ds=\tfrac12 B_{t,T}².
\]
Pasivna unutarnja energija (exact conditional variance) je
\[
V(t;T)=E(t)-P_c(t)=\nu\int_t^T\|\nabla z(s)\|_2²ds.
\]
Zato, iz stvarnog \(z=u-w\),
\[
\boxed{0\le V(t;T)\le2[E(t)-E(T)]+B_{t,T}².}
\tag{1}
\]
To nije zbroj raspoloživih rezervi nego gornja procjena jedne pasivne varijance. Vrijedi za svako regularno t<T i na terminalu T_* uz tragove (ako stvarna energija ima limes).

Pod A, \(X_i\le M,\ R_i=2^i R_0,\ t\in I_j\), prethodno dokazano \(\|b\|_2\lesssim R_i^{3/2}/\nu,\ |I_i|\lesssim_M\nu³/R_i²\). Zbroj svih budućih rekorda:
\[
B_{t,T}\lesssim_M \nu² R_j^{-1/2},\qquad
E(t)-E(T)=2\nu\int_t^T Z\lesssim_M \nu^4/R_j.
\]
Stoga **jednoliko po svim terminalima T≥t**, čak i T=T_*,
\[
\boxed{V(t;T)\lesssim_M\nu^4/R_j.}
\tag{2}
\]
Ni beskonačno mnogo kasnijih deformacija ne može povećati tu pasivnu unutarnju kinetičku masu iznad reda prirodne lokalne energije. Nije korištena uniformna ograda budućeg gradijenta drifta. Stara tlačna sila u drugom smjeru (kasniji od j+L izvori) ima L² impuls ≤\(C_M\nu² R_j^{-1/2}2^{-L/2}\).

Za jedan kontinuumski terminal, \(\int_t^T P_{\rm rel}=P_c(t)-E(T)\), stoga je i signed tail relativnog rada reda \(\nu^4/R_j\). Zapravo, budući da je \(\langle u,b\rangle=0\), Markovljeva kovarijanca daje \(|P_{\rm rel}(t)|\le \sqrt{2V(t;T)}\,\|b(t)\|_2\). Iz A i (2), per record \(\int_{I_j}|P_{\rm rel}|\lesssim_M\nu^4/R_j\) i preko svih kasnih rekorda apsolutna suma je konačna. Za grube terminalne ćelije treba dodatno zadržati razliku između terminalne slike i njezina lokalnog prosjeka; (2) formulirana je za kontinuumski terminalni rez.

Za opći B (1) je i dalje egzaktna. Iz stvarne povijesti \(\int_{I_i}\|b\|_2\lesssim \nu² X_i(1+X_i)^{1/2}/\sqrt{R_i}\) (koristi \(\|b\|_2\lesssim R_i\sqrt{Z}/\nu,\ m_i=\nu³X_i/R_i,\ |I_i|\lesssim\nu³ X_i(1+X_i)/R_i²\)). Time (1) daje adaptivni tail budžet. Ne pretpostavlja se konvergencija tog budžeta u svim ekstremnim B nizovima.

## 3. Puni kritični kubični rad kao jedna dvovremenska viskozna kontrakcija

Uklanjamo točno \(C'\) iz stvarnog \(J=-\langle q(u),b\rangle\):
\[
J_*(t;T)=J-C'=-\langle q(u)-K_{T,t}^*q(a),b\rangle.
\tag{3}
\]
Za stvarni fiksni izvor t, tijekom s∈[t,T] neka \(z_s=U(s,t)u(t)\) i \(g_s=U(s,t)b(t)\), obje pasivne slike, isti drift u(s). Puni pritisak je samo izvorni kanonski b(t), ne generiramo novi tlak za pasivne z i g. Diferenciraj \(F(s)=\int q(z_s)\cdot g_s\); zajednički advekcijski rad nestaje po div u=0, ali oba viskozna člana ostaju:
\[
\boxed{J_*(t;T)=F(T)-F(t)=-\nu\int_t^T\!\int\sum_k\left[D²q(z_s)[\partial_kz_s,\partial_kz_s]\cdot g_s+2Dq(z_s)\partial_kz_s\cdot\partial_kg_s\right]dx\,ds .}
\tag{4}
\]
\(Dq(z)=|z|²I+2z\otimes z\), \(D²q(z)[h,h]=2|h|²z+4(z\cdot h)h\). Ovo je točno i na nulama brzine, nema podjele. Identitet (4) istodobno zadržava uvjetnu kovarijancu i Jensenov defekt iz prethodnog izračuna. Može se prepisati kao negativna derivacija **pasivnog** kvartičnog gubitka \(\mathscr L_{T,t}(f)=\int\Psi(f)-\int\Psi(K_{T,t}f),\ \Psi=|f|^4/4\) u stvarnom smjeru b. Nije nova disipacija u NS bilanci.

Na T_* (4) također vrijedi: z,g imaju L∞ i L² granice te gradijent u L²_t, pa se oba kontrakcijska člana integriraju apsolutno za fiksni izvor t. Predznak nije automatski. Čak i skalarni dvotočkasti Jensenov kvar \(6m²d²+d^4\) funkcije x⁴ nije općenito konveksan u (m,d), pa se ne smije pretpostaviti pozitivna Hessian struktura gubitka.

Točan Markov Jensen/Cauchy daje
\[
\|q(u)-K^*q(Ku)\|_2\le 3\|u\|_\infty²\sqrt{2V(t;T)} .
\]
(Za \(\Psi\) ovdje \(q=\nabla\Psi\). \(K^*\) uvjetno srednjavanje u istom dvostruko konzervativnom kernelu, pa uvjetnu razliku \(q(u(x))-q(a(y))\) kontrolira Lipschitz 3M² i stvarna u-varijanca.) Pod A desno ≤\(C_M R_j^{3/2}\), jednoliko po T. Zato je (3) također \(|\int_{I_j}J_*/(\Phi-C)|\le C_M\). Ovo ne dokazuje da je konstanta ispod log2.

**Prostorni rez iste tlačne sile.** Pod A \(\|P_{\le\kappa R_j/\nu²}b\|₂\lesssim_M\kappa R_j^{3/2}/\nu\) po \(b=-Q\operatorname{div}(u\otimes u)\) i L4, visoko \(P_{>N R_j/\nu²}\) do \(CN^{-1}R_j^{3/2}/\nu\) iz H1 tlaka. Stoga zamjenom b u (3) istoj stvarnoj relativnoj sili u zajedničkom prstenu \(\kappa R_j/\nu²<|k|\le N R_j/\nu²\) greška u normaliziranom signed radu po rekordu ≤\(C_M(\kappa+N^{-1})\). K, a i cijeli drift ne režu se. To je fizički isti primateljski pojas kao raniji A2, bez dodatne kopije tlaka.

## 4. Pod A oba kanala moraju opstati na istom terminalnom fluidu

Koristimo jedan stalni terminal T_* i stvarni jaki L² trag \(u_*\) iz refiltera A. Duhamel i (2) daju
\[
\|a(t)-u_*\|_2\lesssim_M\nu²/\sqrt{R_j}.
\]
Raniji A refilter dobio je na fiksnom singularnom središtu \(x_*\), za sve dovoljno male r, \(\int_{B_r(x_*)}|u_*|²\ge c_M\nu²r\). Uzmi \(r=L_M\nu²/R_j\) s dovoljno velikim, fiksnim L_M tako da L² pogreška ne može izbrisati lokalnu kinetičku masu. Hölder na kugli daje \(\|a(t)\|_4^4\gtrsim_M\nu^4/r\asymp_M\nu²R_j\). Gornja ograda slijedi iz Markov kontrakcije L4 i \(\Phi\lesssim_M\nu²R_j\). Stoga
\[
\boxed{C(t)\asymp_M\nu²R_j,\quad \mathfrak F(t):=\Phi(t)-C(t)\asymp_M\nu²R_j.}
\tag{5}
\]
Druga usporedivost već slijedi iz pozitivnog enstrofijskog dodatka. Točno **dvije istodobne potrebe**, ne dva neovisna fluida:
\[
\int_{t_a}^{t_{a+n}} C'/C = n\log2+O_M(1),
\]
\[
\int_{t_a}^{t_{a+n}}\frac{J_*-d\nu\|v\|²}{\mathfrak F}
=\log\frac{\mathfrak F(t_{a+n})}{\mathfrak F(t_a)}
 +\int \nu(\mathcal D+\ell G)/\mathfrak F
\ge n(\log2+\delta_M)-O_M(1).
\]
Drugi strogi jaz koristi isti Codexov \(\liminf n^{-1}\int\nu G/\Phi>0\). Originalni kvadrat i svi povratci ostaju.

Iz (2), (3) i ranijeg donjeg zahtjeva \(\sum_j R_j³\nu^{-7}\int_{I_j}V\gtrsim_M n\), dobiva se
\[
c_M n\le\sum_{j=a}^{a+n-1}R_j³\nu^{-7}\int_{I_j}V(t;T_*)\,dt\le C_M n .
\]
Dakle ista terminalna varijanca mora ostati na prirodnoj skali. Nema kontradikcije s običnom energijom: NS reskaliranje \(u_\lambda(x,t)=\lambda u(\lambda x,\lambda²t)\) pri fiksnoj ν šalje svaki fizički kinetički trošak E ili V u \(\lambda^{-1}\) puta, a \(\int J_*/\mathfrak F\) ostaje invarijantan. Zato konačan kinetički budžet sam po sebi ne može jamčiti fiksnu neskaliranu cijenu za svaki kritični rekord. Potrebna je dodatna dinamička kontrola **istog** fluida, ne pretpostavljeni divergentni fizički trošak.

## 5. Zajednička tlačna ograda centara i kubične deformacije — egzaktni Schurov uvjet

Ovo je novi neovisni cilj, koji nije sama log bilanca. Na istoj putanji, istom terminalu i istom bloku N potpunih rekorda definiramo stvarne gradijentne testove
\[
A_t=\frac{Q K^*q(a)}{C},\qquad H_t=\frac{Q[q(u)-K^*q(a)]}{\mathfrak F},\quad Q=I-\Pi.
\]
Nema prisilnog predznaka u vremenu. U bloku, normiraj 
\[
x=-\frac1N\int\langle b,A_t\rangle=\frac{\Delta\log C}{N},\quad
y=-\frac1N\int\langle b,H_t\rangle=\frac1N\int J_*/\mathfrak F,\quad
w=\frac1N\int\nu\|b\|²/\mathfrak F.
\]
Neka je Gramova matrica \(\begin{pmatrix}A&B\\B&D\end{pmatrix}\) stvarnih vremensko-prostornih testova s težinom \(\mathfrak F/\nu\) i faktorom \(1/N\). Dakle npr. \(A=N^{-1}\int(\mathfrak F/\nu)\|A_t\|²\). Jedna ista b sila daje \((x,y)G_{\rm Gram}^\dagger(x,y)^T\le w\); degeneracije čitati u stvarnom prostoru slike. Ako A>0, \(S=D-B²/A\ge0\), tada za S>0
\[
w=x²/A+(y-B x/A)²/S+w_\perp,\quad w_\perp\ge0,
\tag{6}
\]
gdje je \(w_\perp\) tlak ortogonalan na oba prostorno-vremenska testa u zajedničkom normiranom Hilbertovu prostoru. Ako S=0, nužno y=Bx/A; ako A=0, x=0, što na dugim A blokovima zbog (5) nije moguće. Nema zbrajanja nezavisnih tlačnih kvadrata. Testni Gram je pod A uniformno O_M(1) po bloku: \(\|q(a)\|_2\le\|u\|_6³\lesssim R_j^{3/2}\) i (5), stoga težinski kvadrat po rekordu O_M(1).

**Isti postojeći kvadrat.** Iz Codexa \(v=-c_{\rm conv}-\gamma\nabla e,\ Qv=b-\gamma\nabla e,\ G=\|\nabla e\|²\). Za bilo koji fiksni \(0\le\theta<1\), stavi
\[
a_\theta=d\gamma²+(1-\theta)\ell,\quad
c_\theta=\frac{d(1-\theta)\ell}{a_\theta},\quad \alpha_\theta=d\gamma/a_\theta.
\]
Točno
\[
d\|v\|²+\ell G=c_\theta\|b\|²+\theta\ell G+d\|\Pi v\|²+a_\theta\|\nabla e-\alpha_\theta b\|².
\]
Ovo je **alternative completion of the same original square**, nikada dodatna rezervna disipacija. Za θ=0, \(c_\theta=0.01128865979...\); θ=1/2, \(c_\theta=0.00568008485...\). S (6) i egzaktno potpisanim log bilancom,
\[
\frac{\Delta\log\mathfrak F}{N}+\frac1N\int\frac{\nu[\mathcal D+\theta\ell G+d\|\Pi v\|²+a_\theta\|\nabla e-\alpha_\theta b\|²]}{\mathfrak F}
= y-c_\theta w
\]
\[
=\frac BA x+\frac{S}{4c_\theta}-c_\theta\frac{x²}{A}
-\frac{c_\theta}{S}\left(y-\frac BA x-\frac{S}{2c_\theta}\right)²-c_\theta w_\perp .
\tag{7}
\]
Degenerirani S=0 čita se izravno iz (6). Stari square i Gram ostatak ne računaju se dvaput.

**Nužnost za hipotetski A.** Uz (5), \(x=\log2+O_M(N^{-1})\) i odvojeni Codexov pozitivni G jaz, za θ>0 lijeva strana (7) barem \(\log2+\theta\ell b_*(M)-O_M(N^{-1})\). Dakle novi precizni dovoljan gornji cilj jest
\[
\boxed{\frac BA x+\frac{D-B²/A}{4c_\theta}-c_\theta x²/A\le \log2+o(1)}
\tag{8}
\]
na neograničenom zajedničkom nizu blokova, ili još jači stvarni signed (7) sa svim negativnim kvadratima. Član B/A zadržava stvarno međukanalno poravnanje, Schur S mjeri dio unutarnjeg kubičnog testa koji nije isti rad kao centri. Puni tlak mora podmiriti oba kanala, ne samo jedan. **(8) još nije dokazano.** Ovo je oštra kvadratna prepreka; A gornji log cap ne slijedi iz obične energije ni iz samog Schurova identiteta. Iz B (1) ostaje opća adaptivna varijanca, no (5) i blokovne nužnosti nisu prenesene na sve iznimke.

## 6. NEMESIS: stvarna pasivna kontrola i neovisni projected Gram

Periodička puna 2D3C klasa \(u_h=e^{-\nu t}(\sin y,\sin x)\), \(p=e^{-2\nu t}\cos x\cos y\), \(w(0)=\cos x+\cos y-\cos(x+y)\), ν=.02. Stvarni vertikalni razvoj je pasivan; ne treba ga mijenjati, jer z_s i g_s ne ovise o z pa drift u_h egzaktno opisuje puni transport. Izvor t=0, terminal T=1. Pet pasivnih komponenti: tri u0 i dva ∇p0; Fourier Galerkin ±N, RK4, prostorna kvadratura točnih četverostrukih Fourierova produkta 4N+1 po osi. Četiri kontrole N8,N12,N16, dt=.005,.0025.

| Veličina N16 dt=.0025 | Vrijednost |
|---|---:|
| F(0) | −.250000000000000 |
| F(1) | −.246175821175354 |
| J_* iz ruba | +.003824178824646 |
| D²q član, potpisani doprinos | +.014672492809190 |
| Dq gradientni član | −.010848360230725 |
| maksimalni kvadraturni defekt kroz T | 6.35e−8 |
| V(0;1), endpoint | .080308976466418 |
| ν integral pasivne ∇z² | .080309550379264 |
| max vanjski spremljeni rep | 1.34e−17 |

Dva velika signed člana treba zadržati zajedno. Numerika je kontrola točne (4), nije dokaz njezina znaka na singularnom repu. Jednostavan egzaktni kratki protivnik univerzalnog predznaka: na toj početnoj konfiguraciji J=.25 i \( \int D²q(u_0)[\partial u_0²]\cdot b=-.5\) iz ranijeg racionalnog Fourier audita; \(\Delta b=-2b\), pa \(\partial_T J_*(0;0)=1.5\nu>0\). Za legalni početni \(-u_0\) isti b je kvadratni Poissonov tlak, odd kubična dva člana mijenjaju znak, te kratki \(\partial_T J_*<0\). Ne pretpostavlja se isti drift za različita početna polja, samo početni derivative. Oba su stvarni puni 2D3C podaci.

Zasebna forward/backward reprodukcija u trenutku t=0: izračun \(K^*q(Ku_0)\) punom adjungiranom integracijom, pa **Leray gradientni** Q testovi (bez normalizacije C i F, radi provjere izvornog sparivanja). N12 dt=.0025:
- A=.564694033200644, D=.0475265858220363, B=.116005075104045, S=.0236956673800248;
- stvarni \(C'=.246175821174278,\ J_*=.00382417882572244\); neovisna prethodna F ruba razlika \(1.36e-15\).
- \(\|b(0)\|²=.5\), minimalna zajednička Gramova kvadratna cijena .199544898790611, dakle **39.9089798%** stvarnog kvadrata. N8 dt=.005 daje 39.8830298%. Ovo je točan geometrijski minimum za dva mjerena rada u konačnom spektru; nije tvrdnja da tako mali tlak može stvarno zadovoljiti punu NSE. Nije blokovno normirani Gram iz (7) i ne uspoređuje se s log2 kao da jest.

[Reprodukcija](passive_terminal_joint_pressure/reproduce.js) (node reproduce.js pair ili gram), [rezultati](passive_terminal_joint_pressure/results.json). Nisu certificirane kontinuumske vremenske/prostorne pogreške.

## 7. Status

DOKAZANO: (1), (3), (4), terminalni limit regularnih pasivnih testova, ista dva Gramova kvadrata (6)–(7), dijeljenje originalnog Codexova kvadrata bez nove rezerve. UVJETNO A: (2), (5), nužni zajednički \(\log2+\delta\) jakog terminalnog relativnog rada na prirodnoj skali i uvjet (8). B: (1) i opći potpisani testovi, ali ne univerzalna skalna usporedivost. OPOVRGNUTO: proizvoljni predznak dvovremenskog gubitka/zatvaranje iz same fizičke energije ili resetiranja terminalnih zona. NUMERIČKI: sve četiri pasivne kontrole i dvije projected Gram kontrole, s navedenim defektima.

OPEN: stvarni gornji Schur/cross cap (8) ili izravni signed (7), odnosno nemogućnost da jedna Poissonova dinamika beskonačno obnavlja oba kanala. Nije dokazano da uvjet izlazi iz pune 3DNS. Obje grane i globalna regularnost OPEN. ¾D₃ strogo netaknuto.
