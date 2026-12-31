# CORE: materijalni frame tlačnog odziva i egzaktni kontratest relativnog Hessiana

31.12.2026. Nastavak [spektralnog repa i adaptivnog framea](MIDDLE_CORE_PRESSURE_GRAM_SPECTRAL_TAIL_ANALYTIC_FRAME.md), isti fluid, isti terminal T, isti tlak b=∇p. ¾D₃ netaknuto. Opći A/B OPEN.

## 1. DOKAZANO: cjelovita materijalna primopredaja akcije

Na kompaktnom unutarnjem regularnom intervalu [a,b]⊂(0,T), iz prethodnog CORE-a uzmi lokalno analytic frame E=(e_i) prostora stvarnih ponderiranih sondi S_t. Označi P=EE*, R=I−P, B=−√(ν/F)b, B_P=PB,B_R=RB, \(\mathscr L=\partial_t+u·∇−νΔ\). P je subspace projector, NE Leray Π. Frame realno ortonormalan, H² spatial regularity iz analytic H² stupaca (ako Taylor koeficijenti iščezavaju u L², iščezavaju i u H²). Izolirane rank-loss točke pokriva generic analytic extension, bez dodatne akcije na nul-mjeri.

Definiraj \(\dot P_m=\partial_tP+[u·∇,P]\) (material covariant derivative). Na glatkim poljima samoadjungiran jer advection skew, \(\dot P_m P+P\dot P_m=\dot P_m\), stoga P\(\dot P_m\)P=R\(\dot P_m\)R=0. Na stalnom rangu
\[
\dot P_m=R(D_t S)S^\dagger + [R(D_t S)S^\dagger]^* .
\tag{M1}
\]
Dokaz diferenciranjem PS=S, identity na Ran S i selfadjointness. Zajednička scalar težina √(F/ν) nestaje iz normalne komponente \(R D_t S\); nema umjetnog F'/F subspace rotation. Na izoliranim padovima koristi već analytic frame umjesto izravnog pseudoinverse dijeljenja.

Neka \(\Omega_{ij}=\langle e_i,D_t e_j\rangle\) (skew jer ∂t〈ei,ej〉=0 i div u=0). Orthogonal O solves \(O'=-\Omega O\); zamjena E→EO daje \(E^*D_t E=0,\ D_t E=\dot P_m E\). Ovo je material parallel frame, odvojio stvarni prijenos između prostornih odgovora od rotacije koordinata unutar istog spana.

Za \(h=E^*B\), odatle
\[
\boxed{h'=E^*\mathscr L B-\nu(\langle\nabla e_i,\nabla B\rangle)_i+
E^*\dot P_m B_R.}
\tag{M2}
\]
Nema \(\dot P_m\) regeneratora iz B_P samog! **Mijenjanje framea doprinosi stvarnim koeficijentima samo koliko se ista tlačna sila nalazi izvan spana.** Ako B_R=0, taj dio nestaje egzaktno, neovisno o brzini rotiranja. \(\mathscr L B=-\sqrt{\nu/F}\mathscr L b-(F'/2F)B\) čuva stvarni materijalni trzaj.

Još čišće \(\tilde h=\sqrt{F/\nu}\,h=-E^*b\):
\[
\tilde h'=-E^*\mathscr L b+\nu(\langle\nabla e_i,\nabla b\rangle)_i-E^*\dot P_m Rb.
\tag{M3}
\]
Težina sada ide samo na action integral, ne na prividni divergentni izvod. Za adaptive test s konstantnim \(\bar{\tilde h}\) po ćeliji, rekonstrukcijski fizički test je √(ν/F) E\bar{\tilde h}. Izbor običnog srednjaka daje
\[
 I_{\rm loc}-I_{\ell,\rm weighted\ adaptive}
 \le \frac{\ell^2}{\pi^2}\sup_{[a,b]}(\nu/F)\int_a^b|\tilde h'|^2\,dt .
\tag{M4}
\]
Na svakom komadu framea, F>0 za neconstant fluid. Ovo nije fixed original coefficient space. Ne zahtijeva F′, ali traži stvarni \(\mathscr L b\), difuzijski odgovor i normalni renewal residual. Normirane veličine mogu biti velika cijena na rastućim blokovima, M4 nije uniformni cap.

Za obje komponente jedna egzaktna action bilanca:
\[
\begin{aligned}
\tfrac12(\|B_P\|^2)' +\nu\|\nabla B_P\|^2
 &=\langle B_P,\mathscr L B\rangle -\nu\langle\nabla B_P,\nabla B_R\rangle+\langle B_R,\dot P_m B_P\rangle,\\
\tfrac12(\|B_R\|^2)' +\nu\|\nabla B_R\|^2
 &=\langle B_R,\mathscr L B\rangle -\nu\langle\nabla B_P,\nabla B_R\rangle-\langle B_R,\dot P_m B_P\rangle.
\end{aligned}
\tag{M5}
\]
Proof: \(D_t(PB)=P D_t B+\dot P_m B\), divergence-free transport ne radi u L². Zbrajanjem prijenos nestaje, difuzijski cross se mora zadržati **dvaput sa stvarnim predznakom** da se dobije jedna −ν‖∇B‖². Nema novog budžeta iz dvaju pojedinačnih kočenja. Za signed probe A koji je u span-u, \(j_A=-〈b,A〉=\tilde h·(E^*A)\), diferencirati oba faktora. Jojo se može analizirati bez sorted eigenvectors' sign flips. Ograda M2–M5 smanjuje problem na fizički normalni prijenos i difuzijski cross, ali sama ne ograničava apsolutnu obnovu na beskonačno mnogo rekorda.

## 2. Stvarne direct/coarse sonde: svi komutatori i oba heat znaka

A_d=Q q(u), A_c=Q K* q(a), q=∇Ψ, H=D²Ψ, a=Ku,a′=−Kb. D_t−νΔ u=−b. Stvarni generator adjoint \(K^*\)'=−(u·∇+νΔ)K^*\). Stoga
\[
\begin{aligned}
D_t A_d&=\nu\Delta A_d+[u·∇,Q]q(u)-QH(u)b-\nu Q D^3\Psi(u)[\nabla u,\nabla u],\\
D_t A_c&=-\nu\Delta A_c+[u·∇,Q]K^*q(a)-QK^*H(a)Kb .
\end{aligned}
\tag{M6}
\]
Za razliku dobiva se νΔ(A_d+A_c), zajednički commutator i signed pressure Hessian defect:
\[
\mathcal H_\Psi=\langle b,H(u)b\rangle-\langle Kb,H(a)Kb\rangle .
\tag{M7}
\]
Q ne smije biti izbačen iz frame derivative, samo u sparivanju s b=Qb. Za Ψ=|v|²/2, M7≥0 iz L² contraction; za p4, Ψ=|v|⁴/4, slijedeći kontratest dokazuje da pretpostavka M7≥0 **nije valjana** za sve legalne pune 3DNS.

## 3. Egzaktni egzistencijski kontratest na punoj periodičkoj 3DNS

Neka \(h=A(\sin y,-\sin x)\) i \(\theta=L(f_\delta-\langle f_\delta\rangle)\), \(u=(h,\theta)\), \(f_\delta=(\delta^2+2-2\cos x+2-2\cos y)^{-1/2}\). Svi periodički glatki, div u=0, nema z ovisnosti. Neforsirani puni NS očuva 2D3C; horizontalno \(h(t)=e^{-\nu t}h(0)\), scalar θ rješava stvarni advection-diffusion, b(t)=A²e^-2νt(sin x cos y,cos x sin y,0), neovisno o θ. Poznata fizikalna struktura [Biferale et al.](https://biferale.web.roma2.infn.it/a226.pdf). Ovo nije izbacivanje tlaka ili forcing.

Fiksni source t=0 i pomični terminal τ>0. \(z_\tau=U(\tau,0)u_0,\ g_\tau=U(\tau,0)b_0\) pasivna DVA ulaza na istoj stvarnoj brzini. Φ(z,g)=|z|²|g|²+2(z·g)² = g^T D²Ψ4(z)g. Cjeloviti materijalni transport u derivaciji prostornog integrala nestaje (div u=0). Na τ=0
\[
\frac d{d\tau}\int\Phi(z_\tau,g_\tau)\Big|_0=-\nu\int\sum_i D^2_{z,g}\Phi[(\partial_i u,\partial_i b)]^2 .
\tag{M8}
\]
Ta Hessian quadratic form nije jointly convex: duž z↔g anti-correlated incrementa može biti negativna. Treba stvarni b, ne proizvoljno birani.

Normaliziranim cell average i \(\Delta h=-h,\Delta b=-2b,\langle\Phi(h,b)\rangle=3A^6/4\) horizontalni dio u M8 je −(9/2)ν A⁶. Vertikalni dodatak \(\theta²|b|²\) daje egzaktno
\[
\nu A^4 L² J_\delta,\quad
J_\delta=\left\langle (f_\delta-\langle f_\delta\rangle)^2(6\cos2x\cos2y-2)-2w|\nabla f_\delta|²\right\rangle,\quad w=(1-\cos2x\cos2y)/2 .
\tag{M9}
\]
Iz 2〈θΔθ w〉+2〈θ² b·Δb/A⁴〉/L² i integracije po dijelovima. Blizu (0,0), w=r²+O(r⁴), Δw−4w=4+O(r²), fδ=(δ²+r²+O(r⁴))^-1/2. Na anularnom području δ≪r≪1, fδ∼1/r, |∇ fδ|∼1/r²: glavni integral svakog log sidra daje 4−2=2 puta ∫r^-2. Rigorozno \(J_\delta = (1/\pi)\log(1/\delta)+O(1)\) u cell mean (2π)^-2 dxdy: u r≤δ oba singularna integrala O(1), δ<r<a uniformne greške O(r²+δ²/r²) u logarithmic integral, izvan a sve uniformno omeđeno. Srednjak fδ bounded; njegove cross promjene O(1). Dakle za dovoljno mali δ i L dovoljno velik, M8 je strogo pozitivan. Kontinuitet → M7 za dovoljno mali τ strogo negativan. **OPOVRGNUTO univerzalno nenegativno relativno p4 Hessian pressure kočenje**, čak na globalno glatkoj punoj periodičkoj evoluciji. Ne opovrgava regularnost.

## 4. Prijenos predznaka na legalni, čak globalno regularni R³ početni podatak

Za fiksne δ,L s pozitivnim M8, Fourier-polynomial approximation fδ−mean u C² zadržava pozitivan strict sign i srednjak nula. Označi tako dobiveni periodic U, J(U)>0 je M8 heat-side derivative, b_U=−Q c(U). Oba su konačne trigonometrijske sume, c(U) nema mean po div U=0. Uzmi realnu nenultu Schwartz χ compact Fourier support i \(u_0^\varepsilon=\Pi[\chi(\varepsilon x)U(x)]\). Svi nonzero carriers odvojeni od nule. Rescaled smooth symbol Taylor za Π pokazuje \(u_0^\varepsilon=\chi(\varepsilon x)U+O(\varepsilon^{1-3/p})\) u svakom W^{k,p}, main O(ε^-3/p). c(u) = χ² c(U)+isti error; Q na svakom nonzero carrieru c(U) (χ² compact spectral envelope) daje \(b^\varepsilon=\chi² b_U+O(\varepsilon^{1-3/p})\) u W^{k,p},1<p<∞. Cjelokupna error ima Q Lp bound, bez pretpostavke missing low mode.

M8 integrand homogena polinomna kombinacija dvaju u (ili derivative) i dvaju b (ili derivative), sa stvarnom χ^6. Hölder p=4 na četiri faktora daje O(ε^-2) ukupnu grešku, main O(ε^-3). Oscillatory averaging:
\[
\varepsilon^3 J(u_0^\varepsilon)\longrightarrow J(U) \int_{\mathbb R^3}\chi^6>0 .
\tag{M10}
\]
Zato za dovoljno mali fiksni ε legalni R³ Schwartz solenoidalni početni uvjet ima M7<0 za dovoljno rani terminal po lokalnoj strong NS. Možemo ga još pomnožiti stvarnom konstantom λ>0 toliko malom da početna L3 zadovolji dokazani p3 kriterij; b se kvadratno skalira i M8 nakon transport cancellation homogena je reda λ⁶, stoga predznak opstaje. Dobivamo **globalno regularan R³ kontraprimjer** za univerzalni pozitivan M7, ne samo abstraktni scalar izbor. Točna globalna regularnost tih podataka iz već auditiranog malog L³ kriterija, ne iz M7. Nije tvrdnja da su velike amplitude ove lokalizirane familije sve pokrivene.

## 5. NEMESIS početna derivacija, bez vremenske simulacije

[JS](pressure_hessian_material_frame/reproduce.js) · [sve kontrole](pressure_hessian_material_frame/results.json). A=ν=1, L=4, midpoint 512²,1024²,2048². Izračun M9 (osigurani full true pressure, bez izračuna budućeg K). Na 2048²:

| δ | Jδ | M8 = −4.5+16Jδ |
|---:|---:|---:|
| .10 | .04322501 | −3.80839989 |
| .04 | .26820280 | −.20875518 |
| .02 | .46751347 | +2.98021552 |
| .01 | .67793166 | +6.34690652 |
| .005 | .89370338 | +9.79925414 |

Za δ=.02, 1024²→2048² M8 razlika 2.56e−7. δ=.005 još REFINE, sačuvana gruba mreža. Numerička kvadratura daje illustration, ne dokazuje predznak za konkretni δ bez interval enclosure; M9–M10 analitički egzistencijski dokaz potpun. Nije izračun stvarnog terminalnog h(t) kroz vrijeme.

## 6. Status / nova najmanja meta

**DOKAZANO:** M1–M6 zajednički physical frame, signed primopredaja, bez dvostruke difuzije, rotation term samo iz orthogonal pressure residual; M9–M10 legalni kontratest (periodic i R³) za automatski povoljan p4 Hessian. **OPEN:** kumulativni signed saldo M5/M6 na A/B rastućim blokovima, uključuje normalni transfer, difuzijski cross, commutator, stvarni Hessian i ℒb. Ne pokušavati dokazivati nemoguću pointwise M7≥0. Cilj ostaje \(\mathcal F\) bazirana ukupna \(\log2\) cijena po rekordu, ne broj negativnih predznaka. ¾D₃ netaknuto.
