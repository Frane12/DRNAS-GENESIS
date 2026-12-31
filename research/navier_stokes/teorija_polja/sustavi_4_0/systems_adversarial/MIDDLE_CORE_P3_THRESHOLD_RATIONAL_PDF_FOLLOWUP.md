# CORE: dopuna dostavljenog neovisnog PDF-a DRNAS_CORE_p3_Gram_trzaj (1)

31.12.2026. Svih 11 stranica pročitano. Usporedba s [prvim CORE auditom](MIDDLE_CORE_SHARP_P3_PDF_AUDIT_AND_SAME_SCALE_HELICAL_CLASS.md), [G1–G5](MIDDLE_CORE_HEAT_REFERENCE_OVERLAP_PRESSURE_AND_JERK.md), [spektralnim auditom](MIDDLE_CORE_PRESSURE_GRAM_SPECTRAL_TAIL_ANALYTIC_FRAME.md), [materijalnim frameom](MIDDLE_CORE_MATERIAL_GRAM_FRAME_PRESSURE_HESSIAN.md). GLOBAL REGULARITY općenito OPEN. ¾D₃ netaknuto.

## 1. DOKAZANO: točni p3 prag i pooštrenje

Iz istog nultog integrala nestlačivosti, za λ∈[−1,1] uz Aλ=2−9λ²/4, Bλ=5(1+λ)/2−Aλ pozitivne, vrijedi
\[
D\ge A_\lambda D_m+B_\lambda D_\parallel\ge2\sqrt{A_\lambda B_\lambda}\sqrt{D_mD_\parallel},\quad
R_\lambda=\frac{4\sqrt{A_\lambda B_\lambda}}{3SP_*}.
\]
Nema dodatne disipacije. Originalni λ=5/9 daje točni \(4.99219981990384<R<4.99219981990385\), dakle sam za sebe NE opravdava doslovni uvjet ≤4.9922ν. PDF predlaže λ=279/500 (A=1299431/10⁶, B=2595569/10⁶) i time valjan \(4.99225727745505<R<4.99225727745506\). 
Dalje, derivative \(8(A_\lambda B_\lambda)'=40+54\lambda-135\lambda²-162\lambda³\); jedini pozitivni stationary point ~0.557805569. Izaberi **racionalni** λ=557806/10⁶ uz A,B>0. Egzaktni interval, ne floating-round claim:
\[
\boxed{4.99225771089<R_{\lambda}<4.99225771090}.
\]
[Reprodukcija BigInt](p3_threshold_rational_audit/verify.js): Machin pi alternating rational bounds, rational \(\sqrt2\) adjacent squares, sve usporedbe 18. potencije bez decimalnog reda. Sva 3 lower i 3 upper testa PASS. Formula \(R^{18}=(4/3)^{18}(AB)^9 3^9π^{12}/[2^{12}(2/3)^{16}4^4(1+\sqrt2)^8(2/75)]\).

Dovoljan je npr. doslovni \(\mathcal Y\le4.9922577\nu\) jer strogo ispod egzaktne R; ili zadrži originalni sigurni 4.99. Zamjenjuj R u cijelom P1/P2 i \(\delta=\nu-\mathcal Y/R\), ne samo headline. Ne tvrdi se optimalni mogući 3DNS prag. PDF str.2–5 identiteti, miješani tlak, bootstrap i cijeli p3 continuation već provjereni u ranijem auditu; sada je ispravljen i zaokruženi doslovni prag.

## 2. DOKAZANO: G5 Fourierova ovojnica i nulti mean potencijala

Za finite mean-zero periodic solenoidal V, vektorski potencijal A može se i treba izabrati mean-zero (za k≠0, \(\hat A_k=i k\times\hat V_k/|k|²\), a A_0=0). To je točno pretpostavka koja garantira fixed spectral gap za \(u_0=a\curl[\chi(\varepsilon x)A(x)]\), ε dovoljno mali. Ako se uzme A+\bar A, doprinos \(aε\,(\nabla\chi)(εx)\times\bar A\) je pravi low band i NE gubi se. PDF ispravno zahtijeva ovo preciziranje.

Dodatno: ni arbitrary constant mean ne poništava noviji P2 s α>1/2. Split heat V=V_h+V_l, \(V_l(t)=aε f_{\nu ε²t}(εx)\), f_s=e^{sΔ}[(∇χ)×\bar A]. Scaling i Schwartz heat decay daju
\[
\int\|\nabla V_l\|_\infty\lesssim a/\nu,\quad
\int\|V_l·\nabla V_l\|_3\lesssim a²/\nu,
\]
jer ∥∇ f_s∥∞ i ∥f_s∇ f_s∥3 integrabilni (za velike s standardni 3D L¹ heat decay). Za V_h, W^{k,∞}≤C a e^-cνt, W^{k,3}≤Caε^-1 e^-cνt iz fixed high gap; ∥∇^k V_l∥∞≤C aε^{1+k}, ∥∇^k V_l∥3≤Caε^k uniformno. Zato ∫∥V_l·∇V_h∥3+∥V_h·∇V_l∥3≤Ca²/ν; high self ≤Ca² ε^-1/ν. P2 s \(\mathcal Y\le C e^{Ca/\nu}a²/(νε)\) ostaje, a=ν A ε^α, α>1/2 (α=1/2 uz mali A). Low piece L³=O(a) ne mijenja vodeći high L³∼a/ε. Time i general constant offset pokriven, bez tvrdnje da je low piece high gap. G1 stress iz PDF-a ima stroži α>2/3 i također valjan.

## 3. JOJO, trzaj, Gram i numerička neovisna kontrola

PDF str.6–7 osigurava **uniformno po terminalu** \(g',j'\in L²_t\) za fiksnu nenormiranu familiju iz certificirane globalne klase, uključujući \(q_3(v)=|v|v\), s weak chain rule D²q3 bounded. Provjera: oba passive Ḣ² generatora u smjeru rješavanja imaju isti diffusion i opposite drift; growth coefficient \(\|u\|∞²+S²\|\nabla u\|_3²\) integrabilan iz dokazanih U,E, \(\|\nabla u\|_3²\le S\sqrt{XY}\). Ḣ² propagator bound uniform, q chain ∥Δq(a)∥₂ controlled by bounded ∥a∥∞^{p−2}∥Δa∥₂ uz ∥∇a∥₄²≤3∥a∥∞∥Δa∥₂. Vremenski A_i′ iz \((K^*f)'=-(u·∇+νΔ)K^*f+K^* f'\), f′=Dq(a)a′, a′=−Kb. Stoga g′,j′ L² čuvaju isti tlak. Uniformni derivative bound NE daje uniformnu spectral-tail stopu S1 iz drugog PDF-a jer minor condition constants mogu divergirati. Nema općeg zaključka izvan certificirane klase.

PDF proširenje J8 na p=3: Hölder HΨ term je \(\int |a||Kb|²\le\|a\|_3\|Kb\|_3²\), linearni term s ∥a∥3²∥Kℒb∥3. Za p≥3 generalno \(\int |a|^{p-2}|g|²\le\|a\|_p^{p-2}\|g\|_p²\), pa stari finite-window ratio ostaje O(aσ) (a=local amplitude notation, ne terminal). Ispravno oprez za Q:L∞→L∞, koristi se Oseen kernel ili ∫ heat der utk s derivative pada. Nije uniformno T→∞.

PDF str.10: jedinstven pozitivni geometrijski root polinoma P(s) sa svim pozitivnim nenultim koeficijentima i negativnim constantom ima P′(s)>0 za s>0; njihov precizni interval ε∈(0.28227404385402,0.28227404385404) unutar našeg starog racionalnog bracket-a. Njihov formulu provjeravamo kompatibilno sa starim exact ε=1/4 3499424339/44007851819008. Galerkin p3 pressure bilanca mora zadržati \(\langle |u_N|u_N,(I-P_N)c(u_N)\rangle\); quartic p4 polynomial ne znači da je p3 pointwise spectral truncation exact.

PDF str.11 **dostavljeni neovisni numerički rezultati**, ne rerun u ovoj sjednici: 19 file IDs, 8 reproducibility checks, 49-probe 99.63153% t=0, 72-node route 36.51087% constant weighted, 86.00391% polynomial degree4, 90.02311% weighted adjusted. U T=2 p3 C3′ positive .03036767 t=1.5 i negative −.00772636 t=1.75; registrirati stvarni različiti vremenski obrat, ne univerzalni zakon. 3D rez3 maksimalne razlike b/ℒb/w ≤4.76e−12/2.11e−11/6.30e−11 u istom odsječku; nije continuum certification.

**DOKAZANO:** novi R interval i mean correction P2; p3/Gram/jojo dopune str.6–9 u navedenim domenama. **NUMERIC supplied** str.10–11. **OPEN:** pressure signed total za opće rastuće A/B, singularni uniformni minor bounds i normalni frame transfer. Kontratest iz novog materijalnog izvoda isključuje univerzalno pointwise p4 Hessian sign; ne smije se koristiti kao kočnica bez ostatka. ¾D₃ netaknuto.
