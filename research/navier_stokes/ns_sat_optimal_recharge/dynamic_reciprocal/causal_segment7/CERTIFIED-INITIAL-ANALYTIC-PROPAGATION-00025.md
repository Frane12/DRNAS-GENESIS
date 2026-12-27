# Certified initial continuum propagation: analytic residual, actual signs, all Fourier remainder

25 Dec 2026. **Actual rigorous local continuum periodic enclosure for strongest CORE seed from t=0** using exact all-generated-mode degree2 NS center and full residual. This is not a finite-Galerkin tail criterion and not certification of future turns. It proves initial H,H′,P,D,P′,D′ signs across [0,1/4000]; short local interval [0,1/100000] also pressure/Γ′ and critical S bounds. Extend only by carrying actual error enclosure; no reset. Independent audit requested. 3/4 D3 untouched.

## 1. Analytic-error propagation, independent of inverse-viscosity heat bound

Use periodic Fourier series, vector coefficient Euclidean norm (componentwise exact rational sums dominate it), ℓ¹ analytic norm ||u||_σ=∑_k e^{σ|k|₁}|û_k|. Define D_m norm weighted by |k|₁^m. For exact solenoidal center v(t), full unclipped residual r=v_t−νΔv+ℙ(v·∇v). With actual w=u−v, projection contraction in Euclidean complex vector norm and triangle |p+q|₁≤|p|₁+|q|₁,
D^+||w||_σ ≤ (σ′+||v||_σ+||w||_σ)|||D|w||_σ + |||D|v||_σ ||w||_σ + ||r||_σ,
dropping only the favorable linear heat term −ν∑|k|² e^{σ|k|₁}|ŵ_k| in the **error** equation, not physical dissipation. Bound W=||w||_σ by R, choose actual adapted σ′≤−(M+R) with M upper of ||v||σ; if L≥|||D|v||σ and ε_a initial inherited error,
**W(t)≤e^{L(t-a)}[ε_a+∫_a^t||r(s)||σ ds]**.
If right side<R and σ stays positive, bootstrap closes the same actual solution across slab. Rigorous periodic continuum justification: perform this estimate on larger finite Galerkin balls containing every center mode, projected full residual no greater than its total norm; center unchanged, actual cutoff approximants uniformly analytically bounded at lower radius. Compactness in lower analytic/Fourier/Sobolev norm yields classical continuum solution with actual full equation, uniqueness gives original trajectory. No discarded generated residual modes. Nonzero σ controls all fixed derivative sup errors. Future slabs must carry R and actual current σ; can only increase validated analytic radius with separate smoothing estimate. If the certificate loses margin or radius, that can occur even for perfectly smooth dynamics. It is not physical singularity or a preordained numerical time.

## 2. Concrete first interval from actual exact seed

Actual abc=(0,−1,1,−1),h=1,ν=1/46750, volume mean normal [0,2π]^3. E0=91/32, Z0=121/16, P0=1/4,D0=1/4000,H0=999/4000. Exact all-mode center v=a0+t a1+t² a2, residual coefficients n=2,3,4 (lower orders exactly zero), support extends up to (n+2)K0_1, K0_1=3. Exact independent coefficient norm and center polynomial data:
https://github.com/Frane12/DRNAS-GENESIS/commit/42dc7f7a66cce9323a52361205b84babeda28f9e
https://github.com/Frane12/DRNAS-GENESIS/commit/ffbd1ad2e7c1e509687ce1d7a4580dd5448c7999.
Safe componentwise ceil D_m coefficients m=0,1,2,3:
a0 [12,22,46,106], a1 [29,89,292,1003], a2 [93,342,1377,5943].
Full projected residual n2 [866,3932,19108,98592], n3 [799,4135,23123,137905], n4 [1627,9011,54135,348641], including all raw/new output frequencies after projection, no cutoff. D4 center bounded via max support 3,6,9 times D3 coefficients.

Choose h=1/4000, σ(t)=1/10−18t≥.0955, actual initial error0. For σ≤.1 use rigorous positive-exponential rational upper bounds e^.3<1.35,e^.6<1.83,e^.9<2.46 and e^1.2<4,e^1.5<5,e^1.8<7. Then Mcalc<16.214≤17, Lcalc<29.741≤30. Residual time integral ≤∑_{n=2}^4 ceil_residual_n e^{.3(n+2)} h^{n+1}/(n+1); multiply e^{30h}; exact rational result upper 1.818143e−8<2e−8. Thus choose R=2e−8<1, σ′+M+R<0. Certified.
All nonzero modes outside v support: ∑ e^{σ|k|₁}|û|≤R there (analytic weighted spectral tail), derivative/error D_m(w)≤R sup_{r≥0}r^m e^{−σr}. Conservative safe m0..4 bound R×[1,4,64,1700,65536] (σ≥.095,e>2.7). All exponential estimates verified by finite rational Taylor sum + geometric tail in companion JS, not floating truth claims. Both u,v actual bounds D_m ≤[13,23,47,107,321].

## 3. Exact interval enclosure P,D,P′,D′ with full actual center error

Let N(u,v)=−ℙ(u·∇v), A=−Δ. D_m N(u,v)≤∑_{j=0}^m binom(m,j) D_j u D_{m−j+1} v. Norm difference obtained by telescoping actual u,v in each product (no physical sign assumptions). Let F(u)=N(u,u)−νAu, so derivative errors D_m(F(u)−F(v))≤δN_m+νε_{m+2}, m=0,1,2. P=⟨Au,N⟩, D=ν||Au||², P′=⟨AF,N⟩+⟨Au,N(F,u)+N(u,F)⟩, D′=2ν⟨Au,AF⟩. Actual P′,D′ at center vs derivative of its polynomial P(v(t)),D(v(t)) must include v_t−F(v)=r. Code explicitly includes DP(v)r and DD(v)r magnitude in error bound, not equating approximate time derivative with actual NS.

Exact center polynomials over t∈[0,1/4000] bounded term-by-term in rational arithmetic, then the analytic norm errors give outward-rounded intervals:
|actual term|lower|upper|
|---|---:|---:|
|P|.24954669|.25166101|
|D|.00024999742|.00025001867|
|P′|4.05046478|5.61117908|
|D′|.00006040274|.00006828559|
|H|.24929667|.25141102|
|H′|4.05039650|5.61111868|
All positive. Exact rational endpoints stored in JSON; displayed decimals rounded outward conservatively. Thus no global H turn in this verified nonzero initial slab of this actual continuum periodic solution. Restriction: not a rigorous whole-space result for arbitrary data and not remotely close to time .38 yet. Error evaluated from exact algebraic center and entire residual, not estimated by N/dt agreement.

## 4. Local anisotropic pressure, gradient and critical stock interval, shorter slab

For selected actual pair U0=(1,0,1), V0=(5,0,0) velocities at x0=(π/2,0,π/2),y0=0, ν same, on [0,1/100000] choose same σ rule, error R=2e−12; exact analytic residual bound <1.155024e−12. Before moving positions, D_m(u−u0) bound h D_ma1+h² D_ma2+ε_m; in particular velocity <.000291, gradient <.000891, third derivative <.010031. Exact pair displacement via scalar Gronwall with D1u0≤22:
|x−x0|<16e−6, |y−y0|<51e−6.
Gradient difference between pair and initial ≤2*.000891+46*(67e−6)<.005. Actual pressure K=∇²p from −Δp=trG², K⁰ tracefree multiplier Frobenius norm≤1. At same point K change ≤(D1u+D1u0) D1(u−u0)≤45*.000891; initial Fourier ∇K norm≤2 D1u0 D2u0≤2024, so paired total K/K⁰ difference <.216 including both displacements. Initial actual strain norm≤|δG0|=sqrt(23/4)<2.4, ||δK⁰0||<6, so **P_Γ=−δS:δK⁰ ∈ (7.1463,8.2454)** using exact PΓ0=1847/240 and error .54948 (round outward).
For Γ′, exact DG=−G²−K+νΔG. Endpoint initial G norms<3 each, pressure Hessian norms<4 each, exact initial ΔG finite (see CORE source). Paired Δ(δDG)<.25, because quadratic G change <.030025, pressure change <.216, actual visc lap-gradient term tiny (D3 diff+initial D4u0 times pair movement). Initial |δDG|<27. Thus Γ′ initial8915039/1122000 with error .73625, **Γ′>7.2094** over this slab. No artificial trajectory reset or new pressure field requirement.
Critical S=B/ρ³ with W=1, h_e=r²/(r+1)u, exact initial J=250/3−3e, p_n q=125/4−3e,e=2/(1+√2). B0=κJ+3p_n q and ρ0=π/√2, so initial S∈[9.6,9.9] by rational π and sqrt2 bounds. Total endpoint velocity variation ≤.0021, separation variation≤67e−6; |Dh_e|≤16 on these actual endpoint neighborhoods, |δh_e0|≤27, |d0|<4.2, |δn|≤2δρ/(ρ0−δρ). Direct product estimates give B/S errors ≤.7/.08, so S∈[9.52,9.98]. This is a true storage enclosure (no claim yet of certified critical S′ sign near later turn). Exact local f/h bounds stored and verified by rational script.

## 5. Adaptive propagation and limits

At end of a slab pass actual analytic σ and error R to next center (any recentering/projection approximation adds its actual difference). Choose largest certified h with same residual/bootstrap inequality and desired event interval widths; shrink if required. To certify crossing need two actual sign-enclosed times and preferably a transversal derivative enclosure; if no prior sign excluded cannot claim first turn. Tangent prediction and numerical adaptive histories still separate. This first proof-of-concept is very conservative. It does NOT certify the .35772/.38119 events; doing so requires many validated steps or much sharper enclosure/tangent propagation. Error can accumulate due estimates rather than physical instability. Boundedness of a true state norm on finite interval can ensure a uniform valid local step for exact states (non-Zeno if chosen policy takes a fixed fraction and residual verification can achieve uniform margin), but proving uniform norm up to a potential singular time is the original issue. Exact prior scalar compatibility obstruction (and repaired variants) shows finite E and local time lower bound ∼Z^-2 alone do not rule out infinitely short steps. The new actual certified step is not a cumulative R_rem bound. No numerical claim that later event times are continuum-certified. 

Companion JS performs exact BigInt rational checks, exponential majorant, all center/error bounds and signs. Stored JSON decimal previews for convenience plus exact rational endpoints; not an external proof-assistant certificate. Independent agent audit to follow.
