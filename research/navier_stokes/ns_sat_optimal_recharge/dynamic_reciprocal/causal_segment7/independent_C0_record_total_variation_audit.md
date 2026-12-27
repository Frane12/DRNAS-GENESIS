# Fixed-data total variation of actual C0 on true growing records
Independent derivation of alpha_physical new moving-threshold amplitude argument. For nontrivial H1 initial datum, ν>0, ε>0 fixed per history. On actual smooth prefixes U=||u||²,Z=||ω||²>0, f=|ω|, ρ=f²/Z, k=Z′/(2Z)=p−νm, directional stretch ell=ω·Sω/f² where f>0.
 
Define C0=∫[ρ−ε log(1+ρ/ε)], w=ρ/(ρ+ε), d=|∇ω|²/Z. Full normalized density equation (Dt−νΔ)ρ=2ρ(ell−k)−2νd. Differentiating convex integral, integrating incompressible transport and diffusion,
C0′=2∫wρ(ell−k)−2ν∫wd−νε∫|∇ρ|²/(ρ+ε)^2.
Subtract exact total-density balance ∫ρ(ell−k)−ν∫d=0, yielding
C0′=2k ℓ0−2∫(1−w)ρ ell+2ν∫(1−w)d−νε∫|∇ρ|²/(ρ+ε)^2,
ℓ0=∫(1−w)ρ.
At true growing records k>0. Each actual product growing record is also true Z record (for all earlier τ, UτZτ≤UtZt and Uτ≥Ut imply Zτ≤Zt). Let M(t)=max_{τ≤t}Z(τ) locally AC, δ(t)=√(ε M(t)) positive nondecreasing. On true Z records M=Z. Running max derivative equals Z′ a.e. on rising record subset, zero off; contacts/tangencies or infinitely many events do not need boundary count.

Use same actual passive split f≤a+h, ||a||²≤Za, ||h||1≤Mh previously audited (a0≤f0 and f0−a0∈L1, choose a0=f0 for all H1 data). On f≤2a, ℓ0 mass ≤4Za/Z. On f>2a, f≤2h and (1−w)ρ=ερ/(ρ+ε)≤√ε sqrtρ/2. Thus ℓ0≤4Za/Z+√ε Mh/√Z. On true growing records,
∫2k ℓ0 dt≤∫[4Za/M+√ε Mh/√M]dlog M≤4Za/Z0+2√ε Mh/√Z0.
No assumption all intervals are records, and subsets e.g. growing product records covered by nonnegative absolute bound.
 
Stretch term: sup_{r≥0} ε²r/(r+ε)^2=ε/4, so ||(1−w)ρ||²₂≤ε/4 via ∫ρ=1. Hence 2|∫(1−w)ρ ell|≤√(ε Z/2) using ||S||₂=√(Z/2). Physical-time integral ≤√[ε T U0/(4ν)].

Viscosity exact signed combination, rather than separately spending:
A=2ν∫(1−w)d=2νε∫|∇ω|²/(f²+δ²) on records.
B=νε∫|∇ρ|²/(ρ+ε)^2=4νε∫Σ(ω·∂jω)²/(f²+δ²)^2.
Then 0≤B≤2A since f²/(f²+δ²)≤1, so |A−B|≤A. Thus a single lower Hessian bound suffices:
Φδ(f)=f−δ log(1+f/δ), treated as radial function of ω. Φ′=f/(f+δ), radial Hess δ/(f+δ)^2 and tangential 1/(f+δ); continuous C² at zero, convex. Hess≥δ/[2(f²+δ²)] I, since (f+δ)^2≤2(f²+δ²). Therefore A≤4νε/δ ∫Σ D²Φδ[∂jω,∂jω].
 
Use globally monotone δ(t)=√(ε M), not separate record-window restart. ∂δΦ=−log(1+f/δ)+f/(f+δ)≤0, δ′≥0 a.e. Full material scalar equation gives
(Dt−νΔ)Φδ(ω) = DωΦδ·Sω−νΣ D²Φδ[∂jω,∂jω]+δ′∂δΦδ.
Here |DωΦδ|≤1, Φδ≤f²/(2δ), integrable storage. At compact smooth prefixes δ locally AC and bounded below; chain and integration by parts justified by spatial cutoff. Transport boundary ≤C R^-1√U√Z (Φ≤f), diffusion ≤C R^-1/2ν√Z; vanish. ∂δ contribution nonpositive with nonnegative cutoffs, may discard without unknown time variation. Thus one actual full-history bound
ν∫₀ᵗ∫Σ D²Φδ[∂jω,∂jω] ≤ Z0/(2δ0)+∫ Z/√2 ≤ Z0/(2δ0)+U0/(2√2ν), δ0=√(ε Z0).
Consequently on true records ∫|A−B|dt≤(4ε/δ0)[Z0/(2δ0)+U0/(2√2ν)]=2+√(2ε) U0/(ν√Z0).
 
Combine:
∫_{true growing Z records, [0,t]} |C0′|dt ≤4Za/Z0+2√ε Mh/√Z0+√[ε T U0/(4ν)]+2+√(2ε) U0/(ν√Z0), t<T finite smooth.
This is total variation of C0 restricted to actual growing records, not global off-record variation. It also bounds signed integrals on every measurable subset (product records). No number of record episodes, lower U assumption or future higher norms needed. Initial finite H1 sufficient.
 
In mismatch coefficient w_m=C0/B=C0/(Be+C0), exact w_m′=(C0′/Be−C0 Be′/Be²)/(1+C0/Be)^2. The C0′ part is record integrable with separately obtained Be floor when Z≥Zmin; actual Be′ variation and multiplication by potentially unbounded entropy rate Y are not controlled. Hence cannot unweight (λ−1)R_X from this fact. This estimates a true convex amplitude diagnostic via original energy, not an additional allocation from J_E/A or 3/4 D3. GLOBAL REGULARITY OPEN.
