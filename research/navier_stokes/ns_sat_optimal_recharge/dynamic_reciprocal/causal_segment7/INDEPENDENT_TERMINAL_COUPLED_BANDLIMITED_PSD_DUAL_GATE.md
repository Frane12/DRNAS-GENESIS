# Independent coupled finite-band terminal PSD dual gate

27 Dec 2026. **DOKAZANO**: exact joint test identity, necessary signed dual constraints, quantitative conditional nonextinction if actual prior state violates them. **OTVORENO**: universal positive margin for arbitrary data and horizons; global regularity. Neither J_E/A nor ¾D3 is spent.

Same hypotheses and U,Z,c0 normalization as INDEPENDENT_TERMINAL_FINITE_SHELL_PSD_ANGULAR_AUDIT.md. Let L=−Δ and N=−𝓟 div(u⊗u). Let φ be any real Schwartz solenoidal test function with smooth Fourier transform supported in |k|≤R<∞. It may combine arbitrarily many bands and directions. For actual τ and s≥τ define ψ(s)=e^{νL(s−τ)}φ in Fourier space, i.e. multiply by exp(ν|k|²(s−τ)). This is well-defined smooth Schwartz for any finite horizon by the compact Fourier support. No unbounded inverse heat operator is applied to the full evolving field u.

## 1. Signed common-stress identity

Differentiate the scalar pairing on any smooth prefix:

    d/ds ⟨u(s),ψ(s)⟩ = ⟨N(s)−νLu(s),ψ(s)⟩+ν⟨u(s),Lψ(s)⟩
                         = ⟨N(s),ψ(s)⟩
                         = ∫(u⊗u)(x,s):S(ψ(s))(x) dx.

Here S(ψ)=(∇ψ+∇ψᵀ)/2; pressure projection disappears because ψ is solenoidal, and the skew part contracts to zero with the real symmetric Reynolds tensor at each x. All terms are justified by integration by parts on smooth prefixes; the stress integral is absolutely integrable up to finite horizon T by U(s)≤Uτ and bounded ||∇ψ||∞. For a hypothetical finite T* with U(t)→0, the terminal pairing tends to zero by ||ψ||₂≤exp(νR²(T*−τ))||φ||₂. Therefore exactly

    ⟨u(τ),φ⟩ = −∫_τ^T*∫(u⊗u)(x,s):S(e^{νL(s−τ)}φ)(x) dx ds.

This holds for every τ<T* and every such test φ. In particular it holds for every linear combination of tests: the stress on the RHS is the same actual physical tensor field for the whole spectrum and all overlapping bands, not an independently chosen Fourier tensor at each frequency. The sign is fixed by the original NS equation.

## 2. Necessary signed PSD dual bounds

Since u⊗u is pointwise PSD rank one and S is real symmetric, define

    mφ(s)=inf_x λ_min(S(ψ(s))(x)), Mφ(s)=sup_x λ_max(S(ψ(s))(x)).

These are finite and measurable (indeed continuous on compact time horizons from uniform continuity in s in L∞). Tracefree S from incompressibility gives mφ≤0≤Mφ. Pointwise Rayleigh bounds imply

    U(s)mφ(s) ≤ ∫(u⊗u):S(ψ(s)) ≤ U(s)Mφ(s).

Hence extinction by T* requires

    −∫_τ^T* U(s) Mφ(s) ds ≤ ⟨uτ,φ⟩ ≤ −∫_τ^T* U(s)mφ(s) ds.

Replacing U(s) by Uτ gives a valid but weaker necessary criterion on a finite upper horizon T≥T*. Test −φ to exchange the two signs. This controls the *joint* response of all finite modes in φ before taking spatial extrema; no claim it is strictly sharper for every test than the pointwise Fourier envelope. It retains a constraint lost by separately optimizing each k. The actual field could be far from extremizers.

## 3. Closed conditional finite-band energy floor

The preceding test also yields a positive, quantitative energy floor without assuming extinction. For a fixed actual state at τ, chosen finite upper horizon T>τ and nonzero φ, let

    bφ = ⟨uτ,φ⟩ + Uτ∫_τ^T mφ(s) ds.

If bφ>0 (or the same criterion for −φ), then for every smooth τ≤t≤T, integrated forward pairing and U(s)≤Uτ, mφ≤0 imply

    ⟨u(t),ψ(t)⟩ ≥ ⟨uτ,φ⟩+Uτ∫_τ^t mφ(s) ds ≥ bφ.

Cauchy–Schwarz and Fourier support supply

    U(t) ≥ bφ²/[exp(2νR²(T−τ)) ||φ||₂²] > 0.

For earlier smooth times t≤τ, energy monotonicity gives U(t)≥Uτ>0. Thus any actual state and test with verified strict margin gives a closed finite-time nonextinction sector. It may be used for T*≤T as well (only preterminal smooth prefixes needed). Known sharper upper bounds on U(s) may replace Uτ in the negative integral while preserving sign. No future positivity assumption for energy beyond the data at τ, nor bound on enstrophy, is used.

## 4. Limitation and scope

The test inequality is a necessary terminal control, not a sufficient construction of a terminal-canceling NS solution. For nontrivial solenoidal bandlimited Schwartz probes Sψ cannot vanish identically (the only Euclidean Killing fields are affine; equivalently, Fourier symmetrized gradient for ψ transverse vanishes only at k=0, whereas ψ∈L²). Wherever Sψ is nonzero its tracefree symmetric eigenvalues have both signs. Consequently PSD alone cannot produce a universally favorable sign for the spatial contraction, and global extrema mφ,Mφ permit both signs. Neither the finite-band spectral moment estimates nor the coupled PSD identity show that some probe has bφ>0 uniformly for arbitrary initial data and every finite horizon. The actual tensor field has positivity, spatial, Fourier and nonlinear temporal compatibility beyond these Rayleigh inequalities. These must not be discarded or replaced by independently chosen synthetic tensors. No proof of the remaining U→0 branch for all data, and no proof of U>0 with unbounded Z exclusion, follows.

GLOBAL REGULARITY — OPEN.
