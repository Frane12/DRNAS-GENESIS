# ENERGY16 / GEOMETRIC17: production efficiency and actual records

Conventions: unforced smooth decaying 3D NS on R³, ν>0,
Z=||ω||²/2, B=∫ω·Sω, P=||∇ω||², H=B−νP=Z',
E'=−2νZ, dτ=Zdt, Q=H/Z² and J+=∫Q_+²dτ.
Nonzero finite-energy fields have Z,P>0. The zero flow is trivial.

Set G=B_+⁴/(Z²P³). For B>0 let y=νP/B. The exact identities are

    Q = G y³(1−y)/ν³,
    Q_+ = G y³(1−y)_+/ν³,
    27/256−y³(1−y)=(y−3/4)²(y²+y/2+3/16).

If B≤0, Q_+=G=0. Thus H≤27GZ²/(256ν³), with equality for
positive B and y=3/4. G measures potential production; actual
growth efficiency also depends on the dissipative ratio y. In
particular, near balance y≈1 can suppress growth even when G is large.
Independently proving ∫G dτ<∞ controls log Z; proving ∫G²dτ<∞
controls J+. These are sufficient, not consequences of the identity.

A more localized conditional proof route needs only the truly
advancing record levels r=running maximum of log(Z/Z0). For almost
every such level write Q_*(r)>0 for Q at first passage. The exact
area formula is ∫dr/Q_* = τ_frontier≤E0/(2ν). On this frontier
Q_*=ν⁻³G_*Φ(y_*), Φ(y)=y³(1−y)_+. A geometry-derived upper envelope
G_*Φ(y_*)≤C(u0,ν,T)(1+r) on the advancing records would therefore
exclude infinite records. It suffices to prove the envelope on a fixed
positive fraction of levels in infinitely many disjoint [R,2R] blocks.
This allows G to grow where the viscosity fraction quenches efficiency,
and does not require finite global J+. Neither the envelope nor the
required good-level density follows from the present equations. In
the previously audited two-mass scalar surrogate, Q=Z/16, P∼2Z³,
B∼(33/16)Z³ and y→32/33, so G∼cZ on records; it fails this gate
despite satisfying scalar energy/cubic/moment constraints. It is not
a physical NS solution.

## Full signed evolution

For B>0,

    G'/G = 4 B'/B − 2 H/Z − 3 P'/P.
    B' = ||Sω||² − ∫ω·(∇²p)ω
         +ν[2∫Δω·Sω + ∫ω·(ΔS)ω].
    P' = 2Σ_k ∫ ∂kω·[(∂k S)ω+S∂kω−(∂k u)·∇ω]
         −2ν||∇²ω||².

Transport cancels only in the smooth untruncated global integration;
the strain/transport split of a projected discrete RHS must carry its
previously identified truncation remainder. Do not square signed
productions before the B_+ operation, or assign a universal pressure
sign. The nonsingular formula is G'=4B_+³B'/(Z²P³)−G(2H/Z+3P'/P).
At B=0 its value is exactly zero regardless of B'; if B crosses
transversally upward, G grows first at order (t−t0)^4.

## Genuine whole-space data with opposite instantaneous G' signs

The 2π-periodic mean-zero solenoidal seed
u=(a cos y,0,b cos x+c sin(x+y)), a,b,c>0, has
tr((∇u)²)=0 everywhere and zero periodic pressure at the instant.
Writing M2=||∇²ω||² and taking spatial means:

    Z=(a²+b²+2c²)/4; P=(a²+b²+4c²)/2;
    M2=(a²+b²+8c²)/2; B=abc/4;
    B'=a²(b²+c²)/4−4νB; P'=3abc/2−2νM2.

Indeed, with f=a cos y and w=b cos x+c sin(x+y), B=〈Δw f w_x〉.
Differentiating using f_t=−νf, w_t=−f w_x+νΔw, the inviscid
contribution is ||∇(f w_x)||²−〈Δw f² w_xx〉=a²(b²+c²)/4.
The three interacting modes in B have squared frequencies 1,1,2,
giving −4νB. The P formula follows from 2〈Δ²w(−f w_x)〉.

For a=b=c=1, G'/G=6. For a=b=1,c=1/10, ν=20 gives G'/G<0.
The negative witness need not be active (H>0); the result concerns
unconditional monotonicity of G, not monotonicity restricted to the
active phase. Uniform amplitude scaling at any one fixed physical ν
can recreate the two effective viscosities: the cubic terms' relative
effect is ν divided by amplitude. For whole-space witnesses use
curl(χ A) with A the bounded smooth periodic vector potential and χ
equal to one on a large cube of complete periods with fixed-width
smooth boundary, zero beyond. Local integrals have bulk order L³
and boundary errors O(L²). The pressure source tr((∇u_cut)²) is
supported only in the shell, so ||∇²p||₂=O(L) by the L² Riesz estimate,
whereas ||ω⊗ω||₂=O(L^{3/2}). Therefore the pressure correction to
B' is O(L^{5/2})=o(L³); both strict signs transfer to genuine smooth
compact solenoidal R³ initial data. This does not impose either
sign in later evolution of a single flow.

Under NS scaling uλ=λu(λx,λ²t) at fixed ν, the rates scale as
Z→λZ, B,P→λ³(B,P), G→λG, dτ→λ⁻¹dτ. Thus a universal instantaneous
energy-ceiling cap on G is impossible (energy→E/λ), while ∫G dτ
is scale-invariant and cannot be disproved merely by rescaling the
same solution. ∫G²dτ scales λ. No new DNS or SAT invocation is
asserted for this analytic note.
