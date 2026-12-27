# GENESIS — initial high-log-density packet cost, genuine disjoint seeds and data-dependent safe time

**DOKAZANO:** initial entropy-height and packet-cost constraints for one fixed admissible Sobolev datum; exact scale-cost formula for compact CORE packets; explicit finite data-dependent regularity windows. **OTVORENO:** universal bound on later dynamically regenerated packet heights or global safe time. No additional J_E/A or ¾D3.

Use real smooth solenoidal R³ initial field u0 with U0=||u0||₂²>0, Z0=||curl u0||₂²>0 and fixed admissible H^s norm, s>5/2. CMI rapidly decaying smooth data in particular have such finite norms. Fix regulator ε>0 and normalize one actual global initial field:
    ω0=curl u0, ρ0=|ω0|²/Z0, ∫ρ0=1,
    b0=log(1+ρ0/ε), B0=∫ρ0 b0.
Use the same global Z0 even for individual packets; normalizing each separately would change the physical model.

## 1. Initial height and entropy cost from actual Sobolev data

Fourier Sobolev embedding gives
    ||ω0||∞ ≤ C_(s−1) ||ω0||_(H^(s−1))
             ≤ C'_s ||u0||_(H^s).
For the Bessel potential norm on R³ one can take
    C_(s−1)=(2π)^(-3/2) [∫_(R³)(1+|k|²)^(-(s−1))dk]^(1/2),
finite precisely for s−1>3/2; curl bounded from H^s to H^(s−1). Thus a single fixed admissible datum gives a genuine finite **initial** cap
    0≤b0(x)≤b_max=log[1+(C'_s)^2||u0||_(H^s)^2/(ε Z0)].
In particular no sequence of initial packets from this same datum can have unbounded b-height (or unbounded entropy per unit vorticity mass). This is not a later-time uniform cap.

Let S_j be mutually disjoint measurable regions, V_j=|S_j|, μ_j=∫_(S_j)ρ0>0, h_j=∫_(S_j)ρ0 b0, and mean log-height ℓ_j=h_j/μ_j. Convexity of x log(1+x/ε) gives, when 0<V_j<∞,
    h_j≥μ_j log(1+μ_j/(ε V_j)).
The mass and volume also obey
    μ_j≤V_j ||ω0||∞²/Z0,
so a specified high-density finite mass cannot be hidden in arbitrarily tiny volume at fixed u0.

For q≥2 such that ||ω0||_(2q)<∞, regard ρ0 dx/μ_j on S_j as probability. Concavity of log implies
    E_(ρ0/μ_j)ρ0 ≥ ε(e^(ℓ_j)−1).
Convexity of x^(q−1) then gives
    ∫_(S_j) ρ0^q ≥ μ_j [ε(e^(ℓ_j)−1)]^(q−1).
Summing disjoint regions,
    Σ_j μ_j [ε(e^(ℓ_j)−1)]^(q−1)
       ≤∫ρ0^q=Z0^(-q)||ω0||_(L^(2q))^(2q).                  (1)

This is a nontrivial initial moment cost even in cases where a pointwise cap is not assumed. It retains both tiny mass and log-density height, rather than treating arbitrarily high entropy mean as a freely assignable cost. If every high-height packet carries a fixed positive entropy mass h_j≥h_*>0, unbounded ℓ_j already forces exponential growth in (1). When only finite total Z and B are given, however, μ_j may decay very fast; they do not themselves give an L^q or H^s bound.

## 2. Finite number of genuinely distinct high-threshold geometric components

A finite bound b_max alone excludes unbounded heights but need not exclude infinitely many arbitrary small masks partitioning one continuous high-density region. Distinguish genuine packet supports separated by zeros from arbitrary masks.

Fix 0<γ<min(1,s−5/2). The same Fourier estimate gives a global Hölder modulus
    |ω0(x)−ω0(y)|≤L_γ |x−y|^γ,
    L_γ=C_(s,γ)||ω0||_(H^(s−1)),
    C_(s,γ)=(2π)^(-3/2) 2^(1−γ)
             [∫ |k|^(2γ)(1+|k|²)^(-(s−1))dk]^(1/2).
The integral is finite by s>5/2+γ, using |e^(ik·x)−e^(ik·y)|≤2^(1−γ)|k|^γ|x−y|^γ. If L_γ=0 then ω0 constant and finite L² forces zero, excluded.

For a prescribed log threshold ℓ>0, let
    w_*=sqrt[ε Z0(e^ℓ−1)],
    r_*=(w_*/(2L_γ))^(1/γ).
At any point with b0≥ℓ one has |ω0|≥w_*. Throughout its ball of radius r_* the Hölder estimate gives |ω0|≥w_*/2. The ball is connected entirely inside nonzero vorticity. Thus for genuinely different connected components of {ω0≠0}, these balls belong to their respective components and are disjoint. The same applies to disjoint compact smooth seed supports separated by zeros. Each component attaining this threshold occupies at least the vorticity mass
    Z_seed ≥ (4π/3)r_*³ (w_*/2)².
Since total Z0 finite, the number of such genuine disjoint initial components is at most
    Z0/[(4π/3)r_*³(w_*/2)²].                                (2)
A component with supremum at least the threshold but no attained maximum can use any smaller positive threshold, and the bound remains finite. No claim about the number of arbitrary disjoint high-density masks within one component. The bounds depend on this one initial datum; different CORE data can have arbitrarily many high candidates by increasing their H^s norms.

## 3. Exact geometric scaling price for localized CORE packets

Take a fixed nonzero compactly supported smooth solenoidal profile φ, base U_*=||φ||², Z_*=||curl φ||². For a scaled seed u_j(x)=a_j φ((x−x_j)/r_j), r_j>0, exact change of variables gives
    U_j=a_j² r_j³ U_*,
    Z_j=a_j² r_j Z_*,
    ||D^s u_j||₂²=a_j² r_j^(3−2s)||D^s φ||₂²
                =(||D^s φ||₂²/Z_*) Z_j r_j^(2−2s),
where s here may be an integer ≥2 and D^s denotes the homogeneous derivative array. For disjoint supports these derivative and mass squares add exactly at the initial time. They are not independent NS trajectories after interaction.

With global normalized μ_j=Z_j/Z0, M_*=||curl φ||∞²/Z_* >0,
    peak ρ_j=M_* μ_j/r_j³,
    d_j=peak b_j=log(1+M_* μ_j/(εr_j³)).
Thus
    r_j³ = M_* μ_j/[ε(e^(d_j)−1)],
    ||D^s u_j||²
      =(||D^s φ||²/Z_*) Z0
        [ε/M_*]^((2s−2)/3)
        μ_j^((5−2s)/3) (e^(d_j)−1)^((2s−2)/3).            (3)

For s>5/2 (e.g. admissible integer s≥3) the power of μ_j is negative, so making a genuinely high-height fixed-shape packet arbitrarily tiny in vorticity mass does not eliminate its higher-Sobolev cost. Infinite disjoint such packets with uniformly positive height and μ_j→0 violate finite H^s. General compact packets not of the same shape still admit a derivative-size price: if supported inside a ball radius r_j, one-dimensional Poincaré along one coordinate (interval length≤2r_j) iterated s−1 times on compactly supported ω_j gives
    ||∂₁^(s−1)ω_j||² ≥ (2r_j)^(-2(s−1)) Z_j.
Since curl maps derivatives of u to derivatives of ω, a corresponding H^s cost follows. These are geometric initial constraints, not assumptions of compact packet supports on later full pressure-coupled evolutions.

### Why the regularity hypothesis matters

Finite physical energy, enstrophy and log moment alone are insufficient to prohibit arbitrarily many unbounded-height initial packets in a larger class. For example choose disjoint profile centers x_j→∞ with locally finite supports, normalized masses μ_j=2^(-j) (j≥1), and choose r_j³=μ_j exp(−j²). Set a_j²=Z0 μ_j/(r_j Z_*). The resulting locally finite sum is smooth, compact on each individual support, solenoidal and has total Z0; ∑ U_j finite since U_j=(U_*/Z_*)Z0 μ_jr_j². Its log entropy is finite from
    h_j ≤ μ_j log[1+ M_* exp(j²)/ε],
and ∑ 2^(-j) j² finite. But peak heights diverge, so ω is unbounded and H^s infinite for s>5/2 by Section 1. Formula (3) also gives the divergence for integer s≥3. This is not an admissible CMI rapidly decaying Sobolev datum, nor a counterexample to its regularity. It demonstrates exactly why separate CORE families with finite U,Z,B do not describe an arbitrary fixed allowed u0 without tracking additional initial norms.

## 4. Explicit finite data-dependent safe time for actual NS

A genuine safe time must come from an existing a priori bound, not an expectation that all later nonlinear transfer eventually brakes. For integer s≥4, let W(t)=||u(t)||_(H^s derivative norm) for the actual solution. From the solenoidal transport cancellation and the commutator estimate in EXACT_SMOOTH_EULER_INVISCID_LIMIT_PHYSICAL_DIAGNOSTICS.md,
    (1/2)(W²)' +ν||∇u||_(H^s)² ≤ C_s W³,
    W′≤C_s W².
One conservative explicit constant on R³ is C_s=12 C∞ 2^s sqrt(binomial(s+3,3)) with C∞=1/(2√π), using the derivative norm. Thus
    W(t)≤W(0)/(1−C_sW(0)t),
on every actual smooth prefix while the denominator positive. Standard local H^s existence/continuation implies a certified lower safe time
    T_s=1/(2 C_s W(0)),
up to which W≤2W(0), including actual existence there. This is uniform in ν≥0 but depends on u0. If ν>0 a separate physical H¹ safe time follows just from the conventional Sobolev estimate
    |P|≤ C_B Z^(3/4) A^(3/4)
and the exact enstrophy equation
    Z′=2P−2νA ≤2 C_B Z^(3/4) A^(3/4)−2νA.
Maximize over A≥0: for nonzero Z optimizer A=(3C_B/(4ν))⁴Z³, yielding
    Z′≤ C_Z Z³, C_Z=27 C_B⁴/(128ν³).
Therefore
    Z(t)≤Z0/[1−2C_ZZ0² t]^(1/2),
with a certified finite safe time
    T_H1=1/(4 C_Z Z0²)=32ν³/(27 C_B⁴ Z0²)
and Z≤sqrt(2) Z0 there. The standard positive-viscosity local strong H¹ continuation theorem applies under this actual a priori bound; for smooth initial data the subsequent parabolic regularity follows on the interval. These are lower bounds on the maximal actual smooth time, not claims that singularity occurs at their endpoints. One may use the larger of proved safe intervals if both hypotheses hold. Previously established small critical-product basins give longer or global safe time in their expressly restricted sectors, not for arbitrary datum.

## 5. Original finite energy time and the missing regeneration step

On every smooth prefix the exact physical energy identity
    U(t)+2ν∫₀ᵗ Z=U0
bounds the accumulated energy clock ∫Z by U0/(2ν). It does not bound future H^s, ||ω||∞, entropy height, nor count of dynamically regenerated packets. Sections 1–3 are rigorously initial constraints; they prevent unconstrained infinite preloading of high-entropy geometric seeds inside a fixed allowed u0. Later pressure/deformation and nonlinear transfers may change spatial supports, mass, localization and higher norms, so the exact signed full dynamics must supply new time-uniform estimates to extend safe time past the local bounds. The local bounds establish no future monotonicity and can be restarted only at actual known regular states with their actual data-dependent norms. Repeated local restarts by themselves do not rule out accumulation of shrinking intervals.

The finite-energy-clock quadratic record criterion of EXACT_PHYSICAL_QUADRATIC_PRODUCT_RECORD_CRITERION_AND_SIGNED_SOURCE.md remains a possible sufficient extension, but its actual signed source is not controlled by the original energy identity or the initial packet prices. No extra dissipative budget.

**GLOBAL REGULARITY — OPEN.**