# Exact low-frequency stress memory and cumulative signed pressure covariance

26 Dec 2026. **DOKAZANO** on each smooth pre-maximal prefix of unforced incompressible R³ NS with admissible finite-energy data; no global conclusion. Retain the original n=G_A/A−νc(3−γ), full J_E/A, and ¾D3. These are signed identities and limited cumulative bounds, not a new independent physical debit.

## 1. Actual Fourier compatibility and its memory

Use unitary Fourier transform. T_ij(t)=∫u_i u_j dx, U=tr T=2E, canonical p from −Δp=∂_i∂_j(u_i u_j), Π_n=I−n⊗n. Since u⊗u belongs to L¹, its Fourier transform is continuous at the origin and equals (2π)^(-3/2)T there. For k=ρ n, ρ↓0, |n|=1, the exact Leray formula gives

    Nhat(ρn) = −iρ Π_n widehat(u⊗u)(ρn)n
             = −iρ(2π)^(-3/2)Π_n Tn + o(ρ),

uniformly over n at each fixed time. Also phat(ρn)→−(2π)^(-3/2)nᵀTn. These limits express the collective pressure and velocity phase response: they are consequences of actual quadratic convection, not scalar moment equations.

If a particular assigned source Fhat=O(ρ²), equality F=N at that time requires Π_n Tn=0 for all n. A symmetric matrix with every direction an eigenvector is scalar; hence T=(U/3)I=(2E/3)I. Conversely this cancels the leading order ρ contribution; it need not guarantee O(ρ²) without another spatial moment of u⊗u. No isotropy assumption is made for generic NS.

The actual Duhamel formula also gives, on any smooth prefix,

    lim_{ρ↓0} [û(ρn,t)−exp(−νρ²t)û0(ρn)]/ρ
        = −i(2π)^(-3/2) Π_n [∫₀ᵗ T(s)ds] n.

Dominated convergence is justified by |widehat(u⊗u)|≤(2π)^(-3/2)U(s)≤(2π)^(-3/2)U0 and finite time; the angular remainder is uniform in n by continuity at each time and the same domination. This is an exact signed, nonlocal memory of covariance anisotropy; its norm is bounded by the energy and t. It does not impose a universal high-frequency cancellation.

## 2. Check the preceding concrete fixed-L witness

For û_*(k)=k1(k×e3)e^(−|k|⁴), its components are k1 k2 e^(−|k|⁴), −k1² e^(−|k|⁴), 0. Sphere integrals are ∫n1²n2²=4π/15, ∫n1⁴=4π/5. Thus T_11^*=W0/4, T_22^*=3W0/4, T_33^*=0; all off-diagonal entries vanish by reflection. On u_h=β q u_*(qx), T_h=β² T^*/q, so

    T22−T11 = β² W0/(2q) >0.

The optional heat reservoir Fourier polarization is (k1 k3,k2 k3,−k1²−k2²) times a radial factor; its T22−T11=0 by swapping k1,k2. The two diagonal cross terms for i=1,2 vanish separately, being radial multiples of k1² k2 k3 and hence odd on reflection. Therefore the exact positive difference holds also for the heat-augmented construction. Its assigned Fhat=O(ρ²) from the degree-two Fourier polynomial and the polynomial source multiplier. Consequently actual NS compatibility fails independently of parity. CORE's later six-packet non-even, isotropic, Fourier-compact witness passes this first low-frequency test, but fails at the generated e1+e2 triad (28e54e49). This does not exclude arbitrary non-selfsimilar NS profiles.

## 3. Exact signed physical tensor evolution

Let S=(∇u+∇uᵀ)/2, D_ij=∫∇u_i·∇u_j dx, D^o=D−(Z/3)I, T^o=T−(U/3)I, and C_p=∫p S dx (symmetric, trace-free). Multiply the true NS momentum equation by u_j, add its transposed equation and integrate. The convective term is a pure divergence ∫u·∇(u_i u_j)=0; the pressure integrates by parts to +2C_p; the viscous term gives −2νD. This uses full pressure, including its nonlocal Poisson source. Canonical p∈L² on each smooth H¹ prefix since u∈L⁴ and Riesz multipliers are L² bounded; S∈L². Transport/divergence and diffusion cutoff limits are valid by smooth Sobolev integrability on the prefix. Thus

    T'=2C_p−2νD;
    U'=−2ν Z;
    (T^o)'=2 C_p−2νD^o.

If normalized T/U is desired on a nonzero field,
    (T^o/U)'=(2/U)[C_p−ν(D−Z T/U)] .
It is not a generally monotone nor contracting evolution; the pressure and the gradient tensor can have either direction.

## 4. A genuinely uniform SIGNED cumulative covariance account

T,D positive semidefinite with traces U,Z. For any positive semidefinite 3×3 real symmetric matrix M, ||M−tr(M)I/3||_F²=tr(M²)−tr(M)²/3≤(2/3)tr(M)². Hence ||T^o||≤√(2/3)U, ||D^o||≤√(2/3)Z. Integrating the signed tensor before taking its norm,

    ∫₀ᵗ C_p ds = (T^o(t)−T^o(0))/2 +ν∫₀ᵗ D^o ds,
    ||∫₀ᵗ C_p ds||_F
       ≤ √(2/3)[(U(t)+U0)/2+ν∫₀ᵗ Z ds]
       = √(2/3)U0.

This is uniform over all t<T* on the same initial energy, by exact U'=−2νZ. It is an upper bound on the signed **matrix integral**, not ∫||C_p|| or its positive variation. It spends no extra dissipation: it uses the already known scalar energy estimate only once as an integrability bound on the genuine matrix entries.

For a fixed tracefree symmetric unit test tensor J, a=J:T^o, h a fixed threshold, the AC chain rule gives for arbitrary-many visits of {a>h},

    ∫₀ᵗ 1_{a>h} J:C_p ds
       = 1/2[(a(t)−h)_+−(a(0)−h)_+]+ν∫₀ᵗ 1_{a>h} J:D^o ds.

Absolute value of this *signed* integral is ≤√(2/3)U0, since x↦(x−h)_+ is 1-Lipschitz. Analogously for a=||T^o|| and J(t)=T^o/||T^o|| when nonzero, J=0 at zero: the norm chain rule holds a.e. including the zero set, hence the corresponding thresholded directional pressure integral has the same uniform signed bound. No division at zero, no assumed reset, arbitrary incomplete and nested episodes. For general rotating masks unrelated to these endpoint functions, boundary terms remain; one cannot apply this bound to arbitrary high-frequency masks.

On the exact isotropy set {T^o=0}, its AC derivative is zero a.e., so C_p=νD^o there. Therefore
    ∫_{T^o=0} ||C_p||_F dt ≤ν√(2/3)∫ Z dt ≤√(2/3)E0.
This is a genuine absolute bound on the global pressure–strain covariance on the special isotropy set (including arbitrarily many returns). It is not assumed all flows stay isotropic. Isotropy of T and the small-k source condition are not equivalent beyond leading order without additional decay.

## 5. Relation to the real open remainder

The pressure–strain covariance is unweighted global velocity covariance, not the high-gradient G_A or critical two-point density; cancellation in its signed integral does not prove a corresponding signed integral for the actual uncovered R=n. No use of C4, no presumed parity/isotropy of generic solutions, no dual payment of J_E/A or ¾D3. A proof still needs the actual cross-scale phase dynamics linking this low-frequency covariance memory and repeated high-frequency feeding. Numerical data or a tensor upper cap cannot substitute for that step. **OTVORENO**: uniform cumulative upper primitive of actual n on the remaining mask. 
