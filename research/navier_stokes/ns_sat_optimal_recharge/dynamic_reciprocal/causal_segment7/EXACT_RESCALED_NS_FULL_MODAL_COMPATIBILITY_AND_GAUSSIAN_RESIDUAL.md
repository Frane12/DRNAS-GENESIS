# GENESIS — spacetime rescaled NS and rigorous full modal residual of fixed-profile candidates

27 Dec 2026. **DOKAZANO** exact rescaled equations and signed moment residuals; nonzero explicit full Fourier residual for a broad class of manufactured shape paths, including the original Gaussian polynomial family; conditional impossibility of fixed finite-H¹ profile singular blowup via established endpoint continuation. **OTVORENO** arbitrary time-dependent rescaled profiles, full Osgood complement, and global regularity. Neither J_E/A nor ¾D3 is spent.

## 1. Exact transformation: no imposed dynamics

Let original u(x,t) be real, divergence-free on R³. For any positive C¹ q(t), define y=q(t)x and τ'=q²; write u(x,t)=q(t)V(y,τ). Set λ=q'/q³=d(log q)/dτ. For the actual pressure obtained from −Δp=∂ᵢ∂ⱼ(uᵢuⱼ), write p=q² P_V with −Δ_y P_V=∂ᵢ∂ⱼ(VᵢVⱼ). The additive time constant is immaterial. Leray P acts in y, L=−Δ_y, N(V)=−P[(V·∇_y)V]. Chain rule gives

    u_t=q³[V_τ+λ(V+y·∇V)],
    (u·∇_x)u=q³(V·∇_y)V,
    Δ_x u=q³Δ_y V,
    ∇_x p=q³∇_y P_V.

The drift D V=V+y·∇V is solenoidal for solenoidal V. Thus the exact full projected residual is

    E=V_τ+λ D V−N(V)+νLV,
    P[u_t+(u·∇)u−νΔu]=q³ E(qx,τ).

If the actual pressure is used, this is also the full velocity-pressure residual before projection (the gradient part cancels). For L²-regular residual,

    ||physical residual||₂=q^(3/2)||E||₂.

Full NS compatibility is E=0, mode by mode. In unitary Fourier variables k on y-space,
    D̂V=−(2+k·∇_k)V̂,
    Ê=∂_τ V̂−λ(2+k·∇_k)V̂
         + i |k| Π_n widehat(V⊗V)(k)n +ν|k|² V̂.
All stress convolution modes and pressure projection retained; no closure assumption.

Write U_V=||V||₂², Z_V=||∇V||₂², A_V=||LV||₂², B_V=||∇LV||₂², P_V^ens=⟨N(V),LV⟩, G_A(V)=⟨N(V),L²V⟩. Physical scalings are

    U=q^(-1)U_V, Z=q Z_V, A=q³ A_V, B=q⁵ B_V,
    P=q³ P_V^ens, GA=q⁵ G_A(V), UZ=U_V Z_V,
    K_inst=U_V A_V/Z_V².

On sufficiently regular decaying profiles, integration by parts gives ⟨V,DV⟩=−U_V/2 and ⟨LV,DV⟩=Z_V/2. With ⟨V,N⟩=0,

    ⟨V,E⟩=(U_V′−λU_V)/2+ν Z_V,
    ⟨LV,E⟩=(Z_V′+λZ_V)/2−P_V^ens+ν A_V,
    ⟨L²V,E⟩=(A_V′+3λA_V)/2−G_A(V)+ν B_V.

Prime here is τ differentiation. These are signed exact scalar moment compatibilities imposed by full E=0, not equivalent to it. For instance let b0=⟨V,E⟩ and b1=⟨LV,E⟩. The Gram projection yields

    ||E||₂² ≥ (A_V b0²−2 Z_V b0 b1+U_V b1²)/(U_V A_V−Z_V²).

The denominator is strictly positive for nonzero L² profiles on R³ since equality would force Fourier support on one measure-zero sphere. If the two manufactured scalar rates are corrected so b0=b1=0, this projection bound is zero; the potentially nonzero orthogonal residual has not been eliminated. Matching even more scalar moment equations is not the full modewise equation.

## 2. Strict residual on actual finite-frequency balls for manufactured profiles

Suppose now V fixed and Schwartz, q'=κq³, κ>0, hence λ=κ constant, q(t)=[q(0)^(-2)−2κt]^(-1/2). Define angular-impulse matrix A_imp,ij=∫y_j V_i(y)dy, stress T=∫V⊗V, c0=(2π)^(-3/2). The Fourier initial jet is V̂(ρn)=−i c0ρ A_imp n+error; A_imp skew, ∫V=0. Differentiating the Fourier transform with respect to k is justified by finite weighted L¹ moments of this profile. With M2=∫|y|²|V(y)|dy,

    |V̂+i c0ρ A_imp n|≤c0 ρ² M2/2,
    |k·∇V̂+i c0ρ A_imp n|≤c0 ρ² M2.

The second inequality follows by subtracting derivative at k=0 and |e^(−ia)−1|≤|a|. Therefore

    −λ(2+k·∇)V̂=3i λ c0ρ A_imp n + error,
    |error|≤2|λ|c0 ρ² M2.

The actual projected nonlinear term is

    iρ Π_n widehat(V⊗V)(ρn)n=i c0ρ Π_n Tn+error,
    |error|≤c0 ρ² M1kin,  M1kin=∫|y||V|².

The viscous term has |νρ²V̂|≤c0νρ²||V||₁. Thus at fixed V,

    Ê(ρn)=i c0ρ[3λ A_imp n+Π_nTn]+ε,
    |ε|≤c0ρ² C,
    C=2|λ|M2+M1kin+ν||V||₁.

The skew angular impulse and symmetric stress terms are exactly orthogonal in sphere L², as previously proved. For the finite norm

    G²=∫_S² |3λ A_imp n+Π_n Tn|² dΩ
      =4π[3λ²||A_imp||_F²+(1/5)||dev T||_F²],

if G>0 choose R=G/(2√(4π)C)>0. Then all 0<ρ≤R satisfy
    ||Ê(ρ·)||_(L²_n)≥c0ρG−c0ρ²√(4π)C≥c0ρG/2.

By Plancherel, this gives the explicit strict full residual bound

    ||E||₂² ≥ c0² G² R⁵/20
             =[3λ²||A_imp||_F²+(1/5)||dev T||_F²] R⁵/(40π²)>0.

A finite-frequency ball gives a strict discrepancy even when the prescribed scalar derivative rates are matched exactly. For fixed V and λ, the physical residual norm grows at least as q^(3/2) times the above positive constant as q→∞. Constants depend on the manufactured profile, not uniform over all arbitrary profiles. This is not a bound for actual NS solutions (whose residual is zero).

## 3. Application: original manufactured Gaussian polynomial family

Take the real solenoidal profile

    V=β exp(−|y|²/2)[x(1−y²), y(x²−1)+a z x², −a y x²]

with coordinates (x,y,z), β≠0 and a∈R. Direct derivatives give div V=0: ∂x of first component contributes (1−x²)(1−y²), ∂y of second contributes (1−y²)(x²−1)−a yz x², and ∂z of third contributes a yz x². Sum zero.

For the impulse integral the normalized Gaussian exp(−|y|²/2) has variance 1 in each coordinate; the only nonzero entries are

    A_imp,23=aβ(2π)^(3/2),
    A_imp,32=−aβ(2π)^(3/2).

Each other entry vanishes by parity or E x²=E y²=1. For the stress integral exp(−|y|²) has coordinate variance 1/2 and fourth moment 3/4. The diagonal is

    T11=(3/8)β²π^(3/2),
    T22=(3/8)(1+a²)β²π^(3/2),
    T33=(3/8)a²β²π^(3/2),

and off-diagonal T23=T32=−(a/8)β²π^(3/2); all others vanish by parity. In particular T22−T11=3a²β²π^(3/2)/8. If a≠0, both angular impulse and stress anisotropy are nonzero. If a=0, T33=0,T11=T22>0, so dev T≠0. Thus the explicit full Fourier residual above is strictly positive for **every** fixed profile of this family and every λ>0, independently of any β chosen to match scalar U′,Z′,A′, or other moments. This is a fully spatial and pressure-sensitive obstruction, not a local sign or simulation criterion.

## 4. Time-dependent profiles: exact remaining freedom and scope

If a manufactured profile curve additionally has finite weighted L¹ velocity moments and V_τ with ∫(1+|y|²)|V_τ| finite, then the same calculation includes ∂_τV̂=−ic0ρ A_imp′ n+O(ρ²). The leading residual becomes

    i c0ρ[(3λ A_imp−A_imp′)n+Π_n Tn].

The preceding bound holds with
    G²=4π[||3λ A_imp−A_imp′||_F²/3+||dev T||_F²/5],
    C=2|λ| M2+M1kin+ν||V||₁+(1/2)∫|y|²|V_τ|.

Consequently any exact smooth evolution inside this **weighted differentiability class** must obey A_imp′=3λ A_imp and T isotropic. The restrictive class is explicit: ordinary NS pressure tails need not preserve all velocity moments, so no assertion that arbitrary actual NS profiles must have T isotropic. In particular this is a useful exact rejection of continuously adjusted compactly supported or Gaussian ansatz curves with non-isotropic stress, not a universal spatial decay assumption.

For a fixed nonzero finite H¹ profile, independent of the above first-jet test (including zero-impulse, cubic-isotropic fixed profiles), UZ=U_V Z_V is constant along any exact shape scaling. Sobolev interpolation yields ||u(t)||₃≤C(UZ)^(1/4) bounded. The previously independently audited Escauriaza–Seregin–Šverák endpoint continuation theorem in the admissible-data setting precludes a finite maximal singular time. For q→∞ the fixed-profile Z=q Z_V would diverge, contradiction. Thus fixed finite H¹ nonzero profile singularity is excluded with the established endpoint theorem, **not** by an assertion that first-jet anisotropy is unavoidable. For fixed profile the scalar energy matching alone forces λ=2ν Z_V/U_V, but it does not ensure the full residual vanishes.

In the general rescaled time-dependent case, E=0 permits arbitrary evolution V_τ=N−νLV−λDV as determined by the actual initial field and scale choice. Its energy and higher moments may vary with τ; UZ=U_V Z_V is not automatically bounded. Even a diverging q(t) is a coordinate choice: take any nonzero ordinary classical NS solution on a short interval containing [0,T+ε], choose q(t)=(2κ(T−t))^(−1/2) on t<T, and define V(y,τ)=q^(-1)u(y/q,t) exactly. Then E=0 with q→∞ while the physical u stays regular at T. The profile does **not** stay fixed (for example U_V=q U grows if U(T)>0). This gives an actual finite smooth NS counterexample to identifying prescribed scale divergence with physical singularity. No global existence assumption needed; choose T strictly inside the local classical existence interval and with U(T)>0 by continuity.

For a genuine singular candidate, proving full dynamic incompatibility for every allowed evolving V requires a uniform cumulative estimate (e.g. actual product-record Osgood complement) or another complete regularity argument. The stricter weighted-profile exclusions and fixed-shape exclusion do not cover nonsimilar, unbounded-profile, oscillatory or repeated concentration regimes. No imposed singular scalar path or finite family demonstrates existence of singularity, and rejecting them is not a global regularity proof.

**GLOBAL REGULARITY — OPEN.**