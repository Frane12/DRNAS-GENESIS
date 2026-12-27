# Independent low-frequency compatibility, signed anisotropic stress, and explicit angular-impulse energy floor

26 Dec 2026. **Exact whole-space identities and one data-restricted positive-energy bound; no global NS proof.** Work with one smooth solenoidal unforced R³ NS trajectory, fixed ν>0 and fixed admissible Schwartz initial datum, on prefixes t<T where T is any prescribed finite upper horizon (possibly the putative maximal time). No higher derivative bound assumed uniform to T. Kinetic energy U=||u||₂²=2E, Z=||∇u||₂², U+2ν∫₀ᵗZ=U0. All pressure below is the true unforced Poisson pressure with canonical L² representative. Do not equate this stress balance with original G_A/A or the tagged geometric R_rem. Preserve full J_E/A and physical ¾D3.

## 1. Exact angular nonlinear low-output compatibility

Let `c_F=(2π)^(-3/2)` and use the unitary Fourier transform with phase e^(−ik·x). Define T(t)=∫u⊗u dx (real symmetric PSD, tr T=U). At k=ρ n, |n|=1, actual nonlinear receiving mode satisfies
    N̂(k,t) = −i Π_k widehat(u⊗u)(k,t) k,
    Π_k=I−kkᵀ/|k|².
Since u⊗u∈L¹ by finite kinetic energy, its Fourier representative is continuous at 0 and widehat(u⊗u)(0)=c_F T. Thus at every existing time
    N̂(ρn,t)/ρ → −i c_F Π_n T(t)n
uniformly in direction n as ρ→0. This is the exact full convection-plus-pressure projection, not a local pressure approximation. Leading low receiving modes vanish in all directions exactly when T is isotropic (every unit n an eigenvector). No assumption that T becomes isotropic later.

For any real symmetric matrix Q, spherical moment contractions give
    ∫_{S²}|Π_n Q n|² dΩ = (4π/5)||Q°||_F²,   Q°=Q−(tr Q)I/3.
Indeed ∫|Qn|²=(4π/3)tr Q² and ∫(nᵀQn)²=(4π/15)[(tr Q)²+2tr Q²]. Therefore
    lim_{R→0} R^(-5)∫_{|k|<R}|N̂(k,t)|² dk = ||T°(t)||_F²/(50π²).
At n=(e1+e2)/√2, n_⊥=(e2−e1)/√2, n_⊥·Π_n Tn=(T22−T11)/2 by symmetry, so any nonzero diagonal difference obstructs a spectral low-output gap. Also ||T°||²≥(T22−T11)²/2. These are angular low-frequency statements, NOT lower bounds on G_A, and no implication of a nonlinear spectral cascade to arbitrary high k.

## 2. Verify actual assigned kinematic model including heat reservoir

Main 2a7e39f includes FIXED_L_KINEMATIC_REPAIR_AND_NONLINEAR_OBSTRUCTION.md (original 7a13514b43a54b74b812f53c626e6626de6de776) and CORE 28e54e49221bb96cf107a2a32a2a9f2ec27018b7. Its deliberately adverse assigned field is u_h(x,t)=β q u_*(qx), q′=κq³, q(0)=1, û_*=(k1k2,−k1²,0)e^(-|k|⁴), W0=||u_*||². Add heat field v with û_v=(k1k3,k2k3,−k1²−k2²)e^(-(1+νt)|k|²).

Independent angular check: angular integral k1⁴ versus k1²k2² has ratio 3:1. Hence diagonal base T_*11=W0/4, T_*22=3W0/4; scaling u_h multiplies by β²/q. Heat T_v11=T_v22 by swapping k1,k2. The two diagonal cross terms are ±k1² k2 k3 times a radial weight, separately zero by oddness. The full offdiagonal cross tensor need not vanish (e.g. T23 cross can be nonzero); scalar orthogonality alone would NOT prove this component result. The exact total is therefore
    T22−T11 = β² W0/(2q)>0.

The assigned F=u_t+νLu is supported with Fourier expansion O(|k|²) near k=0, as both polarizations vanish to order 2; but actual N̂(ρn)/ρ would be nonzero in the above direction. Thus the assigned path fails the actual pressure-projected nonlinear equation already at low frequencies, independently of parity. This complements the actual trijad obstruction in 28e54e4…. It does not exclude other NS histories.

Uniform Duhamel version: on any smooth true history,
    û(k,t)−exp(−ν|k|²t)û0(k)=∫₀ᵗ exp(−ν|k|²(t−s))N̂(k,s) ds.
Divide by ρ at k=ρn. Since |N̂|/ρ≤c_F U0 and at each s the directional limit is uniform, dominated convergence over s∈[0,T) makes the leading low-output increment
    −i c_F Π_n W(t)n,  W(t)=∫₀ᵗT(s) ds
uniform in t<T as well as n (heat factor error bounded by νρ²T). It is the true *integrated stress*, not an instantaneous source extrapolated over a time interval. No uniform-in-time spatial tightness assumed; explicit quantitative upgrade in §4 below. Low-mode energy of the Duhamel increment is at most c_F² U0² t²·(4π/5)R⁵=U0² t² R⁵/(10π²). Its leading coefficient is ||W°||²/(50π²). Later stress sign reversals can cancel W°; no assumed permanent low-mode growth.

For this specific assigned u_h+v history, ∫₀ᵗ(T22−T11)ds=β² W0(1−q(t)^(-3))/(6κ)>0 for every t>0. Hence hypothetical NS Duhamel leading direction would be −i c_F β²W0(1−q^-3)/(12κ), whereas the assigned û and heat of assigned initial datum are O(ρ²). This is an exact integrated incompatibility as well as instantaneous one.

## 3. Exact signed physical anisotropic pressure stress

Define D_ij=∫∇u_i·∇u_j dx (PSD, tr D=Z), S=(Du+Duᵀ)/2 (trace zero), P_mat(t)=∫p S dx. In differentiating T_ij, transport integrates as −∫u·∇(u_i u_j)=0. Pressure terms −∫u_j∂_i p−∫u_i∂_j p become +∫p(∂_i u_j+∂_j u_i)=2(P_mat)_ij. Viscosity gives −2νD_ij by integration by parts. Thus
    T′=2P_mat−2νD,  T°′=2P_mat−2νD°.
These exact signs use full pressure, not projected anisotropic pressure discarded. Since any PSD Q satisfies ||Q°||²=tr Q²−(tr Q)²/3≤2(tr Q)²/3, using U+2ν∫Z=U0 gives the uniform signed prefix bound
    ||∫₀ᵗP_mat ds||_F
    ≤(1/2)√(2/3)(U(t)+U0)+ν√(2/3)∫₀ᵗZ
    =√(2/3) U0 .
Same argument over [a,b] gives bound √(2/3)U(a); summing arbitrary many subintervals does NOT give finite total positive variation.

Exact fixed level masks with no forced return:
- For fixed symmetric trace-free Q, f=Q:T°, let κ real constant, χ=1_{f>κ}. Then chain rule for positive part of AC scalar f gives
    ∫₀ᵗ χ Q:P_mat = ((f(t)−κ)_+−(f(0)−κ)_+)/2 + ν∫₀ᵗ χ Q:D°.
  Magnitude ≤√(2/3)||Q||_F U0 from same energy. AC level derivative zero a.e.; no counting crossings, nested cycles, or resets.
- For anisotropy magnitude f=||T°||_F and κ≥0, on f>κ take Q=T°/f. Then f′=Q:T°′; at f=0 no division is used. Identical positive-part formula and bound √(2/3)U0. This moving tensor is justified because it is gradient of a fixed scalar norm, NOT arbitrary angular history.
- For fixed unit n and f=nᵀTn≥0, exact f′=2 nᵀ P_mat n−2νnᵀDn; for any fixed κ≥0, χ=1_{f>κ} has primitive bounded below by −(f(0)−κ)_+/2 and above by [U0−(f(0)−κ)_+]/2 using nᵀDn≥0 and f≤U. κ=0 also includes full directional pressure primitive because f′=0 a.e. on f=0 and nᵀDn=0 there (u·n=0). Alternatively full primitive directly from tensor law: −f(0)/2≤∫nᵀP_mat n≤(U0−f(0))/2.

If Q(t) or selector threshold moves independently, actual Q′:T° or threshold derivative term must be retained. Restricting signed primitive to a general unrelated time mask is not legitimate without its true endpoint transfers. Nothing here bounds a positive variation or |P_mat| time integral to T. These are **signed physical stress accounts** only, no new viscosity allocation.

## 4. Explicit uniform spatial first moment from actual kinetic balance

Use w(x)=√(1+|x|²), |∇w|≤1, Δw=(3+2|x|²)/(1+|x|²)^(3/2)≤3. Take smooth concave increasing φ(s) with φ(0)=0, φ(s)=s near 0, constant for large s, 0≤φ′≤1; w_R=R φ(w/R). This nonnegative bounded weight increases to w since ∂_R w_R=φ−sφ′≥0; |∇w_R|≤1 and Δw_R=φ′Δw+φ″|∇w|²/R≤3. The actual local kinetic equality, integrated against w_R, gives

(∫w_R|u|²)′ + 2ν∫w_R|∇u|²
=∫ (|u|²+2p)u·∇w_R +ν∫|u|²Δw_R.

Integrations valid on smooth prefixes by bounded weights and cutoff approximation. Obtain canonical p via Fourier Riesz pair: p̂(k)=−(k⊗k/|k|²):widehat(u⊗u)(k). Since this contraction has unit Frobenius norm, by Plancherel **||p||₂≤||u⊗u||₂=||u||₄²**. No Riesz L∞ or Lp pressure theorem needed. Hölder/interpolation with C6=2/√3 (existing whole-space Sobolev constant, K6=C6^(3/2)) yields
    ∫|pu| ≤ ||p||₂ ||u||₂ ≤ ||u||₄² ||u||₂ ≤ ||u||₂^(3/2)||u||₆^(3/2)
          ≤ K6 U0^(3/4) Z^(3/4).
Likewise ∫|u|³≤K6 U0^(3/4)Z^(3/4). Therefore the weighted derivative upper is 3K6 U0^(3/4) Z^(3/4)+3ν U0. By Hölder in time and ordinary energy ∫Z≤E0/ν, then monotone convergence R→∞,

    ∫ w|u(t)|² ≤ M1 :=
      ∫w|u0|² + 3 K6 U0^(3/4) T^(1/4) (E0/ν)^(3/4) + 3ν U0 T.

This is explicit from fixed initial datum, ν and finite T. The weighted gradient dissipation was dropped only for an upper bound; it was NOT claimed anew as a debit. No uniform higher moments or max enstrophy assumed.

## 5. New exact data-restricted uniform positive energy and a fresh source clock

For Schwartz solenoidal u0, continuity and k·û0(k)=0 imply û0(0)=0. Its first Fourier jet A0=D_k û0(0) is skew-symmetric, since n·A0 n=0 for all n, and pure imaginary from reality. Let I2=∫|x|²|u0| dx (finite for this initial datum). Taylor bound using |e^(-iθ)−1+iθ|≤θ²/2 gives ||û0(ρn)/ρ−A0 n||≤c_F ρ I2/2.

From §4, ||widehat(u⊗u)(ρn,t)−c_F T(t)||_F≤c_Fρ∫|x||u|²≤c_Fρ M1. The actual finite-time Duhamel identity now gives the following explicit **uniform** bound for all directions and t<T:

    || û(ρn,t)/ρ − A0 n + i c_F Π_n W(t)n || ≤ L1 ρ + L2 ρ²,
    L1=c_F(I2/2+T M1),
    L2=ν T||A0||_F + c_F ν U0 T²/2.

The last constant includes e^(−νρ²t) effect on initial linear jet and integrated heat factor ≤νρ²(t−s); both signs tracked. This uses actual history W(t), no reset or moment truncation.

The angular cross of skew A0 n with symmetric W n vanishes exactly after integration: Π_n drops against A0 n (n·A0 n=0), and ∫(A0n)^*·W n is proportional to trace of skew times symmetric, zero. Hence the squared angular L² norm of the full leading vector is
    (4π/3)||A0||_F² + c_F²(4π/5)||W°||_F² ≥ (4π/3)||A0||_F²,
with no assumed sign of W or its derivatives.

**Only on the initial-data class A0≠0:** let a0=||A0||_F/√3>0 and freeze
    R0=min(1,a0/(4L1),√(a0/(4L2)))  (omit a term with zero denominator).
Then for all 0<ρ≤R0 and t<T, pointwise error ≤a0/2, angular error ≤half the guaranteed leading norm. Plancherel and radial integration yield explicit uniform floor

    U(t) ≥ U_floor = π ||A0||_F² R0⁵/15 >0.

The latter constant follows from squared angular half bound (π/3)||A0||² and ∫₀^{R0}ρ⁴=R0⁵/5. This lower energy is noncircular and depends on u0,ν,T, not on future maxima. It handles permanent adverse residence as far as this energy clock is concerned, but does NOT bound M or any high derivative. If A0=0, this conclusion does not follow; for example the explicitly repaired even profile has A0=0. All CMI data cannot be assumed to have nonzero angular impulse. No perturbation/limiting argument across data with A0→0 is implied.

With earlier c=Z/U and γ=c/m, exact U′=−2νZ gives
    ∫₀ᵀ νc dt ≤ (1/2)log(U0/U_floor),
    ∫₀ᵀ ν c(3−γ)dt ≤ (3/2)log(U0/U_floor)
on the specified data class. In common source ledger of f47c593c…, n=G_A/A−νc(3−γ) is actual net after genuinely available slack, full J_E/A retained. The source-only sector n_+≤Cνc for fixed finite C is now integrably paid unweighted for those data (even F=G_A/A≤(C+3)νc there). It is an alternative sufficient new source clock on fresh owners, no further debit of J_E/A or ¾D3. This does not imply the selector covers the actual unpaid complement. For A0=0 or outside the source gate, no new unweighted claim. All previously proved source/price caps and exact stress tensors retain their original scope.

## 6. Reproducibility and boundaries

Independent exact finite rational angular/tensor regression, 4096 configurations and 24,580 assertions passed (270b799158a20f97efde1c2f699fa45c368a0778, verify_low_frequency_stress_compatibility.js). Script confirms angular contractions, PSD trace-free bound, skew/symmetric cross, diagonal differences and velocity polarizations. Analytic continuum proofs above, not numerical implications. Root original ad93194 stress and low compatibility check passes.

DOKAZANO: low receiving mode symbol, integrated Duhamel compatibility, explicit weighted kinetic first-moment bound and initial-data restricted energy floor, signed anisotropic pressure primitives on fixed level masks, new sufficient source clock on nonzero initial skew-jet class. Kinematic repair cannot realize actual nonlinear history, no claim of finite-time singularity. 
OTVORENO: uniform unweighted joint common net primitive on all actual unpaid record owners, including A0=0, arbitrary orientations and permanent adverse residence. No established bridge from bounded signed low-output/pressure tensors to GA/A. No universal brake, no assumption of future isotropy, no claim of global regularity; original geometric R_rem and record-source route remain distinct, full J_E/A and ¾D3 intact.
