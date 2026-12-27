# CORE/GENESIS — exact cubic zero-impulse complement and terminal Fourier second jet

27 Dec 2026. **DOKAZANO**: existence of nonzero compactly supported smooth solenoidal data that satisfy both the zero angular-impulse and isotropic accumulated-stress conditions throughout their classical NS history; weighted first-moment kinetic energy; terminal second Fourier jet compatibility; algebraic surjectivity of the symmetric-stress contraction. **OTVORENO**: actual extinction for these data (not asserted), arbitrary-data Osgood complement and global regularity. Neither J_E/A nor ¾D3 is spent.

Notation and hypotheses are as in EXACT_LOW_FOURIER_TOROIDAL_ENERGY_FLOOR_AND_TERMINAL_STRESS.md, with U=||u||₂², Z=||∇u||₂², c0=(2π)^(-3/2), ν>0. All estimates are on classical pre-terminal prefixes with t<T*≤T<∞ when a terminal time is considered. Initial data Schwartz, or smooth with the stated finite moments. Only the original energy identity U(t)+2ν∫₀ᵗZ=U0 is used.

## 1. Exact adversarial full 3D cubic symmetry

Let O be the 24 orientation-preserving signed permutation matrices (proper rotations of the cube). Choose x0=(1,2,4), whose orbit O x0 has 24 distinct points. Choose ε less than half the minimum orbit separation. Take a nonconstant real smooth scalar bump φ compactly supported within B(x0,ε), and a constant vector a such that v=curl(φ a)=∇φ×a is not identically zero. Define

    u0(x)=Σ_{R∈O} R v(Rᵀ x).

Each summand is smooth, compactly supported and divergence-free by orthogonality of R; the supports are disjoint, hence u0≠0 and U0=24||v||²>0. It is full 3D data, not a periodic or one-dimensional model. Relabeling R by Q R proves u0(Qx)=Q u0(x) for every Q∈O. The unforced incompressible NS equations (including the pressure projection and viscosity) are covariant under Q. Uniqueness of classical solutions on every smooth prefix therefore preserves the equivariance: u(Qx,t)=Q u(x,t).

Define A_imp,ij=∫x_j u0_i, T_ij(t)=∫u_i(t)u_j(t). A_imp is skew from solenoidality and vanishing boundary integrals as in prior first-jet proof. Change variables x→Qx gives A_imp=Q A_imp Qᵀ and T(t)=Q T(t) Qᵀ. A real 3×3 matrix invariant under conjugation by the 180° rotations about coordinate axes is diagonal: the off-diagonal entries change sign. The 90° rotations about those axes force equal diagonal entries. Thus A_imp is scalar and skew, hence zero, and

    T(t)=(U(t)/3) I,      S(t)=∫₀ᵗ T=(I/3)∫₀ᵗ U.

Both previously proved terminal necessary conditions are satisfied identically. 3λmax(S(t))−tr S(t)=0. This is a genuine classical NS symmetry class, not a scalar synthetic model; existence is asserted only to each actual smooth time, no finite-time extinction/singularity is claimed.

## 2. A first spatial moment of kinetic energy, not of velocity

Assume ∫w|u0|²<∞ with w(x)=√(1+|x|²). Set w_R=R f(w/R), R≥1, where f∈C∞([0,∞)) is nonnegative, f(s)=s for s≤1, constant for s≥3, with bounded derivatives. f(s)/s is bounded, so w_R≤C_f w and w_R→w pointwise. Since |∇w|≤1 and Δw=2/w+1/w³≤3,

    ||∇w_R||∞≤||f'||∞=:C1,
    ||Δw_R||∞≤3||f'||∞+||f''||∞=:C2.

The local kinetic energy identity, multiplied by w_R, gives

    d/dt ∫w_R|u|² + 2ν∫w_R|∇u|²
      =ν∫Δw_R |u|² + ∫∇w_R·(|u|²+2p)u.

For fixed R the weight is bounded. This integral identity is justified by compact outer cutoffs and passing to infinity using finite U(t), integrability of Z, and the flux bound below. Use the actual pressure p=Σ R_iR_j(u_i u_j) in L^(3/2); ||p||_(3/2)≤C_P||u||₃². The Sobolev and interpolation estimate with ||u||₆≤C_S||∇u||₂ gives

    ∫₀ᵗ ||u||₃³ ds ≤ C_S^(3/2) U0^(3/4) T^(1/4) (U0/(2ν))^(3/4)=:F_T.

All terms are integrable, since ∫|p u|≤||p||_(3/2)||u||₃. Discarding nonnegative localized dissipation (no new allocation of it),

    ∫w_R|u(t)|² ≤ C_f∫w|u0|²+ν C2 U0 T+C1(1+2C_P)F_T=:M_T.

Fatou's lemma as R→∞ yields the same uniform bound for w. In particular

    ∫₀ᵗ∫|x| |u|² dx ds ≤ T M_T.

This uses only the original energy budget; it assumes no bounds on higher norms, future enstrophy, or U from below. It does NOT prove that ∫|x||u| is finite for t>0.

## 3. Exact terminal second Fourier jet

Assume also ∫(1+|x|²)|u0|<∞. Define B_i,jl=∫x_j x_l u0_i (symmetric jl), A_imp as before, and

    C_ij,l(s)=∫ x_l u_i(x,s)u_j(x,s) dx,   C*_ij,l=∫₀^T* C_ij,l(s) ds.

The latter exists absolutely by Section 2; C_ij,l=C_ji,l. For unit n, abbreviate B(n,n)_i=B_i,jl n_jn_l and C(s;n,n)_i=C_ij,l(s)n_jn_l. Initial Fourier expansion from dominated convergence is

    û0(ρn)=−i c0 ρ A_imp n − (c0/2)ρ² B(n,n)+o(ρ²),

uniform in n (zero mean from incompressibility). Solenoidality at first and second order gives nᵀA_imp n=0 and n·B(n,n)=0 for all n, by expansion of n·û0(ρn)=0.

For the stress tensor pointwise in time,

    widehat(u⊗u)(ρn,s) = c0 T(s)−i c0 ρ C_n(s) + error,

where (C_n)_ij=C_ij,l n_l. The integrated error is o(ρ), uniformly in n and prefixes t≤T, because after division by ρ its absolute integral is bounded by

    c0∫₀ᵗ∫|x| |u|² min(ρ|x|/2,2) dx ds →0

by dominated convergence using the finite weighted integral from Section 2. This bound follows from |e^(-ia)−1+ia|≤min(a²/2,2|a|). The exact Fourier Duhamel formula on every smooth prefix is

    û(ρn,t)=e^(-νρ²t)û0(ρn)−iρ∫₀ᵗ e^(-νρ²(t−s)) Π_n widehat(u⊗u)(ρn,s)n ds.

Replacing heat factors by one here changes the leading initial and stress terms by O(ρ³), since |1−exp(−νρ²t)|≤νρ²T and ||T(s)||≤U0, with the higher terms smaller. Thus uniformly in t<T*, n,

    û(ρn,t)=−i c0 ρ[A_imp n + Π_n S(t)n]
             −c0 ρ²[B(n,n)/2+Π_n∫₀ᵗ C(s;n,n) ds]+o(ρ²).

If U(t)→0 at finite T*, the terminal Duhamel Fourier representative is zero. To justify this without assuming smoothness at T*: for each k≠0 the Duhamel RHS converges by dominated convergence (bounded stress Fourier tensor by c0 U0, finite T*), and the terminal representative is continuous away from 0. Plancherel U→0 implies a subsequence of û(t)→0 a.e. (or Fatou implies zero a.e. limit); continuity implies zero for every k≠0. The terminal leading first-jet necessarily A_imp=0 and S*=aI by prior exact toroidal cancellation and PSD criterion. The terminal quadratic coefficient must then satisfy

    B(n,n)/2 + Π_n C*(n,n)=0, every unit n.       (SECOND JET)

This is exact necessary compatibility from full NS, not sufficient for extinction: the actual C* retains all spatial/time dependence.

## 4. No obstruction from symmetry of first-moment stress tensor alone

For any real vector-valued homogeneous quadratic F_i(k)=D_i,jl k_j k_l, choose D_i,jl=D_i,lj. Define algebraically

    C_ij,l = D_i,jl + D_j,il − D_l,ij.

Then C_ij,l=C_ji,l and (C_ij,l+C_il,j)/2=D_i,jl by index symmetry. Contracting k_j k_l gives C(k,k)=F(k) exactly. Conversely symmetric ij tensors have the same dimension 18 and are recovered uniquely from the symmetrized output by this identity; no algebraic range loss. In particular, if F is transverse (k·F(k)=0), Π_n C(n,n)=F(n). Taking F=−B/2 satisfies SECOND JET using a tensor symmetric ij, for every transverse quadratic initial jet. Thus transpose symmetry alone gives no new universal obstruction. Physical C* is NOT freely selectable; it must arise from the actual integrated x_l u_i u_j on a single classical history. The calculation does not prove that the constructed algebraic C is physically achievable.

In the exact cubic CORE class Section 1, B is invariant under the threefold tensor action Q on all indices. C(s), existing by Section 2, is likewise invariant: its indices transform by Q each. Under the 180° axial rotations the product of coordinate signs must be +1 for each nonzero component. For rank three this forces all three indices distinct (counts all odd). A 90° axial rotation exchanges the distinct axes of the two symmetric indices with exactly one sign flip, so such component equals its own negative by symmetry. Hence B=0 and C(s)=0 for all times where defined; SECOND JET is vacuous for the full equivariant CORE history. This does not imply the complete terminal Fourier representative is zero.

## 5. What is closed and what is not

- DOKAZANO: real C_c∞ nonsingular initial data with exact first-jet/stress symmetry compatibility along their actual smooth NS histories, not an extinction witness.
- DOKAZANO: weighted kinetic moment bound and exact signed terminal second jet under the stated initial moments; no new dissipation.
- DOKAZANO: the index symmetry C_ij,l=C_ji,l cannot by itself obstruct a transverse initial homogeneous quadratic jet (surjectivity); in full cubic equivariance both quadratic tensors vanish.
- OTVORENO: whether the full dynamics can realize SECOND JET for a nontrivial datum when it approaches U→0, or all higher/nonlocal Fourier compatibilities and singular dynamics. The weighted estimate imposes actual size constraints (e.g. ||C*||_F≤∫₀^T*∫|x||u|²≤T M_T), but does not yield a contradiction for every admissible datum. No Osgood remainder is paid by a merely formal tensor identity.

Full J_E/A and ¾D3 remain intact. Global regularity remains OPEN.
