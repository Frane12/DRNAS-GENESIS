# DRNAS — Γ and relative material pressure on one terminal history
30 December 2026. **Exact identities and conditional necessary/sufficient criteria. GLOBAL REGULARITY OPEN.** Synthesis of the supplied DRNAS_Gamma.html, MATERIAL_ADJOINT_PRESSURE_AND_SHRINKING_CORE.md and MATERIAL_RELATIVE_PRESSURE_COVARIANCE.md (main cc424d41). No new reserve, no use of protected 3/4 D3. In particular global intrinsic evolution and spatial material pressure are two tests on the same history, not two amounts of available energy.

## 1. Independent audit of the main Γ identity
Normalize ν=1, use a smooth nonzero finite-energy R³ solution on [a,T). Write U=||u||², Z=||∇u||², C=||Λ^(1/2)u||², r=u_t+c(t)·∇u the orthogonal residual of the global translation minimization (NOT the spatially weighted mean velocity below), D=||r||², e=r/√D. D≥ Z²/U because <r,u>=−Z. With A=−Δ+ΠSΠ, Ω=∇u−S, B^c w=−Π[(u−c)·∇w+Ωw], μ=<Ae,e>, Γ=μ+3Z/U, R=(A−μ)e, and P the orthogonal projector on the actual span of ∂_i u, differentiating the orthogonality yields c'·∇u=2PAr. Thus D'=−2μD and e_dot=−R+B^c e+2PR. Here dot denotes the common translated derivative. The A_dot term in μ' vanishes because S_dot=S(r), and <e,S(e)e>=0 by solenoidality. This verifies the supplied (1)–(5) and the sign of the moving projection:
−μ'=Ξ=2||(I−P)R||²−2||PR||²−2<R,B^c e>,
−I(t)=½ log[U(t)^3 D(t)/(U(a)^3 D(a))]
      =−(t−a)μ(a)+∫_a^t(t−s)Ξ(s)ds−(3/2)log[U(a)/U(t)].
The last two terms are a signed moment and the same ordinary energy loss; they are not independent prices. Partitioning into arbitrary negative episodes keeps the endpoint of the unfinished component. The given minimum in (26), G=min(D_kut, Z L_e/4, K_ε Z h χ), is an upper estimate for (−Γ)_+ under the definitions in the supplied note, not the actual signed integral. Use the best available member on each time, never add them. For the new theorem below it is enough to use the exact signed −I; using ∫G in its place is a stronger sufficient assumption.

Independent t=0 periodic regression: for ν=.001 and the actual supplied initial field
u0=(2 sin z+.12 sin y cos z, .6 sin x−.24 sin z cos x, .6 sin y+.072 sin x cos y),
compute full sparse Fourier convolutions without Galerkin truncation through the third time derivative. For odd velocity write uhat(k)=i a_k, so the real coefficients of N(a,b)=−Π(a·∇b) are Π_k Σ_{p+q=k}(a_p·q)b_q. Use v=−νLu+N(u,u), j=−νLv+N(u,v)+N(v,u), k3=−νLj+N(j,u)+2N(v,v)+N(u,j). Parity gives r=v. The independently evaluated values are:
U=2.379296, Z=2.398592, D=.8025314291839991, Z'=.05416563200000003, C'=.019626014062909383;
μ=−.00535578878699158, μ'=.24216200268664084;
Γ=−.00233145890117662, Γ'=.2422363966094394.
Mode counts (u,v,j,k3)=18,62,206,508 after numerical zeros removed. This reproduces the supplied initial signs and values by independently constructing the convolutions. No assertion about its later continuum trajectory: the supplied 80³ trace only resolves a finite prefix to its stated Galerkin residual, later spatial FAIL and failed return prediction remain FAIL. The ORR finite families are not a single infinite history, and their full localization proof has not been separately reproduced in this audit.

## 2. Two exhaustive Γ branches and no finite-time extinction
Let τ=T−t, H(t)=log((T−a)/τ),
J=sup_{[a,T)} √τ Z(t), B=sup_{[a,T)} τ^(3/4)√D(t).
For a hypothetical first finite singularity U_* >0. This part of the supplied argument checks with the actual hypotheses of Escauriaza–Seregin–Šverák (ESS), Lemma 2.2 and Theorem 5.1:
https://www.mathnet.ru/eng/rm609 (DOI 10.1070/RM2003v058n02ABEH000609).
Indeed ∫||u||_3³<∞ by ordinary energy, p in L^(3/2) space-time by Riesz boundedness. At spatial infinity, fixed-radius terminal cylinders have uniformly small integral |u|³+|p|^(3/2); Lemma 2.2 gives uniform spatial derivatives in the exterior up to T. If U→0 the exterior terminal vorticity trace is zero. In a translated exterior half-space, reversed vorticity satisfies the ESS backward heat inequality with bounded coefficients, its terminal trace vanishes, and it has the required local derivatives and Gaussian growth bound (a bounded field suffices after constant normalization). Backward uniqueness makes it zero there for positive reversed times; spatial analyticity and solenoidality then give u=0 everywhere at an interior time. Zero data continue regularly. This rules out a nontrivial first singularity with U_*=0, not just in the bounded-J branch. The same exterior estimate also rules out a putative singularity escaping solely to spatial infinity: if every finite point at T is regular, a finite cover of the remaining compact spatial region gives a bounded velocity up to T and continuation. Thus there must be at least one fixed singular point x_*.

For clarity the central Γ branch equivalence can be verified without using the later spectral-trace conclusions of the supplied note. For any smooth prefix put M=sup_{t,k>0}√k||u_{≥k}(t)||₂ (finite on the prefix). Bernstein on dyadic low bands and orthogonality of pressure and uniform translation when testing against u_{≥K} give
Z_{≥K}≤M√D/√K+C_0 M³ K,
Z≤M√D/√K+C_0(M²+M³)K .
The low contribution uses ||u_{<K}||∞≤CMK, ||∇u_{<K}||∞≤CMK², ||∇u_{<K}||²≤CM²K. The high self-advection term is exactly neutral. Also
| ||u_{≥k}(t)||₂−||u_{≥k}(s)||₂ |≤∫_s^t√D,
by translating the actual whole fluid with the same c.
If B<∞ and M exceeds 4M_a, pick t,k with √k||u_{≥k}(t)||≥M/2. Choose s≤t at τ_s=max(τ_t,(M/(16B√k))^4); if out of range the initial tail already contradicts M>4M_a. Then √k||u_{≥k}(s)||≥M/4, √D(s)≤16³B⁴ k^(3/2)/M³. At K=k/[32C_0(1+M)] the high gradient lower is kM²/16 and the nonlinear upper term ≤kM²/32. Hence M⁴≤const B⁴√(1+M). Uniform prefix bound on M follows, and taking K=τ^(-1/2) gives J<∞. 
Conversely, J<∞ supplies full homogeneous Sobolev smoothing on rescaled intervals away from the terminal time: rescale by ℓ=√τ, w(σ,y)=ℓu(t+ℓ²σ,x+ℓ y); ||∇w||² is uniformly bounded for −1≤σ≤0. Enstrophy estimate Z_w'+||Δw||²≤C Z_w³ and ||w||∞²≤C||∇w||||Δw|| give a uniform integral of ||Δw||² and ||w||∞². Differentiate the full projected equation, use ||∇^j(w⊗w)||₂≤C_j||w||∞||∇^j w||₂, and bootstrap from an interior time of bounded derivative at each step. This controls every fixed positive-order homogeneous derivative on a shorter interval and w in L∞ by interpolation (no bound on scaled ||w||₂ is needed). The equation controls ||w_σ||₂ and its needed spatial derivatives. In original units,
||u||∞≤C_J τ^(-1/2), ||u_t||₂≤C_J τ^(-3/4).
In particular B<∞. For a first singularity Z≥cτ^(-1/2) by the classical enstrophy differential inequality Z'≤CZ³ and the continuation criterion. Using the uniform M and choosing K=c_*τ^(-1/2) small enough in the bound for Z gives √D≥cτ^(-3/4). Consequently the two branches obey:
- BOUNDED J: √D≈τ^(-3/4), −I=(3/4)H+O(1).
- UNBOUNDED J: B=∞, and limsup_{t↑T}(−I−(3/4)H)=+∞.
The latter follows directly from U_*>0 and the logarithmic identity, without claiming a strictly larger logarithmic coefficient. No assumption on which Γ sign comes first. All constants may depend on the genuine fixed history.

## 3. NEW fixed-center recurrent dissipation lemma under bounded J
This is the missing bridge from the global Γ branch to the material local pressure test. The stronger pointwise spatial decay |u|≤M/(√τ+r) used by Pineau–Vicol's Proposition 9.5 is NOT needed here. Instead assume exactly bounded J from the supplied Γ file. Let x_* be any genuine singular point of this same history. Then there exist K<∞, ε>0 and ℓ_0>0 for which **every** 0<ℓ<ℓ_0 satisfies
(1/ℓ) ∫_{T−2ℓ²}^{T−ℓ²}∫_{B(x_*,Kℓ)} |∇u|² dx dt ≥ ε.   (S)
The time slab excludes the final faster scales; hence it is not merely the usual limsup CKN condition.

Proof by contradiction. If (S) fails, pick ℓ_n→0 with the left side <1/n for K=n. Define w_n(σ,y)=ℓ_n u(T+ℓ_n²σ,x_*+ℓ_n y), scaled canonical pressure p_n=ℓ_n²p, −3≤σ<0 for n large. Then ||∇w_n(σ)||²≤J/√(−σ); Sobolev gives ||w_n||₆≤C√J(−σ)^(-1/4). The smoothing argument in §2 applied on compact time intervals inside (−3,0) gives uniform higher positive-order Sobolev derivatives, ||w_n||∞ and ||∂σ w_n||₂, also higher spatial derivatives of ∂σw_n. Local compactness and diagonal selection yield a smooth limit w, with local uniform convergence of the fields and gradients on such compact intervals. By (S)'s negation ∇w=0 on the whole space for σ∈(−2,−1). By the uniform L⁶ bound and Fatou the spatial constant must be zero.

It is important that w solves the ACTUAL equation with full pressure. On each compact time interval local strong convergence plus the uniform global L⁶ bound identifies pressure p=R_iR_j(w_iw_j). For the remote kernel on a ball of fixed radius with source radius >R, the absolute contribution is bounded by
C||w_n||₆² (∫_{|z|>R}|z|^(-9/2)dz)^(2/3) ≤ C_J/R.
The same is true for w. Local pressure convergence in L^(3/2) follows by cutting off the source, using Riesz L³ boundedness on the compactly supported quadratic products, then sending R→∞. This rules out a free harmonic/parasitic pressure. Passing to the full equations on compact sets is legitimate. In particular w=0 at σ=−1. On every subsequent compact interval [−1,−η], ∂σw is globally L² by lower semicontinuity of the bounds on the projected derivatives. Thus w(σ)=∫_{−1}^σ∂σw lies in L² (Minkowski, or exhaustion by balls), with its regular gradients in L², and solves full unforced NS. Ordinary energy implies w=0 on [−1,−η]. As η arbitrary, the entire limit is zero up to the open terminal time.

Now ∫_{−1}^{−η}∫_{B1} (|w_n|³+|p_n|^(3/2))→0. On the final tail the same global L⁶ bound and ||p_n||₃≤C||w_n||₆² give
∫_{−η}^0∫_{B1} (|w_n|³+|p_n|^(3/2))≤C_J η^(1/4),
uniformly in n. Thus the whole unit-cylinder smallness integral tends to zero although x_* is singular. This contradicts ESS Lemma 2.2 (the velocity+pressure ε criterion). One may apply it on internal cylinders ending arbitrarily close to σ=0 with a fixed smaller radius if using only the open prefix. This proves (S). The proof does not identify x_* with the moving centers of the Γ compression events.

## 4. NEW quantitative joint ledger: pressure and Γ on the SAME bounded-J branch
Use the actual fixed terminal target x_*, T and Φ=erf(r/(2√τ))/r. The weighted local gradient price is at least ε c_K for each slab in (S) since Φ≥c_K/ℓ on it. Taking ℓ_j²=ℓ_0² 2^(-j) gives disjoint slabs, so for all late b,
∫_a^b∫Φ|∇u|² ≥ c H(b)−C.
The speed bound in §2 is exactly the stopped-flow confinement gate of the material-adjoint note. Thus for ψ_b(t,x)=E[Φ(b,X_{t→b}(x))], the actual adjoint, ψ_b≥c_J Φ in a fixed ball around x_* for all sufficiently late t≤b. In detail the path displacement is bounded by 2C_J√τ on the positive-probability Brownian event of size ≤L√τ, and the terminal evaluation of Φ gives the lower comparison. For large j the slabs (S) lie inside this fixed ball. Therefore
D_b^mat:=∫_a^b∫ψ_b|∇u|² ≥ c H(b)−C.
The Nash upper estimate ||ψ_b(t)||∞≤C/√τ from the material note and Z≤J/√τ give D_b^mat≤CJ H(b). Both bounds are on the SAME actual dissipation with the SAME adjoint for a given terminal cut.

The terminal weighted storage also has a log upper bound. Uniform M from §2 gives for ANY ball radius R, ∫_{B_R}|u|²≤CM²R (split at K=1/R, low Bernstein and high L² tail). Divide √(T−b)≤r≤R_0 into dyadic shells; Φ≤1/r and each shell contributes O(M²). At r≤√(T−b) use Φ≤C/√(T−b) and the ball estimate; at r≥R_0 use U/R_0. Hence 0≤E_Φ(b)≤C(1+H(b)), uniformly in center. The initial storage ∫ψ_b(a)e(a) remains bounded by volume-preserving pushforward. 
From the exact full energy identity,
P_b=−∫_a^b∫ψ_b u·∇p = E_Φ(b)−E_{ψ_b}(a)+D_b^mat,
we obtain **cH−C ≤ P_b ≤ C'(1+H)** at every fixed singular point in the bounded-J branch. In contrast with the previous Pineau–Vicol-based sufficient hypothesis, NO spatial Type-I decay assumption is added here. This estimate follows from the actual global enstrophy branch and CKN compactness.

Now truncate terminal detector at L_b=L_0(1+H)^(-γ), 0<γ<1, with L_b fixed throughout each interval [a,b]. Use its true adjoint w_b, mass m_b, mean c_b=∫w_bu/m_b and centered pressure work
Q_b = −∫_a^b∫w_b (u−c_b)·∇p
    = −(m_b/2) ∫_a^b E_{w_b/m_b}[(u(X)−u(Y))·(∇p(X)−∇p(Y))]dt.
The signed tail-removal and mean endpoint bounds from cc424d41 give P_b=Q_b+O(U(a)/L_b)=Q_b+o(H). Thus, for late b in bounded J,
**−I(b)=(3/4)H(b)+O(1),    cH(b)−C ≤ Q_b ≤ C'(1+H(b)).**
In particular on a hypothetical singular history the ratio Q_b/(−I(b)) is bounded above AND away from zero at each actual singular center. This is a quantitative relation of two signed diagnostics on the same evolution. It is not a pointwise equality or a claim that the positive pressure and negative Γ intervals coincide. Detector radii can shrink as above, but this does not assert that their material ancestry stays inside the same ball at earlier times.

## 5. Unified sufficient closure (no double count)
On any candidate T, consider the two exhaustive cases:
1. If limsup (−I−(3/4)H)=+∞, the unbounded-J branch is possible; it cannot be excluded from scalar energy alone. Proving limsup (−I−(3/4)H)<∞ would exclude it. A stronger, independently checkable sufficient bound replaces −I by the integral of the pointwise minimum G in the supplied (26). A strict upper coefficient <3/4 already excludes BOTH branches.
2. If the preceding excess is bounded above, a hypothetical singularity necessarily has bounded J. Then EVERY singular point requires Q_b≈H. Therefore proving, at every fixed x_*, a subsequential bound liminf Q_b/H≤0 would exclude the remaining branch. A bounded signed Q_b on a subsequence also suffices. The material confinement in this branch is no longer an independent open hypothesis; it follows from bounded J.
The unconditional fixed-heat shrinking-core test of 61437ecb is an alternative sufficient route in either branch: an upper bound along a subsequence on actual inner signed flux at every potential point excludes singularity. Exterior regularity from §2 then upgrades absence of finite singular points to continuation. No need to close all independent sufficient routes.
These are mathematical implications for the whole permissible initial class, not empirical class membership. A proof still needs the two indicated upper controls (or another complete route). In unbounded J the fixed-center lower lemma (S), smoothing and material gate are not established. Do not equate the different global I/J ratio taxonomy or all local Type-I definitions with this J.

## 6. One experimental and analytic bookkeeping rule
On the same actual DNS history from t=0, keep the full signed Γ moment with moving translation projection and unfinished episode, Z and C, the local true adjoint on the same chosen b, its relative pressure covariance Q_b, and the local gradient slab cost. Use the same t and x_* for the local quantities. Test whether the real pressure covariance saturates its log requirement concurrently with compression and actual critical storage growth, not by combining maxima from independent locations. Record full pressure/projector, terminal/initial storage and all resolution FAIL. The fixed-heat outer flux and material covariance are alternative identities, and the three Γ upper bounds are a minimum. No new D3 allowance or independent charge for their common energy. Spatial co-location of the moving Γ compression cylinders and the fixed singular-point pressure remains to be proved. The numerical regression above tests only supplied initial derivatives; no new continuous trajectory or global certificate is claimed.
