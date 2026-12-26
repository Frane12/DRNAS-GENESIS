# CORE — nonlinear relative-gradient feed without common-spatial-gradient feedback

26 Dec 2026. **Exact parity obstruction for a pointwise/material-pair delayed response law.** Observable T=G_U−G_V, Γ=.5|T|_F², G=∇u, K_p=∇²p, F=−δ(G²+K_p). Full NS material T′=F+νδΔG, Γ′=T:F+νT:δΔG. Common translation gradient ∇_X=∇_U+∇_V; W=ν|∇_X T|_F²/2. All quantities are actual, not a surrogate model. Preserve all old reserves/masks; this audit is not a statement about global all-pair integrated W or global regularity.

## 1. Two exact finite Fourier triads with global record growth and strong positive local feed

Take 2π-periodic solenoidal sine-only initial field
 u(x)=Σ_{α=1}³ A_α sin(k_α·x),
 k₁=(1,0,0), k₂=(0,1,1), k₃=(1,1,1)=k₁+k₂,
 ν=1/1000.
Consider A^(1)=((0,2,0), (−6,0,0), (0,6,−6)) and A^(2)=((0,−3,1), (−6,−3,3), (−1,−5,6)). Each A·k=0, mean zero. Material endpoints initially x_U=(0,0,0), x_V=(π,0,0). At both endpoints velocity zero; actual particles stay put by the parity proof below.

Compute exact pressure from Poisson: tr(G²)=Σ_{α,β}(A_α·k_β)(A_β·k_α) cos(k_α·x)cos(k_β·x). For each unordered α<β, the coefficients of cos((k_α±k_β)·x) in tr(G²) are q=(A_α·k_β)(A_β·k_α); hence its full Hessian contribution at either endpoint is −q (k_α±k_β)⊗(k_α±k_β)/|k_α±k_β|² times the corresponding cosine. No assumed local pressure, no omitted generated frequencies. G and ΔG as sums of A⊗k cos and −|k|²A⊗k cos. The exact matrices and scalar results (all rational) are in the companion JSON; key values:

| witness | Γ | self=−T:δG² | pressure=−T:δK_p | T:F | νT:δΔG | Γ′ | |F|_F² |
|---|---|---|---|---|---|---|---|
|1|488|4032|0|4032|-14/5|20146/5|28352|
|2|476|3876|160/3|11788/3|-326/125|1472522/375|85496/3|
Witness 2 genuinely has both nonlinear deformation and full Poisson pressure feeding the relative gradient; neither absent nor negative. Global normalized moments (unit torus average convention, actual total multiply by (2π)^3): E=.5 average|u|², Z=average|G|², A2=average|Δu|², P=−average G:G², H=P−ν A2=.5 Z′.
| witness | E | Z | A2 | P | H |
|---|---|---|---|---|---|
|1|28|146|398|36|17801/500|
|2|63/2|152|392|171/2|21277/250|
P is directly −1/4 times Σ over six distinct permutations of G_α:G_βG_γ, because only this triad resonates in the product of three cosines. The pressure term in global enstrophy vanishes by actual solenoidality. Both H strictly positive, so actual initial global record growth and actual material pair gradient growth coexist.

## 2. Source rate itself is positive, all generated time-derivative modes retained

Evolve the actual full 3D periodic NS. Even though the initial field has only three sine waves, its first time derivative uses full nonlinear convolution and Leray. If a pair contributes (A_α·k_β)A_β sin(k_α x)cos(k_β x), split into the two sine modes k_α±k_β with half coefficients; project each output orthogonally to its nonzero wavevector; add the original viscous −ν|k|²A and take the minus of projected nonlinearity. Canonicalizing sine sign yields all six nonzero derivative modes in each witness (explicit exact coefficients in JSON). The first pressure-Hessian time derivative is obtained from the full q′=2 tr(GG_t); no pressure derivative modeled. At the stationary endpoints the material derivatives are exactly Eulerian. T′=δG_t; F′=−δ(G_tG+GG_t+K_{p,t}). Direct exact rational computation gives
| witness | T′:F | T:F′ | (T:F)′ |
|---|---|---|---|
|1|3542488/125|8872/375|10636336/375|
|2|7121749/250|1672419887/888250|13487997042/444125|
Both source rates positive. The second witness pressure and self initially feed Γ and the combined source is itself increasing. This is the actual full nonlinear time derivative, not a finite difference of a frozen Fourier ansatz. Independent exact arithmetic (BigInt fractions, no float signs) was executed for these matrices and rates; companion Fraction checker reconstructs them.

## 3. Exact symmetry obstruction throughout the actual smooth periodic history

Initial u is odd about 0 and periodic of period 2π in each coordinate. Full NS and full Poisson are invariant under polar inversion u(x,t)→−u(−x,t), p→p(−x,t). On every smooth strip uniqueness therefore preserves exact parity; p can be chosen even. By translation periodicity the same odd/even symmetries hold about πe₁. In particular at both stationary actual particles for every existing smooth time:
* G is even, ∇G=D²u=0.
* ∇(G²)=0 and ∇K_p (third pressure derivative) is odd, hence vanishes.
* ∇_X T=0, ∇_X F=0 exactly. Thus W=0 and its full material derivative zero; the coupling/projection onto ∇_X F is absent.
This is not a statement of no dissipation: T:F and νT:δΔG are nonzero and the pointwise heat flux and gradient dissipative terms may cancel in W′, not separately vanish. At a spatial zero of ∇_X T the common Laplacian of W can be positive and balance its local negative higher-gradient term. No rotation or pressure counted as viscosity.

Continuity from §§1–2 guarantees a nonzero short physical interval of actual solution on which global H>0, Γ′>0, T:F>0 (and (T:F)′>0 at first), with W=∇_X F=0 identically on this very pair. Therefore an estimate that forces a material-pair reaction or a guaranteed sign of T:F from W and ∇_X F **alone** cannot be true even with positive global enstrophy growth. It does not imply anything about the aggregate full pair shell, and these exact symmetry centers alone have zero measure in the spatial integrals.

Optional family consequence on the torus: multiply fixed witness 2 by amplitude λ≥1 at fixed positive ν. Then initial Γ~λ², F~λ², T:F~λ³, global H=λ³ P−νλ²A2>0; physical ∇_X F,W remain identically zero at pair by parity. Rescale time σ=λt and velocity by λ; the rescaled NS viscosity is ν/λ. Standard periodic high-Sobolev energy estimate for smooth data on short time (transport cancellation and commutator, positive viscosity term discarded) provides a common local smooth interval σ≤c with norms sufficient for pressure Hessian and full T:F continuity, independent λ≥1. Eulerian derivatives bounded in H^{m−2} by those norms, ν/λ≤ν; hence choose c small so T:F of rescaled flow stays positive by continuity uniformly. Thus over each actual history time [0,c/λ], integrated T:F≥c'λ² while W=∇_X F=0 at this pair. This is different initial amplitudes and normalized energies, not unbounded accumulation in one history and not a uniform global shell integral.

## 4. Actual finite-energy R³ localization; full pressure convergence, no periodic identification

Let A_per=curl(-Δ)^−1 u_per be the smooth bounded zero-mean periodic vector potential. Fix smooth ζ=1 on unit ball, 0 outside ball radius 2, and u_L=curl(ζ(x/L) A_per). It is compact, solenoidal, equals the exact witness on |x|≤L, with all fixed-order derivatives uniformly bounded in L, finite R³ energy. At the two fixed endpoints at t=0 local G,ΔG exact, ∇_X T=0 therefore W=0. Actual R³ Poisson Hessian converges to periodic Hessian by matching core and far ∂⁴ Newtonian kernel O(|z|^-5), discrepancy O(L^-2); likewise ∇K_p discrepancy O(L^-3) from ∂⁵ Newtonian kernel O(|z|^-6). The local singular distribution is identical since products u⊗u exactly match around each endpoint; all far tensors uniformly bounded. Thus actual F→F_per, T:F→positive exact value, and ∇_XF=O(L^-3) initially. W′=ν∇T:material derivative of ∇T=0 at that instant regardless of ∇F; the full evolution is smooth. Pointwise source derivative converges to positive rate in §2 by the finite Eulerian pressure jet convergence argument of 80e176f... (pressure gradient far integrable, derivatives moved to smooth bounded data in local split, recursion on time jets). Actual particle velocity zero initially, no false continuation parity at both centers: compact data cannot be odd globally about both distinct centers, and W=0 forever is claimed **only** on periodic history.

Positive initial global H_R3 is rigorous by periodic averaging:
 u_L=ζ(x/L)u_per+O(L^-1) in fixed derivative norms, support O(L³). Hence H_L/L³→P_per∫ζ³−ν A2_per∫ζ²>0 (normalization P_per/A2_per unit periodic averages; ∫ζ³≥|B1|, ∫ζ²≤8|B1|, both witness constants satisfy P_per>8ν A2_per). Actual finite-energy R³ global record grows initially.

For each fixed witness (or each fixed amplitude λ separately), a **finite short same-history** persistence in compact R³ follows without a reset:
* Fix sufficiently high finite m. The projected mild NS map in bounded C^m uses ∥∇e^{νtΔ}P∥_{L¹ kernel}≤Cνt^−1/2 (heat representation of Newtonian multiplier), smooth products satisfy C^m estimates. Uniform initial bounds yield common short existence time T>0, independent L, and uniformly bounded spatial derivatives. Each Picard iteration preserves local smooth convergence uniformly on [0,T] by the integrable spatial kernel and its integrable near-time singularity; splitting far spatial tails and very short time layers justifies uniform convergence. Uniform contraction transfers to actual solutions. Actual pressure derivative convolution (local distribution plus integrable far kernel) then converges locally uniformly. Particle ODEs converge by Lipschitz bounds, so Γ,T:F,W,∇_X F along the actual compact pair converge uniformly to the stationary periodic pair observables.
* Choose the periodic T smaller if needed so Γ′ and T:F remain strictly positive. For large finite L, actual compact pair keeps positive lower bound and W,∇_X F uniformly as small as desired on that same finite T. A positive-measure nearby material pair patch also has positive feed and controllably small W,∇_X F for short T by smooth continuity, but this patch does not determine the global remaining owner sum. For global H on this compact interval, the same mild estimate in H^m gives ∥u_L∥_{H^m}≤C L^(3/2), since derivatives of initial support have this norm and products bound one factor in global C^m and the other in H^m. Actual u_t in H² likewise ≤C L^(3/2) for m≥4. Differentiating global P and A2 gives |H_L′|≤C L³ from these L² and L∞ estimates. Initial positive volume leading term therefore ensures H_L>0 on a possibly smaller common T, without claiming later record growth. These are true short same-history solutions, no imposed pressure, time-step, or fabricated restart.
* Scaling amplitude and choosing L after the amplitude can make initial T:F arbitrarily large while initial ∇_XF arbitrarily small, W=0 and H>0. Because far pressure difference scales quadratically in amplitude and L^-3, choose L even larger as needed. This changes data and energy, no fixed-energy uniform family conclusion; it is a rigorous pointwise structural obstruction.

## 5. Scope of the actual remainder

These witnesses are about true full material relative-gradient equation and an obstruction to controlling its local forcing solely from common gradient production. Both endpoint velocities are zero initially, so they are not high-low adverse mixed Hessian ownership witnesses: the original |u|u Hessian contribution is zero or degenerate there and previous masks may pay them. Do not equate local relative Γ feed with nonzero R_rem, or claim a full-shell lower bound. The cumulative remaining problem requires integrated actual owner and all pressure/velocity terms; no global signed conclusion here. Positive global H and sustained-for-short-time local forcing coexist with absent or tiny common-pair gradient channel; no universal local delayed brake can be inferred from that channel alone. Existing Q, P_H shares and 3/4 D3 untouched.
