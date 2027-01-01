# Local three-axis vorticity peak dynamics: axial stretch, two transverse reactions, actual surrounding geometry
2027-01-01. Frane's physical instruction: start from the local possible singularity and simultaneous three spatial components through time, not the global kinetic-energy ledger. Same full unforced incompressible R³ NS, ν>0, smooth prefixes; sufficient decay and regularity for spatial maxima and Biot–Savart. GLOBAL REGULARITY OPEN. ¾D₃ untouched.

## 1. Three objective vector components on every nonzero vortex
A=∇u, S=sym A, O=skew A, H=∇²p, ω=curl u, ρ=|ω|, ξ=ω/ρ, P⊥=I−ξ⊗ξ. Use the actual instantaneous vortex direction as the primary axis and the entire orthogonal plane as the other TWO axes. No permanently assigned direction. Define
 α=ξ·Sξ, b=P⊥Sξ, f=Sξ=αξ+b, b·ξ=0,
 k=|∇ξ|², M_mix=Σ_l (∂l S)∂lω, L=D_t−ν∆,
 L_ρ=L−2ν∇logρ·∇.
All are pointwise on ρ>0; at ω=0 use the original smooth vector equation. There is no division by an eigenvalue gap. In any orthonormal tangent frame, b has exactly two physical components, whose individual time derivatives additionally include frame rotation; the vector equation below is invariant.

Exact full PDE:
 Lρ=ρ(α−νk),
 L_ρ ξ=b+νkξ,
 L_ρ f=−Hξ−2ν M_mix/ρ−(α−νk)f.
Proof: quotient rule for L, Lω=Sω, L(Sω)=−Hω−2νM_mix. The mixed derivative quotient transport is necessary; omitting it loses the full viscosity.

Product rule gives
 L_ρ α=|b|²−α²−ξ·Hξ−(2ν/ρ)ξ·M_mix−2νΣ_l ∂lξ·∂l b,              (L1)
 P⊥L_ρ b=−(2α−νk)b−P⊥Hξ−(2ν/ρ)P⊥M_mix+2νΣ_l (∂lα)∂lξ,   (L2)
 ξ·L_ρ b=−|b|²+2νΣ_l ∂lξ·∂l b.                              (L3)
For example, L_ρα=(L_ρξ)·f+ξ·L_ρf−2ν∇ξ:∇f; use f=αξ+b and ξ·∂lξ=0. L3 follows by differentiating ξ·b=0. These equations retain all three physical components, pressure coupling, orientation gradients and diffusion. The transverse squared equation is
 (1/2)L_ρ|b|²=−(2α−νk)|b|²−b·Hξ−(2ν/ρ)b·M_mix
             +2νΣ_l (∂lα)b·∂lξ−ν|∇b|².                    (L4)
Thus positive axial stretching contributes −2α b to turning, while |b|² feeds axial growth, and the same full Hessian and mixed viscosity can alter both. There is NO assertion that −2α dominates other terms. The trace of H is fixed by −tr A² and contributes to axial channel; its isotropic part has no transverse projection. H is never freely chosen or set trace-free. F norm identity |F|²=ρ²(α²+|b|²).

## 2. Exact local maximum growth, including migration of the singular candidate
For nonzero smooth decaying vorticity let M(t)=max_x ρ(t,x); active maxima x_*(t) need not be the same particle. At any smooth spatial maximum, ∇ρ=0, ∆ρ≤0; hence D_tρ=∂tρ and
 (d/dt) log M = α(t,x_*) − ν|∇ξ(t,x_*)|² − ν(−∆ρ(t,x_*))/M             (L5)
at a.e. differentiability time of M. On compact smooth prefixes with decay, maxima are attained in a common compact region locally where M>0; the maximum envelope is locally Lipschitz and right/left derivatives are max/min of the time derivatives over active points. At differentiability all active values agree. This handles simultaneous maxima, relocation and degeneracy, retaining every return. At a genuine spatial peak both losses are nonnegative. They arise separately from direction variation and curvature of vortex magnitude.

For complete first hits M_j→2M_j, along ANY measurable active maximum at a.e. differentiability time, introduce actual clock dτ=M(t)dt. Define G=(α/M), D=ν|∇ξ|²/M−ν∆ρ/M² at the peak. Then
 ∫_{τ_j}^{τ_{j+1}} (G−D)dτ=log 2.                              (L6)
No monotonic assumption, no global energy budget. The maximum-vorticity continuation criterion implies a finite-time singularity of the standard smooth solution requires an unbounded sequence of these records (and ∫M dt infinite). See Constantin–Fefferman's original directional regularity paper https://iumj.org/article/3627/ for the classical geometric context, not a claim that the present algebra is an unconditional theorem. Peak records are a distinct clock from enstrophy records.

## 3. Surrounding 3D geometry enters the axial channel exactly
Biot–Savart on R³ gives, with x fixed, n=z/|z|,
 α(x)= (3/(4π)) pv ∫ (ξ(x)·n)[ξ(x)×n]·ω(x−z)/|z|³ dz.
The local derivative distribution's antisymmetric part vanishes in this axial contraction. Hence define the actual signed shell signal
 B(r,x)=(3/(4π))∫_{S²}(ξ·n)(ξ×n)·ω(x−rn)dΩ,
 α(x)=∫₀^∞ B(r,x) dr/r.
This uses all three spatial axes, not a single plane. Parallel or antiparallel neighboring vorticity gives zero contribution to this angular source. Opposite points combine through their even part since the angular factor is even. For smooth ω at x the constant and linear Taylor terms vanish. Using ∫n_i n_j n_k n_l dΩ=(4π/15)(δijδkl+δikδjl+δilδjk):
 B(r,x)= (r²/5) ξ·(∇curl ω)ξ+O(r⁴)=−(r²/5)ξ·∆S ξ+O(r⁴).
The O(r⁴) statement uses four bounded spatial derivatives locally and the odd cubic term cancellation. Exact pressure-independent geometric relation: write ρ_r=normalized indicator of ball B_r (not the vortex magnitude ρ). Then
 α_near(r)=∫₀^r B(s,x)ds/s=ξ·(S−S*ρ_r)ξ,
 α_far(r)=ξ·(S*ρ_r)ξ.
Proof: the symmetric velocity-gradient kernel of Biot–Savart is degree-two tracefree Hessian kernel of Newton potential composed with the cross-product tensor; averaging Newton potential over a ball gives isotropic Hessian inside (whose symmetric contraction is zero), and the unchanged original Hessian outside by harmonicity. Its local distributional antisymmetric term also vanishes. The inner expansion S*ρ_r=S+(r²/10)∆S+O(r⁴) independently verifies the shell coefficient and sign. Each arbitrary radius carries its own signed actual contrast, not a separately budgeted source.

Let Ž=S−S*ρ_r with fixed r, Q_S=S²+O²+H. Exact transport:
 LŽ=−(Q_S−Q_S*ρ_r)−[u·∇(S*ρ_r)−(u·∇S)*ρ_r].
The square bracket is the true relative-transport commutator ∫ρ_r(z)[u(x)−u(x−z)]·∇S(x−z)dz. For a time-dependent r(t) add −r'∂r(S*ρ_r). A moving core adds its actual motion relative to the fluid if sampling its time derivative. This ties shell contrast to full pressure Hessian, the three-axis deformation, rotation and transport through time. L5–L6 can therefore be written directly in terms of actual signed strain contrast on every shell, minus both local losses. A finite-time singularity cannot be excluded by merely showing one shell or one tangent direction is unfavorable: the rest of the same fluid can compensate.

## 4. CORE exact physical countertest to an instantaneous local sign claim
One can set smooth compact solenoidal data equal near 0 to a tracefree affine field with S=diag(−a/2,−a/2,a), ω=ω₀ e3 (a>0,ω₀>0), obtained by cutting off the vector potential −(x×Ax)/3. Indeed curl(x×Ax)=−3Ax for div(Ax)=0 and homogeneous degree one. There ρ is locally constant, α=a, b=0, k=0, M_mix=0. Actual D_tρ=aρ at the initial point, regardless of canonical pressure, and L1–L2 reduce to −a²−H33 and −P⊥He3. This is a local flat peak, not necessarily a global maximum or singularity.

Even unchanged ALL local spatial jets do not determine their next response: add a compact divergence-free velocity packet with disjoint support near R e3. Since cross stress vanishes, its pressure Hessian at 0 is exactly the fourth Newton derivative paired with packet stress,
 ΔH33(0)=∫ ∂33∂kl N(−y) v_k v_l dy.
On the axis the diagonal components are (∂3311,∂3322,∂3333)N=(-12,-12,24)/(4πR⁵), off-diagonals zero. Construct v=curl(0,φ,0) supported in a small ball of radius εR around Re3. For φ=k^{-1}χ sin(kx1) the e3 component dominates in L² as k→∞; for φ=k^{-1}χ sin(kx3) the e1 component dominates. Continuity of fourth derivatives on the small remote ball gives opposite strict signs of ΔH33 for sufficiently small ε and large finite k. Multiplying packet amplitude changes the pressure correction quadratically. These are TWO different legitimate initial fields, not independent manipulations of pressure during one evolution. They preserve all local initial velocities and gradients near the core but make the initial material derivative of axial stretching more negative or more positive. This shows why the full spatial environment must remain inside the axial/transverse time equations even in a tiny core.

## 5. Next exact local/global bridge (OPEN)
Attack from L1–L6 with the shell contrast evolution: prove an independent cumulative upper on ∫ M G dt relative to both nonnegative peak losses, or show infinitely many prospective doublings cannot finish in finite physical time. Use pressure's trace AND deviatoric Hessian, two transverse components as one vector, their true orientation/diffusion and all surrounding zones, including migration. A single unfavorable instant or arbitrary prohibition of alignment does not prove it. Same-fluid regeneration is the missing inequality, not a global kinetic-energy budget. No artificial singularity, no use of ¾D₃.