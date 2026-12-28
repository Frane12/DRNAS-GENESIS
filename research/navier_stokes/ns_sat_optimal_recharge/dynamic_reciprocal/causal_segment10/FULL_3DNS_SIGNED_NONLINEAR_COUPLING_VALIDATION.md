# Full 3DNS signed nonlinear coupling validation — one fluid, one history
28 Dec 2026. **Exact identities for a smooth unforced incompressible R³ NS prefix, and finite-prefix necessary harmonic cost.** Prior partial sector bounds remain valid in their own ledgers. **GLOBAL REGULARITY — OPEN.** A periodic/Galerkin numerical match is not an R³ continuous-time certificate. No new D3 expense, no kinetic double counting.

## 1. One PDE and one kinetic clock
For ν>0, div u=0, L=−Δ, Π Leray, N=−Π((u·∇)u)=Π(u×ω), 
u_t=N−νLu, p=Riesz_ij(u_i u_j), −Δp=∂i∂j(u_i u_j).
Here U=||u||²,Z=||∇u||²=||ω||²,A=||Lu||²=||∇ω||². Local kinetic balance with e=|u|²/2:
(∂t+u·∇−νΔ)e=−u·∇p−ν|∇u|².
Pressure is a divergence div(pu), full transport zero on integration, <u,N>=0, U′=−2νZ. Energy cannot be created by the full nonlinear term; redistribution CAN grow velocity derivatives and critical geometric/velocity functionals. Every later identity uses this exact same pressure and tangent, no new forcing.

With G_ij=∂j u_i, S=sym G, ω=curl u,
(D_t−νΔ)G=−G²−∇²p,
(D_t−νΔ)ω=Gω=Sω.
Consequently Z′=2∫ω·Sω−2νA = −2∫G:G²−2νA; the full pressure-Hessian contraction with G vanishes globally by solenoidality, not locally or in a weighted contraction. Symmetric/antisymmetric parts of G exchange; actual pressure Hessian changes the geometry even when it has zero global energy work. These are exact independent ways to reconstruct spectral enstrophy production. No assumption of positivity or instantaneous braking.

## 2. Full spectral donor/receiver/mediator and pressure ownership
For three fixed disjoint Fourier projections Q_i summing to identity (general finite partition likewise), u_i=Q_i u. Define all 27 signed advective transfers
T_{i←j|m}=−2 Re<u_i,(u_m·∇)u_j>.
Solenoidality of mediator gives T_{i←j|m}=−T_{j←i|m}, including zero diagonal, so Σ_{i,j,m}T=0. Band energy
(||u_i||²)′=Σ_{j,m}T_{i←j|m}−2ν||∇u_i||²
because the receiver is solenoidal. No missing pressure energy term. For moving projections include 2<Q_i u,Q_i′u> when differentiable or actual boundary jumps; smooth overlapping masks alone are not orthogonal energy partitions.
In Fourier Nhat(k)=−i Π_k ∫_{p+q=k}(q·û(p)) û(q) dp (normalization convolution factor understood for unitary Fourier transform). The pair of opposite receivers in a complete triad with mediator p cancels because p·û(p)=0 and k+p+q=0. No artificial omission of one donor. Thus Σ receivers transfer zero, whereas λ=|k|² weighted sum produces Z′+2νA; this is not automatically transverse F₂ production or orientation change.
Pressure must be reconstructed from the same complete stress: p=Σ_{i,j}p_ij, p_ij=Riesz(u_i⊗u_j). Ordered two-donor terms (or grouped mixed factor 2) retained exactly. This pressure donor accounting is different from the 27 energy-transfer channels. For actual speed receiver classes χ_R(s)≥0, Σχ_R=1, and scalar pressure donor p_D,
T_{D,R}=−∫χ_R(s) u·∇p_D, Σ_R T_{D,R}=0 for every D because div u=0, Σ_D T_{D,R}=actual pressure redistribution on R. No inference that pressure work received is the donor's *own* physical energy loss; the donor names identify the stress source of scalar pressure. For spatial kernel cuts that are not separately scalar gradients first regroup before invoking neutrality.

## 3. Material amplitude and exact kinetic level continuity
Let s=|u|, n=u/s where s>0, a=−∇p+νΔu. Then D_t s=n·a, D_t n=(I−n⊗n)a/s, (D_t−νΔ)s=−n·∇p−νs|∇n|².
On positive speed levels r use measures ρ=pushforward dx under s, G_r=pushforward |∇s|²dx, H_r=pushforward |∇n|²dx, J_P=pushforward −n·∇p dx. Exact distribution
∂tρ+∂r J=0, J=J_P+ν∂r G_r−νr H_r.
Define kinetic energy measure E_r=(r²/2)ρ and σ_P=r J_P (the signed actual kinetic pressure redistribution). Multiplying by r²/2 and product rule yields the new kinetic level continuity:
∂t E_r+∂r [r² J/2−νr G_r]=σ_P−ν(G_r+r² H_r).
The last measure is the actual nonnegative physical kinetic dissipation; ∫σ_P=0. This is a true flux in *speed space*, not physical spatial compression of an incompressible liquid. Moving threshold k(t) has relative energy-level flux (k²/2)J(k)−νkG(k)−k′ E_k, where traces exist; weak tests keep boundary distributions in general.
Near r=0, ρ,J_P,H_r may individually have infinite total mass on R³; do not use them unweighted at zero. E_r and σ_P finite, r²H_r=(|∇u|²−|∇s|²) pushforward finite. Distribution product can be checked directly with radial f(s) whose f′(0)=0, compact approximation near zero and infinity, using finite U,Z and bounded s on each smooth prefix; this recovers exact e evolution. At zero gradients vanish a.e. on the zero set. Integrating kinetic level equation with test 1 recovers U′/2=−νZ. It is not a second kinetic loss.
For moving h>0, F_h(s)=(s−h)_+³/3, q_h=(s−h)_+² n, H_h=D_u q_h PSD. Use level test 2F_h(r)/r², zero below h, recovering
S_h′+D_h=P_h−h′J_h,
S_h=∫F_h, J_h=∫(s−h)_+²,
P_h=−<q_h,∇p>,
D_h=ν∫_{s>h}[ (s−h)²/s (|∇u|²−|∇s|²)+2(s−h)|∇s|²].
This follows also direct local chain rule; same viscosity, D_h≤D3 and D_h≥D3_{s>2h}/4. Testing speed levels with kinetic excess (s−K)_+²/2 gives exact kinetic threshold equation and same pressure work P2,K, as previously archived. No extra viscosity gained from changing test.
For each scalar pressure donor p_D, define tail of σ_D: T_D(r)=−∫_{s>r}u·∇p_D. Exact cubic pressure P_h,D=∫_h∞(1−h²/r²)T_D(r)dr; kinetic excess P2,K,D=∫_K∞ K/r² T_D(r)dr. The broad speed-layer pressure P_h−P_k above level K≥k is exactly ((k²−h²)/K)P2,K. Therefore broad/peak speed-layer coupling and donor/receiver level continuity are consistent; upper-threshold memory cancels between broad stock S_h−S_k and peak S_k, while initial h movement persists. Prior proof of remote level transfer (df530171748cd88510efaea51e0dd1733a5f742f) applies in its own exact ledger, not added to overlapping Fourier sectors.

## 4. Direct Leray force closure check: pressure, amplitude geometry, enstrophy
The *same full* N satisfies the second independent identity
P_h=<N,q_h>,
because <(u·∇)u,q_h>=∫u·∇F_h(s)=0. Thus the cubic pressure work can be reconstructed as a full Leray nonlinearity pairing in space or Fourier via Parseval. This is an exact full-donor equality, not termwise for restricted donor advection: isolated donor raw transport need not vanish against q_h.
For U>0 set λ_h=<q_h,u>/U≥0 and q_perp=q_h−λ_h u. No positive lower bound U assumed; on any actual nonzero smooth prefix ratio defined, zero solution handled separately. Then q_perp⊥u, P_h=<N,q_perp>. Define μ_t(dx)=s²dx/U (probability), β_h(s)=(s−h)_+²/s with zero at s=0. λ_h=mean_μ β_h and
||q_perp||²=U Var_μ(β_h).
Exact entropy shape equation:
S_h′+h′J_h+ν λ_h Z=<q_perp,u_t>=√U <q_perp,(u/√U)_t>.
Indeed <u,u_t>=−νZ. Thus the uniform kinetic amplitude loss is separate from the actual shape/velocity-distribution change needed for positive entropy source. Pressure can drive shape without net kinetic input. Do not equate normalization with physical production or assert this variance is uniformly small.
Differentiating kinetic neutrality gives −<N_t,u>=||u_t||²+ν Z′/2. Full derivative of nonlinear force is N_t=−Π[(u_t·∇)u+(u·∇)u_t], equivalently −Π div(u_t⊗u+u⊗u_t); this is actual complete stress, not independent forcing. For H_h=Dq_h,
P_h′+λ_h(||u_t||²+νZ′/2)
=<N_t,q_perp>+<N,H_h N>−ν<N,H_h Lu>+h′<N,∂h q_h>.
Joint signed simplification WITHOUT taking independent absolute maxima:
P_h′=<N_t,q_perp>+<N,(H_h−λ_h I)u_t>+h′<N,∂h q_h>.
The first term also equals ∫(u_t⊗u+u⊗u_t):∇Π q_perp (sign via divergence IBP). Actual moving λ satisfies 
λ′_h=[<H_h u_t,u>+<q_h,u_t>+h′<∂h q_h,u>]/U+2ν(Z/U)λ_h, ∂h q_h=−2(s−h)_+ n.
One may keep the negative record term and integrate by parts λ_h Z′, but it produces the actual unfixed λ_h′Z and endpoint. H_h−λ_h I need not be PSD: tangential eigenvalue (s−h)²/s−λ_h, radial 2(s−h)−λ_h. This is the actual centered nonlinear covariance coupled to deformation of N; it is not universal damping. No inequality follows merely from the positivity of H_h or from rotation of the full N. Prior normalized tangent clock ∫||u_t||²/Z² finite does not pay λ_h||u_t||² on the critical clock without extra proof. This gives one explicit full-dynamics consistency test between the previously separate pressure, geometric rotation and velocity-layer description; it does not replace the remaining critical estimate with an asserted new lemma.

## 5. Summed selective critical demand and exact remaining physical obligation
X=M/Z0, w=1/(1+log X), h=h0 X^.25, actual Stieltjes record derivative dlog M≥0. Combining the exact equations:
w(t) S_h(t) + ∫_0^t w D_h dt + ∫_0^t [w² S_h+wh J_h/4] dlog M
= S_h(0)+∫_0^t w P_h dt .
The nonnegative record memory contains both moving normalization and threshold, not extra dissipation. All lower/upper velocity layers, donor partitions, pressure gradients, enstrophy and deformation must reproduce this one sum. No double-booking the master reserve.
Use the previous disjoint HH pressure ledger on each complete actual stage (8a1c8e40b80a8a05f0d6fa058293100df3be24d5): true deep trough paid; low output, low and extreme donors, extreme receiving output, old heat, remote HH, high fresh and far spatial parts paid by actual ordinary/normalized energy clocks, finite T. Write P_h=P_paid+P_rem exactly in that ownership. Broad/peak identity is a separate regrouping of the same P_h — to combine bounds one must take disjoint sectors explicitly, not count both. Uniform ∫w|P_paid|≤C_paid. 
From annular selection and high-speed localization (2526746, f1409357), for every complete record I_j, without singularity assumption, actual D_h action ≥d_H/4>0. Therefore at the last completed time t_n:
∫_0^t_n w P_rem dt − ∫_0^t_n [w²S_h+whJ_h/4]dlog M
≥ (d_H/4) Σ_{j=0}^{n−1} 1/[1+(j+1)log2] − S_h(0) − C_paid.
This is the exact *necessary positive physical pressure surplus* required by arbitrary long actual record histories after known prices, including every incomplete cycle inside each completed interval. Bound is data-dependent, n is arbitrary finite, no singularity assumed. If the remaining signed primitive minus memory has an independently finite upper bound (or strictly smaller divergent leading cost), the number of records is bounded, Z uniform and standard H¹ continuation excludes a finite maximal smooth time. Such upper bound is NOT proven. It is not valid to call the original protected 3/4 D3 a known finite budget. Local or periodic positive/negative pressure samples and a numerical matched first doubling do not prove this uniform inequality.

## 6. Validation protocol and scope
Each structural identity independently audited: local kinetic pressure, vorticity/strain and full projection; exact paired energy transfer; kinetic amplitude flux; moving cubic Hessian and full Leray pressure equivalence; centered force derivative; complete record harmonic demand. The physical checks must use actual same fields with pressure reconstruction and full nonlinear tangent, no temporal secant replacing N_t, and must separate finite native Galerkin truncation from full polynomial tangent. Existing seven saved fields and signed HH gates (8a1c8e40), CORE periodic adverse precursor and analytic ℝ³ localization demonstrate nonuniversal instantaneous pressure absorption. Earlier N192/N224 first-doubling spatial FAIL is retained, no threshold change. A successful strict N320/N352 numerical match validates one finite first-doubling history within that numerical model, never a continuum certificate, arbitrary-data theorem or upper budget on this remaining n→∞ source.
