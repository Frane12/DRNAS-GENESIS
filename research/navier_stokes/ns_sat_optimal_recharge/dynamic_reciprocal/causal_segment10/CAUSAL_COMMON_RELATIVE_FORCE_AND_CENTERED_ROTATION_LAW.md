# Causal common/relative force and centered geometric rotation: exact signed PDE and compulsory action
28 Dec 2026. **PROVED exact laws and necessary stage-cost inequalities.** Not a proof of global regularity. Original causal Gram of 0ad14f8 and 435ae4e. No new J_E/A or 3/4 D3 debit. All temporal fields are evaluated on a single actual NS history.

## 1. Exact common/relative nonlinear force tangent, full Leray pressure and heat operators

Fix two actual times t+τ and t (constant physical lag τ for simultaneous t derivative). Let u±, a=(u_++u_−)/2, v=u_+−u_−, N±=−Π div(u±⊗u±), F=(N_++N_−)/2, D=N_+−N_−. Then
F=−Π[(a·∇)a+(v·∇)v/4], D=−Π[(a·∇)v+(v·∇)a],
a_t=F−νLa, v_t=D−νLv, L=−Δ.
The exact pressure Poisson identities, mean/relative energy exchange, and all variable-τ terms are in 435ae4e. Differentiating the actual nonlinear forces and using the product rule for L gives
F_t+νLF =
−Π[(F·∇)a+(a·∇)F+((D·∇)v+(v·∇)D)/4]
+2νΠ Σ_l[(∂_l a·∇)∂_l a+(∂_l v·∇)∂_l v/4],
D_t+νLD =
−Π[(F·∇)v+(a·∇)D+(D·∇)a+(v·∇)F]
+2νΠ Σ_l[(∂_l a·∇)∂_l v+(∂_l v·∇)∂_l a].
No absolute estimation of pressure/deformation separately. These are simultaneous derivatives at the actual fixed lag, no new nonlinear evolution allowed for an arbitrary independent field.

In a causal stage ending at b, write the actual operators T±=∇H± P_B χ± Q±*Π, H±=e^(−νL(b−t±)), χ± actual fresh mask. Set T_c=(T_++T_−)/2, T_d=T_+−T_−, C±=(∂_t T±)−νT±L (mask/orientation derivatives and the actual viscous rank-commutator, as in 2816550); C_c,C_d similarly. Let f_±=T±N±, f_c=(f_++f_−)/2, f_d=f_+−f_−. Algebra without commuting a rank projection through heat gives
f_c=T_c F+T_d D/4, f_d=T_c D+T_d F.
Set J_F=F_t+νLF and J_D=D_t+νLD from above. Their true common/relative projected evolution is
(f_c)_t=T_c J_F+T_d J_D/4+C_c F+C_d D/4,
(f_d)_t=T_c J_D+T_d J_F+C_c D+C_d F.
For fixed lag selector 0≤M_τ≤1, the exact signed Gram and its derivative are
G_τ=||M_τ^(1/2)f_c||²−||M_τ^(1/2)f_d||²/4,
(d/dt)G_τ=2<M_τ f_c,(f_c)_t>−(1/2)<M_τ f_d,(f_d)_t>.
The actual signs, full pressure projection, heat, relative transport and orientation remain together. On moving lag/mask paths add all actual chain-rule terms and window jumps; no global bound of their derivative inferred. This is the same original Gram (not an independent energy budget).

## 2. Necessity of force rotation (including zero force events)

Let U=||u||², Z=||∇u||², A=||Lu||², c=Z/U, C=Lu−cu, V=||C||²=A−Z²/U≥0. U>0 on any actual complete growing nontrivial stage; if zero, energy prevents a further nonzero record. Write f=||N|| on times f>0, n=N/f, ℓ=<n,Lu>=<n,C> since <N,u>=0. Full projected tangent:
N_t=−Π[(u_t·∇)u+(u·∇)u_t], u_t=N−νLu.
Equivalently N_t+νLN=−Π[(N·∇)u+(u·∇)N]+2νΠΣ_l(∂_l u·∇)∂_l u. Therefore
n_t=(I−n⊗n)N_t/f,
or n_t=−ν(I−n⊗n)Ln+(I−n⊗n)[−Π((N·∇)u+(u·∇)N)+2νΠΣ(∂u·∇)∂u]/f.
Here ⊗ is the rank-one real L² Hilbert projection, not a local spatial tensor. Full pressure-bearing derivative retained. These directions are defined only on the open set f>0.

Differentiate the exact global neutrality <N,u>=0 in its amplitude-free form:
−<N_t,u>=||u_t||²+ν Z′/2.
Proof: 0=<N_t,u>+||N||²−ν<N,Lu>, Z′/2=<N,Lu>−νA. Thus each complete record Z(b)−Z(a)=M_j has signed physical force-turning action at least νM_j/2, plus ∫||u_t||². This endpoint statement handles all intervening falls and regenerations, no sign assumption at each time. It does not bound its high receiving restriction.

On N≠0, <n_t,u>=νℓ−f by differentiating <n,u>=0. Consequently
Z′=−2ν(A−ℓ²)−2ℓ<n_t,u>,
(log c)′=−(2ν/Z)(V−ℓ²)−(2ℓ/Z)<n_t,u>.
Since ℓ²≤V by Cauchy with the centered curvature C and n⊥u, static full force direction would force strict Z decay (for nonzero u, A−ℓ²≥Z²/U>0), even for varying amplitude. At N=0, set ℓ=0 and the angular scalar feed to zero; then Z′=−2νA and (log c)′=−2νV/Z exactly. Never divide by zero or assume the direction has a continuous extension there. The product angular feed on N≠0 can be evaluated as −ℓ(νℓ−f), bounded on any smooth finite prefix, independent of possible divergent total angular variation.

A completely regularized check: for ε>0 set f_ε=(f²+ε²)^(1/2), n_ε=N/f_ε, ℓ_ε=<n_ε,Lu>. Then n_ε,t=(I−n_ε⊗n_ε)N_t/f_ε, <n_ε,t,u>=νℓ_ε−f²/f_ε. The exact Z law becomes
Z′=−2ν(A−ℓ_ε²)−2ℓ_ε<n_ε,t,u>+2ε² ℓ_ε/f_ε.
The extra term has magnitude ≤2ε√A. On a smooth finite prefix this tends to zero integrably, and n_ε direction norm≤1. This verifies the zero-set convention without inventing a singular normalized derivative or a uniform future norm.

## 3. Mutual velocity/force rotation and rigorous stage lower cost

Let e=u/√U be the actual normalized velocity. Then e_t=(N−ν C)/√U. On N≠0, e⊥n and
e_t=[(f−νℓ)n−ν(C−ℓ n)]/√U,
||e_t||²=|<n_t,e>|²+ν²(V−ℓ²)/U.
At N=0 use angular scalar action 0 and ℓ=0; same formula with first term 0. This is an exact signed geometric response with a nonnegative remainder, not new physical viscosity.

Set K=UA/Z²≥1 and R_ang=−<n_t,u> on nonzero force, 0 at zero. On every complete first-stage [τ_j,τ_{j+1}], the exact integrated normalized law gives
∫ ℓ R_ang/Z dt = (1/2) log(2U_j/U_{j+1}) + ν∫ (V−ℓ²)/Z dt ≥ (log2)/2.
All terms on right have fixed sign. Consequently
∫_{N≠0} √(K−1)||n_t|| dt ≥ (1/2) log(2U_j/U_{j+1})
using |ℓ|√U/Z≤√(K−1). This stage lower cost includes arbitrary n zeros, reversals, fall/rebuild and U→0 (only U>0 before the endpoint). If angular variation is infinite the inequality is trivial; no assumption of its finiteness. It does not prove a global positive lower bound on |n_s−n_r|.

Existing paid clocks give ∫||u_t||²/Z²≤2∫||N||²/Z²+2ν²∫A/Z²<∞ on a hypothetical singular branch. Thus
∫ U||e_t||²/Z² ≤∫||u_t||²/Z², and Σ_j B_j<∞, B_j=∫_I R_ang²/Z² (R_ang²=U|<n_t,e>|²).
Also Σ_j D_j<∞, D_j=∫ A/Z². Hence the **same signed angular feed at the subcritical weight** is absolutely paid:
∫|ℓ R_ang|/Z² ≤(∫ℓ²/Z²)^(1/2)(∫R_ang²/Z²)^(1/2) ≤√(Σ D_j Σ B_j).
No extra debit: this is a consequence of the actual force/viscosity clock.

At the critical weight 1/Z, the necessary stage input above instead implies
H_j:=∫_I ℓ²/Z²≤D_j, C_j:=∫_I R_ang²,
H_j C_j ≥ [(1/2)log(2U_j/U_{j+1})+ν∫(V−ℓ²)/Z]² ≥(log2)²/4.
In particular C_j must grow without bound on an infinite record branch since H_j→0. Alternatively let Q_j=log(2U_j/U_{j+1})+2ν∫(V−ℓ²)/Z, L_j^ang=∫_I ℓ². Then Q_j²≤4 L_j^ang B_j and
Σ_j Q_j²/L_j^ang≤4Σ_j B_j<∞ (each L_j^ang>0 on completed stages by the inequality). This is a genuine new necessary geometric price, but neither C_j nor L_j^ang is globally paid by the original energy. It exhibits the precise missing normalization rather than inferring a contradiction from adequately small weighted clocks.

## 4. Real finite-lag force/orbit compatibility and the actual Gram square

For two actual times s,r, N±=F±D/2, u±=a±v/2, original energy neutrality at both endpoints yields
<F,a>+(1/4)<D,v>=0, <F,v>+<D,a>=0.
Since v=∫_r^s (N(t)−νLu(t))dt,
∫_r^s <F,N(t)>dt=−<D,a>+ν∫_r^s <F,Lu(t)>dt.
The actual unfiltered common force cannot sustain arbitrary coherent input without relative force change or true viscous overlap. With a fixed selfadjoint bounded receiver multiplier W commuting L, the exact weighted version is
∫_r^s <F,W N(t)>dt
= <N(s),Wu(s)>−<N(r),Wu(r)>−<D,W a>+ν∫_r^s <F,W Lu(t)>dt.
For true gradient/heat W or projected receivers, this endpoint signed transfer does NOT vanish: it is not the global kinetic neutrality. Taking a time-dependent W requires its full derivative before a telescopic integration. This is a concrete bridge to physical weighted production, not a closed critical transfer. In particular for the actual unprojected heat-gradient g(t)=∇H_t P_BN(t), y(t)=∇H_t P_Bu(t), y′=g, a fixed terminal b:
∫_r^s <(g(s)+g(r))/2,g(t)>dt
= <g(s),y(s)>−<g(r),y(r)>−<g(s)−g(r),(y(s)+y(r))/2>.
The actual fresh projected f has additional signed mask/orbit/heat commutator terms already displayed in section 1; they cannot be silently removed from this weighted endpoint relation.

For nonzero full or actually filtered forces F_s=a_s n_s, F_r=a_r n_r with their own nonnegative amplitudes and unit Hilbert directions,
||F_s−F_r||²=(a_s−a_r)²+a_s a_r||n_s−n_r||².
When an amplitude vanishes choose any direction there; product term zero and the identity still holds. In the actual Gram use F_s=M_τ^(1/2) f_s, F_r=M_τ^(1/2) f_r (each carries the correct heat, source-side Q*, and active mask). Its exact negative square in 0ad14f8 is precisely one quarter of this genuine amplitude and endpoint-angle expression. For the unfiltered angle n, differentiable when f>0, the actual filtered rate at nonzero f_s is
d(f_s/||f_s||)/ds=(I−n_f⊗n_f)[T_s(N_t+νLN)+C_sN]/||f_s||.
The time derivative of the lag mask must be included if it is not fixed. Global source direction and projected high direction need not coincide. Total rotation bounds the chord from above, not below; amplitude may become small, or rotation may be lost in filtered components or return before the second time. No inference from path arc to finite-lag separation is justified without a further coupled argument.

**Open:** Prove that the actual critical fresh intermediate Gram cannot maintain ≥κ²−o(1) on every late complete record, using the full weighted endpoint flux, pressure, relative angular and amplitude squares rather than isolated maximum bounds. The paid 1/Z² rotation action does not supply the missing critical 1/Z. Preserve all CORE coherent/local and scalar-only witnesses and NEMESIS strict spatial gate. GLOBAL REGULARITY — OPEN.
