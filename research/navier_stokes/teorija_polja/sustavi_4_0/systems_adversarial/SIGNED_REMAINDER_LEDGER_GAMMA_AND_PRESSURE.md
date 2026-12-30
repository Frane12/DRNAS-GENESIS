# DRNAS — subtract the paid sectors, retain the actual signed remainder
30 December 2026. **Exact decompositions and conditional localization; GLOBAL REGULARITY OPEN.** Follow-up to 49c506dc (Γ/material pressure unified terminal branches). No new reserve, no use of protected 3/4 D3. The global tangent clock, fixed heat flux and true material pressure balance are complementary tests of one fluid: do not add their prices as if they were independent energy losses.

## 1. Γ: exact subtraction, including all losses and all returns
Use the supplied Γ file's notation (viscosity ν>0), r=u_t+c·∇u, D=||r||², e=r/√D, μ=<Ae,e>, Γ=μ+3νZ/U, I(t)=∫_a^t Γ, R=(A−μ)e, b=B^c e, P translation projector. Let R0=(I−P)R, b0=(I−P)b, R1=PR, b1=Pb. Then
Ξ=−μ'=2||R0||²−2<R0,b0>−2||R1||²−2<R1,b1>
 =2||R0−b0/2||²−||b0||²/2−2||R1+b1/2||²+||b1||²/2.
No positive square or cancellation is discarded. The exact full signed integral is
−I(t)=−(t−a)μ(a)+∫_a^t(t−s)Ξ(s)ds−(3/2)log[U(a)/U(t)].
The last term comes from ordinary kinetic energy. The moving projector and transport/rotation cross terms are not assumed finite individually. The expression remains valid on all negative and positive returns without restarting the actual history.

To isolate a genuinely unpaid remainder, use X=U^(3/2)√D/ν^5, Y=(log X)_+, a nondecreasing Osgood weight φ≥1 with ∫^∞dy/φ(y)=∞, F(y)=∫_0^y 1/φ(z) dz. The supplied note's p≤Y on Γ<0, and G=min{D_kut,Z L_e/(4ν),K_ε Z h χ/ν} bounds (−Γ)_+. Use different symbols φ and Φ (heat weight) below. For a fixed λ>0 define
A_λ={X>1, Γ<0, G>λ Z φ(p)}.
The EXACT partition is
F(Y(t))−F(Y(a))=A_paid(t)+R_Γ(t),
A_paid=∫_{a≤s≤t, X>1, Γ<0, s∉A_λ} (−Γ)/φ(Y) ds,
R_Γ=∫_{[a,t]∩A_λ} (−Γ)/φ(Y) ds −∫_{a≤s≤t,X>1,Γ>0} Γ/φ(Y) ds.
Because p≤Y where Y grows, A_paid≤λ∫Z≤λU(a)/(2ν). On A_λ, every one of the three upper bounds exceeds λ Z φ(p), while the exact Γ need not saturate them. All actual positive Γ returns are retained as a subtraction in R_Γ. No payment is counted twice. A uniform upper bound for R_Γ is therefore sufficient for bounded Y and continuation by the critical velocity bound. For φ=1, the unbounded-J branch from 49c506dc necessarily has limsup(R_Γ−3H/4)=+∞ (H=log((T−a)/(T−t))); a finite upper bound on this excess excludes that branch. Use the actual signed remainder rather than the often much larger ∫G.

Independent numerical algebra on the supplied odd full periodic initial field, ν=.001: sparse untruncated Fourier contractions give P=0 by parity. Resolving b into transport −Π(u·∇e) and rotation −ΠΩe:
| term in Ξ at t=0 | value |
|---|---:|
| 2||R||² | +0.571654423040540 |
| −2<R,b_transport> | −0.252194651967680 |
| −2<R,b_rotation> | −0.561621773759501 |
| projection terms | exactly 0 by parity |
| total Ξ | −0.242162002686642 |
| 3ν(Z/U)' | +0.000074393922799 |
| Γ' = −Ξ+3ν(Z/U)' | +0.242236396609441 |

Independent direct time derivative of −μ yields −0.242162002686641; defect 1.17e−15. This shows why even the large positive shape term is not the actual Γ action. In the supplied 80³ finite history, t=2.7 the rounded moments give −I=+0.01446+3.09728−2.92652−0.01490=0.17032 (the note reports 0.17032255). This arithmetic uses the supplied trace, not independently rerunning it. Its later spatial and timing FAILs remain FAIL.

## 2. All histories: exact fixed-heat pressure/transport remainder
Hereafter ν=1. Fix x_*, T, r=|x−x_*|, τ=T−t, Φ=erf(r/(2√τ))/r, and canonical full pressure. Set e_u=|u|²/2. For the fixed heat weight let
EΦ(b)−EΦ(a)+DΦ(a,b)=F_full(b)=∫_a^b∫Φ_r u_r(e_u+p−spherical mean).
DΦ=∫_a^b∫Φ|∇u|². Use the paid exterior/remote split of 61437ecb: r≥R(t) receiver, r<R with pressure sources outside 2R, and the remaining core with p_near=R_iR_j(1_{B_2R}u_i u_j). Choosing R(t)=R0(1+Z/Z_ref)^(-1/8), or R~τ^α with α<1/8, gives
F_full=F_out+F_far+F_core, |F_out|+|F_far|≤C_data
uniformly up to T by ordinary energy. This is a split of an integral, not a differentiation of a moving storage.

In the core set h=e_u+p_near−overline(e_u+p_near) on each sphere, m(r)=spherical mean of the Cartesian velocity. Let
F_dip'(t)=∫_{r<R}Φ_r h n·m(r), n=(x−x_*)/r,
a_v=(√Φ/r)(u−m(r)), b_h=(rΦ_r/√Φ)h n,
F_def'(t)=∫ a_v·b_h.
(The prime here indicates a time integrand.) Spherical Poincare yields the NONNEGATIVE exact losses
G_sph(t)=½D_tan(t)−||a_v||²≥0, D_tan=∫_{r<R}Φ|∇_tan u|²,
G_align(t)=||a_v−b_h/2||²≥0; A(t)=||b_h||².
Thus F_def'=½D_tan + A/4−G_sph−G_align exactly, not just an upper bound. The actual residual after subtracting the part simultaneously absorbed by the weighted viscous gradient is
**R_heat(b)=∫_a^b [F_dip'+A/4−G_sph−G_align] = F_core−½∫D_tan.**
The full balance becomes
EΦ(b)+(DΦ−½∫D_tan)=EΦ(a)+F_out+F_far+R_heat.
The difference on the left is ≥DΦ/2; the losses in R_heat were not used elsewhere. Any genuine singular point necessarily has R_heat→+∞, since CKN forces DΦ→∞. A bounded upper subsequence excludes that point. This residual retains the dipole (bulk Cartesian spherical mean couples only to degree 1 of h), actual angular variance, and its two genuine geometric/alignment losses. Neither term in the bracket is a new energy price.

## 3. Exact relation between the fixed and material ledgers
At each terminal b let ψ_b be the actual adjoint transport-diffusion evolution of Φ(b), let w_b be its finite-mass version with fixed terminal L as in cc424d41, and B_b(t)=|∫w_bu|²/(2∫w_b). Write P_ψ=−∫ψ_b u·∇p, P_tail=−∫(ψ_b−w_b)u·∇p. 
Q_b=−∫w_b(u−c_b)·∇p=P_ψ−P_tail−[B_b(b)−B_b(a)] with c_b(t)=∫w_bu/∫w_b, not the global translational minimizer c(t).
Subtract the two exact full energy balances:
Q_b=F_core+(D_ψ−DΦ)+F_out+F_far+EΦ(a)−Eψ(a)−P_tail−[B_b(b)−B_b(a)].
All terms on the last line after D_ψ−DΦ have a bounded signed absolute value for fixed L and the §2 cutoff, even though neither absolute pressure integral has been paid. Equivalently
Q_b = R_heat + ½∫D_tan + (D_ψ−DΦ) + O_data(1).
The signed weight-distortion term D_ψ−DΦ is not known to be bounded in general. This is exactly why the fixed and material prices cannot simply be added or subtracted as independent balances. The next section removes the exterior received pressure in the bounded-J branch DIRECTLY, avoiding estimation of that difference.

## 4. NEW: all exterior material pressure paid up to a logarithmically enlarged parabolic core
Assume the bounded global enstrophy branch J=sup√τ Z<∞ from 49c506dc. Then global speed ||u(t)||∞≤M/√τ and the actual material weight has the stronger TWO-SIDED comparison ψ_b(t,x)≈(r+√τ)^(-1), constants independent of b, t sufficiently late. Lower comparison was proved in 61437ecb. We now prove upper comparison:
- For r≤C_M√τ the Nash estimate gives ψ_b≤C/√τ.
- For r≥C_M√τ, actual drift displacement during [t,b] is ≤2M√τ≤r/4 by choosing C_M large. On |X_b−x_*|≥r/2, Φ(b,X_b)≤2/r. The complementary event implies |B_b−B_t|≥r/(4√2) so has probability ≤C exp(−c r²/(b−t)). By the drift-independent incompressible Nash L¹→L∞ estimate, E[Φ(b,X_b)²]≤C/(b−t): split its squared terminal datum, bounded by |z−x_*|^(-2), at radius √(b−t). The inside L¹ norm ≤C√(b−t), outside supremum ≤1/(b−t). Cauchy–Schwarz bounds the complementary contribution by C(b−t)^(-1/2) exp(−c' r²/(b−t))≤C/r. At b=t use the terminal weight itself. This gives the global upper comparison without assuming trajectories remain confined pointwise. In particular w_b≤ψ_b≤C/(r+√τ).

The same proof can use constants enlarged over the early compact interval. Fix L>0 so the finite-mass detector has m_b≈L² for all b sufficiently late. The global mean |c_b|≤C_L √U(a) follows from the endpoint L² weight bound at every time. Choose
**R(t)=√τ (1+H(t))^β, β>2**, H=log((T−a)/τ).
This R→0 and is only logarithmically larger than √τ. Split the exact CENTERED pressure Q_b on the SAME material adjoint:
Q_out=−∫_a^b∫_{r≥R}w_b(u−c_b)·∇p,
Q_far=−∫_a^b∫_{r<R}w_b(u−c_b)·∇p_far, p_far=R_iR_j(1_{r>2R}u_i u_j),
Q_inner=−∫_a^b∫_{r<R}w_b(u−c_b)·∇p_near.
Each is a signed integral of the same field and the SAME detector; they partition receiver and source, not a sum of independent pressures with different NS fields.

For the nonmean exterior term use ||∇p||_{3/2}≤C||u·∇u||_{3/2}≤CZ (Helmholtz complement on L^(3/2)). Also ||w_b||_{L6(r≥R)}≤C R^(-1/2) by pointwise comparison and ||u||₆≤C√Z. Thus |Q_out,nonmean integrand|≤C Z^(3/2)/√R.
The remote derivative satisfies |∇p_far|≤C Z/R² inside B_R: its kernel is of order |x−y|^(-4) off support, L^(3/2) norm over exterior ≤C/R², and ||u⊗u||₃≤CZ. Moreover ||w_b||_{L^(6/5)(B_R)}≤C R^(3/2), so |Q_far,nonmean integrand|≤C Z^(3/2)/√R as well.
Integrability is now explicit, not conjectural:
∫_a^T Z^(3/2)/√R dt ≤ J^(3/2)∫_a^T [τ(1+H)^(β/2)]^(-1)dt = J^(3/2)/(β/2−1).

The mean pieces are accounted for too. Outside B_R use
||w_b||_{L3(r≥R)}³≤C[1+log_+(r0/R)+m_b/r0²]
for any fixed r0>0 (integrate 1/r³ to r0; beyond use finite mass and w_b≤C/r0). Hence their contribution is bounded by C_L∫Z(1+H)^(1/3)dt<∞ by J. Inside B_R, ∫w_b≤C R²; the mean times remote gradient ≤C|c_b|Z, also finite. These estimates are uniform in b and use the bounded-J assumption explicitly. They are NOT asserted in the unbounded-J branch.

**Exact remaining material sector:** Q_b=Q_inner+O_data,J,L(1). Since 49c506dc proved cH−C≤Q_b≤C'(1+H) at every genuine singular point in this branch, it follows
**cH−C ≤ Q_inner ≤ C'(1+H)**.
Thus every exterior receiving location and every remote pressure source is removed, even with relative acceleration centered, at radius √τ times a logarithmic enlargement. Only the signed pressure work from sources in B_2R received in B_R remains. This is a localized two-scale same-history restriction and an upper bound target: liminf Q_inner/H≤0 would exclude the bounded-J singular branch. It does NOT prove that bound.
If one further subtracts the mean c_R of u over w_b in B_R, the exact inner term splits into the within-core covariance and the exchange
−(∫_{B_R}w_b)(c_R−c_b)·(weighted mean_{B_R} ∇p_near).
This exchange MUST remain. In particular a shrinking core's own mean changes through the boundary: the weight cut derivative and diffusion/transport commutators appear in the moving storage. No automatic payment of that term or arbitrary identification of c_R with the global translation is made.

## 5. Same Γ initial field: full pressure regression
On the same supplied odd periodic initial field used in §1 (ν=.001), independently reconstruct the entire pressure gradient from the unprojected quadratic Fourier convolution, namely ghat_k= i k(k·N0_k)/|k|² with N0 coefficients as in §1's convolution convention. Then u_t=−νLu+N0−∇p. Use positive periodic terminal detector exp[1.3 Σ_i cos(x_i−x_i*)], at this slice w_t=−u·∇w−νΔw. Direct 32³ periodic quadrature differentiates weighted energy and weighted momentum, and subtracts B'. Table uses normalized volume:
| center | raw pressure rate | bulk (B') | centered q | νD_w | W' |
|---|---:|---:|---:|---:|---:|
| (0,0,0) | −.002747140166 | 0 by parity | −.002747140166 | .008847361975 | −.011594502141 |
| (π/4,π/2,π/2) | +.000631602050 | +.000088015528 | +.000543586522 | .006507719924 | −.005964133402 |
| (π/2,π/4,−π/2) | +.000181010328 | +.000015697794 | +.000165312534 | .006456380967 | −.006291068433 |
Max centered equation residual 2.85e−14, momentum residual 1.13e−14. These are quadratures at the initial slice of the exact full operator, not a new continuum simulation. On one field with Γ(0)<0 the local pressure can have either sign, even while all three weighted relative energies decrease. No sign-coincidence hypothesis is justified. The numerical test uses periodic geometry, so the R³ localized kernel estimates are not tested by this table.

## 6. Final status: what exactly remains after subtraction
- Unbounded J: the signed R_Γ from §1, on times where all three known estimates fail, minus ALL actual recovery. Need to bound its excess over (3/4)H. Ordinary U has already paid the complement. The unconditional heat residual R_heat of §2 is an alternative full local route; do not assume the material J estimates here.
- Bounded J: after subtracting bulk endpoint, exterior receiving work and remote pressure donors, the exact inner Q_inner of §4 must still deliver positive logarithmic work. Need its strict sublogarithmic subsequential upper bound at every fixed possible singular point. Co-location with the moving Γ compression region is not yet proved. A proof of one complete universal route suffices; no need to close all independent diagnostic estimates.
This is subtraction of accounted sectors; no use of the protected reserve, no artificial sign flip, no division by actual zeros. Retain all unfinished temporal episodes and all pressure source/receiver signs.
