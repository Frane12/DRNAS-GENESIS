# Selective high-velocity annular regeneration and the exact logarithmic pressure ledger
28 Dec 2026. **PROVED** uniform fixed dissipation price supported at genuinely growing fluid speed on every actual complete enstrophy record, exact moving-threshold local balance, and two disjoint paid low pressure sectors. **OPEN:** uniform signed high-high pressure surplus after record memory. No global regularity claim. Do not spend the original 3/4 D3 or any already allocated part again.

## 1. Starting with the real annular event
Notation: U=||u||₂², Z=||∇u||₂², A=||Lu||₂², L=−Δ; M(t)=max_{r≤t} Z(r); Z₀>0; ν>0. Smooth nonzero unforced R³ NS prefix, U′=−2νZ. Previous exact annular selection (commit 2526746ae745862c85e7ddce39b85c2991a1d829) gives, on each complete first-passage stage I_j=[a,b] with M_j=Z(a), Z(b)=2M_j, a full real solenoidal annular terminal e=Q_K u(b), E=||e||₂², K≤|k|≤2K. The old heat pairing O≤θE, θ=.9, KE≥c₀>0, K≥sqrt(M_j/(16 U(a))). All constants data-only, no singularity assumed. Retain all donors in the nonlinear interaction. Write φ(t)=exp(−νL(b−t))e, B=∫_I Z dt>0, g=1−θ. By Duhamel,
gE≤∫_I <N,φ>=−∫_I∫(u·∇u)·φ .
Pressure cancels against the entire solenoidal φ, not after cutting the spatial integrand.

Select the actual velocity threshold H_j=(g/2) sqrt(2ν K²E/B). The part of the unprojected advective pairing on |u|≤H_j is bounded in absolute value by
H_j (∫_I Z)^(1/2)(∫_I||φ||²)^(1/2) ≤ H_j sqrt(BE/(2ν K²)) = gE/2.
Thus the signed contribution of the complementary |u|>H_j region, with the original negative advective sign, is at least gE/2.

Define the selective **real** viscous cost D_H=∫_I ν∫_{s>H_j/2} s(|∇u|²+|∇s|²)dxdt, s=|u|. Use the scalar Sobolev function (s−H_j/2)_+^(3/2), whose gradient square is (9/4)(s−H_j/2)_+ |∇s|². Since on s>H_j its sixth power is at least (s/2)^9, it follows that ∫_I||u 1_{s>H_j}||₉³≤C D_H/ν. Cauchy–Schwarz weighted by s on the same |u|>H_j region, then time Hölder and the exact annular Bernstein/heat factors, give
gE/2 ≤ (D_H/ν)^(1/2) (∫_I ||u 1_{s>H_j}||₉ ||φ||_(9/4)²dt)^(1/2)
≤ C ν^−1 K^−1/2 E^1/2 D_H^(2/3).
Consequently D_H≥c g^(3/2)ν^(3/2)(KE)^(3/4)≥d_H>0. This cost cannot be transferred to the low-speed complement; all estimates only charged the true local high-speed sector. No orthogonality of pointwise velocity selectors, no pressure cancellation separately on their two regions, and no loss of full Leray before the split.

Moreover B≤U₀/(2ν), KE≥c₀, K≥sqrt(M_j/(16U₀)). Thus H_j≥C_H M_j^(1/4) with a fixed positive data-only C_H (e.g. H_j≥ (gν sqrt(c₀)/sqrt(U₀)) (M_j/(16U₀))^(1/4)). Define a global monotone velocity threshold h(t)=h₀(M(t)/Z₀)^(1/4), choose h₀=C_H Z₀^(1/4)/(4·2^(1/4)). Then on I_j, h(t)≤H_j/4 because M(t)≤2M_j. In particular
∫_I D3_{s>2h(t)} dt ≥ D_H ≥ d_H .
The entire complete stages are disjoint in time. No claim that all annuli or all spatial threshold intervals may be separately charged. Choose exactly one annulus per stage using the previous proof. A fixed critical price has been extracted solely from genuinely large real speed, whose threshold grows at least as M_j^(1/4).

## 2. Full local coupled kinetic/critical law with moving speed threshold
D_t=∂t+u·∇; local velocity direction n=u/s where s>0. Full material acceleration a=−∇p+νΔu; (D_t−νΔ)s=−n·∇p−νs|∇n|². All pressure is the actual full Poisson pressure.
Let F_h(s)=(s−h)_+³/3, q_h(u)=(s−h)_+² u/s (zero on s≤h), S_h=∫F_h, J_h=∫(s−h)_+². Convex radial entropy:
(D_t−νΔ)F_h=−q_h·∇p−ν[ (s−h)_+²/s (|∇u|²−|∇s|²)+2(s−h)_+ |∇s|² ]−h′(s−h)_+².
The full transport integrates to zero because div u=0. Denote the actual displayed viscous term integrated in space by D_{3,h}, pressure P_h=−∫q_h·∇p=∫_{s>h}p(1−h²/s²)u·∇s. The threshold tangent vanishes on the interface; no lost surface term. In particular 0≤D_{3,h}≤D3, and D_{3,h}≥D3_{s>2h}/4. The cap F_0−F_h is convex because their Hessians are ordered; complementary pressure and viscosity account for the original cubic entropy once.
w(t)=1/(1+log(M/Z₀)). On any smooth prefix M is locally absolutely continuous and nondecreasing. d h=(h/4)dlog M and dw=−w² dlog M. The exact combined balance is
d(w S_h) + w D_{3,h}dt + [w² S_h+(w h/4)J_h] dlog M = w P_h dt .
Both moving terms have favorable sign, also at all record crossings in Stieltjes form. No h reset on a return or activation, w is frozen off-record, h frozen off-record. With h=0 the same formula gives the original weighted full L³ ledger.
Every complete stage therefore satisfies
∫_I w D_{3,h} ≥ d_H/[4(1+(j+1)log2)].
Even the selective viscous ledger must diverge harmonically if arbitrarily many complete stages occur. The exact pressure-minus-record-memory identity, with nonnegative endpoint and favorable rates, is the target of an upper bound, not an already proved finite budget.

## 3. Relation to previously paid kinetic price, with no double accounting
Use the actual kinetic entropy G_r(s)=(s−r)_+²/2 with pressure test v_r=(s−r)_+u/s. Its viscosity density at s>r is ν[(s−r)/s (|∇u|²−|∇s|²)+|∇s|²], hence globally bounded by νZ. Its exact moving-threshold identity and full material acceleration price for threshold r=θ M/Z₀ are already archived in HIGH-VELOCITY-EXCESS-MATERIAL-LIFECYCLE.md (5369ed4d). The amplitude-volume-duration bound for other measurable thresholds also holds, but its material force bound at θ M/Z₀ does NOT automatically extend to h~M^(1/4).
At a fixed time with actual h(t), the exact positive layer cake is
F_h(s)=2∫_h^∞ G_r(s)dr, q_h=2∫_h^∞ v_r dr, D_{3,h}=2∫_h^∞ D_{2,r} dr, P_h=2∫_h^∞ P_{2,r} dr.
Different r layers are NOT distinct physical kinetic-energy expenditures. This is an identity of the critical extra speed factor, not a way to sum the same D2 indefinitely. Its moving lower-bound term is −2h′∫ G_h=−h′J_h. Equivalently local d3,h=(s−h)d2,h+ν(s−h)_+|∇s|²; the final term is the exact radial Hessian difference. Paid unweighted kinetic action alone cannot be integrated over an unbounded interval of speed levels.
Previous barrier A≤C M_j³ on I_j and Z≤2M_j give ||u||∞≤C M_j (Agmon). Thus the actual high-velocity cost at least d_H yields a necessary kinetic cost ∫_I νZ≥d_H/(C M_j) (ordinary dissipation, factor 2 absorbed). Sum at geometric records is finite, not contradictory. The direct link to kinetic loss is therefore rigorous but too weak, unless one controls the actual amplitude-weighted distribution of that loss.

## 4. Two paid physical low-frequency pressure sectors, no D3 absorption needed
Fourier convention (2π)^(-3/2), K denotes radius not squared frequency. Actual pressure multiplier p̂(k)=−(k_i k_j/|k|²)widehat(u_i u_j) implies |p̂|≤(2π)^(-3/2)U, hence ||∇p_{≤R}||∞≤U R⁴/(8π²). Since ||q_h||₁≤U,
|P_{out-low,h}|≤U² R⁴/(8π²).
Take the instantaneous cutoff R(t)=R₀ (Z/Z₀)^(1/4)(U₀/U)^(1/2), with any fixed R₀>0. Then the absolute action is bounded by R₀⁴ U₀²/(8π² Z₀)∫Z. No U floor needed; if u=0, pressure and pairing are zero.
Separately split donors u=u_L+u_H at S(t)=S₀ (Z/Z₀)^(1/10)(U₀/U)^(1/2). They are orthogonal Fourier projections and solenoidal. All pressure with at least one low donor is p_LL+p_LH. Its actual gradient obeys
||∇(p_LL+p_LH)||₂ ≤ C (||u_L||₂+2||u_H||₂)||∇u_L||∞ ≤ C U S^(5/2).
Indeed in the pressure Poisson source div((u_L·∇)u_H)=div((u_H·∇)u_L) by solenoidality; ∇L^(-1)div is order zero L² bounded. This is an exact grouping of both mixed interactions, rather than separately bounding derivatives of high donors. ||q_h||₂≤||u||₄²≤C U^(1/4) Z^(3/4), so
|−∫ q_h·∇P_{>R}(p_LL+p_LH)|≤C U^(5/4) S^(5/2) Z^(3/4)=C_data Z.
These two terms are disjoint by first partitioning receiving pressure output ≤R and >R; only then split donors in >R. Instantaneous cutoffs are algebraic decompositions of P_h, not stored filters, hence no hidden time derivative or moving spectral boundary in this identity. All high donors to low pressure output retained; pressure projection P_{>R} is L² contractive. No newly consumed viscous term, no pressure pointwise positivity assumption.
The sole pressure term remaining in this particular ledger is
P_HH,high,h=−∫ q_h·∇P_{>R} p(u_H,u_H).
It is a high-high donor, high pressure output, active speed test, with all phase signs preserved. This is not automatically the earlier signed Gram or Hessian source; the paid sectors are verified directly against this actual test.
An immediate sufficient bound is a data-only upper bound for
∫ w P_HH,high,h dt − ∫[w² S_h+(w h/4)J_h]dlog M
on all complete prefixes. This specific residual has no proof yet; the exact equality shows where the missing support lies, and the previous pointwise upper bound/kinetic clocks cannot simply be substituted for it. No requirement of instantaneous sign, no new positive storage invented, no assumption of no intermediate troughs. GLOBAL REGULARITY — OPEN.

## 5. CORE adversarial pressure witness (actual local R³ continuum, not infinite history)
Full L³ pressure can feed while Z strictly decreases, so favorable record terms cannot be assumed active. Start on periodic variables with V=V0(z)+εv(x,y), V0=(a cos z,b sin z,0), a>b>0, v=(cos y−sin(x+y),cos x+sin(x+y),0). Divergence-free, nonvanishing for small ε. The base and mixed pressure Poisson sources vanish because both fields have zero z component and V0 varies only z; pressure is exactly ε²p_v. Expand signed pressure P=∫p u·∇|u|, using volume means, as ε³(μ_x−μ_y)/4+O(ε⁴)>0, where μ_x=mean_z(a²cos² z/|V0|), μ_y=mean_z(b²sin² z/|V0|). The offdiagonal mean vanishes; μ_x>μ_y by monotonicity in a relative to b and symmetry at a=b. The cos(x+y) coefficient of p_v is −1/2 by the exact Poisson law; its pairings with ∂x v1 and ∂y v2 are +1/4 and −1/4. The nonlinear enstrophy production −<V·∇V,LV> is identically zero: base self-transport zero, v·∇V0=0, V0·∇v Fourier output in nonzero z+xy modes disjoint from receiver V, v is 2D and enstrophy conserving.

For a real nonnegative Schwartz envelope W=|F^(-1)ϕ|², real even ϕ smooth compact Fourier support, use u_η=Π[W(ηx)V(x)]. Every nonzero Fourier packet center p has transverse V coefficient, and Leray multiplier difference Π(p+ηz)−Π(p) is O(η) in fixed z derivatives on compact packet support. Thus for fixed derivative m, finite q≥2, ||∂^m(u_η−W(ηx)V)||_q≤C η·η^(-3/q). Pressure-gradient multiplier ∇L^(-1)∂i∂j is order one, smooth on nonzero centers and O(η) on possible zero-output packets. Product errors in H¹ L² bounded by Cη·η^(-3/2), so ||∇p_η−W(ηx)²∇p_V||₂≤Cη·η^(-3/2). The map |u|u has L² error of same order by L⁴ estimates. Periodic averaging gives η³ P_η→mean(P_V)∫W⁴>0; nonlinear Z production obeys η³ T_η→mean(−V·∇V·LV)∫W³=0, while η³ A_η→mean|LV|²∫W²>0. Also D3_η≤Cν η^-3 by L³ norms. First choose fixed amplitude α large so P(αu_η)/D3(αu_η) (scales α⁴/α³) is arbitrarily large, then η sufficiently small to preserve both positive P and Z′=2α³T_η−2να²A_η<0. These are actual finite-energy smooth solenoidal Schwartz initial data; strict signs persist for their short smooth NS interval. Starting at the record, w′=0 on the immediately decreasing part. For a fixed truncation threshold small compared to amplitude the pressure sign persists by convergence to untruncated test. This refutes a data-independent universal instantaneous pressure absorption or mandatory favorable record motion. It does NOT refute a data-dependent cumulative bound for one fluid, nor claim that the chosen adaptive filters leave this witness in the high-high remainder. No NS singular trajectory constructed.

## 6. Independent checks
CORE confirmed exact local entropy, selective cost, moving threshold signs, both paid pressure partitions and localization. A distinct audit independently reconstructed weighted high-speed Cauchy, Sobolev and heat exponents, confirmed q_h derivatives and pressure-donor Poisson identities, exact layer-cake accounting, and disjoint time/pressure partitions. No reuse of 3/4 D3, no new J_E/A debit. The numerical archived field diagnostics are separate; sparse quadrature or Galerkin agreement cannot give the remaining R³ uniform estimate.
