# CORE: exact terminal phase selector and actual transition-time scaling obstruction

28 Dec 2026. **PROVED conditional terminal selector**, plus a real smooth R³ local family demonstrating why fresh heat-distance alone cannot impose an M^−2 time window. Same causal record analysis as 51f4e3f506ae7609c5aa961ca9adcb7c2dd34502. No physical viscosity or J_E/A is spent again; 3/4 D3 untouched. GLOBAL REGULARITY — OPEN.

## 1. Independent audit of the actual high-orthogonal gates

The root off-record return-time estimate is valid: Z′≤Kν Z³ and Z(b)=2M imply b−s≥[Z(s)^−2−(2M)^−2]/(2Kν), even with troughs or many crossings. Backward heat damping then gives the low correction estimate proportional to Λ^(5/4) M^−3/4 Z. Taking Λ≤const M^(3/5) is a genuinely paid growing low correction, with full signed transfer retained. The aged-mask upper follows by exact heat integration over νλ(b−s)≥L_j. Projection Q is an L² contraction, and its moving derivatives need not be bounded for that estimate. These steps are consistent. The fresh mask gives only b−s<L_j/(νλ); at transition λ≈M/U this may be much longer than M^−2. The ratio is of order UM L_j, not uniformly controlled by the known energy clock.

## 2. A new exact signed terminal selector from real phase geometry

All completed first passage stages and band B are exactly as in 7f2194a and 51f4e3f. Let a=τ_j,b=τ_(j+1), M=M_j, H_s=e^(−νL(b−s)). Work in the real Hilbert space of actual gradients. Put
x=∇P_Bu(b), y=∇H_a P_Bu(a), e_g=x−y=∇e,
z(s)=∇H_s P_Bu(s).
Existing endpoint estimates: ||x||²≥3M/2, ||y||²≤M, ||e_g||≥κ√M, κ=√(3/2)−1. For the actual causal adjoint Φ(s)=L H_s e/M and q=Φ−<Φ,u>u/U, the following holds for EVERY s in [a,b]:
∫_s^b <N,q> dt = <e_g,x−z(s)>/M.
Proof: <N,q>=<N,Φ> by full energy neutrality, and the forward heat Duhamel identity from time s gives P_Bu(b)−H_s P_Bu(s)=∫_s^b H_t P_BN(t) dt. No truncation of donors or pressure and no resetting the original e.

The projection of x onto e_g^perp equals that of y because their difference is e_g. Also <x,e_g>≥||x|| (||x||−||y||)>0. Thus
<e_g,x>/||e_g|| = sqrt(||x||²−||Proj_(e_g^perp)y||²) ≥ sqrt(||x||²−||y||²) ≥ sqrt(M/2).
Consequently the exact signed terminal injection has the lower bound
∫_s^b <N,q> dt ≥ (||e_g||/M)[sqrt(||x||²−||y||²)−||z(s)||].
This uses the actual old/new relative phase, not separately positive energy transfers. When the bracket is nonnegative, the universal endpoint estimates give
∫_s^b <N,q> dt ≥ κ[1/√2 − ||z(s)||/√M]
≥ κ[1/√2 − exp(−ν a_j(b−s)) sqrt(Z(s)/M)].
The last inequality uses actual minimum squared frequency a_j=M/(4U_j). The threshold 1/2 for the squared undamped start norm is optimal from these endpoint norm constraints alone (e.g. tangent configuration with y perpendicular to e_g). The actual quantities in the first lower bound may yield a larger favorable region.

In particular on any completed stage where a true time s_j satisfies b−s_j≤C_0/M² and
||∇H_sj P_Bu(s_j)||² ≤ θ M, fixed θ<1/2,
the terminal signed fraction is at least c_0=κ(1/√2−√θ)>0. A sufficient condition is a late trough Z(s_j)≤θ M. Alternatively the actual band amplitude and heat factor may give the same condition without a global trough. This condition is verifiable on a full history and permits transitions and phase cancellations earlier on the stage. It does NOT claim all completed doublings contain such a trough.

By the already proved terminal-window energy-stage inequality in 51f4e3f, with P_j=Mδ_jΘ_j and D_j=∫_I A/Z²,
M_j/P_j² ≤ C(ν,c_0,C_0)D_j
on every such stage, hence the stronger series is finite on this selector. This is a genuine dynamic sufficient sector for the unknown terminal localization; it derives the nonvanishing signed fraction from endpoint geometry and the actual late band, rather than adding that signed fraction as a hypothesis. The same derivation extends to variable window lengths and actual margin: with H_j=sqrt(||x||²−||y||²)−||z(s_j)||>0, c_j=(||e_g||/M)H_j, one has
M_j/P_j² ≤ Cν^−2 M_j E([s_j,b]) D_j/c_j^4
from the actual Cauchy bound. No claim for a selector whose coefficient becomes unbounded. Both gates use the same donor proof once.

A second, complementary exact bound uses the **actual regenerated spectrum** rather than the minimum band frequency. By self-adjointness of H_s,
<e_g,z(s)> = <∇H_s e,∇P_Bu(s)>.
Write r_j(s)=||∇H_s e||/||∇e||, and
D_phase(s)=min(||z(s)||, r_j(s) ||∇P_Bu(s)||).
The same signed lower follows with ||z(s)|| replaced by D_phase(s). In particular
∫_s^b <N,q> dt ≥ κ[1/√2−r_j(s)√(Z(s)/M)]
whenever the bracket is nonnegative, with no phase hypothesis. Thus on a complete stage at s=b−C0/M²≥a (shorter stages covered by whole-stage energy gate), r_j(s)≤r_*<1/2 ensures a uniform signed fraction κ(1/√2−√2 r_*), even if Z(s) is as large as 2M. This addresses actual extreme receiving e-spectrum using the true heat response, not an arbitrary terminal adjoint. For example, if the fraction of ∥∇e∥² carried below λ=c M² is ≤1/16 and exp(−2ν c C0)≤1/16, then the spectral formula gives r²≤1/8, hence r≤1/√8<1/2. All high-gradient mass still present near b is counted; there is no assumption of instantaneous damping or monotonic orientation. The same terminal-window proof gives finite ∑ M/P² on this additional measured sector. It does not cover regenerated e concentrated near transition λ~M/U where r may remain close to one.

## 3. Actual local transition scaling: fresh does not imply a universal M^−2 duration

Construct one real smooth finite-energy profile v0 by conjugate-symmetric Schwartz Fourier packets near the six modes of periodic
v_ref=(cos y,0,cos x+sin(x+y)).
Use compact bumps and the full local Leray projections as in 5c470b1, with sufficiently small packet radius. There the normalized signed transfer to λ=2 is +1/4 and the total transfer from λ=1 is −1/4. The enstrophy production P=<N,Lv_ref> equals +1/4; direct weighted convolution and dominated convergence with the same positive common bump factor preserve P>0 for the R³ packets, with no periodic infinite-energy substitution. Choose a fixed packet radius. Let v^ε be NS at viscosity ε≥0 from this fixed v0. On some common small smooth Euler interval [0,t0], they converge uniformly with their needed finite Sobolev norms to v^0 as ε→0 (the standard short-time smooth Euler/NS perturbation energy estimate). P0>0 implies Euler Z′(0)>0; by shrinking t0, Z′>0 and Z(t0)>Z0. Thus for a fixed sufficiently small fraction r−1>0, r=Z^0(t_r)/Z0<2, there is a strictly growing first-passage interval [0,t_r^ε] with t_r^ε→t_r>0. All data are Schwartz at the initial time, and only this common finite smooth interval is used.

For scale parameter α→∞ and fixed positive physical ν, define the actual NS solution
u^α(t)=α v^(ν/α)(α t)
from u0^α=α v0. It has ν>0 exactly by substitution into the full projected PDE, not an Euler approximation for u^α itself. Its first fractional passage is b_α=t_r^(ν/α)/α, with M_α=α² Z0, U_α(0)=α² U0, so λ~M_α/U_α is a fixed physical frequency scale. Choose a fixed compact receiving band around the original high λ=2 packet so that P_B N0≠0; for small enough r−1 the actual Duhamel amplitude ẽ_ε=P_Bv^ε(t_r^ε)−e^(−ε L t_r^ε)P_B v0 remains nonzero, bounded below in gradient norm since ẽ_ε/t_r^ε→P_B N0 as first the chosen passage tends to zero, uniformly for small ε. This band lies in the transition scale λ~M_α/U_α. At the fixed r chosen, for sufficiently large α its normalized squared fresh amplitude I_α has a positive uniform lower bound by smooth convergence.

Let the true causal e_α on [0,b_α] use actual u^α and viscosity ν, with the same B. Exactly e_α=α ẽ_(ν/α). The actual adjoint Φ_α(t)=L e^(−νL(b_α−t))e_α/M_α = α^−1 Φ̃_(ν/α)(α t), while N_α(t)=α² Ñ_(ν/α)(α t). The orbit projection and any fixed orthogonal receiver low subtraction scale in the same way (projection directions unaffected by multiplying u by α). The full signed action density is bounded by Cα uniformly over the entire interval, while its integral equals I_α≥c>0 for q=Proj_(u^perp)Φ. On every terminal interval of length ≤C_* M_α^−2, its absolute action therefore tends to zero as O(α^−3), for any fixed C_*. Meanwhile every Φ mode stays fresh: νλ(b_α−t)=O(α^−1) uniformly in B and t, hence any fixed or logarithmic positive heat-distance cutoff retains it. Viscosity is strictly positive and the causal terminal vector is regenerated by the true full NS dynamics, not chosen freely.

This rigorously disproves a data-independent inference 'fresh transition modes must supply a nonvanishing signed action in O(M^−2) time' for arbitrary actual growing local records. The family has varying initial data, U_α and higher norms grow, and r<2 is a fractional passage rather than the root's complete first doubling. It does **NOT** disprove a data-dependent theorem for infinitely many complete doublings of one fixed datum. The latter must exploit genuine global temporal coupling unavailable to the purely heat-distance argument. This limitation is essential.

## 4. Remaining complement

The aged and enlarged low correction are paid. The new exact signed selector covers stages with suitably late actual low band amplitude, including deep late troughs. On arbitrary remaining complete first passages the transition fresh kernel may occupy longer windows, and no known estimate yields a nonzero short terminal signed fraction or uniform upper ∑M/P². The new actual family shows why a data-dependent mechanism must enter; no singular trajectory, false UNSAT or global regularity claim. All budgets and full signs preserved.
