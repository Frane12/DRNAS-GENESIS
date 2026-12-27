# Fresh regenerated donor: actual weighted adjoint gradient and record reaction

DOKAZANO exact identities, improved conditional force gate; uniform gradient bound not established. Same fixed smooth NS solution at ν>0, actual middle PS donor of 07737984ba0848abaed55184f21a11227c0a45ef. No new J_E/A,¾D3,D_m allocation. No positive lower U assumed except when explicitly discussing U*>0. Actual source f retains the original activation, pressure output, harmonic weight, and donor mask.

## 1. Exact dual gradient pairing

In previous notation f(t)=β(t) curl L^-1 B_t g_t, g_j=−H_m:∂_jR, β=w ξ U/(2ν²Z²), R=u⊗u. Actual adjoint on [a,b], b<T*,
−Φ_t−u·∇Φ−νΔΦ=f, Φ(b)=0,
J=∫_a^b〈q,Φ〉dt, q=Sω=(ω·∇)u. Because divω=0, q_i=∂_j(u_i ω_j), irrespective of passive splitting. Thus
J=−∫_a^b〈u⊗ω,∇Φ〉dt.
Exact signs and tensor indices; neither q nor Φ is assumed positive.

The known physical ledger gives the actual finite first factor
∫ ||u⊗ω||₂²/Z² dt ≤ C∫ Z·Z^{1/2}A^{1/2}/Z² dt
= C∫√Z√(A/Z²)dt ≤ C
on hypothetical finite T*, from ∫Z and ∫A/Z² (candidate Z positive floor); no higher norm. Consequently for any actual subinterval or measurable source window,
|J|≤ C [∫ Z²||∇Φ||₂²dt]^{1/2}.
This is genuinely an action of the *spatial gradient* of the reverse response, and if a tends to T*, first factor on tail tends to zero (but cannot be used to cancel an arbitrarily divergent second factor).

For unweighted f, adjoint action o(L_B²) suffices to make this contribution sublinear in L_B. A bound C(1+log^4(1+L_B)) would be more than sufficient for this unweighted individual term. If f already includes harmonic w=1/(1+L_B), the target accumulation is log(1+L_B), and the same log^4 upper alone gives a log² bound, which is not sufficient. In that case need o(log²(1+L_B)) action or an independently improved signed surplus bound, and control of the other actual master terms. These different weights must not be confused.

## 2. Exact weighted adjoint energy and terminal boundary

For W(t)>0 AC, smooth prefixes,
−(W||Φ||₂²)'/2 +νW||∇Φ||₂²+(W'/2)||Φ||₂²=W〈f,Φ〉.
Incompressible actual transport drops at the same time (not after bounding its drift). Integration from a to b yields
W(a)||Φ(a)||₂²/2 +∫[νW||∇Φ||₂²+(W'/2)||Φ||₂²]dt=∫W〈f,Φ〉dt.
If terminal value at a local window is nonzero, retain subtractive endpoint −W(b)||Φ(b)||²/2 exactly. For W=Z², W'/2=ZZ′; positive records are favorable, negative Z′ is actual adverse response. It cannot be dropped globally. Using W=M_Z², M_Z=max_{τ≤t}Z(τ), removes adverse weight drift since M_Z is AC nondecreasing. It bounds desired Z² action because Z≤M_Z, but *forcing* now carries M_Z². On off-record intervals keep genuine M_Z/Z ratio; no reset at each record. No additional physical viscous debit is assigned: all ν-gradient terms here belong to the separate mathematical adjoint.

An unweighted estimate of f in homogeneous H^-1 using the exact symmetrized symbol bound from 077...:
||f||_{Ḣ^-1}² ≤ C w²ξ² U² A/Z ∫ |B_t(p)|² |p|^-2 dp
≤ C w²ξ² U² D A/Z,
where smooth donor radius D supports B_t⊂{|p|≤C D}. Even choosing M=Z on records, forcing weighted by Z² is of order w²ξ² U² D ZA. This is not paid by the known ∫A/Z². For M_Z² the additional (M_Z/Z)² is explicit.

## 3. Preserve actual favorable record drift in force completion

Let W=M_Z² and λ=W'/2W=M_Z′/M_Z≥0. For current t define dual form
D_λ=〈f,(νL+λ)^{-1}f〉=∫ |f̂(p)|²/(ν|p|²+λ) dp.
Use homogeneous inverse at λ=0, legitimate by §2 Fourier bound and p∈R³. Completing the single exact adjoint form at each t gives
〈f,Φ〉 =
(1/2)D_λ+(1/2)(ν||∇Φ||²+λ||Φ||²)
−(1/2)|| (νL+λ)^{1/2}Φ−(νL+λ)^{-1/2}f ||².
Therefore
W(a)||Φ(a)||² +∫W(ν||∇Φ||²+λ||Φ||²)dt
+∫W|| (νL+λ)^{1/2}Φ−(νL+λ)^{-1/2}f ||²dt
=∫W D_λ dt.
All terms on left nonnegative on full history for this W. This is one exact square, not a second credit in the original PS pressure reaction. Uses actual increase of record M_Z, not assumed monotonic Z.

Fourier force symbol gives explicit bound
W D_λ ≤ C w²ξ² U² A M_Z²/Z · ∫ |B_t(p)|²/(ν|p|²+λ) dp
≤ C w²ξ² U² A M_Z²/Z · min(D/ν,D³/λ).
For λ=0 take first option; constants hide support factor only. On active true records λ=Z′/Z=2k>0, the second is a genuine improvement precisely when λ is larger than νD². Can also retain the exact Fourier integral, including actual shell thickness. Actual force phases and correlations remain in D_λ if not bounded. This is a legitimate conditional new favorable sector: any known finite upper of its displayed integrated cost yields adjoint gradient control and hence §1. It is not proven on the surviving middle donor. On true records with U*>0 and D not tending to zero, the H^-1 estimate first branch has excess factor of order D Z³ versus paid A/Z². Fast-record alternative changes this factor to D³Z³/λ; known enstrophy upper λ≤Cν^-3 Z² does not make it uniformly bounded. This diagnosis concerns the bound, not a lower bound on actual D_λ (cancellations or sparse donor may reduce it). For U→0 the U² factor is retained, no use of positive U floor, but UZ→∞ still possible and no uniform conclusion.

## 4. Actual moving fresh windows and boundary return

For testing only fresh regeneration at observation t, let α(t)≤t be actual measurable starting time; it does not restart physical u or ω. Define
Φ_f(s)=∫_{s≤t≤b} 1_{α(t)≤s} P(t,s)^* f(t)dt.
Exact Fubini gives J_f=∫〈q,Φ_f〉 for the source window [α(t),t]. The inherited contribution from [a,α(t)] is retained separately, and Φ_f+Φ_old=Φ. If one first uses a smooth time selector θ(s,t) bounded between 0 and 1, replacing indicator, then the exact PDE is
−∂s Φ_f−u·∇Φ_f−νΔΦ_f
=θ(s,s) f(s)−∫_s^b ∂s θ(s,t) P(t,s)^*f(t)dt.
This term compulsory: one cannot apply §2 solely with θ(s,s)f(s). For sharp window, the weak right side is f(s) ds−Λ(ds), where Λ is pushforward into s=α(t) of vector-valued measure P(t,α(t))^* f(t)dt (zero windows α=t cancel automatically). No monotonicity of α or finite count of overlap intervals. This formula follows by testing in s and integrating each actual backward propagator across its cut window. Λ includes atoms if many observations share one starting time. On compact smooth prefixes, define energy first for smooth selector; if passing to sharp with BV jump, the product pairing must use average of left/right Φ_f at atom, per exact difference of squared norm. Alternatively use the exact jump energy boundary explicitly. Thus moving-window adjoint is not the free adjoint with zero initial endpoint and only f forcing. In the full inverse decomposition, θ and 1−θ derivative terms cancel in PDE, but separate energies do not add without cross term.

## 5. Precise outstanding gap

No proof of uniform gradient action (log^4 or stronger for the appropriate weight) for actual surviving middle fresh forcing. A nonnegative form bound in §3 is an exact improved selector, not uniform closure. Need signed temporal/source cancellation in actual f(t), or sharper control of its projection/adjoint action than the H^-1 bound, including returned fresh-window boundary. Existing ∫Z,∫A/Z² do not directly control the excess A·U² M_Z²/Z times the donor Fourier integral. No claim that this positive majorant is necessarily realized to divergent cost; nor counterexample to fixed-data cumulative bound. Other original PS sources remain unchanged and open. GLOBAL REGULARITY — OPEN.