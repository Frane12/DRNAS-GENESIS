# Full NS time evolution versus hypothetical singular records: a causal fresh-band necessity
28 Dec 2026. **PROVED necessary condition**, not exclusion of singularity. Independent of the latest Codex off-record covariance task. Preserve every adverse witness, no added master dissipation debit.

## 1. One fluid, actual first passages

Consider one nonzero smooth unforced finite-energy solenoidal R³ NS solution, fixed ν>0. U=||u||², Z=||∇u||², A=||Lu||², L=−Δ, N=−Π div(u⊗u) = Π(u×ω). Full Leray N includes all generating triads; no donor cut. U′=−2νZ and the existing H² record barrier gives A(t)≤Abar(M(t)), e.g. Abar(M)=max(A₀,C(u₀,ν)M³), M(t)=max_{r≤t}Z(r). No new proof or expenditure of the protected 3/4 D3 or J_E/A is required. We use the barrier only as an already established endpoint spectral bound (the following unfiltered necessary estimate does not need it).

Suppose maximal smooth time T*<∞. Then H¹ continuation requires unbounded Z, so each actual first passage τ_j of M_j=2^j Z₀ exists below T*, τ_j↑T*, Z(τ_j)=M_j. On I_j=[τ_j,τ_{j+1}], Z≤2M_j and U≤U_j:=U(τ_j). No lower bound U and no monotonicity of Z between passages. All return, renewal and incomplete episodes preceding the next first passage are included.

Fix one receiving band on this entire actual stage, defined by the true endpoints/record barrier:
a_j=M_j/(4U_j)>0, b_j=4 Abar(2M_j)/M_j, B_j={a_j<λ≤b_j}, λ=|k|².
At τ_{j+1}, low enstrophy Z_{λ≤a_j}≤a_j U(τ_{j+1})≤M_j/4, high enstrophy Z_{λ>b_j}≤A(τ_{j+1})/b_j≤M_j/4. Thus Z_{B_j}(τ_{j+1})≥3M_j/2. This also guarantees the band's nonemptiness. The band is fixed within the stage and may overlap other stages in frequency; time stages are disjoint, no memory reset, and no spectral dynamics is cut from the PDE.

## 2. Actual old field, regenerated field, signed phase relation

Let Δ_j=τ_{j+1}−τ_j, and define the full mild Duhamel decomposition on the same initial datum/history:
v_old=∇P_Bj e^(−ν L Δ_j) u(τ_j),
v_new=∫_{τ_j}^{τ_{j+1}} ∇P_Bj e^(−νL(τ_{j+1}−s)) N(s) ds.
Then ∇P_Bj u(τ_{j+1})=v_old+v_new. Exact signed physical relation:
Z_Bj(τ_{j+1})=||v_old||²+2 Re<v_old,v_new>+||v_new||².
The full cross term need not be positive. The old field satisfies ||v_old||≤e^(−ν a_j Δ_j)√M_j, and hence by the reverse triangle inequality
||v_new||≥[√(3/2)−e^(−ν a_j Δ_j)]√M_j≥κ√M_j, κ=√(3/2)−1>0.
This is new gradient amplitude that the actual nonlinear time evolution must supply even in the most favorable phase overlap; diffusion can only diminish the old contribution. It does not declare any instantaneous positive production or distinguish an actual Lagrangian orientation packet as identical to a spectral projection.

Fourier Cauchy–Schwarz at each λ>0, without any restriction on donor modes, gives
λ |∫_{I_j} exp(−νλ(τ_{j+1}−s)) Nhat(k,s) ds|²
≤ (1−exp(−2νλΔ_j))/(2ν) ∫_{I_j}|Nhat(k,s)|² ds.
Integrating on B_j and relaxing the factor ≤1 yields the necessary physical force condition
∫_{I_j} ||P_Bj N||² ds ≥ 2ν κ² M_j.
No assumed future norms, no artificial viscous term, no double accounting of master dissipation. Both sides are from the same real evolution.

## 3. Critical time accumulation, and the precise mismatch with the paid energy clock

On I_j, Z≤2M_j, M≤2M_j, so with the already used monotone RECORD weight w_M=1/(1+log(M/Z₀)):
∫_{I_j} w_M ||P_Bj N||²/Z ds ≥ νκ²/[1+(j+1)log 2].
The sum over disjoint stages diverges harmonically on a hypothetical singular branch. Thus such a branch necessarily has
∫₀^{T*} w_M ||N||²/Z ds = ∞,
even when the force is restricted on each stage to the explicit growing band B_j. This is an independent absolute diagnostic of actual fresh nonlinear force, *not* the signed critical F_mid ledger and not a new proved regularity criterion for arbitrary data. The diagnostic band is not identified with the existing adaptive Λ_lo<λ≤Λ_net band without a separate proof.

Because N=Π(u×ω), ||N||²≤||u⊗ω||². The already paid gradient-donor clock ∫||u⊗ω||²/Z² ds<∞ is compatible with the new necessary condition. Indeed the necessary lower bound given by the same calculation with that old normalization is only
∫_{I_j}||P_Bj N||²/Z² ds ≥ νκ²/(2 M_j),
whose geometric-series sum is finite. We have located an exact one-power-of-Z gap between the known donor control and the necessary normalized forcing of each successive record. One cannot upgrade the former to the latter merely by citing finite energy, finite individual episodes or shorter time steps.

The corresponding sharp force-time estimate retains 1−exp(−2νλΔ_j) and the true old/new phase cross term. These quantities are concrete tests for the temporal mechanism: if they make the paired signed middle input fall below the required log record increment with a divergent aggregate deficit, the physical singular continuation is impossible. No such general signed implication has been proved here. The established signed net middle lower threshold and paired low/energy closure in commit 43458be5 are separate; the absolute norm estimate is not booked on top of them.

**Open:** Prove a true cumulative deficit for the actual surviving signed critical middle source, or independently rule out this force renewal by full nonlocal nonlinear phase/pressure/viscosity dynamics. An unbounded absolute force action by itself is not a blowup witness; a finite test or failure to construct infinitely many records is not UNSAT. GLOBAL REGULARITY — OPEN.
