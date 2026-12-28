# Independent critical low-viscosity/energy-normalization closure and record deficit
28 Dec 2026. **PROVED** (signed joint low sector, not full critical middle closure). No new dissipation budget, no repeated J_E/A, protected 3/4 D3 untouched. Independent derivation from the already archived definitions, not a verification of the unpublished Codex manuscript whose files were not accessible in this thread.

## 1. Setting and missing distinction

On a smooth nonzero finite-energy R³ NS prefix with fixed positive ν, use U=||u||², Z=||∇u||², A=||Lu||², c=Z/U, m=A/Z, Q=A/Z^(5/3), λ=|k|², d(λ)=λ²/A−5λ/(3Z), N=−Π div(u⊗u). Let Ψ=log_+(UQ/Z₀^(1/3)), Ω={Ψ>0}, J=log(1+Ψ), w=1/(1+Ψ). All integrals of rates below are in physical time dt; if an energy clock is used its Jacobian must be included. The exact already-paid net ledger is
F=(log UQ)'=R−2νj=2∫d(Re(Nhat·conj uhat)−νλ|uhat|²)dk−2νc.
Do not subtract j once more.

Use the actual receiving cutoff Λ=Λ_lo from CORE_RAW_RECORD_PROJECTED_MOMENTUM_GEOMETRY_AND_LOW_RECEIVER_GATE.md: Λ≤10m/3 and UΛ^(7/4)√Z_Λ ≤ Z₀ Z²/w. Z_Λ=∫_{λ≤Λ}λ|uhat|², hence Z_Λ≤min(Z,ΛU). The previously proved low nonlinear bound remains in force. Define the actual signed low viscosity V_low=−2ν∫_{λ≤Λ} λ d(λ)|uhat|². No stock or moving mask is differentiated in this instantaneous partition.

The separately stated absolute estimate for V_low in the Codex summary cannot be verified solely from these inequalities: at x=Λ/c=1/16, z=Z_Λ/Z=x (a limiting scalar moment configuration), xz=1/256 but x^(7/4)√z=1/512. This does not refute an integral estimate derived by additional arguments, nor is it an NS blowup witness. It prevents pretending the unweighted pointwise factor estimate follows for every cutoff. The following joint upper estimate is valid on the original gate without shrinking it.

## 2. Exact joint estimate, including U→0

Since Λ≤10m/3, |d(λ)|≤5λ/(3Z) on the low band. In particular
V_low ≤ (10ν/3)Λ Z_Λ/Z.
Put x=Λ/c≥0, z=Z_Λ/Z∈[0,min(1,x)], a₀=Z₀ U/(UZ)^(1/4). The actual gate becomes
w x^(7/4)√z ≤ a₀.
For x≥1, xz≤x^(7/4)√z because z≤1. For 0<x≤1 set y=√z∈[0,√x]. The convex function xy²−x^(7/4)y attains its maximum at an endpoint, so
xz−x^(7/4)√z ≤ max(0,x²−x^(9/4)).
With r=x^(1/4), 0≤r≤1, r⁸(1−r)≤(1−r⁹)/9≤1/9, by the sum of nine powers r^i≥9r⁸. Also x=0 is trivial. Consequently, everywhere xz≤x^(7/4)√z+1/9. Inserting in the signed physical rate *before* estimating:
w(V_low−2νc)
≤ (10ν/3)c w x^(7/4)√z + νcw(10/27−2)
≤ (10ν/3)c a₀
= (10ν/3)Z₀ Z/(UZ)^(1/4).
The same last nonnegative bound controls the positive part of this joint weighted rate. The energy normalization is used here exactly once, not elsewhere in this net ledger.

Small product basin: choose b_*>0 so that |P|≤C(UZ)^(1/4) A≤ν A/2 whenever UZ≤b_*. Then Z′≤−νA and U′≤0, so entry into this basin preserves it and gives H¹ continuation. Thus along a hypothetical finite-time singular branch UZ>b_* throughout. This is a lower bound for the product, **not** a positive lower bound for U. On that branch or on any prefix before entry,
∫₀ᵗ 1_Ω [w(V_low−2νc)]_+ dt ≤ (5Z₀U₀)/(3 b_*^(1/4)).
We used only U′=−2νZ and the actual joint ledger. No absolute upper integral of V_low is asserted by this calculation. The conclusion works under U→0 as well as U→U_*>0, with no division by a vanishing spectral share.

## 3. Remaining signed obligation and all first-passage stages

In the net ledger partition of HIGH_RECEIVER_CRITICAL_JOINT_VISCOSITY_EXTREME_TAIL.md, set L=R_N,low+V_low−2νc, M_mid=F_{Λ_lo<λ≤Λ_net}, H_hi=F_{λ>Λ_net}. Thus F=L+M_mid+H_hi, with all true donors and Leray projection. The already-paid low nonlinear and extreme high joint square pointwise upper estimates and section 2 imply a nonnegative integrable majorant e(t), depending only on the already established integrable clocks, for 1_Ω w(L+H_hi). In particular C_paid=∫₀ᵀe<∞ on a hypothetical singular branch. All three are disjoint receiving components; no extra j term or viscosity charge.

Absolute continuity of the positive log storage gives J(t)−J(0)=∫₀ᵗ1_Ω w F dt. As UA≥Z², UQ≥Z^(1/3); a hypothetical finite maximal smooth time needs unbounded J by H¹ continuation. Thus the remaining *actual middle joint* source necessarily obeys
I_mid(t)=∫₀ᵗ1_Ω w M_mid dt ≥ J(t)−J(0)−C_paid.
If one can prove independently I_mid(t)≤J(t)−Φ(J(t))+C_T with Φ(s)→∞, the two inequalities force Φ(J(t))≤C_T+J(0)+C_paid, hence bounded J, bounded Z and continuation. Merely deriving the lower bound above or rewriting the same identity does not prove that sufficient upper bound.

For arbitrarily large integer j on a hypothetical singular branch, choose first passages τ_j of 1+Ψ=2^j beyond the initial level. They are ordered, not a monotone-fluid assumption. Every complete stage [τ_j,τ_{j+1}] includes all excursions, inactive times, partial cycles and reentries. Define e_j=∫_{τ_j}^{τ_{j+1}} e dt. Then ∑_j e_j≤C_paid and
∫_{τ_j}^{τ_{j+1}}1_Ω w M_mid dt ≥ log 2−e_j.
The singular middle must sustain asymptotically at least log 2 signed critical input on **each** entire first-passage stage, up to summable positive errors; an isolated adverse instantaneous configuration cannot demonstrate this. A divergent sum of genuine stage deficits would contradict the inequality. The final incomplete stage remains covered by the same primitive identity. This is a necessary condition, not a proof of its dynamical impossibility.

The Codex manuscript's reported inequality (15), K(t_j)−E(t_j)≤D(t_j)−Φ(D(t_j))+C_T, requires its precise K,E,D definitions and proof of comparison with the actual I_mid, J, including all moving Duhamel window and signed endpoint terms. The available summary and four exact finite tests do not suffice to verify that comparison. Local commit c0492d74e9776b90c026123b3cf12a80fd599324 was not present on GitHub at review time. Do not mark the entire Codex theorem audited yet.

**Remaining obligation:** Independently prove the middle signed upper/deficit on the growing actual receiver band, including off-record covariance, wide/cross-edge full triads, moving cutoffs, regenerated force/pressure and actual signed viscosity. No assumption of monotonicity or recurrence count, no global regularity claim. This joint low closure leaves the existing high net accounting unchanged. GLOBAL REGULARITY — OPEN.
