# Physical cost of regeneration on the same history; scaling obstruction and exact mixed-history variance

26 Dec 2026. **DOKAZANO** identities and finite-history approximation principle. **OTVORENO** actual uniform positive variation at one fixed datum up to a potential singular time. ν>0. User W=(log Q)'/Z, Q=A/Z^(5/3), energy clock s=∫Zdt, protected W_J=W+2ν(j−c)/Z, j=J_E/A. All signs retained; no allocated physical reserve reused.

## 1. Independent exact W_J=0 boundary

At the actual rational periodic 2D3C ε=1,h=5/4, ν=7849800/1219392661, the independent exact scalar Fourier recurrence through two temporal derivatives gives:
    U,Z,A,B=(105,221,753,3317)/64, P=23/32, GA=129/32.
    W_J=0,
    (W_J)_s=699352433777487020195676160/12085342169029860464822703693>0,
    ∂ν W_J=156082260608/405469434825>0.
    W=460811777024/202922790894993>0,
    W_s=179554039942625562343331889152/3033420884426494976670498626943>0,
    Z′,A′,(AV)′,(ZΔ²)′>0, S_o=−555/1889<0,
    n=1135320430/3658177983>0,
    n−νj=92041494686/306067557911>0.
Both the direct W plus j derivative and protected n expression give exactly the same W_J_s. No projected temporal mode omitted. Reproduction script verify_WJ_boundary_exact.cjs. This is exact periodic initial data; independent CORE pressure perturbation/compact localization further establishes a true local R³ crossing with exact ν retuning. Strict signs transfer, not the periodic normalized digits.

Since ∂ν W_J>0, choose initial ν slightly below the zero-boundary ν. In a common small positive time interval, smooth dependence on ν preserves W_J_s>κ>0, all strict physical signs, and gives small W_J(0)<0. A sufficiently small fixed perturbation forces W_J>0 before the end of that interval, on the very same actual solution. This is regeneration through the protected boundary, not a mere positive initial slope or reset.

## 2. Energy is lost on each regeneration, but duration alone cannot control its amplitude

For any actual same-history interval [s_a,s_b] in energy-clock time, exact energy law gives
    E(s_a)−E(s_b)=ν(s_b−s_a).
This is the actual irreversible kinetic cost (∫νZdt) of that time window. It is not a new loss in the W equation. For the actual positive-W-regeneration mask R={W_s>0}, set
    V_+(s)=∫₀ˢ (W_σ)_+dσ, V_−(s)=∫₀ˢ (−W_σ)_+dσ.
Exact signed relation W(s)−W(0)=V_+−V_−. On each connected positive-regeneration component, the gain equals its endpoint difference, including a final incomplete component. Summing actual episodes yields the positive variation; their total kinetic cost is ν times their total clock length ≤E0. This cost cannot force a uniform gain bound by itself:

Apply exact fixed-ν NS scaling u_λ(x,t)=λ u(λx,λ²t) to any genuine finite regeneration witness. Then
    E_λ=λ⁻¹E, Z_λ=λ Z, A_λ=λ³ A,
    Q_λ=λ^(4/3)Q, s_λ=λ⁻¹ s,
    W_λ=λW, (W_λ)_{s_λ}=λ² W_s, W_{J,λ}=λ W_J.
Hence the same finite regeneration scales as V_{+,λ}=λ V_+ whereas its exact energy loss scales as λ⁻¹ times the original. The gain per energy lost grows like λ². This is a genuine NS scaling obstruction to an energy-only universal constant independent of initial scale. It does NOT disprove C(u0,ν,T): each λ uses a different initial field. A fixed fluid may not be freely rescaled between episodes.

The protected signed accounting itself is exact:
    W = W_J−K+E_c, K=2ν j/Z, E_c=2ν/U,
    W_s=(W_J)_s−K_s+4ν²/U².
Thus each positive regeneration component pays/receives the actual signed endpoint changes
    ΔW=ΔW_J−ΔK+ΔE_c.
On the positive-variation mask integrate this full signed expression before taking absolute values. K can fall or rise, so its boundary differences do not telescope separately on arbitrary fragmented masks. E_c is monotone and its total contribution is controlled only with an actual positive energy floor (or retain it analytically). A cumulative bound on the protected W_J source primitive would suffice for the energy-weighted UQ even if E degenerates; it is weaker than bounding total W positive variation. No claim these identities supply the missing source estimate.

## 3. Exact spectral-dominance variance for a finite collection of disjoint histories

For finitely many additive moment histories U_i,Z_i,A_i (e.g. the limit of separated smooth NS profiles below), put Z=Σ Z_i>0,A=Σ A_i>0, a_i=A_i′/A_i, μ_i=Z_i′/Z_i, w_i^A=A_i/A, w_i^Z=Z_i/Z. On fixed sets with nonzero component moments,
    D_Q = Σw_i^A a_i −(5/3)Σw_i^Z μ_i,
    D_Q′ = Σw_i^A a_i′ + Var_{w^A}(a_i)
            −(5/3)[Σw_i^Z μ_i′+Var_{w^Z}(μ_i)],
    W_s=[D_Q′−(Σw_i^Z μ_i)D_Q]/Z².
This follows by differentiating the actual positive weights: (w_i^A)'=w_i^A(a_i−Σw^A a), similarly Z. The variances are exact shape/weight transfer terms with opposing signs. Thus even if individual component log-rates decelerate, switches in who carries most A versus Z can give positive normalized regeneration. This is a mechanism to test, not a claim that arbitrarily large regeneration necessarily occurs. No energy injection follows from the positive variance of rates.

Finite separation realization: take any finite collection of actual smooth unforced NS solutions on a common regular interval [0,T0], with smooth Sobolev data. Translate their centers far apart. The divergence-free sum satisfies NS with residual projected cross divergence Σ_{i≠j}𝓟∇·(u_i⊗u_j). On [0,T0] this residual tends to zero in H^(k−1) as mutual translations→∞ for fixed k>5/2, by uniform compact approximation of the individual compact-in-time H^k histories and the H^k product estimate. Standard local forced-error energy estimate/continuation on the fixed regular interval gives an actual unforced solution starting from the sum arbitrarily close in H^k (and integrated H^(k+1)) to that translated sum for large finite separation. For any finitely many strict finite-time moment or jet signs, choose k and initial smooth profiles high enough on this existing regular interval; pairings across distant translations tend to zero. This uses finite regular local histories, never a uniform bound near a singular endpoint. The exact limiting additive formula can therefore guide finite genuine same-history adversarial tests. It does not construct an infinite fixed datum with unbounded gradients at t0, nor justify replacing the full interacting flow by a disconnected model. Arbitrary many true regenerations on a single CMI-admissible fixed datum remain open.

## 4. Actual target and limits

A uniform upper of V_+ indeed gives a uniform upper of W and hence Q by the finite energy clock. This is stronger than the original sufficient signed primitive; it can fail to be derivable from existing scalar bounds, even if signed cancellations were adequate. On the true growing-record support of the maximum of W, the derivative of that maximum equals W_s almost everywhere. Bounds on this more selective positive measure would suffice for W without requiring finite total positive variation elsewhere; again, no such uniform actual bound is established. The exact W_J law with B′ cancellation remains the preferred common protected account, source derivatives still require actual pressure and full phases.

**OTVORENO**: actual uniform cumulative V_+(W), or weaker protected signed primitive, independent of maximum enstrophy and number of regenerations of one fiksni fluid. Finite scaling families and finite separated-profile variance identity do not disprove it. J_E/A and ¾D3 protected.
