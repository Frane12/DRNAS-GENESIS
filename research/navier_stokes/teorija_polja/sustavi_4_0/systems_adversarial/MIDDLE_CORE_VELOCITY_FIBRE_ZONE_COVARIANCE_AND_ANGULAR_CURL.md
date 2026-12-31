# DRNAS — jedna bilanca prostornog višerazinskog odziva: cirkulacija, među-zonska i unutarnja kovarijanca
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up ONLY to [MID-VELOCITY-CURRENT](MIDDLE_CORE_VELOCITY_SPACE_CIRCULATION_ZONAL_RESIDUAL.md). We split the same remaining adjoint contraction orthogonally into three physically distinct contributors. The velocity-state circulation further reduces exactly to actual angular turning versus velocity-space curl of the response. A legal R³ countertest has ZERO global velocity-state current but nonzero full projected force work, so a velocity-only description cannot discard spatial information. All pressure, time windows and old negative D₀ retained. ¾D₃ untouched. No numerical claim.

## 1. Same actual adjoint, one force measure, genuine spatial zones
Use the original N=−u·∇u, F=ΠN, Ψ=Π(Φ_τ−Bu), and W_τ=∫〈F,Bu〉+∫〈N,Ψ〉−D_τ from MID-VELOCITY-CURRENT. At one fixed physical time v write m=||N||₁, π(dx)=|N|dx/m, a(x)=N(x)/|N(x)| on its active support. If m=0 all the following work is zero. Keep the actual material partition χ_i≥0, Σχ_i=1, with no bound on its count or derivative. Define the joint measure on physical position and label by
    dP(x,i)=χ_i(x)dπ(x).
This is just a normalized weighted integral of the same deterministic PDE field, not a stochastic fluid model. Its x-marginal is π. Let z=u(x) be the actual velocity state, η=u_*π its marginal, and use conditional expectations under P:
    a₀(z)=E_P[a|z],             ψ₀(z)=E_P[Ψ|z],
    a₁(z,i)=E_P[a|z,i],         ψ₁(z,i)=E_P[Ψ|z,i].
These exist for any measurable finite/countable labels under the usual finite-prefix L²(π) hypotheses. They include actual probabilities p_i(z)=E_π[χ_i|u=z] on the velocity fibres, not invented independent spatial states. On null fibres define values arbitrarily.

## 2. Three contributions, one exact orthogonal budget
By the nested conditional-expectation projections, all cross terms between the three orthogonal subspaces vanish:
    〈N,Ψ〉/m = C₀+C_between+C_within,                (1)
    C₀=∫ a₀(z)·ψ₀(z)dη,
    C_between=E_P[(a₁−a₀)·(ψ₁−ψ₀)],
    C_within=E_P[(a−a₁)·(Ψ−ψ₁)].
Proof: expand a=a₀+(a₁−a₀)+(a−a₁) and Ψ=ψ₀+(ψ₁−ψ₀)+(Ψ−ψ₁). The two increments have conditional mean zero at the respective lower levels. This is the exact sum of the signed work, not an absolute sum over all zone pairs. In particular same velocity magnitude/vector does NOT imply same actual acceleration direction or adjoint work.

Define
    σ₀²=∫|a₀|²dη,
    σ_b²=E_P|a₁−a₀|²,       V_b=E_P|ψ₁−ψ₀|²,
    σ_w²=E_P|a−a₁|²,        V_w=E_P|Ψ−ψ₁|².
Since |a|=1 on the force measure, exactly
    σ₀²+σ_b²+σ_w²=1.                             (2)
Consequently |C_between|≤σ_b sqrt(V_b) and |C_within|≤σ_w sqrt(V_w). These are not separate unit budgets. The between-zone term is zero if either the actual transport direction or adjoint is the same across zones at the same velocity state (in conditional mean). The within-zone term is zero if either is determined by the state and zone. No assertion those conditions hold universally. Refining labels only reallocates variance between the two terms, and does not change their combined covariance or Pythagorean total. Unlike the independently zonal potentials of MID-VELOCITY-CURRENT, this uses no derivative of χ_i: no artificial interface has been discarded, since (1) is a regrouping of one globally projected contraction. All actual pressure/zone interfaces remain in the original Ψ and F.

## 3. Exact angular source of the mean-state circulation
Take a real smooth vector function g(v,z) on velocity space, defined at least along the radial segments to all actual z. Define
    G(v,z)=∫_0^1 z·g(v,sz)ds.
Differentiating in z (physical time fixed) and integrating the derivative of s g(v,sz) gives
    g(v,z)=∇_zG(v,z)+r_g(v,z),
    r_g(v,z)=∫_0^1 s [D_zg(v,sz)−D_zg(v,sz)^T]z ds
            =∫_0^1 s [curl_z g(v,sz) × z]ds.          (3)
This is exact, with no division by z and r_g(v,0)=0. Its sign can be checked on the earlier skew witness g(z)=(-z₃,0,z₁), where G=0 and r_g=g. Because the global velocity-space measure has div_z=0, already proved in MID-VELOCITY-CURRENT, ∫a₀·∇G dη=〈N,∇G(u)〉/m=0. Thus
    C₀=∫ a₀·(ψ₀−g+r_g)dη.                         (4)
When ψ₀ itself has an admissible differentiable representative g, the first two terms cancel pointwise. More generally keep their exact fitting error. One may minimize over smooth g, with no presumption that ψ₀ has a smooth representative. Gradients as in the previous lemma are annihilated automatically.

The actual physical rotation of velocity along convection then enters explicitly:
    m∫ a₀·r_g dη
      =∫∫_0^1 s (u×N)·curl_z g(v,su) ds dx.          (5)
For u=b n, b=|u|>0, |n|=1, using N=−u·∇u,
    u×N=−b³ n×(n·∇)n.
Thus pure convective changes of the magnitude cannot produce this mean-state circulation. Direction turning along the actual streamline is necessary for it; the curl of the test with respect to velocity state supplies the other factor. At zeros u×N=0; no division in (5). This is only the raw convective pairing after the exact full-pressure split, not a claim that pressure itself cannot rotate the fluid.

In particular define the scale-free angular response bound
    c_g(v)=sup_{z≠0}|z| |curl_z g(v,z)|.
Then |r_g(v,z)|≤c_g(v) and r_g⊥z by (3). Set σ_rot²=∫ |P_{z^⊥}a₀|² dη, zero contribution at z=0. By Jensen σ_rot≤σ₀. We obtain the useful actual signed upper
    |∫ a₀·r_g dη|≤σ_rot ||r_g||_(L²η)≤σ_rot c_g.    (6)
The coefficient allows arbitrary velocity magnitudes and arbitrarily large velocity-gradient potential components, provided only this weighted curl is bounded. Hence any common mean-state response in the above class with c_g∈L²_v has finite cumulative circulation work from the same energy (5 of MID-VELOCITY-CURRENT). It is NOT necessary for g itself or the gradient potential to be uniformly bounded on the whole velocity space; suitable finite-prefix integrability suffices. This is a genuine bounded class of velocity-state tests, not a proof that the actual ψ₀ belongs to that class.

## 4. The common analytic upper, no multiplied costs
Keeping the mean error and curl term together, put
    L₀²=∫|ψ₀−g+r_g|²dη,
    D²=V_b+V_w+L₀².
The orthogonality identity (2) yields exactly one Cauchy bound:
    C₀+C_between+C_within ≤ σ₀ L₀+σ_b sqrt(V_b)+σ_w sqrt(V_w) ≤ D.
Equivalently D²=||Ψ−∇_zG(u)||_(L²π)² by Pythagoras. This exposes the three physical components of the earlier distance to a common gradient instead of multiplying its energy. If useful use the signed (4) and sharper angular estimate (6), without double charging σ₀. In particular L₀≤||ψ₀−g||_(L²η)+c_g.

Combining with the SAME heat matrix cost, exact ordinary energy and original signed D_τ:
    W_τ ≤ (M_B−m_B)E(a)+H_−(B)
             + sqrt[(E(a)²−E(τ)²)/ν] (∫_a^τ D(v)²dv)^(1/2)
             −D_τ.                                  (7)
An exact uniform count-independent bounded subclass follows if the actual tests admit a bounded-spread caloric B with uniformly finite cumulative V_b,V_w, mean fitting error squared and c_g² (more generally they need only have combined square-root o(log(2+ρ))). No separate upper needed for zone count, nor any physical marker-gradient cost for this regrouping. These are sufficient conditions on the actual one-history test, NOT independently enforceable dynamics.

## 5. CORE countertest: zero velocity-space circulation does not eliminate true spatial response
Take U=(sin y,0,sin x) as a periodic seed only, with bounded periodic vector potential A_vec chosen so curl A_vec=U. Choose fixed smooth compact cutoff η_flat equal to 1 in an open ball around the origin, and V=curl(η_flat A_vec). This is real C_c^∞ solenoidal R³, and equals U on that ball. Its raw N(V) has nonzero curl there: N(U)=(0,0,−sin y cos x), hence curl N(U) at zero is (−1,0,0). Choose two far disjoint translates of V and the spatially reversed V, with centers ±b sufficiently separated:
    u₀(x)=V(x−b)+V(−x−b).
Both terms are solenoidal (div of the reflected argument has opposite sign of div V=0); supports are disjoint, u₀ is smooth compact finite energy and even under x→−x. On the first support V(x−b), on the second V(−x−b) has the same velocities but reversed raw convective acceleration. Thus N(u₀)(−x)=−N(u₀)(x). For ANY admissible test vector g(z),
    ∫ N(u₀)(x)·g(u₀(x))dx=0,
so the entire velocity-state vector measure u₀_*(N(u₀)dx)=0, not merely its divergence. In the actual force probability this means a₀=0 η-a.e.

Nevertheless the full projected F₀=ΠN(u₀) is NONZERO: if it vanished, N(u₀) would be a gradient and its curl zero, contrary to the displayed local curl on the first support. Take the actual solenoidal test Ψ=F₀. Then
    ∫ N(u₀)·F₀ dx=||F₀||₂²>0.                       (8)
This is entirely the combined spatial covariance C_between+C_within; it cannot be captured by any function of velocity alone, even though its velocity-state current is exactly zero. The data are legal smooth finite-energy R³ input and standard local unique full NS existence applies with ν>0 and actual pressure. The statement of exact zero current here is at t=0 only; we do NOT assume this parity of velocity (without vector sign reversal) remains invariant under forward NS. The positive force work is at a genuine initial instant against the legitimate test F₀, NOT a claim Ψ=F₀ for the specific late all-history adjoint or a singular trajectory. No counterexample to global regularity. This is a rigorous structural reason that the surrounding zones cannot be discarded even if velocity-space circulation happens to vanish.

## 6. Status: the exact remaining target
DOKAZANO: (1)–(8), three-term covariance split, one actual unit direction budget, angular curl representation and exact new R³ structural countertest. The previous condition on total gradient residual is now a concrete statement about **within-zone response, between-zone differences at equal velocities, and angular curl/fitting of the shared mean response**. All three are needed. Pressure has not been changed: Π remains in Ψ, F in the paid tensor, and the original signed D_τ is retained once.

OPEN: prove the right-side actual cost in (7) is o(log(2+ρ)) or use signed cancellation between those components and the existing D_τ to contradict the necessary (3/2)log(1+ρ)−C. We have no uniform estimate on V_b,V_w or c_g for the actual adaptive middle-response test. Do not infer this from finite m², state labels alone, or the absence of velocity-space circulation. No global proof, no extra reserve, no numerical PASS. ¾D₃ netaknuto.
