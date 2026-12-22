# DRNAS CONTINUUM CERTIFICATE01

**Exact identities, finite certified SDP-to-rational replay, and explicit unresolved continuum premise. No new DNS or solver changes.** Continues #515 (including the verified NumPy-only repair), retaining CAPTURE/B-decomposition semantics and treating arbitrary-data continuation as UNKNOWN.

## Signed energy-clock and exact phase bound

For smooth unforced finite-energy solutions on R³, use E=||u||²/2, Z=||ω||²/2, P=∫ω·Sω, D=||∇ω||², H=P−νD=Z′, dτ=Zdt, F=H/Z². Exactly (log Z)′=H/Z and E′=−2νZ. On advancing enstrophy records M=Z and d log M/dτ=F₊ a.e.; the whole signed integral should not be replaced by its positive part when stating an identity. Finite energy pays for τ only. Wherever H>0, write y=νD/P ∈[0,1] and G=P⁴/(Z²D³). Then ν³F=G y³(1−y). Zero flow and inactive/P=0 states do not require division. The exploratory Clarabel SDP minimizes γ such that γ−y³+y⁴ has a positive semidefinite Gram on [1,y,y²]. It returns ≈.105468749965; the raw minimum eigenvalue is slightly negative, so the floating array is **not** a certificate. Rationalization, exact kernel recovery, exact coefficient comparison and all rational principal minors give

    27/256−y³+y⁴=(y−3/4)²[(y+1/4)²+1/8] ≥0.

Evaluation at y=3/4 gives sharpness. Wrong cap 1/10 and a same-polynomial nonPSD Gram are rejected. This polynomial says **which phase is efficient**, not how long a flow can keep it or how big G can become. A separately proved record integral bound ∫record Gdτ would cap log(M/Z₀); no such universal estimate is supplied.

## Shell prefix, exact physical tails, and no free cancellation

Use orthogonal Fourier projections, E_>κ=||u_>κ||²/2 and Z_>κ=||ω_>κ||²/2. Define Πκ=−⟨u_>κ,(u·∇)u_≤κ⟩; the skew exchange T_jk=−T_kj follows from div u=0, so no sign is asserted for Π. E_>κ′=Πκ−2νZ_>κ. For finite shells j=l,…,m with nonlinear part T_j=Π_{j−1}−Π_j:

    ∑ w_j T_j = w_l Π_{l−1} + ∑_{j=l}^{m−1}(w_{j+1}−w_j) Π_j − w_m Π_m.

There are two boundaries in an interior window; omitting the end term fails a rational test. Layer cake gives Z=∫₀∞2κE_>κ dκ, P=∫₀∞2κΠκ dκ, νD=∫₀∞4νκ Z_>κ dκ. For fixed finite Λ, the first integral truncated at Λ is capped Z^Λ=Z_≤Λ+Λ² E_>Λ. To get sharp Z_≤Λ′ subtract Λ²E_>Λ′, not just its nonlinear portion. For a moving cutoff in the continuous spectrum, the tail derivative also acquires the moving-shell boundary term −Λ′e(Λ) wherever density/derivative exist; used cutoffs are fixed.

Normalization adds a physical correlation: ∫Πκ/Z dt=[E_>κ/Z]+∫E_>κ H/Z² dt+2ν∫Z_>κ/Z dt. Likewise ∫(Z^Λ)′/Z dt=[Z^Λ/Z]+∫Z^Λ H/Z² dt. As Λ→∞ on compact smooth intervals with positive Z this reproduces **the same log identity**, not a new brake. Do not remove the correlation or count transfers crossing many spectral thresholds as independent dissipation costs.

Cutoff convergence on smooth R³ fields: Bernstein gives |Πκ|≤C κ^(5/2) E^(3/2) at low κ by moving the derivative to the low factor. At high κ split at κ/2: both low factors cannot project to |ξ|>κ. Use Hölder 2,6,3, Sobolev and frequency support to get |Πκ|≤C[κ^−3 Z^(1/4)D^(5/4)+κ^−5/2 Z^(1/2)D]. Thus ∫Λ∞ κ|Πκ|dκ≤C[Λ^−1 Z^(1/4)D^(5/4)+Λ^−1/2 Z^(1/2)D]. The constants here do not claim uniform normalized control toward a singular endpoint. Viscous layer tail convergence uses the given smooth H² integrability on compact time intervals, not a new a priori estimate. The four CAPTURE10 sample rows are extracted from original authenticated TG96 artifact 17585649596 (member CRC and ZIP SHA checked); exact decimal bookkeeping exercises finite transfer/boundary conventions and independently checks D_tail=2νZ_tail. The samples neither bound continuum errors nor fill missing time history. The existing active B-decomposition audit is run without fresh simulation.

## Falsification controls

A periodic full-NS 2.5D initial field u=(a cos(Ky),0,b cos x+c sin(x+Ky)) has constant pressure at the instant and direct nonlinear work −abc/4 at the low w pair, +abc/4 at the high pair, no work in intermediate empty modes at that instant, and P=K²abc/4; D=[a²K⁴+b²+c²(K²+1)²]/2. Exact rational Fourier convolution examples run through K=65536. This rejects a mandatory direct adjacent-transfer premise, not the cumulative identity or R³ regularity status.

Even enforcing artificial adjacency alone in a shell ledger does not close it. Put k_n=2^n k₀, δ_n=θ k_n^−5/2, a fixed smooth flat increasing ramp s from zero to one in each scaled stage, E_n=e(1−s), E_n+1=es and e′=−2ν e k_n²(1+3s). Take T=e s′+6νe k_n²s(1−s) in the forward edge and −T in reverse. Then shell balances, H=P−νD with P=3k_n²T, Z=∑k²E_k and D=2∑k⁴E_k hold exactly; symbolic checks are performed. The physical horizon and ∑ k_n+1²δ_n are finite. For any fixed θ, k₀ sufficiently large keeps e≥e₀/2 while Z at endpoints diverges and τ stays finite. Jensen gives D≥2Z²/E; since P≤3e C_s θ^−1 k_n^(9/2)+4.5νe k_n⁴ and Z^(3/4)D^(3/4)≥2^(3/4)e^(3/2)k_n^(9/2), the cubic inequality with any prescribed positive C_S can be met by first choosing θ large then k₀ large. This is a reduced ledger, not proof of any matching PDE velocity or pressure.

GENESIS independently reconstructs the signed shell identity including its boundary; NEMESIS/NHC accepts the rational wrong-phase-cap counterexample; native CORE/NS-SAT agrees on the finite chosen phase catalogue only. The rational Gram identity itself holds for all real y, but its physical use requires the stated active relation. Remaining candidate: an independent same-flow normalized cumulative signed pressure/geometry/viscous bound or equivalent high-tail control, with actual boundary and recharge ledgers. **Continuum status UNKNOWN.**
