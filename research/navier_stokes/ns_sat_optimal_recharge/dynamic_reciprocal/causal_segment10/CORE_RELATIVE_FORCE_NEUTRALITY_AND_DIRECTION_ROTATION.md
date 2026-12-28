# CORE: exact force-neutrality coherence constraint and force-direction rotation

28 Dec 2026. **PROVED actual full projected-force identities and strict necessary orientation response**, with limitations for the high receiving Gram. Same real smooth unforced NS history at fixed ν>0. No new J_E/A or 3/4 D3 debit. Global regularity remains open.

## 1. Relative force, common force, and exact finite-lag neutrality constraint

Let L=−Δ, N=−Π div(u⊗u)=Π(u×ω), u_t=N−νLu. Exact <N,u>=0. For two physical times write v=u_+−u_−, a=(u_++u_−)/2. Full common and relative force:
(N_++N_−)/2=N(a)+N(v)/4,
N_+−N_−=−Π div(a⊗v+v⊗a).
For any real Hilbert vectors f_s,f_r (including actual receiving heat filtered Q* N vectors),
<f_s,f_r>=(||f_s+f_r||²−||f_s−f_r||²)/4.
It is an exact signed split but the negative square alone does not force a cumulative deficit; the common force and relative force must be dynamically related.

For full N, energy neutrality supplies a further actual two-time identity on any interval [a,b]:
∫_a^b <N(a),N(s)>ds−ν∫_a^b<N(a),Lu(s)>ds
=<N(a),u(b)−u(a)>
=−<N(b)−N(a),u(b)>.
Thus
||N(b)−N(a)||√U(b) ≥ |∫_a^b <N(a),N(s)−νLu(s)>ds|.
No absolute values taken before combining the actual force and viscosity. Strong positive common force not compensated by viscosity requires true endpoint relative force, not an arbitrary decorrelation model. With N nonzero and differentiable, its infinitesimal form is <N_t,u>=−||N||²+ν<N,Lu>.

A heat-exact version keeps the finite time diffusive response:
H_t=exp(−νLt), N0=N(a), Δ=b−a,
D_Δ=∫[(1−exp(−νλΔ))/(νλ)]|N̂0|²dk.
The exact actual Duhamel law for u and endpoint energy neutrality give
D_Δ=−<N(b)−N0,u(b)>−<N0,(H_Δ−I)u(a)>−∫_a^b<H_(b−s)N0,N(s)−N0>ds.
All terms carry original signs. D_Δ≥0 is strictly positive for N0≠0 and Δ>0. In particular with ε_s=||N(s)−N0||,
D_Δ ≤√U(b) ε_b +√U(a)||(I−H_Δ)N0|| + ||N0||∫_a^b ε_s ds.
This is a genuine necessary decorrelation-or-heat condition for near-stationary **full** force. It does not imply a uniform fraction of relative force in a growing high-frequency band. In a short interval with weak heat and ||N0|| bounded, D_Δ~Δ||N0||² can be small relative to √U||N0||, so actual relative fraction may be small.

An exact nonzero constant full force N(t)=N0 is impossible on any nonempty open smooth NS interval at ν>0. If constant, u(a+t)=H_tu(a)+∫_0^t H_sN0 ds on that interval. Orthogonality <N0,u>=0 then says the scalar analytic function
<N0,H_tu(a)>+∫[(1−exp(−νλt))/(νλ)]|N̂0|²dk
vanishes over an open subinterval of positive t. Both terms are real analytic for t>0: the first is a heat semigroup scalar, and the derivative of the second is <N0,H_tN0>, analytic by the bounded heat multipliers away from t=0. Thus the scalar identity extends to all t>0 as an identity of the *linear* heat formula; no extension of nonlinear NS past its actual interval is asserted. As t→∞ the first term tends to zero by strong heat decay on R³ L² and the second increases monotonically to a strictly positive or infinite limit for N0≠0. Contradiction.

## 2. Stronger exact direction rotation law; fixed direction forbids enstrophy growth

On any true interval where N≠0 define n=N/||N|| (unit real L² force direction) and ℓ=<n,Lu>. Energy neutrality <n,u>=0 differentiates to
||N||=νℓ−<n_t,u>.
Since Z′=2<N,Lu>−2νA, the exact signed law is
Z′=−2ν(A−ℓ²)−2ℓ<n_t,u>.
This is the actual full nonlinear force/geometry compatibility, not a model mechanical closure. No division at N=0: there Z′=−2νA≤0, so positive growth belongs to the N≠0 components. Furthermore because <n,u>=0,
ℓ=<n,Lu−(Z/U)u>,    ℓ²≤A−Z²/U,
A−ℓ²≥Z²/U.
This retains baseline viscous contraction. In particular, if actual force direction is fixed on a nonzero-force interval, even if its magnitude varies, then n_t=0 and Z′≤−2ν Z²/U<0 for a nonzero field. Indeed N=νP_n Lu, and the dynamics is the compressed heat equation u_t=−νP_n^⊥Lu there. An actual growing-enstrophy interval cannot consist of exactly direction-fixed nonlinear forcing. This is stronger than the constant-force obstruction and does not rely on an upper bound on the magnitude of N.

On Z′>0, ℓ>0 by Z′=2||N||ℓ−2νA. Hence
−<n_t,u> = [Z′+2ν(A−ℓ²)]/(2ℓ)>0,
||n_t||√U ≥ [Z′+2ν Z²/U]/[2√(A−Z²/U)].
If A−Z²/U=0, positive growth is excluded (in R³ finite energy a nonzero eigenfunction is impossible anyway); use the undivided relation at zero. In particular on a complete first-passage doubling with M_j and record barrier A≤Abar(2M_j),
∫_(Z′>0) ||n_t|| dt ≥ M_j/[2√(U_j Abar(2M_j))].
All positive record variation is included, including arbitrarily many returns; no assertion of a finite count or of sign outside growth. This is a true physical lower price of full-force orientation change across records. But Abar∼M³ allows a lower bound merely of order M^(−1/2), summable geometrically. Even if UA≤C M² on a sector, yielding order-one accumulated angular path length, such a variation lower does not by itself imply an order-one two-time relative square: small rapid excursions and returns may have large length. No negative Gram square conclusion without actual temporal-distribution control.

The quantitative near-fixed direction form is also immediate. On an interval starting at a with N(a)≠0 and N(t)≠0, put n0=n(a). Then
∫ ||N(t)||<n0,n(t)> dt−ν∫<n0,Lu(t)>dt
=−<n(b)−n0,u(b)>.
If n(t) stays within ε of n0, <n0,n(t)>≥1−ε²/2. This yields a necessary inequality for common aligned force in terms of actual diffusion and terminal angular change. It provides no positive data-independent relative-fraction lower when the physical interval is sufficiently short relative to the force and energy scales.

## 3. Do not equate full-force neutrality with neutrality of an arbitrary receiver

For a fixed self-adjoint Fourier multiplier W commuting with L, define actual weighted transfer F_W(t)=<WN(t),u(t)>. Then the counterpart of the finite-lag identity is
∫_a^b <WN(a),N(s)−νLu(s)>ds
=F_W(b)−F_W(a)−<W(N(b)−N(a)),u(b)>.
The endpoint transfer is generally nonzero. Any effort to move the full direction-rotation obstruction into the critical receiver band must retain this actual flux and the full signed projection and activation terms. The earlier coherent donor witness and actual low–high flux witness show why an independent receiver cannot be assumed neutral.

To see the exact weighted heat relation for the real terminal Gram, choose for each s a fixed-on-the-earlier-time multiplier D_s=L exp(−2ν L(b−s)) P_B, where B is the actual stage band. Then
∫_a^s <D_s N(s),H_(s−r)N(r)>dr
=<D_s N(s),u(s)−H_(s−a)u(a)>.
This is precisely the upper-triangle terminal gradient Gram kernel prior to Q* and fresh masks, since D_s H_(s−r)=L exp(−νL(2b−s−r))P_B. Expanding the right side gives
F_(D_s)(s)−F_(D_s)(a)
+<D_s(N(a)−N(s)),u(a)>+<D_s N(s),(I−H_(s−a))u(a)>.
Here F_(D_s) uses the same fixed D_s at both displayed times; it is not neutral. Thus the weighted common force can be expressed in terms of the actual weighted transfer endpoints, the actual relative force and the actual viscous shift. This does not yet bound the sign of their sum.

For the previously used Q*=P_u^⊥P_vlow^⊥ with fixed instantaneous low Fourier projection vlow=P_Lu disjoint from B, the true identity P_B Q*N=P_BN+(F_L/U)P_Bu holds. Its corresponding mild force differs by the already paid low orbit vector; global high neutrality cannot be inferred. No extra debit is made in any of these identities.

## 4. Why these physical constraints are not yet the final weak subsequence law

The scalar synthetic coherent model from CORE_COHERENCE_SUBSEQUENCE_FINITE_CLOCK_COUNTERMODEL.md has duration Δ~M^(-3/2), formal force amplitude ||N||~M^(5/4) and U bounded away from zero. Even the simplest full-force lag estimate would demand a relative fraction proportional to Δ||N||/√U~M^(-1/4) when coherent and weak heat, which may vanish. These exponents are only a scalar scale illustration, not a claim that the model satisfies the new full vector law or NS. They make explicit why no order-one negative relative square follows from finite clocks and a local orientation requirement.

The old actual R³ same-history donor witnesses establish arbitrarily strong coherence on short smooth intervals, with nonzero full pressure interactions and no freely chosen force. The new exact full-force rotation law forbids *perfect* direction-fixed force on a growing-enstrophy interval, but provides only an integrated angular path price, not automatic decorrelation at the actual critical two-time weights. The missing step remains the cumulative high-orthogonal intermediate-lag signed coupling including actual weighted flux, heat and orientation distribution across infinitely many complete stages of one datum. No scalar compatible timeline or local coherent witness establishes a singular solution. GLOBAL REGULARITY — OPEN.
