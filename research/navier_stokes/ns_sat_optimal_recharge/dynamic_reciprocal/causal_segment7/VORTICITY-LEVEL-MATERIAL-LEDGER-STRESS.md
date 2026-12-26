# Signed vorticity-level ledger and an adversarial imposed singular profile

25 December 2026. **Exact partial results, not global regularity.** Full unforced smooth 3D NS on R³, ν>0, finite initial E and Z, sufficiently regular H^m data with integrations by parts justified on compact subintervals of the maximal smooth lifetime T*. The previous MATERIAL-ENERGY-RECHARGE-LEDGER uses d=2ν|S|², ∫d=ν Z, and d=3να²+2ν|R|² for any chosen unit direction.

## 1. Signed vorticity flux through both spatial/material and intensity boundaries

Let r=|ω|, ξ=ω/r on r>0, α=ξ·Sξ. Taking the norm of the **full** vorticity equation, on r>0,

(D_t−νΔ)r = α r−ν r|∇ξ|².

The angular term is exactly nonpositive, not a separately available kinetic-energy debit. For a fixed λ>0, A_λ=∫(r−λ)_+ and, by convex approximation and coarea, for almost every λ,

A_λ(t)+ν∫_0^t ∫_{r>λ} r|∇ξ|² dx ds
+ν∫_0^t ∫_{r=λ}|∇r| dσ ds
=A_λ(0)+∫_0^t∫_{r>λ}αr dx ds.

Here the coarea term is the exact net diffusion through the intensity threshold, not a count of physical energy loss; its integral is the limit of ∫φ_λ''(r)|∇r|². For material volumes V(t), retain ν∫∂V ∂_n(r−λ)_+ on the right, with boundary flux cancellation across adjacent parcels. This follows by Reynolds' transport theorem, incompressibility and integration by parts. The signed source is retained until the exact ledger is formed. Work at λ>0 so zeros of ω cause no directional singularity. Smooth bounded convex approximations with derivative zero near r=0 justify the chain rule, and (r−λ)_+≤r²/(4λ) makes initial stock finite without assuming L¹ vorticity.

For a Lipschitz moving λ(t)>0 there is one more left-hand term ∫_0^t λ′(s)|{r>λ(s)}| ds. It is nonnegative for a nondecreasing running-record threshold; for general λ retain its sign. The identity can be taken via smooth regularization or for almost every additive offset of a moving threshold. No flux at a moving interface is discarded.

## 2. Finite, vanishing high-intensity supply and directional diffusion

Since ∫_0^{T*}∫d ≤ E0, ∫_0^{T*}∫r² ≤ E0/ν and pointwise 3να²≤d, on any space-time region Q,

∫_Q |α|r ≤ [ (∫_Q d)(ν∫_Q r²) ]^(1/2)/(√3 ν).

The two factors are local stress dissipation and local enstrophy-clock measure, not two paid kinetic-energy costs; their global totals agree and cannot be added as independent energy. Thus μ=|α|r dx dt is one finite measure, μ(total)≤E0/(√3 ν). For Q_λ={0<t<T*, r>λ}, μ(Q_λ)→0 by dominated convergence (smooth at every t<T*); the same is true of the two priced measures individually. Hence uniformly in t<T*,

A_λ(t)+ν∫_0^t∫_{r>λ}r|∇ξ|²+ν∫_0^t∫_{r=λ}|∇r| ≤ Z0/(4λ)+μ(Q_λ) →0.

This is an exact exclusion of any scenario with nonvanishing extreme **vorticity magnitude mass** or nonvanishing total magnitude-feed/diffusive threshold budget as λ→∞. In particular sup_{t<T*}∫_{r>2λ}r≤2 sup A_λ→0. It is not a bound for ∫r² or pointwise r. It holds without a fixed terminal T*, without monotone refeeding, for arbitrarily many overlapping physical processes, with no energy debit duplication.

For λ(t)=κ M(t)(1+L(t)), M=max Z, L=log(M/Z0), λ′=2κ(2+L)H 1_A a.e.; A={Z=M,H>0}. Thus the moving threshold ledger also prices the volume |{r>λ}| against the signed record growth, through the same vanishing tail magnitude supply (above its starting threshold). This is an upper, not lower, bound on high-intensity volume.

## 3. Exact coupled kinetic-energy interface

Let e=|u|²/2, J=p u−2ν S u, d=2ν|S|². For a smooth cutoff χ=χ(r−λ(t)), constant zero near r=0 and bounded between 0 and 1,

∂t(eχ)+div(u eχ+χJ) = −χd + J·∇χ + e χ′(αr+νΔr−ν r|∇ξ|²−λ′).

The complementary 1−χ ledger has exactly the opposite two interface terms, including pressure, viscosity, direction, threshold motion and stretching, and its own (1−χ)d. Their sum recovers the original global account. No independent estimate of pressure work or assumption of sign is used. Momentum and pressure are still determined by the same u. The interface terms need not separately be negative and are not new dissipation.

## 4. Alternative closed spatial production sector

Split the actual P=∫α r² into r≤λ(t) and r>λ(t), spatial masks complementary, with no approximation. On record A, Cauchy–Schwarz and 3να²≤d imply

|P_low|² ≤ (Z/3)∫_{r≤λ}r⁴ ≤ λ² Z²/3.

With λ=κ M(1+L) as above, ∫_A P_low²/M³ ≤ κ² E0(1+L(T))²/(3ν) for every terminal T<T*. Thus |∫_A H P_low/M³|≤ε J_r+C_ε(1+L²) by Young. In fact the normalized right-hand integral tends to zero as L(T)→∞, by domination with finite ∫Z. The low-vorticity-amplitude sector has a closed bound via this alternative spatial ledger. The remaining high-intensity source may still diverge in its enstrophy-weighted action, because one extra power of r separates it from the finite μ. This is **not** to be added to previously classified overlapping spectral sectors; use it as an alternative exact split or audit an actual nonoverlapping joint mask. There is no proof that every singular scenario must violate the local concentration ledger.

## 5. Adversarial mathematical profile: global scalar accounts exact, full NS excludes it

Requested explicit attempt to impose singularity under the global account. Let V be the previously proved Schwartz, real solenoidal R³ Fourier packet seed with positive P(V)>0 from STRONG-TRIAD-CONTINUUM-STRESS.md (commit 76f507dcabdf92514bbe4823830ee21ab528e3b2). Its packet centers are ±a=(±1,0,0), ±b=(0,±2,0), ±c with c=(−1,−2,0); coefficients at a,b,c respectively e3,e1,i e3 and conjugates at negatives. Each smooth compact Fourier packet has nonnegative common bump and exact Leray projection. The positive triad coefficient sum is 4, with conjugate 4, hence P(V)>0 for small fixed packet width.

Define E_V=||V||²/2, Z_V=||curl V||², A_V=||ΔV||², P_V>0. Fix any ν>0. Let

b=(E_V/(2ν Z_V))^(1/2)>0,
a=(ν b A_V + b^(-1) Z_V/4)/P_V>0,
U(y)=a V(b y).

The exact scalings E_U=a²b^(-3)E_V, Z_U=a²b^(-1)Z_V, D_U=νa²b A_V, P_U=a³P_V give

E_U/2=ν Z_U,   P_U−D_U=Z_U/4.

Now prescribe (NOT solve) u(t,x)=τ^(-1/2) U(x/√τ), τ=T−t>0. The profile is smooth, spatially 3D, real and divergence-free for every t<T. It has E(t)=E_U√τ, Z(t)=Z_U/√τ, P(t)=P_U τ^(-3/2), D(t)=D_U τ^(-3/2). Both **global scalar accounts are exactly obeyed**: E′=−νZ and Z′/2=P−D. The integrated physical strain debit ∫_0^T∫d=E(0) also obeys the global cost and its kinematic directional/material-map estimates. Z diverges at T, ∫Z is finite, and J_r=(τ^(-1/2)−T^(-1/2))/(8Z_U) diverges faster than log². For any prescribed E0 choose T=(E0/E_U)². This is a counterexample to sufficiency of the global scalar accounts **not a dynamically admissible NS solution**.

The actual projected momentum residual is τ^(-3/2) R_U(y), where

R_U=(U+y·∇U)/2+Leray(U·∇U)−νΔU.

Both exact scalar balances make its projections against U and −ΔU zero: integration by parts gives <U,R_U>=−E_U/2+ν Z_U=0 and <−ΔU,R_U>=Z_U/4−P_U+D_U=0. Thus a nonzero force can be invisible in both global scalar accounts.

**Exact full-equation exclusion of this profile.** Linear terms in R_U preserve the compact Fourier packet support (multiplication by y and differentiation become frequency derivatives). In seed frequency q=a−b=(1,−2,0), outside the six original packets, only the ordered pairs (a,−b) and (−b,a) contribute in its small neighborhood. Their unprojected central coefficients, without the common i factor, are (e3·(−b))e1=0 and (e1·a)e3=e3. Since q·e3=0, Leray leaves e3 unchanged. For sufficiently narrow packets this output is nonzero: after scaling by the packet convolution volume, the leading coefficient is i e3 times a positive bump convolution integral; other pairs have disjoint support and there is no linear contribution. Dilation moves q to bq and amplitude multiplies by a²b, never killing it. Hence R_U≠0; its solenoidal off-support output would require an imposed forcing to hold the proposed profile. It is an exact **exclusion of a specific synchronized-looking singular profile**, not a proof of absence of profiles with evolving, unbounded support. The local stress-energy ledger of an actual NS solution also cannot be assumed for this forced profile: momentum residual may do local work despite its two zero global projections. The local vorticity threshold ledger likewise must come from the full unforced equation, not just the two scalar projections.

This explicitly demonstrates why all actual modes, pressure projection and time evolution matter. No counterexample to smooth NS existence is claimed. Global regularity remains open; remaining task is proving uniform cumulative active production for the true full evolution, not excluding only this artificial profile.
