# Full quartic receiver-kernel and complete parent-triad permutations

26 Dec 2026 21:14 FINAL QUARTIC REGENERATION OBSTRUCTION. Exact algebra on regular existing R³ prefixes; primary goal sublinear total normalized renewal compared with number of disjoint record layers. No new J_E/A, no new 3/4 D3 debit. **OPEN** that upper bound.

## 1. Complete four-mode terms

Notation F_p=û(p); c_F=(2π)^(-3/2), Π_j=I−jj^T/|j|², real F_{−p}=conj F_p, p·F_p=0. N_k=−i c_F ∫_{r+s=k}(F_r·s)Π_k F_s dr. For k=p+q parent triad define C=−i c_F(F_p·q)(conj F_k·Π_k F_q), σ=λ_k+λ_p+λ_q.

Nonlinear source Q=C′+νσ C is the sum of ALL three substitutions below. Integrals in r are with s determined by displayed constraint:
 Q_adv = −c_F² ∫_{r+s=p} (F_r·s)(Π_p F_s·q)(conj F_k·Π_k F_q) dr,
 Q_recv = +c_F² ∫_{r+s=k} (F_p·q)(conj F_r·s)(Π_k conj F_s·Π_k F_q) dr,
 Q_don = −c_F² ∫_{r+s=q} (F_p·q)(F_r·s)(conj F_k·Π_k Π_q F_s) dr.
All terms carry the true pressure projection at the child mode as well as receiver. Dot products bilinear with conjugates marked; real part taken in final transfer. Adv and donor terms satisfy r+s+q−k=0 or p+r+s−k=0. Receiver term p+q−r−s=0. By real symmetry replace conjugated modes with negative-index modes. Thus all terms live on zero-sum 4-mode tuples; repeated modes and resonant quartet permutations included, not dropped. Degenerate zero child k follows continuous multiplier product k·F convention; a single null Fourier point is irrelevant on R³, and zero output N_0=0 in periodic mean-zero setting.

One canonical zero-sum ordered tuple (a,b,c,d), a+b+c+d=0, gives parent representations:
 Adv: r=a,s=b,q=c,k=−d,p=a+b.
 Don: p=a,r=b,s=c,k=−d,q=b+c.
 Recv: p=a,q=b,r=−c,s=−d,k=a+b=−(c+d).
Integrate over a,b,c, d=−a−b−c with unit Jacobians. A weighted sum over all ordered tuples automatically contains all permutations. A permutation-symmetrized kernel is obtained by averaging the ENTIRE three-term weighted integrand over all 24 permutations of (a,b,c,d). The average equals the original integral by exact changes of variables; do not multiply by 24 again. For repeated modes this average remains correct. Each term keeps its own parent σ and receiver k. Replacing the distinct weights by one common weight before demonstrating equality is invalid.

## 2. Integrate the actual late-refill time weight exactly

For each disjoint record receiving band B_i, record endpoint b_i, heat window h_i and older actual anchor a_i<b_i−h_i as in 8242d1e / 7d41623, weight w_i(s,k)=1_{B_i}(k) exp(−2νλ_k(b_i−s)). The true new quartic contribution normalized by U_i=U(b_i) is
 G_i = ∫_{a_i}^{b_i}∫∫ K_i(r;k,p,q) Re Q(r;k,p,q) dp dk dr
 where
 K_i = 1_{B_i}(k) /U_i · ∫_{max(b_i−h_i,r)}^{b_i} e^(−νσ(s−r)−2νλ_k(b_i−s)) ds.
Set K_i=0 outside r∈[a_i,b_i]. Fubini valid on each regular compact window and finite cutoffs, then by actual smoothness. No assumed global higher norms.

Let d_i=b_i−r, l_i=max(0,b_i−h_i−r), d=σ−2λ_k=λ_p+λ_q−λ_k=−2p·q. Then
 K_i=1_B/U_i · e^(−2νλ_k d_i) · integral_{l_i}^{d_i} e^(−ν d τ)dτ.
For d≠0 the integral is [e^(−νd l_i)−e^(−νd d_i)]/(νd); for d=0 it is d_i−l_i. No singular denominator at perpendicular interacting legs. Kernel is nonnegative despite d signed; implement using continuous divided difference or integral. It is at most 1_B/(2ν λ_k U_i) (λ_k>0), and at most 1_B h_i/U_i. Both follow directly from integral of the nonnegative product of heat factors, not a series sign claim.

Receiver/donor antisym Q_{q,−p,k}=−conj Q_{kpq} gives exact joint kernel
 ∑_i G_i = ½∫∫∫ [K_sum(r;k,p,q)−K_sum(r;q,−p,k)] Re Q(r;k,p,q),
 K_sum=∑_i K_i.
Since B_i disjoint as receiver frequencies, at most one summand has each fixed receiver k. A shared triad may have two distinct receiving legs, but the difference above accounts for it only with its correct signed weight; cannot assign both to independent square budgets. Time windows may overlap. Only same exact input history F(r) is used.

For each i, K_i≤1/(2νR_i U_i)=1/(νM_i) with R_i=c_i/2, M_i=Z(b_i). At earlier r≤b_i, M(r)≤M_i gives K_i≤1/(ν M(r)); this is not the M(r)^−2 already integrable quadratic action. Since K depends on parent σ as well as receiver and record window, one cannot merge all parent representations into a common factor or discard signed cross-permutation differences.

## 3. Shared physical commutators with heat memory, all child interactions

For fixed r,s, let v=e^(−νL(s−r))u(r), b=e^(−νL(s−r))N(u(r)). Both solenoidal, b is heat-propagated **actual** nonlinearity, not N(v). The sum of the three quartic substitutions with parent heat factor is the directional derivative of the signed triad functional evaluated at v along b, with fixed receiver multiplier w_s:
 ∫∫ w_s(k)e^(−νσ(s−r)) Re Q(u(r)) = −<b,[w_s,D_v]v>−½<v,[w_s,D_b]v>.
All heat filters commute with projections and Fourier weights; differentiation with respect to the actual input direction b carries all terms before estimates. This identity includes both shared terms; for w_s=I it vanishes exactly even for b≠N(v). The expression is not an instantaneous source S_w(v)' along a fictitious NS solution. No need to expand pressure separately then subtract.

Sum over i and time windows with original K and U_i weights. These exact changes of variables are legitimate and eliminate artificial double charges from treating shared quartet legs as independent positive sources. However no monotonic sign, no automatic cancellation of differing parent σ or receiver weights, and no known sublinear upper of the exact signed weighted sum follows. In particular treating b=N(v) would introduce a false dynamics, and assuming kernel weight 1/M² instead of 1/M loses a whole record factor.

## 4. What is required for the proposed contradiction

The proven independent signed new-quartic bound for each sufficiently late disjoint receiving band at complete record levels is G_i≥3/(128K*) under hypothetical bounded K_rec≤K*. Therefore for J such complete layers, ∑_{i=i0}^J G_i≥3(J−i0+1)/(128K*). A true sublinear upper o(J) on THIS same normalized signed joint kernel would contradict. Zero limiting U is allowed by the local windows and kernel normalization; cannot replace U_i by an energy floor. A bound on unweighted ∑ G_i U_i or on some independent quartic absolute norm is not the required implication. Exact signed cumulative control of the kernel remains the analytic task. Existing finite clocks alone do not provide this bound. No claim global regularity.
