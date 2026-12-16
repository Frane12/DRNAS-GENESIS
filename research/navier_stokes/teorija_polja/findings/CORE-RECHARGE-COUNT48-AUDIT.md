# CORE RECHARGE-COUNT48 — summed crossing budget and causal precursor localization

Base observed 49fe8fbe0000d26936b6cc237692ad3442808fc5. Continues PRECURSOR-MEMORY47, CRITICAL-MOMENT46, and existing conditional P0. Smooth decaying incompressible unforced R3 NS prefix [s,T), rho,nu>0. No bibliographic novelty claim. No new independent closure premise.

## Setup
Let K range over dyadic cuts K_j=2^j K0. For each cut write q_i=2^(-i)K and l_i=P_{q_i/2<=|xi|<q_i}u, sigma_i=sqrt(q_i)||l_i||2/nu. A_K=sum_{i>=0} w_i sigma_i, w_i=q_i/K. H_K=sqrt(K)||P_{>=K}u||2/nu, tau=nu K² t. PRECURSOR47 established
 dH_K/dtau+H_K<=C_F(A_K H_K+2 A_K²),
 C_F=(2pi)^(-3/2)sqrt(4pi/3).
For any half-to-full crossing of fixed threshold H_*>0 (H_K(a)<=H_*/2, H_K(b)=H_*, H_K<=H_* throughout), the same derivation yields
 Z_K=int_a^b exp(-(b-tau)) A_K² d tau>=z_*>0,
 z_*=[(sqrt(H_*²+4 H_*/C_F)-H_*)/4]^2.
Use t in physical time or tau explicitly, not interchange rates.

## 1. Summed count budget without unbounded overlap multiplicity
Let N_K be the number of disjoint (up to endpoints) such crossing intervals at that cut. Since exp(-(b-tau))<=1,
 z_* N_K <= nu K² int_s^T A_K² dt.
Choose S=sum_i 2^(-i/2)=1/(1-2^(-1/2)). Weighted Cauchy:
 A_K² <= S sum_i w_i^(3/2) sigma_i².
As q_i²||l_i||2²<=4||grad l_i||2², this implies
 N_K/K <= (4 S/(nu z_*)) int_s^T sum_{q<=K}(q/K)^(1/2)||grad l_q||2² dt.
For each fixed disjoint dyadic band q, summing over K_j>=max(q,K0) gives geometric multiplicity <=S. By Tonelli and the exact physical energy identity E'= -rho nu||grad u||2²,
 sum_{j>=0} N_{K_j}/K_j <= (4 S²/(nu z_*)) int_s^T ||grad u||2²dt
                         <= (4 S²/z_*) E(s)/(rho nu²).
The same bound for any finite collections justifies the infinite limit. LHS and E/(rho nu²) both have length units. In particular N_K/K tends to zero on dyadic scales, and the sum over high cuts tends to zero. This is a new recurrence-count consequence, not merely a bound on Lebesgue duration. It neither gives an upper bound on the instantaneous flux nor proves that the number of activated scales is finite.

## 2. Causal precursor must lie in an explicit growing frequency corridor
Let U_s=||u(s)||2>0 (zero case trivial). Split A_K into contributions of bands with q<=M and q>M. Orthogonality, Cauchy and geometric summation give
 A_far <= sqrt(8/7) M^(3/2) U_s/(nu K).
Choose M to be the largest dyadic cut <= [nu K sqrt(z_*)/(2 sqrt(8/7) U_s)]^(2/3). For sufficiently large K, M<K and M tends to infinity. Thus A_far<=sqrt(z_*)/2 uniformly in time. For the crossing memory measure dmu=exp(-(b-tau))d tau (mass <=1), triangle inequality in L²(dmu) yields
 ||A_near||_(L²(dmu)) >= sqrt(z_*)/2.
But A_near=sum_{M<q<=K}(q/K)sigma_q, sum of weights <=2. Hence at least one q in the finite band M<q<=K satisfies
 int_a^b sigma_q² dmu >= z_*/16.
Since H_{q/2}² >= sigma_q²/2, there exists a predecessor time inside the crossing interval with H_{q/2} >= sqrt(z_*/32), and its exponential memory integral is >=z_*/32. Its cutoff lies in (M/2,K/2], so it cannot remain at a fixed low frequency when K grows. This does not impose a strict temporal delay or an ordering of crossings across all cuts. For example H_*=0.02 gives C_F=.12994946687227935, z_*=.03656431512448777, precursor threshold .033802882238653006>H_*, by direct scalar calculation; this is a sufficient necessary-amplitude consequence, not a DNS measurement. The numerical constant is tied to unitary R3 Fourier normalization; do not compare it with periodic spatial means.

## 3. Exact obstruction remaining
Even N_K=1 at every dyadic cut has finite sum sum 1/K; therefore finite energy and the new summed recurrence budget cannot exclude such a chain. A fixed critical-amplitude crossing costs energy on the order rho nu²/K, also compatible with geometric summability. The predecessor amplitude condition does not give a contradiction because the required predecessor can itself be active and thresholds need not amplify indefinitely. Absolute estimates also discard the signed cancellation that could be decisive. Need either a nonsummable physical cost, a bound on critical signed recharge, or an a priori dynamical mechanism forbidding an infinite causally connected sequence on one solution. Global R3 OPEN.

## Status
No new evolution or independent numerical result this turn. Original CHECKPOINT37 128 job 153241302944 still active when checked. Recent commit ledger checked; no duplicate dispatch. Previous four TG64/96 checkpoints cannot measure full crossing counts or certify precursor memory. Next priority is actual signed transfer correlations along a time-resolved path, retaining geometry and not repeating energy-only arguments.
