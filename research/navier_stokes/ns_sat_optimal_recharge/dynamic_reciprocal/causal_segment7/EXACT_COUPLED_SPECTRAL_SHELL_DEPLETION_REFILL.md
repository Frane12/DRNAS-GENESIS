# Coupled spectral shell depletion and refill: disjoint signed account

**PROVED identities** on existing smooth NS prefixes on R³, **NUMERICAL** native retained periodic comparison, **OPEN** divergent deficit. No additional J_E/A or 3/4 D3 debit.

## Disjoint energy density and exact internal transfers

U=||u||², Z=||∇u||², A=||Lu||², c=Z/U, m=A/Z≥c. Let W_i(t) real even scalar Fourier multipliers with nonnegative symbols w_i, sum_i w_i=1. The four sharp bands (or smooth nested cut differences) are <c/2, [c/2,c), [c,m), [m,infty). Degeneracy c=m gives an empty middle band, no division by width. Smooth nested gates with the same monotone transition profile and ordered radii give nonnegative differences. Set u_i=W_i u; sum_i u_i=u and all solenoidal. For smooth gates energy ownership E_i=<u,W_i u>=int w_i |F|², NOT ||u_i||² (these differ unless sharp projection). Let Z_i=<Lu,W_i u>, T_i=<N,u_i>/U. Define directed exchange from j to i, mediated by k:
 J_ij^k=−<u_i,(u_k·∇)u_j>/U.
By divergence-free u_k and spatial integration by parts J_ij^k=−J_ji^k, including overlapping smooth gate symbols; diagonal zero. Pressure annihilates each solenoidal receiver exactly. Summing all mediators gives J_ij, and T_i=sum_j J_ij. This includes all true trilinear couplings and the full advector. On smooth decaying prefixes all integrations justified by Sobolev approximation; no unproved endpoint passage.

For normalized F_i=E_i/U,
 F_i'=2sum_j J_ij −2nu(Z_i/U−cF_i)+int (∂t w_i)rho, rho=|û|²/U.
For unnormalized E_i,
 E_i'=2U sum_j J_ij−2nu Z_i+int (∂t w_i)|û|².
Sum i first: all internal edges and moving boundaries cancel exactly (sum_i ∂t w_i=0); true physical U'=-2nu Z. Normalization is redistribution, not extra viscosity. If sharp moving cuts are used, retain boundary signed surface term −r'(t)int_{lambda=r(t)}rho/|∇lambda| dS in high gate wherever traces are justified; otherwise use smooth gates/BV limit. For fixed profiles a gate based on r(t) contributes exact −r'/r times x g'(x). Derive c'=c[2(P/Z−nu m)+2nu c], m'=m[2(GA/A−nu B/A)−2(P/Z−nu m)]; neither need monotonic. All terms retained.

For a high cutoff index q, its normalized nonlinear source T_{>=q}=sum_{i>=q,j<q}J_ij. Middle source T_[q,q+1)=T_{>=q}−T_{>=q+1}. Direct bypasses crossing both gates cancel in this difference and must not be double counted. If both lower and upper outside groups receive energy while a middle group loses, this establishes net depletion but NOT that middle acts as donor to both directly: for three groups A,B,C, A receives x+z, C receives y−z, B loses x+y, where x=J_AB, y=J_CB, z=J_AC. The signs x and y individually are not determined. Pairwise directed exchange is the additional required physical diagnostic. This defeats a universal nearest-neighbor refill mechanism.

For time-dependent scalar weights h_i, sum h_i T_i=sum_{i<j}(h_i−h_j)J_ij, with derivative h_i' F_i kept in weighted storage. Every ordered pair used once. Signless sum across nested cuts counts a direct bypass repeatedly, so cannot form an energy cost by summing cut flux absolutes.

## Actual refill cost without mask resets

Fix final mask w_i(b) for a physical window [a,b]. Duhamel for sqrt(w_i(b)) F with minimum frequency lambda>=r>0:
 ||sqrt(w_i(b))F_b|| ≤ e^(−nu r h)||sqrt(w_i(b))F_a||+int_a^b e^(−nu r(b−s))||sqrt(w_i(b))Nhat_s||ds, h=b−a.
Hence exact necessary action lower
 int_a^b ||sqrt(w_i(b))Nhat||² ds ≥ [2nu r/(1−e^(−2nu r h))] [sqrt(E_i(b))−e^(−nu r h)sqrt(E_{i,b}(a))]_+².
At r=0 coefficient 1/h. Here E_{i,b}(a)=int w_i(b)|F_a|², not the old moving-band energy. Difference E_{i,b}(a)−E_i(a)=int [w_i(b)−w_i(a)]|F_a|² is the exact mask shift; it can feed apparent refill, so cannot charge this as physical nonlinear regeneration. Equivalent signed endpoint square via Duhamel: for I=F_b−e^(−nu lambda h)F_a,
 E_i(b)−E_i(a)=int w_i(b)[(e^(−2nu lambda h)−1)|F_a|²+2e^(−nu lambda h)Re(conj(F_a)I)+|I|²]+int[w_i(b)−w_i(a)]|F_a|².
Then F_i(b)−F_i(a)=[E_i(b)−E_i(a)]/U_b+E_i(a)(1/U_b−1/U_a). Every sign explicit. Full complex I depends on same NS trajectory, not arbitrary forcing. Radial amplitude Duhamel also possible; no requirement of angular action. A sum of lower costs over windows is allowed only with disjoint spacetime ownership of weights (or a proved partition of unity); overlapping refills cannot charge the same source twice. No upper boundedness of the needed critical unweighted transfer follows.

## Native extreme endpoint comparison (numerical, not continuum)

Source: independently archived original two-field Duhamel reconstruction run 51999610073, commit b72399f86072831b28279665e030d4ac747d1dee, actual .08695→.08705, fixed b-thresholds 23.53706265168,47.07412530336,190.87531652119. At sampled endpoints no occupied discrete lambda moved through corresponding moving cut boundaries. This does not imply zero boundaries generally. Difference of nested signed cut ledgers yields the disjoint four-band data below (double precision, no certified sign beyond actual numerical field). Middle [c/2,c) loses net energy at both endpoints while all other bands receive. Direct pairwise edge data still required to attribute losses to individual lower vs upper receivers.

{
  "low": {
    "Fa": 0.47827373868600964,
    "Fb": 0.47859789959228605,
    "deltaF": 0.00032416090627640504,
    "signed_flux_a": 1.617532311921883,
    "signed_flux_b": 1.6240633440608305
  },
  "mid1": {
    "Fa": 0.24092125183978208,
    "Fb": 0.24015702717039183,
    "deltaF": -0.0007642246693902455,
    "signed_flux_a": -3.8215243062487856,
    "signed_flux_b": -3.8207057202963495,
    "heat_loss_normalized": -1.2046167751628602e-11,
    "nonlinear_interference_normalized": -0.0007652743756899097,
    "nonlinear_square_normalized": 0.0000010496956896778381,
    "global_energy_normalization": 2.2656133304910218e-11,
    "endpoint_flux_trapezoid": -0.0003821115013272677,
    "endpoint_viscous_cost_trapezoid": -5.296575965695209e-12
  },
  "mid2": {
    "Fa": 0.23960279966545453,
    "Fb": 0.23981979415364085,
    "deltaF": 0.00021699448818630895,
    "signed_flux_a": 1.090481703336182,
    "signed_flux_b": 1.0794585048175758,
    "heat_loss_normalized": -4.2609226107240504e-11,
    "nonlinear_interference_normalized": 0.0002162905522960759,
    "nonlinear_square_normalized": 7.039559672703298e-7,
    "global_energy_normalization": 2.2532146616356993e-11,
    "endpoint_flux_trapezoid": 0.00010849701040769099,
    "endpoint_viscous_cost_trapezoid": 1.0050009461538432e-11
  },
  "high": {
    "Fa": 0.04120220980875375,
    "Fb": 0.04142527908368128,
    "deltaF": 0.00022306927492753148,
    "signed_flux_a": 1.1135102909907209,
    "signed_flux_b": 1.1171838714179432,
    "heat_loss_normalized": -2.8186820129137183e-11,
    "nonlinear_interference_normalized": 0.00022244411955036193,
    "nonlinear_square_normalized": 6.251796893437937e-7,
    "global_energy_normalization": 3.874638500155191e-12,
    "endpoint_flux_trapezoid": 0.0001115347081204364,
    "endpoint_viscous_cost_trapezoid": 1.2196872532515148e-11
  }
}

Global sum of normalized delta F is zero by ownership, and endpoint source sums are zero to floating arithmetic. Viscous normalization of a middle band can be negative covariance, as shown for the depleted band: this is relative concentration, not negative physical dissipation. Raw heat attenuation stays negative. The Duhamel square and interference terms of each disjoint band are differences of nested cut quantities, not independent added energy.

## Remaining exact target

Specify F_+(t)=int_0^t (T_w(s))_+ ds for the actual shared moving resolvent w=lambda/(lambda+M/U) from 3919e86, rather than sum of overlapping cut positive parts. Under hypothetical bounded record shape K*, the proved signed lower int T_w>=L/[2(1+K*)²]−1/4 implies F_+ diverges with L. Desired genuine D=L−I_rem≥Phi(F_+)−C, Phi→infty, would then contradict already proved upper D<=C_known. This is a sufficient target, not a proof. Neither the finite weighted nonlinear action nor the refill lower cost above furnishes that margin: time windows can shrink and masks can move; signed nonlocal bypasses and the true nonlinear residual still require joint control. No forced mandatory refeeding, no assumption every band must refill, no new dissipative expenditure.