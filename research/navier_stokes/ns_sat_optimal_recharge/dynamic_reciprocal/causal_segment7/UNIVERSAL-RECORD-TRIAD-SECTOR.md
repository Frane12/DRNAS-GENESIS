# Universal cumulative feedback: direct signed record-action sector

24 December 2026. **Proved partial result on R^3, not a proof of global regularity.** Independent of Taylor–Green, numerical resolution, number of reactivations, and any assumed self-braking. This is a direct decomposition of the record action, not an additional expenditure of the previously allocated causal gradient/pressure reserve.

## Conventions and exact full-dynamics identities

On any smooth finite-energy H^1-continuation prefix of the unforced incompressible equation with viscosity nu>0, take E=||u||_2^2/2, Z=||curl u||_2^2, a=-Delta u, b= -Leray div(u tensor u)=Leray(u cross omega), D=nu||a||_2^2, P=<a,b>, H=P-D=Z'/2. E'=-nu Z. Use Fourier transform with any fixed unitary convention (harmless constants C). Assume Z0=Z(0)>0; zero data is trivial. M(t)=max_{0<=s<=t} Z(s), L=log(M/Z0), record set A={Z=M,H>0}. Then M'=2H 1_A a.e., and J_r(T)=integral_A H^2/M^3 dt. All identities below are justified for smooth sufficiently decaying fields, or by Sobolev approximation on compact smooth H^m prefixes; no limit at a hypothetical singular time is assumed. The estimates are uniform as T approaches it.

## 1. Complete signed triads touching a low spatial frequency

At each time define
r0(t)=k0 (M/Z0)^(2/5) (E0/E)^(1/5) (1+L)^(2/5),
with k0>0 fixed. E>0 on the nontrivial record set; at zero velocity all production is zero. Let v=1_{|k|>r0}u, w=u-v. These are instantaneous solenoidal Fourier projections. No evolution of v as an independent fluid is assumed.

For any solenoidal U, P(U)=-integral sum_{i,j,k} partial_j U_i partial_j U_k partial_k U_i dx. This follows by integration by parts of < -Delta U, -Leray(U dot grad U)>; the differentiated pure transport term integrates to zero. Set P_touch=P(u)-P(v). The seven signed cross terms in the cubic difference contain at least one derivative of w. This is the entire collection of triads with at least one low frequency (not only low receiving modes). In particular all their high/high exchange partners are included. Before taking a bound, the transport cancellation is exact. Holder and orthogonal projection give

|P_touch| <= C ||grad w||_infty Z <= C E^(1/2) r0^(5/2) Z,

the second inequality by Fourier Cauchy-Schwarz, integral_{|k|<=r0}|k|^2 dk = C r0^5. On A,

|P_touch|^2/M^3 <= C E r0^5/M <= C M (1+L)^2.

Here and below constants depend only on fixed reference scales and initial data, not on a lower bound for E. The inverse E in the instantaneous classification cancels algebraically.

## 2. Further signed receiving channels of the all-high triads

Use E_v=||v||_2^2/2, Z_v=||Lambda v||_2^2, D_v=nu||Delta v||_2^2. If E_v=0 this entire sector vanishes. Otherwise put

R=k1 (M/Z0)^(3/7) (E0/E_v)^(2/7) (1+L)^(2/7),
s1=(Z_v/(2E_v))^(1/2), s2=(D_v/(2nu E_v))^(1/4).

In the exact Fourier sum b_v=-Leray div(v tensor v), with receiving wavevector k and inputs p,q=k-p, select all pairs when rho=|k|<=R; when rho>R select only pairs satisfying BOTH |p| and |q| >= min(s1 (rho/R)^2, s2 (rho/R)). Let b_sel be that sum, with the full Leray symbol in each receiving mode; the complementary sum b_rem is exact. Mask is symmetric in p,q and even under simultaneous sign reversal. No modes are deleted from the PDE.

For rho<=R, |hat b_sel(k)| <= C rho E_v by convolution Cauchy-Schwarz. For rho>R, each input has energy tail bounded by E_v (rho/R)^(-4), using either Z_v/(2 s^2) or D_v/(2 nu s^4) according to which threshold is smaller. Therefore

|hat b_sel(k)| <= C E_v rho (rho/R)^(-4).

The estimate is on the signed convolution after summing all selected pairs. It does not assert conservation within a receiving-channel split. Full helical components can be summed in the projected b_v before the bound; the orthogonal pressure projection, both helicities and conjugate modes are retained. Radial integration gives

||Lambda b_sel||_2^2 <= C E_v^2 [ integral_0^R rho^6 d rho + R^8 integral_R^infty rho^(-2) d rho ]
                       <= C E_v^2 R^7.

With P_sel=< -Delta v,b_sel>=<Lambda v,Lambda b_sel>, obtain on A

|P_sel|^2/M^3 <= C E_v^2 R^7/M^2 <= C M (1+L)^2.

This includes a variable-width genuinely low receiving band and an unbounded receiving-frequency sector of sufficiently remote double-high inputs. The tail threshold uses actual energy/enstrophy/palinstrophy, not a numerical cutoff. E_v may become arbitrarily small without a blow-up of the bound. E_v=0 is handled separately. There is no differentiation of an instantaneous mask: no omitted moving-boundary terms in this decomposition of P(t). Differentiating a storage of masked energy would require them, but is not done here.

## 3. Exact whole-history record ledger, cumulative sector closed

Define P_c=P_touch+P_sel and P_rem=< -Delta v,b_rem>. Thus P=P_c+P_rem exactly (no overlap). It is crucial that the sum of ALL remaining signed interactions, AND the full original D, remains in the same equation:

J_r(T)= integral_A H P_c/M^3 dt + integral_A H(P_rem-D)/M^3 dt.

The selected term has the unconditional squared-action estimate

B_c(T)=integral_A P_c^2/M^3 dt <= C integral_0^T Z(1+L)^2 dt <= C (1+L(T))^2 E0/nu.

For every epsilon>0, the Cauchy-Schwarz/Young estimate on the complete record history is

|integral_A H P_c/M^3 dt| <= sqrt(J_r B_c)
                           <= epsilon J_r + B_c/(4 epsilon).

Thus the sector is absorbed in the direct O(1+L^2) record bound with an arbitrary fraction of record action, NOT with any extra use of physical dissipation. E'=-nu Z appears once as the finite global clock. D is untouched in the complementary signed ledger. Arbitrary repeated signs, backscatter, phase changes and reactivations are allowed. No normalization decline is counted as a physical loss.

Stronger asymptotic: if L(T_j)->infinity along a sequence of prefixes to a hypothetical finite singular time, then B_c(T_j)/(1+L(T_j))^2 -> 0 by dominated convergence on the finite measure Z dt (for each earlier fixed t, L(t) finite). The preceding dyadic-record energy-cost theorem implies J_r/(1+L)^2 -> infinity at unbounded records. Hence the selected term is o(J_r) regardless of its signs; the complementary integral with D must supply (1+o(1))J_r. This is a necessary statement about a hypothetical singularity, NOT evidence that it exists.

## 4. Honest boundary of the result

This proves an additional direct record-action sector (all complete low-touching triads, plus all-high selected receiving channels) for every admissible smooth R^3 datum. It uses no numerical fit, does not assume future turnover and does not replace the original open closure with a claim of equivalence to a new theorem. It does not yet bound the complementary signed contribution from all-high active interactions with neither input sufficiently remote. The prior mixed-helicity, causal storage and fractional temporal clocks are retained, but their viscous allocations are not spent again here. In particular closure of this direct selected record sector does NOT mean closure of each corresponding pressure-Hessian causal source in the separate decomposition. The remaining universal O(1+L^2) estimate and global regularity are open.

Taylor–Green is an illustrative, separately verified numerical trajectory, not a hypothesis of this proof.
