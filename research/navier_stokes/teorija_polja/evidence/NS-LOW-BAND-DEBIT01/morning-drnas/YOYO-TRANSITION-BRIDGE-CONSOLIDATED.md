# DRNAS YOYO — TRANSITION BRIDGE, exact spectral prices and physical finite-record obstruction

23 Dec 2026. Preserve previous normalized prozorski clock, actual B-vector record normalizer, and conditional late regular tail. This tranche proves (1) a summable actual kinetic exchange across all dyadic interfaces, with moving cutoff relabeling counted separately; (2) radial isospectral suppression paying one direct enstrophy-production slice; and (3) a genuine compact-data R³ physical family with arbitrarily many finite record levels and arbitrarily small total energy loss at fixed E0 and ν. All three are independently checked. The counterexample does not use arbitrary scalar traces, but it changes initial data between finite N experiments. No full-data per-trajectory cumulative bound is disproved; no global continuation claimed.

Related spectral-quantile consequence of the actual finite-N family: for any actual NS field Z_{≤K}≤K² E. Thus the enstrophy median K_med≥sqrt(Z/(2E0)). Initial localized periodic shear has spectrum concentrating near the finite |k|=1 modes, and Z0/E comparable to one (amplitude normalization does not change ratio); under physical concentration λ the initial median ≤C λ. At final first-hit with enstrophy >2^N Z0, K_med≥c 2^(N/2) λ. Hence the family reaches genuinely higher spectral quantiles at negligible total energy cost, not only a frozen local tensor. And on advancing record levels Cauchy gives ∫rec F²dτ≥(N ln 2)²/∫Zdt, which diverges along this fixed-E,ν family as concentration λ grows. Neither statement excludes a bound depending on full initial field nor claims N separate H-sign refeed crossings.

No extra heat allocated in the main cumulative estimates. The larger radial wedge variant described in its note may use a fraction of DIRECT enstrophy dissipation only, not added to original B reserves. No new proof of generic comparable high-high transition or entry before singularity.

---

## Source record YOYO-SPECTRAL-TRANSITION-PRICE.md
SHA256 e2283be99da4b5cb308ec4c2f6a74a78d599a8f24b53d292aaa544578bcd0243

# A cumulative multiscale price for kinetic-energy transfers

Full smooth finite-energy unforced NS on R³, E=||u||²/2, Z=||∇u||²/2. For a sharp physical cutoff Λ>0 decompose l=P_{≤Λ}u and h=u−l, solenoidal. The nonlinear flux into low kinetic energy, Ψ_Λ=−∫l·(u·∇)u, satisfies exactly
Ψ_Λ=∫h·(l·∇)l+∫h·(h·∇)l.
This is by global integration by parts; l self advection and ∫l·(h·∇)l vanish. Write l=l₀+l₁ splitting at Λ/2. The l₀,l₀ term paired with h vanishes by Fourier support. Each surviving term has two factors at frequencies above Λ/2 in L². If placing a low-band velocity gradient in L∞ costs CΛ^(5/2)√E by Fourier Cauchy, use this directly. In the term (l₀·∇)l₁, instead place l₀ in L∞ with cost CΛ^(3/2)√E and ∇l₁ in L² with cost Λ||l₁||₂. It follows
Λ^(-1/2)|Ψ_Λ|≤C√E Λ²||P_{>Λ/2}u||²₂.

For ANY positive instantaneous base Λ(t) and dyadic interfaces Λ_j=2^j Λ(t), interchange the nonnegative spectral sum. For each k the sum of Λ_j² with Λ_j<2|k| is bounded by C|k|². Therefore
Σ_j ∫ Λ_j^(-1/2)|Ψ_Λj| dt≤C∫√E Z dt≤C E0^(3/2)/ν.
This pays actual nonlinear energy exchange across arbitrarily many interfaces and arbitrarily overlapping temporal episodes, for all j∈ℤ or any subset. No new heat or previous reserve is spent; use only the integration of dE/dt=−2νZ.

For a smooth nonincreasing radial cutoff χ supported in radius 2 and equal to one up to radius 1, use the probability mixture of sharp balls at aΛ with density −χ′(a) on [1,2]. The same cumulative flux estimate holds by Tonelli. If Λ is nondecreasing and locally absolutely continuous, the exact low-energy derivative also contains the nonnegative relabeling term C_move=(1/2)⟨u,∂tχ(D/Λ)u⟩. This term and Ψ are subtracted in the complementary high-energy budget, and must not be credited a second time. Since C_move≤Cχ E0 Λ'/Λ, ∫Λ^-1/2 C_move≤2Cχ E0 Λ(0)^-1/2; summing the same bound at growing dyadic interfaces j≥0 preserves finiteness. This digitizes no time or space and assumes no eventual flow decay.

This is a weighted kinetic-energy transition price, NOT the enstrophy transfer price. The latter changes the tested operator by two powers of frequency; multiplying the derived bound by Λ² would destroy the summation with the available energy clock. High–high interactions within the high component and its B-stock pressure/viscosity source are not paid by this identity, and no global regularity consequence is claimed.

A separate weighted estimate for cross-input enstrophy work is also available for sharp interfaces. Subtract the pure-low production from Z_low′ and define T_Λ=−⟨−Δl,(l·∇)h+(h·∇)l+(h·∇)h⟩. In its first and last terms move the transport derivative to −Δl by solenoidality. The resulting pair with h and two l₀ factors is zero by frequency support. Every remaining term has two L² tail factors and one L∞ low factor; three derivatives distributed among the low factors cost at most CΛ^(9/2)√E by Fourier Bernstein (on near-low L² each derivative costs Λ, on low L∞ derivative order m costs Λ^(m+3/2)). Thus Λ^(-5/2)|T_Λ|≤C√EΛ²||P_{>Λ/2}u||²₂ and the identical dyadic sum is finite. Unlike kinetic flux, this cross-input quantity is not an antisymmetric transfer: it subtracts only low self-production, and vortex stretching can produce enstrophy. It does not pay any missing unweighted enstrophy or B forcing.


---

## Source record YOYO-RADIAL-ISOSPECTRAL-PRODUCTION.md
SHA256 dbda61dd1c7adbf95875345ee735fefaf2144c356a99f4294a11d9b0dc503d79

# TRANSITION BRIDGE — exact near-isospectral production cancellation

Full R³ smooth finite-energy unforced NS. E=||u||²/2, Z=||∇u||²/2, P=−<−Δu,(u·∇)u>, D=ν||Δu||². All estimates before any candidate singular time; standard smooth enough data for Fourier products and limiting partitions. No continuum regularity claim. This is a separate **direct enstrophy production** slice, not a second credit in the previous B vector ledger.

For each dyadic scale K=2^j k0 (fixed k0>0, all j∈ℤ), consider triads k+p+q=0 with K≤max(|k|,|p|,|q|)<2K and max/min≤1+ε_K, 0<ε_K≤ε0≤1/4. The masks are invariant under permutations and simultaneous sign reversal. All three radii are in [K/2,2K]. Let f_K=|û| times the indicator of this enlarged shell, e_K=||P_{[K/2,2K]}u||²₂ (constants depend only on Fourier normalization), Z_K=||∇P_shell u||²₂.

The real production integral on this set has its advective kernel proportional to i |k|² (q·û(p))(û(k)·û(q)) up to sign. Swap k↔q. Since p+q+k=0 and p·û(p)=0, k·û(p)=−q·û(p). Averaging the two exact terms produces the factor (|k|²−|q|²)/2. This vanishes for equal-radius interactions, independent of phase or helicity. On the near-isospectral mask the derivative multiplier is at most C ε_K K³. This is energy-transfer cancellation, not an absolute bound that discards it.

There is also a genuine geometric volume gain. Fix k, |k|=r~K. Decompose p=(s,w) relative to k, q=−k−p. The restrictions on both |p| and |q| make ||q|²−|p|²|=|2rs+r²|≤C ε_K r², hence s in an interval length C ε_K r; for each s the constraint ||p|²−r²|≤C ε_K r² confines the transverse w-plane to an annulus of area ≤C ε_K r². Thus the admissible p volume ≤C ε_K² K³. No angular independence assumed. Cauchy in p then k gives
∫∫ mask f_K(k)f_K(p)f_K(−k−p)dp dk
≤ C ε_K K^(3/2) ||f_K||₂ [∫∫ f_K(p)^2 f_K(−k−p)^2 dp dk]^(1/2)
≤ C ε_K K^(3/2)||f_K||₂³.
Together:
|P_near,K|≤C ε_K² K^(9/2)e_K^(3/2)
≤C ε_K² K^(5/2) √E₀ Z_K.

The dyadic max partition is disjoint; enlarged shells in the bound have finite overlap. Choose ε_K=min(ε0,(k0/K)^(5/4)). Then ε_K² K^(5/2)≤C k0^(5/2) and
**|P_near| ≤ C k0^(5/2) √E₀ Z** globally over this disjoint family. Therefore on every advancing record set, Z≥Z₀ and energy gives
**∫_rec |P_near|/Z dt ≤ C k0^(5/2) E₀^(3/2)/(ν Z₀).**
This pays an exact direct production subfamily independent of number of records, final M, time and spatial resolution, without consuming B heat or normalizer. It is not generic comparable high-high cancellation: the radial relative width decreases and most off-shell triads remain excluded.

Alternative (not additive): the wider choice ε_K≤c (ν/√E₀)^(1/2) K^(-1/4) makes the same family satisfy |P_near|≤θD by choosing c for the desired fixed θ and summing finite-overlap shell dissipation. This can only be used as an explicit fraction of the *direct enstrophy* dissipation budget, never credited against the already allocated B-stock heat. It is a different mask/ledger choice, not a second simultaneous paid slice.

Independent audit confirmed both the exact swap sign and double-shell-intersection volume estimate. No new temporal regularity assumption. A finite record-log contribution of this slice does not control the remaining shell differences or the full S_HH source for B; the transition bridge is still open.


---

## Source record YOYO-TRANSITION-MANY-RECORD-PRICE-NEMESIS.md
SHA256 654cb039e846366453fe1e3f1bade68af5bbd9d69554a45d74b0541f5ddb18e2

# Many actual advancing record levels at arbitrarily small energy loss

For every finite N, E0>0, ν>0 and ε>0 there are smooth compact
divergence-free initial data on R³, kinetic energy exactly E0,
whose actual unforced forward smooth Navier–Stokes trajectory
reaches M/Z(0)>2^N during a finite regular interval while its
kinetic energy loss is <ε. Here Z=||ω||²₂/2 and M=sup Z.
This rules out a positive universal energy price per record
level depending only on E0 and ν. It is not a family with
fixed entire initial data, fixed Z0, or a proof of infinitely
many records on one trajectory. Nor does it require N separate
negative-to-positive H crossings; several record levels can
occur during one extended growth episode.

## Exact periodic mixing source

The pressure-free, z-independent periodic Euler solution

    U_per=(cos y,0,cos(x−t cos y))

is smooth for every finite time and has zero mean. Its vertical
equation is exactly w_t+cos y w_x=0, horizontal components
stationary, so p=constant. Normalized cell enstrophy is
Z_per(t)=1/2+t²/8: w_x has mean square 1/2, U_y mean square
1/2, and w_y=t U_y sin(x−tU) has mean square t²/4.
Thus arbitrarily large finite amplification occurs at some
finite T. Let A_per(x,t) be its smooth zero-mean periodic
vector potential (curl(-Δ)^-1 U_per). All needed derivatives
are bounded uniformly on each fixed finite T.

## Approximate full-space Euler with local time-rescaling

Fix smooth compact nonnegative η on R³, equal one in an
inner cube and bounded by one; η_R(x)=η(x/R).
Define exact compact divergence-free velocity

    V_R(x,t)=curl_x [η_R(x) A_per(x,η_R(x)t)].

On the inner cube of size R, V_R=U_per(x,t) exactly.
For each fixed T and derivative order m+1, the leading term
is η_R U_per(x,η_R t), with uniform C^{m+1} error O_T(R^-1).
The leading time derivative and advective acceleration both
scale by η_R², and cancel by the pressure-free periodic Euler
equation. Hence

    r_R=∂t V_R+V_R·∇V_R=O_T(R^-1)

in uniform C^{m+1}, compactly supported in a ball of radius CR.
The actual projected equation is
∂t V_R+P_Leray(V_R·∇V_R)=P_Leray r_R.
The order-zero Leray residual is uniformly C^m small,
O_T(log(2+R)/R). Indeed differentiate r_R up to m and use
Calderón–Zygmund kernel cancellation on |z|≤1 with the
uniform Lipschitz bound O(R^-1); the absolute kernel
|z|^-3 integrated at intermediate radii up to O(R) costs
logR, and a point farther than O(R) from the support has
direct bound O(R^-1) from support volume O(R³). Possible
local identity multiplier is trivially bounded. This proves
small approximate *projected* residual, not an independent
pressure assignment. V_R has uniformly bounded C^{m+1}
norm for fixed T despite its growing global L² volume.

## Uniformly-local energy stability closes finite-time localization

Let U_R be the actual local smooth full-space Euler solution
from V_R(0), and e=U_R−V_R. Both divergence free. The exact
difference equation is

    e_t+U_R·∇e+e·∇V_R+∇π=−P_Leray r_R,

where π is the actual pressure difference from stress
q=U_R⊗U_R−V_R⊗V_R. Work with integer m≥4 and uniformly
local H^m norm (supremum of H^m on unit balls). The following
pressure estimate modulo one constant on each local ball
avoids any nondecaying pressure difficulty.

For B(x,3), split q using a cutoff equal one there,
supported in a slightly larger ball, with the far part
separated by distance ≥1. Near pressure H^m local is
controlled by global H^m of cutoff q via the bounded L²
Poisson-stress order-zero operator. Far pressure differences
p_far(x')−p_far(x) are bounded by integrating the
kernel derivative O(|z|^-4), which is integrable outside
a ball, times uniform q bound; all spatial derivatives
of order ≥1 have the same or faster far-kernel decay.
Consequently pressure modulo a local constant has H^m
bound ≤C||q||_{H^m_ul} ≤C(||U_R||Hm_ul+||V_R||Hm_ul)||e||Hm_ul.
The actual finite-energy fields also ensure the stress is
L¹, so this pressure is the ordinary Poisson pressure,
up to the harmless local constant.

Take smooth local cutoff χ_x equal one on B(x,1), supported
in B(x,2), with uniform derivative bounds. Differentiate
difference equation up to order m and test against χ_x²
times that derivative of e. Leading transport gives only
cutoff boundary terms by div U_R=0; usual integer-order
Sobolev product estimates on fixed balls (using a larger
cutoff) control commutators with H^m_ul, since m≥4.
The term e·∇V_R uses its uniform C^{m+1} bound.
Integrating the pressure term by parts uses
div D^j e=0 and transfers the derivative onto χ_x².
For j=0 the local pressure constant drops because
∫∇χ_x²·e=0. Thus the pressure estimate above produces
no derivative loss. Every B(x,3) is covered by a fixed
finite number of unit balls.

Writing Q(t)=sup_x ∑_{j≤m}∫χ_x² |D^j e|², the integrated
local energy estimates imply

    Q(t)≤C_T∫₀ᵗ[(1+√Q)Q+(log(2+R)/R)²] ds.

This holds on the actual local smooth Euler interval,
with Q(0)=0. Its supremum is continuous (global H^m
continuity suffices). Bootstrap Q≤1, Gronwall gives
Q(t)≤C_T(log(2+R)/R)² and closes for large R.
The resulting uniform ∇U_R L∞ bound permits actual Euler
continuation up to the fixed T, via the usual global H^m
transport energy estimate. There is no assumption of
Euler global regularity; T is fixed and R then chosen large.
Finite energy and smoothness hold on this entire finite interval.

## Arbitrarily many records on actual compact-initial full-space Euler

Within the inner cube, the approximate flow is exactly
periodic U_per. Cover the cube by O(R³) unit balls:
||∇e(T)||_{L²(inner)} ≤C_T R^(3/2) log(2+R)/R
=o(R^(3/2)). Thus actual Z_U(T) has lower bound
c R³ Z_per(T)−o_T(R³) (or the corresponding norm triangle
bound), whereas initial Z_U(0)≤C R³ Z_per(0),
with fixed geometric constants. Choose T large enough
so the ratio of periodic enstrophies beats 2^N times
these constants with strict margin, and then choose finite
R sufficiently large for the stability approximation.
This gives a single smooth finite-energy compact-initial
R³ Euler trajectory on [0,T] with Z_U(T)/Z_U(0)>2^N.
The first-hitting record levels exist by continuity,
though the argument does not require the entire segment
to be monotone or separated into N waves.

## Transfer to actual ν-fixed NS with fixed initial energy

Normalize the compact-initial Euler solution by common
amplitude a=√(E0/E_initial) and time scaling aU(at),
which preserves its enstrophy amplification ratio and
smoothness over finite interval T*=T/a.
For this fixed smooth finite Euler interval, solve NS
from its same initial datum at viscosity κ→0. Standard
difference energy in H^(m−1) (take initial regularity
arbitrarily high), with forcing κΔU_E and smooth Euler
coefficients, gives strong convergence on [0,T*] by
Gronwall and bootstrap. It also guarantees smooth NS
continuation over that finite interval, since the
difference controls ∇Uκ L∞. This uses the already proved
finite Euler interval, not global Euler or NS regularity.

Finally set physical

    u_λ(x,t)=λ^(3/2) U_κ(λx,λ^(5/2)t),
    κ=ν λ^(-1/2).

Physical kinetic energy is exactly E0 and viscosity ν.
For λ large the strict amplification margin is preserved:
Z_λ(T* λ^-5/2)/Z_λ(0)>2^N, so actual M reaches at
least N successive doubling levels on this one smooth
forward NS trajectory. Energy loss satisfies

    ΔE=2ν λ^-1/2 ∫₀^{T*} Z_κ(θ) dθ →0.

Thus total energy loss across all N levels can be made
smaller than any ε at fixed E0,ν. In particular any
universally strictly positive record-energy price based
only on E0 and ν (even a finite-level price sequence with
positive first price) is false. Earlier one-pulse
fixed-energy scaling is strengthened here by arbitrarily
many actual levels on one forward finite interval.

## Limits

This result does not contradict a price depending on the entire
initial datum or its derivative norms: initial Z0 and other
norms change under concentration. It does not construct an
infinite sequence for one fixed datum or refute a per-data
cumulative J_+ estimate. It does not assert multiple separate
reactivation crossings H<0→H>0; it is a record-level
obstruction, directly relevant to record-price arguments.
There is no full transition-to-smallness proof here and
nothing is inferred from later weak regularity. No DNS,
negative time, independently prescribed pressure, or
singularity/global regularity claim.

