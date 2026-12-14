# SHELL-COHERENCE02 — logaritamska zakrivljenost kao prepreka trajnoj radijalnoj koherenciji

14.12.2026. Main ee06c783866c94748984b1aa0cefa3b67d733f58. Izvori SHELL-BIRTH01, SHELL-CONSERVATION01, RAW-SHELL-NS09/10, NS07. EGZAKTNO under stated smooth periodic assumptions; sampled numerical evidence; R³ OPEN. No bibliographic novelty claim.

## 1. Exact full-operator identity

Use the NS03/07 multiplier G, M=B+c, c=ν²/(16K), r=qK², m_x=(x−r)G_x≥0. On a periodic squared-radius shell x=|k|² define U_x=||u_x||² and T_x=Re<u_x,N_x(u)>, including real Fourier multiplicities. Use the FULL nonlinear operator N(u)=−Πdiv(u⊗u); this is not N(b) with omitted low modes. Define D_x=νm_x U_x/M, J_x=G_x T_x/M, α_x=J_x/(2D_x) when D_x>0. On an active occupied shell, exactly

    (log U_x)' = 2T_x/U_x−2νx = 4ν(x−r)α_x−2νx.

No derivative of r or G occurs in this formula. All x are fixed shell labels; ν>0. Degenerate shells D_x=0 are excluded from divisions. Let D=ΣD_x>0, μ=ΣD_xα_x/D, V=ΣD_x(α_x−μ)². With z_x=1/(x−r), zbar=ΣD_x z_x/D, Q=ΣD_x(z_x−zbar)² and Bz=ΣD_x(α_x−μ)(z_x−zbar), orthogonal projection gives

    R=inf_{a,b} Σ D_x (α_x−a−b/(x−r))²
     = V−Bz²/Q ≥0

for Q>0; otherwise R=V. R is the squared log-rate residual after allowing ANY affine dependence on squared radius, with weight D_x/[16ν²(x−r)²]. This follows from the preceding log-rate identity: coherent radial α yields an affine log-rate. V includes both this residual and the single additional fitted intercept credit. Do not identify R with physical kinetic dissipation or claim a universal fraction. A finite periodic shell panel is sufficient for the identity; for a smooth full field require the indicated sums finite. For finite K away from a lattice root, the NS07 bounded force weight ensures finite V and the weighted projection is legitimate. No uniform-in-K estimate.

## 2. A temporal necessary condition without assuming monotonicity

For fixed three distinct squared radii x1<x2<x3, choose a1=(x3−x2)/(x3−x1), a2=−1, a3=(x2−x1)/(x3−x1). Then Σa_i=Σa_i x_i=0. Define L=Σ a_i log(U_{x_i}/U_ref), with arbitrary common positive reference U_ref which cancels. If all three are occupied and active throughout a smooth interval I, then

    L'=4ν Σ_i a_i(x_i−r)α_i.

Both the viscous linear term and ANY affine log-rate cancel. Consequently L'^2 ≤16ν² H R, where H=Σ_i a_i²(x_i−r)²/D_i, by weighted Cauchy after projecting out the affine profile. For finite positive ∫H over I,

    ∫_I V ≥ ∫_I R ≥ |L(t1)−L(t0)|²/(16ν² ∫_I H).

This proves a precise necessary condition: persistent exact radial coherence (V=0) forces the log-energy curvature L to be constant; even R=0 suffices. It complements SHELL-BIRTH01, which treats initially empty shells. It gives no nonzero universal bound: endpoint changes may vanish, H may diverge near a zero or root, and initial coherence alone does not determine an interval. Nor is this a bound on total source S. On physical R³ the discrete shell statement cannot be used without appropriate disintegration or band analogues, which are not claimed here. The original signed work criterion remains open.

## 3. Executed local tests

Three original NS09 ZIPs independently downloaded, exact published SHA256 and all CRC verified. Nine full Fourier fields, t=.40,.45,.50, N96 dt=.01/.005 and N128 dt=.01, K8, ν=.003. Independent advective and rotational evaluations of full N(u). Reproduce the archived high-pass scalar panel with safe small-integer cutoff rather than raising the entire integer lattice to fifth power. An initial local vectorized cutoff overflowed for N128; corrected before final validation. Max archived replay error 7.105427357601002e−15, full-operator difference 2.15464675490507e−15, projection identity 2.1098574276567916e−15, maximum full vs high-pass shell weighted work difference 5.551115123125783e−17. No inference that remote transfer is small for every field. 12500 exact rational controls, no failures. Source SHA256 8b70acb0c0da16faeb8c77a342ff441f34021f04d2e377dc07572a9f4ba741a6; local result SHA256 1d109193ff558f7eb132d6eb528616a8eabf203e924fcff03dc7c914121b3500. Local source blob 8bc45e7002509ab1ca664137abe055c897afebe6.
Across nine samples R/V ranges .9883151508–.9999213248. Thus allowing the extra affine freedom removes only a small portion of this input's radial variance. The selected triplet (98,130,218), chosen from NS10 observations, bounds 1.711–14.744% of V at the sample times; exploratory, not independent holdout. For N128, L at .4,.45,.5 is .3660582468, −.9215650504, −.3949896039. The change .4→.5 is −.7610478507. Three-point Simpson integration of L' gives −3.4521312703 (difference +2.6910834196); similar discrepancy on both N96 runs. Therefore the stored snapshots are INSUFFICIENT to certify the integral bound or prove occupied/active status throughout the interval. Do not report the Simpson lower proxy as a bound on the actual continuous passage. t=.50 is after the first .2 crossing. No new evolution.
SHELL-BIRTH01 already succeeded 4/4: its coherent countercontrol at N96 peaks at sampled P=.119513123, falls to .004850590 at .50; no sampled .2 hit. Its birth limit is not a universal bound on coherence lifetime. Do not rerun it. New worker reproduces this archive-only diagnostic; next decide whether a dense matched record is necessary only if it tests a genuine new temporal bound. R³, H12, EXIT_R3, FT31-I remain OPEN. Native SAT/MATH/NHC NOT_RUN; no proof admission. 
