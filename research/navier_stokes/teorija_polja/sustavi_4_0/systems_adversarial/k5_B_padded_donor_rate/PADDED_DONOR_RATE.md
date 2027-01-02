# DRNAS – independent dealiasing and time response of stretching donors

Parent verified main eceffcdb840f2812e304d1a0dc1b4ab0c011e42e. FIZIKA FIRST. One evolution, all three components, ¾D₃ untouched. Global regularity OPEN.

## Exact gates

Let F_j=μ_jω, S_j=ℬF_j, ℬ=sym grad curl(−Δ)⁻¹, and D_tμ_j=0 on the smooth full NS evolution. The same full ω appears in each donor score for a material receiver B. With vorticity material derivative a=D_tω,

∂_t F_j=μ_j ∂_tω−ω(u·∇μ_j)=μ_j a−div(uF_j).

Therefore D_tS_j=ℬ(μ_j a)−ℬ div(uF_j)+u·∇S_j. For a measured label residual E_j=D_tμ_j add ℬ(E_j ω). Complementary labels imply Σ E_j=0 but that cannot certify each label. For the actual projected periodic trajectory, use its own ω_t and same retained projector on the source inversion; all terms here are derived from that velocity. This is equivalent to the expanded diffusion/commutator identity previously given. On disjoint supports the convection commutator is an ordinary relative-velocity kernel integral, ∫(u(x)−u(y))·∇K(x−y)F_j(y)dy. It vanishes under uniform translation; do not extend the ordinary integral to coincident supports without the appropriate distributional limit.

Use x⊙y=(xyᵀ+yxᵀ)/2. The material stretching-rate matrix M_j(t)=∫_B ω⊙(S_jω) has exact derivative

M_j' = ∫_B [a⊙S_jω + ω⊙S_j a] + ∫_B ω⊙[(D_t S_j)ω].

These are changes in the stretching contribution, not extra enstrophy sources. Neither is kinetic pressure work. The two receiving-factor terms are kept separately before their sum; they cannot be merged merely by knowing the trace. Σ_j M_j is stretching, not all of G' (viscosity and any projected/integration residual remain as before). On the same material particle at two consecutive saved times, put b=S_jω, overbar=(endpoint average), Δ=(endpoint difference). There is also an exact discrete endpoint identity

Δ(ω⊙b)= Δω⊙b̄ + ω̄⊙(S̄_j Δω) + ω̄⊙(ΔS_j ω̄).

Integrate these terms over the identical marker weights. This is an exact two-time algebraic allocation, **not** by itself a verification of the continuum time integrals. It reconciles endpoint changes despite close cancellation of large terms. To verify continuous time response, independently integrate the full projected rate using the actual ω_t + u·∇ω, assume D_t μ_j=0 for the rate prediction, compare to observed endpoints, and leave the residual (label transport, derivatives, interpolation and time quadrature) explicit.

## Padded source products

A retained product on |k_i|≤K_out from factors with respective coordinate bands K_a,K_b,... is alias free when the padding length M satisfies M>K_out+ΣK_a. This is a sufficient strict inequality in each coordinate, since no wrapped frequency can land on a retained output mode. Native collocation can pass the sum test with individually wrong donor strains: with N=48, K=15, μ±=1/2±cos(23x)/4, ω=cos(15x)e_y, the native product folds frequency 38 to −10; each complex Fourier coefficient error has magnitude 1/16 at ±10 and cancels in the sum. A correct padded product retains frequency 8 and drops 38. Smooth complementary labels, solenoidal ω. This is a numerical counterexample to relying on total closure, not a singularity.

The calculation uses trigonometric interpolants of the measured labels (band N/2; real Nyquist split by scipy.signal.resample) and of w,v (K=(N−1)//3), projection to K. M=70/84 at N=48; M=96/108 at N=64. For the derivative triple product involving μ, v and w, M>N/2+3K, so the projection is free of convolution aliasing. Independently compare native and padded individually, compare both padding sizes for spatial donor value, and compress the integrated C tensor to the 2×2 plane of the two frozen weaker eigenvectors of the initial B_R=G_R' at each record. Negative diagonal alone is insufficient; report both eigenvalues. The frozen basis need not agree across records or with a moving principal axis.

All K5 input, velocity evolution, accepted step times, mask widths and sharp original Sobol receiver labels remain as in the parent experiment. Both original cubical source transitions (.13, .25) are retained. The time response audit uses width .13. Initial full velocity and all RK steps are unmodified; no donor evolved as independent NS. The conservative rate gate checks equivalent forms and uniform translations at chosen full states; the separate dense time-window control retains all accepted velocity steps from t=0, with diagnostic sampling only in the two selected windows.

## Initial verified numerical controls
Synthetic native alias coefficient 0.06249999999999994; correctly padded 1.25e−16; summed native 2.97e−16. The retained physical sideband at mode 8 has magnitude 0.0625. The separate conservative-product gate gives maximum absolute discrepancy 9.95e−14 at t=0 and 3.81e−13 at t=.475 on N48; rigid-translation commutator residual ≤6.06e−15. These establish the formula algebra at those actual resolved states, not full label-advection accuracy.

First record: on the 64³ B receiver with .13 cubical sources, the integrated C compression on the entire two-dimensional weak plane has eigenvalues −0.199222 and −0.167484, and the .25 control −0.192753 and −0.165259. At 48³ dt/2 the corresponding pairs are −0.195924,−0.163114 and −0.191350,−0.165128. Both quadratures preserve this. This strengthens the earlier two individual direction tests for the specified source labels and fixed plane, not for arbitrary material partitions.

The first record contains a large signed time response. On 64³ the *instantaneous trace of the B-label stretching contribution in B* rises by 9.96494 between endpoints. Change of the two receiving ω factors integrated through the window gives +147.27677; change of the B-labelled strain tensor, contracted with the same ω factors, gives −137.27474; remaining signed discrepancy −0.03708. The 48³ dt/2 control has corresponding +145.92298, −136.29233, −0.17003, giving +9.46061. Exact endpoint split (coarse time convention) +141.33927 and −131.37433 at 64; +140.05653 and −130.59592 at 48. Thus the growth of the source's measured stretching contribution does not imply the source strain derivative itself is constructive. The receiving vorticity change offsets an opposing signed strain response. This is a genuine distinction between response and source, not a second payment or universal law.

> Fine time sampling on 48³, dt=.005 (16 nodes per window) checks whether the two large parts are a sparse quadrature artifact. For B's own donor trace .275→.35, observed +8.634786; independent rates +146.229112 and −137.468799, remaining −0.125527 (trapezoid −0.090192). Exact refined endpoint parts +145.940404 and −137.305617, maximum tensor residual across all receivers/donors 1.78e−14. For .4→.475 observed +19.260972; independent +251.263315 and −232.155123, remaining +0.152780 (trapezoid +0.173912). Exact refined endpoint +250.690555 and −231.429584 (maximum 5.16e−14). The signed opposition is robust, but continuous closure has measured finite label transport/interpolation/quadrature residual, and high spatial resolution is still needed. The weak residual is not charged to the physical viscous balance.

## Reproduction
From parent chronological archive, extract k5_history.py, nemesis_refine/opt09.npz, nemesis_refine/labels.npz and the original k48half.json and k64.json. Copy the present scripts to the same directory. Run:

```sh
python padded_donor_rate.py k48half.json padded48.json
python padded_donor_rate.py k64.json padded64.json
python conservative_gate.py k48half.json conservative48.json
python dense_rate.py k48half.json dense_rate48.json
python summarize_padded.py
python summarize_dense_rate.py
python plot_rate.py
```

## Completion: both full records

Second record whole weak plane C eigenvalues: N48 dt/2 width .13 (−0.207698,−0.107840), width .25 (−0.164391,−0.072414); N64 width .13 (−0.303577,−0.205604), width .25 (−0.226835,−0.133639). Both trap and Simpson negative on both grids/widths, same inherited fixed directions. All individual maximum fixed-axis integrated native-to-padded corrections are <.00358 (N48) and <.00197 (N64). Instantaneous maximum individual strain field error can be as large as .401, despite total closure. The initial result survives independent product padding; it refers to the specified two cubic source partitions. This is stronger than two diagonal signs, not a result for an arbitrary rotating weak plane. Second record padded B's own trace 6.141165 at N64, C 3.775372, A −.005918. The near-zero A remains REFINE.

For B's own instantaneous stretching score in the second record, the endpoint increase is +39.12205 (64³); +756.95302 receiving ω factors, −720.73330 donor strain change, +2.90232 residual. N48 dt/2: +33.07223 = +794.61049 −764.92613 +3.38787. Large signed opposition persists on both grids; absolute cancellation residual is much larger relative to the small net than relative to the separate terms, hence quantitative rate closure REFINE. The exact two-time endpoint conventions give +711.76648 −672.64443 (64) and +741.53847 −708.46624 (48); this is exact algebra for the saved material values, not a replacement for continuous rate quadrature. Across the short interval .4→.475 at N64, +22.75374 = +272.72167 −249.82752 −0.14042, consistent with the 48 dense control's signed opposition, not convergence of late net magnitude.

Completed 24+23 padded archival nodes and 32 dense rate nodes. Padded field-size comparison ≤1.4211e−14, summed tensor error ≤1.1192e−13, archive G error ≤9.77e−15, exact algebraic time increment ≤1.1014e−13 (dense ~5.2e−14 integrated). The independent conservative-rate and uniform-translation gates passed at t=0 and .475. The finite continuous-time residual, finite label transport, changing local frame, late spatial/projection errors and dependence on source partition remain explicit. No claim that a universal monotonic braking law, singularity exclusion, or an intervention follows. PASS: algebra and padded finite-mode attribution in specified planes. REFINE: continuous derivative closure and late field amplitudes. OPEN: global regularity, unbounded number of regenerations, pressure/viscosity split of the donor-strain feedback. No use of ¾D₃.
