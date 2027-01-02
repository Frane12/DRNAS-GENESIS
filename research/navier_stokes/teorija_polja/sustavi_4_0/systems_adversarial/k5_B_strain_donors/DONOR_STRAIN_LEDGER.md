# DRNAS – local stretching and its nonlocal vorticity donors

FIZIKA FIRST. One evolution, three simultaneous components. Global regularity OPEN; reserve ¾D₃ untouched. Parent: 38bb4490f40c691fc754364168b819cb4d766fbf.

## Exact whole-space mechanism

For a smooth unforced solenoidal finite-energy NS evolution on R³, assume sufficient integrability for the displayed integrals on each smooth prefix. Write w = curl u, S = sym grad u. The solenoidal Biot–Savart inversion determines the velocity from w (no nondecaying harmonic background). Define the linear operator Bf = sym grad curl (-Δ)^(-1) f, also on non-solenoidal f. It acts on the solenoidal part of f, but the decomposition below does not require each masked source to be solenoidal. Take a nonnegative smooth partition Σμ_j=1, and D_t μ_j=0. Then

S_j = B(μ_j w),  Σ S_j = S.

For any material receiver R,
G_R = 1/2 ∫_R w⊗w,
G_R' = Σ_j M_Rj + ν∫_R sym(w⊗Δw),
M_Rj = ∫_R sym(w⊗S_j w).

Here sym includes the factor 1/2; all six components are retained. The trace of M_Rj is the signed local stretching supplied through the spatial velocity-gradient inversion of the labelled vorticity. A positive contribution from an outside-source label does not mean vorticity has materially crossed the receiver boundary. Nor is M_Rj kinetic pressure work, pressure-source age, or the causal effect of deleting a donor and evolving a different NS solution. None of these terms can be added to the earlier total as a second supply.

The donor dynamics are exact in the smooth whole-space setting:
(D_t−νΔ)S_j = B[μ_j S w − ν(Δμ_j)w −2ν Σ_k (∂_k μ_j)(∂_k w)] + [u·grad,B](μ_j w).
All mask derivative terms cancel in the sum; the commutators sum to [u·grad,B]w, which must not be dropped. Summing recovers D_t S = −S²−Ω²−H_p+νΔS (full pressure, no independently evolved donor fields). On any fixed material receiver,
D_t(w·S_j w)=2(Sw+νΔw)·S_j w + w·(D_t S_j)w.
The sum, using Ωw=0, is the exact familiar D_t P = |Sw|²−w·H_p w + viscosity terms. The two w factors use the same physical w, not w_j.

For f supported at distance ≥d from x, the symmetric Biot–Savart kernel is
Bf(x)=−3/(8π) ∫ [(f(y)×r)⊗r+r⊗(f(y)×r)]/|r|⁵ dy, r=x−y.
The first derivative of the numerator cancels under symmetrization. Its operator norm is at most 3|f(y)|/(8π|r|³), since r and f×r are perpendicular. Cauchy–Schwarz yields
||Bf(x)||op ≤ (sqrt(3)/(4sqrt(π))) d^(−3/2)||f||₂.
This controls separated spatial donors with finite enstrophy, not all material labels or near co-concentrating donors. Also ||Bf||₂ ≤ ||f||₂/sqrt(2) by the Fourier symbol and orthogonal projection onto k^⊥. Neither estimate excludes a singular history. Material source labels are not necessarily physically separated after deformation.

## Numerical experiment design

Exact same periodic K5 opt09 input field, ν=.0001, original Sobol receiver labels (sharp A, B and C), original accepted step sequence and record crossings of the chronological archive; 48³ dt=.005, 64³ dt=.01. Keep entire history from t=0. Reconstruct velocity and particles with original RK4 and cubic periodic interpolation. Transport complementary smooth source labels using the existing semi-Lagrangian method; quantify their volume drift. The donor fields are reconstructed linearly on the same resolved modal space, by curl of the masked Fourier transform times inverse |k|² and symmetric gradient. Mean zero velocity and exact Fourier integer cutoff. The same full w appears in every contraction.

Controls: original radial soft masks, multiplied initial width by 0.6 and 1.6; additionally two smooth nested cubical source partitions (transition half-widths .13 and .25) matching the actual inner/outer cubes more directly. They remain soft tracers, not exactly sharp characteristic functions. The cubical controls are sampled at the earlier .025-spaced checkpoints and record crossings (compare Simpson and trapezoid). Radial controls use every accepted RK4 endpoint. Pointwise and tensor closure are checked independently; the original sharp particle G is replayed at every archive checkpoint. Spatial convergence of the late 3DNS and exact material quadrature remain REFINE.

## Findings (cubical source labels; numerical)
The initial eigenvectors of B_R=G_R' are held fixed over each record, not rotated to optimize each source separately. Two initially declining directions (inherited increments about -0.62, -0.60) in the first record grow by its end. First-record outer source C acts constructively along the strongest inherited direction (+2.49920 at 48³ dt/2; +2.50705 at 64³), but brakes the two weak initial directions (−0.18780,−0.17134; −0.18879,−0.17793). B's own source-labelled vorticity supplies +0.56688,+0.58904 and +0.56547,+0.59408 to those two directions, respectively. On the full receiver the C tensor is indefinite (two strictly negative eigenvalues and one positive); B tensor is positive definite.

In record 2, the B receiver has positive inherited growth along all three directions. Under the .13 cubical control:
- 48³ dt/2: trace A +0.031653, B +6.015788, C +3.826558; sum +9.87400.
- 64³: trace A -0.005885, B +6.144395, C +3.772109; sum +9.91062.
Thus the original small core's trace contribution changes sign between meshes when near zero; REFINE, no definite sign. Around 62% of the second-record trace is attributed to B's own source label, around 38% to C, on this family. C's second-record contribution on the *same* three fixed inherited axes at 64³ is −0.28379,−0.22670,+4.28259; B's is +2.34715,+2.25975,+1.53749. At 48³ dt/2 C is −0.18362,−0.13156,+4.14174; B is +2.48571,+2.32995,+1.20012. Same pattern with .25 transitions and trapezoid integration. C is indefinite while B is positive definite in both records on both grids. B's own source is necessary to the measured weak-direction balance *within this additive decomposition*, not proof that deleting that region from initial data would remove growth. Source shape matters: the original broad radial labels overlap the sharp A/B/C receiver regions substantially. Their assignment of source signs and relative shares is different, so no unique numerical donor fraction independent of the partition is claimed.

The sparse cubical integrated full B stretch agrees with the prior dense ledger (~9.91323 on 64³). All source contributions are signed, not independently maximized, and the previous pressure result concerns curvature of the material Gram, not this first derivative. This distinguishes the origin of stretching from flux of enstrophy, and from the effect of pressure on its subsequent evolution.

## Reproduction
From the parent chronological archive, keep k5_history.py, nemesis_refine/opt09.npz, nemesis_refine/labels.npz and k48half.json/k64.json in the same folder as the scripts. Run:
```sh
python donor.py k48half.json donor48half.json
python donor.py k64.json donor64.json
python donor_cube.py k48half.json cube48half.json
python donor_cube.py k64.json cube64.json
python make_report.py
```
For the code, source-label masks are advanced independently from the full velocity RK4 only as passive diagnostic tracers; no source field is evolved as an independent NS solution. A product evaluated on the native collocation mesh and projected to the retained modes may contain individual mask-product aliasing; it cancels in the sum but numerical accuracy of individual donor attribution requires separate refinement. Two transition widths, two grids and two quadratures are therefore sign controls, not exact continuum certification.

The next sharply defined test is the material derivative of each donor contribution, with the commutator and all mask derivatives, and independent higher-resolution verification of near-source label transport. That reveals how the B material vorticity recreates its own constructive strain while C strains mostly a different direction. An infinite regenerative loop remains OPEN.

## Completion audit
All four replay runs completed two full records: 108 + 63 dense radial nodes and 24 + 23 cubical nodes (218 total observations with repeated archive times across controls); maximum field/tensor closure 1.164e−13, archive G discrepancy 9.77e−15. Maximum absolute source-volume drift 2.87e−5 radial, 0.001586 cubical. Broad radial labels at 64³ in record two give traces A +0.290766, B +2.614933, C +7.007529; C contributes positively even along both weak directions because this broader C tracer includes substantial vorticity originally inside B. The total +9.913227832 matches the previous dense stretching ledger. The smaller and larger radial widths yield the same total, but different attribution. This is the intended mask-dependence control, not conflicting evolution. PASS (discrete partition/trace reconstruction and exact identities); REFINE (physical donor amplitudes and late pressure/velocity continuum accuracy); OPEN (global regularity).
