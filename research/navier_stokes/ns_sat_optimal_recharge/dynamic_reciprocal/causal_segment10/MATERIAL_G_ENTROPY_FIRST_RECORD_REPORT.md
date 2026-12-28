# Material G entropy first complete record — read-only numerical result
Workflow [52352219260](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52352219260), matched job 161923983859, code source 121376a352501791d438e16938dbe9121a33f990. All 45 original archived sample hashes verified. Matched artifact id 18073777894, ZIP SHA256 32f2ffa42466d4cf9ae6efe80c66dac00b493ecc6c9d083b86cf990b586bbf03 downloaded and independently verified; full JSON (all rows and prefixes) preserved as material_G_matched_full.json.

Original unforced NS periodic/Galerkin datum, ν=1e-8, b²=42633.23235352 exact from initial rational Fourier convolution, b=206.47816435042228 frozen. Reconstructed first sample gives g2=42633.23235351999. Accepted first doubling t=.06079715862989426. No new evolution.

## Direct strong sources and actual entropy tangent
Primary sparse Simpson integrated contractions:
- pressure Hessian −0.872916281172958
- pressure acceleration −48.912528755354394
- nonlinear deformation +51.87174074670469
- mixed viscous term +1.6145454771569325e−7
- radial D_G +8.05942298151165e−7, angular D_G +1.6947379003404707e−6.
Full material PDE vector relative residual at all 15 primary samples ≤2.4268e−16 (spatial control 2.4931e−16), full tangent calculated using untruncated physical RHS on each polynomial snapshot. Native Galerkin correction separate: integrated +2.69880452617e−11 in Simpson, terminal point correction +1.5886e−8 and native vector residual .0048215. Scalar entropy tangent versus flux derivative maximum absolute 9.190819e−6, strong-sum vs flux max 9.209708e−6, quadrature errors retained. At last primary sample: Jrate=105.450873446, Hessian −6.8599860, pressure acceleration −1212.97284165, nonlinear +1325.2837350, mixed visc +1.1483179e−5. Instantaneous Jrate began −6.794460643, positive by .010 (+.601923739); this is not universal damping.

Spatial cross-lane max normalized sampled flux discrepancy 1.3453360e−7, strong source sum 2.3972e−9, Jrate 1.3452677e−7, full tangent 1.2826e−9; dt/2 comparable maxima ~1.8e−12. These are native snapshot comparisons, not rigorous interval certification.

## J prefix and quadrature disagreement
J=∫(mean T_G:∇ψ−D_ang)dt. Exact continuum identity J=Δ mean Φ+∫D_rad. Primary ΔΦ=2.086254778537892. Direct 15-node Simpson J=2.086294136287626, endpoint+radial=2.086255584480190, closure +3.85518074357e−5. Trapezoid J=2.092399610155749, closure +.00614402447690. Simpson half-lane J=2.086294136288136, N352 spatial=2.08629415497055. Good lane comparison does not fix sparse time quadrature. No strict time-integral PASS.

Observed Simpson J/[ν²(logX)^(1/3)]=2.357402376779791e16; trapezoid=2.364301240347366e16. Sampled cumulative trapezoid J is negative through .015, positive by .020; all actual prefixes preserved (no reset). Positive first-record J is not an asymptotic lower or upper bound.

## Original pressure-memory ledger
Dense accepted first-record Rsharp=−81.57519644879945 retained unchanged (from earlier 438-node matched replay). Sparse material-linked Simpson Rsharp=−81.5738957987763, ratio −154.90997817580822; do not substitute for dense. Provisional pressure-cost ∫a w||grad p||²/M=.14787076433309126, κ_new=41.34729061ν³ only diagnostic, no independent certification. Subtracting 2κ_new/(3ν) times this cost is of order 4.076e−16; below standard double precision when combined with Rsharp. Preserve R_net separately labeled provisional; no theorem or accepted new ledger from it.

The four source contractions and exact material equation are validated on actual Fourier snapshots to the stated numerical accuracy. The proposed global bound for J remains open. Global NS regularity remains open. No 3/4 D3 debit and no further simulation.
