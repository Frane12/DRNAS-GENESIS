# Frozen t=0.03: joint donor–test Fourier tails

Status: exact algebraic error splitting; numerical float64 pilot on the original hash-pinned N320-primary and N352-spatial fields, **not an interval certificate, not a PASS of the 5e−7 gate**. No new evolution, masks, constants, or field changes. Reference [original spatial audit](../combined_audit/spatial.py) and [boundary quadrature](BOUNDARY_QUADRATURE_AUDIT.md).

## Exact adjoint pairing and truncation certificate design

On the periodic cell with normalized spatial means, P is the Leray orthogonal projection (P₀=I), Q=I−P. For capped donor Y=proj_{|v|≤c}G and fixed masked tests V,W,

\[
\mathcal L(Y)=\langle PY,V\rangle-\langle QY,W\rangle
=\langle Y,D\rangle,\qquad D=PV-QW.
\]

An orthogonal Fourier cutoff Π_L commutes with P,Q. The omitted contribution is exactly
\[
\mathcal L(Y)-\langle\Pi_LY,\Pi_LD\rangle
=\langle(1-\Pi_L)Y,(1-\Pi_L)D\rangle.
\]
Its absolute value is at most R_Y R_D, with each tail norm enclosed by Parseval. The projected test has orthogonal components, so one usable upper bound for R_D² from local integrals is
\[
\sum_{B\in\{V,W\}}\big(\|B\|_2^2-\|\Pi_LB\|_2^2\big).
\]
For rigor, use upward-rounded upper norm and downward-rounded retained energy, not cancellation of approximate values. If the cutoff contains the entire exact Fourier support of G, the Y tail is also minus the tail of G−Y; the alternative total squared norm is ∫(g−c)₊². Take the smaller valid enclosure, including the gradient bound from the preceding note. With verified Fourier coefficient enclosures use signed finite-mode pairing and its arithmetic error separately from tail and mask quadrature. This does not differentiate the masks, and no global projected donor pointwise reconstruction is required. No new dissipation is used.

For original high-B mask H and T=(1−H)·speed, the extreme donor expression is (H+T)·full−H·low−T·cap. The radial V,W are (e·u)ρ and (ρ·u)e with ρ=1_{g>F}∇g/(b+g). Angular V_j=⟨B^a_j,u⟩, W=Σ_j u_j B^a_j; multiply each by its corresponding H or T before the projection. The full donor G is bandlimited; the capped donors need tails. The other viscous contractions and masks from the original audit retain their own enclosures and gates. This is not permission to fuse individual audits.

## Pilot on unchanged fields

Downloaded the two public [original release archives](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-accepted-first-doubling-52281715495); verified each ZIP and the selected Fourier-field SHA256 against original pins. Original μ=ν=10⁻⁸, full norms, t=0.03, F=264.75876421414864, b≈206.47816435, low cap 242.28256033344974 and upper cap 307.9599144308995. Both lanes measured at common quadratures n=480 and n=672, with native periods (3,4,2) and normalized forward real FFT. Retained cutoff |k|≤L uses actual physical frequencies. The discrete projector uses the original collocation zero derivative at Nyquist; the continuum coefficient enclosure is still missing. Results of the discrete Fourier pairing were checked against inverse-FFT pointwise contraction to absolute 1e−10 in all cases. For the omitted tail the signed discrete inner product obeyed its product of tail norms, as expected.

Primary lane (spatial lane matches to the displayed precision):

| n | active high-B nodes | low donor radial | low donor angular | signed radial tail (L=300) | radial product bound, discrete L=300 | old donor-tail × whole-test bound |
|----:|----:|----:|----:|----:|----:|----:|
|480|960|0.18467684739521|−0.00053666236745|+1.50089069557e−4|1.24372662511e−3|1.16887750661e−2|
|672|672|0.04630190626429|−0.00009186435008|−4.21732899364e−5|3.85674666137e−3|1.03540804766e−2|

At n=672,L=300 the angular product bound is 6.55050e−6 and the signed discrete angular tail is −5.83440e−8. The T mask on g>F has no sampled nodes on either common quadrature; this is not a continuous empty-set certificate. The radial test therefore dominates the present cap tail budget. The tail product is tighter but still far above 5e−7; even the signed discrete radial tail has magnitude above that gate. The change across the two common grids is much greater than the inter-field differences. This identifies the quadrature and mask sensitivity, not new physical evolution. In particular it would be incorrect to certify the 3D integral based on the excellent common-grid inter-field agreement, or to assume the remainder is small from a low Fourier cutoff.

Next certification task: retain the original mask geometry, use validated cut-cell quadrature for both local squared norms and retained Fourier coefficients, then bound the paired high-frequency tail (possibly with shellwise estimates). Use separate arithmetic bounds, same fixed cutoff across lanes, and the unchanged original threshold. The pilot neither asserts all continuum signs nor supplies a sufficient numerical error budget. The original FAIL and all prior accepted trajectory evidence remain unchanged.

## Replay
`frozen_tail_pairing_pilot.py` and `frozen_tail_pairing_pilot.json` contain the full discrete measurement. Name the original ZIPs primary.zip and spatial.zip; run `python frozen_tail_pairing_pilot.py 480 672` with NumPy/SciPy. It writes pilot.json. The script rechecks archive and field hashes. Archived results include all cutoffs, both lanes, individual radial and angular pairings, actual signed discrete tails and the two norm bounds.

Global regularity and the log-log upper remain open. No ¾D₃ spent.
