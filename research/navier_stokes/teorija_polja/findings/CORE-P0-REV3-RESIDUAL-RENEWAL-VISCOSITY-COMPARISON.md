# P0 REV3.12 — numerical comparison of residual renewal and viscosity
16 Dec 2026. Start/prewrite HEAD e157edd1a9611a774b8654ccd8b0ed9855f9a993. Targeted time-dependent control of REV3.10/11, not a new independent full-3D campaign or R3 proof.

## Method
Actual unforced periodic NS evolution of b=(cos(2y),cos(x),-sin(x)+sin(2y)), independent of z (2D3C invariant subclass of 3D NS), 2pi box, normalized spatial means. Cutoff Lambda=.5 includes all nonzero modes. FFT Galerkin with strict componentwise |kx|,|ky|<N/3 dealiasing, Leray-projected Lamb force N_b, classical RK4, T=2 in nondimensional reference units. C=curl. At every accepted endpoint compute the optimal monic quadratic p(C)=C²-alpha C-beta I, R=p(C)b, D=||R||², rho=D/||C²b||², A=2<R,p(C)N_b>, V=2nu||CR||². Independently integrate signed A and nonnegative V by trapezoid; balance D(T)-D(0)=int(A-V). This is a fixed-filter control without complete doubling records or threshold resets.

## Executed results
| nu | grid N² (z-invariant) | dt | int A | int V | D(2) | balance residual |
|---|---:|---:|---:|---:|---:|---:|
|.01|24|.004|25.2061007164|2.9332053332|22.2727869633|-1.08420e-4|
|.01|48|.004|26.3374638794|3.5297665611|22.8075821239|-1.15194e-4|
|.01|48|.002|26.3373518973|3.5297409734|22.8075821256|-2.87983e-5|
|.01|96|.002|26.3580208441|3.5436521368|22.8143399024|-2.88049e-5|
|.1|24|.004|4.3529533952|2.3080992717|2.0448645493|1.04258e-5|
|.1|48|.004|4.3530303732|2.3081741167|2.0448666824|1.04259e-5|
|.1|48|.002|4.3530360514|2.3081719755|2.0448666823|2.60647e-6|
|.5|24|.004|.2210660152|.2199624457|.0011110204645|7.45091e-6|
|.5|48|.004|.2210660154|.2199624459|.0011110204645|7.45091e-6|
|.5|48|.002|.2210716173|.2199624596|.0011110204646|1.86277e-6|

At finest respective grids the damping/renewal ratios are 13.4443%,53.0244%,99.4983%. For nu=.5 the signed instantaneous A-V crosses from positive to negative at t~.404924 (linear interpolation between endpoints); peak sampled D=.06052083591, final D=.00111102046, a 98.164% decrease relative to the peak. For .01 and .1 no positive-to-negative crossing observed by T=2. Y(0)=5; final Y respectively 6.5075039179,1.5076516597,.1376482928: residual growth does not imply enstrophy growth (middle case). No completed doubling inferred.

At .01, 48->96 same dt changes D(2) by ~.0296%, int V by ~.394%; 24-grid is appreciably underresolved. At .1 and .5 the endpoint grid differences are much smaller. At fixed 48 grid halving dt reduces the integrated balance defect by about four, consistent with trapezoidal quadrature; not an interval certificate or proof of time evolution convergence uniformly across all records. Max sampled residual/test orthogonality error 3.667e-14.

Local executed script SHA256 e02df9e0f2a8a0b8a61860c2c1ea76e5f71352355aa19fa1bc073f7158c62cdc, results JSON SHA256 18655b38d0a614a30f6cc87f7f1c460434bdc52568495270411b09f3df270778. Local files, not uploaded as code or artifacts. Reproduce using the method and parameters above.

## Scope and next priority
This numerical comparison directly distinguishes regeneration, damping and enstrophy on one simple periodic initial family at three viscosities. It neither proves eventual damping for the low-viscosity case nor a universal normalized rho bound. The previous R3 final-ascent criterion is not evaluated here; actual record-history diagnostics with fully 3D states and matched grid/dt remain needed. No new GitHub Actions run dispatched; current run/job/artifact statuses not freshly enumerated in this targeted comparison. Existing 18 RAW08 interior windows unresolved. Next: extract these same signed integrands on existing complete accepted-step record histories (if archived fields suffice) rather than repeat the control. Global R3 OPEN.
