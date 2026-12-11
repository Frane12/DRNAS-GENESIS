# Bridge toward the small critical norm — 11 Dec 2026

Same unforced three-Gaussian datum, A=.2, nu=.08, kappa=.5. Reopened conversation archive DRNAS_signed_spectral_T16.zip. Added direct source bound at order n>=2 using p=h+l: bound B(p,p) by min(old bound, signed B(h,h) norm + 2 symmetric mixed norm + quadratic correction norm), where l is bounded by the previous direct Duhamel affine enclosure. This is a valid additional upper bound by bilinearity, not signed cancellation in every higher term. At h=.02 and target 4.2, matched original/modified traces are identical: order 2 prefix 1.84, X=.13109746479301; order 3 prefix 1.78, X=.12867728053079. All 362 rows independently pass strict rational scalar audit. No improvement over prior local signed fine-step record 1.87. Native Core not run.

Three new periodized nonlinear Fourier-Galerkin RK4 controls to 6.4, dt=.04, same Gaussian Fourier data, strict 2/3 spectral mask:
N32 L12 crossing .16 between 4.04 and 4.08, X(4.8)=.14611627565877805, X(6.4)=.122668525662949.
N40 L16 crossing between 4.20 and 4.24, X(4.8)=.14929352171404642, X(6.4)=.12584362115002193.
N48 L20 crossing between 4.24 and 4.28, X(4.8)=.15040860242796514, X(6.4)=.12695948048888217.
Domain and mesh vary simultaneously; no isolated domain convergence, no rigorous discretization or periodization bound. Two additional attempted runs did not return results within execution budget. These are sample brackets, not certified continuum crossings.

Correct sufficient small-data exit under symmetric comparison: chi^-1(p(T))+X(T)<2nu, with exact reference upper bound, rigorous contiguous R3 certificate and local smooth continuation hypotheses. Indeed X_solution'+(nu-X_solution/2)D_solution<=0. The numerical margins at 4.8 and 6.4 on L20 are ~.00959 and ~.03304, not rigorous endpoint budgets. Target 4.8 or 6.4 is preferable to 4.1 but neither certified. Next: signed full reference plus rigorous Fourier tail enclosure, then a posteriori residual control and endpoint norm. Arbitrary-data R3 UNKNOWN.

Conversation reproduction archive DRNAS_bridge_T64_review.zip SHA256 e423dd46e9e35ff7a87397880f9a21c40669ff65331f12e4ef56c8f2eeb62317, CRC pass, 16 files, includes exact code, four scalar traces, independent audit and three DNS traces. Binary not uploaded to repo. No runtime, workflow or main change.