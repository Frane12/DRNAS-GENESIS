# Transverse orientation regeneration: exact quotient and ownership

Let w=omega, w_i=partial_i omega, A_ij=partial_j u_i, q=S omega, L=D_t−nu Delta. Differentiate Lw=q:
L w_i=partial_i q−sum_j (partial_i u_j) partial_j w=:l_i.
No commuting the material derivative through a gradient without this transport commutator.

Fix a_*=1 in the native vorticity-squared units before evaluating snapshots (or any positive fixed physical constant for an analytic identity). a=|w|²+a_*, b=w·w_i, F_i=|w_i|²−b²/a. F_i is nonnegative, and complementary b²/a gives exact full gradient norm. F_i includes a_*/a times longitudinal gradient, so NOT equal to pure orientation energy. No time-varying regularization or normalization.

Product laws:
La=2w·q−2nu|grad w|²;
Lb=q·w_i+w·l_i−2nu grad w:grad w_i;
L|w_i|²=2w_i·l_i−2nu|grad w_i|².
For b²/a the exact parabolic chain rule is
L(b²/a)=2b La_b/a−b² La/a²−2nu/a |grad b−(b/a)grad a|², where La_b denotes Lb.
Thus
L F_i=2(w_i−b w/a)·l_i−2b/a(w_i−b w/a)·q
−2nu|grad w_i−(b/a)grad w|²+2nu/a|grad b−(b/a)grad a|².
All signs and cross terms retained, positive last term must stay. No extra dissipation budget or monotonicity. Integrated spatial diffusion vanishes on the full periodic domain (or under justified decay on R3). This regularized storage provides a genuine fixed-parameter temporal diagnostic once evaluated on full histories. Current numerical extension instead measures pure geometric splitting at actual snapshots; it does not yet evaluate the full L F_i.

Pure split on fixed rho≥epsilon=1/16, rho=|omega|²/Z: for any vector z=partial_i omega or partial_i partial_j omega,
|z|²=(omega·z)²/|omega|²+|omega cross z|²/|omega|².
On complementary rho<epsilon retain full |z|²; never divide there. Norm shares and exact signed centered contribution 2nu²/Z (v−B)|Hess omega|² sum back to original source. Centered cov high Hess split may be negative or positive; no absolute values or fresh physical cost. Direction high fraction is measured by transverse gradient majority, also by disjoint density bands. Positive stretch, positive centered forcing and net-J regeneration overlap are diagnostic masks, not additive ledgers and not tracked fluid particles. Numerical endpoint comparisons alone do not prove causal cost of regeneration; continuum temporal and material correspondence unresolved.

Code updates full_centered_fisher.py; use Npad>4K with independent nonlinear quadrature (e.g. N448 600/640) and no additional cutoff. No extra heavy run yet, prior R2 and continuation jobs remain priority.
