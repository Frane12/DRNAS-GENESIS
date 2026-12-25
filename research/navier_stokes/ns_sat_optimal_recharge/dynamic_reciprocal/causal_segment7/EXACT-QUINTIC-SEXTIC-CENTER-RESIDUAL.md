# Exact quintic and sextic center and full residual

Same original strongest periodic solenoidal seed, ν=1/46750, no physical restart. Complete Fourier Taylor coefficients from projected Navier-Stokes recursion a_{j+1}=[P N_j−ν(-Δ)a_j]/(j+1), all generated frequencies. Both exact finite center degree5 and degree6 independently verify: all residual coefficients n<d exactly zero; R_d=−(d+1)a_{d+1}; exact global H_n=(n+1)Z_{n+1}/2 at n<d by independent Fourier quadratic enstrophy coefficient; all P,D,H and derivatives computed rationally. P uses raw nonlinear N because Au solenoidal; projection drops in spatial pairing exactly, not by numerical omission.

The outputs store actual |k|₁ support radii, all modes, exact componentwise Re+Im derivative moments and their integer ceilings:
degree5 a₅ m0..4 [3604,21607,137820,929091,6583860], radius17; first residual 3300 modes radius20.
degree6 a₆ m0..4 [13445,90334,644020,4842034,38199295], radius20; first residual 4826 modes radius23. Degree6 highest residual n12 has23810 modes radius40. P degree18,D degree12.

These are exact finite polynomial approximants and exact full residuals, not claims of convergence of t-Taylor for arbitrary smooth initial conditions. A new certified local interval requires actual analytic norm bootstrap and derivative residual correction. Previous pointwise signs cannot be reset. No D₃ reserve charged and no actual physical energy identity replaced by approximate residual.

Useful moment-based analytic weighting (exact): if 0≤r=|k|₁≤R, positive Taylor terms give
 e^{σr} ≤ Σ_{l=0}^{m−1}(σr)^l/l! + (r/R)^m[e^{σR}−Σ_{l=0}^{m−1}(σR)^l/l!].
Hence ℓ1 exponential norm of center terms can use m=4, shifted D1 moments m=3; residual m=3. This sharpens upper bound e^{σR}D0 without losing any physical signed term; applies only to approximation-error norm. Use rational exp upper bound. For Gronwall exponent round L upward to a simple rational or integer first to avoid expensive giant denominators.

Action provenance https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51820206611. Both jobs succeeded.
