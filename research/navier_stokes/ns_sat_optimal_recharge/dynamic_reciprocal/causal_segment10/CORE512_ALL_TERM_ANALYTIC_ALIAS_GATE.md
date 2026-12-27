# Uniform finite-field analytic integration gate for all 7+5 leaves

Derivative degree is componentwise Fourier coordinate radius K, not radial bandwidth. At a frozen real trigonometric polynomial u with K finite, omega=A derivatives preserve K. Let rho=|omega|²/Z, d=|grad omega|²/Z, j=omega·q/Z, q=S omega. Then rho,d,grad rho,Hess rho have radius 2K; j has 3K; q and q−p omega have 2K. Positive epsilon fixed as original. All physical coefficients p=P/Z, m=A/Z and k=p−nu*m can be computed exactly rationally from rational frozen Fourier modes, without pressure if this specific spatial ledger is the target. For every fixed finite mode datum, Z>0 and rho bounded by a rational R from mode l1 sums. No assumptions on its future modes, or replacing full NS by Galerkin.

## Exact support and denominator table

Use log r−log eps for b. Seven spatial components (six independent plus sum of five viscous leaves) as archived with both Qsp and QKsp weights:
1. Centered stretching variance: numerator |q−p omega|²/Z, degree 4K. Multiply by b−C0 or b−B.
2. Directional: 2h²/r, h=j−k rho, numerator degree 6K.
3. Mixed div FJ: omega·div FJ degree 3K; multiply by b−C0 or b−B.
4. Mixed gradient q: grad omega:grad q degree 3K; scalar B,C0 coefficient, no nonpolynomial weight in contraction.
5. Weighted strain: grad omega:(grad omega A_mat) degree 3K; multiply by b+B.
6. Fisher strain: r grad(log r)·S grad(log r) = grad rho·S grad rho/r, degree 5K.
7. Fisher viscosity total is exact sum V1..V5, never a second independent debit.

Five actual viscous components:
V1=(b+B)|Hess omega|²/Z: numerator degree2K.
V2=r |Hess log r|² = |Hess rho|²/r − 2 Hess rho:(grad rho⊗grad rho)/r² + |grad rho|⁴/r³. Degrees 4K,6K,8K. Full signed expansion, not three separate allocations.
V3=d Delta rho/r−d|grad rho|²/r², or −grad d·grad rho/r. Degrees 4K,6K,4K. Exact periodic integration by parts.
V4=d|grad rho|²/r²: degree6K.
V5=d²/r: degree4K.
Retain all original numerical coefficients and viscosities. The scalar normalizers B=<rho b> and C0=<rho−eps b> have logarithmic numerator degrees at most2K. All these statements are exact support inclusions including complete products: no aliasing/truncation of products.

## Uniform analytic tails

a=eps+R/2, b0=R/2, S=sqrt(a²−b0²), q0=b0/(a+S)<1, x=2rho/R−1. For 1/r Cheb degree m expansion tail delta1=2 S0/S. For 1/r², delta2=2a S0/S³+2 S1/S², with M=m+1 and S_j=sum_{n≥M}n^j q0^n.
For 1/r³ differentiate the 1/r coefficients twice at fixed b0 and divide by2. The n≥1 coefficient is
(-q0)^n[(3a²/S⁵−1/S³)+3na/S⁴+n²/S³].
Thus delta3≤(3a²/S⁵+1/S³)S0+3a S1/S⁴+S2/S³.
All differentiations are uniformly convergent on a neighborhood a>b0. Exact positive tail sums:
S0=q0^M/(1−q0).
S1=q0^M[M/(1−q0)+q0/(1−q0)^2].
S2=q0^M[M²/(1−q0)+2M q0/(1−q0)^2+q0(1+q0)/(1−q0)^3].
Log tail delta_log≤2 S0/M. Rational upper q0<1, lower S>0 yield exact rational tails. Constant term log((a+S)/(2eps)) must be enclosed separately when quadraturing the polynomial coefficients symbolically; for grid-versus-integral error it cancels because the polynomials are exact integrated. R=0 only if rho identically0, impossible positive Z; the trivial constant-rho case can also be handled directly.

For each numerator polynomial W of degree dK (d≤8) and factor F, replace F by its degree m polynomial in rho. Any grid N>2Km+8K integrates the product exactly, so difference between true continuum average and exact mathematical grid average is ≤2||W||∞ delta_F. Norm bound ||W||∞ is computable by finite Fourier component l1 sums or exact product convolution. Scalar normalizers B,C0 have same bound with their own numerator; error of a product aB*X is |aB_grid|*|X_grid−X|+|X|*|aB_grid−aB|, and such exact product-error accounting applies to all leaves containing centering constants. Signed continuum values retain their algebraic identities; only certification error uses absolute norm bounds. The user thresholds remain unchanged.

This is a finite-field, exact-arithmetic quadrature prescription for all 11 independent physical leaves (and seventh aggregate), not a claim that existing grids passed. Since q0→1 with large R/eps, N may be huge; no uniform computational work limit across arbitrary field concentration. Must independently enclose actual arithmetic and separately preserve baseline FAIL labels. Actual V3 representative proof and low-grid causal replay are in adjacent archives. Nothing here gives future higher derivative bounds, singularity exclusion, or extra viscous budget. ¾D3/JE preserved.
