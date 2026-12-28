# Larger acceleration and speed thresholds with a finite joint cost

This is an alternative to the original gates in [DYNAMICS](DYNAMICS.md). It requires no additional dissipation. Use its notation on ℝ³, fix positive dimensional constants $F_0,H_0,K_*,\Lambda_*$, and set
$$
 z=1+Z/Z_0,\qquad a=(U_0/U)^\delta,\qquad 0\le\delta\le1/4.
$$
Stop at zero velocity if attained. On all preceding smooth prefixes use
$$
 F_1=a F_0\frac{z^{1/2}}{1+(\log z)/6},\qquad
 F_2=a F_0 z^{3/2},\qquad
 H_c=a H_0\frac{z^{1/2}}{1+(\log z)/8},\qquad
 K_0=a K_*,\quad \Lambda=a\Lambda_* .
$$
All base constants may be multiplied by a fixed dimensionless factor. The sizes are at least the old ones, since $1+x\le e^x$, and $F_1\le F_2$. Signed residuals are **not ordered** by this observation. The tensor is nonlocal.

**Claim.** With this one choice of all five thresholds, $\int_0^t C_\eta$ is bounded on every finite horizon by the data, horizon and fixed parameters alone. Consequently the logarithmic necessary lower price holds for the new $R_e$ as well. This does not give an upper on either residual.

### Proof

Use $p=6+\log z$, $p'=p/(p-1)$, $s=2p/(p-2)$. The norms of P and Q on $L^p$ and $L^{p'}$ are $O(p)$ uniformly for $p\ge6$. For clarity, Q has entries given by second derivatives of the Newton potential up to sign, a bounded identity term and smooth homogeneous Calderón–Zygmund kernels of degree −3 with spherical cancellation. Use the standard weak (1,1) theorem for these kernels and $L^2$ boundedness. Splitting the input at magnitude $\lambda$ and integrating the distribution bound for $|Qf|>2\lambda$ against $r\lambda^{r-1}d\lambda$ gives
$$
 \|Qf\|_r^r\le C 2^r r[(r-1)^{-1}+(2-r)^{-1}]\|f\|_r^r
$$
for $1<r\le6/5$. Indeed the large input integrates $\lambda^{r-2}$ up to $|f|$ and the small one integrates $\lambda^{r-3}$ thereafter. Duality gives the claimed growth. No endpoint $L^\infty$ estimate is assumed.

Write $X_1=G-Y_{F_1}$, $X_2=Y_{F_1}-Y_{F_2}$. These have lengths at most $\min(g,F_i)$ respectively. Interpolation gives $\|u\|_s\lesssim U^{(1-3/p)/2}Z^{3/(2p)}$. For the all-receiver part, $1/s+1/p=1/2$. Therefore
$$
 \|\mathcal T(X_1)\|_2^2
 \lesssim p^2 F_1^{2-2/p} U^{1-2/p} Z^{4/p}.
$$
The exponent of z after replacing $Z\le Z_0 z$ is $1+3/p$. The logarithmic prefactor is bounded by a constant times $p^{2/p}$. The net U exponent $1-2/p-\delta(2-2/p)$ is nonnegative.

For the bounded-gradient slow receivers, $1/s+1/2=1/p'$ and $\|u1_{|u|\le H_c}\|_p\le H_c^{1-2/p} U^{1/p}$. Thus the absolute cost is at most
$$
 C\Lambda p H_c^{1-2/p}U^{1/2-1/(2p)}Z^{1/2+3/(2p)}.
$$
The z exponent is $1+1/(2p)$ and again the remaining p factor is at most $C p^{2/p}$. The U exponent is $(1-1/p)(1/2-2\delta)\ge0$. Since $z^{1/p}\le e$, both bounds are $O_{data}(z)$. Variable powers of dimensional quantities in these comparisons can equivalently be applied to $U/U_0,Z/Z_0$ with the bounded powers of fixed units absorbed in constants.

On bounded-gradient fast receivers just use orthogonal projection in $L^2$,
$$
 \Lambda\int |\mathcal T(X_2)|\le
 \sqrt2\Lambda\sqrt U\,\|X_2\|_2
 \le \sqrt2\Lambda F_2^{1/2} U^{3/4} Z^{1/4}.
$$
This has z exponent $3/4+1/4=1$ and U exponent $3/4-3\delta/2\ge0$. The projection was applied before any receiver mask. This step explains why use of $L^{6/5}$ on this particular term would artificially limit the threshold.

Finally the mixed costs are bounded by $4\nu^2K_0^2 Z$ in the squared low norm and $2\nu\Lambda Z$ on the complementary bounded-gradient set. For $j=1,2$ exactly
$$
 \int_0^t a^j Z=\frac{U_0}{2\nu(1-j\delta)}
       [1-(U(t)/U_0)^{1-j\delta}].
$$
Use $\|L\|_2^2\le2\|\mathcal T(X_1)\|_2^2+2\|(1-k)V\|_2^2$ **before** the single Young payment. This proves the claim without requiring a positive lower bound on future U.

### Motion, cross-checks and scope

With fixed base parameters, $a'/a=2\delta\nu Z/U$. Add this to each of
$$
 (1/2-1/(6+\log z))z'/z,\quad
 (3/2)z'/z,\quad
 (1/2-1/(8+\log z))z'/z,\quad 0,\quad 0
$$
in the order displayed for the five thresholds. This gives their logarithmic velocities. The derivative of the angular and donor masks is exactly the one in DYNAMICS with these velocities. The signed difference of r and the opposite change of c cancel pointwise in time. No estimate on absolute surface variation follows, particularly when U is small. This proof partitions an instantaneous integral. The unmasked storage has no derivative of a threshold inside it.

As an independent fixed-exponent check, setting $p=6$ in the three pre-substitution estimates gives maximal z powers for $F_1,H_c,F_2$ of $1/5,3/8,3/2$ at fixed a. More generally the powers are $(p-4)/(2p-2),(p-3)/(2p-4),3/2$, approaching the first two half powers from below. The logarithmic denominators above pay the growing projection norms. Differentiating the displayed energy price gives $a^j Z$ and its initial value is zero. Its units are $[U]/[\nu]$.

Kinetic orthogonality also gives these gate estimates for a Tao flow with the same physical G. They pay none of its extra tensor. The unforced transfer and log-price argument still require the exact unforced dynamics. The alternative gates have no established one-sided sign advantage. The numerical comparison in this folder uses the original exponents unless explicitly labelled adaptive.
