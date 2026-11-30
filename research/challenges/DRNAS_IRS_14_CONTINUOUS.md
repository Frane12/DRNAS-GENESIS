# IRS-14 — one continuous all-time H1 barrier

## Goal and scope
No new physical equation. Same unforced mean-zero incompressible periodic 3D Navier–Stokes, normalized viscosity 1. Replace the interval bootstrap by one continuous supersolution proof on the entire nonnegative time axis. This is a sufficient criterion for a specified initial datum, not a general regularity proof.

Let z=exp(-t/2). Then t∈[0,∞) maps to z∈(0,1], with z=0 the infinite-time limit. Choose a finite solenoidal real reference U(z)=z² V(z), V a vector-valued Fourier polynomial in z. Impose U(1)=u0 exactly. A heat reference is a control candidate; other candidates are obtained from U=z² sum c_j(1-z)^j, matching the compactified equation near z=1. In the variable s=1-z the recursion is (j+1)c_(j+1)/2=(Δ+1+j/2)c_j+B_j−2B_(j−1)+B_(j−2), where B_j=sum B(c_i,c_(j−i)). Support limits and rational rounding apply only to the generator. Every coefficient of the full residual R=B(U,U)+(z/2)U_z+ΔU is recomputed without dropping modes.

## Global differential comparison
Write X=||∇(u−U)||₂, Y=||Δ(u−U)||₂. The IRS-13 estimate gives
X X' + (1−B_N X)Y² ≤ G X²+C_N X³+F X,
where G bounds the full linear energy quadratic form (either the strain upper bound or the signed IRS-12 bound), F=||∇R||₂, and B_N,C_N are the proven mixed/high triad constants with the entire infinite complement. Mean-zero Poincare gives Y²≥X². As long as B_N X<1, norm regularization and the energy estimate imply
X' ≤ (G−1)X+(B_N+C_N)X²+F.

Construct global polynomial envelopes G≤z²g(z), F≤z²f(z). Write U/z² and R/z² in the Bernstein basis on [0,1]. Its weights are nonnegative and sum to one. By convexity, a norm of the Fourier field is bounded by the Bernstein polynomial of the coefficient norms; use the full strain coefficient sum, or intersect it with a signed energy-matrix upper bound computed on that coefficient field. The latter remains an upper bound because the largest quadratic-form value on the unit sphere is convex in the linearized operator. For the residual use the Parseval H1 norm of each coefficient. All coefficients, square roots and bounds use exact or outward rational arithmetic.

Choose b(t)=z P(z), P(z)=q(1+a(1-z))^r, with q>0, a≥0, positive integer r. Then b is smooth for all t≥0, positive at every finite time, b(0 in physical time)=q, b(∞)=0. Exact initial error X(0)=0. Certify a strict reserve B_N max b<1 by an upper Bernstein coefficient bound for b. Since b'=−z(P+zP')/2, a sufficient global supersolution inequality is

(P−zP')/2 − z²gP − (B_N+C_N)zP² − zf ≥ 0

for every z∈[0,1]. Convert the entire polynomial into a Bernstein basis of sufficient degree. Nonnegative coefficients imply nonnegativity everywhere, including between any points. Degree elevation does not split time. A few fixed samples are allowed only to reject candidates, never to accept a certificate. Scalar differential comparison on any finite interval of existence then gives X≤b and prevents escape from the strict cap. Bounded H1 gives the standard strong-solution continuation criterion. Consequently a verified global barrier is sufficient for regularity for this specified datum on the periodic torus. There are no finite-prefix claims in this method. The bounded candidate family may fail even for regular data.

NHC replay regenerates U and the untruncated residual, checks the exact initial value and solenoidality, reconstructs the envelopes, verifies cap and every Bernstein coefficient of the single inequality. No time schedule is accepted. Separate scaled controls, original unscaled stress, and tampered margin/reserve rejection are tested through the unified public entrypoint. Computational replay is not independent mathematical peer review.
