# Exact enlarged invariant critical-product continuation basin

26 Dec 2026 22:02. Alternative sufficient final criterion, from existing Bessel estimate plus published endpoint continuation theorem. **No claim of universal basin entry or global regularity.** No new J_E/A, no new 3/4 D3 debit.

Let U=||u||², Z=||∇u||², A=||Lu||², c=Z/U, m=A/Z, K_inst=Um/Z>=1, δ=1−1/K_inst; p=P/Z, P=<N,Lu>. Distinguish B_prod=UZ from B=||L^(3/2)u||². On actual nonzero smooth R³ prefixes, using full common Bessel estimate |p|≤C_B√Z m^(3/4)√δ, obtain at EVERY time (not only a record):
 p/(m+c) ≤ C_B (UZ)^(1/4) K_inst^(1/4)√(K_inst−1)/(K_inst+1)
             ≤(C_B/2)(UZ)^(1/4).
The sharp maximization of the last K factor follows from exact polynomial
 (K+1)²−4√K(K−1)=(K−2√K−1)²>=0.
The factor attains 1/2 at K=(1+√2)²=3+2√2. No lower bound U assumed, no bounded K. This is an upper even when p negative, since absolute Bessel was used; no mandatory positive alignment assumed.

Actual product evolution:
 B_prod′=U′Z+UZ′=2UZ[p−ν(m+c)]
          ≤2 B_prod(m+c)[(C_B/2)B_prod^(1/4)−ν].
Therefore if at ANY actual time a<T* we have B_prod(a)≤B_*=16ν⁴/C_B⁴, then B_prod(t)≤B_* while smooth. Rigor at equality: on each compact regular prefix positive part (B_prod−B_*)_+ obeys scalar Gronwall with locally bounded coefficient, since x^.25 locally Lipschitz near positive B_*. Initial positive part zero. Or take first strict exit and integrate comparison. No assumption of later hitting, no reset.

This product-invariant criterion is wider than the earlier proof that Z itself becomes nonincreasing if UZ≤27ν⁴/(4C_B⁴). In the larger basin Z can still temporarily increase if U decreases; do NOT declare monotonic enstrophy there.

## Published endpoint continuation, precisely attributed

Sobolev interpolation on R³ gives ||u||_3≤||u||_2^(1/2)||u||_6^(1/2)≤C_S^(1/2)(UZ)^(1/4). Consequently any globally bounded UZ on a finite maximal smooth prefix yields bounded L∞_t L³_x. The established Escauriaza–Seregin–Šverák endpoint regularity theorem for the 3D Cauchy problem excludes finite-time loss of smoothness with that bounded critical norm (standard energy solution agreeing with strong prefix by weak–strong uniqueness; CMI smooth rapidly decaying initial data are within usual class). This existing theorem, not a DRNAS proof of the endpoint theorem, is the continuation step. Reference: L. Escauriaza, G. Seregin, V. Šverák, *L3,∞-solutions of the Navier-Stokes equations and backward uniqueness*, Russian Mathematical Surveys 58 (2003), 211–250, https://doi.org/10.1070/RM2003v058n02ABEH000609 . Therefore hitting B_* is a rigorous sufficient global continuation gate. General bounded UZ suffices even without hitting B_*; this makes an alternative target weaker than uniform Z in possible U→0 regimes.

For compactly supported smooth solenoidal initial data, Seregin's stronger necessary theorem states ||u(t)||_3→∞ if T* finite (Theorem 1.1, arXiv:1104.3615, https://arxiv.org/abs/1104.3615, paper specifies compact support for simplicity). For that stated class this implies UZ→∞, hence MU→∞. Do not silently extend the stronger limit statement to every CMI datum without verifying scope. The uniform bounded-L³ criterion already suffices for the invariant basin. A finite-time singular scenario under CMI assumptions must at least have sup UZ=∞ and therefore sup MU=∞.

On product growth, require p>ν(m+c); then from exact Bessel p/(m+c) upper, necessarily UZ>B_*. This is a true stronger product-growth threshold, not a fixed lower bound on δ or η. Use exact signed product evolution in addition to original record L, no reuse of dissipation.

Remaining global obstacle: prove all admissible fixed initial data have bounded UZ (or hit B_*, or close original exact Osgood/HHHH deficit). None is currently proved. **GLOBAL REGULARITY — OPEN.**
