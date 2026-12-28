# What changes between the two extreme sources?

Use the smooth unforced ℝ³ prefixes, fixed b, integrability assumptions and notation of [DYNAMICS](../DYNAMICS.md). Denote the page-235 rate by $r_p$ and the further partitioned rate by $r_e$. Rates use space integrals. The numerical files use periodic volume means instead.

With $q=\int T_G:B$, $\ell=\int L:B$, $m=\int M_b:B$, $D=D_r+D_a$ and $J'=q-D_a$,
$$
 r_p=q-\ell-3D_a/4,\qquad r_e=r_p-m,\qquad
 r_p+(\ell-D/4)=r_e+(\ell+m-D/4)=J'-D_r/4.
$$
The low tensor L has the clipped donor and the low mixed term. Only the latter has the gradient mask. The page-235 rate has no further speed or test-gradient mask. Thus on any interval the **exact** signed transfer is the time integral of m, with neither a sign assumption nor a second Young payment. On the published N320 and N352 samples this permits exact reconstruction of the page-235 integrand from the stored flux, low contraction and angular dissipation. The two quadratures are still approximate.

## Subleading change in total variation of the cumulative source

The identity also gives a quantitative result **before** a choice of absorption fraction. For either partition put
$$
 y=q-3D_a/4,\quad
 P(t)=E(t)+\int_0^t(D_r+D_a/4),\quad
 A(t)=\int_0^t \frac{\|L\|_2^2}{\nu b},\quad
 C(t)=\int_0^t\int|M_b:B|.
$$
Take $M_b=0$ for the page-235 partition. Here P is a scalar, unrelated to the Leray operator. Then $P'=y$, $P\ge0$, and $\int_0^t D\le4P(t)$. For the original gates and the bounded or kinetic adaptations in [ADAPTIVE](../ADAPTIVE.md), A and C are bounded by data and a fixed finite horizon, including under switching when the estimates have a common integrable envelope.

For $r=r_p$ or $r_e$ and $R=\int_0^t r$, one has
$$
 \operatorname{Var}_{[0,t]}(R-P)=\int_0^t |r-y|
 \le 2\sqrt{A(t)P(t)}+C(t).
$$
Indeed $B=W\nabla G$ and $0\le W\le I/b$. Apply Cauchy–Schwarz first in the W metric, then in time, to obtain $\int |\ell|\le\sqrt{A\int D}$. Alternatively the two signs of Young give $\int|\ell|\le\lambda\int D+A/(4\lambda)$ for every positive scalar $\lambda$. Minimizing this numerical inequality verifies the same coefficient, with zero factors by a limit. This optimization does not set a future-dependent threshold in the dynamics. No cubic dissipation is used.

Three consequences follow.

1. For **any** disjoint selection of episodes in the prefix, including incomplete ones and episodes chosen after looking at the data, the sum of absolute differences of their integrated rates is at most that same single bound. This follows by restriction of the absolute integral. The analogous bound holds for the difference between the two integrated positive parts by the 1-Lipschitz property of $x_+$. It gives no control of the number of near-zero crossings.
2. Writing $H=R+E(0)$ gives $|H-P|\le2\sqrt{AP}+C$ and
$$
 P\le (\sqrt A+\sqrt{A+C+H})^2 .
$$
Complete the square in $\sqrt P$. The lower inequality for H ensures the radicand is nonnegative. At any sequence where P diverges, $R/P\to1$. In particular the [logarithmic necessary price](../LOG_PRICE.md) forces both partitions to have the same leading cumulative size along hypothetical unbounded records. The variation of their cumulative difference is subleading relative to P. This does **not** make it sublogarithmic if P grows much faster than the logarithm.
3. For the [moving receiving entropy](../LOCAL_PRICE.md) replace E, W, B and the two dissipations by their F versions, with the original receiver masks left intact. Replace r by $r_F-v_F$ and y by $\int T_G:B_F-3D_{a,F}/4-v_F$. Direct differentiation of $P_F=E_F+\int(D_{r,F}+D_{a,F}/4)$ gives this y including the minus sign. Use the bounded-receiver estimates with $|B_F|\le |B|$ term by term. There is no comparison of the absolute contraction with B and that with $B_F$ on account of cancellations. For the page-235 split the middle term is absent.

On a subinterval $[a,t]$ the exact scalar endpoint change is $P(t)-P(a)$. The sharper low error there is $\sqrt{(A(t)-A(a))\int_a^tD}$. Cauchy–Schwarz on the interval index bounds the sum of these errors by the single prefix error. Thus even a sequence of resets at troughs cannot multiply this allowance.

**Tao check and remaining gap.** The variation estimate on the paid contractions is kinematic. With a solenoidal discrepancy F in the momentum equation, the physical y differs from $P'$ by $\int(F\otimes u+u\otimes F):B$, with the analogous moving test. There is no bound on this extra term from kinetic orthogonality. For the unforced physical equation the unknown is still an upper on the production of P itself, equivalently on the signed regeneration term in DYNAMICS with endpoint storage retained. The transfer lemma cannot supply such an upper. No global regularity claim follows.
