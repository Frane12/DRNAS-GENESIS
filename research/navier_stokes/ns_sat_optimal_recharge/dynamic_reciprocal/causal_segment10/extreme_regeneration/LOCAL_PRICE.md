# Which acceleration levels must regenerate?

**A localized necessary condition on ℝ³.** Use the smooth finite prefixes and K of [LOG_PRICE](LOG_PRICE.md), and either of the paid partitions above. This refinement concerns the actual receiving value $g=|G|$ in addition to the nonlocal donor. There is no assumption identifying the support of a projected vector with the support of its input.

## A storage for the heat evolution

For a solenoidal v define the dimensionless nonnegative quantity
$$
 \mathcal H(v)=\int_0^\infty\|\nabla e^{\nu s\Delta}v\|_\infty\,ds.
$$
It is subadditive and bounded by $KI(v)/\nu$. The semigroup gives
$\mathcal H(e^{\nu h\Delta}v)=\mathcal H(v)-\int_0^h\|\nabla e^{\nu s\Delta}v\|_\infty ds$.
By Duhamel on $[t,t+h]$, the new input costs at most
$K\nu^{-1}\int_t^{t+h} I(G(s))ds$.
These estimates apply also to differences of velocities. On each compact smooth prefix, $u_t$ in $L^2\cap L^\infty$ locally bounded in time suffices for absolute continuity by the unit ball split of I. This temporary regularity is only for differentiation. Taking $h\downarrow0$ and using Lebesgue differentiation yields a.e.
$$
 \mathcal H(u)' + \|A\|_\infty\le K I(G)/\nu.
$$
Independently, integrating the mild equation on $[a,b]$ and then its heat continuation beyond b makes the same initial term $\mathcal H(u(a))$ and terminal term $\mathcal H(u(b))$ appear. Indeed for each earlier impulse the time integrals up to b and from b to infinity partition its future heat evolution.

## A spatially localized radial price

Let F be nonnegative and locally absolutely continuous in time. Require only
$$
 P_F(t)=(b+F)^{2/3}(UZ)^{1/6}\in L^1(0,T)
$$
with data-controlled integral, or the same uniform bound over all smooth prefixes. For example $F=F_* z^{5/4}(U_0/U)^{1/4}$, $z=1+Z/Z_0$, is causal. Raising F to the power $2/3$ cancels $U^{1/6}$ and gives $z^{5/6}Z^{1/6}\lesssim_{data}z$. Another option on any prescribed finite horizon is $F=F_*(1-t/T)^{-\alpha}$ with $0<\alpha<5/4$. Hölder with exponents $6/5,6$ applies since $4\alpha/5<1$. This second example is an interval estimate with a prespecified endpoint, unnecessary for the causal choice. Neither requires a future maximum of Z.

Put $w_F=(\sqrt{g+b}-\sqrt{F+b})_+$ and
$D_{r,F}=4\nu\|\nabla w_F\|_2^2=\nu\int_{g>F}|\nabla g|^2/(b+g)$.
For fixed $\rho>0$,
$$
 g\le(1+\rho)w_F^2+\min(g,(1+1/\rho)(F+b)).
$$
Below the second cap the estimate is immediate. Above it expand $(w_F+\sqrt{F+b})^2$ and apply Young to its cross term. Rearrangement and Hardy as before give
$I(G)\le(1+\rho)D_{r,F}/\nu+C_\rho P_F$.
This also follows by applying the same split to the level distribution of g. Consequently on **each** nonzero interval
$$
 \frac12\log\frac{Z(b_1)}{Z(a_1)}
 +\mathcal H(u(b_1))-\mathcal H(u(a_1))
 \le\frac{K(1+\rho)}{\nu^2}\int_{a_1}^{b_1}D_{r,F}
      +\frac{KC_\rho}{\nu}\int_{a_1}^{b_1}P_F .
$$
Here $a_1,b_1$ denote times. This charges a record rise to inherited heat and genuinely high current radial dissipation. A decrease in inherited heat pays part of a rise. A later replenishment has the opposite sign. Sum over adjacent intervals before dropping the final storage. At a record time attaining $X(t)$, discard the nonnegative terminal heat and extend the nonnegative integrals to t. Taking the liminf and then $\rho\downarrow0$ proves the same $1/(2K)$ logarithmic lower for $\int D_{r,F}/(\nu^2\log X)$ alone. This is a restriction of the previous price, never a second debit.

## Exact moving entropy and the remaining high receiving source

Use
$$
 \Phi_F(g)=1_{g>F}\left[(g+b)\log\frac{g+b}{F+b}-(g-F)\right],\quad
 E_F=\int\Phi_F,\quad \psi_F=e\left(\log\frac{g+b}{F+b}\right)_+,
 \quad B_F=\nabla\psi_F .
$$
Both partial derivatives of the scalar entropy vanish at contact. Differentiating first in g gives $\psi_F$ as the vector gradient. Differentiating first in F, or integrating $\log((s+b)/(F+b))$ in s from F to g, gives the same signed price
$$
 v_F=\frac{F'}{F+b}\int(g-F)_+,\qquad
 E_F'+D_{r,F}+D_{a,F}=\int T_G:B_F-v_F .
$$
Here $D_{a,F}=\nu\int_{g>F}g\log((g+b)/(F+b))|\nabla e|^2$. The Hessian $W_F$ has radial eigenvalue $1_{g>F}/(g+b)$ and angular eigenvalue $(\log((g+b)/(F+b)))_+/g$ off zero. Use zero off the active set. At a positive-measure level $g=F$ the radial derivative of g vanishes a.e. and the angular coefficient is zero. Lipschitz composition or smooth monotone approximation gives the displayed weak calculation, with no surface delta for the continuous test. The payment has units of entropy per time and a falling F makes $-v_F$ positive. For the causal example $F'/F=5Z'/(4(Z_0+Z))+\nu Z/(2U)$. No total variation bound on F is presumed.

Take $r_F=\int T_e:B_F-3D_{a,F}/4$ with **the same masks based on B**, not recomputed masks. $|B_F|\le |B|$ because the two Hessians have common eigenvectors and ordered eigenvalues. The bounded-receiver payment uses the absolute estimates on each disjoint term in DYNAMICS or ADAPTIVE with $|B_F|\le\Lambda$ there. It need not be bounded by the signed contraction with B. The all-receiver payment uses the same $L$ and one Young inequality with $W_F\le I/b$. Thus for some integrable $C^F_{1/4}$,
$$
 r_F-v_F\ge E_F'+\tfrac34D_{r,F}-C^F_{1/4}.
$$
Independently check the coefficient by subtracting the low and middle terms from $E_F'+D_{r,F}+D_{a,F}+v_F$ and subtracting $3D_{a,F}/4$ only once. Therefore on a hypothetical singular path
$$
 \liminf\frac{\int_0^t(r_F-v_F)}{\nu^2\log X(t)}\ge\frac{3}{8K}.
$$
The limit can be strengthened to $1/(2K)$ by replacing the quarter payment with any smaller fixed positive fraction and taking its limit **after** the liminf. For monotone F the lower applies also to the integral of $r_F$ alone. The sharper localized test may be used as an alternative sufficient criterion. No ordering between $r_F$ and r follows from the contraction because the tensor is signed. An upper on either signed regeneration remains missing.

For a Tao forcing $F_{\rm Tao}$ the heat inequality gains $KI(F_{\rm Tao})/\nu$, the logarithmic rate gains $\langle-\Delta u,F_{\rm Tao}\rangle/Z$, and the entropy gains $-\int (F_{\rm Tao}\otimes u+u\otimes F_{\rm Tao}):B_F$. The purely spatial truncation survives averaging and cannot pay these extra terms. No torus estimate is used in this argument.
