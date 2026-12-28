# Transfer to the signed extreme source

Use [the record theorem](README.md) on ℝ³. The source and threshold conventions are those of [DYNAMICS](../DYNAMICS.md) and [LOCAL_PRICE](../LOCAL_PRICE.md). All conclusions below are necessary lower bounds conditional on a finite singular horizon. An upper contradicting any one of them would suffice for continuation.

## Original partition

For the unlocalized entropy E write $D_r=D_{r,0}$, $D_a=D_{a,0}$. The exact identity is
$$
 E'+D_r+D_a=\int T_G:B,\qquad
 J=E-E(0)+\int_0^tD_r.
$$
Define $P_*=E+\int_0^t(D_r+D_a/4)$. Parts 1 and 3 of the theorem and $E\ge0$ imply
$$
 P_*/(\nu^2\ell)\to\infty,\qquad
 J(t_j)=O(\nu^2\ell_j)\ \Longrightarrow\
 \liminf_j P_*(t_j)/(\nu^2\ell_j^2)>0 .
$$
For the second inference, $I_r(F_q;t_j)\le(J(t_j)+E(0))/\nu^2$. No monotonicity of J is used.

Let $T_l$ and $M_b$ be the paid low and middle tensors with $T_e=T_G-T_l-M_b$. By the [signed variation estimate](../page235/TRANSFER.md),
$$
 |R_e+E(0)-P_*|
 \le 2\sqrt{P_*\int_0^t\|T_l\|_2^2/(\nu b)\,ds}
         +\int_0^t\int |M_b:B|.
$$
The two costs are bounded uniformly on finite prefixes. Hence $R_e/P_*\to1$ and both lower conclusions transfer with their signs to the original $R_e$. This includes the page-235 split with $M_b=0$. It is a single comparison, without another quarter debit.

In particular, for the nonnegative storage in [DYNAMICS](../DYNAMICS.md), $R_e+S(t)\le S(0)+O_{\rm data,T}(1)+\int_0^t\mathcal R_\eta$ forces $\int\mathcal R_\eta/(\nu^2\ell)\to+\infty$ as well. A finite upper ratio along one unbounded subsequence now suffices, with **any finite coefficient**. The signed derivative of $q_+/Z$ in that estimate remains uncontrolled.

## Localized version with a smaller retained angular fraction

Choose either $(F,\beta)=(H,1/4)$ or $(F_s,1/(4\sqrt L))$. In both cases $\beta\le1$ and $\beta(b+F)\ge b/4$. The monotone F has the exact velocity
$$
 F'/F=\left(3/2+1/L-\gamma/(2\sqrt L)\right)\ell'+\nu Z/U
$$
where $\gamma=0,1$ respectively. Even off records the kinetic term is present. For
$$
 E_F=\int_{g>F}[(g+b)\log((g+b)/(F+b))-(g-F)],\qquad
 B_F=\nabla[e(\log((g+b)/(F+b)))_+],
$$
the moving entropy identity reads
$$
 E_F'+D_{r,F}+D_{a,F}=\int T_G:B_F-v_F,\qquad
 v_F=\frac{F'}{b+F}\int(g-F)_+ .
$$
The gradient in $B_F$ is spatial, with extension by zero in the inactive region. This identity follows by the chain rule, since both first partial derivatives of the entropy integrand vanish at contact. Neither a jump nor a time derivative of $\beta$ arises. The latter is a coefficient of a rate, never a multiplier of a differentiated storage.

Let $T_* = T_G - T_l^* - M_b^*$ and require the following two costs, proved below:
$$
 A_*=\int_0^t\frac{\|T_l^*\|_2^2}{\beta\nu(b+F)}\,ds,\qquad
 C_*=\int_0^t\int |M_b^*:B_F|,\qquad A_*+C_*=O_{\rm data,T}(1).
$$
Define the signed quantity
$$
 \boxed{Q_*(t)=\int_0^t\left[\int T_*:B_F-(1-\beta)D_{a,F}-v_F\right]ds.}
$$
With $P_F=E_F+\int_0^t(D_{r,F}+\beta D_{a,F})$, one has
$$
 |Q_*+E_F(0)-P_F|\le \sqrt{A_* P_F}+C_* .
$$
Indeed $B_F=W_F\nabla G$ with $0\le W_F\le I/(b+F)$ since $\log(1+x)\le x$. Cauchy in this metric and time bounds the integrated absolute low contraction by
$\sqrt{A_*\int_0^t\beta(D_{r,F}+D_{a,F})}$. Substitute the entropy identity once. Independently, the same product bound follows by optimizing the sum of Young estimates with one constant tradeoff parameter over the interval. No physical viscosity or cubic dissipation is charged a second time.

By parts 1 and 2, respectively, $P_F/(\nu^2\ell)\to\infty$. Thus $Q_*/P_F\to1$. It suffices to prove
$$
 Q_*(t_j)\le C_{\rm data,T}\nu^2(1+\ell_j)
$$
on an unbounded subsequence, for **either** choice. Since $v_F\ge0$, an upper omitting its subtraction is sufficient too, though more demanding. The signed estimate with the subtraction is still open.

### Two ways to meet the costs

The original low and middle tensors work with their original masks. Use $\beta(b+F)\ge b/4$ and $|B_F|\le |B|$ in the termwise bounds for the middle tensor. No comparison of signed middle contractions follows.

For a more selective option, put $z=1+Z/Z_0$, $p=6+\log z$, $d_*=\sqrt{4\beta(1+F/b)}\ge1$. With fixed positive dimensional bases use
$$
 F_1=b\frac{6\sqrt z}{p}d_*,\quad F_2=\max(F_1,b z^{3/2}),\quad
 K_A=K_0d_*,\quad H_c=H_0 z^{3/8}.
$$
Let $Y_f=(g-f)_+e$, $V_0=2\nu\nabla u(\nabla u)^\top$ and
$\mathcal T(Y)=-(I-\mathbb P)Y\otimes u+u\otimes\mathbb P Y$ with Leray projection $\mathbb P$. Thus $T_G=\mathcal T(G)+V_0$. With $h=1_{|B_F|>\Lambda}$, $v=1_{|u|>H_c}$, $j=1_{|\nabla u|>K_A}$, take
$$
 T_l^*=\mathcal T(G-Y_{F_1})+(1-j)V_0,\qquad
 T_*=h[\mathcal T(Y_{F_1})+jV_0]+(1-h)v\mathcal T(Y_{F_2}) .
$$
This distinguishes a spatial receiving restriction $g>F$ from a nonlocal projected donor. No simultaneous spatial support is inferred. Neither the masks nor the donor factors are differentiated here.

By the [variable exponent estimate](../ADAPTIVE.md),
$$
 \|\mathcal T(G-Y_{F_1})\|_2^2
 \le C p^2 F_1^{2-2/p} U^{1-2/p} Z^{4/p}
 \le C_{\rm data} d_*^2 z .
$$
Indeed $z^{3/p}\le e^3$, $p^{2/p}$ is bounded and $d_*^{-2/p}\le1$. The low viscous square is at most $4\nu^2 K_0^2 d_*^2 Z$. Bound the norm of the **sum** by twice the sum of squared norms, including room for the cross term. Division by $\beta(b+F)=bd_*^2/4$ leaves an integrable cost.

Exactly
$$
 M_b^*=(1-h)[jV_0+(1-v)\mathcal T(Y_{F_1})
                            +v\mathcal T(Y_{F_1}-Y_{F_2})].
$$
The first term costs at most $2\Lambda\nu Z$. The second costs at most $C\Lambda H_c^{2/3}U^{5/12}Z^{3/4}$, by $L^6$ of the bounded speed receiver and $L^{6/5}$ of the donor. For the last term the difference vanishes if $F_2=F_1$. Otherwise its length is at most $\min(g,b z^{3/2})$, so the bound is $C\Lambda\sqrt U (b z^{3/2}\sqrt{UZ})^{1/2}$ by $L^2$ projection. Both estimates are $O_{\rm data}(z)$. The kinetic identity proves finiteness of both integrated costs. No constant involves a future record.

### Optional restriction to the last half of the record levels

For $B_t$ from section 4, the same signed integrand restricted to $B_t$ must be corrected by **subtracting** $\int_{B_t} E_F'\,ds$. The result equals $\int_{B_t}(D_{r,F}+\beta D_{a,F})$ up to the same low and middle estimate with the restricted dissipation under the square root. Hence this corrected quantity divided by $\nu^2\ell(t)$ also tends to infinity. The correction equals $E_F(0)-E_F(t)+\int_{[0,t]\setminus B_t}E_F'\,ds$. This retains both boundaries, all gaps and incomplete cycles. It is not automatically small. The full-prefix version above has no gap correction.

## The combined interband test and the critical weight

The [interband note, sections 4–5](../JOINT_INTERBAND_MATERIAL_HEAT_TAIL_CLOSURE.md) uses a separate heat-tail argument. Its combined receiving threshold at maximal low-frequency exponent is
$$
 F_c=b_1 X^{2/5} z+b_2 z^{5/4}(U_0/U)^{1/4},\qquad z=1+Z/Z_0
$$
for fixed positive $b_1,b_2$ in acceleration units. At rising records $z=1+X$ and
$$
 F_c/H \le C_{\rm data} L^{-1}
 (X^{-1/10}\sqrt{U/U_0}+X^{-1/4}(U/U_0)^{1/4}).
$$
Hence $d=1+\log((b+H)/(b+F_c))\ge c L$ at late records. This proves part 3 of the record theorem for $F_c$ by the same (4)–(5) argument. Parts 1 and 2 give the corresponding divergence for $F_c$ by eventual ordering on records. No comparison away from records is required for these dissipation statements.

For the signed test take the original split and $\beta=1/4$. The same low and middle estimates work. With $f_1,f_2$ denoting the two terms in $F_c$,
$$
 F_c'=f_1(2\ell'/5+Z'/(Z_0+Z))
       +f_2(5Z'/(4(Z_0+Z))+\nu Z/(2U)).
$$
The potentially adverse $-v_{F_c}$ must remain. The signed transfer proves $Q_*/(\nu^2\ell)\to+\infty$ also at this combined threshold. This does not strengthen the separate **radial-only** heat result by itself.

For any full-prefix primitive Q treated here, including the original $R_e$, put $w=1/L$. Since $Q(0)=0$,
$$
 \int_0^t w Q'\,ds=w(t)Q(t)+\int_0^t Q L^{-2}\ell'\,ds .
$$
Given any fixed $N>0$, eventually $Q\ge N\nu^2\ell$. The initial compact prefix costs a finite constant. The same identity with Q replaced by $\ell$ gives $\int w\ell'=\log L$. Therefore
$$
 \boxed{\lim_{X\to\infty}
 \frac{\int_0^t (1+\log X)^{-1} Q'\,ds}
 {\nu^2\log(1+\log X(t))}=+\infty .}
$$
This removes the small-coefficient requirement from the weighted upper as well. More generally the reasoning works with any positive nonincreasing locally absolutely continuous weight of $\ell$ whose integral over $[0,\infty)$ diverges. Only the primitive has an eventual lower bound. No assumption of bounded variation up to breakdown, or replacement of a signed integrand by its positive part, enters this inference.
