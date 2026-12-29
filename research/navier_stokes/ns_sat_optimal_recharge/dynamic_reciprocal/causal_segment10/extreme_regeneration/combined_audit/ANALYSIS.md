# A signed upper estimate for the combined threshold

**Partial result on ℝ³.** We derive a one-sided reduction to a smaller range of times, and a summable family of upper bounds on first-hit prefixes. Its scale is too large for the requested coefficient. This argument leaves all of the protected $3D_3/4$ untouched. Use smooth unforced solenoidal finite-energy prefixes as in [the record theorem](../record_price/README.md), nonzero data and a fixed finite horizon. All integrals in space use Lebesgue measure. Stop if the field becomes zero, in which case there is no breakdown.

## 1. The target and the two moving levels

Use $A=\nabla u,\ A_2=\|\Delta u\|_2^2,\ U=\|u\|_2^2,\ Z=\|A\|_2^2,\ M=\max_{s\le t}Z(s),\ y=Z/Z_0,\ X=M/Z_0,\ L=1+\log X,\ w=1/L$. Put $G=Au,\ g=|G|,\ e=G/g$ on the nonzero set. The laws $U'=-2\nu Z$ and $Z'=2(P-\nu A_2)$ use $P=-\langle-\Delta u,G\rangle$. Keep the fixed $b>0$, $b_1=F_*>0,\ b_2=\widetilde F_*>0$ and define
$$
 f_1=b_1 X^{2/5}(1+y),\quad f_2=b_2(1+y)^{5/4}(U_0/U)^{1/4},
 \quad F=f_1+f_2,\qquad \bar F=F|_{y=X}.
$$
The bar denotes substitution in the formula. It can differ from the past maximum of F. It is nondecreasing. Exact differentiation gives
$$
 F'= f_1\left(\frac{2M'}{5M}+\frac{Z'}{Z_0+Z}\right)
   +f_2\left(\frac{5Z'}{4(Z_0+Z)}+\frac{\nu Z}{2U}\right).
$$
For the bar replace the two occurrences of $Z'/(Z_0+Z)$ by $M'/(Z_0+M)$ and use the barred coefficients. The kinetic term keeps actual Z. Almost everywhere $M'=1_{Z=M}(Z')_+$. Thus $F<\bar F$ exactly where $Z<M$, and a drop in F implies $Z'<0$ a.e. A complete excursion can include many sign changes before contact.

For a general level T let $E_T,\psi_T,B_T=\nabla\psi_T,D_{r,T},D_{a,T},v_T$ denote the [moving entropy quantities](../LOCAL_PRICE.md). In particular
$$
 \psi_T=e\log_+\frac{g+b}{T+b},\quad
 v_T=\frac{T'}{T+b}\int(g-T)_+,\quad
 d_T=D_{r,T}+\tfrac14D_{a,T}.
$$
The original tensors $T_G,T_l,M_b,T_e$ and the disjoint masks from [DYNAMICS](../DYNAMICS.md) are fixed at the actual state for every T. They use the original B, including when testing at the bar. Set $q_T,\ell_T,m_T$ to the contractions of the first three tensors with $B_T$, integrated over space. Then
$$
 J_T=\int_0^t w(q_T-\ell_T-m_T-\tfrac34D_{a,T}-v_T),\quad
 E_T'=q_T-D_{r,T}-D_{a,T}-v_T .
$$

## 2. First combine the signed terms

Use $\Delta H=H_F-H_{\bar F}$ for every quantity H. Subtraction, followed by Stieltjes integration by parts on any interval $[a,t]$, gives
$$
 [J_F-J_{\bar F}]_a^t=[w\Delta E]_a^t-\int_a^t\Delta E\,dw+
 \int_a^t w(\Delta D_r+\tfrac14\Delta D_a-\Delta\ell-\Delta m).
 \tag{1}
$$
Since $dw=-w^2\,d\log X$ is supported on contacts and $\Delta E=0$ there, the memory term vanishes. At a record ending a prefix the boundary is also zero. During an unfinished trough the terminal term is **positive** if the two entropies differ. At a turning point of F the entropies need not agree. The two branches use the same w throughout a connected off-record interval. No variation of the indicator of a falling branch is used.

The exact extra dissipation is the sum of
$$
 \Delta D_r=\nu\int_{F<g\le\bar F}\frac{|\nabla g|^2}{g+b},
$$
$$
 \Delta D_a=\nu\int_{F<g\le\bar F}g\log\frac{g+b}{F+b}|\nabla e|^2+
 \nu\log\frac{\bar F+b}{F+b}\int_{g>\bar F}g|\nabla e|^2 .
$$
The last term survives on the common active region. See [CORE](CORE.md) for a second derivation.

Write $\mathcal B(H)=w(t)H(t)-\int_0^t H\,dw$ and introduce the nonnegative quantity
$$
 \mathcal P=\mathcal B(E_F)+\int_0^t w d_F.
$$
Now combine $J_{\bar F}$, both gaps and both signed sources in (1) **before estimating**. On a prefix this gives exactly
$$
 J_F+E_F(0)=\mathcal P-\mathcal E,\qquad
 \mathcal E=\int_0^t w(\ell_F+m_F).
 \tag{2}
$$
Indeed $d_{\bar F}+\Delta d=d_F$ and likewise for each signed contraction. Thus there is just one error from the paid split. In the entropy Hessian metric, Cauchy in space and time gives
$$
 |\mathcal E|\le 2\sqrt{A_w\mathcal P}+C_w,\qquad
 A_w=\int_0^t\frac{w\|T_l\|_2^2}{\nu b},\quad
 C_w=\int_0^t w\int |M_b:B_F| .
 \tag{3}
$$
Use $W_F\le I/b$, $\int w(D_{r,F}+D_{a,F})\le4\mathcal P$ and the termwise low and middle estimates in DYNAMICS with $|B_F|\le |B|$. Both prices are bounded by data and horizon. This comparison spends no second fraction. If $\mathcal P=O(\nu^2\log L)$ the error is $o(\nu^2\log L)$ at fixed viscosity. More generally (2)–(3) imply that finite normalized upper bounds transfer in either direction with the **same leading coefficient**, by solving a quadratic in $\sqrt{\mathcal P}$.

## 3. A monotone lower comparison that keeps the favorable differences

Introduce the lower level
$$
 C=b_1 X^{2/5}+b_2(U_0/U)^{1/4}\le F.
$$
It is nondecreasing, including between records. Its derivative is $(2/5)b_1X^{2/5}M'/M+b_2(U_0/U)^{1/4}\nu Z/(2U)$. Use the actual equation at C in (2), keeping the full difference of the two dissipation rates. Exactly
$$
 \mathcal P=E_C(0)+\int_0^t w\left[q_C-\tfrac34D_{a,C}-v_C-(d_C-d_F)\right]
                  -\mathcal B(E_C-E_F).
 \tag{4}
$$
The velocity, dissipation difference and boundary functional all enter with favorable signs. Unlike $\Delta E$ in (1), $E_C-E_F$ need not vanish where w changes. The minus memory contribution in (4) includes that nonzero trace. This is a replacement identity for the same $\mathcal P$. In particular the apparent new positive cost $\Delta d$ in (1) is included in $d_F$ in (4). It has not been declared small.

The true joint material source is
$$
 R=-(\nabla^2 p)u-A(\nabla p+G)-2\nu\sum_j(\partial_j A)\partial_j u,
 \qquad q_C=\int\log_+\frac{g+b}{C+b}\, e\cdot R .
 \tag{5}
$$
Here $R=-\operatorname{div}T_G$ with divergence on the second index. The transport is included in the material derivative and integrates to zero by incompressibility. Neither the pressure Hessian nor the mixed derivative is dropped. In particular the first two terms of the integrand in (4) combine into the contraction of the same logarithm against $e\cdot R-3\nu g|\nabla e|^2/4$.

## 4. Remove high normalized palinstrophy without a charge at record endpoints

Put
$$
 a=\nu^4 A_2/Z^3,\quad p_*=\nu^3 P/Z^3,\quad
 \sigma'=Z^2/\nu^3,\qquad s=\frac{y^3}{LX^{2/5}},\quad \theta=\min(1,\sqrt{s}).
$$
Thus $(\log Z)'=2\sigma'(p_*-a)$ and $p_*\le C_0a^{3/4}$, by the cubic strain estimate. All these coefficients except the clock rate are dimensionless. We use $K$ below for a finite constant allowed to depend on data, viscosity, fixed levels and horizon, independent of any future record. The bound we need is
$$
 \frac{w|q_C|}{\nu^2\sigma'}\le K\theta
 \begin{cases}1 & a\le1,\\ a & a\ge1.\end{cases} \tag{6}
$$

**Proof.** Calderón–Zygmund for $\nabla^2p$ and Leray projection for $\nabla p+G$ give
$$
 \|R\|_1\lesssim Z^{5/4} A_2^{1/4}+\nu Z^{1/2}A_2^{1/2},\qquad
 \|R\|_{3/2}\lesssim Z^{3/4}A_2^{3/4}+\nu A_2 .
$$
For the first pressure product use $\|u\|_6\|\nabla u\|_{12/5}^2$ and $\|u\|_6\|\nabla u\|_4^2$, respectively. For the second use $\|G\|_2\le C Z^{3/4}A_2^{1/4}$ with $\|\nabla u\|_2$ and $\|\nabla u\|_6$. The last uses $\|\nabla^2 u\|_2=\sqrt{A_2}$. Also $\|G\|_3\le C Z^{1/2}A_2^{1/2}$ by $\|u\|_6\|\nabla u\|_6$.

Uniformly on prefixes $w\|\psi_C\|_\infty\le K$. In fact $g_{\max}\le K(1+X^3)$ by the [short-time smoothing proof](../record_price/README.md#3-rigidity-at-records-where-a-stays-positive) with $k=M(t)/\nu^2$ instead of $Z(t)/\nu^2$. The past scaled gradient norm is at most one even off record. Equality at the endpoint was never needed for the smoothing estimate. For insufficient elapsed scaled time, use the data-local smooth interval and then a fixed lower bound on elapsed physical time, as detailed in CORE. Thus testing (5) with the infinity norm gives the bound $K(a^{1/4}+a^{1/2})$ for the left side in (6). Separately $\|\psi_C\|_3\le\|G\|_3/(b+C)$ gives $Ks(a^{5/4}+a^{3/2})$. Use the smaller of the two bounds. When $s<1$ their geometric mean is bounded by the stated right side. This proves (6).

For a fixed sufficiently large $\lambda>0$ define a nonnegative dimensionless storage
$$
 \mathcal S(y,X)=\lambda\int_y^X \min\left(1,\sqrt{\frac{r^3}{LX^{2/5}}}\right)\frac{dr}{r}.
$$
It is zero at both initial and record endpoints. On $Z<M$, $X'=0$ a.e. On $Z=M$, $\mathcal S'=0$ a.e. This yields the exact identity
$$
 -\mathcal S'=2\lambda 1_{Z<M}\theta\sigma'(p_*-a).
 \tag{7}
$$
There is no missing $M'$ term. Equivalently differentiate both limits and the integrand, whose parameter derivative integrates over a zero-length interval when $M'>0$. This storage is a tapered version of $\log(M/Z)$. Its sign and its endpoint are essential.

Define **one signed rate**
$$
 \mathcal K=w[q_C-\tfrac34D_{a,C}-v_C-(d_C-d_F)]
       +2\lambda\nu^2 1_{Z<M}\theta\sigma'(p_*-a).
 \tag{8}
$$
Then $\mathcal P=E_C(0)+\int\mathcal K+\nu^2\mathcal S(t)-\mathcal B(E_C-E_F)$. Incomplete troughs carry the displayed positive terminal correction. No reset is made at reversals.

Choose $a_0>\max(1,(2C_0)^4)$ and $\lambda>K$ in (6). On $a\ge a_0$ one has $p_*\le a/2$ and hence $Z'<0$ and the time is off record a.e. There $\mathcal K\le0$. On $a<a_0$ we have $\mathcal K\le K'\nu^2\theta\sigma'$. If $y^5\le LX^{2/5}$, then $y\theta\le1$ and the latter is at most $K' Z_0 Z/\nu$. Its time integral is paid by the original kinetic law. One can narrow the remaining set further. Keep the actual kinetic factor in the second estimate of (6), without differentiating it in the storage. Define
$$
 s_C=\frac{b_1 y^3}{L(b+C)}\le s,\qquad
 \chi=\min(a^{1/4},s_C a^{5/4})+
 1_{Z<M}\theta (p_*-a)_+.
$$
For $a<a_0$, the two bounds preceding (7) give $w|q_C|\le K''\nu^2\sigma'\min(a^{1/4},s_C a^{5/4})$ because the extra factor $a^{1/4}$ in each mixed term is bounded. Thus $\mathcal K\le K'''\nu^2\sigma'\min(\theta,\chi)$. The second summand of $\chi$ is required on off-record recoveries, including those with $F'>0$. Whenever $y\chi\le1$ the kinetic payment above works again. With a single payment on the union of excluded times, the remaining set is
$$
 \boxed{\mathcal O=\{a<a_0,\quad y^5>LX^{2/5},\quad y\chi>1\}.}
$$
This uses no assumed positive lower bound for $a$ or $U$. The rate retained on this set is still (8) with both signs of the correction, even though its upper estimate uses a positive part.

## 5. Coefficient accounting and remaining obstacle

At record endpoints the result, with all constants fixed before any future record, is
$$
 0\le\mathcal P(t)\le K_{\rm data,T}+\int_{[0,t]\cap\mathcal O}\mathcal K\,ds
 \le K_{\rm data,T}+K'''\nu^2\int_{[0,t]\cap\mathcal O}\min(\theta,\chi)\,d\sigma.
 \tag{9}
$$
The first upper in (9) is a signed criterion. It retains the full pressure, deformation, viscous and angular coupling and both the record correction and dissipation difference. The **second** upper loses that coupling. It is here that the clock $Z^2\,dt$ replaces the signed work, and the argument cannot recover a log-log coefficient. The discarded nonpositive sectors and storage in the first upper could also matter to a successful proof.

More explicitly, set $I(t)=\int_{[0,t]\cap\mathcal O}\mathcal K$ and $B(t)=K_{\rm data,T}+I(t)$. At records $B(t)\ge0$, and (2)–(3) give the one-sided estimate
$$
 J_F(t)\le B(t)+2\sqrt{A_w B(t)}+C_w-E_F(0).
$$
For the same fixed $\eta$ and $c_\eta>0$ of [the radial lower, section 5](../JOINT_INTERBAND_MATERIAL_HEAT_TAIL_CLOSURE.md), an upper on the middle expression's integral in (9) with limsup ratio strictly below $c_\eta$ in units $\nu^2\log L$ transfers without coefficient inflation by (2)–(3). No choice of a new $\eta$ or a smaller benchmark was made. The [record theorem and its signed transfer](../record_price/SIGNED.md#the-combined-interband-test-and-the-critical-weight) would even exclude a finite ratio. Neither upper has been proved.

Here is a quantitative unconditional bound on the loss. At dyadic first hits $\tau_n$ of $X=2^n$ in a finite horizon, put $d_i=\int_{\tau_i}^{\tau_{i+1}} Z\,dt$ with $\tau_0=0$. On a hypothetical unbounded path $\sum d_i\le U_0/(2\nu)$ and
$$
 \sum_{n\ge1}2^{-n}\int_0^{\tau_n} Z^2 dt
 \le 2Z_0\sum_{i\ge0}d_i .
$$
Indeed $Z\le2^{i+1}Z_0$ on stage i and $\sum_{n>i}2^{-n}=2^{-i}$. Equations (2), (3), (9) and $I\ge-K_{\rm data,T}$ at records give
$$
 \sum_{n\ge1}2^{-n}\left(\mathcal P(\tau_n)+|J_F(\tau_n)|+|I(\tau_n)|\right)<\infty .
$$
In particular $(|J_F|+|I|)/\nu^2=o(X)$ at records by the same tail split of $\int Z^2$. Along some dyadic subsequence it is $o(2^n/[n\log(n+1)])$, by divergence of the reciprocal series. Even this allows growth much larger than $\log(1+n\log 2)$. The upper problem remains open.
