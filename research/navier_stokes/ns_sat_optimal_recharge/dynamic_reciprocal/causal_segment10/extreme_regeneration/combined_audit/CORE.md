# CORE • second derivation and checks

This is an internal analytic cross-check of [the reduction](ANALYSIS.md) with an independent layer calculation, scaling checks and executable regression tests. No external certification or proof of a universal upper is claimed.

## 1. Recover the excursion identity from a scalar tail

For $\lambda>0$ put $N_\lambda=\int (g-\lambda)_+$, with $g=|G|$. By integrating in the level first,
$$
 E_T=\int_T^\infty \frac{N_\lambda}{b+\lambda}\,d\lambda,\qquad
 \Delta E=\int_F^{\bar F} \frac{N_\lambda}{b+\lambda}\,d\lambda .
$$
For fixed $\lambda$, dot the material equation for G with e and use $e\cdot\Delta G=\Delta g-g|\nabla e|^2$. The transport of the scalar tail has zero integral. This gives
$$
 \partial_t N_\lambda=
 \int_{g>\lambda} e\cdot R
 -\nu\int\delta(g-\lambda)|\nabla g|^2
 -\nu\int_{g>\lambda}g|\nabla e|^2 .
$$
Use this as a distribution in level and time, or smooth the positive part first. All levels considered are bounded away from zero on each smooth prefix. In the integrated radial term either convention on the level surfaces gives the same answer because $\nabla g=0$ a.e. on each fixed level set. The angular integral uses the length in logarithmic level of $[F,\min(g,\bar F)]$ when $g>F$. Thus it includes a constant log factor on **every** $g>\bar F$. Differentiating both integration limits supplies $v_{\bar F}-v_F$. Integrating the first term over levels gives $q_F-q_{\bar F}$ by (5), even though the angle e need not be regular on the zeros of G. This verifies
$$
 \Delta E'=\Delta q-\Delta D_r-\Delta D_a-\Delta v.
$$
After the angular subtraction in r the coefficient is $1-3/4=1/4$. Integration of $w\Delta E'$ gives $[w\Delta E]-\int\Delta E\,dw$. The support of the maximum measure is contained in $Z=M$ by local constancy on the complement. This kills only the integral for the **difference**. Its two endpoint values vanish at contacts, including time zero. An unfinished interval has the remaining $+w(t)\Delta E(t)$ and an arbitrary noncontact start has $-w(a)\Delta E(a)$. At a reversal shared endpoints telescope. No assumption of finitely many reversals or of differentiable crossing times is needed.

## 2. Source, transfer and storage checks

* In indices, $\partial_j[(\partial_i p)u_j]=p_{ij}u_j$ and $\partial_j[u_i(P_{\rm Leray} G)_j]=A_{ij}(G_j+\partial_jp)$. In $\partial_j(A_{ik}A_{jk})$ the second derivative on the second factor vanishes by incompressibility. The remaining term is $(\partial_k A_{ij})\partial_k u_j$. Negating the divergence recovers all signs of R. The separate scalar tail argument above accounts for diffusion exactly once.
* Directly integrate the F equation with weight w. It gives (2) without using the bar. For the low tensor, apply Cauchy to $W_F^{1/2}T_l$ and $W_F^{1/2}\nabla G$ with reciprocal viscosity weights. The second squared norm integrates to $\int w(D_{r,F}+D_{a,F})\le4\mathcal P$. The first is at most $A_w$. For the middle tensor apply the magnitude bounds term by term on the original bounded-B receiver. Comparing signed contractions solely from the ordering of the Hessians would be invalid.
* Write $h=\nu^2\log L\to\infty$. From $\mathcal P\le J_F+E_F(0)+C_w+2\sqrt{A_w\mathcal P}$, completing the square gives $\sqrt{\mathcal P}\le\sqrt{A_w}+\sqrt{J_F+E_F(0)+C_w+A_w}$. A finite upper ratio of either primitive implies $\mathcal P=O(h)$ on the same sequence, so $(J_F-\mathcal P)/h\to0$. This proof does not consume any fixed fraction of the leading coefficient. The inherited radial lower uses the original fixed $\eta$ with $0<\eta\le1/4$ and $c_\eta=(1-\eta)c$ for its chosen radial constant c. Bounds with other normalizations must be kept separate. The protected physical $3D_3/4$ is unused.
* For (4), integrate the C equation directly. Adding $\int w d_C$ to $\mathcal B(E_C)$ produces $E_C(0)+\int w(q_C-3D_{a,C}/4-v_C)$. Subtracting the two nonnegative differences recovers $\mathcal P$. In particular replacing $\mathcal B(E_C-E_F)$ by the endpoint alone loses a favorable term. Its sign follows from $dw\le0$.
* For (7), put $d=(LX^{2/5})^{1/3}$ and $H(r)=\frac23(\min(1,r/d)^{3/2}-1)+\log\max(1,r/d)$. Then $\mathcal S=\lambda(H(X)-H(y))$. At fixed d, $r H'(r)=\theta(r,X)$ even at $r=d$. The parameter derivatives cancel on contact, where $X'=y'$ a.e. Else $d'=0$. In a trough the signed addition to (8) integrates to $-\nu^2[\mathcal S]$. Its negative sign on the fall forces an equal positive charge on a complete recovery. Dropping that charge or applying the record upper at a nonrecord terminal time would be an error.

## 3. Powers, dimensions and uniformity

Use length and time units $l,\tau$. The whole-space quantities $U,Z,A_2,P$ have units $l^5/\tau^2,l^3/\tau^2,l/\tau^2,l^3/\tau^3$. $G,b,F,C$ are accelerations, $R$ has units $l/\tau^3$, $E_T,\mathcal P,J_T$ have units $l^4/\tau^2=\nu^2$, and the rates in (8) have units $\nu^2/\tau$. The clock rate is inverse time. Both $a$ and $p_*$ are dimensionless. The periodic mean convention changes the integral dimensions and is used only for the data below.

For $\nabla u$ interpolated between 2 and 6 the higher norm exponents at $12/5,3,4$ are $1/4,1/2,3/4$. The cubic strain estimate therefore gives $|P|\lesssim Z^{3/4} A_2^{3/4}$, which restricts positive growth to **small enough** $a$. The two pressure estimates use $1/6+5/6=1$ and $1/6+1/2=2/3$ for the Hessian product. The projected acceleration product uses $1/2+1/2=1$ and $1/6+1/2=2/3$ in the opposite order of factors. Substituting $A_2=a Z^3/\nu^4$ into the resulting estimates gives
$$
 \frac{\|R\|_1}{\nu^2\sigma'}\lesssim a^{1/4}+a^{1/2},\qquad
 \frac{\|R\|_{3/2}\|G\|_3}{\nu^2\sigma'}\lesssim
 \frac{Z^3}{\nu^4}(a^{5/4}+a^{3/2}).
$$
The second prefactor has units of acceleration. Multiplying it by $w/(b+C)$ gives $Z_0^3 s_C/(\nu^4 b_1)$. For $s<1$ the geometric mean with the first bound, after the infinity test, gives at most a constant times $\sqrt{s}(a^{3/4}+a)$, by treating $a\le1$ and $a\ge1$ separately. For $s\ge1$ use the infinity test alone. This recovers (6). The sharper $\chi$ test is used only for bounded a. The conditions $y\theta>1$ and $y\chi>1$ imply $y^5>LX^{2/5}$ and $y\chi>1$, so enlarging to the displayed $\mathcal O$ is safe. For every excluded low-a time $\sigma'\min(\theta,\chi)\le Z_0 Z/\nu^3$. Integrating this bound uses $\int Z\le U_0/(2\nu)$ once.

For the infinity test, take a positive data-local time $\delta$ with a bound on $g$ from smooth local existence, e.g. for smooth $H^m$ data with $m>5/2$. Alternatively start after that short prefix and put its costs into the initial constant. At any $t\ge\delta$ set $k=M(t)/\nu^2$ and restart the rescaled equation an elapsed scaled time $h=\min(h_{\rm smooth},\delta\nu(Z_0/\nu^2)^2)$ back. The rescaled gradient norm on this interval is bounded by one. The Fourier smoothing estimate in [the record proof](../record_price/README.md#uniform-analytic-radius-in-record-units) controls velocity and first derivative uniformly by integrating $|\xi|^{-1}e^{-\sqrt h|\xi|}$ and $e^{-\sqrt h|\xi|}$ in squared norm. Hence $g\le C(h)\nu^2 k^3$ and $L^{-1}\log(1+\|g\|_\infty/b)$ stays bounded. No regularity bound up to the hypothesized singular horizon enters. The comparison never bounds $1/U$ by a future constant.

Finally, on $a\ge a_0$ the term $-\lambda\theta a$ in units $\nu^2\sigma'$ absorbs (6). On the remaining set the upper loses the directional contraction to the norm estimates. Even if $\theta$ and $\chi$ are bounded away from zero there, kinetic energy controls $\int Z$, whereas the resulting bound uses $\int Z^2$. The dyadic summability in section 5 follows also by interchanging sum and integral and summing $2^{-n}$ over the future hits at each time. It cannot alone imply the desired ratio. For example the abstract sequence $2^n/n^2$ satisfies that summability and violates the ratio test. This is a test of the inference only.

## 4. Adversarial checks and scope

| Candidate | Check |
|---|---|
| Use only the falling portion or end at a minimum of F | Omits the return and generally leaves a positive entropy trace. |
| Use only the thin layer below the anchor | Misses angular dissipation on the common active set. |
| Bound $J_F$ by $J_{\bar F}$ by ordering levels | The dissipation gaps in (1) have the opposite sign for this inference. |
| Subtract the storage correction only at large a | Omits the cost on off-record recoveries. |
| Treat the numerical primary sign as a universal upper | The negative motion dominates a positive physical term, on a finite periodic prefix with no sampled fall. |
| Replace the signed rate on $\mathcal O$ by (6) | Gives summability only. The coefficient required by the radial lower is lost. |

For a Tao-type averaged equation written as the physical equation plus a solenoidal remainder f, the R equation acquires $(\nabla f)u+A f$ and $P$ acquires $\langle-\Delta u,f\rangle$. Even $\langle u,f\rangle=0$ pays neither term. The layer calculation and scalar storage identities alone do not discriminate the models. The physical form (5), projection estimates, actual production law and the smoothing input must be justified for the actual equation. No exclusion of averaged blowup follows from kinetic accounting, and no new pressure cancellation adequate for closure was obtained.

The chain rule for tails also works on a smooth torus. The Fourier smoothing, scale choices, radial lower and record theorem used here are the whole-space arguments. No transfer from the periodic samples is made. [audit.py](audit.py) checks two evaluations of the three gaps on synthetic arrays, zero-gap contacts, the primitive and an unfinished boundary, in addition to the data checks. Synthetic arrays are not a physical return.
