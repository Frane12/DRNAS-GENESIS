# Record growth forces a superlogarithmic cost on ℝ³

**Conditional continuation theorem. The upper estimate remains open.** This note strengthens the [logarithmic lower](../LOG_PRICE.md) on the same fixed smooth unforced solution. No claim of external review or priority. The key extra input is uniform spatial analyticity **after rescaling at a running record**, followed by a whole-space rigidity argument. No rate of unique continuation is assumed.

## 1. Statement

Use Lebesgue integrals, viscosity $\nu>0$, a fixed finite horizon, the smooth finite-energy prefix hypotheses of [LOG_PRICE](../LOG_PRICE.md), and nonzero data. Let
$$
 U=\|u\|_2^2,\quad Z=\|\nabla u\|_2^2,\quad A_2=\|\Delta u\|_2^2,\quad
 G=(u\cdot\nabla)u,\quad g=|G|,\quad e=G/g\quad(g>0).
$$
Here Z is twice the enstrophy convention in the interband note. Put
$$
 P=-\langle-\Delta u,G\rangle,\quad U'=-2\nu Z,\quad Z'=2(P-\nu A_2),\quad
 M=\max_{s\le t} Z(s),\quad X=M/Z_0,\quad \ell=\log X,\quad L=1+\ell .
$$
On $\mathcal R=\{Z=M,\ Z'>0\}$ we have $\ell'=Z'/Z$ a.e., and $\ell'=0$ a.e. elsewhere. This is the running maximum rule for an absolutely continuous scalar, including contacts of zero derivative. An attained zero velocity continues trivially.

For spatially constant $F\ge0$ at the time of evaluation, let
$$
 D_{r,F}=\nu\int_{g>F}\frac{|\nabla g|^2}{g+b},\qquad
 D_{a,F}=\nu\int_{g>F}g\log\frac{g+b}{F+b}|\nabla e|^2,\qquad b>0.
$$
Write $I_i(F;t)=\nu^{-2}\int_{[0,t]\cap\mathcal R}D_{i,F}\,ds$ for $i=r,a$. The integration is **only over actual rising records**. Put
$$
 H=b X^{3/2}L\sqrt{U_0/U}.
$$

**Theorem.** On any hypothetical branch with $X\to\infty$ in finite time the following are necessary.

1. Even above H,
$$
 \frac{I_r(H;t)+I_a(H;t)}{\ell(t)}\longrightarrow+\infty .
$$
2. With $F_s=H\exp(1-\sqrt L)$ one can keep a vanishing fraction of the angular price,
$$
 \frac{1}{\nu^2\ell(t)}\int_{[0,t]\cap\mathcal R}
    (D_{r,F_s}+L^{-1/2}D_{a,F_s})\,ds\longrightarrow+\infty .
$$
3. At $F_q=H X^{-1/4}$, if $I_r(F_q;t_j)=O(\ell_j)$ on any sequence $\ell_j=\ell(t_j)\to\infty$, then
$$
 \liminf_j I_a(F_q;t_j)/\ell_j^2>0 .
$$
The same implication holds at zero threshold, by monotonicity of the two dissipation densities. If in addition $I_a(F_q;t_j)=O(\ell_j^2)$, the lower in part 3 persists if the angular integral is restricted further to $g\ge c Z^3/\nu^4$ for a sufficiently small fixed $c>0$ depending on both ratio bounds.

Thus a bounded **upper** ratio along just one unbounded sequence in part 1 or 2 would exclude breakdown. For part 3 it suffices to have a linear radial upper and a subquadratic angular upper on the same sequence. [Signed transfer](SIGNED.md) proves in particular
$$
 \frac{R_e(t)}{\nu^2\log X(t)}\longrightarrow+\infty,\qquad
 J(t_j)=O(\nu^2\ell_j)\ \Longrightarrow\
 \liminf_j\frac{R_e(t_j)}{\nu^2\ell_j^2}>0 .
$$
This distinguishes J, which cancels all angular dissipation, from the original extreme residual, which retains a quarter in its entropy identity. The first limit for $R_e$ is **not** asserted for J. These limits give no universal power above one for the first ratio's numerator.

## 2. A high acceleration test on a single record

All estimates here are on $\mathcal R$. Define
$$
 k=Z/\nu^2,\qquad a=\frac{\nu^4 A_2}{Z^3},\qquad
 w=(\sqrt{g+b}-\sqrt{H+b})_+,\qquad V=w^2 e
$$
with V zero when $g\le H$. The growth condition and Sobolev interpolation give
$$
 \nu A_2<P\le C Z^{3/4} A_2^{3/4},\qquad
 0<a\le C,\quad Z^2\le U A_2,\quad U\ge c_0\nu^4/Z .
$$
For instance, integrate transport once, then use $|P|\le C\|\nabla u\|_3^3$. The energy lower here holds only at the tested records. In particular
$$
 (b+H)/(\nu^2 k^3)\le C_{\rm data} L/X .
$$

Since $0\le g-w^2\le 2\sqrt{(H+b)g}$, Cauchy and Young give
$$
 |\langle-\Delta u,G-V\rangle|
 \le \nu A_2/2 + 2(H+b)\sqrt{UZ}/\nu .
$$
The scalar inequality follows below H from $g\le H$ and above H from $w\ge\sqrt g-\sqrt{H+b}$ when this right side is positive. Consequently
$$
 \ell' \le 2|\langle-\Delta u,V\rangle|/Z+B_0,\qquad
 B_0=4(H+b)\sqrt{UZ}/(\nu Z).
$$
The dropped term is $-\nu A_2/Z$. On records $Z=XZ_0$, so $B_0\le C_{\rm data} L Z$. Hence
$$
 \int_{[0,t]\cap\mathcal R}B_0=o(\ell(t)).
$$
Indeed, split at any fixed record level and use $\int Z\le U_0/(2\nu)$ on the remaining tail, then send the splitting level to infinity. This pays even the extra L in H. We make no such estimate with $Z=M$ in a trough.

For $0\le F\le H$ define
$$
 d=1+\log((b+H)/(b+F)).
$$
On $g>H$ one has $w^2\le g$ and $w^2\le g\log((g+b)/(H+b))$. For the latter, use $w^2\le (g-H)^2/(g+b)$ and $\log y\ge1-1/y$ for $y\ge1$. Thus
$$
 4\nu\|\nabla w\|_2^2=D_{r,H}\le D_{r,F},\qquad
 \nu d\|w\nabla e\|_2^2\le D_{a,F}.
$$
The product rule for V has no surface measure since $w^2$ vanishes with zero slope at H. By integration by parts and Hölder,
$$
 |\langle-\Delta u,V\rangle|
 \le \|\nabla u\|_3\|w\|_6
       (2\|\nabla w\|_2+\|w\nabla e\|_2).
$$
Here $w\in H^1$ since $w^2\le g\in L^1$ on smooth prefixes. Apply Sobolev to w, and use $\|\nabla u\|_3\le C Z^{1/4}A_2^{1/4}=C (Z/\nu)a^{1/4}$. This proves
$$
 \boxed{\ell'\le B_0+\frac{C a^{1/4}}{\nu^2}
                   (D_{r,F}+D_{a,F}/d).} \tag{1}
$$
This is particularly useful at small normalized palinstrophy a. No time derivative of a cutoff occurs in an instantaneous partition of P. The entropy test in the signed transfer does differentiate its cutoff.

## 3. Rigidity at records where a stays positive

**Claim.** For every fixed $\delta>0$ there is $c_\delta>0$ such that at all sufficiently large rising records with $a\ge\delta$,
$$
 \nu\int_{g\ge c_\delta\nu^2 k^3} g|\nabla e|^2
       \ge c_\delta\nu^3 k^2 . \tag{2}
$$
This is qualitative in $\delta$. No uniform lower as $\delta\downarrow0$ is needed.

### Uniform analytic radius in record units

At a record time t use $y=k(x-x_*)$, $\tau=\nu k^2(s-t)$ and $u(x,s)=\nu k v(y,\tau)$. The unit-viscosity v satisfies
$$
 \|\nabla v(\tau)\|_2^2=Z(s)/Z(t)\le1,\qquad
 \|\nabla v(0)\|_2=1,\quad \|\Delta v(0)\|_2^2=a .
$$
For large records at positive time the past includes $[-1,0]$. This uses the running record, not a local maximum. The rescaled $L^2$ norm need not be uniformly bounded.

Here is a short proof of the required smoothing. Restart v at $-h$ with elapsed time $r\in[0,h]$. Write $m_N(\xi)=\min(|\xi|,N)$ and $f_N(r)=\||\xi|e^{\sqrt r\, m_N} \widehat v(r-h)\|_2$ in unitary Fourier variables. Subadditivity of $m_N$, $\sqrt r-\sqrt s\le\sqrt{r-s}$ and the mild equation give
$$
 f_N(r)\le e^{1/4}+C\int_0^r(r-s)^{-3/4} f_N(s)^2\,ds .
$$
Indeed, in the nonlinearity use the Fourier convolution majorant of a product $V_N W_N$, where $\widehat V_N=e^{\sqrt s m_N}|\widehat v|$ and $\widehat W_N=|\xi|\widehat V_N$ at time $s-h$. Its $\dot H^{-1/2}$ norm is at most $C\|V_N W_N\|_{3/2}\le C\|\nabla V_N\|_2\|W_N\|_2$ by dual Sobolev and Sobolev. This bounds the weighted projected advection because the Fourier majorant is nonnegative, the projection is contractive at each frequency and the derivative on the advected input gives its absolute frequency. The heat multiplier to $\dot H^1$ costs $\sup_{\rho\ge0}\rho^{3/2}\exp(-(r-s)\rho^2+\sqrt{r-s}\rho)\le C(r-s)^{-3/4}$. The linear term follows by maximizing $-x^2+x$.

Choose $0<h<1$ with $4C h^{1/4}(2e^{1/4})^2<e^{1/4}$. Continuity at finite N rules out a first hit of $2e^{1/4}$. Monotone convergence at $r=h$ gives a uniform bound for $\||\xi|e^{\sqrt h|\xi|}\widehat v(0)\|_2$. In particular the Fourier integral extends holomorphically to $|\operatorname{Im} y|<\sqrt h/2$ with a uniform bound, since $|\xi|^{-1}e^{-\sqrt h|\xi|/2}\in L^2(\mathbb R^3)$. This also controls the low frequencies without a uniform kinetic norm.

### Nonzero profile and exclusion of a fixed line

At normalized time zero put $W=(v\cdot\nabla)v$, $w_*=|W|$. Positive enstrophy growth gives
$$
 a<-\langle-\Delta v,W\rangle\le\sqrt a\|W\|_2,\qquad
 \|W\|_{3/2}\le\|v\|_6\|\nabla v\|_2\le C .
$$
Thus $\delta\le\|W\|_2^2\le\|W\|_\infty^{1/2}\|W\|_{3/2}^{3/2}$, so a translation can put a point where $w_*\ge c(\delta)>0$ at the origin.

If (2) fails, pick such records with the proposed constant $1/n$ and arbitrarily large X. In these units the integral of $w_*|\nabla(W/w_*)|^2$ over $w_*\ge1/n$ tends to zero. The analytic bound gives a translated subsequence converging locally in every spatial derivative to a real analytic $v_\infty$. The limit belongs to $L^6$ by Fatou and has bounded gradient. Its acceleration is nonzero at zero. On a fixed ball around zero the normalized accelerations are separated from zero. Local convergence forces the direction of the limiting acceleration to be constant on that ball. For a fixed unit vector d in this direction, the analytic identity theorem gives
$$
 (I-dd^\top)(v_\infty\cdot\nabla)v_\infty=0
 \quad\text{everywhere on }\mathbb R^3 .
$$
Only the two transverse components are continued analytically. We never divide by acceleration across its zeros.

Follow the **stationary** vector field $v_\infty$ in an auxiliary parameter. It is bounded and Lipschitz, so these curves are complete. Their transverse velocity is constant. A nonzero transverse velocity would drive the transverse position linearly to infinity. But $v_\infty$ tends uniformly to zero at infinity by its uniform continuity and finite $L^6$ norm (otherwise use disjoint balls). Thus $v_\infty=d f$. Incompressibility gives $d\cdot\nabla f=0$, so its acceleration vanishes, a contradiction. This proves (2), allowing sign reversals across zeros. The stationary curves serve only to test a spatial identity at one time.

On the set in (2), for sufficiently large records, $\log((g+b)/(H+b))\ge\ell/2$ by the bound in section 2. Also $\ell'\le C\nu k^2$ by the growth bound there. Consequently even the restricted angular contribution satisfies
$$
 \frac{D_{a,H}^{\,g\ge c_\delta\nu^2 k^3}}{\nu^2}
       \ge c'_\delta\,\ell\,\ell'
 \qquad(a\ge\delta,\ \text{late rising records}). \tag{3}
$$
No estimate here controls the waiting time between records.

## 4. Integrate with the record measure

Fix a prefix ending at t with $m=\ell(t)\gg1$. Use the last half of the record levels,
$$
 B_t=[0,t]\cap\mathcal R\cap\{m/2<\ell\le m\}.
$$
Its $\ell'\,ds$ mass is $m/2$ by the scalar chain rule. This is valid for arbitrarily many returns, partial first passages and a terminal drop. No interval of positive minimal length is needed. The endpoint m is used to test a prefix, never to set a threshold in the evolving equation.

Write $B_t^-=B_t\cap\{a<\delta\}$ and $B_t^+=B_t\setminus B_t^-$. For $F=H,F_s,F_q$, respectively, d in (1) is bounded below on this set by a constant times $m^\theta$ with $\theta=0,1/2,1$. This follows from $F\ge b$ and $(b+H)/(b+F)\ge H/(2F)$. Thus
$$
 \int_{B_t^-}\ell'\,ds
 \le o(m)+C\delta^{1/4}\left[I_r(F;t)+m^{-\theta} I_a(F;t)\right]. \tag{4}
$$
In (4) the two I integrals may also be taken on $B_t^-$ only. By (3) and monotonicity in F,
$$
 \nu^{-2}\int_{B_t^+}D_{a,F}^{\,g\ge c_\delta Z^3/\nu^4}\,ds
 \ge c''_\delta m\int_{B_t^+}\ell'\,ds . \tag{5}
$$
Suppose the bracket in (4) is at most $C_*m$ along some sequence. Fix $\delta>0$ so small that $C\delta^{1/4} C_*<1/8$, then take m large. The plus set must carry at least $m/4$ of record growth. Hence the left side in (5) is at least $c''_\delta m^2/4$.

* For parts 1 and 2, the proposed bounded ratio would indeed bound the bracket, since $L(s)\le1+m$ on the prefix. But it would also give $I_a=O(m^{1+\theta})=o(m^2)$, a contradiction.
* For part 3, if the claimed liminf were zero, pass to a subsequence with $I_a=o(m^2)$. The bracket is again $O(m)$, contradicting (5). Under the additional $O(m^2)$ angular bound the bracket is controlled on the entire indicated sequence, proving the further spatial restriction. Without that additional bound we assert only the unrestricted part 3.

The same proof uses only the last half of the levels for the necessary prices. For example even an upper of order m in part 1 along a sequence **on those last-half sets alone** suffices. One can shrink to any fixed positive fraction of the final levels.

## What is left

Equation (1) rules out efficient growth at small a for bounded price per log level. Equation (3) forces a growing angular cost at non-small a. Neither rules out paying that cost. The unproved estimate is an upper on the same trajectory, for example the [localized signed integral](SIGNED.md) of order $\nu^2(1+\ell)$ on a subsequence. No upper is inferred by comparing two lower bounds.

[Checks, assumptions and countertests](CHECKS.md) · [Original dynamics](../DYNAMICS.md) · [Earlier transfer](../page235/TRANSFER.md)
