# Proof checks and failure modes

These are separate derivations and countertests for the [record theorem](README.md) and its [signed transfer](SIGNED.md). They are internal checks. No external referee, separate agent or formal proof checker was used.

## 1. Normalizations and the small-a estimate

For the unforced solenoidal equation, testing against $-\Delta u$ eliminates the pressure by orthogonality. Independently,
$$
 -\langle-\Delta u,G\rangle
 =-\int\partial_j u_i\,\partial_j u_k\,\partial_k u_i
 =\int \omega^\top S\omega
 =-\frac43\int\operatorname{tr} S^3 ,
$$
where $S$ is the symmetric velocity gradient. For the middle equality one can test the curl equation against vorticity and use Plancherel. For the last one expand $\operatorname{tr}(\nabla u)^3=3\det\nabla u$ and integrate the null Lagrangian. These formulas give the same sign and $P\le C Z^{3/4} A_2^{3/4}$. In the half-enstrophy convention $Z_{\rm half}'=P-\nu A_2$. Here $Z'=2(P-\nu A_2)$.

A direct weak derivative check uses $V=G(1_{g>H} w^2/g)$. Its derivative in the radial direction is $w/\sqrt{g+b}$ and on the transverse plane is $w^2/g$. The first tends to zero at contact and so does the second. Thus the same two factors as in (1) result by differentiating a radial map, with no derivative of a discontinuous mask. Alternatively the transverse identity uses
$$
 g|\nabla e|^2=\sum_j |G\times\partial_jG|^2/g^3
$$
off zero. The test only uses this above positive thresholds. The low part can be checked by the nonnegative square
$\|\sqrt\nu(-\Delta u)+(G-V)/\sqrt\nu\|_2^2\ge0$. This recovers exactly the one-sided estimate with half of $\nu A_2$ in the production bound.

Dimensional checks with length and time units give $[k]=L^{-1}$, $[U]=L^5/T^2$, $[Z]=L^3/T^2$, $[A_2]=L/T^2$, $[P]=L^3/T^3$, $[G]=[H]=L/T^2$, $[B_0]=T^{-1}$, $[D_i]=L^4/T^3$ and $[Q_*]=[\nu^2]=L^4/T^2$. Both a and the log ratios are dimensionless. Direct substitution yields $G=\nu^2 k^3 W$, $P=\nu^3 k^3 P(v)$, $A_2=\nu^2 k^3 a$, and $\nu\int g|\nabla e|^2=\nu^3 k^2\int |W||\nabla (W/|W|)|^2$ with corresponding level sets. In particular (3) compares rates in the same units. The factor $a^{1/4}$ follows also from $\|\nabla v\|_3\le C\|\nabla v\|_2^{1/2}\|\Delta v\|_2^{1/2}$ at the normalized time zero.

## 2. Analytic compactness and rigidity

* The rescaled interval has available length $\nu k^2t$, which tends to infinity on unbounded finite-time records of fixed data. The normalized gradient bound is on the **past** interval. No uniform $\|v\|_2$ estimate was used.
* As a separate route to the smoothing bound, use $v\cdot\nabla v=\operatorname{div}(v\otimes v)$. The weighted convolution majorant of the tensor is the Fourier transform of $V_N^2$. Its $\dot H^{1/2}$ norm is bounded by $C\|\nabla(V_N^2)\|_{3/2}\le C\|\nabla V_N\|_2^2$ by dual Sobolev on each derivative. Divergence then yields the same $\dot H^{-1/2}$ estimate as in the direct advection argument. In either route the kernel singularity has power $3/4<1$. Using a truncated multiplier is essential to avoid assuming analyticity at restart.
* One may bypass the complex tube argument by differentiating the inverse transform. Cauchy with the exponential norm bounds every derivative of order n by $C(\int_0^\infty r^{2n}e^{-2\sqrt h r}\,dr)^{1/2}\le C_h n! h^{-n/2}$, since $\sqrt{(2n)!}\le 2^n n!$. These bounds pass to local smooth limits and imply real analyticity by Taylor's theorem. Translations preserve them.
* Loss of all acceleration by escape to spatial infinity is ruled out **before** taking a limit. Indeed $\int |W|^2\ge\delta$ while $\int_{|W|\le\epsilon}|W|^2\le C\sqrt\epsilon$. Choose a point in the remaining region as the origin. On a smaller ball the direction is defined. The proof does not identify directions across disjoint active components without analytic continuation.
* Another rigidity check uses volume preservation. If a transverse component of velocity is positive somewhere after orienting an axis, choose a bounded open set where that component exceeds a positive constant. Its image under the stationary flow has the same positive volume and stays in that velocity superlevel because the component is conserved along the flow. All images eventually lie outside arbitrarily large balls by directed displacement. This contradicts the finite volume of the superlevel from $L^6$. The argument uses incompressibility and completeness, with no physical assertion of a steady NS state.

## 3. Record and signed checks

The identity $\int_{\mathcal R} f(\ell)\ell'\,dt=\int_0^{\ell(t)}f(s)\,ds$ on a prefix follows first for continuous f by chain rule, then for interval indicators by approximation. A check on (4)–(5) is to consider the fraction of this mass on $a\ge\delta$ in the last half. If the normalized angular total is $o(m^2)$, (5) makes that fraction tend to zero for each fixed $\delta$. Then (4) forces the bracket divided by m to have liminf at least $1/(2C\delta^{1/4})$ for each such $\delta$. Sending $\delta$ down **after** taking limits gives the same contradiction to a bounded bracket. No quantitative analytic-continuation constant is needed. A superlogarithmic lower along all prefixes follows for parts 1–2. The argument does not give a superlogarithmic cost on every single doubling.

For the transfer check, subtract the exact angular loss first. The retained angular coefficient in $Q_*'$ is $1-(1-\beta)=\beta$ after replacing the full contraction by $E_F'+D_{r,F}+D_{a,F}+v_F$. The negative threshold velocity cancels the last term. The endpoint $E_F(t)$ remains nonnegative. For fixed $F=0,\ \beta=1/4$ this is precisely the original quarter account. At the critical weight $w=1/L$, $-dw=d\ell/L^2$ has the favorable sign. A signed primitive converging at the endpoint would not by itself control arbitrary variable weights.

## 4. Countertests

**Periodic failure of the fixed-line exclusion.** On the $2\pi$ torus, in volume means, use initial velocity
$$
 u=(\sin y,0,\sin x-c\cos x\sin y).
$$
It is real analytic, solenoidal and has $G=(0,0,\sin y(\cos x+c\sin x\sin y))$. The direction is constant up to sign, so $D_a=0$ under the original weak entropy definition. Direct orthogonality gives $Z=1+c^2/2$, $A_2=1+c^2$, $P=c/4$. For $c=1$, $\nu=1/100$ we get $Z'=23/50>0$. This also extends for short positive time as a decaying shear and a passive vertical component independent of the vertical coordinate. It defeats a domain-free instantaneous rigidity claim. It is not a counterexample to the large-record theorem, even on a torus. The whole-space argument cannot treat a periodic field as a finite-$L^6(\mathbb R^3)$ profile.

**Tao test.** Write a modified solenoidal equation as $u_t-\nu\Delta u=-\mathbb P G+f$. Even if $\langle u,f\rangle=0$, the record law has an extra $2\langle-\Delta u,f\rangle$. Thus both the small-a reduction and the lower on the true advective acceleration at $a\ge\delta$ can fail. The analytic estimate would require control of the additional weighted mild input. Even granting analyticity separately, rigidity is only a kinematic fact about the true G. The material entropy also gains $-\int(f\otimes u+u\otimes f):B_F$. The projection pricing and monotone-weight identity survive as algebra, but cannot pay these terms. No step deduces regularity from kinetic orthogonality alone.

**Rejected shortcuts.** An isolated pressure reversal gives neither a bound on the joint source nor on reactivation. A sampled sign of the retained source can change under repartition. A rolling record used to differentiate a threshold cannot replace Z in the physical dynamics. Setting $\delta=0$ in (2), dropping the angular cost from part 1, replacing signed sums by bounded absolute variation, omitting the off-record entropy return, or concluding a uniform power law from qualitative compactness would each exceed what was proved.

## Input trace

The supplied interband analysis (pp. 7–11) motivates combining the enstrophy pairing and material entropy. The dated synthesis (pp. 9–10 in its printed numbering) motivates record integration. The pressure-reversal note (p. 2) and the project review (pp. 5, 9, 11) motivate retaining adverse signs and checking oscillatory returns. None is used as a proof of the new rigidity or record conclusion. The [simultaneous interband update](../JOINT_INTERBAND_MATERIAL_HEAT_TAIL_CLOSURE.md) uses a distinct radial heat argument. Its separate dyadic claims are not hypotheses of this proof. No supplied files are redistributed.
