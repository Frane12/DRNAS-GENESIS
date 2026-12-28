# Signed material evolution, cost of renewal and a causal storage

**Exact identities and a conditional reduction. No subcritical upper proved.** Use the smooth finite prefixes and notation of [LOG_PRICE](LOG_PRICE.md). All flux tensors have divergence on their second index. Write a dot for $\partial_t+u\cdot\nabla$, $Q=I-P$, $p_i=\partial_i p$, $H=PG$, $V=2\nu AA^T$,
$$
 \mathcal T(Y)=-QY\otimes u+u\otimes PY,\qquad T_G=\mathcal T(G)+V.
$$

## Evolution on the full equation

Since $\nabla p=-QG$, the unforced equations give
$$
 \dot u=-\nabla p+\nu\Delta u,\quad
 \dot A=-A^2-\nabla^2p+\nu\Delta A,
$$
$$
 \dot G=\nu\Delta G-(\nabla^2p)u-A\nabla p-AG
             -2\nu\sum_k(\partial_k A)\partial_k u
          =\nu\Delta G-\operatorname{div}T_G.
$$
The first form comes from differentiating $Au$. As an independent sign check expand the second form using $\operatorname{div}u=\operatorname{div}H=0$ and $\partial_j A_{jk}=0$ after summing j. The two pressure terms are distinct. For the material evolution of the mixed flux use $\dot V=2\nu(\dot A A^T+A\dot A^T)$. In diffusive form $\dot V-\nu\Delta V$ contains the **negative** $-4\nu\sum_k\partial_k A(\partial_k A)^T$ in addition to the symmetric products with $-A^2-\nabla^2p$.

Let $e=G/g$, $f=\log(1+g/b)/g$, $d=1/(b+g)$, $W=fI+(d-f)ee^T$, $B=W\nabla G=\nabla\psi$, and $\psi=fG$. The radial and angular dissipation densities are
$D_r(x)=\nu d|e^T\nabla G|^2$ and $D_a(x)=\nu f|(I-ee^T)\nabla G|^2$.
Use $W(0)=I/b$ and the almost everywhere zero gradient on the zero set. Then
$$
 \dot B=\nabla(W\dot G)-BA
       =W\nabla\dot G+DW[\dot G]\nabla G-BA.
$$
In the second formula $\dot g=e\cdot\dot G$, $\dot e=(I-ee^T)\dot G/g$, $f'=(d-f)/g$, $d'=-d^2$ off zero. The first weak formula needs no division at zero. $W$ is locally Lipschitz, so this gives the a.e. derivative on compact smooth prefixes. The commutator follows also by differentiating each material trajectory's inverse deformation gradient. The derivative of $D_a(x)$ away from zero is
$$
 \nu f'\dot g |C|^2+2\nu f C:
 [(I-ee^T)(\nabla\dot G-\nabla G A)-(\dot e e^T+e\dot e^T)\nabla G],
 \qquad C=(I-ee^T)\nabla G.
$$
Do not infer absolute continuity of the separated angular integral across zeros from this formula.

For a time threshold F put $Y_F=(g-F)_+e$. Off the active surface
$$
 \dot Y_F=1_{g>F}[(\dot g-F')e+(g-F)\dot e].
$$
The continuous clip has no jump. For $R=P,Q$ put $R^\bullet Y=R\dot Y+[u\cdot\nabla,R]Y$. The full derivative is
$$
 \dot{\mathcal T(Y)}=-Q^\bullet Y\otimes u-QY\otimes\dot u+
                     \dot u\otimes PY+u\otimes P^\bullet Y.
$$
This includes the nonlocal transport of the clipped donor. Direct Eulerian differentiation followed by adding $u\cdot\nabla\mathcal T(Y)$ verifies both commutators.

## Thresholds and moving interfaces

Let $z=1+Z/Z_0$, $F_1=F_0 z^{1/5}$, $F_2=F_0 z^{1/2}$, $H_c=H_0 z^{3/8}$. The four positive bases $F_0,H_0,K_0,\Lambda$ can all be multiplied by the same positive, bounded, absolutely continuous factor $a(t)$, bounded away from zero. Denote the scaled thresholds by the same symbols. Put
$$
 h=1_{|B|>\Lambda},\quad v=1_{|u|>H_c},\quad k=1_{|A|>K_0},\quad
 L=\mathcal T(G-Y_{F_1})+(1-k)V,\quad
 C_1=\mathcal T(Y_{F_1})+kV,\quad C_2=\mathcal T(Y_{F_2}).
$$
Here $L=T_l$. The actual extreme tensor and the joint signed density are
$$
 T_e=h C_1+(1-h)v C_2,\qquad j=T_e:B-3D_a(x)/4.
$$
Hence $\dot j=\dot T_e:B+T_e:\dot B-3\dot D_a(x)/4$ on smooth pieces, with
$$
 \dot T_e=h(\dot{\mathcal T(Y_{F_1})}+k\dot V)+
 (1-h)v\dot{\mathcal T(Y_{F_2})}
 +\dot h(C_1-vC_2)+(1-h)\dot v C_2+h\dot k V .
$$
Each indicator $1_{y>c}$ contributes $\delta(y-c)(\dot y-c')$, where $\dot y$ is the normalized contraction with the field derivative and
$c'/c=a'/a+\alpha Z'/(Z_0+Z)$ for $\alpha=0,3/8,1/5,1/2$ as appropriate. For a changing base use its own logarithmic velocity instead of $a'/a$. This includes falls from records. With a record threshold use $M'/(Z_0+M)$ instead, $M=\max_{[0,t]}Z$.

Surface formulas require regular levels and consistent traces. In general replace **all** indicators by simultaneous smooth right transitions $\chi((y-c)/\epsilon)$, zero up to zero and one from one onwards, and differentiate the product before taking its distributional limit. The bounded products converge by dominated convergence on smooth prefixes, including threshold plateaus. This defines the derivative of the sum, without positing a finite variation bound or multiplying distributions. Use the same distributional convention for angular differentiation via the original locally integrable density. Spatial transport integrates out by incompressibility and cutoff. When differentiating the flux with respect to the common factor alone, hold the state fixed and substitute $\dot y=0$, $c'=c a'/a$, $\dot u=\dot A=\dot G=\dot B=0$ in the ordinary parameter derivative (omit transport commutators). Thus threshold motion alone has no sign.

## One payment for the entire split

Let $M_b=T_G-T_e-L$. Exactly
$$
 M_b=(1-h)[kV+(1-v)\mathcal T(Y_{F_1})+
              v\mathcal T(Y_{F_1}-Y_{F_2})].
$$
With $\ell=\int L:B$, $m=\int M_b:B$, $q=\int T_G:B$, define the signed cost $c=\ell+m-D/4$. For every threshold choice
$$
 r+c=q-D/4-D_a\,3/4=3J'/4+E'/4.
$$
In particular $r+c$ is exactly invariant. The upper cost in the experiments is
$C_{1/4}=\|L\|_2^2/(\nu b)+\int|M_b:B|$. Completing one square checks this estimate,
$$
 c=m+\nu^{-1}\int L:WL-
 \tfrac\nu4\int(\nabla G-2L/\nu):W(\nabla G-2L/\nu).
$$
Thus a threshold minimizing r pays the **entire** signed difference in c. The upper cost may change. Instantaneous partition, even with measurable thresholds, involves no time derivative. If one stores a function of the selected rate, the derivative and jump costs below apply.

On ℝ³, $\|G\|_1\le\sqrt{UZ}$. By boundedness of P,Q on $L^6$, interpolation of velocity and $|G-Y_{F_1}|\le\min(g,F_1)$,
$$
 \|L\|_2^2\lesssim F_1^{5/3}U^{2/3}Z^{2/3}+\nu^2K_0^2 Z.
$$
For $M_b$ use $\|u1_{|u|\le H_c}\|_6\le H_c^{2/3}U^{1/6}$, $\|Y_{F_1}\|_{6/5}\le\|u\|_3\sqrt Z$ and $\|Y_{F_1}-Y_{F_2}\|_{6/5}\le F_2^{1/6}(UZ)^{5/12}$, with projection **before** restricting receivers. Hence
$$
 \int|M_b:B|\lesssim\Lambda[\nu Z+H_c^{2/3}U^{5/12}Z^{3/4}
                       +F_2^{1/6}U^{5/12}Z^{11/12}].
$$
The three endpoint exponent sums are $1/3+2/3$, $1/4+3/4$ and $1/12+11/12$. All costs are integrable by energy and finite horizon. Unbounded adaptation would need these actual costs rechecked. The units of $F_i,H_c,K_0,\Lambda$ are respectively acceleration, speed, inverse time and inverse length.

## Regeneration on any interval, including cut cycles

For a scalar rate y put $p=y_+$, $n=y_-\ge0$, $W_y=p/Z$, $\sigma_y=UW_y/(2\nu)$. For absolutely continuous rates (or BV with right traces, using Stieltjes integrals), the exact price on any $[a,b]$ is
$$
 \int_a^b y=\sigma_y(a)-\sigma_y(b)
   +\frac1{2\nu}\int_{(a,b]} U\,dW_y-\int_a^b n.
$$
This follows by parts from $dU=-2\nu Z\,dt$. Independently, for an AC rate, substitute
$dW_y=1_{y>0}(\dot y/Z-y Z'/Z^2)dt$ with an ordinary time derivative of the scalar. Reversing the order of integration in
$\int_a^b Z(s)[W_y(a)+\int_{(a,s]}dW_y]ds$
gives the identical two boundary terms. A positive renewal after a drop costs the increase in $p/Z$ weighted by the kinetic energy still present, less the similarly weighted decreases. Both signs of $Z'$ matter. For a complete positive excursion the two zero endpoints vanish. On an unfinished excursion retain the initial value and subtract the terminal value. Summing adjacent intervals cancels shared endpoints. At an adaptive jump the storage changes by $U\Delta p/(2\nu Z)$, including a jump into or out of the positive set. For continuous adaptation include the parameter derivative above in $p'$ whenever the chain rule applies.

For $y=r$ there is no general BV assertion. An exact version valid even then uses one-sided averages $W_{y,h}(s)=h^{-1}\int_{s-h}^s W_y$ extending by zero before time zero. Use the same price formula with $W_{y,h}$ on the right, and add $\int_a^b Z(W_y-W_{y,h})$ there. This correction tends to zero on every fixed smooth prefix by local $L^1$ convergence. Take the limit of the **combined** right side. No limit of positive variations alone is claimed. Equivalently, on any interval the exact net regeneration of $r_+$ is $\int_a^b r+\int_a^b r_-$, with the first integral obtained from the next smooth formula. This handles arbitrary sign sets and avoids imposing transversal crossings.

## Causal nonnegative storage and the surviving term

Take the unmasked $y=q$ so that $q'=\int(\dot T_G:B+T_G:\dot B)$, with the full commutators above. This derivative exists a.e. and q is locally absolutely continuous by the Sobolev product rules and local Lipschitz bound for W. On a nonzero smooth prefix $Z>0$ (if it reaches zero the forward solution vanishes and records stop). The exact unregularized formula on any subinterval is
$$
 \int_a^b r=\sigma_q(a)-\sigma_q(b)+
 \int_a^b\left[\frac{U}{2\nu}W_q'-q_- -3D_a/4-\ell-m\right]dt .
$$
In particular all interface motion has disappeared from this **unmasked** storage. It remains in the exact signed partition at each instant.

Choose $0<\eta\le1/4$. The nonnegative causal candidate
$$
 S=\eta E+(1+\eta)\sigma_q
$$
has units of $\nu^2$. Its initial value depends only on the data. Use the lower estimate $\ell+m\ge-\eta D-C_\eta$ once and $D=q-E'$ to obtain
$$
 r+S'\le C_\eta+\mathcal R_\eta,\qquad
 \mathcal R_\eta=(1+\eta)\left[
 \frac{U}{2\nu Z}1_{q>0}\left(q'-\frac{qZ'}Z\right)-q_-\right]-3D_a/4.
$$
This inequality is an alternative estimate on r. It does not add another quarter of dissipation to the lower transfer. There is also a direct route without any split expenditure,
$$
 J'+\sigma_q'=\frac{U}{2\nu}W_q'-q_--D_a .
$$
The exact obstruction for this candidate is an upper on the **signed integral** of $\mathcal R_\eta$ on unbounded record prefixes. A liminf strictly below $1/(2K)$ after division by $\nu^2\log X$ suffices by the strengthened lower. The user's smaller cube-root target would follow directly from the same target on this integral, since $S(t)\ge0$ and $\int C_\eta$ is finite. Neither estimate follows from the storage identity. Indeed reintegrating the derivative alone recovers the original positive production with its endpoints. No future record or singular time enters S.

A genuine paid portion is obtained on $q_+/Z\le L_0$ for any fixed dimensional $L_0$, where production costs at most $L_0 U_0/(2\nu)$. More precisely replace $W_q$ throughout the storage by $(q_+/Z-L_0)_+$, adding $(1+\eta)\min(q_+,L_0 Z)$ on the right. The remaining derivative now only acts above this level. If $L_0$ moves, use the additional term
$-(1+\eta)U1_{W_q>L_0} L_0'/(2\nu)$
and the actual cost of the new cap. A falling cap can create storage. This check also follows by differentiating $q_+=\min(q_+,L_0Z)+Z(W_q-L_0)_+$ in integrated form.

## Discrimination and failed candidates

For the Tao comparison $\dot u=-\nabla p+\nu\Delta u+F$ with $P F=F$ and $\int u\cdot F=0$, $\dot A$ gains $\nabla F$, $\dot G$ gains $AF+(\nabla F)u$, and $T_G$ in the entropy equation becomes $T_G-F\otimes u-u\otimes F$. Recomputing $\dot B$, $\dot V$, donor and mask velocities uses these altered tangents. The physical definition of q then gives $E'+D=q-\int(F\otimes u+u\otimes F):B$. The same extra contraction enters the split identity and the storage proof, and $Z'$ gains $2\langle-\Delta u,F\rangle$. If q itself is changed to the forced flux, its derivative includes derivatives of the extra tensor and the original gate leaves that tensor unpaid.

* The scalar renewal formula, the cap, and kinetic payments survive averaging. They cannot alone exclude a cascade. The physical equation is needed at the unresolved derivative and at the heat impulse step.
* Instantaneous nonpositivity is unnecessary and unsupported. A periodic positive sample only tests the discretization. A universal instantaneous claim on ℝ³ would need a separate analysis.
* Changing the partition cannot lower $r+c$. Dropping c or interface costs gives a spurious benefit. Even minimizing $r+C_{1/4}$ controls an upper estimate only if the resulting full time integral is bounded.
* Replacing $q'$ by a derivative of $\int T_e:B$ without commutators and moving boundaries loses terms. Discarding all negative variation loses the very cancellation tested here.
* Kinetic energy bounds the weight U but gives no bound on the positive variation of $q_+/Z$. The identities supply no certified subcritical storage, and no global regularity conclusion.
