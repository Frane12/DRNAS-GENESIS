# A logarithmic necessary price for extreme regeneration on ℝ³

**Partial result. The upper bound is open.** Use a smooth unforced finite-energy solution on every compact subinterval of a finite horizon, with smooth bounded initial velocity, finite initial enstrophy and initial G entropy. Work with Lebesgue integrals on ℝ³. Assume sufficient Sobolev regularity on each such interval for the identities below, without using a uniform Sobolev bound in the estimates. Zero data are trivial. Use the fixed b and the exact definitions of [G entropy](../MATERIAL_G_LOG_ENTROPY_GEOMETRIC_DEFECT_AND_CONTINUATION.md) and [the joint gate, section 3](../MATERIAL_G_JOINT_DONOR_RECEIVER_AND_ENTROPY_GATE.md).

Write $A_{ij}=\partial_j u_i$, $G=Au$, $g=|G|$, $P$ for Leray, $U=\|u\|_2^2$, $Z=\|A\|_2^2$, $X(t)=\max_{[0,t]}Z/Z_0$, $w=\sqrt{g+b}-\sqrt b$. Set
$$
 E=\int[(g+b)\log(1+g/b)-g],\quad
 D_r=4\nu\|\nabla w\|_2^2,\quad D=D_r+D_a,
 \qquad J=E-E(0)+\int_0^tD_r.
$$
Here $D_a=D_{ang}$. There is an absolute finite $K>0$ such that
$$
 \liminf_{X\to\infty}\frac{J}{\nu^2\log X}\ge\frac1{2K},
 \qquad
 \liminf_{X\to\infty}\frac{R_e}{\nu^2\log X}\ge\frac1{2K}.
$$
Both statements are conditional on unbounded records in finite time. This strengthens the necessary scale. It permits an upper of order $o(\nu^2\log X)$ on a subsequence as a sufficient criterion. **No such upper is established here.**

## 1. Integrated gradient of projected heat flow

Put $h_a(x)=(4\pi a)^{-3/2}\exp(-|x|^2/(4a))$. The kernel for $\partial_k e^{a\Delta}P_{ij}$ is
$$
 K_{kij}(a,x)=\delta_{ij}\partial_k h_a+
                 \int_a^\infty \partial_{kij}h_s\,ds.
$$
Indeed Fourier transformation gives $i\xi_k e^{-a|\xi|^2}(\delta_{ij}-\xi_i\xi_j/|\xi|^2)$. With Frobenius norms take
$C_j=\sup_x(1+|x|^2)^{(3+j)/2}|\nabla^j h_1(x)|$ for $j=1,3$, and $K=\sqrt3 C_1+C_3/2$. These suprema are finite by Gaussian decay. Scaling and integration of $(s+|x|^2)^{-3}$ give
$$
 |K_{kij}|_{\rm tensor}\le K(a+|x|^2)^{-2}.
$$
For each a **before** integrating time, the radial decreasing majorant and Hardy–Littlewood rearrangement bound the convolution uniformly over all translations by its pairing with $|v|^\#$, the symmetric decreasing rearrangement. Thus
$$
 \int_0^\infty\|\nabla e^{\nu t\Delta}Pv\|_\infty\,dt
 \le \frac K\nu I(v),\qquad
 I(v)=\int_{\mathbb R^3}\frac{|v|^\#(x)}{|x|^2}\,dx.
$$
Tonelli applies to the positive majorant. The maximizing translation can change with a. Taking a spatial supremum after the time integral would not justify this direction. $I(u_0)$ is finite by boundedness on the rearranged unit ball and Cauchy–Schwarz outside it.

## 2. Radial payment and records

For fixed $L>0$, set $c_L=(\sqrt{1+L}+1)/(\sqrt{1+L}-1)$. Then
$g\le c_L w^2+\min(g,Lb)$. Rearrangement commutes with both increasing scalar functions of g. Hardy and Pólya–Szegő imply
$$
 I(G)\le 4c_L\|\nabla w\|_2^2+
 C (Lb)^{2/3}\|G\|_1^{1/3}.
$$
Indeed $w^2\le g\in L^1$. For the clipped term split at radius $(\|G\|_1/(Lb))^{1/3}$, with zero handled separately. Inside use $4\pi Lb$ times the radius and outside use mass divided by radius squared. Since $\|G\|_1\le\sqrt{U_0Z}$, this last price integrates on every prefix of $[0,T)$, bounded by
$C(Lb)^{2/3}U_0^{1/6} T^{5/6}(U_0/(2\nu))^{1/6}$.
Only the kinetic identity $U'=-2\nu Z$ is used here. T can be any fixed finite upper horizon for the prefixes.

Apply the preceding estimate separately to every impulse in
$u=e^{\nu t\Delta}u_0-\int_0^t e^{\nu(t-s)\Delta}PG(s)\,ds$.
The triangle inequality and Tonelli yield
$$
 \int_0^t\|A\|_\infty\le C_{0,L,T}+Kc_L\nu^{-2}\int_0^t D_r .
$$
The strain production identity $Z'/2=-\int A:A^2-\nu\|\Delta u\|_2^2$ follows by differentiating the equation, integrating transport and using $\int A:\nabla^2p=0$. Hence $Z'\le2\|A\|_\infty Z$. Evaluate at an actual maximizing time in $[0,t]$, then extend the nonnegative integral to t. This includes all troughs and unfinished excursions. Consequently
$$
 J(t)\ge\int_0^t D_r-E(0)\ge \frac{\nu^2}{2K c_L}\log X(t)-C_{data,L,T}.
$$
First take the liminf at fixed L, then let L tend to infinity. No estimate uniform in L of the additive constant is needed.

## 3. Transfer without reusing dissipation

Write $q=\int T_G:B$, $B=\nabla\psi$, $\ell=\int T_l:B$, and $m$ for the integrated bounded-receiver payment after removing $T_l$. Thus $q=E'+D$, $r=R_e'=q-\ell-m-3D_a/4$. For each $0<\eta\le1/4$ use the **same** low tensor once, with
$$
 C_\eta=\|T_l\|_2^2/(4\eta\nu b)+\int |(T_G-T_e-T_l):B|,
 \qquad |\ell+m|\le\eta D+C_\eta .
$$
The finite integral of this price is checked in [the dynamics note](DYNAMICS.md). Substitution gives
$$
 R_e\ge (1-\eta)J+\eta(E(t)-E(0))+(1/4-\eta)\int_0^tD_a-\int_0^t C_\eta.
$$
Take the liminf first and $\eta\downarrow0$ last. This is a family of alternative proofs, never a sum of the quarter payment and a second payment. The original quarter inequality alone also gives a logarithmic lower with coefficient $3/(8K)$.

## 4. Independent checks and limitations

* Layer cake gives $I(v)=4\pi(3/(4\pi))^{1/3}\int_0^\infty |\{|v|>s\}|^{1/3}ds$. Independently, for an indicator of volume V, convolution with the majorant is bounded by $K\min(V/a^2,\pi^2/\sqrt a)$. Splitting at $a=V^{2/3}$ and integrating reproduces the same Lorentz exponent without commuting a supremum and an integral. For $w^2$, direct radial integration by parts $\int_0^\infty W^2dr=-2\int rWW'dr$ for smooth compact radial W, then Cauchy and density, gives the factor 4 used above.
* Taking curl gives $Z=\|\omega\|_2^2$ and $Z'/2=\int\omega\cdot A\omega-\nu\|\nabla\omega\|_2^2$. This gives the same record bound. Direct subtraction also gives $R_e-J=\int(D_a/4-\ell-m)$, checking the transfer signs.
* With length and time units, $[G]=[b]=L/T^2$, $[B]=L^{-1}$, $[T_G]=L^2/T^3$, $[E]=[J]=[R_e]=[\nu^2]=L^4/T^2$, $[D]=L^4/T^3$, $[I(G)]=L^2/T^2$. Under NS dilation $u_\lambda=\lambda u(\lambda x,\lambda^2t)$, with b scaled by $\lambda^3$, $D_r$ scales by $\lambda^2$, as does $I(G)$. X is dimensionless.
* For a Tao averaged nonlinearity write $u_t-\nu\Delta u=-PG+F$ with solenoidal F. The impulse estimate picks up $K\nu^{-1}\int I(F)$ and $Z'/2$ picks up $\langle-\Delta u,F\rangle$. Kinetic orthogonality pays neither. Also $E'+D$ changes as detailed in the dynamics note. The heat lemma alone is linear and cannot discriminate. Its use to deduce a physical G price depends on these three unforced identities.
* The proof uses Euclidean symmetrization and a Euclidean heat kernel. None of the periodic quadratures supplies an estimate of the missing upper. No physical cubic dissipation is used.
