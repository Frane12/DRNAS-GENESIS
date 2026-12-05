# NS R3 Z-COLLAPSE08 — critical axial feeding threshold and logarithmic excess

Research-only sequel to #278 (dedicated CI 47561469832 succeeded). Actual classical unforced incompressible NS on R3, positive viscosity, divergence-free smooth finite-energy H^s data (s>5/2, sufficient regularity on compact interior prefixes). Use the standard H1 continuation theorem. No assumptions of axisymmetry, a single vortex, self-similarity, a physical minimum length, or universal smallness. No claim of novelty or global regularity. Existing main, registry, scheduler and proof memory untouched.

## 1. Two simultaneous estimates on the actual solution

Let omega=curl u, S=(grad u+grad u^T)/2, sigma=(omega/|omega|)^T S (omega/|omega|) where omega!=0 and zero otherwise. For a fixed spatial direction z (or a measurable time-dependent spatially constant unit direction with orthonormal complement) write
    Z=||omega||_2^2, P=||partial_x omega||_2^2+||partial_y omega||_2^2,
    Q=||partial_z omega||_2^2,
    B=esssup_(x,y) int_R sigma_+(x,y,z) dz.
Suppose B^2 is locally integrable in time on the terminal interval where the criterion is applied. All estimates are on compact smooth subintervals; no derivative of a time-varying direction occurs. For nontrivial solutions with hypothetical finite maximal smooth time T, Z>0 on the prefix (Z=0 implies u=0 in L2 and continuation).

The exact enstrophy identity is Z'/2+nu(P+Q)=int sigma |omega|^2. The 1D H1 bound sup |f|^2<=||f||_2||f'||_2 holds also for vector f by using the derivative of |f|^2 and the two half-lines. Slice in z and use Cauchy-Schwarz in x,y, then complete a square:
    int sigma |omega|^2 <= B sqrt(Z Q),
    B sqrt(Z Q)-nu Q <= B^2 Z/(4 nu).
Consequently
    (log Z)' + 2 nu P/Z <= B^2/(2 nu).                  (I)
Here P uses the full vector derivative, not only the derivative of the vorticity magnitude. If B=0, sigma_+=0 almost everywhere, so the exact identity directly gives Z'+2nu(P+Q)<=0. The functional B measures positive stretching on all parallel lines, not merely the geometric height or connectivity of one vortex.

Independently, Calderon-Zygmund gives ||grad u||_3<=C||omega||_3. The anisotropic Sobolev inequality ||omega||_6<=C prod_i ||partial_i omega||_2^(1/3) follows by volume-preserving diagonal scaling of the ordinary Sobolev inequality: if a_i=||partial_i omega||_2>0, apply it to omega(b_1 x,b_2 y,b_3 z) with b_i=(a_1 a_2 a_3)^(1/3)/a_i; a zero a_i implies the L2 field is zero. Interpolate L2 and L6, and bound a_x a_y<=P/2. Then
    |int sigma |omega|^2| <= C Z^(3/4) P^(1/2) Q^(1/4)
                          <= nu Q + C1 nu^(-1/3) Z P^(2/3).
Thus
    (log Z)' <= C2 nu^(-1/3) P^(2/3).                   (II)
The constants are independent of axes and viscosity. No numerical value is needed. The ordinary isotropic estimate yields Z'<=C nu^(-3) Z^3 by GN and Young. If T is finite maximal, H1 continuation and energy imply Z unbounded as t approaches T. Integrating (Z^-2)' >= -2C nu^-3 toward a sequence with Z->infinity gives
    Z(t)>=c nu^(3/2) (T-t)^(-1/2).                      (III)
This is the classical Leray lower rate.

## 2. Endpoint exclusion

Fix t0<T and suppose (T-t)B(t)^2<=nu a.e. on (t0,T). Integrate (I) dropping P to get Z(t)<=C0/(sqrt(T-t)); use (III) and integrate (I) without dropping P to obtain int_(t0)^T P/Z dt<infinity. Holder gives
    int_(t0)^t P^(2/3) <= (int P/Z)^(2/3) (int Z^2)^(1/3)
                       <= C (log((T-t0)/(T-t)))^(1/3).
Integrate (II). Its upper bound on log(Z/Z(t0)) grows as the cube root of the log, contradicting (III), whose lower bound grows as half of the log. This proves conditional continuation even at the exact endpoint 1. It is not a proof that the endpoint condition holds for every NS solution.

## 3. Stronger integrated logarithmic excess gate

Set tau=T-t, tau0=T-t0, s=log(tau0/tau) (so ds/dt=1/tau). Define dimensionless
    W(s)=sqrt(tau) Z(t)/nu^(3/2),
    p(s)=nu tau P(t)/Z(t)>=0,
    K(s)=tau B(t)^2/nu,
    A(s)=1/2 int_0^s (K(v)-1) dv.
Then (I)-(III) become
    (log W)' +2p <= A',
    (log W)' +1/2 <= C2 (p W)^(2/3),
    W>=c>0,                                                (IV)
where primes are now in s. Define F(s)=exp(-2 int_0^s p) so F(0)=1, F'=-2pF<=0 and int_0^infty(-F')<=1. From the first inequality,
    W<=W(0) e^A F,
    pW<=W(0)e^A (-F')/2.
Integrating the second inequality gives
    log(W(s)/W(0))+s/2 <= C3 int_0^s e^(2A/3)(-F')^(2/3).
Sufficient condition for continuation:
    sup_(s>=1) (1+s)^(-3) int_0^s e^(2A(v)) dv < infinity.  (V)
Indeed for any fixed S, the integral on [0,S] is finite (A locally absolutely continuous, F absolutely continuous). On [S,s] Holder bounds it by
    (int_S^infty -F')^(2/3) (int_S^s e^(2A))^(1/3)
    <= C (int_S^infty -F')^(2/3) (1+s).
Divide by s, take limsup as s->infinity, then let S->infinity. The right-hand side of the integrated inequality is o(s). The left-hand side is at least s/2+log(c/W(0)), contradiction. In particular (V) follows from A(s)<=log(1+s)+C0 for a finite constant C0. This permits supercritical instantaneous K, e.g.
    K(s)<=1+2/(1+s).
In physical variables a simple sufficient bound is
    (1/nu) int_(t0)^t B(v)^2 dv <= s+2 log(1+s)+C
uniformly as t->T. For any hypothetical finite maximal time the normalized integral in (V) must be unbounded; in particular limsup_(s->infty)(A(s)-log(1+s))=+infinity. No fixed numeric rate of excess above the log is established.

## 4. Scalar negative control: the limitation is real

For every delta>0 put beta=1+delta/2, p0=delta/4, W=W0(1+s)^beta, p=p0(1+s)^(-beta), K=1+2(1+delta)/(1+s), A=(1+delta)log(1+s). Then (log W)' +2p <= (beta+2p0)/(1+s)=A'. For any C2>0 choose W0 sufficiently large so C2(p0 W0)^(2/3)>=beta+1/2. This gives the second inequality in (IV), and W is bounded below. Reconstructing Z=nu^(3/2) W/sqrt(tau), the global scalar enstrophy integral is finite since int_0^infty exp(-s/2)(1+s)^beta ds<infinity. Thus the two scalar inequalities and an ordinary energy-integrable enstrophy do not by themselves exclude A>(1+delta)log(1+s) at arbitrarily small delta. These are scalar functions, NOT a velocity or vorticity field and NOT a PDE counterexample; they need not saturate any spatial estimate. The control demonstrates a genuine limitation of the inference, not a sharp NS threshold.

## 5. Scope and admission

The mathematical proof is analytic, using the ordinary Sobolev/CZ/H1 theory and elementary inequalities. The exact local arithmetic replay checks Young, normalization dimensions and rational scalar negative controls. It does not certify continuum validity independently or execute native CORE. Dedicated CI requested, independent continuum review PENDING, universal regularity UNKNOWN. Open proof obligation: derive (V) or the simpler logarithmic excess bound for the SAME actual solution from its momentum and vorticity dynamics, not assume a threshold. In particular, geometric loss of one vortex is not enough unless it entails a bound on the globally defined feeding functional. No new active registry or proof-memory admission.