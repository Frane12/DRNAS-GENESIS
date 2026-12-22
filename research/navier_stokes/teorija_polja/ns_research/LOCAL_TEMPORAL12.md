# DRNAS LOCAL-TEMPORAL12 — active signed source and spectral leakage

No DNS, extra fitted memory, or SAT search. Refer to FEEDBACK10 for
the fixed-R far bound and LOCAL-DISSIPATION11 for the exact material
transport, diffusion and filtered-pressure equations.

## Active signed identity, including recharge

Take Z=||ω||²/2, dτ=Zdt, Q_n=(B_near−D)/Z², Q_f=B_far/Z²,
U_n=(B_near−D)'/Z³, and J_n=∫(Q_n)_+²dτ. For every smooth prefix,

    ∫_(Q_n>0) U_n dτ
      = Δ(Q_n)_+ + 2J_n + 2∫Q_f (Q_n)_+ dτ.

All time integrals are over the same elapsed interval. Each completed
active component between zero crossings has zero endpoint contribution;
an initial or terminal truncated component need not. No resetting
the clock at inactive intervals, and switching to the local set h>0
would describe a different observable. If there are infinitely many
components on a smooth finite prefix, the a.e. positive-part chain
rule gives the identity without counting their number.

Since J_f=∫Q_f²dτ is controlled at fixed R, the cross term is
bounded by √(J_f J_n). Therefore uniform upper boundedness of the
signed active integral alone is **equivalent** to uniform upper
boundedness of Δ(Q_n)_++2J_n (and implies finite J_n); merely naming
that signed integral is not an independent closure. This does not
assert J_n alone bounds the terminal positive amplitude. A separate
PDE mechanism must control the activated source. The transport/
diffusion law for local h retains its signed boundary exchange;
integrating h_+ instead loses potentially decisive cancellation.
The finite exact example checks two recharges with the full identity.

## Full versus Galerkin at one fixed bandlimited state

Let P_N be an orthogonal cubic Fourier cutoff, P be Leray projection,
K_R=I−ball average, S_n=K_R S, and u=P_Nu. At the same initial field
the difference of NS and Galerkin time jets is

    δu_t = (I−P_N)P[−(u·∇)u] =: W_N.

The variational derivative of B_near with respect to velocity is

    G_R = P[curl(2 S_nω) − div K_R(ω⊗ω)].

The first term comes from the two copies of curl u, the second from
integration by parts on the strain argument and self-adjointness
of K_R. Thus the exact H_near' discrepancy is

    E_N = ⟨(I−P_N)G_R, W_N⟩.

The D term and Z' difference vanish at that state because the
variation is outside the support of u. Pressure gradients vanish
against solenoidal variations, but the pressure projection is still
needed in W_N: discarded modes are not aliasing or rounding errors.
This formula compares two RHSs at **one state**. It is not a bound
on differences between evolved Galerkin and full trajectories.

In each discarded quadratic mode at least one input is above half
cutoff. Let v=u−P_(N/2)u and Z_h=||curl v||²/2. With constants for
the cutoff geometry and fixed normalization, Bernstein, the
two-input product split and uniform L² boundedness of K_R give

    ||(I−P_N)G_R||₂ ≤ C N^(5/2) √(Z Z_h),
    ||W_N||₂ ≤ C N^(1/2) √(Z Z_h),
    |E_N|/Z² ≤ C N³ Z_h/Z.

For the first inequality each high output is built from products of
strains/vorticities, one factor in L∞ using N^(3/2), plus the output
derivative bounded by C N. The L∞ estimate also applies after K_R
because this filter commutes with cutoff and is bounded on L².
For the second, velocity L∞ for a retained solenoidal field is
bounded by C√N times its gradient L² in R³ by Fourier Cauchy
using ∫_(|ξ|≤CN) |ξ|^−2 dξ=O(N); use the corresponding
mean-zero lattice estimate on T³. Apply this to both the full
and the high input. Quadratic viscosity was not included.

This is a noncircular **conditional frozen-state** sufficient error
criterion: if a given sequence of bandlimited trajectories has
∫N³Z_h/Z dt→0, their cumulative normalized discarded derivative
goes to zero. The ordinary energy identity gives only a time
integral of total Z; it cannot provide this vanishing weighted tail
rate. An extrapolation to a true trajectory must additionally
bound the difference caused by evaluating at P_N u rather than
u (nonlinear terms containing its removed tail), and the actual
Galerkin trajectory error. Neither a uniform estimate of those
remainders under energy-space assumptions nor a universal near
budget is delivered. Avoid replacing them with premature
assumptions such as ∫Z³<∞; nothing here needs that assumption.

NS scaling N→λN, R→R/λ yields G_R homogeneous observable
leakage E_N→λ⁵ and Z²→λ² on R³, so the normalized rate scales
λ³ and its physical-time integral scales λ. In particular,
a vanishing discarded-mode estimate cannot be justified just by
scale-blind bounded energy. At fixed physical R the near
multiplier tends to one on the magnified nonzero modes:
its small-R expansion at a fixed state is not a uniform
high-frequency cancellation.

## Exact opposite-sign witnesses

The finite rational periodic examples use odd real Fourier
amplitudes v, with uhat=−i v, and analytically evaluate the
discarded nonlinear RHS and the complete polarized cubic derivative.
The ball multiplier is rigorously enclosed by an alternating
rational Taylor series at the prescribed modes. At the **same**
cutoff N=3 and physical radius R=1/6 the two examples enclose
near leakage around +1313.3113 and −1697.0662. Independently
check the derivative group by polynomial polarization
[B(u+W)−B(u−W)]/2−B(W). Velocity reversal leaves leakage
unchanged (quartic); two distinct initial shapes are necessary
for the opposite signs tested. Full unfiltered difference also
has opposite signs. This refutes a common fixed sign for
truncation bias, not global regularity, monotonic heating, or
convergence for a fixed sufficiently regular trajectory.
There was no new SAT solver invocation or DNS.
