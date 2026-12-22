# DRNAS LOCAL-DISSIPATION11

Use the FEEDBACK10 fixed-R far estimate as input. No new DNS, SAT search,
radius fitting, or reconstructed time integral from four states.

## Full material budget at fixed physical radius

Let A_R be the ball averaging operator, K_R=I−A_R, S_n=K_R S,
b=ω·S_nω, d=ν|∇ω|², h=b−d, H_n=∫h. Let M=∇u, Ω=skew M,
and H_p=∇²p. Smooth unforced decaying R³ or periodic flow has

    D_t S_n=−K_R(S²+Ω²+H_p)+C_R+νΔS_n,
    C_R=[u·∇,K_R]S
       =−avg_(|z|<R) (u(x)−u(x+z))·∇S(x+z).

The commutator is exact. Since the relative velocity is divergence-free
as a function of z, it is also a signed sphere integral with the
same minus sign and the integrand ((u(x)−u(x+z))·n)S(x+z)/|B_R|.
This is a derivative of the moving centered filter, not an
extra pressure or material-core flux.

Use w_k=∂kω. The two density equations are

    (D_t−νΔ)b =
         2 ω·S_n Sω
       − ω·K_R(S²+Ω²+H_p)ω + ω·C_Rω
       − 2νΣ w_k·S_n w_k − 4νΣ w_k·(∂k S_n)ω;

    (D_t−νΔ)d =
         2νΣ w_k·[(∂k S)ω+S w_k−(∂k u)·∇ω]
       − 2ν²|∇²ω|².

Indeed D_t w_k=∂k(Sω)+νΔw_k−(∂k u)·∇ω. In the first line
it is the full S, not S_n, multiplying ω_t. Subtract the source
lines to define `F_h` in (D_t−νΔ)h=F_h. The resulting
+2ν²|∇²ω|² is the decay rate of the subtracted stock, not an
extra production of vorticity. Volume integration yields
H_n'=∫F_h when viscous and advective fluxes vanish at infinity
or cancel periodically. It does not fix a universal sign.

On r=|ω|>0, ξ=ω/r, α=ξ·Sξ,

    D_t∇r = r∇α+α∇r−(∇u)^T∇r +ν∇Δr−ν∇(r|∇ξ|²).

Thus even r∇r·∇α need not be positive. α includes both near
and far strain; gradient redistribution is not a new loss.
The vector ω-gradient formula is valid at zeros, without
dividing by r. Direction turning does not alone give a sign
to a direction-gradient or Laplacian production rate.

## Moving cores and positive-set flux

For a smooth moving region with boundary velocity w and normal n,

    d/dt ∫ h = ∫F_h + ν∮∂n h + ∮h(w−u)·n.

On a material core the relative flux vanishes, not diffusion.
On a regular zero-threshold moving boundary of {h>0}, h=0
makes the relative flux vanish and ∂n h≤0. For a regular positive
threshold c of {h>c}, replace density h by h−c to remove the
relative boundary term. At critical levels the convex
approximation to positive part gives Kato's distributional
inequality, hence d/dt∫h_+≤∫_{h>0}F_h under the same decay or
periodic convention. A vorticity-defined core does not have h=0
on its boundary. Also (∫h)_+≤∫h_+; the latter generally loses
signed cancellation rather than measuring the globally active
part. An archive of four samples does not determine moving flux.

## Signed energy-clock criterion

Use Z=||ω||²/2, dτ=Zdt, Q_n=H_n/Z², Q_f=B_far/Z²,
U_n=H_n'/Z³, Q=Q_n+Q_f, and J_n=∫(Q_n)_+²dτ.
On a.e. active times (Q_n)_+,τ=U_n−2(Q_n+Q_f)Q_n.
The identity −Q_n²−2Q_fQ_n=Q_f²−(Q_n+Q_f)² yields

    ((Q_n)_+ + J_n)_τ ≤ 1_(H_n>0) U_n + Q_f².

On inactive times its left side is zero a.e., and the
right side is nonnegative. Integration gives J_n bounded
if the signed integral of 1_(H_n>0) U_n has a uniform upper
bound independent of resolution, terminal peak and record count.
FEEDBACK10 gives ∫Q_f²dτ≤3T/(πR³) in R³. A bound on the
signed near integral must be derived jointly from the full
geometry, pressure, commutator and gradient terms, not assumed
because observed phase budgets are small. This is a sufficient
criterion; no such universal upper bound is established here.
Do not replace 1_(H_n>0) with 1_(Q>0) or pointwise {h>0}.

## Two exact obstructions

1. A direct rational trigonometric quadrature gives positive
periodic-mean B=1/4 for u=(cos y,0,cos x+sin(x+y)). Its
mean-zero periodic vector potential exists. Curl of that
potential times a smooth cutoff, equal to one on a large cube
of complete periods and with fixed-width transition, gives
compact solenoidal R³ data. The cubic integral equals the
positive bulk O(L³) plus O(L²) boundary error. Once B>0,
increase amplitude to get H=B−νM1>0 (cubic vs quadratic).
At fixed viscosity scale these smooth data by λu(λx).
Then H scales λ³ while the fixed-R far bound is only
|B_far|≤C_R Z^(3/2)=O(λ^(3/2)). Thus H_n>0 for arbitrarily
concentrated smooth initial states at *every fixed R*.
One can even fix total initial energy by adding a smooth
disjoint background contributing E*−E_λ; global B,D,Z are
additive at initial time, seed E_λ=O(λ^-1), and the far
term still has the same bound on the complete field.
This rules out universal instantaneous H_n≤0 or a pointwise
near-J source cap depending only on E*,ν,R; it does not
construct one singular flow or unbounded integrated J_n.

2. Exact single-shell periodic Beltrami decay from
u=(sin z,cos z,0): Sω=0 and B_n=0 for all R. At ν=.1 and
initial time, H_n=−1/10 yet H_n'=1/50>0 and
dQ_n/dt=−2/25<0. Mere positive H_n' can signal declining
dissipation stock, not activation. Rational finite checks
verify these signs; no new SAT solver was run.

## Cumulative energy-ceiling obstruction

For a fixed smooth compact seed with H(0)>0, local smooth
existence gives H≥h_*>0 and Z≤z_* on a fixed short interval
[0,t_*]. Scale the actual solution uλ(x,t)=λu(λx,λ²t);
its energy is ≤E_*/λ (for the seed energy E_*), while Zλ=λZ
and Hλ=λ³H evaluated at λ²t. The fixed-radius far term is
O(λ^(3/2)) uniformly on [0,t_*/λ²]. Hence H_n≥λ³ h_*/2
there for all sufficiently large λ. It follows that
J_n(t_*/λ²)≥c λ, despite an arbitrarily small energy ceiling
and any prescribed positive upper bound on the time horizon.
This rules out a uniform cumulative estimate depending only on
energy ceiling, ν, R and time ceiling, with no stronger initial
norm. It does not rule out a finite bound for each fixed datum.

An exact same-flow periodic control uses the decaying ABC
Beltrami field curl u=u. At the origin, the near source is
3[1−m(R)] exp(−3νt) while d=3ν exp(−2νt), so h can begin
positive and later turn negative if ν<1−m(R). At (π,π,π)
the initial near source instead has opposite sign. Its global
B_n=0 at all times and J_n=0. Thus a local positive episode
does not by itself imply a globally positive near budget.

## Archived derivative verification

Reuse the authenticated public 96³ Fourier and audit receipts from
CHECKPOINT37. At four saved states, use 128³ padding and the same
retained projection. Compare rotational and advective RHSs,
dissipation-gradient production and transport against direct
evaluation, pressure separate from advective/deformation and
viscosity in B_n', and compare analytic directional derivative
against centered perturbation of a single state (no integration).
This verifies algebra and numerics of a projected periodic model,
not continuum pressure on R³ or a certified time integral.

### Independent full-operator check on the same frozen fields

The second script evaluates the untruncated periodic NS instantaneous
RHS on those same finite Fourier fields. It retains all quadratic RHS
modes through componentwise |k_i|=62, rather than restricting the tangent
to the archived Galerkin band |k_i|≤31. The 128³ quadrature has 128>4·31,
so quartic zero-mode pairings are unaliased (up to floating-point error).
Both extracted source files are SHA-256 locked. This is the tangent of
the full periodic equation at a finite Fourier field, **not** the derivative
along the archived truncated trajectory. These two tangents need not agree
for B_n′, because its quadratic pairing can see the new frequencies.
The P′ pairing against the original state is unaffected by excluding
modes outside that state's support. Pressure is checked independently
against its Poisson equation. The signed strain equation is checked by
an independent material split of commutator, strain geometry, pressure,
and viscosity, not only an Eulerian directional derivative.

Full-operator measured global mean values (not whole-space integrals):

| state | H_n at R=.25 | H_n′ at R=.25 | H_n at R=.5 | H_n′ at R=.5 |
|---:|---:|---:|---:|---:|
| 0 | -34.1649 | 9.35051 | -33.5128 | 467.255 |
| 164 | -1856.1523 | -40158.29 | -164.0648 | 42795.07 |
| 238 | -9497.5383 | 418865.11 | 167.1519 | 865754.35 |
| 288 | -18989.9642 | 2715979.40 | 2591.4756 | 3830540.09 |

At state 288 and R=.5 the signed B_n′ components were approximately
commutator -100173.64, deformation/stretching +8941368.89,
pressure -3589478.10, and viscosity -753101.84. Subtracting
νP′ also includes a positive recovery contribution
2ν²||∇²ω||²≈988441.75 (already included in P′, not added twice).
At the four states the positive active U_n appeared for R=.5
at 238 and 288 (1.23361e−4, 1.35790e−4 in the archive's normalized
periodic units). Thus pressure and viscosity oppose stretching in these
two snapshots but do not by themselves make the full active excess
derivative negative. No inference of a delay, a duration, or
an integral between snapshots is justified.

The separate standard MIX96 WAVE-DECAY time series uses a different flow;
it has four observed episodes through T=3 with the final one still open.
It cannot supply these TG96 regional budgets or a measured J_n.
Do not combine distinct experiments. To evaluate the actual temporal
criterion on a trajectory, record synchronized fixed-R B_n, B_f, D,
the full signed B_n′ and D′ decomposition at each accepted step,
and boundary speed/diffusive flux for any non-material core. Monitor
spatial and temporal refinement; sample-based agreement is not a
validated continuum bound.

The archived Galerkin-tangent replay passed all four states; the largest
relative centered directional-difference defect was 1.67e−6. At R=.5,
state 238 has projected U_n=−1.97872e−6 instead of full-tangent
+1.23361e−4 (sign reversal). State 288 has projected U_n=+2.21478e−6
instead of full-tangent +1.35790e−4, and its projected normalized
Q_n,τ=+3.06791e−7. This difference is a measured sensitivity to removing
newly generated modes, not a time-convergence result. Reusing the
projected derivative alone to infer a universal self-braking mechanism
would be premature. The exact identities above describe full smooth
NS independently of either numerical tangent.
