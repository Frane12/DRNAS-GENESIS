# JOJO in full 3DNS: simultaneous signed axes, interband and local closure

2027-01-01. CORE 0.41.26 native rotational FFT/Leray RK4, source pin
`2296f5d53ab530ba28f4b52cf8b92c1bda452f38`. All states evolved from one initial
condition; no reset, forcing or artificial rescaling. Viscosity is positive. ¾D₃ untouched.
**Global regularity on R³ remains OPEN.** Periodic finite Galerkin witnesses are not a
continuum proof. The numerical labels below distinguish a robust sign/recovery event
from an actual rigorous discretization-error bound.

## 1. Two distinct JOJO observations

In the native mixed field with ν=.02, at t=.01 the total enstrophy decreases by
0.468715000233 per unit time while the high receiver |k|≥4 gains 0.034629690529.
New triad decomposition on exactly that field:
`T_Z=+0.0250808573996854` (transport from other bands),
`S_Z=+0.00972102050687067` (stretching; not a conservative transfer),
`-D_Z=-0.000172187377544447`. Their sum is the observed rate. On ν=.01 mixed,
|k|≥4 has an actual peak, trough and subsequent peak:

| N³, dt | first peak (t,Z) | trough (t,Z) | next peak (t,Z) | recovered fraction |
|---|---|---|---|---|
|40,.02|1.52,.75280269|5.40,.32041076|6.26,.32706743|.0153950|
|40,.01|1.51,.75281350|5.39,.32040920|6.27,.32706782|.0153991|
|56,.02|1.52,.75270712|5.38,.32070533|6.26,.32746273|.0156421|

This is a PARTIAL recovery, not an earlier-record recross. Fine grid edge
enstrophy fraction .002605; coarse .02070. Both coarse-time and fine-space controls
preserve the sign, but coarse tail warns against quantitative certification.

## 2. A full recross on a pre-sheared genuinely 3D oblique field

Use physical orthonormal coordinates in the directions (1,1,1)/√3,
(1,-1,0)/√2, (1,1,-2)/√6, with phases X,Y,Z at physical frequencies
√3, √2, √6. Initial velocity in those components:
```
u=(sin Y + epsilon cos Z, epsilon(sin X + sin Z), sin(X+4 sin Y)).
```
It is exactly solenoidal, ε=.002, ν=.0005. The ε=ν=0 limiting exact Euler shear
has u3=sin(X+(4−√3 t)sin Y), explaining the physical possibility of unmixing
and remixing; **the tested trajectory is not that limit**, but full 3DNS including
pressure, both perturbing components, all retained Fourier interactions and diffusion.

| grid, dt | Z_high initial | trough t, Z_high | sampled recross t | Z_high at t=5 |
|---|---|---|---|---|
|12×128×12,.02|3.891558532|2.06,.0003672334|4.68| see raw |
|12×128×12,.01|3.891558532|2.06,.0003672337|4.68|5.380617807|
|18×192×18,.01|3.891558532|2.05,.0004510096|4.68|5.381671071|

Fine grid: at t=4.68 Z_high=3.930284564, total Z=5.182620808 < Z0=5.250015,
E=.488012649 < E0=.500003. From the trough to recross, actual integrated
high nonlinear input is 3.986050992 and viscous loss .056217436; net 3.929833556.
At t=7 fine high Z=13.929160828, total Z=14.656714436, E=.465566101.
One global doubling at sampled t=6.07. The high field is still growing at t=7
(no subsequent maximum claimed). Fine maximum edge fraction .000974798,
global disjoint enstrophy closure normalized by Z0 ≤9.25e-10,
energy closure normalized by E0 ≤2.01e-10. Coarse full t=7 has a tail warning
(.05672); within t≤5 all three controls have tail <.000357.
A stronger ε=.03 exploratory run is REFINE (coarse tail .4696).
The event is numerically robust; it is not an interval-certified PDE bound.

## 3. A ledger that does not count overlapping tails twice

Disjoint radial bins [0,2),[2,4),[4,6),[6,8),[8,10),[10,12),[12,∞)
partition the complete spectrum. Nested high tails are derived sums, not additional
ledger entries. At all four native RK stages integrate actual instantaneous
signed nonlinear work and negative viscous work, then compare with actual storage.
No absolute-value replacement or positive-only sum closes a signed balance.

For receiver i, transported band j, advector k, the global arrays are:
T_E(i,j,k)=−<u_i,(u_k·∇)u_j>,
T_Z(i,j,k)=−<ω_i,(u_k·∇)ω_j>,
S_Z(i,j,k)=<ω_i,(ω_j·∇)u_k>.
T_E and T_Z are antisymmetric under i↔j (even per Cartesian component);
S_Z is production and must not be relabelled as conservative transport.
For each sign, actual global pressure work per band sums to zero over components,
not necessarily separately in each component. Curl removes direct pressure in Z,
not its indirect effect through S.

Use the same full state and smooth Eulerian partition Wσ=∏(1+σ_l cos phase_l)/2,
σ∈{−1,+1}³. Sum Wσ=1. For local energy retain ordered pair density
e_ij=u_i·u_j/2 and z_ij=ω_i·ω_j/2, componentwise. Off-diagonal terms vanish
globally but not locally. Define C_i=P_i(u·∇u)−u·∇u_i and
Cω_i=P_i(u·∇ω)−u·∇ω_i, Sω_i=P_i(ω·∇u), and full padded
Galerkin remainder r=u_t+u·∇u+∇p−νΔu (P_i includes also omitted
frequencies, in the designated bins). Then:
```
d<We_ij>/dt =
  <(W_t+u·∇W+νΔW)e_ij>
  − <W(u_j·C_i+u_i·C_j)>/2
  + <∇W·(p_i u_j+p_j u_i)>/2
  − ν<W ∇u_i:∇u_j>
  + <W(u_j·r_i+u_i·r_j)>/2 .
d<Wz_ij>/dt =
  <(W_t+u·∇W+νΔW)z_ij>
  − <W(ω_j·Cω_i+ω_i·Cω_j)>/2
  + <W(ω_j·Sω_i+ω_i·Sω_j)>/2
  − ν<W ∇ω_i:∇ω_j>
  + <W(ω_j·curl r_i+ω_i·curl r_j)>/2 .
```
Per-axis kinetic pressure is retained as −(u_j,c ∂_c p_i+u_i,c ∂_c p_j)/2;
only the summed result equals pressure flux. All 7×7 ordered pairs accounted
exactly once; symmetric off-diagonals each carry their half. No separate local
cross-band energy added to global storage. The projection residual is measured,
never silently set to zero outside retained modes.

Production is the full tensor M_ij=ω_i S_ij ω_j. With L=D_t−νΔ,
```
L ω = Sω + curl r
L S = −S²−Ω²−H_p + sym ∇r
L M_ij = ((Sω)_i S_ij ω_j + ω_i S_ij (Sω)_j)
        − ω_i(S²+Ω²)_ij ω_j − ω_i H_ij ω_j
        − 2ν Σ_l[(∂_lω_i)(∂_lS_ij)ω_j
                +ω_i(∂_lS_ij)(∂_lω_j)
                +(∂_lω_i)S_ij(∂_lω_j)]
        + exact projection-remainder terms.
```
All 9 signed entries tracked together, including all 3 mixed pairs;
no eigenvector division, no loss at degeneracy. Weighted transport/diffusion
included on the same zones. Local masks here are Eulerian, not claims about
material labels. This identifies simultaneous reactions without claiming that
different axes are dynamically independent.

## 4. Numerical ledger controls

Double-padded real-space fields and native spectral RHS were compared.
At three mixed checkpoints and three oblique checkpoints, per-axis local
pair differential balance errors ≤2.89e−15; global disjoint triad sum error
≤2.23e−15; partition closure ≤4.00e−15; full local production-tensor error
on oblique checkpoints ≤1.12e−16. The padded off-retained projection remainder
is not small by identity alone: L2 up to .02261 on the mixed checkpoint and
.00386 on oblique; reported and included. At recross, local off-diagonal
component-pair enstrophy entries reach .0005690; not disposable locally.

At oblique t=4.68 actual signed high receiver transport along the three
orthonormal axes is (+1.47115792,+.36769995,+.00041513), stretching
(+2.96080710,+.00017172,+.00095146), loss
(−.11347387,−.01180869,−.00003252) on 12×128×12 (checkpoint audit, not fine grid).
Global kinetic pressure work by axes is (+.0000695232,+.0003991686,−.0004686918):
a physical exchange visible despite vanishing sum.
At t=2.06 the pressure axis signs instead are (−.00000721554,+.00000277497,
+.00000444057). Full pressure Hessian contraction contributes to P′ with
nonzero signed work, even though its global kinetic work sums to zero.

Scope: all-stage global disjoint ledger, and sampled exact local spatial/triad
tensor identity. This is not a continuous Lagrangian history of every infinitesimal
particle; nor does a finite projection reconstruct all omitted continuum modes.
Do not infer a singularity or its exclusion from closing a numerical ledger.

## 5. Next global question
A fixed high band can recover after almost complete depletion, with net energy
loss. One cannot rule out JOJO by total energy monotonicity alone. Need a
cumulative, record-scale condition for repeated regeneration **on the same
full path**, simultaneously constraining pressure, transport, stretching,
diffusion, production geometry, and moving zones, with no double expenditure.
A finite-cycle observation is not an infinite-time conclusion.


## 6. All-stage simultaneous axis ledger

Independent component-resolved replay at 12×128×12, dt=.01, through t=5:
500 accepted steps, each with full signed momentum advection, pressure,
viscosity, enstrophy transport/stretching, viscosity and explicit retained
projection remainder, 3×7 component/band contributions at all four RK stages.
Maximum discrete momentum/curl RHS remainder norms 3.99e−16 and 8.19e−15.
Maximum node storage closure in any component/bin: E 1.004e−10, Z 6.965e−10
(absolute). Thus pressure and mixed nonlinear effects are not hidden in a
scalar net.
From t=2.06 to t=4.68, cumulative high-axis transport
(+1.72291576,+.43059892,+.00008608), stretching
(+1.83086678,+.00036971,+.00015742), dissipation
(−.04976393,−.00602683,−.00001628). Actual storage gains
(+3.50401862,+.42494180,+.00022722). These are the *same* three axes
simultaneously. Global all-band integrated pressure work
(+.0000469966,+.0001472904,−.0001942870) cancels in the scalar energy
balance while explicitly changing individual components. Do not separately
add the total to the component accounts.

## 7. A rigorous cumulative fixed-shell JOJO budget (R³)

For smooth unforced finite-energy NS on any smooth prefix [0,T], let
E=||u||²₂/2, Z=||∇u||²₂/2, and use any countable disjoint measurable
Fourier shells B_m with finite second moments, covering the frequency space
up to a null set. Define Z_m=||∇P_m u||²₂/2 and
c_m=(2π)^(-3/2)(∫_{B_m}|ξ|² dξ)^(1/2), using unitary Fourier transform.
Zero-measure bins can be removed. The following is independent of where
the shells sit, and uses the full nonlinear velocity, not uncoupled shells.

By Fourier Cauchy–Schwarz,
||ΔP_m u||∞ ≤ c_m ||∇P_m u||₂.
The exact signed enstrophy work Π_m=<ΔP_m u,(u·∇)u> therefore satisfies
|Π_m|/c_m ≤ ||u||₂ ||∇u||₂ ||∇P_m u||₂
=2√(2E)√(Z Z_m).
Pressure drops only by orthogonality (all three components); νΔu is
nonpositive in Z_m′. Parseval gives Σ Z_m=Z. Hence simultaneously
```
(Σ_m |Π_m/c_m|²)^(1/2) ≤ 2√(2E) Z.
(Σ_m (∫₀ᵀ (Π_m)_+ dt / c_m)²)^(1/2)
  ≤ ∫₀ᵀ 2√(2E) Z dt
  = [2√2/(3ν)] (E(0)^(3/2)−E(T)^(3/2)).
```
This follows by the integral triangle inequality in ℓ² and the exact ordinary
energy law E′=−2νZ; finite families first, then monotone limit. No reserve
dissipation used. It is not a sum of independent copies of E.

Let A_m be the sum of recovered enstrophy amplitudes of any disjoint
trough-to-recovery intervals in shell m, on the same path. Since
Z_m′=Π_m−ν||ΔP_m u||²₂, A_m≤∫(Π_m)_+.
Thus the same joint ℓ² bound holds for A_m/c_m. In particular there cannot
be infinitely many returns of uniform positive amplitude in any fixed bounded
physical shell, even on a finite maximal smooth prefix. Different shells
may have overlapping time intervals; the joint estimate remains valid.
For a radial ball of radius K, c=K^(5/2)/(π√10).
This proves a global *fixed-scale return budget*, not all-scale regularity.
K_m→∞ allows c_m to grow; at record-scale K≈R/ν², a single amplitude of
order R has normalized cost of order R^(−3/2) (ν fixed). That sum can be
finite. The remaining genuine issue is to sharpen the scale-dependent
price using local full-pressure/deformation compatibility, not to
pretend this estimate excludes arbitrarily small-scale JOJO.

Finite periodic numerical control of §7, using the corresponding exact
lattice constants (averaged Fourier normalization) and 501 nodes of the 
component-stage replay: maximum instantaneous joint ratio 0.09718843.
Trapezoid estimate of the positive-input joint norm divided by the exact
energy budget: 0.01136959 (diagnostic quadrature, not a certified integral).
Budget 27.44602214. The theorem is analytical and not inferred from that test.

Reproduce from repository root with DRNAS_REPO set to the absolute path of a
checkout of native pin above. Scripts in `jojo_simultaneous_ledger/`;
the separately preserved full replay ZIP contains all raw disjoint stage integrals, signed local checkpoints,
and full per-axis stage budget. Example:
```sh
export DRNAS_REPO="$PWD"
cd research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/jojo_simultaneous_ledger
python jojo_disjoint.py --case pre_oblique --N 18 192 18 --eps .002 --seed 4 --nu .0005 --dt .01 --T 7 --out fine.json
python stage_axes.py --out stage.json
python interaction_ledger.py --case pre_oblique --N 12 128 12 --eps .002 --seed 4 --nu .0005 --dt .02 --T 4.8 --times 0 2.06 4.68 --out local.json
```
