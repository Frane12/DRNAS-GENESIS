# CANCELLATION19 — opposing rates, actual delay and records

Use the full unforced NS balances verified in SELF-BRAKE18:
Z=||ω||²/2, P signed stretching, D=||∇ω||², L=||Δω||²,
H=P−νD, G=P_+⁴/(Z²D³), dτ=Zdt. No new DNS or fitted memory.
The claim under test is that stronger or smaller episodes necessarily
make the signed nonlinear and viscous contributions cancel more efficiently.

## A compact NS initial-data counterexample to an intensity-only law

On P>0 let n and v be the nonlinear and the viscous contributions to
d_t log G, respectively, and define cancellation efficiency
η_c=1−|n+v|/(|n|+|v|) when the denominator is nonzero.
Common positive rescaling of both rates leaves η_c unchanged, so the
same result holds for the two contributions to G', in physical or
energy time. Under whole-space NS scaling u_λ=λu(λx,λ²t),
both physical-time logarithmic rates scale λ². Merely shrinking
a geometrically similar core cannot increase η_c.

For independent amplitude variation, take the pressure-free-at-start
periodic seed κ(cos y,0,cos x+(1/2)sin(x+y)), at ν=1/32. The
previous exact 2.5D Fourier moments give

    Z=5κ²/8, P=κ³/8, D=3κ²/2, L=2κ²,
    H=κ²(8κ−3)/64, G=κ²G_base,
    n=81κ/10, v=−1/10,
    η_c=2/(81κ+1) for κ≥1.

Thus in the active phase H>0, increasing intensity and G strictly
**reduces** cancellation: κ=1,2,4 gives fractions
1/41, 2/163 and 2/325. This is not a transition over time.
Choose the same sufficiently large compactizing curl cutoff for
these finitely many amplitudes. Interior pressure forcing is zero;
the shell source has L² norm O(side) and its Hessian pressure
pairing against ω⊗ω is O(side^(5/2)) versus O(side³) bulk.
Local terms have O(side²) boundary corrections. The strict
ordering and active signs consequently hold for genuine smooth
compactly supported solenoidal R³ initial data. Scaling the larger
amplitude example spatially can simultaneously make it smaller
and more intense with unchanged worse cancellation. This does
not refute improved feedback later on an individual trajectory.

## An exact response kernel and where the two budgets actually couple

Define D>0 on the nontrivial smooth prefix. Split signed D-production
as N_D=N_D,+−N_D,− with nonnegative sides, after summing all terms
in the full D' equation. The gradient stock obeys

    D'=N_D−a_D D,       a_D=2ν L/D,
    K(t,s)=exp[−∫_s^t a_D],
    D_+(t)=K(t,s0)D(s0)+∫_s0^t K(t,s) N_D,+(s)ds,
    D_−(t)=∫_s0^t K(t,s) N_D,−(s)ds,
    D(t)=D_+(t)−D_−(t).

Here D_± are history channels, not the positive/negative part of
D. D' follows from vortex stretching gradients and velocity-gradient
transport, with viscous gradient destruction. The nonnegative K is
retarded; N_D,+ adds gradient stock and the negative channel removes
it. Since L≥D²/(2Z), K≤exp(−ν∫_s^t D/Z). This is only an upper
bound on persistence, not a lower bound on the delayed response,
and supplies no universal lag or instantaneous proportional law.
Taking amplitude/time shifts of observed peaks as proof of response
would ignore the dependence of a_D on the same evolving field.

Meanwhile P'=Q_S−Q_H+νQ_ν. Pressure and geometry drive the P
channel independently of the sign of instantaneous N_D. Although
a larger D tends to reduce G at fixed P,Z, the PDE cannot be
treated as holding P and Z fixed while changing D. The two
signed pieces of G' therefore do not inherit an obligatory sign
balance from the causal formula or from viscous dissipation of E.

One useful conditional proof target, not a bound of G' rephrased:
from a fixed s0 before the records, put

    P_supply(t)=P(s0)_+ + ∫_s0^t [Q_S−Q_H+νQ_ν]_+ ds.

In using this sufficient envelope, retain cancellation among the
three instantaneous pressure/strain/viscous terms before the
positive part; other independently justified signed upper
envelopes also work. At advancing first-hit levels r, suppose the
full PDE gives D_−/D_+≤1−δ with fixed δ>0, and separately bounds

    P_supply ≤ C Z^(1/2) D_+^(3/4)(1+r)^(1/4).

The constants depend on the fixed datum, ν and time horizon,
not terminal peaks. Then P_+≤P_supply and D≥δD_+, so
G≤C⁴δ⁻³(1+r). The exact first-hit area formula and
Q_+≤27G/(256ν³) exclude unbounded enstrophy at finite time.
No resets at recharging gaps; these are two independent
history-envelope obligations. In particular neither follows
from K's persistence estimate or finite ∫Zdt. Proving them, or
a weaker record-positive-density variant, is open.

As a diagnostic identity only, η_c near one does not bound the
positive residual unless the scale |n|+|v| and duration also enter.
A signed integral of the exact full log G derivative with both
endpoints is just a logarithmic increment, not a causal argument.
Measurements should therefore preserve the signed amplitudes,
negative/positive gap histories and the effective loss kernel
a_D, and not interpret this diagnostic fraction in isolation.
