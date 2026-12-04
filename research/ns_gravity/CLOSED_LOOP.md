# NS-GRAV-16 — natural closed loop and cumulative spectral transfer

Scope: smooth unforced incompressible Navier–Stokes on the periodic torus of side 2pi, positive constant viscosity, zero mean velocity for the experiments. No added physical law, vorticity clipping, prescribed cycle, external stabilization, or artificial singularity avoidance beyond ordinary finite Galerkin projection. All averages normalized by domain volume. Pressure is the instantaneous elliptic response of the velocity field, not an independent feedback controller.

## Closed system
u=curl(-Delta)^(-1) omega (zero mean), S=sym grad u, omega=curl u, Delta p=-tr((grad u)^2). Evolution is the Leray-projected equation u_t=P(u cross omega)+nu Delta u. This contains nonlocal pressure, vortex stretching, orientation, transfer and dissipation without external control. Q'=2nu Z is a passive accounting variable for cumulative viscous dissipation, not a temperature equation or extra feedback. E=mean(|u|^2)/2, Z=mean(|omega|^2)/2. E+Q=E(0). A periodic velocity cycle of positive duration must have zero integrated dissipation, so only spatially constant velocity is possible (zero in this mean-zero setting).

## All-scale energy ports and continuation condition
For integer m>=0, e_k=|u_hat(k)|^2/2 for the full Hermitian spectrum, E_>m=sum_(|k|^2>m)e_k, Z_>m=sum_(|k|^2>m)|k|^2 e_k, Pi_m is the signed nonlinear energy transfer into that set. Then
E_>m'=Pi_m-2nu Z_>m,
E_<=m'=-Pi_m-2nu Z_<=m.
The exact layer-cake identity Z=sum_(m>=0) E_>m follows by counting each |k|^2 integer times. Similarly the signed sum of Pi_m equals enstrophy production for smooth fields. Define J_m(T)=sup_(0<=s<T) integral_0^s Pi_m(t)dt, including s=0. Then Z(t)<=Z(0)+sum_m J_m(T), for t<T. Finiteness of the sum at every finite T suffices for H1 continuation by standard local strong-solution theory. If blow-up occurs, the sum must diverge. This is a sufficient, conditional estimate; the required uniform summability has NOT been proved, and the criterion may be stronger than regularity. For every finite Galerkin system energy gives global ODE continuation automatically, not continuum regularity. A uniform bound across increasing Galerkin cutoffs (for consistent projected initial data) on the sum would give uniform H1 and the usual compactness/strong-solution estimates; it is not established by these tests. No claim of novelty.

NEMESIS counterexample to an energy-only uniform enstrophy bound: the exact smooth helical solution u=exp(-nu k^2 t)(cos(kz),sin(kz),0) has E(0)=1/2 for all positive integers k, Z(0)=k^2/2. Vorticity magnitude is k initially. All solutions decay and are smooth; no uniform amplitude limit follows merely from total energy. This is not a blow-up construction.

## Six actual local simulations
Dealiased Fourier RK4, nu=.01, periodic mean-zero, initial mean energy .125. Taylor–Green (TG) N32 dt=.04 and N48 dt=.025 to t=8; six vortex tubes from NS-GRAV-10 N32/N48 to t=6; the NS-GRAV-15 four-mode field and its negative, both N32 to t=6 (amplitude rescaled by 1/sqrt(60)). All retained modes and their nonlinear transfer are evolved without clipping; cutoff mask is standard 2/3 dealiasing. Pressure Hessian and b=S omega diagnostics are recovered from the instantaneous resolved field. The shell ledger tracks signed flux and dissipation at all RK4 stages; running flux maxima are sampled at every time step, not rigorous bounds on continuous-time maxima. Diagnostics at .2 intervals. There are 300 and 675 integer squared-wave-number cutoffs respectively, not independent experiments. Six runs actual; numerical residuals are consistency diagnostics, not rigorous discretization error bounds.

case | N | initial Z | sampled peak Z | Z final | sampled signed envelope bound at final
TG |32|.375|.647171219|.434200823|1.989134421
TG |48|.375|.648531465|.435352054|2.059206768
four |32|.266666667|.377679548|.374277379|.653627756
minusfour |32|.266666667|.400704099|.395535429|.657663789
tubes |32|.262143419|.341213360|.341213360|.663231540
tubes |48|.262143421|.341232983|.341232983|.664549131

TG peaks at sampled t=4.8, four/minusfour at 5.4, tubes peak at end of observed window (not a complete decay episode). TG N48 at t=8: E=.0399761401, Q=.0850238600; net cumulative energy crossing |k|>2,4,8 is .0778413869,.0344546269,.0055668275, corresponding dissipations above cutoff .0561747776,.0275001718,.0050626613. These are nested thresholds, not additive. All six runs pass numerical balance checks; maximum all-cutoff ledger residual 9.19e-10, layer-cake residual <=2.23e-16. Exact rational finite-shell identities passed 1000 random algebra controls, which are not sampled PDE solutions. TG sampled pointwise max vorticity is 4.37682 vs 5.67307, not converged; signed envelope 1.9891 vs 2.0592 is also not uniform proof. N32 four/minusfour not grid refined.

## Existing unified CORE and reproducing
python3 drnas.py --file research/ns_gravity/closed_loop_portfolio.json --seconds 180
python3 research/ns_gravity/closed_loop.py 32 TG .04 8
python3 research/ns_gravity/closed_loop.py 48 TG .025 8
python3 research/ns_gravity/closed_loop.py 32 four .04 6
python3 research/ns_gravity/closed_loop.py 32 minusfour .04 6
python3 research/ns_gravity/closed_loop.py 32 tubes .04 6
python3 research/ns_gravity/closed_loop.py 48 tubes .025 6
python3 research/ns_gravity/audit_closed_loop.py research/ns_gravity/TG_32.json research/ns_gravity/TG_48.json research/ns_gravity/four_32.json research/ns_gravity/minusfour_32.json research/ns_gravity/tubes_32.json research/ns_gravity/tubes_48.json

The portfolio uses existing symbolic, registered reasoning and Fourier NS routes. Its exact inputs are scoped and may return UNKNOWN; independent local algebra and numerical audits are not NHC receipts. The research runner is a numerical diagnostic in the existing branch, not a new CORE or a claim that the runtime proves arbitrary Navier–Stokes regularity. The next gate is a uniform-in-resolution estimate of the cumulative signed transfer tail, ideally derived from the pressure/geometry feedback, and adversarial initial fields. The kinetic and gravitational models remain separate hypotheses and analogies; they are not silently inserted into the NS equations. Physical absence of singularities is a hypothesis, not an accepted axiom.
