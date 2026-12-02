# T3 VORTEX-EXPOSURE40 — sampled stretching, geometry and residence

Refs #153 comments 7354451530 and 7354996617; based on reviewed main
0cc6dee882b5a60ae2da27c5d17e5540dffe26e8, after AXIAL39 integration.
No new schedule or separate campaign; use existing native SAT sequential
orchestrator. This worker is a periodic diagnostic, NOT an R3 proof.
Existing TURNOVER34/FLUX33 artifacts contain sampled totals but no full
velocity/vorticity gradients. A short instrumented replay is necessary.
No existing run or certificate is cancelled, replaced or modified.

## Quantity and independent exact controls

On a smooth Navier–Stokes interval let a=|omega|, xi=omega/a where a>0,
w=a^2, S=sym grad u. The exact square equation is
Lw=2 omega dot S omega - 2 nu |grad omega|^2, L=partial_t+u dot grad-nu Delta.
On w>0 define the three nonnegative potentials:
Vraw=2[omega dot S omega/w]_+;
Vdir=2[(omega dot S omega-nu a^2|grad xi|^2)/w]_+;
Vfull=2[(omega dot S omega-nu |grad omega|^2)/w]_+.
At w=0 set all three to zero; then Lw<=0. The parallel and perpendicular
parts of grad omega have exact squared sum |grad omega|^2 on w>0.
Thus Vfull<=Vdir<=Vraw. These are inequalities for the full PDE;
positive parts are diagnostic, not modifications of the dynamics.
Check rational local algebra and independently recompute the direction
part using cross products, including zero vectors, divergence-free
trace controls, positive amplification, directional and magnitude
depletion, full absorption and six tamper controls. Native CORE queries
and independent verifier bind CNF and certificate to the archived rows.
Finite UNSAT is not a continuous theorem. Check the discrete layer cake
against independent top-cell filling. Exact shear has V=0; a decaying
ABC Beltrami solution has Vfull=2(1-nu)_+ at the origin initially despite
global enstrophy decay (amplitude 1, unit wavenumber). This rejects
identifying instantaneous positive local stretching with blowup.

## Sampled trajectory and exposure envelope

Reuse FLUX33 source blob 693b5d4440ccbff56c81f6344dd3d8672a8e714a.
Only instrument observe(), allow smaller comparison grids and omit the
old t=4 report (short horizon). No change to its rotational projected
RHS, initial condition, viscosity, dealiasing, RK4 or step cap. Recheck
the parent source hash and initial E,Z. Test n=32,48,64 plus n=48 with
half step, t=0..3, sampled every 1/32, nu=.01. This covers the previous
periodic sampled crossing near 2.525 if reproduced; do not assume it.
Compute full sampled grad omega, raw/angle/full potentials, volumes
above fixed levels, max, mean, active fraction, and replay P, D, Z
against the existing spectral ledger. Zero-vorticity gradient loss is
retained separately. No arbitrary epsilon mask in division. Parent
energy/enstrophy residual diagnostics and near-dealias tail are retained.
These are finite Galerkin solutions, not full-frequency continuum
residual enclosures or R3 solutions.

For the periodic box [0,2pi]^3, a conservative drift-independent
transition density bound is 16 max(1,(nu s)^(-3/2)). Indeed for K>=1,
Parseval and the Fourier coefficient bound give
||f||2^2 <= K^3 ||f||1^2 + K^-2 ||grad f||2^2, since
(2K+1)^3/(2pi)^3 <= K^3. Divergence-free transport cancels in L2;
with m=||f||1, y=||f||2^2>2m^2 choose K=(y/(2m^2))^(1/3).
Then y' <= -nu y^(5/3)/(2^(2/3)m^(4/3)). Integrating, including the
lower-y branch, gives the L1-to-L2 estimate; apply it to the adjoint
and compose at half-time to obtain the stated loose bound
(2, 6 sqrt(3)/(nu s)^(3/2) are sufficient alternatives).
The zero-drift periodic heat density comparison
(1/(2pi)+1/sqrt(4pi nu s))^3 is separately labelled heat_proxy,
NOT an upper bound for actual advective diffusion.

For each sampled potential treat grid values as constant on cells,
each of volume (2pi/n)^3. At lag s compute the layer-cake envelope
int min(1,density(s)*m_t(lambda)) dlambda by sorted cell values and
top-cell mass filling. At s=0 use the sampled maximum. Trapezoidal
integration at sampled terminal times over h=1/16,1/8,1/4,1/2,1
is a numerical estimate, NOT a certified upper bound over continuous
space or time. Retain all three potentials and both density choices.
Do not promote even a sampled value below one to a continuation proof.
Check time and spatial refinement separately (2%, 5%), parent energy
and enstrophy defects and tail gate; unresolved results remain UNKNOWN.
All continuum T3 and actual R3 exposure claims remain UNKNOWN.
No NHC theorem registration, no CDCL fallback, no schedule change.
Future work: after these measurements, resolve actual high-intensity
volume and residence-time behavior on R3 with a certified error bound.
