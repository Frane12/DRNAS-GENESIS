# DRNAS COMPOSITE-FEEDBACK01 — coupled physical feedback

Research-only. No new full DNS: replay existing artifacts and the two
user-provided release CSVs. Both mobile traces verified N=48/96,
scene 4, perturbation=.02, ν=.01, CFL divisor 4, seed 1601.
Public release assets pinned by SHA-256; no duplicate raw files committed.
The associated detailed ZIP fields are not yet available; mobile
independent derivative partitions and exact continuum errors remain absent.
The other CAPTURE replay cases are distinct solver/data families.

## Full identities

On a smooth unforced periodic or sufficiently decaying R³ interval
with positive Z and P, let A=∇u, S=sym A, Ω=skew A,
Z=||ω||²/2, B=∫ωᵀSω, P=||∇ω||², D=νP, H=B−D,
K=P/Z, R=B/D, Q=H/Z², dτ=Z dt. The exact identities from
JPLUS-RICCATI01 are retained:
 Z'=H, E'=-2νZ,
 B'=∫|Sω|²−ωᵀHess(p)ω+ν(2Δω·Sω+ωᵀΔSω),
 P'=2Σ∫∂jω·[∂j(Sω)−(∂ju·∇)ω]−2ν||Δω||²,
 K'=P'/Z−KB/Z+νK², R'=(B'−νRP')/(νP),
 Q_τ=(B'−νP')/Z³−2Q²=G*−2Q².

Pressure Hessian: split trace and deviatoric as in the B audit,
−ωᵀHess(p)ω=−ωᵀA_pω+|ω|²|S|²/3−|ω|⁴/6.
The local conservative forms retain advective and viscous fluxes;
whole-domain fluxes vanish only with periodicity/decay, not at a moving
core boundary. Inertia, deformation, pressure and vorticity are not
independent forcing accounts. See JPLUS_RICCATI01.md for these forms.

## New spectral gradient feedback identity

Separate P'=P'_NL−2νM₂ where M₂=||Δω||². Then

 K'_NL=(P'_NL−KB)/Z,
 K'_visc=−2νM₂/Z+νK²=−4ν Var_ω(|k|²)≤0.

Here the spectral probability weights are |ω_k|²/(2Z);
the variance is M₂/(2Z)−(P/(2Z))². Cauchy–Schwarz proves its sign on
R³ and the torus. This is the YOYO spectral-share covariance mechanism
for the whole flow's enstrophy distribution, not the archived difference-
field normalized energy; distinguish the two. The nonlinear term can
shift enstrophy to higher wavenumbers, increasing K, hence D=νKZ;
viscosity itself *does not* increase K. It preferentially damps higher
wavenumbers. Neither term has to dominate permanently. Exact rational
initial jets from the existing independent Fourier fixture check the
decomposition. At d=1,ν=.1,H=0,K=2.5 we get K'_NL=7/8, K'_visc=−3/40,
so K'=4/5 while Q_τ=303/400>0. Building the brake does not instantly halt
the growth.

## Geometry, local peaks, time lag

Write ω=rξ where r>0, |ξ|=1, α=ξᵀSξ, D_t=∂t+u·∇.
 D_t r=αr+νΔr−νr|∇ξ|².
 D_t ξ=(I−ξξᵀ)Sξ+
 ν[Δξ+|∇ξ|²ξ+2∇log r·∇ξ].
 P=∫|∇r|²+r²|∇ξ|² (interpret at zeros by continuity/a.e.).
 M4'=4∫α r⁴−4ν∫(3r²|∇r|²+r⁴|∇ξ|²) for M4=∫r⁴.
 Define flatness F=M4/(2Z)² and effective volume V_eff=1/F.
 (log V_eff)'=2H/Z−M4'/M4.
 Directional dissipation is a partition of P, not extra dissipation added
 to D. Flatness is distinct from K=P/Z. Decrease/increase of geometric
 direction coherence is not automatically a signed bound on B.

At a smooth positive local maximum of r, the diffusive scalar terms
oppose growth, but positive local α can still beat them. In contrast H
is a spatial integral over all sites. H≤0 gives J+'=0, not r_t≤0.
The maximizing location may move or switch, so even these local equations
do not assert universal order of peaks. At a smooth Z maximum B=D,
and B'−D'≤0. Both B and D may still grow; D then grows faster locally.
A delay between local and global peaks is consistent with the coupled
equations and signed cancellation, not sufficient to prove causation.
Compare correlation lags, signed phase windows, changing scale distribution,
and normalized K sources without identifying a lag with propagation speed.

## Candidate bounded storage / composite closure

Define L=D/Z²=νK/Z, Q=(R−1)L,
 L_τ=νP'/Z³−2QL.
Fix L0=L(0)>0 and α≥0 (screen α=0,1,4, not fitted).
 V=Q_++α L0²/(L0+L)≥0.
Then a.e. on a smooth interval
 V_τ+εQ_+² =
  1_{Q>0}[G*−(2−ε)Q²]−α(L0/(L0+L))² L_τ.
If the cumulative signed RHS is bounded above by C(data,ν,T) uniformly
through a possible first finite-time singularity, then
 εJ_+(T)≤V(0)+C.
A pointwise upper bound on this residual by a time-integrable source is
stronger than needed. When L increases the storage derivative may absorb
positive G*; when L falls it returns the stored amount. It cannot be
spent twice across waves. Since it is bounded, this is a *candidate
mechanism* and does not by itself establish summability. Exact controls
refute nonpositive residual at the boundary for α=0,1,4 on the d=1 jet.
The useful open question is which coupled PDE evidence limits cumulative
positive excess under arbitrary reactivations. Under R³ NS scaling,
Q,L,L0,V scale λ, G* and V_τ scale λ², τ scales λ⁻¹; the required
constant must respect initial-data scaling. ALPOGE-AUDIT01 and
WAVE-DECAY01 scalar countermodel show finite clock alone is insufficient.
Do not infer universal estimates from finite sampled prefix maxima.

## Existing evidence replay

- CAPTURE B-decomposition standard detailed component partition, retaining
  all projection residuals; integrate G* terms on the same dτ (not adding
  pressure total to trace/anisotropy or direction-dissipation to total).
- Compare signed normalized G* during peak-to-peak windows including
  H≤0. The independent lag curves are descriptive; no causality claim.
- Use nested high-band PiZ as distinct physical-time flux diagnostics;
  never sum nested bands as disjoint or add to G*.
- Reuse prior JPLUS-RICCATI01 exact ALPOGE scaling and GENESIS/NEMESIS
  integration receipts, WAVE-DECAY01 exact SHELL-INVARIANT03→Riccati
  compatibility and adversarial wave analysis. Check archived receipts.
- YOYO relation: findings/DRNAS-YOYO-RELATIVE-SCALE-EXCHANGE-PHASE-CLOCK07.md
  gives signed viscous spectral covariance; findings/DRNAS-YOYO-RAW08-
  RICCATI-PHASE-CONTROL22.md has equal-magnitude different-phase
  counterexamples, discouraging phase-insensitive pointwise monotonicity.
  No need to rerun their archived trajectories.
- Full primary/phase CSV, peak and lag tables, plots, exact jet residual
  screens. Spatial warning/finite temporal quadrature are not rigorous
  continuum error enclosures.

Arbitrary smooth data, directional coherence and joint signed
space-time estimate remain open. No global proof is claimed.


## Independently recomputed mobile pair (same metadata, common T=15.781804)

| Quantity | 48³ | 96³ |
|---|---:|---:|
| t_Z max | 4.906356 | 4.878477 |
| t_B max | 5.153697 | 5.228725 |
| t_D max | 6.193936 | 6.049621 |
| t_local omega max | 6.363878 | 6.160232 |
| t_K=P/Z max | 7.569617 | 7.176032 |
| J+ recomputed | 0.170104604 | 0.177988313 |
| ΔJ+ from Z peak through common T | 0 | 0 |
| local omega rise Z peak to omega peak | 19.804% | 20.350% |
| K growth Z peak to omega peak | +10.8276 | +10.7056 |
| signed integral G*, Z peak→omega peak | −0.177649 | −0.164740 |
| explicit MAC trace residual in that integral | −0.258367 | −0.095687 |
| max relative D magnitude/direction split gap | 21.44% | 7.21% |

Common-horizon J+ differs 4.635%; matched CFL divisor does not establish
matched actual time step. The peak sequence repeats, but individual
pressure, viscosity and residual components do not have a certified
continuum sign from these discrete data. In particular removing the coarse
MAC residual would reverse the sign of the late signed total, a reason
to preserve it, not to claim completed closure. Mobile solver D is not
replaced by D_mag+D_dir; P_mac (not determinant proxy) is stretching.
The mobile MAC P'−D' and supplied G_tau agree to floating precision
after correcting factor 2. B components are reconstructed sampled
quantities and the explicit residual is compared to the full MAC rate.
No separate exact K'_NL and K'_visc are claimed from mobile CSV alone.
The existing projected CAPTURE replay can compute those terms.
