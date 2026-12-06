# NS PHASE-LOCK03 — dissipation-weighted stability and moving-center stress

Stacked on PHASE-LOCK02 commit d71c1dd2a56109b6fd83ff18b127f1d01fe20eef, run 47326111667. That run completed 24 configurations plus exact algebra and aggregation. The new tests are exploratory, deliberately stronger and structurally different, not independent samples of a population.

## Exact obligation

Use viscosity 1, no forcing, tau=T-t, s=-log(tau), U=sqrt(tau)u, P=tau p, W=W1+W2 from PHASE-LOCK01. With a fixed center in R3 and the appropriate smoothness, integrability and cutoff-removal hypotheses, the uncut energy identity is H_s+J+D=F, with H,J,D nonnegative. D is a weighted geometric damping term, not a separate physical viscosity. For nonzero cumulative loss, define Q(S)=int F_+ ds / int(J+D) ds. If for some eta>0 and finite C, int F_+ ds <= C+(1-eta)int(J+D) ds for every S, then H(S)+eta int(J+D) ds <= H(s0)+C. This is a sufficient condition for finite cumulative J, hence the earlier fixed-center epsilon-regularity implication under suitable-solution hypotheses. It is not a necessary condition at regular points, nor is the gap proved for arbitrary data. In particular at a hypothetical singular point the cumulative loss must diverge and the identity implies liminf Q>=1. The objective is to prove an analytic exclusion of such sustained feeding from the PDE.

The ordinary time average of F_+/(J+D) is not sufficient. In a scalar countercontrol, two equal time blocks have loss 1,2 and feed 0,3. H cycles 2->1->2, time mean of the ratio is 3/4, loss-weighted ratio is 1, and J may stay positive by choosing D=H/8. Repetition yields divergent cumulative J. This is not a solution of Navier-Stokes.

The full-space quantities H,J,D,F are invariant under the NS scaling with the corresponding scaling of the center and candidate time, up to translation of s. A localized cutoff must also be rescaled for this statement. The ratio is a scale-critical diagnostic; scale invariance alone does not force a gap below one.

## Moving center

Let a(t) be differentiable, and phi=zeta(|x-a(t)|) tau^(-1/2) W(|x-a(t)|/sqrt(tau)). The additional term in the localized identity is
M=-tau int (|u|²/2) a'(t).grad(phi) dx.
The chain rule gives H_s+J+D=F_raw+C_cut+M. The original fixed-center F_raw and C_cut expressions from PHASE-LOCK02 are evaluated relative to a(t). No fictitious physical force is introduced. In the numerical model, the effective signed input is L=F_raw+C_cut+M. C_cut includes transport and diffusion boundary terms and M is coordinate transport; neither is solely mechanical work. We report both raw and effective ratios. The positive effective ratio Q_eff=int max(L,0)/int(J+D) is for that localized moving diagnostic, not automatically a regularity theorem for an arbitrary moving path.

The moving center is an approximate fluid parcel starting at (0.25,0.125,0), evolved by Heun/trilinear periodic interpolation; it is not guaranteed to track the global vorticity maximum or a singularity. Both fixed origin and moving parcel are measured on the very same velocity trajectory. Report maximum sampled vorticity and position separately. The weighted flux is computed with zero-mean discrete Bernoulli pressure, including cutoff term; report the integral of the pressure-gauge coefficient as a discretization diagnostic. Angular centering remains an approximate auxiliary diagnostic. All numerical residuals are measured, not rigorously bounded.

## Adversarial experiment

Four deterministic initial configurations (strong signed strain profile, opposed rotated strain and swirl profiles, nested multiscale profiles, separated asymmetric profiles with potential delayed feeding). Strain and swirl profiles are compact divergence-free before periodization and projection. Amplitudes extend to 2500; actual sampled velocity and the descriptive Re_proxy=Umax*max(radius)/nu are measured. No universal Reynolds threshold or extremal optimizer is claimed.

Four settings per scenario: 64³ [-2,2]³; 80³ [-2,2]³; 96³ [-3,3]³ at matched base dx; 64³ [-2,2]³ with half dt cap and CFL. Dealiased rotational NS with projected nonlinearity and split heat step. No forcing, no reset, T=.12 chosen as similarity reference, t in [0,.09], 181 common scheduled samples. T is a coordinate choice, NOT a known blow-up time. Explicit max step count; workflow timeouts. Neither long-time nor continuum convergence follows from a run completing. The name delayed refers to the intended stress scenario, not a pre-established delayed feeding event.

Report weighted positive/signed input ratios, cumulative loss/deficit, raw/cutoff/moving contributions, balance residual, energy/enstrophy/vorticity growth, recurrence after nonpositive samples at two thresholds, output-quadrature coarsening comparison and paired space/time/box differences. Fixed and moving diagnostics and grid variants are not independent statistical trajectories. Very short or missed events between sample times are possible. T3_FINITE_BOX observations are not R3 certificates. A finite sampled trajectory cannot establish infinite-s integrability; even a numerically negative result does not imply singularity.

The exact job checks differentiation, scaling exponents, the cumulative identity and scalar countercontrols. This is an algebraic cross-check, not an independent proof review of a new theorem. Do not merge, register or promote to CORE on green CI alone. Next gate: use actual adversarial cases and residuals to design a whole-space continuum certificate with non-resetting terminal handoffs and a genuine analytic tail estimate. Universal regularity UNKNOWN.
