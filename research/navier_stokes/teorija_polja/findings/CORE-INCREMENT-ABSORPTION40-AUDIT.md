# CORE INCREMENT-ABSORPTION40 — relative viscous gap for the existing high-only P0

Base main observed 61397d9131e2e1b42864eceaae5c088cafe0c37f. Uses CORE-INCREMENT-FLUX38 and 6.51R (conditional high-only shell criterion), not an independent closure premise. No literature novelty asserted. Smooth decaying incompressible R3 prefixes, rho,nu>0. Fix M, s; h=P_{|xi|>=M}u (solenoidal; diagnostic, not independent NS solution). G_K is the even positive normalized Gaussian mixture of FLUX38, v_K=1-G_K*. Write delta h=h(x+r)-h(x). At each smooth time define Phi=-rho <v_K h,(h.grad)h> and D_h=rho nu <v_K grad h,grad h>.

## Exact identities and absorption

For real fields f,g, <v_K f,g>=(1/2)int G_K(r)<delta f,delta g>dr by evenness and translation invariance. Since delta[(h.grad)h]=h(x+r).grad(delta h)+(delta h.grad)h(x), the first contribution vanishes by div h=0. Thus
  Phi=-(rho/2)int G_K delta h_i delta h_j partial_j h_i dx dr
      =(rho/2)int G_K h_i delta h_j partial_j(delta h_i) dx dr.
  D_h=(rho nu/2)int G_K |grad delta h|^2 dx dr.
Let C_S be the vector homogeneous R3 Sobolev constant ||f||_6<=C_S||grad f||_2. Holder 3,6,2 gives
  |Phi| <= (C_S ||h||_3/nu) D_h.
Also write X_K= int G_K |h(x)|^2 |delta h|^2 dx dr, Z_K=int G_K |grad delta h|^2 dx dr.
  |Phi| <= rho/2 sqrt(X_K Z_K).
Time Cauchy-Schwarz on [s,T) gives int Phi <= (rho/2)sqrt((int X_K)(int Z_K)), when finite. These are sufficient absolute bounds; the exact signed identity retains cancellations. [X_K]/[Z_K]=nu^2, so the ratios are dimensionless. X_K can be measured by the same-state convolution identity
  X_K=int |h|^4 + int |h|^2 (G_K*|h|^2) - 2 int |h|^2 h.(G_K*h).
No claim that the absolute overlap estimate is sharp or numerically tested.

## Strict gap, not just nonpositive net balance

Let D=integral_s^T D_K^u dt (full weighted dissipation) and D_h^int=integral_s^T D_K^h dt<=D by Fourier orthogonality. FLUX38 uses a fixed M and proves integral_s^T Phi_K^u dt=integral_s^T Phi dt+o(1/K), conditional on its previously stated smooth-prefix and energy hypotheses. Full weighted energy identity D=W_K(s)-W_K(T-)+integral Phi_K^u, W_K(T-)>=0, K W_K(s)->0 for alpha>1 and fixed smooth s. If on an unbounded subsequence K_J one has integral Phi <= (1-eta)D_h^int with fixed eta in (0,1), then eta D<= W_K(s)+o(1/K); thus K_J D->0 along this subsequence, contradicting the strictly positive necessary liminf of 6.51R/FLUX38 for hypothetical finite breakdown. Conditional continuation follows. Merely integral(Phi-D_h)<=0 without a fixed gap does NOT yield the contradiction. Sufficient but unproved routes to the strict gap:
  (C_S/nu) (integral ||h||_3 D_K^h / D_h^int) <= 1-eta;
or (integral X_K)/(nu^2 integral Z_K) <= (1-eta)^2.
For zero denominator flux vanishes. No assertion that these conditions hold universally.

Energy provides int ||h||_3^2 dt <= (C_S/M) int ||grad u||_2^2 dt for M>0 using ||h||_3^2<=||h||_2||h||_6, spectral Poincare and Sobolev. It does NOT control the D_K^h-weighted mean; rare high concentration times may dominate. NS scaling h_lambda(x)=lambda h(lambda x), K_lambda=lambda K, M_lambda=lambda M leaves ||h||_3 and X/(nu^2 Z) invariant although energy scales as lambda^-1. Therefore no small critical ratio follows from small instantaneous total energy alone. Global R3 OPEN.

## New archive diagnostics

INCREMENT-REPLAY39 run 49766635926, jobs 153314625612 (96) and 153314626172 (64), both success. Artifacts 16983751320 and 16983795873. Final logs reviewed; binary artifacts not independently downloaded/replayed this turn. 4 snapshots per grid, 4 M x 5 K, not independent trajectories. M=8 gives Phi<D_h at 15/15 later panels per grid; e.g. TG96 tau=12 K=16 Phi=10.468000323954003, D=50.29353857469318, ratio=.20814. Largest later M=8 Phi/D over these grids is approximately .411 at TG96 tau=12 K=64 (6.664809593100538/16.230671590572815); sampled gap does not bound unsampled times or arbitrary K,M. M=4 has positive net examples (TG96 tau=12 K=64 Phi=18.748567146178623, D=17.23213142157784). Max direct/rotational pairing error 2.842170943040401e-14. Values are periodic means, not physical R3 integrals. CHECKPOINT37 128 job 153241302944 still active at check; no new run dispatched. Next: use actual 128 checkpoints, if available, then measure the overlap X_K from saved fields and only pursue time-integrated signed gap if required temporal sampling exists. No claim of continuity or critical asymptotic proof.
