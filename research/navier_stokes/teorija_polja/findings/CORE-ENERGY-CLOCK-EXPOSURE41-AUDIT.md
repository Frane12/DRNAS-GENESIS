# CORE ENERGY-CLOCK-EXPOSURE41 — duration versus critical signed dissipative exposure

Base observed 42a6bc781d8a34aea40d003e19981d1d2dcd4785; uses INCREMENT-FLUX38, ABSORPTION40, 6.51R high-only criterion. No new independent closure premise. No literature novelty asserted. Smooth decaying incompressible unforced R3 NS prefix [s,T), rho,nu>0. Fix M>0, h=P_{|xi|>=M}u and v_K Gaussian-mixture weight of FLUX38 (alpha in (1,2)). Phi_h=-rho <v_K h,(h.grad)h>, d_h=rho nu ||sqrt(v_K) grad h||_2^2, d_u analogously, D=integral_s^T d_u dt. Let E=rho||u||_2^2/2, Y=||grad u||_2^2. By energy balance d sigma=-dE=rho nu Y dt. Define f_K=d_h/(rho nu Y) in [0,1] and F_K=Phi_h/d_h, with zero ratios when the denominator vanishes (Phi_h=0 if d_h=0 by ABSORPTION40). Then integral Phi_h dt=integral F_K f_K d sigma and integral d_h dt=integral f_K d sigma. This uses signed transfer, not an absolute proxy. For e=|u|^2/2, Q=int e^2, G=int |grad e|^2, W=int e|grad u|^2, existing concentration clock epsilon'=2nu(G+W)/Q gives d sigma/d epsilon=rho Y Q/[2(G+W)] wherever positive denominators; otherwise use the time-parametrized measure. No proportionality between the two dissipation rates assumed.

## Necessary positive excess under hypothetical finite breakdown
For fixed eta in (0,1) set theta=1-eta and
  X_eta(K,M)=K/(rho nu^2) integral_s^T [Phi_h-theta d_h]_+ dt
            =K/(rho nu^2) integral [F_K-theta]_+ f_K d sigma.
The positive part is taken only after the signed instantaneous transfer is evaluated. Let c_*=c_alpha 2^(-alpha) q_* >0 be the necessary normalized liminf of K D/(rho nu^2) from FLUX38 under hypothetical finite H1 breakdown. For each fixed M, FLUX38 proves int Phi_u=int Phi_h+o(1/K); initial weighted energy W_K(s)=o(1/K), terminal weighted energy nonnegative. Thus
  int (Phi_h-theta d_h) >= D-theta int d_h - W_K(s)-o(1/K)
                        >= eta D-o(1/K).
Hence a finite breakdown requires liminf_J X_eta(K_J,M)>=eta c_* for every fixed M,s,eta. Conversely, liminf below eta c_* on an unbounded subsequence suffices for continuation under the same earlier hypotheses. This is a sufficient reformulation of the same P0; no inequality bounding X_eta universally is established. Strict positive excess needed, not pointwise monotonicity of Q. K/(rho nu^2) has inverse-energy units. For fixed K all integrated signed quantities are finite under the FLUX38 assumptions.

## Duration bound and the remaining coupling
ABSORPTION40 gives |F_K|<=a_M=C_S||h||_3/nu. Positive excess can occur only on B_M={t:a_M>theta}. Sobolev, interpolation and spectral Poincare give
  a_M^2 <= C_S^3/(M nu^2) ||grad h||_2^2.
Consequently
  |B_M| <= C_S^3/(theta^2 M nu^2) integral_s^T ||grad h||_2^2 dt = o(1/M)
as M->infinity on this same hypothetical solution (dominated convergence of its finite energy-dissipation integral). The previous fixed-M slow removal is NOT uniform in M: do not freely set M=K or exchange limits. At fixed M the necessary excess satisfies
  X_eta <= K/(rho nu^2) integral_{B_M} (a_M-theta) f_K d sigma.
This explicitly identifies the remaining issue as critical weighted energy exposure rather than Lebesgue duration. Neither the finite total energy nor the short B_M measure controls the normalized weighted excess; the high-frequency dissipation may concentrate on those times. If one proves that this weighted upper bound has liminf below eta c_* for a fixed M (or proves an appropriately justified diagonal version), continuation follows.

Scaling obstruction to a duration-only argument: take a fixed smooth solenoidal bandlimited profile H supported away from zero frequency and the state family h_lambda=nu lambda H(lambda x), K proportional to lambda. Then a_M is scale invariant for proportional cutoffs, Y_h=nu^2 lambda ||grad H||_2^2, E_h=rho nu^2/(2lambda)||H||_2^2. An illustrative event with duration 1/(nu lambda^2) has dissipative cost rho nu^2/lambda times a fixed factor. It tends to zero in absolute energy and duration yet is order one in normalized critical energy units. The sum of such costs over geometric scales is finite. This is a dimensional/state-family obstruction, NOT an NS trajectory, a singular solution, or proof such events occur. The exact question is whether signed energy-transfer dynamics forbid a persistent positive critical excess.

## Existing numerical evidence only
INCREMENT-REPLAY39 run 49766635926, artifacts 16983795873/16983751320. At M=8 the 30 later sampled panels (two grids of same path, three times and five K values each) have F_K<=0.411, hence instantaneous positive excess with eta=0.5 is zero at those samples. This does not certify the time integral, arbitrary M or the K->infinity limit. No new experiment or new artifacts, no re-count as independent trajectories. CHECKPOINT37 128 job 153241302944 still active at check. No duplicate dispatch. Next priority: time-resolved signed excess from available states, with actual sampling and independent spatial resolution checks; four snapshots alone cannot bound the integral. Global R3 OPEN.
