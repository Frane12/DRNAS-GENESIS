# PHASE-LOCK06 — dynamic pressure–velocity decoupling

Research-only successor to #225. On a smooth unforced whole-space NS prefix, viscosity normalized to one, fixed center and fixed radial shell cutoff z, let tau=T-t, s=-log(tau), y=r/sqrt(tau), B=p+|u|²/2, v=u·n. Define q=z W'(y), h=z d(y)/sqrt(tau), k=z sqrt(tau) W'(y)²/d(y) as in PHASE-LOCK05. Choose c(s)=int kB/int k for nonzero k mass. Let F=int q(B-c)v, R=int h v², A=int k(B-c)², D=int h |u|²/2. Then F²<=RA and R<=2D. In the continuum, int qv=0 by incompressibility and radiality, so the subtraction does not alter F. P=(F+)²/(2D)=gamma chi_+² A with gamma=R/(2D), signed chi=F/sqrt(RA) when RA>0.

Differentiate with respect to s (dt/ds=tau):
- F_s=int q_s(B-c)v + int q(B_s-c_s)v + int q(B-c)v_s.
- R_s=int h_s v² + 2 int h v v_s.
- A_s=int k_s(B-c)² + 2 int k(B-c)B_s (the c_s term vanishes by weighted centering).
- chi_s=F_s/sqrt(RA) - (chi/2)(R_s/R+A_s/A).
- c_s=[int k_s(B-c)+int kB_s]/int k.
Here v_s=tau n·[Delta u+P_L(u×omega)], B_s=tau B_t, and Delta B_t=div(u_t×omega+u×omega_t), with omega_t=curl u_t and consistent pressure gauge. P_L is the Leray projection. The equivalent ordinary pressure equation is -Delta p_t=partial_i partial_j(u_it u_j+u_i u_jt). Retain full nonlocal pressure, not just a local pressure model.

For each fixed z, q_s=z y W''/2, h_s=z(d+yd')/(2sqrt(tau)), k_s=z sqrt(tau)[-W'^2/d+y(2W'W''/d-W'^2 d'/d²)]/2. These are exact identities on smooth prefixes, not a sign theorem. In particular neither chi_s nor its positive part has a predetermined sign; an elementary rotating-vector scalar control demonstrates the algebraic obstruction, not a fluid counterexample. An analytic estimate of integrated gamma chi_+² A relative to J, including temporal concentration and unresolved scales, remains open. Any bound that assumes uniform derivatives near a possible singularity is circular.

Numerical campaign: same 16 configurations as #225 except spatial refinement 80→128, use smooth nested radial cutoffs with a nonnegative telescoping partition. Fixed origin only. Weight, pressure, viscosity and nonlinear derivative contributions separately logged; compare integrated F_s with endpoint changes, chi_s residual, gauge defect, positive-growth counts, actual P/J, coarse and late diagnostics. Time derivative is that of the semi-discrete dealiased projected ODE, not exact derivative of the split integrator. Transition width <4dx is marked unresolved; even >=4dx is heuristic, not certified. Finite periodic trajectories, finite sampled time and space, not R3 continuation evidence. No universal inequality or independent theorem review, no CORE registry/scheduler/main changes or merge.
