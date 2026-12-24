# LONG EVOLUTION & BRAKE CAPTURE — physical scaling and intake audit
24 December 2026. Related to QUADRATIC-BRAKE.md and CONTINUUM-QUADRATIC-NO-POINTWISE-BRAKE.md.

## Original 74 candidates
The source ChatGPT conversation records a 4096-case numerical search, 74 positive triple-sign candidates, and 74 coarse N12 RK4 trajectories to 0.05, with 56 still setting new Q maxima. See user-accessible message https://chatgpt.com/c/6b2b92e1-8e78-83eb-8497-12126fc062d3?messageId=991665c6-8ae3-435c-aaa5-afb798dcdae8 and the follow-on message f781f4e8-d0ed-4f2f-93ba-a65cd7160eb3. Source links are sandbox files ns_Q_audit.npz, ns_Q_audit.py, ns_Q_evolve.py, ns_Q_evolve_12.csv; their bytes are not attached/available through the visible conversation or the Library title search. The exact initial coefficient grid, viscosities and source code have not been independently recovered. Asked author to supply ns_Q_audit.npz. No assertion that these 74 are reproduced. The original source reports SymPy DPLL2, not DRNAS CORE, and the original Q derivative convention must be audited (correct Q'=2EH'/(nu Z²)-(nu Z/E)Q(2Q+1)). New verified rational witness trajectories are distinct tests, not replacements or a claim that the 74 were rerun. On receipt of NPZ, validate format, Fourier normalization, solenoidality, full rational or numerical tangent Q jets, and hash before integrating those same original fields.

## Exact scaling law for braking and recharge
Let u be any smooth full-space solution with E0>0 and nu>0, no spatial or time forcing. For s,lambda>0,
    u_new(t,x)=s lambda u(s lambda² t,lambda x),
    p_new(t,x)=s² lambda² p(s lambda² t,lambda x),
    nu_new=s nu.
Then E_new=s²/lambda E, Z_new=s² lambda Z, H_new=s³ lambda³ H at the corresponding time, and
    Q_new(t)=Q(s lambda² t),
    Q_new'(t)=s lambda² Q'(s lambda² t),
    Q_new''(t)=s² lambda⁴ Q''(s lambda² t).
This is an exact one-to-one mapping between trajectories under the stated parameter changes. Hence any well-defined finite event time of H crossing, Q stationary point, Q'' sign reversal, subsequent H refills, or equal-Q records transforms as t_new=t/(s lambda²). Preserves event ordering; absent events stay absent. For a finite interval, with the current convention J=integral H_+²/Z³ dt,
    J_new=lambda/s J,   (E0/nu) J invariant,
    nu^5 t_event / E0² invariant.
In particular absolute event time alone is not a universal physical constant across scales, amplitudes and viscosities. A meaningful event-delay comparison must report this dimensionless time (on R³) as well as the dimensionless initial shape, and cannot infer that changing amplitude at fixed nu is itself a simple same-nu time scaling. On the periodic torus volume-normalized norms have different spatial-scaling behaviour if domain size is held fixed; compare matched meshes/domains, and report physical t and nondimensional scales explicitly. An observed delay law on finite fields is not a uniform bound through infinitely many recharges.

## B-ledger: two low sectors rigorously paid, one joint residual
This is an *alternative* ledger, not to be added to previously extracted v dissipation. Use F_M=||b||²/(8nu M²), b=Leray(u×omega), rho=log(M/M0), j_rec=M'^2/(4M³), G0=grad u (grad u)^T minus its isotropic part, S_b=sym grad b. As previously derived,
    F_M' + ||grad b||²/(4 M²) + 2rho' F_M
       = -integral (u×b)·curl b /(4nu M²) - integral S_b:G0/(2 M²).
Fix theta,beta>0, theta+beta<1 and a fixed kappa>0. Define the instantaneous source partitions (not transport regions):
    A={|u×b|²<=2theta nu rho' |b|²},
    C={|G0|<=kappa M |grad u|}.
When rho'=0, A includes only zero cross product, so no artificial growth of the low angular sector on a declining record. Use Young on A:
    -integral_A (u×b)·curl b/(4nu M²)
         <=theta ||grad b||²/(4M²) +rho' F_M.
Use Young on C:
    -integral_C S_b:G0/(2M²)
         <= beta ||grad b||²/(4M²)+kappa² Z/(4beta).
These inequalities bound the integrands using actual tensors of one solution, and div b=div u=0 gives the global equalities for curl and gradients. Since rho' F_M>=j_rec on advancing records and zero off records, one obtains the rigorous partial estimate
    F_M' +(1-theta-beta)||grad b||²/(4M²) + j_rec
       <= kappa² Z/(4beta) + R_joint(t),
    R_joint=-integral_(A^c)(u×b)·curl b/(4nu M²) -integral_(C^c) S_b:G0/(2M²).
No twice-paid normalization or diffusion: theta,beta share one physical gradient term; exactly one half of the record-normalization payment is allocated to low angular transfer, and j_rec remains. On moving masks we do not differentiate a masked storage, only partition a signed source, so no boundary term is omitted. The low-gradient term is bounded cumulatively by kappa² E0/(4beta nu). This is a genuine closed component, not a proof of the high complement. In a finite singular branch the signed integrated R_joint must still diverge superquadratically relative to log(M/M0), by the previous final-claim audit. No control of the unrestricted complement is asserted. Preserve both signs; the cross term must be evaluated jointly rather than treating absolute magnitudes as independent energy demands.

## Experimental plan
For each recovered original candidate, archive exact initial data/hash, corrected full-jet classification and input viscosity. Integrate with full dealiased projected NS, adaptive stable step, save state and diagnostics; progress T=.2,.5,1,2,5 only while matched spatial and temporal gates pass, with N24/N48/N96 refinements as warranted. Detect separately first Q''<0, first Q'<=0, H<=0, and H<0->H>0 (the last is true recharge; decline of Q alone is not). Record all accepted intervals and each positive H episode's Delta J, Q maxima and energy spent, including regions after first decline. Pressure/deformation/viscosity must be computed from the same field. Reject underresolved later parts, preserve last verified checkpoint. Compare dimensionless as well as raw times. No claim about arbitrary many episodes from a finite horizon.
