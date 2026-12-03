# RECORD-CUTOFF30 — running maximum and one-sided spectral switches

Independent follow-up to GLOBAL-CLOSURE29 #172, exact head 6320fa8f4c09f0cddd2db1c4812f20344f5f55ce; no import of unmerged code. Unforced smooth finite-energy incompressible R3, viscosity nu>0, same conventions and strain-tail estimate as ORCH16 and CLOSURE29. Conditional research only.

Let Z=||curl u||_2^2/2, E=||u||_2^2/2, Z_*>0, kappa>0. Define L(t)=max_{0<=s<=t} Z(s). On each compact subinterval of the existing smooth interval, L is absolutely continuous, nondecreasing, and L'=0 almost everywhere outside the record-growth set B={L'>0}; on B, L=Z and L'=Z'. This standard running maximum fact follows from local constancy wherever Z<L and equality of derivatives almost everywhere on the equality set. No existence past a putative maximal endpoint is assumed.

Choose R(t) the largest dyadic positive radius with R^3<=kappa^2(Z_*+L). It is nondecreasing, locally finitely switching, and bounded below by a positive initial radius. At record-growth times ONLY, R^3<=kappa^2(Z_*+Z). This permits the CLOSURE29 strain decomposition estimate at those times: writing H=||S_hi,R||_2^2, take M=kappa(Z_*+Z)+192 H^2/nu^3. The ORCH16/CLOSURE29 tail estimate gives Z'<=2 M Z-nu D/2. Hence almost everywhere

    d log(Z_*+L)/dt <= 1_B [2 kappa Z + 384 H^2/nu^3].

In this line use Z/(Z_*+Z)<=1 for the high term, and cancellation of (Z_*+Z) in the low term. Integrate and E'=-2 nu Z to obtain

    log((Z_*+L(T))/(Z_*+Z(0))) <= kappa E(0)/nu + 384/nu^3 integral_0^T H^2 dt.

No extra kappa Z_* T term is needed. The cutoff constraint need NOT hold with instantaneous Z off the record set; using the original differential inequality there would be invalid.

On each fixed-cutoff interval, F=H^2/(2R^2), N_R is the signed nonlinear transfer into H, G=||grad S_hi||_2^2>=R^2 H. CLOSURE29 gives F'=(H/R^2)N_R-2nu HG/R^2. At every upward switch the projection is nested at the same velocity, so H_after<=H_before and F_after<=F_before. Every jump is nonpositive, including multiple levels crossed; no positive jump budget is required. Summing over any compact smooth prefix (using one-sided values at switches) yields

    2 nu integral_0^T H^2 dt <= F(0) + W(T),
    W(T)=integral_0^T H N_R/R^2 dt.

Thus a uniform upper bound for W(T) over prefixes approaching a finite maximal endpoint would imply a uniform H1 bound and standard continuation, subject to independent review of the analytic derivation. No such bound has been proved; in particular this construction does not exclude singularity. Dropping nonpositive jumps is safe but may lose useful cancellation. The signed transfer may have large negative contributions; keep exact signs. This is a sufficient criterion, not a claim of necessity, novelty or equivalence to the global problem.

## Tests

24 exact scalar paths with rises, falls, record re-entry, dyadic cutoff crossings, two viscosities and two kappa values (Z_*=1). Rational split at each record crossing and cutoff crossing, exact independent interval integration and prefix ledger replay. Synthetic H=Z/(1+R), G=R^2 H, N=H'+2nu R^2 H for bookkeeping only, not asserted to solve Navier-Stokes or satisfy its strain inequality. Test that the instantaneous cutoff can fail away from records without invalidating the record gate; reject tampered scope, parameters, record gate, cutoff, time, jump, integral and incomplete ledger. Four native finite SAT/UNSAT queries with independent certificate replay. No CDCL fallback. No new schedule, no production registry or memory change, no theorem promotion. The remaining analytic obligation is uniform signed flux for actual whole-space trajectories, not the scalar test outcome.
