# R3 CYLINDER-POLARIZED04 — symmetrized Leray multiplier, full-residual handoff

Stacked research-only proof adapter on #227 exact head 0fce86bbbca17f2995ff7c38230f27b540042f36, related #219/#210/#118/#153. Parent dedicated and common CI 47355218248/47355218774 both successful. No modification of main, existing certificate, ledger, scheduler or native solver. No new native experiment or theorem admission. This applies to the actual continuum Fourier convolution on R3, not torus transfer. No literature-wide novelty claim.

## Exact factor one-half in the symmetrized symbol

Use the parent Fourier convention and B norm. For real output frequency xi != 0, e=xi/|xi|, P=I-ee^T, define the symmetric bilinear kernel
    K_xi(a,b)=i P[(xi·a)b+(xi·b)a]/2.
For complex a,b write a_parallel=e·a, a_perp=P a and similarly b. Orthogonal decomposition for the Hermitian norm gives
    2 |K_xi(a,b)|/|xi| <= |a_parallel||b_perp|+|b_parallel||a_perp|
      <= |a||b|.
The last step is ordinary two-component Cauchy-Schwarz, with no phase hypothesis. At xi=0 set the divergence symbol to zero. Constant 1/2 is sharp pointwise even for individually solenoidal inputs: xi=e1, eta=e2, zeta=e1-e2, a=e1, b=e3 gives equality. This witness is symbol-level, not a velocity field.

Define S(a,b)=P div(a tensor b+b tensor a)/2 (operator notation, not strain). Symmetrization is exact under exchange of convolution variables, not omission of ordered pairs. In particular S(u,u)=P div(u tensor u) and S(v+e,v+e)-S(v,v)=2S(v,e)+S(e,e). Submultiplicative parent weight and Young L1/L2 now give B(S(a,b))<=K B(a)B(b)/2 for output support radius K, and B(exp(nu t Delta) S(a,b))<=7 B(a)B(b)/(32 sqrt(nu t)). Thus all frequencies including zero-neighborhood are accounted for. The coefficient is not a reduction of the physical nonlinearity.

## Carry through all Taylor coefficients and full residual

Same exact global-time polynomial v_N and lifted Taylor-Green reference as #210/#219/#227, same a_0=63M/4. The recurrence for a_j changes only the coefficient 2(j+2) of the complete quadratic convolution to (j+2); the ordered sum is symmetric by exchanging i,l. The diffusion term is unchanged. For all residual degrees j=N..2N change 2(j+2) to (j+2) in the same complete sum; retain the linear residual at j=N. No frequency cutoff of the actual solution or discarded Taylor defect.
With h=1/(128M), d=nu h^2, V_j and integrated full residual I_j defined as in #227 using the new bounds, set alpha=7h/16 instead of 7h/8. Strict conditions
    e_j+I_j+alpha(2V_j delta_j+delta_j^2)<delta_j,
    2alpha(V_j+delta_j)<1
give the same Duhamel ball and strong continuation, conditional on parent analytic premises; e_(j+1)=delta_j and same global-time polynomial. No reset. Cylinder estimate retains parent fixed-origin lower bound and all-center upper bound; ratio bound (22/21)(H/L)^2/16 where e=(V_j-a_0+delta_j)/4+7M nu t_(j+1), L=7M/5-e, H=10M/7+e. Strict prefix stops at ratio>=3/40 or invalid L. All cylinders in the accepted prefix satisfying parent conditions, including across handoffs, are covered. No measured maximum or general all-center lower bound.

## Consequence for the older #118 all-time open-neighborhood argument

For X=X_-1(error), Y=X_1(error), V=X_0(reference), r=X_-1(full residual), the same symbol improves the parent differential inequality to
    X'+nu Y <= XY/2 + V sqrt(XY)+r.
Under X<=nu/2, Young gives V sqrt(XY)<=nu Y/4+V^2 X/nu, so X'+nu Y/2<=V^2 X/nu+r. Hence for J=int_0^infty V^2 and F=int_0^infty r, the strict condition
    (epsilon+F) exp(J/nu)<nu/2
is sufficient using the same parent continuation hypotheses, including int X_1(v) finite. Compare original #118 (epsilon+F) exp(4J/nu)<nu/4. The exponential coefficient drops by 75% and the bootstrap cap doubles, without changing F or J or assuming an additional cancellation. Later optimized #118 variants may already improve some parameters; no claim of best known radius, generic cover, or numerical radius measurement. This is a separate analytic corollary not included in the following finite-prefix test counts.

## Actual arithmetic and negative controls

Local run on matched 50 rows and matched maximum of 48 slabs for both baseline and new method (not a comparison with an artificially capped 12-slab baseline). First 12 baseline reproduction: 584 accepted and 394 strict slabs, exactly #227. At 48 cap: baseline 1961 accepted, 848 strict; new 2248 accepted, 1182 strict (+39.39% strict), 46/50 extend strict prefix, 16 new rows reach cap. Stress M=16, nu=1, N=8, epsilon=M/10^6: baseline 33 slabs vs new 48 (right-censored, +45.45%); T=33/4194304 -> 3/262144. New final ratio .07281568297020699. At matched 12 slabs, delta decreases .000332656307510901 -> .00007081790649463917 (-78.71%); ratio .0704254491818643 -> .06929517215255326. These are rational upper bounds on a restricted continuum family, not measured errors.
512 complex integer symbol tests, 4 subsharp constant controls, 300 mutated row controls all passed. Independent arithmetic recurrence, Horner and shifted integral replay used. Local source SHA256 f1053fb672947a6e7efd4673684ea58992b7cfeffbf3e12cda84ca4a4c0c1d7e; local run skipped parent SHA check, CI checks parent source. No independent analytic review, no actual convolution profile/trajectory, no new native decision. Run python research/challenges/ns_r3_cylinder_polarized04.py.

## External and open scope

Authors' Alpoge-Buckmaster repo at ad53419de079eb8f95f60313473374624a348546 unchanged on Dec 4; lean/NOTICE explicitly states neither certificate nor required cell data are supplied. No release observed; no Lean/profile replay. CLAIMED/PENDING. Our finite controlled intervals do not exclude later twisted-periodic critical concentration; the sufficient #118 open classes need not include a putative blowup datum. Distinguish ordinary unforced NS from fractional and forced profile problems.
Main run 47392890563 actual autonomous logs show history 144->192, 18 SAT/30 UNSAT, 0 new admitted cases; no local fork/overwrite of that checkpoint. Review this adapter and its parent chain in the existing CORE-gated route before registering/activating any new experiment. No duplicate workers. native_new_decision=NOT_RUN, analytic_review=PENDING, trajectory=NOT_COMPUTED, universal_regularity=UNKNOWN.
