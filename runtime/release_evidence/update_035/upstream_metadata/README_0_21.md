# GENESIS 0.21 — Constraint Engine

New opt-in offline module in `DRNAS_GENESIS_0_13/`. This is an exact structural classifier of homogeneous FLRW dust + nonnegative cosmological constant models, not a universal constraint solver or an autonomous theory generator. The change of model family was selected by the assistant; the code classifies candidate parameter combinations. Prior engines retained unchanged, except dispatcher and research registry. No GitHub/native CORE integration.

## Reproduce
Python 3, SymPy, NumPy, SciPy. From DRNAS_GENESIS_0_13:

```
python benchmark_constraint.py
python constraint_symbolic.py
python run_all.py constraint example_constraint.json
python run_all.py constraint example_constraint.json --audit certificate_constraint.json
```

## Equations and exact proof
Units 8*pi*G=c=1, constant G (F=1). k=-1,0,+1. a>0. rho_dust=3*mu/a^3, p_dust=0, Lambda=3*lambda>=0. The total rho+p=3*mu/a^3>=0. Equations: v^2=lambda*a^2-k+mu/a=P(a)/a and dv/dt=lambda*a-mu/(2*a^2). H=v/a. Contracting initial state requires P(a0)>0 and v0<0.

For k=1 and lambda>0, cubic P=lambda*a^3-a+mu has a positive minimum at a_c=1/sqrt(3*lambda). P(a_c)=mu-2*a_c/3. Thus 27*lambda*mu^2<4 is equivalent to negative minimum for mu>=0. If additionally a0>a_c and P(a0)>0, the largest positive root a_b<a0 is simple with positive derivative, and the contracting outer branch reaches it in finite time. Positive acceleration at root causes expansion without prescribing a sign change. Equality gives a double root approached asymptotically, not a finite-time bounce. On the inner branch no such bounce occurs; no-bounce verdict is not automatically a singularity theorem. For k<=0 and nonnegative matter, lambda>=0, there is no positive root reachable from the contracting branch; lambda=0,k=1 only admits an upper turning point. Independent exact auditor isolates roots with SymPy rational intervals instead of using discriminant classification. Classification is exact for this model and rational inputs; numeric trajectories are separate cross-integrator comparisons.

On outer bouncing branch a>=a_b, constant G, positive dust density when mu>0. At bounce mu/a_b^3<2lambda, so rho+3p=3mu/a_b^3-6lambda<0: SEC fails, NEC holds. Kretschmann K=24lambda^2+12lambda*mu/a^3+15mu^2/a^6<=108lambda^2 (strict for simple root). Scale factor never reaches zero; acceleration remains positive on expanding branch, and time to infinite a diverges since v~sqrt(lambda)*a. Future causal geodesic completeness follows for this FLRW branch from a bounded positive lower scale factor and infinite cosmic time (null affine parameter proportional to integral a dt; timelike proper time dt/sqrt(1+Pcom^2/a^2)). Not a result for arbitrary perturbations or black holes.

## Results
210 factorial development cases: 13 certified simple bounces (10 positive dust, 3 vacuum), 181 no bounce on initial branch, 15 no strictly contracting initial data, one asymptotic double root. 210 exact audits, 210 modified verdicts rejected. 13 DOP853 and Radau integrations to return to initial size; max normalized Friedmann residual 3.47625e-11. Seven symbolic checks. Additional 300 reproducible pseudorandom rational cases and three near-critical exact controls audited (303/303). Prior backreaction example audit repeated. Raw numerical outputs retained. Model is a known closed FLRW solution, not novel. Positive Lambda and positive spatial curvature are model assumptions, not predictions or derived vacuum memory. No perturbation stability analysis or exterior matching; no claim of black-hole nonsingularity, nor explanation of observation bias. Next: spherically symmetric junction and causal vacuum source.
