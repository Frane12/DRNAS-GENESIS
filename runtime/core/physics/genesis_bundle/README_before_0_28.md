# DRNAS GENESIS 0.27 — Transformation Engine

Cumulative extension of GENESIS 0.26. New modules: `transform_engine.py`, `audit_transform.py`, `transform_portfolio.py` in `DRNAS_GENESIS_0_13`. Existing engines preserved; offline dispatcher updated. No native CORE or GitHub integration.

## Scope and method

Autonomous planar rational polynomial ODEs of degree <=9. From the input vector field alone, find rational linear forms l such that l·f is a function only of l·x. For l=(1,k), this requires the directional derivative along (-k,1) to vanish as a polynomial. The engine solves the resulting coefficient constraints using polynomial gcd and rational roots; it also checks l=(0,1). It then seeks a triangular polynomial shear of degree <=3 from coefficient identities or an exact linear system. A candidate is accepted only if both polynomial inverse identities and the vector-field conjugacy identity are verified by separate Fraction polynomial arithmetic (no SymPy in verifier). No completeness claim beyond this restricted search class. The equilibria and maps in this experiment preserve the origin. No time rescaling is used. If both transformed coordinates have strictly negative odd-power coefficients, a sum-of-squares Lyapunov function in the new coordinates proves global asymptotic stability. A coordinate with strictly positive odd-power coefficients proves origin instability when both coordinates have zero constant term. A valid transform alone need not establish stability.

## Reproduce

From `DRNAS_GENESIS_0_13`, install requirements and run:

```
python benchmark_transform.py
python run_all.py transform example_transform.json
python run_all.py transform example_transform.json --audit certificate_transform.json
python run_all.py transform_portfolio example_transform.json --audit certificate_transform_portfolio.json
python run_all.py discovery example_discovery.json --audit certificate_discovery.json
```

`transform_portfolio` first tries the new transformation engine, then retains old discovery on failure, with remaining work and time budget. Dispatcher provides outer process timeout. Direct benchmark calls have cooperative time limits between operations, not hard timeouts. Portfolio does not attempt old discovery when an accepted transform proves equivalence only. Prior example audited; historical full suite not rerun.

## Results

Frozen-source synthetic panel, seed 27041, 100 distinct structured inputs: 20 linear mixtures of cubic flows, 20 cubic shears of cubic/linear flows, 20 quadratic shears of cubic flows, 20 hidden unstable systems, 20 nonseparable stable foci. Generator labels are not passed to the solver; families selected by assistant to probe the method. 80/100 verified transformations: 60 global asymptotic stability proofs and 20 origin instability proofs; 20 UNKNOWN on nonseparable foci. 400/400 deliberately altered certificate fields rejected. Source hash manifest generated before panel construction and verified unchanged after run. Six archived 0.26 missed sheared problems all solved by new engine. No external independently blinded benchmark; this is a targeted development panel.

The old 0.26 discovery routine was rerun on 80 compatible instances (20 degree-six inputs exceed its field degree limit). It found 0/40 global stability proofs on the two compatible hidden stable families and 4/20 on the foci. The 40-case comparison was repeated with the same cooperative 10s cap for the old solver, retaining its 2000 work budget vs new 100 (different work definitions); results in `transform_old_equal_time.json`. The combined portfolio was rerun on all 20 foci and preserves 4 global stability proofs, leaving 16 UNKNOWN. Across the new panel the union of certified outcomes is 84/100, not 100/100; 20 instability certificates are not stability proofs. Expected UNKNOWN only means outside the new transformation class, not physically unstable. The 100-case certificate tamper count excludes the six archived replay cases.

All discovery/verification models and search rules were authored by the assistant; the executable infers the maps and checks identities. No novel physical law is claimed. Next: recover coupled normal forms, invariant subspaces and polynomial symmetries without requiring full scalar separability; integrate NEMESIS as an independent adversarial test portfolio.
