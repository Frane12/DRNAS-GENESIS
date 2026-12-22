# SELF-BRAKE18 archival signed derivative

No solver runs, workflow changes, or fitted proof constants. Use the existing ENERGY16/GEOMETRIC17 manifest in its sibling evidence directory. Example:

```sh
python3 replay.py --manifest ../ENERGY16-GEOMETRIC17/manifest.json --out result --zip tg64=/path/to/archive.zip
python3 check_self_brake18.py
```

All nine ZIPs passed SHA-256 and CRC. Eight native streams contain B′=Pdot, D′=Ddot and the named channel decomposition. Native H=(P−D)/(2Z²) and native G=(Pdot−Ddot)/(2Z³) are normalization checks, not the geometric G in this directory. The native B column is not production: B=P_csv; palinstrophy=D_csv/ν. Frozen Bnear′ in REFINE96 cannot replace missing total B′, so that archive has no new full derivative result.

The geometric derivative is evaluated from the archived tangent, without time differences. The viscous bucket includes the viscosity term of B′, viscosity of D′, and Z′=−D contribution. The nonlinear bucket includes production, pressure, stretching and transport via B′ and D′, plus Z′=B. The unassigned/projection residuals are kept separate; parent and child decompositions are not added together. The analytic weights are zero at B≤0, avoiding division by zero. The logged signed terms numerically reconstruct the independently evaluated chain rule at each sample. Pressure is not a direct contribution to Z′.

On the piecewise-linear sampled ledger, clip the H>0 window and the positive component separately. The positive variation of actual G′ is an empirical finite-window upper budget for gain of its own sampled derivative interpolant, not a bound for unobserved temporal spikes or a known global constant. Signed active viscous contribution has both signs at individual nodes in seven streams; its net active integral is positive in all eight, while the named nonlinear net is negative in all eight. TG64 by way of example: +3.76875e−5 viscous, −3.76206e−5 nonlinear; recovery +2.16489e−5 vs −7.37743e−4. Cancellation and finite-prefix accuracy do not establish spatial convergence or uniform coercivity.

See SELF_BRAKE18.md for the two active compact R³ witnesses with opposite viscous signs and the fixed-energy obstruction. The archived GENESIS/NEMESIS/NHC and CORE/NS-SAT receipt is a finite-catalogue cross-check, not an unrestricted PDE proof.

Engine reproducer: `python3 engine_check.py ../../ns_research/engine ./out-engine` from this directory after building the repository's existing CORE executable and installing its existing Python dependencies; pure rational checks do not require the engine.
