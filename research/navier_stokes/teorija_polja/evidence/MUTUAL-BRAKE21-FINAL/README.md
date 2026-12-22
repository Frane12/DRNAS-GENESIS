# MUTUAL-BRAKE21 final archival supplement

Read-only independent replay of all four completed RANDOM42 lanes from [MUTUAL-BRAKE21 #502](https://github.com/Frane12/DRNAS-GENESIS/pull/502) and [run 51116296052](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51116296052). Every trajectory ZIP was authenticated by the SHA-256 manifest and complete CRC tests. The initialization protocol is a matched seed42, RMS amplitude 1, ν=.025, periodic T=3; authenticated initial comparison (artifact 17570799787, SHA 6beeb7e80a6cd60e2a8be9392c0a807341a57de23f589216ec7a1e2778931684) reports max cross-grid Fourier coefficient differences below 1.0×10⁻¹⁶ on the common physical spectrum. The current record is not a claim about a different local run at unspecified amplitude. Common cadence is exactly 1201 timestamps within 1e-11; finest half-step native has 2401.

From original signed production/dissipation derivative channels, SELF-BRAKE18 reconstructs G′=NL+viscosity+residual at each sample. Integrals use piecewise-linear physical-time channels, split at both sign crossings for the joint gate. Durations use physical time and the reported Z integral is energy-clock length. The largest P−D remains negative in each lane (64³ ≈−.461436); none samples an active F>0 or an active joint-positive event. This case does not test universal active dynamics.

- Sampled G peaks on 32³/48³/64³ are 1.025766/1.052768/1.053935 ×10⁻⁶; 64 base and half match at t=.4075. On the common cadence the initial NL>0 and viscosity>0 episode ends at t=.0019489987686 or .0019489987680. At full native half-step diagnostic cadence it ends at .0020980025224 (+7.65%): shared cadence convergence does not resolve an event shorter than the common sampling interval. Full-native net G gain is 8.1811×10⁻¹² vs 7.5986×10⁻¹² on common, and the episode is initial-boundary-censored, not enstrophy-active.
- Genuine late geometric recharge is matched across the 64³ pair: t≈2.196183–3, net +1.16513×10⁻⁸, from viscous +5.26631×10⁻⁸ versus nonlinear −4.10118×10⁻⁸ at half step. It is still right-censored at T=3 and it is not joint co-drive or enstrophy growth.
- Full-native positive G variation: 1.06556978×10⁻⁶ → 1.06557955×10⁻⁶; 64³ max enstrophy tail .065758%. Independent G′ integral versus endpoint discrepancy drops from 4.11×10⁻¹³ to 1.03×10⁻¹³; integrated absolute signed-decomposition residual is ≈1.8×10⁻²¹ on both. These do not assert intersample or continuum sign certification.

```sh
python replay.py --manifest manifest.json \
  --zip rnd32=/path/to/32.zip --zip rnd48=/path/to/48.zip \
  --zip rnd64=/path/to/64.zip --zip rnd64dt2=/path/to/64half.zip
```

No new DNS, no workflow changes, no change to the original MUTUAL21 branch.
