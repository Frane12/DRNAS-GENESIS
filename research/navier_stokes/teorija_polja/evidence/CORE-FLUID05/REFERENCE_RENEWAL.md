# Reference renewal and local defect correction — controlled negative and positive results

11 Dec 2026. Reopened conversation archive DRNAS_thermal_memory_T08.zip, used its memory_audit.py for the identical Gaussian geometry, A=1/5, nu=2/25, kappa=1/2, R3. All ten new rational runs use h=1/100, target 8/5, grouped heat bounds, one/two derivative memory minima and separated comparison delta=1/10000. No native Core or new DNS.

## Continuous renewal
At a switch tau, q0(t)=exp(nu(t-tau)Delta)p_n(tau); q_(j+1)=q0-int_tau^t exp(nu(t-s)Delta)B(q_j,q_j)ds. All prior final direct Duhamel sources retained under heat transport, and sufficient higher moments generated before the switch. q_j(tau)=p_n(tau), hence zero reference jump; previous error bound is carried unchanged. Bounds are triangle majorants, not actual signed field coefficients.

## Local defect correction
Keep original p=p_n, q0=p on the new interval, q1=p-int_tau^t exp(nu(t-s)Delta)R_p(s)ds, and q_(j+1)=p-int_tau^t exp(nu(t-s)Delta)[R_p+B(q_j,q_j)-B(p,p)]ds. Equivalently q_(j+1)=exp(nu(t-tau)Delta)p(tau)-int_tau^t exp(nu(t-s)Delta)B(q_j,q_j)ds. All reference corrections vanish at tau. Bound each difference through symmetric bilinear products, and choose the smaller of two complete affine norm envelopes (cumulative correction or direct heat restart) by sum of endpoints; no pointwise interpolation of a minimum. This retains the older reference as an anchor without claiming knowledge of its exact signed coefficients.

## Actual local results
| Original order | Renewal/correction | Switch | Accepted prefix | Error at prefix |
|---|---|---:|---:|---:|
| 2 | none | — | .80 | .15308082235216 |
| 3 | none | — | .79 | .13195084061897 |
| 3 | heat restart order 2 | .2 | .76 | .12388378621105 |
| 3 | heat restart order 2 | .4 | .75 | .12186591135717 |
| 3 | heat restart order 2 | .6 | .77 | .11706620194042 |
| 2 | heat restart order 2 | .4 | .77 | .1171489419384 |
| 3 | heat restart order 3 | .4 | .74 | .11466015970984 |
| 2 | one defect correction | .4 | .80 | .14072201559958 |
| 2 | two defect corrections | .4 | .79 | .12452494234399 |
| 3 | one defect correction | .6 | .79 | .1282804137137 |

Standalone independent scalar replay used ten log terms instead of six; all 776 accepted rows pass continuity, nonnegative integrals and strict barrier checks. Integrated reference chi1 bounds recorded; integrated total gradient estimates are conditional and very conservative. At .8 one defect correction improves the matched order-2 comparator by 8.073%; at .75 two corrections reduce the matched bound from .08804838399049 to .069145854575 (21.468%). No extension beyond previous best .805, nor improvement over previous fine-step .8 error .11864431926249 is claimed. Negative renewal results retained. Target 1.6 remains open.

Reproduction archive in conversation only: DRNAS_reference_renewal_20261211.zip SHA256 7078ae52ee1227fce9f41fb1c2e043f326739d9bb56fab9675adb7fb2f727fec. Contains memory_audit.py, renewal.py (SHA256 3af55ef30ef3f583260273d7440d7f4c09b95d75b6c301701112445c7a0dc148), defect.py (SHA256 d6422e826795b4ff90e541644a45a117efb18f7703adcc8a4301e0b087a1589c), ten JSON traces and audit summary. Archive not uploaded to GitHub. Next test finer steps with local defect correction, and pursue signed spectral reference enclosures to reduce the inherited nonlinear history. No runtime, workflow or main change. Arbitrary-data R3 UNKNOWN.