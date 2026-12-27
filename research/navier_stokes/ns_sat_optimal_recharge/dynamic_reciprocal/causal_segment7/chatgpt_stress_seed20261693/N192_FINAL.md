# Completed 192³ local spatial control, t=2.0–2.3

**Status: completed floating-point numerical experiment; not a validated continuum bound.** The first parallel attempt was killed; this sequential retry exited successfully and wrote its final local checkpoint. Reproduced by `replay.py --workdir /path/to/empty/directory --through 2.3 --controls` (or last stage in `recipe.json`, using the corresponding reconstructed 160³ t=2.0 checkpoint).

The 192³ evolution starts by zero-padding the same 160³ Fourier checkpoint at t=2.0, preserves all prior cumulative history, and uses dt=0.006. It is not a full independent 192³ replay from t=0. The comparison below is at common times, on the same initial checkpoint. The small change of S upon padding is from numerical quadrature; no previous cumulative diagnostic is reset. The t=2.00 row below is the inherited shared history value; the freshly reconstructed N192 initial diagnostic is given separately in CONTINUATION_START.

| t | aug (160³) | aug (192³) | Ib (192³) | S (192³) | z (192³) |
|---:|---:|---:|---:|---:|---:|
| 2.00 | 418.105756 | 418.105756 | 245.232665 | 1016.075163 | -3637.882542 |
| 2.06 | 455.603427 | 482.764263 | 234.890173 | 1091.076162 | -3657.736758 |
| 2.12 | 495.200722 | 551.812815 | 224.266818 | 1170.748068 | -3992.560787 |
| 2.18 | 535.532722 | 616.463155 | 213.463990 | 1246.201237 | -4713.959923 |
| 2.24 | 575.549206 | 678.057925 | 202.858251 | 1318.401745 | -5322.992202 |
| 2.30 | 612.255241 | 736.308448 | 192.577709 | 1386.932809 | -5840.553936 |

At t=2.3 on 192³: X=113.147642185, χ=215.904197291, Z=8.757195345, Y=3.324878505, signed energy quadrature residual=-5.8267524920e-11. The final tail proxy is 2.25038561e-06; it is not an interval spectral error bound. Local 192³ vs 160³ aug difference is 16.84799% relative to 192³. The sign of regeneration is seen on both meshes and the 192³ magnitude is larger, not yet spatially converged. The earlier dt/2 check applies only at N=160 through t=2.12; there is no 192³ dt/2 test. This is not a bound for arbitrary repeated regeneration or a proof of singularity/regularity. The 192³ checkpoint is local (not uploaded), but the complete source and replay recipe are archived.

## Raw console records

```text
CONTINUATION_START {"N": 192, "N0": 160, "t": 2.0, "prior_Ib": 245.2326647895908, "prior_aug": 418.10575640593595, "U": 0.9969076802343817, "Z": 6.9741845593500695, "A": 914.9989208175103, "P": 2.807964802719822, "Y": 2.6249650185563196, "chi": 269.00576930496396, "X": 96.11426855877836, "z": -3638.027852271909, "H": 4618.976310294485, "S": 1016.1181266888569, "G1": 262.4110364783618, "f": 0.7499678195533491, "tail": 0.0}
{"t": 2.06, "chi": 258.57860793026975, "Ib": 234.89017255280797, "aug": 482.7642633628094, "S": 1091.0761618219678, "z": -3657.7367578817325, "tail": 2.4553348925312404e-08}
{"t": 2.12, "chi": 247.86760367047432, "Ib": 224.26681757101832, "aug": 551.8128147334852, "S": 1170.7480681744335, "z": -3992.5607869529454, "tail": 3.478492143259158e-07}
{"t": 2.18, "chi": 236.97440509070756, "Ib": 213.46398955926176, "aug": 616.4631553520952, "S": 1246.2012368048, "z": -4713.95992260934, "tail": 1.0044442227374885e-06}
{"t": 2.24, "chi": 226.27704679974687, "Ib": 202.85825066764323, "aug": 678.0579246770307, "S": 1318.401745021354, "z": -5322.992202201507, "tail": 1.6497455388650666e-06}
{"t": 2.3, "chi": 215.90419729122667, "Ib": 192.57770923665865, "aug": 736.3084475870254, "S": 1386.9328093623333, "z": -5840.553936455312, "tail": 2.250385608257096e-06}
SUMMARY {"N": 192, "dt": 0.006, "T": 2.3, "seed": 20261693, "initial": {"U": 0.9969076802343817, "Z": 6.9741845593500695, "A": 914.9989208175103, "P": 2.807964802719822, "Y": 2.6249650185563196, "chi": 269.00576930496396, "X": 96.11426855877836, "z": -3638.027852271909, "H": 4618.976310294485, "S": 1016.1181266888569, "G1": 262.4110364783618, "f": 0.7499678195533491, "tail": 0.0}, "final": {"t": 2.3, "Ib": 192.57770923665865, "aug": 736.3084475870254, "U": 0.9959679788763801, "Z": 8.75719534544868, "A": 2115.57786418656, "P": 3.7479940783198864, "Y": 3.3248785054825745, "chi": 215.90419729122667, "X": 113.14764218468312, "z": -5840.553936455312, "H": 6401.194465976541, "S": 1386.9328093623333, "G1": 209.52936251299064, "f": 0.7558307400040236, "tail": 2.250385608257096e-06}, "min_chi": 215.90419729122647, "max_chi": 269.00576930496396, "max_tail": 2.250385608257096e-06, "energy_res": -5.826752491958076e-11, "positive_aug_steps": 5, "elapsed": 213.74013805389404}
```
