# Local time-step halving control — N192, 2.60–2.66

**Completed floating-point local control, not a validated error bound.** Both runs start from the exact same numerical N192 t=2.60 Fourier checkpoint with the same prior history. The primary dt=0.006 run is documented in `N192_CONT_278.md`, and the independent locally halved dt=0.003 run uses the identical archived script:

```sh
python ns_second_continue_long.py 192 .003 2.66 20261693 /tmp/ns_second_cont_192_0.006_2.6.npz
```

| Diagnostic at 2.66 | dt=0.006 | dt=0.003 |
|---|---:|---:|
| aug | 909.954853762 | 909.972527301 |
| Ib | 139.312496249 | 139.31165735 |
| S | 1613.84442852 | 1613.86294096 |
| chi | 162.082313976 | 162.081470004 |
| X | 122.528945134 | 122.529677509 |
| z | -9398.19249898 | -9398.31678795 |
| U | 0.99451871916 | 0.994518720534 |
| Z | 11.4875960346 | 11.4876056162 |
| P | 5.23464875911 | 5.23464695938 |
| A | 4666.1872764 | 4666.25441871 |
| Y | 4.30141130383 | 4.30139607564 |
| tail | 6.37602977437e-06 | 6.37625284778e-06 |

The accumulated ledger at the shared starting state is 899.502429788154. The coarse and fine local increments are +10.452423973836 and +10.470097512711, respectively. Absolute terminal ledger difference 0.0176735388754; relative to the fine terminal ledger 1.94220576e-05 (0.00194221%); relative to the fine **local increment** 0.00168800136 (0.1688%). Both signs of local regeneration agree. Actual enstrophy production Y remains positive on both endpoints. Fine run energy quadrature residual 9.3151462238e-11. This is a fixed-grid local time control; it does not validate the full trajectory from t=0, spatial convergence, or the interval 2.66–2.78. Binary checkpoints are not uploaded. No global regularity/singularity claim.

## Raw console records

```text
CONTINUATION_START {"N": 192, "N0": 192, "t": 2.6, "prior_Ib": 146.93200136084488, "prior_aug": 899.5024297881542, "U": 0.9947883189381304, "Z": 10.982604508482419, "A": 4154.14379751628, "P": 4.948292072159461, "Y": 4.117463312656205, "chi": 169.7929798930541, "X": 121.79615613918487, "z": -8705.901112558748, "H": 7417.15182514035, "S": 1595.7724994392759, "G1": 163.65839996341754, "f": 0.7453994007297677, "tail": 5.669314461453348e-06}
{"t": 2.66, "chi": 162.081470004224, "Ib": 139.31165734981542, "aug": 909.9725273008654, "S": 1613.8629409630164, "z": -9398.316787945592, "tail": 6.376252847784289e-06}
SUMMARY {"N": 192, "dt": 0.003, "T": 2.66, "seed": 20261693, "initial": {"U": 0.9947883189381304, "Z": 10.982604508482419, "A": 4154.14379751628, "P": 4.948292072159461, "Y": 4.117463312656205, "chi": 169.7929798930541, "X": 121.79615613918487, "z": -8705.901112558748, "H": 7417.15182514035, "S": 1595.7724994392759, "G1": 163.65839996341754, "f": 0.7453994007297677, "tail": 5.669314461453348e-06}, "final": {"t": 2.66, "Ib": 139.31165734981542, "aug": 909.9725273008654, "U": 0.9945187205338574, "Z": 11.487605616170253, "A": 4666.254418709347, "P": 5.2346469593799085, "Y": 4.301396075638039, "chi": 162.081470004224, "X": 122.5296775092224, "z": -9398.316787945592, "H": 7506.76093525702, "S": 1613.8629409630164, "G1": 155.99337089414342, "f": 0.7442556329108287, "tail": 6.376252847784289e-06}, "min_chi": 162.08147000422392, "max_chi": 169.7929798930541, "max_tail": 6.376252847784289e-06, "energy_res": 9.31514622382057e-11, "positive_aug_steps": 1, "elapsed": 70.66266703605652}
```
