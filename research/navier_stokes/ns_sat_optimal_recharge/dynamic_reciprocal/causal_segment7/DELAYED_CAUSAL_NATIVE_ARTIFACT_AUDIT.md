# Delayed causal feedback: native-artifact signed audit

Audit run [51838625988](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51838625988), 4/4 jobs succeeded. Reads trace.jsonl retained in immutable native artifacts; no new trajectory and no state reset. Covers 34 available archived lanes (including cross-campaign duplicates and controls, NOT 34 independent initial conditions), 465 nonmissing direct PDE Hprime samples. All 465 were positive (minimum 5.3711405608887 on the expansion trajectory at .67325). No sampled global Hprime or H crossing; this is not a continuous sign certificate. The Hprime sample density varies because prior scripts computed full jets sparsely. The finite signed brackets and raw values are retained in JSON.

## Delays and signed integral ledger
For each maximal contiguous sampled block Xi=a-Q<0 and Scrit'>0 (positive duration only), report trapezoidal action over sampled endpoints, no interpolation across unknown crossing brackets. Right-censored means physical end not reached and stopping from numerical capacity. The signed split uses Lambda Xi, matched longitudinal viscous Lambda(-v), and residual Scrit' - Lambda Xi - Lambda(-v). The last residual is the joint additional critical weight/radial term; it is not itself physical dissipation. The ordinary split Scrit'=3bScrit+angular+pressure+viscosity is an equivalent ledger; do NOT add both ledgers. Numerical integration defects remain separate from endpoint differences. No new upper bound on R_rem is asserted. 3/4 D3 untouched.

| Lane | observed interval | ΔS | ∫Lambda Xi | ∫weight+radial joint | right censored |
|--|--|--:|--:|--:|--|
| axial-covariance-seed0-half-N32 | 0.180000–0.200000 | 0.605395 | -0.553532 | 1.159226 | false |
| axial-covariance-seed0-primary-N32 | 0.180000–0.200000 | 0.605395 | -0.553531 | 1.159226 | false |
| axial-covariance-seed0-spatial-N48 | 0.180000–0.200000 | 0.605357 | -0.553529 | 1.159190 | false |
| axial-covariance-seed1-half-N32 | 0.260000–0.273250 | 6.096125 | -0.805472 | 6.903503 | true |
| axial-covariance-seed1-primary-N32 | 0.260000–0.273250 | 6.096126 | -0.805471 | 6.903503 | true |
| axial-covariance-seed1-spatial-N48 | 0.260000–0.271000 | 5.077514 | -0.622472 | 5.701881 | true |
| axial-covariance-seed2-half-N32 | 0.250000–0.276250 | 22.351535 | -3.647185 | 26.008946 | true |
| axial-covariance-seed2-primary-N32 | 0.250000–0.276250 | 22.351535 | -3.647184 | 26.008945 | true |
| axial-covariance-seed2-spatial-N48 | 0.250000–0.273500 | 20.170609 | -2.952740 | 23.132020 | true |
| axial-covariance-seed3-primary-N32 | 0.330000–0.376625 | 44.882765 | -1.696538 | 46.587902 | true |
| axial-coupled-seed3-half-N32 | 0.220000–0.275875 | 125.675819 | -38.916376 | 164.737890 | true |
| axial-coupled-seed3-primary-N32 | 0.220000–0.275875 | 125.675835 | -38.916400 | 164.737918 | true |
| axial-coupled-seed3-spatial-N48 | 0.220000–0.273250 | 120.071214 | -35.601677 | 155.808153 | true |

Expansion witness, all three controls over .67325–.72625: radial weight rho^-3 decreases to .864959 of start; signed radial action -.507654, pressure -.0374713, viscosity -.00002011, angular +.644971. Hence positive Scrit increment +.0998206 is supported by angular redistribution rather than radial compression, despite negative radial and pressure terms; trapezoid .0998255, not a certified quadrature. Terminal H'=+6.089953, Scrit'=+.432476, no crossing yet. Preserve frozen forecast [.752,.758].
