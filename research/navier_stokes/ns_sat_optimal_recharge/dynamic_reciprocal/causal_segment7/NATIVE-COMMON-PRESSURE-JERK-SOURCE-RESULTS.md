# Actual common material pressure jerk source decomposition, both pinned snapshots
[Run 51856273024](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51856273024) 2/2 success on original N192 native .5615/.600 K41/K63. Full 3K generated cubic output on grids250/384, pressure gauge zero constant. Compare to independent prior full order3 endpoint ap1; max absolute vector errors 1.074e−11 and 8.064e−11, common axial errors 9.317e−13 and 4.679e−11. This is floating point actual polynomial reconstruction, not trajectory certificate.

| common x material pressure jerk contribution | t=.5615 | t=.600 |
|--|--:|--:|
| Eulerian_transport | -22.917949237 | -23.428681605 |
| deformation_cubic | 18.893003628 | 18.099928926 |
| rotation_cubic | -10.337909905 | -10.287975908 |
| pressure_Hessian_tracefree | -11.646620763 | -11.183499006 |
| viscous_Poisson_source | -0.027320494452 | -0.027387516734 |
| rotation_trace_roundoff | -1.1175261637e-15 | 2.4207993037e-15 |
| pressure_trace_roundoff | 2.2811564327e-15 | 3.3536342982e-15 |
| material Hessian transport | 23.511055345 | 23.889086227 |
| combined transport commutator (replace two transport terms, not additional) | 0.59310610787 | 0.46040462200 |
| total common | -2.5257414268 | -2.9385288822 |
| total relative | 2.9009962929 | 2.6244558881 |

| weighted common jerk q²W_m | .5615 | .600 |
|--|--:|--:|
| deformation_cubic | 164.33979564 | 152.89542338 |
| rotation_cubic | -89.923764085 | -86.905558501 |
| pressure_Hessian_tracefree | -101.30751647 | -94.470305511 |
| viscous_Poisson_source | -0.23764588011 | -0.23135040936 |
| transport_commutator | 5.1591021988 | 3.8891732611 |
| total | -21.970028593 | -24.822617779 |

Full source means sum 3.43e−16 and −1.79e−16; outside structural mode roundoff ≤5.32e−16. Exact isotropic pressure Hessian contraction vanishes by tr S=0; observed numerical trace correction common 2.28e−15 and 3.35e−15. Rotation trace correction likewise roundoff, not a physical mechanism. Full transport Eulerian and material pieces are large and opposite; combined commutator remains small positive, no absolute overcount. Common jerk more negative chiefly because positive deformation contribution decreases (18.893→18.100) and positive transport commutator decreases (.593→.460); negative Hessian and rotation both actually weaken. Negative sum retained, no universal sign or required future brake. 

Existing true raw common pressure feed q²W_m c′_p +14.268666333→+12.964771354; relative W′ feed −.011272945→−.012449969; relative q′ production −11.176096158→−14.269914443. Thus raw pressure +3.081297230→−1.317593058. Weighted material common jerk −21.970028593→−24.822617779. No attribution to near/far pressure source radius: this audit is full Poisson, no radial source split performed. No new integration, no ¾D₃ spent.
