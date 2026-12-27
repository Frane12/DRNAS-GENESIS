# Independent exact real-part-density strip analytic quadrature gate

Run52188924716 success, source0931c7d...; same frozen chi_threshold_00, no new mesh arithmetic or evolution. Real Fourier density conjugacy yields Re rho(x+iy e_j)−rho(x)=sum rhohat(k)e^(ikx)(cosh(k_j y)−1), so exact rational cosh bound retains Re r≥ε/2 and principal logarithm. Verified strip widths .04074859619140625,.036956787109375,.112274169921875; corresponding actual rational worst real-part variation ≤.0312495<ε/2=.03125. Previous weaker strip widths .00097656,.00048828,.001953125. Exact per-axis periodic quadrature tail with product error propagation on three nonzero Euler leaves, tolerance ABS/32=3.125e−12. Sufficient N=1080; predecessor1079 directional radius3.132371888e−12 exceeds tolerance, N1080 directional3.018548631e−12 passes; centered Qsp4.38026e−14, QKsp1.65571e−13. This independent sufficient N is close but slightly worse than CORE polynomial N1041; no false improvement claim. At N74 independent improved analytic radii still huge (Qsp center1108.44,QKsp center4207.65,directional75275.87), so all actual previous arithmetic grids remain NOT CERTIFIED. This is purely analytic gate; actual arithmetic at N1080 not executed (over1.26 billion points). No threshold relaxation or continuum certificate from shifted convergence.

```json
{
  "artifacts": [
    {
      "id": 18008130350,
      "name": "NEMESIS-realpart-density-strip-gate",
      "digest": "sha256:ebab77bb5d4a79bb8ac5f290afa3eda95fac7149002d3c78d762cf88c2b31c83"
    }
  ],
  "report": {
    "scope": "Independent exact sufficient analytic quadrature gate for three active Euler signed leaves only, via real-part even cosh density envelope. This does not certify arithmetic of actual N-grid; original CORE absolute/32 analytic reserve retained. No numerical field evolution.",
    "field_sha": "880e0bf3182a671b1d7e12633f91d5321dfafc465cca5416d737d25f4177fd20",
    "axis": [
      {
        "eta": "5341/131072",
        "eta_float": 0.04074859619140625,
        "margin": "20888650559906941/668684796315485400",
        "margin_float": 0.031238411094442888
      },
      {
        "eta": "1211/32768",
        "eta_float": 0.036956787109375,
        "margin": "195302877356333818253198349144699695374690244261/6250590800774911728689566929130825932953175460200",
        "margin_float": 0.03124550679787282
      },
      {
        "eta": "3679/32768",
        "eta_float": 0.112274169921875,
        "margin": "9383430849383721/300274609969461050",
        "margin_float": 0.03124949808556257
      }
    ],
    "rhomax_exact": "5",
    "Bmax": "8",
    "Vmax": "2047239702162/8251953125",
    "tolerance": "1/320000000000",
    "N_sufficient": 1080,
    "at_predecessor": {
      "Qsp_center": 4.5454378867701354e-14,
      "QKsp_center": 1.7181429822203382e-13,
      "directional": 3.1323718883467944e-12
    },
    "at_N": {
      "Qsp_center": 4.380257662859372e-14,
      "QKsp_center": 1.6557050030915863e-13,
      "directional": 3.0185486312756173e-12
    },
    "at_74": {
      "Qsp_center": 1108.4419287651358,
      "QKsp_center": 4207.652339249692,
      "directional": 75275.86770417706
    },
    "at_CORE1041": {
      "Qsp_center": 1.8558446235424423e-13,
      "QKsp_center": 7.015139291493832e-13,
      "directional": 1.2787959699964748e-11
    }
  }
}
```
