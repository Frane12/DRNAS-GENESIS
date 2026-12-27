# N128 GEOMETRIC TRANSITION CONTROL — verified numerical evidence (2026-12-23)

Source commit `da92f3dc1f1e0c6f8bb1670fac8216803f1e4976`, [run 51341060404](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51341060404). Both jobs succeeded by stopping at the first saved ineligible spectral sample, not by reaching T=1.6. Identical m=1 curl packet, E0=0.5, nu=0.00265, N128 (K=42, padded 170), strict dealiased adaptive RK4, factors 1 and 0.5. Both ZIP downloads independently SHA256-verified and every entry of SHA256SUMS verified (12 payload files per archive).
- Primary artifact 17666999591: `1a96e630ebf0fd0715ab03c652475edd48fd03d2119be050079d4056b857e96b`.
- Half artifact 17669168249: `81cc1911f10f69c86bf52226765f38e2af927be03c3c7537b33772cf28c839e3`.
- N96 comparison: pinned archived global/signed CSV at commit `0fe19771bd78d916ea1deb054f36a4b1476ce8d6`.

## Resolution gate

Last accepted t=1.36; primary (half) tail_D=4.3897673% (4.3897673%), tail_Z=0.0543648% (0.0543648%). First rejected t=1.44: tail_D=5.7201954% (5.7201954%), tail_Z=0.0795920% (0.0795920%). 1182 and 2355 full steps; no nonpositive H or downcross brackets in eligible samples. No extension into underresolved regime. At t=1.36 primary Z=2.0330072614, P=0.9255795881, D=0.2034419806 (viscosity included), H=0.7221376075, P/D=4.5495997701. N96 and N128 common eligible samples reach 1.12; at that time tail_D falls from 4.9054194% to 1.1392857%. Gate is a diagnostic, not validated continuum error bound.

## Physical/normalization separation

W=integral |B|^3, B=S omega, K_B=c0 M^(-3/2) W^(1/3).
From 0 to 1.36, Z rises 28.15295%, W rises 24.6967%, K_B falls 25.8077%. Exact endpoint log identity: +0.0735714752 (raw W^(1/3)) -0.3720814276 (record multiplier) = -0.2985099524 (K_B).
At 1.36 full signed physical rate 0.3590565827 = pressure 0.4970158339 + mixed C (-0.0113988921) + magnitude heat (-0.1026240826) + direction heat (-0.0239362765). Magnitude heat = 2 longitudinal_heat, direction heat = vector_heat - longitudinal_heat. These are components of existing heat, not extra reserves. Magnitude and direction heat magnitudes are 6.9676 and 2.0511 times initial. Record normalizer -0.7431790306; full rate negative due to record normalization, not net physical decay. Eulerian physical rate 0.3590548027, projected physical rate 0.3589042970, projection defect -0.0001505057, quadrature defect 0.0000017800. Finite sampled rates are not interval enclosures.
Physical rate positive at observed t>=0.64 through 1.36, negative at 0 and 0.32. No claim of continuously certified signs. This full B budget does not isolate recent HH. Do not equate time agreement with proof of all-space regularity.
## Comparisons

Sampled trapezoid Jplus through 1.36: primary 0.031358896300760004, half 0.031358896298490535 (difference 2.26947e-12). This is a sampled approximation, not rigorous time-integral enclosure. Both tested temporal and earlier common spatial data support the diagnostic separation, not a closed cumulative HH bound. Neither resolved late entry nor arbitrary recurrence is established.

## Recalculated machine-readable comparisons

```json
{
  "global_dt2": {
    "common_t": [
      0.0,
      0.08,
      0.16,
      0.24,
      0.32,
      0.4,
      0.48,
      0.56,
      0.64,
      0.72,
      0.8,
      0.88,
      0.96,
      1.04,
      1.12,
      1.2,
      1.28,
      1.36
    ],
    "errors": {
      "Z": {
        "max_abs": 3.114486446520459e-11,
        "max_rel": 1.5319603159667845e-11
      },
      "P": {
        "max_abs": 7.666489665325571e-11,
        "max_rel": 8.282907016877652e-11
      },
      "D": {
        "max_abs": 1.257816351074581e-10,
        "max_rel": 6.182678458937118e-10
      },
      "H": {
        "max_abs": 5.299444216788629e-11,
        "max_rel": 1.1180168187749604e-10
      },
      "R": {
        "max_abs": 3.4316034458470313e-09,
        "max_rel": 5.354387075376661e-10
      },
      "tail_D": {
        "max_abs": 2.3269039993445428e-10,
        "max_rel": 2.3180955602350346e-06
      },
      "tail_Z": {
        "max_abs": 2.519606810517938e-12,
        "max_rel": 1.53424655928161e-06
      }
    },
    "last_primary": {
      "Z": 2.0330072613891303,
      "P": 0.9255795881450752,
      "D": 0.20344198059603052,
      "H": 0.7221376075490447,
      "R": 4.549599770083711,
      "tail_D": 0.04389767334901472,
      "tail_Z": 0.0005436483451438707
    },
    "last_other": {
      "Z": 2.0330072613579855,
      "P": 0.9255795880684103,
      "D": 0.2034419804702489,
      "H": 0.7221376075981615,
      "R": 4.549599772519743,
      "tail_D": 0.04389767316095928,
      "tail_Z": 0.0005436483426242639
    }
  },
  "global_N96": {
    "common_t": [
      0.0,
      0.16,
      0.32,
      0.48,
      0.64,
      0.8,
      0.96,
      1.12
    ],
    "errors": {
      "Z": {
        "max_abs": 2.8865563803659455e-06,
        "max_rel": 1.5335937470341046e-06
      },
      "P": {
        "max_abs": 0.00019899462965267123,
        "max_rel": 0.0003006711287888344
      },
      "D": {
        "max_abs": 0.00017453007284384814,
        "max_rel": 0.0014494628115597468
      },
      "H": {
        "max_abs": 2.446455680882309e-05,
        "max_rel": 4.518552306183223e-05
      },
      "R": {
        "max_abs": 0.00632350211800059,
        "max_rel": 0.0011504592306420122
      },
      "tail_D": {
        "max_abs": 0.037661336852486474,
        "max_rel": 2563.9108410490085
      },
      "tail_Z": {
        "max_abs": 0.0006015997721615105,
        "max_rel": 181.83429587826996
      }
    },
    "last_primary": {
      "Z": 1.8822171034202535,
      "P": 0.6618348441177669,
      "D": 0.12041017641290068,
      "H": 0.5414246677048663,
      "R": 5.496502570083921,
      "tail_D": 0.011392857051035946,
      "tail_Z": 9.536353785949651e-05
    },
    "last_other": {
      "Z": 1.8822142168638731,
      "P": 0.6616358494881143,
      "D": 0.12023564634005683,
      "H": 0.5414002031480575,
      "R": 5.5028260722019215,
      "tail_D": 0.04905419390352242,
      "tail_Z": 0.000696963310021007
    }
  },
  "primary_sampled_Jplus": 0.031358896300760004,
  "half_sampled_Jplus": 0.031358896298490535,
  "signed_dt2": {
    "common_t": [
      0.0,
      0.32,
      0.64,
      0.8,
      0.96,
      1.04,
      1.12,
      1.2,
      1.28,
      1.36
    ],
    "errors": {
      "W": {
        "max_abs": 1.0757759127955069e-09,
        "max_rel": 1.6275456033707188e-11
      },
      "Bstock": {
        "max_abs": 2.4485524718897977e-11,
        "max_rel": 1.7554491755155213e-11
      },
      "physical": {
        "max_abs": 5.943573411215652e-11,
        "max_rel": 1.6553305796895797e-10
      },
      "mag": {
        "max_abs": 4.0952560786955416e-11,
        "max_rel": 3.990540987281057e-10
      },
      "dir": {
        "max_abs": 9.194763006536988e-12,
        "max_rel": 3.8413505914598213e-10
      },
      "pressure": {
        "max_abs": 1.4200501885497374e-11,
        "max_rel": 1.9921626650519287e-10
      },
      "mixed_C": {
        "max_abs": 3.297287790027248e-12,
        "max_rel": 2.892638836809469e-10
      },
      "record_normalizer": {
        "max_abs": 7.497924503496733e-11,
        "max_rel": 1.2031810071608012e-10
      },
      "signed_projection_defect": {
        "max_abs": 7.183355811763749e-12,
        "max_rel": 0.004899754622503241
      },
      "quadrature_defect": {
        "max_abs": 1.1034240690344652e-13,
        "max_rel": 1.0689261408558972e-07
      }
    },
    "last_primary": {
      "W": 66.09805037521083,
      "Bstock": 1.3948296003333354,
      "physical": 0.3590565826633999,
      "mag": -0.10262408259301785,
      "dir": -0.023936276545491568,
      "pressure": 0.4970158338725976,
      "mixed_C": -0.011398892070688298,
      "record_normalizer": -0.7431790306309999,
      "signed_projection_defect": -0.00015050566295846823,
      "quadrature_defect": 1.7799729280901806e-06
    },
    "last_other": {
      "W": 66.09805037413506,
      "Bstock": 1.3948296003578209,
      "physical": 0.35905658272283564,
      "mag": -0.10262408255206529,
      "dir": -0.023936276536296805,
      "pressure": 0.49701583388518333,
      "mixed_C": -0.011398892073985586,
      "record_normalizer": -0.7431790307059791,
      "signed_projection_defect": -0.00015050566951324234,
      "quadrature_defect": 1.7799730384325875e-06
    }
  },
  "signed_N96": {
    "common_t": [
      0.0,
      0.8,
      1.12
    ],
    "errors": {
      "W": {
        "max_abs": 0.0023728473306050546,
        "max_rel": 4.236474303891965e-05
      },
      "Bstock": {
        "max_abs": 2.4331646583997113e-05,
        "max_rel": 1.642180911370905e-05
      },
      "physical": {
        "max_abs": 0.0002519268811965736,
        "max_rel": 0.0008516143230077954
      },
      "mag": {
        "max_abs": 0.0002462195184083152,
        "max_rel": 0.004204968919691199
      },
      "dir": {
        "max_abs": 0.00014538938007848182,
        "max_rel": 0.008366637553090823
      },
      "pressure": {
        "max_abs": 0.00035434196236600046,
        "max_rel": 0.0009252718338264019
      },
      "mixed_C": {
        "max_abs": 1.58494283960392e-06,
        "max_rel": 0.00014144438798847496
      },
      "record_normalizer": {
        "max_abs": 1.740893249901898e-05,
        "max_rel": 2.7230903992966745e-05
      },
      "signed_projection_defect": {
        "max_abs": 0.00012056348065767103,
        "max_rel": 40.59857929681944
      },
      "quadrature_defect": {
        "max_abs": 1.0016163123361393e-06,
        "max_rel": 12.308225131545502
      }
    },
    "last_primary": {
      "W": 56.00995451394965,
      "Bstock": 1.4816666309733724,
      "physical": 0.29582273852182206,
      "mag": -0.058554420522660335,
      "dir": -0.01737727721033783,
      "pressure": 0.38295984964833757,
      "mixed_C": -0.011205413393517336,
      "record_normalizer": -0.6393079166051703,
      "signed_projection_defect": 6.940623831303928e-05,
      "quadrature_defect": -4.249097425305122e-07
    },
    "last_other": {
      "W": 56.012327361280256,
      "Bstock": 1.4816909626199564,
      "physical": 0.2955708116406255,
      "mag": -0.05830820100425202,
      "dir": -0.017522666590416312,
      "pressure": 0.38260550768597157,
      "mixed_C": -0.011203828450677732,
      "record_normalizer": -0.6392905076726713,
      "signed_projection_defect": 0.00018996971897071032,
      "quadrature_defect": 5.767065698056271e-07
    }
  }
}
```

