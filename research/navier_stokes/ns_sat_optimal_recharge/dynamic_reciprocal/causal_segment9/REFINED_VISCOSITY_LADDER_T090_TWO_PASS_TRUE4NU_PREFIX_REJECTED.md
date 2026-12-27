# Refined ν ladder .90 accepted two exact parameters and separate true4ν prefix mismatch
Run52168858594 all9 native success. ν0 and ν0/4 strict matched+frozen full Euler field verdict pass, old exact same-param .60 prefixes checked. At .90 N96 true ν0 separation1.1294273467817363e−5, first jet error3.87698575176e−10, second1.34597994674e−14; ν0/4 separation2.823630665256355e−6, first2.42320328306e−11, second7.87963164837e−15. No 0.1% or 1% threshold event (right-censored .90), raw P′ and K′ positive, no universal reversal. Frozen fields not refit. True4ν actual native three lanes all same new ν=6.264893319202176e−6, exact4×ν0, but old .60 prior rounded YAML ν=6.26489331920218e−6 is distinct parameter. Original matched old-prefix exact equality rejected. No reclassification of old .60 as same fluid; separate own t0 true4ν strict gate and same frozen Euler model pending. No new evolution/rerun or global theorem.

```json
{
  "artifacts": [
    {
      "id": 18008256609,
      "name": "refined-positive-viscosity-t090-matched-nu0",
      "digest": "sha256:a9166b29a7aa890c82e4d5023d97bc5de7d9c4195ccd1b2a329f3087d0c33b77"
    },
    {
      "id": 18008047354,
      "name": "refined-positive-viscosity-t090-matched-quarter",
      "digest": "sha256:72145e1128c921a3a6f216df5bc0f3a68152a951b90f3967a1daf35ce5b19da9"
    },
    {
      "id": 18007518112,
      "name": "refined-positive-viscosity-t090-quadruple-N96-spatial",
      "digest": "sha256:dba1ce2ebc6f6cac7fc50bd853bb6a5b615224c2ef72570dfaeebd4e61b937ac"
    },
    {
      "id": 18006473616,
      "name": "refined-positive-viscosity-t090-quadruple-N80-half",
      "digest": "sha256:fe6c70ab9ee894f898eb0c34737602925214d371b6be1469bec023adba5e352a"
    },
    {
      "id": 18004918700,
      "name": "refined-positive-viscosity-t090-quadruple-N80-primary",
      "digest": "sha256:de530e6e77f5bbe1eb08560d681e9bbbc8fd79a95c3b7bc9f88bc66358d5892b"
    },
    {
      "id": 18004293958,
      "name": "refined-positive-viscosity-t090-nu0-N96-spatial",
      "digest": "sha256:bd15a11ddfe8538af8135a8a10f72da8289853c2961fa7d5f1ce324a5baf7eb2"
    },
    {
      "id": 18002846369,
      "name": "refined-positive-viscosity-t090-nu0-N80-primary",
      "digest": "sha256:dff611c349299e5bbef568b6f4e68c860ab6401932fd1f0c2d5aab41d74775e9"
    },
    {
      "id": 18002559052,
      "name": "refined-positive-viscosity-t090-nu0-N80-half",
      "digest": "sha256:c4a4178daf72659415360397adf9f6f831b8310462d9f1d5a0093f4bd103da21"
    },
    {
      "id": 18002009095,
      "name": "refined-positive-viscosity-t090-quarter-N96-spatial",
      "digest": "sha256:e736248d0d411a9749c4710fd2bfc34aab7ab174043f424fc2b9eddf4cdcbe2c"
    },
    {
      "id": 18001542180,
      "name": "refined-positive-viscosity-t090-quarter-N80-half",
      "digest": "sha256:1e4f148f1e1e035a562280b5dba90886a04be467eb9efe551f76a161796c7848"
    },
    {
      "id": 18000221660,
      "name": "refined-positive-viscosity-t090-quarter-N80-primary",
      "digest": "sha256:538c6a5f6a7c4bc413d2693d4ec6034cc1a20b2617b211ecf02293813f7db58c"
    }
  ],
  "nu0": {
    "matched": {
      "scope": "Independent finite periodic numerical high-resolution histories from same frozen original datum, not reset of earlier lanes; old N64 .60 prefix verified. Same RK tangent jets at ν=0 only, relative numerical H2 gates for v,a,b. No continuum regularity or exact reversal-time claim.",
      "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
      "nu": 0.000001566223329800544,
      "jets": false,
      "controls": {
        "N80-half": {
          "uh": {
            "max": 1.6030934098700113e-12,
            "last": 1.6030934098700113e-12
          }
        },
        "N96-spatial": {
          "uh": {
            "max": 1.1281636210716607e-12,
            "last": 1.1281636210716607e-12
          }
        }
      },
      "old_N64_prefix": {
        "times": [
          0,
          0.05,
          0.1,
          0.15,
          0.2,
          0.25,
          0.3,
          0.35,
          0.4,
          0.45,
          0.5,
          0.55,
          0.6
        ],
        "relative": [
          0,
          9.422593755812076e-16,
          1.7927453884684256e-15,
          2.4978509169528555e-15,
          2.9987648680624753e-15,
          3.682286795499272e-15,
          7.463965690130835e-15,
          2.0314779976001815e-14,
          4.8956258366843e-14,
          1.022844776599583e-13,
          2.1671420607017493e-13,
          5.889801352645912e-13,
          1.929198523260085e-12
        ],
        "max": 1.929198523260085e-12
      },
      "gate": {
        "temporal": true,
        "spatial": true,
        "old_N64_prefix": true
      },
      "lanes": {
        "N80-primary": {
          "summary": {
            "K": 26,
            "N": 80,
            "T": 0.9,
            "T0": 0,
            "dt": 0.001,
            "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
            "gates": {
              "U_relative_max": 0.0000030566276434629125,
              "energy_balance_residual": 1.1995480402778318e-13,
              "max_H2_edge": 4.436474042475769e-23,
              "max_cfl": 0.018300618793224848,
              "periodic_small_Z_gate_sampled": null
            },
            "integrals": {
              "A": {
                "initial": 1.208745546890901,
                "last": 1.9613738600349597,
                "maximum": 1.9613738600349597,
                "minimum": 1.208745546890901,
                "negative": 0,
                "positive": 1.3017520569089758,
                "signed": 1.3017520569089758
              },
              "A_prime": {
                "initial": 0.002691574495155172,
                "last": 1.9136909817473704,
                "maximum": 1.9136909817473704,
                "minimum": 0.002691574495155172,
                "negative": 0,
                "positive": 0.7529670280361423,
                "signed": 0.7529670280361423
              },
              "B": {
                "initial": 2.969528938393466,
                "last": 2.995848337792968,
                "maximum": 2.995848337792968,
                "minimum": 2.9674898534750236,
                "negative": 0,
                "positive": 2.6778334654702696,
                "signed": 2.6778334654702696
              },
              "B_endpoint_error": 0.000009555796931064175,
              "B_prod": {
                "initial": 1.0281022430196007,
                "last": 1.2388731879110757,
                "maximum": 1.2388731879110757,
                "minimum": 1.0281022430196007,
                "negative": 0,
                "positive": 0.9890602869207233,
                "signed": 0.9890602869207233
              },
              "Be": {
                "initial": 2.1369641981183216,
                "last": 2.1616326748786814,
                "maximum": 2.1616326748786814,
                "minimum": 2.1350273183412893,
                "negative": 0,
                "positive": 1.9281747539418328,
                "signed": 1.9281747539418328
              },
              "Beprime": {
                "initial": -0.021328308853964393,
                "last": 0.0698068510060706,
                "maximum": 0.0698068510060706,
                "minimum": -0.021328308853964393,
                "negative": -0.001982752610297585,
                "positive": 0.026642197677053617,
                "signed": 0.02465944506675603
              },
              "Beprime_error": {
                "initial": 1.2732870313669764e-15,
                "last": 1.249000902703301e-16,
                "maximum": 1.7763568394002505e-15,
                "minimum": -1.6896206656014101e-15,
                "negative": -3.378807650333825e-16,
                "positive": 2.8061320628269834e-16,
                "signed": -5.726755875068428e-17
              },
              "Bprime": {
                "initial": -0.02256949448570432,
                "last": 0.07434290528241004,
                "maximum": 0.07434290528241004,
                "minimum": -0.02256949448570432,
                "negative": -0.002090275826415093,
                "positive": 0.028400119428985925,
                "signed": 0.026309843602570833
              },
              "Bprime_error": {
                "initial": 1.8894608100339383e-14,
                "last": 2.0261570199409107e-15,
                "maximum": 2.160684825502912e-14,
                "minimum": -2.042810365310288e-14,
                "negative": -4.168540512772267e-15,
                "positive": 3.7607937597439194e-15,
                "signed": -4.0774675302834803e-16
              },
              "Cp": {
                "initial": -0.010664334835051973,
                "last": 0.03490321123654421,
                "maximum": 0.03490321123654421,
                "minimum": -0.010664334835051973,
                "negative": -0.0009914110527733757,
                "positive": 0.013320928109773134,
                "signed": 0.012329517056999757
              },
              "Cpprime": {
                "initial": 0.058939085044852534,
                "last": 0.037263693541384306,
                "maximum": 0.058939085044852534,
                "minimum": 0.037263693541384306,
                "negative": 0,
                "positive": 0.04556042269339949,
                "signed": 0.04556042269339949
              },
              "Cpprime.mean_drift": {
                "initial": 0.00006785281554694951,
                "last": -0.02620823037436917,
                "maximum": 0.0005105777093366386,
                "minimum": -0.02620823037436917,
                "negative": -0.0078022853732871685,
                "positive": 0.00006404788132743485,
                "signed": -0.007738237491959734
              },
              "Cpprime.positive_covariance": {
                "initial": 0.003953633677443509,
                "last": 0.015031644610925071,
                "maximum": 0.015031644610925071,
                "minimum": 0.002489159296305834,
                "negative": 0,
                "positive": 0.006111314650423892,
                "signed": 0.006111314650423892
              },
              "Cpprime.pressure": {
                "initial": 0.000001420766232245018,
                "last": 0.000001479081076174787,
                "maximum": 0.000001479081076174787,
                "minimum": 0.000001352006736545398,
                "negative": 0,
                "positive": 0.0000012481158701727476,
                "signed": 0.0000012481158701727476
              },
              "Cpprime.q2": {
                "initial": 0.054916015450003415,
                "last": 0.04843885869508281,
                "maximum": 0.054916015450003415,
                "minimum": 0.04843885869508281,
                "negative": 0,
                "positive": 0.04718605235533701,
                "signed": 0.04718605235533701
              },
              "Cpprime.viscous_directional": {
                "initial": 1.6233562629530162e-7,
                "last": -5.84713301922633e-8,
                "maximum": 1.6233562629530162e-7,
                "minimum": -5.84713301922633e-8,
                "negative": -6.761370336532082e-9,
                "positive": 5.1825098438357226e-8,
                "signed": 4.5063728101825144e-8
              },
              "Cpprime_identity_error": {
                "initial": 1.1796119636642288e-16,
                "last": -3.885780586188048e-16,
                "maximum": 1.2975731600306517e-15,
                "minimum": -1.4363510381087963e-15,
                "negative": -2.501471252358556e-16,
                "positive": 2.7599450502790995e-16,
                "signed": 2.584737979205435e-17
              },
              "Db": {
                "initial": 2.78248984993558,
                "last": 3.750958631558802,
                "maximum": 3.750958631558802,
                "minimum": 2.7790295280307693,
                "negative": 0,
                "positive": 2.773701087085489,
                "signed": 2.773701087085489
              },
              "Dbprime": {
                "initial": -0.13705955301213282,
                "last": 2.3648478004765527,
                "maximum": 2.3648478004765527,
                "minimum": -0.13705955301213282,
                "negative": -0.003511917603733812,
                "positive": 0.9720687992750792,
                "signed": 0.9685568816713455
              },
              "I": {
                "initial": 1.2341933079026735,
                "last": 1.7742495853232412,
                "maximum": 1.7742495853232412,
                "minimum": 1.231348273548801,
                "negative": 0,
                "positive": 1.2508777677534322,
                "signed": 1.2508777677534322
              },
              "Iprime": {
                "initial": -0.09155153551075876,
                "last": 1.4840992135221036,
                "maximum": 1.4840992135221036,
                "minimum": -0.09155153551075876,
                "negative": -0.0034115644946111604,
                "positive": 0.5437201457903819,
                "signed": 0.5403085812957708
              },
              "J_e": {
                "initial": -3.5329748683325745e-7,
                "last": 8.707090121279952e-7,
                "maximum": 8.707090121279952e-7,
                "minimum": -3.5329748683325745e-7,
                "negative": -4.044533151877254e-8,
                "positive": 3.176724317924192e-7,
                "signed": 2.772271002736467e-7
              },
              "K": {
                "initial": -0.010653505403594707,
                "last": 0.03491795405196439,
                "maximum": 0.03491795405196439,
                "minimum": -0.010653505403594707,
                "negative": -0.0009895120467668637,
                "positive": 0.013329882204792465,
                "signed": 0.012340370158025601
              },
              "K_endpoint_error": 0.0000071227374939739074,
              "Kprime": {
                "initial": 0.05893875161023689,
                "last": 0.037273234231801664,
                "maximum": 0.05893875161023689,
                "minimum": 0.037273234231801664,
                "negative": 0,
                "positive": 0.045564336718065125,
                "signed": 0.045564336718065125
              },
              "P": {
                "initial": 0.001624423464064568,
                "last": 0.23100923387651426,
                "maximum": 0.23100923387651426,
                "minimum": 0.001624423464064568,
                "negative": 0,
                "positive": 0.1046853333969839,
                "signed": 0.1046853333969839
              },
              "P_negative": {
                "initial": -0.018683007687010082,
                "last": -0.000003179017159807924,
                "maximum": -0.000003179017159807924,
                "minimum": -0.018683007687010082,
                "negative": -0.0011763233250715402,
                "positive": 0,
                "signed": -0.0011763233250715402
              },
              "P_positive": {
                "initial": 0.02030743115107465,
                "last": 0.23101241289367408,
                "maximum": 0.23101241289367408,
                "minimum": 0.02030743115107465,
                "negative": 0,
                "positive": 0.10586165672205544,
                "signed": 0.10586165672205544
              },
              "Pprime": {
                "initial": 0.25487345550183427,
                "last": 0.2548706019849657,
                "maximum": 0.25487345550183427,
                "minimum": 0.2548706019849657,
                "negative": 0,
                "positive": 0.22938481045769377,
                "signed": 0.22938481045769377
              },
              "Qgeom": {
                "initial": 0.00003637764457945762,
                "last": 0.04182565661953505,
                "maximum": 0.04182565661953505,
                "minimum": 0.00003637764457945762,
                "negative": 0,
                "positive": 0.014298544329700555,
                "signed": 0.014298544329700555
              },
              "Qmin": {
                "initial": 0.0000012650806806041375,
                "last": 0.017619543232656156,
                "maximum": 0.017619543232656156,
                "minimum": 0.0000012650806806041375,
                "negative": 0,
                "positive": 0.006177733488960396,
                "signed": 0.006177733488960396
              },
              "RK_viscous": {
                "initial": -9.714837332913532e-8,
                "last": 0.000014842952843902024,
                "maximum": 0.000014842952843902024,
                "minimum": -9.714837332913532e-8,
                "negative": -2.428709333228383e-9,
                "positive": 0.00000626215396974229,
                "signed": 0.000006259725260409062
              },
              "Rg": {
                "initial": 0.0589035755352204,
                "last": 0.050366388118823324,
                "maximum": 0.0589035755352204,
                "minimum": 0.050366388118823324,
                "negative": 0,
                "positive": 0.049428248259781045,
                "signed": 0.049428248259781045
              },
              "Rgeom": {
                "initial": 0.27713498359045385,
                "last": 0.19517268072974545,
                "maximum": 0.27713498359045385,
                "minimum": 0.19517268072974545,
                "negative": 0,
                "positive": 0.22152270711081085,
                "signed": 0.22152270711081085
              },
              "Rgeom_covariance": {
                "initial": 0.0018501169467063764,
                "last": 0.006953838543252359,
                "maximum": 0.006953838543252359,
                "minimum": 0.001165867656550489,
                "negative": 0,
                "positive": 0.002846261495915002,
                "signed": 0.002846261495915002
              },
              "Rgeom_weighted": {
                "initial": 0.27528486664374746,
                "last": 0.1882188421864931,
                "maximum": 0.27528486664374746,
                "minimum": 0.1882188421864931,
                "negative": 0,
                "positive": 0.21867644561489585,
                "signed": 0.21867644561489585
              },
              "U": {
                "initial": 1.0067257154335256,
                "last": 1.0067226382478744,
                "maximum": 1.0067257154335256,
                "minimum": 1.0067226382478744,
                "negative": 0,
                "positive": 0.9060518032885339,
                "signed": 0.9060518032885339
              },
              "Uprime": {
                "initial": -0.0000031989601412831804,
                "last": -0.0000038547898216094726,
                "maximum": -0.0000031989601412831804,
                "minimum": -0.0000038547898216094726,
                "negative": -0.000003077485039702088,
                "positive": 0,
                "signed": -0.000003077485039702088
              },
              "Vp_nu": {
                "initial": 1.331736471968234e-9,
                "last": -5.746198038808228e-7,
                "maximum": 1.331736471968234e-9,
                "minimum": -5.746198038808228e-7,
                "negative": -2.660360260962399e-7,
                "positive": 3.3293411799205856e-11,
                "signed": -2.6600273268444067e-7
              },
              "Vs_over_Z": {
                "initial": 0.2495708458350869,
                "last": 0.17187252029816327,
                "maximum": 0.2495708458350869,
                "minimum": 0.17187252029816327,
                "negative": 0,
                "positive": 0.19844816526396805,
                "signed": 0.19844816526396805
              },
              "Z": {
                "initial": 1.02123371565697,
                "last": 1.2306003072179263,
                "maximum": 1.2306003072179263,
                "minimum": 1.02123371565697,
                "negative": 0,
                "positive": 0.9824540923228511,
                "signed": 0.9824540923228511
              },
              "Zprime": {
                "initial": 0.003245060597178475,
                "last": 0.4620123238540325,
                "maximum": 0.4620123238540325,
                "minimum": 0.003245060597178475,
                "negative": 0,
                "positive": 0.2093665891250855,
                "signed": 0.2093665891250855
              },
              "de": {
                "initial": 0.0000024916241922776206,
                "last": 0.00000336054989776786,
                "maximum": 0.00000336054989776786,
                "minimum": 0.000002489116441186189,
                "negative": 0,
                "positive": 0.0000024840941907120387,
                "signed": 0.0000024840941907120387
              },
              "geom_direct": {
                "initial": 0.2770998577187767,
                "last": 0.15335499328714003,
                "maximum": 0.2770998577187767,
                "minimum": 0.15335499328714003,
                "negative": 0,
                "positive": 0.20722809581930077,
                "signed": 0.20722809581930077
              },
              "geom_identity_error": {
                "initial": 5.551115123125783e-17,
                "last": -2.220446049250313e-16,
                "maximum": 6.661338147750939e-16,
                "minimum": -7.216449660063518e-16,
                "negative": -1.2212453270876725e-16,
                "positive": 1.2906342661267443e-16,
                "signed": 6.938893903907193e-18
              },
              "geom_net": {
                "initial": 0.27709985771877665,
                "last": 0.15335499328714025,
                "maximum": 0.27709985771877665,
                "minimum": 0.15335499328714025,
                "negative": 0,
                "positive": 0.20722809581930077,
                "signed": 0.20722809581930077
              },
              "geom_viscous": {
                "initial": -1.1229931439539542e-7,
                "last": 0.000006589714182963414,
                "maximum": 0.000006589714182963414,
                "minimum": -1.1229931439539542e-7,
                "negative": -2.8074828598848856e-9,
                "positive": 0.000002747000206765441,
                "signed": 0.000002744192723905556
              },
              "native_omitted_N_H2_relative": {
                "initial": 5.647052578707902e-13,
                "last": 1.5884154869101168e-11,
                "maximum": 1.5884154869101168e-11,
                "minimum": 5.647052578707902e-13,
                "negative": 0,
                "positive": 1.5372696298919806e-12,
                "signed": 1.5372696298919806e-12
              },
              "p": {
                "initial": 0.00159064809471117,
                "last": 0.18772076727233009,
                "maximum": 0.18772076727233009,
                "minimum": 0.00159064809471117,
                "negative": 0,
                "positive": 0.09322366750436088,
                "signed": 0.09322366750436088
              },
              "p0": {
                "initial": 6.992196031058438e-7,
                "last": 6.952201864492427e-7,
                "maximum": 6.992196031058438e-7,
                "minimum": 6.612831258621653e-7,
                "negative": 0,
                "positive": 6.06305896966829e-7,
                "signed": 6.06305896966829e-7
              },
              "p_plus_x": {
                "initial": -0.0033946976649302523,
                "last": 0.2038742768198873,
                "maximum": 0.2038742768198873,
                "minimum": -0.0033946976649302523,
                "negative": -0.00008486744162325631,
                "positive": 0.09905004081816612,
                "signed": 0.09896517337654287
              },
              "pb": {
                "initial": 0.0000034971190779598145,
                "last": 0.0000035618553161488684,
                "maximum": 0.0000035618553161488684,
                "minimum": 0.0000033161800806225348,
                "negative": 0,
                "positive": 0.0000030521371088157553,
                "signed": 0.0000030521371088157553
              },
              "physical_viscous_stock": {
                "initial": 0.00001082943145726538,
                "last": 0.00001474281542018086,
                "maximum": 0.00001474281542018086,
                "minimum": 0.000010825495216875764,
                "negative": 0,
                "positive": 0.000010853101025844207,
                "signed": 0.000010853101025844207
              },
              "physical_viscous_stock_prime": {
                "initial": -3.334346156373972e-7,
                "last": 0.000009540690417358277,
                "maximum": 0.000009540690417358277,
                "minimum": -3.334346156373972e-7,
                "negative": -8.33586539093493e-9,
                "positive": 0.000003922360531035367,
                "signed": 0.000003914024665644432
              },
              "pprime": {
                "initial": 0.2495690162250654,
                "last": 0.13663355443323355,
                "maximum": 0.2495690162250654,
                "minimum": 0.13663355443323355,
                "negative": 0,
                "positive": 0.18609303858921158,
                "signed": 0.18609303858921158
              },
              "pressure_in_negative_stretch": {
                "initial": 7.579053524068435e-7,
                "last": -6.9820803815521295e-9,
                "maximum": 0.0000011998604344489541,
                "minimum": -3.660466490148605e-8,
                "negative": -7.538263612045274e-9,
                "positive": 1.1408260836427156e-7,
                "signed": 1.0654434475222628e-7
              },
              "pressure_in_positive_stretch": {
                "initial": -5.868574930099988e-8,
                "last": 7.022022668307949e-7,
                "maximum": 7.194397046517268e-7,
                "minimum": -5.234686918127166e-7,
                "negative": -2.7640578323160824e-8,
                "positive": 5.274021305377636e-7,
                "signed": 4.997615522146027e-7
              },
              "pressure_jerk.p0_t": {
                "initial": -1.8685273170123533e-7,
                "last": 1.1536035031115747e-7,
                "maximum": 1.1536035031115747e-7,
                "minimum": -1.8685273170123533e-7,
                "negative": -3.811614544934451e-8,
                "positive": 3.403888700586023e-8,
                "signed": -4.077258443484288e-9
              },
              "pressure_jerk.pw_t": {
                "initial": -3.5003589751866773e-7,
                "last": 4.647440902350318e-7,
                "maximum": 4.647440902350318e-7,
                "minimum": -3.5003589751866773e-7,
                "negative": -6.914712799109659e-8,
                "positive": 1.2742649889989614e-7,
                "signed": 5.827937090879956e-8
              },
              "pw": {
                "initial": 0.000001420766232245018,
                "last": 0.000001479081076174787,
                "maximum": 0.000001479081076174787,
                "minimum": 0.000001352006736545398,
                "negative": 0,
                "positive": 0.0000012481158701727476,
                "signed": 0.0000012481158701727476
              },
              "viscous_mean_return": {
                "initial": -6.817012390626709e-8,
                "last": 2.9778676242505355e-7,
                "maximum": 2.9778676242505355e-7,
                "minimum": -6.817012390626709e-8,
                "negative": -6.33874931159678e-9,
                "positive": 1.0090016497937504e-7,
                "signed": 9.456141566777827e-8
              },
              "x": {
                "initial": -0.004985345759641422,
                "last": 0.0161535095475572,
                "maximum": 0.0161535095475572,
                "minimum": -0.004985345759641422,
                "negative": -0.00046324490146113195,
                "positive": 0.0062047507736431124,
                "signed": 0.005741505872181981
              },
              "xprime": {
                "initial": 0.027530841493711336,
                "last": 0.016721438853906492,
                "maximum": 0.027530841493711336,
                "minimum": 0.016721438853906492,
                "negative": 0,
                "positive": 0.021135057230089186,
                "signed": 0.021135057230089186
              },
              "z_e": {
                "initial": 0.000001364072216685452,
                "last": 0.0000013794627468823183,
                "maximum": 0.0000013794627468823183,
                "minimum": 0.0000012937709500236196,
                "negative": 0,
                "positive": 0.0000011888454665554528,
                "signed": 0.0000011888454665554528
              },
              "z_eprime": {
                "initial": -3.4401760883376294e-7,
                "last": 3.0826050241043596e-7,
                "maximum": 3.0826050241043596e-7,
                "minimum": -3.4401760883376294e-7,
                "negative": -7.044397477019426e-8,
                "positive": 8.574010554595646e-8,
                "signed": 1.5296130775762187e-8
              }
            },
            "nu": 0.000001566223329800544,
            "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
            "viscosity_jets": false
          },
          "events": {
            "P": [],
            "Pprime": [],
            "Zprime": [],
            "K": [
              [
                0.15,
                0.2,
                -0.001934207427765765,
                0.0009075853820909112
              ]
            ],
            "Kprime": [],
            "Cp": [
              [
                0.15,
                0.2,
                -0.0019451005330615773,
                0.0008966211174756227
              ]
            ],
            "Cpprime": [],
            "Bprime": [
              [
                0.15,
                0.2,
                -0.004037042700633228,
                0.0020042806973047966
              ]
            ]
          },
          "pressure_jerk_events": {
            "p0_t": [
              [
                0.4,
                0.45,
                -6.717905279632253e-9,
                1.250998063394894e-8
              ]
            ],
            "pw_t": [
              [
                0.35000000000000003,
                0.4,
                -3.227169135006906e-8,
                1.6756970179251044e-8
              ]
            ]
          },
          "last": {
            "A": 1.9613738600349597,
            "A_prime": 1.9136909817473704,
            "B": 2.995848337792968,
            "B_prod": 1.2388731879110757,
            "Be": 2.1616326748786814,
            "Beprime": 0.0698068510060706,
            "Beprime_error": 1.249000902703301e-16,
            "Bprime": 0.07434290528241004,
            "Bprime_error": 2.0261570199409107e-15,
            "C0": 0.8342156629142862,
            "C0prime": 0.004536054276339435,
            "Cp": 0.03490321123654421,
            "Cpprime": 0.037263693541384306,
            "Cpprime_identity_error": -3.885780586188048e-16,
            "Cpprime_terms": {
              "mean_drift": -0.02620823037436917,
              "positive_covariance": 0.015031644610925071,
              "pressure": 0.000001479081076174787,
              "q2": 0.04843885869508281,
              "viscous_directional": -5.84713301922633e-8
            },
            "Db": 3.750958631558802,
            "Dbprime": 2.3648478004765527,
            "I": 1.7742495853232412,
            "Iprime": 1.4840992135221036,
            "J_e": 8.707090121279952e-7,
            "K": 0.03491795405196439,
            "Kprime": 0.037273234231801664,
            "Kprime_error": -3.885780586188048e-16,
            "Kprime_terms": null,
            "P": 0.23100923387651426,
            "P_negative": -0.000003179017159807924,
            "P_positive": 0.23101241289367408,
            "Pprime": 0.2548706019849657,
            "Qgeom": 0.04182565661953505,
            "Qmin": 0.017619543232656156,
            "RK_viscous": 0.000014842952843902024,
            "Rg": 0.050366388118823324,
            "Rg_covariance": 0.015031644610925071,
            "Rg_weighted": 0.03533474350789825,
            "Rgeom": 0.19517268072974545,
            "Rgeom_covariance": 0.006953838543252359,
            "Rgeom_weighted": 0.1882188421864931,
            "U": 1.0067226382478744,
            "Uprime": -0.0000038547898216094726,
            "Vp_nu": -5.746198038808228e-7,
            "Vs_over_Z": 0.17187252029816327,
            "Z": 1.2306003072179263,
            "Zprime": 0.4620123238540325,
            "centered_stretching_covariance": [
              [
                0.14298662207410726,
                -0.0006119220254310973,
                7.968707716947032e-8
              ],
              [
                -0.0006119220254310973,
                0.014568093264726429,
                -0.000012781496305819498
              ],
              [
                7.968707716947032e-8,
                -0.000012781496305819498,
                0.014317804959329576
              ]
            ],
            "centered_stretching_covariance_eigenvalues": [
              0.014317146359446227,
              0.014565836085347715,
              0.14298953785336932
            ],
            "centered_stretching_rank1_fraction": 0.8319511321839701,
            "de": 0.00000336054989776786,
            "density": {
              "omega_grid_max": 1.700702378990499,
              "rho_grid_max": 2.35038831449904,
              "rho_mass_above": {
                "1": 0.6764290407702916,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_above": {
                "1": 0.44859375,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_quantiles": {
                "50": 0.919328061485684,
                "90": 1.810536298770922,
                "99": 2.1565015703053945,
                "99.9": 2.3276376871978255
              },
              "scale_c": 1.2223826707221905,
              "scale_m": 1.5938350157486358,
              "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
            },
            "diag_grid": 160,
            "field_file": "state_000900.npz",
            "field_sha": "03ecaa171f07b663a808df959d0d544874d3e75924311b31b59f6add3fb8aefe",
            "geom_direct": 0.15335499328714003,
            "geom_identity_error": -2.220446049250313e-16,
            "geom_net": 0.15335499328714025,
            "geom_viscous": 0.000006589714182963414,
            "k": 0.18771827097074456,
            "native_omitted_N_H2_relative": 1.5884154869101168e-11,
            "p": 0.18772076727233009,
            "p0": 6.952201864492427e-7,
            "p_plus_x": 0.2038742768198873,
            "pb": 0.0000035618553161488684,
            "pfield_zero_mass": 0,
            "physical_viscous_stock": 0.00001474281542018086,
            "physical_viscous_stock_prime": 0.000009540690417358277,
            "pprime": 0.13663355443323355,
            "pressure_in_negative_stretch": -6.9820803815521295e-9,
            "pressure_in_positive_stretch": 7.022022668307949e-7,
            "pressure_jerk": {
              "p0_t": 1.1536035031115747e-7,
              "p0_t_error": null,
              "pw_t": 4.647440902350318e-7,
              "pw_t_error": null
            },
            "pw": 0.000001479081076174787,
            "t": 0.9,
            "viscous_mean_return": 2.9778676242505355e-7,
            "vorticity_q2": 0.25487160691153143,
            "x": 0.0161535095475572,
            "xprime": 0.016721438853906492,
            "z_e": 0.0000013794627468823183,
            "z_eprime": 3.0826050241043596e-7
          }
        },
        "N80-half": {
          "summary": {
            "K": 26,
            "N": 80,
            "T": 0.9,
            "T0": 0,
            "dt": 0.0005,
            "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
            "gates": {
              "U_relative_max": 0.0000030566276549320935,
              "energy_balance_residual": 1.8591974239713736e-14,
              "max_H2_edge": 4.4364735509806896e-23,
              "max_cfl": 0.009150309396612408,
              "periodic_small_Z_gate_sampled": null
            },
            "integrals": {
              "A": {
                "initial": 1.208745546890901,
                "last": 1.9613738600350472,
                "maximum": 1.9613738600350472,
                "minimum": 1.208745546890901,
                "negative": 0,
                "positive": 1.301752056909004,
                "signed": 1.301752056909004
              },
              "A_prime": {
                "initial": 0.002691574495155172,
                "last": 1.9136909817474526,
                "maximum": 1.9136909817474526,
                "minimum": 0.002691574495155172,
                "negative": 0,
                "positive": 0.7529670280361834,
                "signed": 0.7529670280361834
              },
              "B": {
                "initial": 2.969528938393466,
                "last": 2.995848337792995,
                "maximum": 2.995848337792995,
                "minimum": 2.967489853475031,
                "negative": 0,
                "positive": 2.6778334654702824,
                "signed": 2.6778334654702824
              },
              "B_endpoint_error": 0.000009555796961952662,
              "B_prod": {
                "initial": 1.0281022430196007,
                "last": 1.2388731879110508,
                "maximum": 1.2388731879110508,
                "minimum": 1.0281022430196007,
                "negative": 0,
                "positive": 0.989060286920715,
                "signed": 0.989060286920715
              },
              "Be": {
                "initial": 2.1369641981183216,
                "last": 2.161632674878705,
                "maximum": 2.161632674878705,
                "minimum": 2.1350273183412956,
                "negative": 0,
                "positive": 1.9281747539418443,
                "signed": 1.9281747539418443
              },
              "Beprime": {
                "initial": -0.021328308853964393,
                "last": 0.06980685100606052,
                "maximum": 0.06980685100606052,
                "minimum": -0.021328308853964393,
                "negative": -0.001982752610297625,
                "positive": 0.02664219767705015,
                "signed": 0.024659445066752526
              },
              "Beprime_error": {
                "initial": 1.2732870313669764e-15,
                "last": 1.3877787807814457e-17,
                "maximum": 1.747300221177639e-15,
                "minimum": -1.7121720707891086e-15,
                "negative": -3.45253339806284e-16,
                "positive": 3.030453492314234e-16,
                "signed": -4.220799057486062e-17
              },
              "Bprime": {
                "initial": -0.02256949448570432,
                "last": 0.0743429052823991,
                "maximum": 0.0743429052823991,
                "minimum": -0.02256949448570432,
                "negative": -0.0020902758264151364,
                "positive": 0.028400119428982167,
                "signed": 0.026309843602567034
              },
              "Bprime_error": {
                "initial": 1.8894608100339383e-14,
                "last": 1.9012569296705806e-15,
                "maximum": 2.1561745444653724e-14,
                "minimum": -2.0605045447652515e-14,
                "negative": -4.179382534497122e-15,
                "positive": 3.80262227955841e-15,
                "signed": -3.7676025493871215e-16
              },
              "Cp": {
                "initial": -0.010664334835051973,
                "last": 0.03490321123653922,
                "maximum": 0.03490321123653922,
                "minimum": -0.010664334835051973,
                "negative": -0.0009914110527733946,
                "positive": 0.013320928109771393,
                "signed": 0.012329517056997998
              },
              "Cpprime": {
                "initial": 0.058939085044852534,
                "last": 0.037263693541382086,
                "maximum": 0.058939085044852534,
                "minimum": 0.037263693541382086,
                "negative": 0,
                "positive": 0.04556042269339748,
                "signed": 0.04556042269339748
              },
              "Cpprime.mean_drift": {
                "initial": 0.00006785281554694951,
                "last": -0.02620823037436537,
                "maximum": 0.0005105777093366543,
                "minimum": -0.02620823037436537,
                "negative": -0.007802285373286148,
                "positive": 0.00006404788132743748,
                "signed": -0.00773823749195871
              },
              "Cpprime.positive_covariance": {
                "initial": 0.003953633677443509,
                "last": 0.015031644610924648,
                "maximum": 0.015031644610924648,
                "minimum": 0.0024891592963058482,
                "negative": 0,
                "positive": 0.006111314650423786,
                "signed": 0.006111314650423786
              },
              "Cpprime.pressure": {
                "initial": 0.000001420766232245018,
                "last": 0.0000014790810761746761,
                "maximum": 0.0000014790810761746761,
                "minimum": 0.0000013520067365453467,
                "negative": 0,
                "positive": 0.0000012481158701726998,
                "signed": 0.0000012481158701726998
              },
              "Cpprime.q2": {
                "initial": 0.054916015450003415,
                "last": 0.04843885869507726,
                "maximum": 0.054916015450003415,
                "minimum": 0.04843885869507726,
                "negative": 0,
                "positive": 0.04718605235533415,
                "signed": 0.04718605235533415
              },
              "Cpprime.viscous_directional": {
                "initial": 1.6233562629530162e-7,
                "last": -5.84713301920046e-8,
                "maximum": 1.6233562629530162e-7,
                "minimum": -5.84713301920046e-8,
                "negative": -6.761370336481473e-9,
                "positive": 5.1825098438413415e-8,
                "signed": 4.506372810193194e-8
              },
              "Cpprime_identity_error": {
                "initial": 1.1796119636642288e-16,
                "last": -4.371503159461554e-16,
                "maximum": 1.214306433183765e-15,
                "minimum": -1.5334955527634975e-15,
                "negative": -2.9785202082521786e-16,
                "positive": 2.8015784137025435e-16,
                "signed": -1.7694179454963468e-17
              },
              "Db": {
                "initial": 2.78248984993558,
                "last": 3.7509586315588885,
                "maximum": 3.7509586315588885,
                "minimum": 2.7790295280307715,
                "negative": 0,
                "positive": 2.773701087085523,
                "signed": 2.773701087085523
              },
              "Dbprime": {
                "initial": -0.13705955301213282,
                "last": 2.36484780047653,
                "maximum": 2.36484780047653,
                "minimum": -0.13705955301213282,
                "negative": -0.003511917603733479,
                "positive": 0.9720687992750963,
                "signed": 0.9685568816713628
              },
              "I": {
                "initial": 1.2341933079026735,
                "last": 1.7742495853234541,
                "maximum": 1.7742495853234541,
                "minimum": 1.2313482735488228,
                "negative": 0,
                "positive": 1.2508777677535623,
                "signed": 1.2508777677535623
              },
              "Iprime": {
                "initial": -0.09155153551075876,
                "last": 1.4840992135218085,
                "maximum": 1.4840992135218085,
                "minimum": -0.09155153551075876,
                "negative": -0.0034115644946114544,
                "positive": 0.5437201457902714,
                "signed": 0.54030858129566
              },
              "J_e": {
                "initial": -3.5329748683325745e-7,
                "last": 8.707090121254471e-7,
                "maximum": 8.707090121254471e-7,
                "minimum": -3.5329748683325745e-7,
                "negative": -4.0445331518792174e-8,
                "positive": 3.1767243179264e-7,
                "signed": 2.772271002738478e-7
              },
              "K": {
                "initial": -0.010653505403594707,
                "last": 0.0349179540519594,
                "maximum": 0.0349179540519594,
                "minimum": -0.010653505403594707,
                "negative": -0.0009895120467668824,
                "positive": 0.013329882204790726,
                "signed": 0.012340370158023842
              },
              "K_endpoint_error": 0.000007122737490976305,
              "Kprime": {
                "initial": 0.05893875161023689,
                "last": 0.03727323423179944,
                "maximum": 0.05893875161023689,
                "minimum": 0.03727323423179944,
                "negative": 0,
                "positive": 0.045564336718063134,
                "signed": 0.045564336718063134
              },
              "P": {
                "initial": 0.001624423464064568,
                "last": 0.23100923387651187,
                "maximum": 0.23100923387651187,
                "minimum": 0.001624423464064568,
                "negative": 0,
                "positive": 0.10468533339698355,
                "signed": 0.10468533339698355
              },
              "P_negative": {
                "initial": -0.018683007687010082,
                "last": -0.0000031790171597572933,
                "maximum": -0.0000031790171597572933,
                "minimum": -0.018683007687010082,
                "negative": -0.001176323325071509,
                "positive": 0,
                "signed": -0.001176323325071509
              },
              "P_positive": {
                "initial": 0.02030743115107465,
                "last": 0.23101241289367164,
                "maximum": 0.23101241289367164,
                "minimum": 0.02030743115107465,
                "negative": 0,
                "positive": 0.10586165672205505,
                "signed": 0.10586165672205505
              },
              "Pprime": {
                "initial": 0.25487345550183427,
                "last": 0.2548706019849597,
                "maximum": 0.25487345550183427,
                "minimum": 0.2548706019849597,
                "negative": 0,
                "positive": 0.22938481045769163,
                "signed": 0.22938481045769163
              },
              "Qgeom": {
                "initial": 0.00003637764457945762,
                "last": 0.04182565661953381,
                "maximum": 0.04182565661953381,
                "minimum": 0.00003637764457945762,
                "negative": 0,
                "positive": 0.014298544329700295,
                "signed": 0.014298544329700295
              },
              "Qmin": {
                "initial": 0.0000012650806806041375,
                "last": 0.01761954323265609,
                "maximum": 0.01761954323265609,
                "minimum": 0.0000012650806806041375,
                "negative": 0,
                "positive": 0.0061777334889604124,
                "signed": 0.0061777334889604124
              },
              "RK_viscous": {
                "initial": -9.714837332913532e-8,
                "last": 0.000014842952843902024,
                "maximum": 0.000014842952843902024,
                "minimum": -9.714837332913532e-8,
                "negative": -2.428709333228383e-9,
                "positive": 0.000006262153969742618,
                "signed": 0.000006259725260409389
              },
              "Rg": {
                "initial": 0.0589035755352204,
                "last": 0.050366388118819244,
                "maximum": 0.0589035755352204,
                "minimum": 0.050366388118819244,
                "negative": 0,
                "positive": 0.04942824825977859,
                "signed": 0.04942824825977859
              },
              "Rgeom": {
                "initial": 0.27713498359045385,
                "last": 0.19517268072974028,
                "maximum": 0.27713498359045385,
                "minimum": 0.19517268072974028,
                "negative": 0,
                "positive": 0.2215227071108083,
                "signed": 0.2215227071108083
              },
              "Rgeom_covariance": {
                "initial": 0.0018501169467063764,
                "last": 0.006953838543252088,
                "maximum": 0.006953838543252088,
                "minimum": 0.0011658676565504923,
                "negative": 0,
                "positive": 0.0028462614959149303,
                "signed": 0.0028462614959149303
              },
              "Rgeom_weighted": {
                "initial": 0.27528486664374746,
                "last": 0.18821884218648818,
                "maximum": 0.27528486664374746,
                "minimum": 0.18821884218648818,
                "negative": 0,
                "positive": 0.21867644561489336,
                "signed": 0.21867644561489336
              },
              "U": {
                "initial": 1.0067257154335256,
                "last": 1.006722638247863,
                "maximum": 1.0067257154335256,
                "minimum": 1.006722638247863,
                "negative": 0,
                "positive": 0.9060518032885296,
                "signed": 0.9060518032885296
              },
              "Uprime": {
                "initial": -0.0000031989601412831804,
                "last": -0.000003854789821623683,
                "maximum": -0.0000031989601412831804,
                "minimum": -0.000003854789821623683,
                "negative": -0.000003077485039701022,
                "positive": 0,
                "signed": -0.000003077485039701022
              },
              "Vp_nu": {
                "initial": 1.331736471968234e-9,
                "last": -5.746198038808372e-7,
                "maximum": 1.331736471968234e-9,
                "minimum": -5.746198038808372e-7,
                "negative": -2.660360260962579e-7,
                "positive": 3.3293411799205856e-11,
                "signed": -2.6600273268445867e-7
              },
              "Vs_over_Z": {
                "initial": 0.2495708458350869,
                "last": 0.1718725202981603,
                "maximum": 0.2495708458350869,
                "minimum": 0.1718725202981603,
                "negative": 0,
                "positive": 0.19844816526396683,
                "signed": 0.19844816526396683
              },
              "Z": {
                "initial": 1.02123371565697,
                "last": 1.230600307217916,
                "maximum": 1.230600307217916,
                "minimum": 1.02123371565697,
                "negative": 0,
                "positive": 0.9824540923228475,
                "signed": 0.9824540923228475
              },
              "Zprime": {
                "initial": 0.003245060597178475,
                "last": 0.46201232385402774,
                "maximum": 0.46201232385402774,
                "minimum": 0.003245060597178475,
                "negative": 0,
                "positive": 0.2093665891250848,
                "signed": 0.2093665891250848
              },
              "de": {
                "initial": 0.0000024916241922776206,
                "last": 0.000003360549897767964,
                "maximum": 0.000003360549897767964,
                "minimum": 0.000002489116441186196,
                "negative": 0,
                "positive": 0.0000024840941907120963,
                "signed": 0.0000024840941907120963
              },
              "geom_direct": {
                "initial": 0.2770998577187767,
                "last": 0.15335499328713614,
                "maximum": 0.2770998577187767,
                "minimum": 0.15335499328713614,
                "negative": 0,
                "positive": 0.20722809581929846,
                "signed": 0.20722809581929846
              },
              "geom_identity_error": {
                "initial": 5.551115123125783e-17,
                "last": -1.942890293094024e-16,
                "maximum": 6.661338147750939e-16,
                "minimum": -6.661338147750939e-16,
                "negative": -1.2143064331837652e-16,
                "positive": 1.4710455076283324e-16,
                "signed": 2.567390744445671e-17
              },
              "geom_net": {
                "initial": 0.27709985771877665,
                "last": 0.15335499328713634,
                "maximum": 0.27709985771877665,
                "minimum": 0.15335499328713634,
                "negative": 0,
                "positive": 0.20722809581929844,
                "signed": 0.20722809581929844
              },
              "geom_viscous": {
                "initial": -1.1229931439539542e-7,
                "last": 0.00000658971418296329,
                "maximum": 0.00000658971418296329,
                "minimum": -1.1229931439539542e-7,
                "negative": -2.8074828598848856e-9,
                "positive": 0.000002747000206765541,
                "signed": 0.000002744192723905656
              },
              "native_omitted_N_H2_relative": {
                "initial": 5.647052578707902e-13,
                "last": 1.5883732470784776e-11,
                "maximum": 1.5883732470784776e-11,
                "minimum": 5.647052578707902e-13,
                "negative": 0,
                "positive": 1.5362007393024947e-12,
                "signed": 1.5362007393024947e-12
              },
              "p": {
                "initial": 0.00159064809471117,
                "last": 0.18772076727232972,
                "maximum": 0.18772076727232972,
                "minimum": 0.00159064809471117,
                "negative": 0,
                "positive": 0.09322366750436108,
                "signed": 0.09322366750436108
              },
              "p0": {
                "initial": 6.992196031058438e-7,
                "last": 6.952201864492152e-7,
                "maximum": 6.992196031058438e-7,
                "minimum": 6.612831258621741e-7,
                "negative": 0,
                "positive": 6.063058969668313e-7,
                "signed": 6.063058969668313e-7
              },
              "p_plus_x": {
                "initial": -0.0033946976649302523,
                "last": 0.20387427681988443,
                "maximum": 0.20387427681988443,
                "minimum": -0.0033946976649302523,
                "negative": -0.00008486744162325631,
                "positive": 0.09905004081816544,
                "signed": 0.09896517337654219
              },
              "pb": {
                "initial": 0.0000034971190779598145,
                "last": 0.000003561855316148693,
                "maximum": 0.000003561855316148693,
                "minimum": 0.0000033161800806225166,
                "negative": 0,
                "positive": 0.0000030521371088157235,
                "signed": 0.0000030521371088157235
              },
              "physical_viscous_stock": {
                "initial": 0.00001082943145726538,
                "last": 0.000014742815420181625,
                "maximum": 0.000014742815420181625,
                "minimum": 0.000010825495216875793,
                "negative": 0,
                "positive": 0.000010853101025844526,
                "signed": 0.000010853101025844526
              },
              "physical_viscous_stock_prime": {
                "initial": -3.334346156373972e-7,
                "last": 0.000009540690417358267,
                "maximum": 0.000009540690417358267,
                "minimum": -3.334346156373972e-7,
                "negative": -8.33586539093493e-9,
                "positive": 0.000003922360531035461,
                "signed": 0.000003914024665644526
              },
              "pprime": {
                "initial": 0.2495690162250654,
                "last": 0.13663355443323072,
                "maximum": 0.2495690162250654,
                "minimum": 0.13663355443323072,
                "negative": 0,
                "positive": 0.18609303858921028,
                "signed": 0.18609303858921028
              },
              "pressure_in_negative_stretch": {
                "initial": 7.579053524068435e-7,
                "last": -6.982080381551218e-9,
                "maximum": 0.0000011998604344489526,
                "minimum": -3.660466490149265e-8,
                "negative": -7.538263612045238e-9,
                "positive": 1.1408260836427156e-7,
                "signed": 1.0654434475222632e-7
              },
              "pressure_in_positive_stretch": {
                "initial": -5.868574930099988e-8,
                "last": 7.022022668307663e-7,
                "maximum": 7.194397046517353e-7,
                "minimum": -5.234686918127119e-7,
                "negative": -2.7640578323160593e-8,
                "positive": 5.274021305377657e-7,
                "signed": 4.99761552214605e-7
              },
              "pressure_jerk.p0_t": {
                "initial": -1.8685273170123533e-7,
                "last": 1.1536035030926997e-7,
                "maximum": 1.1536035030926997e-7,
                "minimum": -1.8685273170123533e-7,
                "negative": -3.811614544931688e-8,
                "positive": 3.403888700597519e-8,
                "signed": -4.0772584433416936e-9
              },
              "pressure_jerk.pw_t": {
                "initial": -3.5003589751866773e-7,
                "last": 4.647440902336904e-7,
                "maximum": 4.647440902336904e-7,
                "minimum": -3.5003589751866773e-7,
                "negative": -6.914712799116819e-8,
                "positive": 1.2742649890011028e-7,
                "signed": 5.8279370908942063e-8
              },
              "pw": {
                "initial": 0.000001420766232245018,
                "last": 0.0000014790810761746761,
                "maximum": 0.0000014790810761746761,
                "minimum": 0.0000013520067365453467,
                "negative": 0,
                "positive": 0.0000012481158701726998,
                "signed": 0.0000012481158701726998
              },
              "viscous_mean_return": {
                "initial": -6.817012390626709e-8,
                "last": 2.977867624250187e-7,
                "maximum": 2.977867624250187e-7,
                "minimum": -6.817012390626709e-8,
                "negative": -6.3387493115969126e-9,
                "positive": 1.009001649793642e-7,
                "signed": 9.45614156677673e-8
              },
              "x": {
                "initial": -0.004985345759641422,
                "last": 0.016153509547554717,
                "maximum": 0.016153509547554717,
                "minimum": -0.004985345759641422,
                "negative": -0.0004632449014611403,
                "positive": 0.006204750773642251,
                "signed": 0.00574150587218111
              },
              "xprime": {
                "initial": 0.027530841493711336,
                "last": 0.016721438853905438,
                "maximum": 0.027530841493711336,
                "minimum": 0.016721438853905438,
                "negative": 0,
                "positive": 0.021135057230088176,
                "signed": 0.021135057230088176
              },
              "z_e": {
                "initial": 0.000001364072216685452,
                "last": 0.000001379462746882232,
                "maximum": 0.000001379462746882232,
                "minimum": 0.000001293770950023601,
                "negative": 0,
                "positive": 0.0000011888454665554295,
                "signed": 0.0000011888454665554295
              },
              "z_eprime": {
                "initial": -3.4401760883376294e-7,
                "last": 3.082605024079309e-7,
                "maximum": 3.082605024079309e-7,
                "minimum": -3.4401760883376294e-7,
                "negative": -7.044397477019097e-8,
                "positive": 8.574010554616315e-8,
                "signed": 1.5296130775972166e-8
              }
            },
            "nu": 0.000001566223329800544,
            "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
            "viscosity_jets": false
          },
          "events": {
            "P": [],
            "Pprime": [],
            "Zprime": [],
            "K": [
              [
                0.15,
                0.2,
                -0.0019342074277659584,
                0.000907585382090534
              ]
            ],
            "Kprime": [],
            "Cp": [
              [
                0.15,
                0.2,
                -0.0019451005330617707,
                0.0008966211174752452
              ]
            ],
            "Cpprime": [],
            "Bprime": [
              [
                0.15,
                0.2,
                -0.004037042700633688,
                0.002004280697303912
              ]
            ]
          },
          "pressure_jerk_events": {
            "p0_t": [
              [
                0.4,
                0.45,
                -6.7179052793185935e-9,
                1.250998063371617e-8
              ]
            ],
            "pw_t": [
              [
                0.35000000000000003,
                0.4,
                -3.227169135065621e-8,
                1.675697017963389e-8
              ]
            ]
          },
          "last": {
            "A": 1.9613738600350472,
            "A_prime": 1.9136909817474526,
            "B": 2.995848337792995,
            "B_prod": 1.2388731879110508,
            "Be": 2.161632674878705,
            "Beprime": 0.06980685100606052,
            "Beprime_error": 1.3877787807814457e-17,
            "Bprime": 0.0743429052823991,
            "Bprime_error": 1.9012569296705806e-15,
            "C0": 0.8342156629142906,
            "C0prime": 0.004536054276338589,
            "Cp": 0.03490321123653922,
            "Cpprime": 0.037263693541382086,
            "Cpprime_identity_error": -4.371503159461554e-16,
            "Cpprime_terms": {
              "mean_drift": -0.02620823037436537,
              "positive_covariance": 0.015031644610924648,
              "pressure": 0.0000014790810761746761,
              "q2": 0.04843885869507726,
              "viscous_directional": -5.84713301920046e-8
            },
            "Db": 3.7509586315588885,
            "Dbprime": 2.36484780047653,
            "I": 1.7742495853234541,
            "Iprime": 1.4840992135218085,
            "J_e": 8.707090121254471e-7,
            "K": 0.0349179540519594,
            "Kprime": 0.03727323423179944,
            "Kprime_error": -4.371503159461554e-16,
            "Kprime_terms": null,
            "P": 0.23100923387651187,
            "P_negative": -0.0000031790171597572933,
            "P_positive": 0.23101241289367164,
            "Pprime": 0.2548706019849597,
            "Qgeom": 0.04182565661953381,
            "Qmin": 0.01761954323265609,
            "RK_viscous": 0.000014842952843902024,
            "Rg": 0.050366388118819244,
            "Rg_covariance": 0.015031644610924648,
            "Rg_weighted": 0.035334743507894596,
            "Rgeom": 0.19517268072974028,
            "Rgeom_covariance": 0.006953838543252088,
            "Rgeom_weighted": 0.18821884218648818,
            "U": 1.006722638247863,
            "Uprime": -0.000003854789821623683,
            "Vp_nu": -5.746198038808372e-7,
            "Vs_over_Z": 0.1718725202981603,
            "Z": 1.230600307217916,
            "Zprime": 0.46201232385402774,
            "centered_stretching_covariance": [
              [
                0.14298662207410448,
                -0.000611922025431022,
                7.968707717091449e-8
              ],
              [
                -0.000611922025431022,
                0.014568093264726521,
                -0.000012781496305819465
              ],
              [
                7.968707717091449e-8,
                -0.000012781496305819465,
                0.014317804959329277
              ]
            ],
            "centered_stretching_covariance_eigenvalues": [
              0.01431714635944593,
              0.014565836085347804,
              0.14298953785336654
            ],
            "centered_stretching_rank1_fraction": 0.8319511321839684,
            "de": 0.000003360549897767964,
            "density": {
              "omega_grid_max": 1.7007023789904883,
              "rho_grid_max": 2.3503883144990305,
              "rho_mass_above": {
                "1": 0.6764290407702863,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_above": {
                "1": 0.44859375,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_quantiles": {
                "50": 0.9193280614854301,
                "90": 1.8105362987709166,
                "99": 2.156501570305384,
                "99.9": 2.327637687197816
              },
              "scale_c": 1.222382670722194,
              "scale_m": 1.5938350157487204,
              "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
            },
            "diag_grid": 160,
            "field_file": "state_001800.npz",
            "field_sha": "9051c00d2a4b2537569327ebdf8b86906bbe20a5bec16307531deeda0bf8cf29",
            "geom_direct": 0.15335499328713614,
            "geom_identity_error": -1.942890293094024e-16,
            "geom_net": 0.15335499328713634,
            "geom_viscous": 0.00000658971418296329,
            "k": 0.1877182709707442,
            "native_omitted_N_H2_relative": 1.5883732470784776e-11,
            "p": 0.18772076727232972,
            "p0": 6.952201864492152e-7,
            "p_plus_x": 0.20387427681988443,
            "pb": 0.000003561855316148693,
            "pfield_zero_mass": 0,
            "physical_viscous_stock": 0.000014742815420181625,
            "physical_viscous_stock_prime": 0.000009540690417358267,
            "pprime": 0.13663355443323072,
            "pressure_in_negative_stretch": -6.982080381551218e-9,
            "pressure_in_positive_stretch": 7.022022668307663e-7,
            "pressure_jerk": {
              "p0_t": 1.1536035030926997e-7,
              "p0_t_error": null,
              "pw_t": 4.647440902336904e-7,
              "pw_t_error": null
            },
            "pw": 0.0000014790810761746761,
            "t": 0.9,
            "viscous_mean_return": 2.977867624250187e-7,
            "vorticity_q2": 0.25487160691152544,
            "x": 0.016153509547554717,
            "xprime": 0.016721438853905438,
            "z_e": 0.000001379462746882232,
            "z_eprime": 3.082605024079309e-7
          }
        },
        "N96-spatial": {
          "summary": {
            "K": 31,
            "N": 96,
            "T": 0.9,
            "T0": 0,
            "dt": 0.001,
            "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
            "gates": {
              "U_relative_max": 0.0000030566276434629133,
              "energy_balance_residual": 1.1995480402778318e-13,
              "max_H2_edge": 1.033546093056026e-26,
              "max_cfl": 0.021960740419781622,
              "periodic_small_Z_gate_sampled": null
            },
            "integrals": {
              "A": {
                "initial": 1.208745546890901,
                "last": 1.96137386003496,
                "maximum": 1.96137386003496,
                "minimum": 1.208745546890901,
                "negative": 0,
                "positive": 1.3017520569089758,
                "signed": 1.3017520569089758
              },
              "A_prime": {
                "initial": 0.002691574495155068,
                "last": 1.9136909817473695,
                "maximum": 1.9136909817473695,
                "minimum": 0.002691574495155068,
                "negative": 0,
                "positive": 0.7529670280361421,
                "signed": 0.7529670280361421
              },
              "B": {
                "initial": 2.9695289383934655,
                "last": 2.9958483377929674,
                "maximum": 2.9958483377929674,
                "minimum": 2.9674898534750236,
                "negative": 0,
                "positive": 2.677833465470269,
                "signed": 2.677833465470269
              },
              "B_endpoint_error": 0.000009555796930689475,
              "B_prod": {
                "initial": 1.0281022430196005,
                "last": 1.2388731879110755,
                "maximum": 1.2388731879110755,
                "minimum": 1.0281022430196005,
                "negative": 0,
                "positive": 0.9890602869207231,
                "signed": 0.9890602869207231
              },
              "Be": {
                "initial": 2.1369641981183225,
                "last": 2.1616326748786814,
                "maximum": 2.1616326748786814,
                "minimum": 2.1350273183412893,
                "negative": 0,
                "positive": 1.928174753941833,
                "signed": 1.928174753941833
              },
              "Beprime": {
                "initial": -0.021328308853965687,
                "last": 0.0698068510060703,
                "maximum": 0.0698068510060703,
                "minimum": -0.021328308853965687,
                "negative": -0.0019827526102975802,
                "positive": 0.026642197677053638,
                "signed": 0.024659445066756058
              },
              "Beprime_error": {
                "initial": -1.3877787807814457e-17,
                "last": -4.163336342344337e-17,
                "maximum": 1.457167719820518e-16,
                "minimum": -1.734723475976807e-16,
                "negative": -2.9533667178505144e-17,
                "positive": 2.8883145875013836e-17,
                "signed": -6.505213034913027e-19
              },
              "Bprime": {
                "initial": -0.02256949448572327,
                "last": 0.07434290528240786,
                "maximum": 0.07434290528240786,
                "minimum": -0.02256949448572327,
                "negative": -0.0020902758264150236,
                "positive": 0.02840011942898623,
                "signed": 0.026309843602571208
              },
              "Bprime_error": {
                "initial": -5.898059818321144e-17,
                "last": 1.3877787807814457e-17,
                "maximum": 2.0816681711721685e-16,
                "minimum": -2.3592239273284576e-16,
                "negative": -4.4148712463609745e-17,
                "positive": 5.403663627667754e-17,
                "signed": 9.887923813067807e-18
              },
              "Cp": {
                "initial": -0.010664334835051976,
                "last": 0.03490321123654414,
                "maximum": 0.03490321123654414,
                "minimum": -0.010664334835051976,
                "negative": -0.0009914110527733746,
                "positive": 0.013320928109773115,
                "signed": 0.012329517056999742
              },
              "Cpprime": {
                "initial": 0.05893908504485258,
                "last": 0.03726369354138465,
                "maximum": 0.05893908504485258,
                "minimum": 0.03726369354138465,
                "negative": 0,
                "positive": 0.04556042269339946,
                "signed": 0.04556042269339946
              },
              "Cpprime.mean_drift": {
                "initial": 0.00006785281554694955,
                "last": -0.026208230374369118,
                "maximum": 0.0005105777093366385,
                "minimum": -0.026208230374369118,
                "negative": -0.0078022853732871555,
                "positive": 0.00006404788132743458,
                "signed": -0.0077382374919597215
              },
              "Cpprime.positive_covariance": {
                "initial": 0.003953633677443509,
                "last": 0.015031644610925066,
                "maximum": 0.015031644610925066,
                "minimum": 0.0024891592963058266,
                "negative": 0,
                "positive": 0.0061113146504238915,
                "signed": 0.0061113146504238915
              },
              "Cpprime.pressure": {
                "initial": 0.0000014207662322450175,
                "last": 0.0000014790810761750488,
                "maximum": 0.0000014790810761750488,
                "minimum": 0.0000013520067365454547,
                "negative": 0,
                "positive": 0.0000012481158701728287,
                "signed": 0.0000012481158701728287
              },
              "Cpprime.q2": {
                "initial": 0.05491601545000355,
                "last": 0.0484388586950829,
                "maximum": 0.05491601545000355,
                "minimum": 0.0484388586950829,
                "negative": 0,
                "positive": 0.04718605235533703,
                "signed": 0.04718605235533703
              },
              "Cpprime.viscous_directional": {
                "initial": 1.623356262953015e-7,
                "last": -5.8471330192265687e-8,
                "maximum": 1.623356262953015e-7,
                "minimum": -5.8471330192265687e-8,
                "negative": -6.761370336532314e-9,
                "positive": 5.182509843835744e-8,
                "signed": 4.506372810182512e-8
              },
              "Cpprime_identity_error": {
                "initial": 3.469446951953614e-17,
                "last": -1.8041124150158794e-16,
                "maximum": 6.938893903907228e-17,
                "minimum": -1.8041124150158794e-16,
                "negative": -3.642919299551294e-17,
                "positive": 1.3704315460216777e-17,
                "signed": -2.2724877535296172e-17
              },
              "Db": {
                "initial": 2.7824898499355886,
                "last": 3.7509586315588024,
                "maximum": 3.7509586315588024,
                "minimum": 2.7790295280307733,
                "negative": 0,
                "positive": 2.773701087085489,
                "signed": 2.773701087085489
              },
              "Dbprime": {
                "initial": -0.13705955301137407,
                "last": 2.3648478004766256,
                "maximum": 2.3648478004766256,
                "minimum": -0.13705955301137407,
                "negative": -0.0035119176037828703,
                "positive": 0.9720687992751011,
                "signed": 0.9685568816713184
              },
              "I": {
                "initial": 1.2341933079029006,
                "last": 1.7742495853232527,
                "maximum": 1.7742495853232527,
                "minimum": 1.2313482735489654,
                "negative": 0,
                "positive": 1.250877767753436,
                "signed": 1.250877767753436
              },
              "Iprime": {
                "initial": -0.09155153547910702,
                "last": 1.4840992135255173,
                "maximum": 1.4840992135255173,
                "minimum": -0.09155153547910702,
                "negative": -0.003411564495822958,
                "positive": 0.5437201457908194,
                "signed": 0.5403085812949965
              },
              "J_e": {
                "initial": -3.532974868333668e-7,
                "last": 8.707090121283845e-7,
                "maximum": 8.707090121283845e-7,
                "minimum": -3.532974868333668e-7,
                "negative": -4.044533151880919e-8,
                "positive": 3.1767243179224986e-7,
                "signed": 2.7722710027344073e-7
              },
              "K": {
                "initial": -0.01065350540359471,
                "last": 0.03491795405196432,
                "maximum": 0.03491795405196432,
                "minimum": -0.01065350540359471,
                "negative": -0.0009895120467668626,
                "positive": 0.013329882204792448,
                "signed": 0.012340370158025585
              },
              "K_endpoint_error": 0.000007122737493939213,
              "Kprime": {
                "initial": 0.05893875161023697,
                "last": 0.03727323423180202,
                "maximum": 0.05893875161023697,
                "minimum": 0.03727323423180202,
                "negative": 0,
                "positive": 0.04556433671806509,
                "signed": 0.04556433671806509
              },
              "P": {
                "initial": 0.001624423464064568,
                "last": 0.2310092338765142,
                "maximum": 0.2310092338765142,
                "minimum": 0.001624423464064568,
                "negative": 0,
                "positive": 0.10468533339698388,
                "signed": 0.10468533339698388
              },
              "P_negative": {
                "initial": -0.01868266329889625,
                "last": -0.0000032135629377592754,
                "maximum": -0.0000032135629377592754,
                "minimum": -0.01868266329889625,
                "negative": -0.0011763627552936779,
                "positive": 0,
                "signed": -0.0011763627552936779
              },
              "P_positive": {
                "initial": 0.02030708676296081,
                "last": 0.23101244743945196,
                "maximum": 0.23101244743945196,
                "minimum": 0.02030708676296081,
                "negative": 0,
                "positive": 0.10586169615227756,
                "signed": 0.10586169615227756
              },
              "Pprime": {
                "initial": 0.2548734555018341,
                "last": 0.2548706019849656,
                "maximum": 0.2548734555018341,
                "minimum": 0.2548706019849656,
                "negative": 0,
                "positive": 0.2293848104576937,
                "signed": 0.2293848104576937
              },
              "Qgeom": {
                "initial": 0.000036377644579457613,
                "last": 0.041825656619535044,
                "maximum": 0.041825656619535044,
                "minimum": 0.000036377644579457613,
                "negative": 0,
                "positive": 0.014298544329700548,
                "signed": 0.014298544329700548
              },
              "Qmin": {
                "initial": 0.0000012650806806041382,
                "last": 0.017619543232656156,
                "maximum": 0.017619543232656156,
                "minimum": 0.0000012650806806041382,
                "negative": 0,
                "positive": 0.006177733488960395,
                "signed": 0.006177733488960395
              },
              "RK_viscous": {
                "initial": -9.714837330319578e-8,
                "last": 0.000014842952843902024,
                "maximum": 0.000014842952843902024,
                "minimum": -9.714837330319578e-8,
                "negative": -2.4287093325798945e-9,
                "positive": 0.0000062621539697409354,
                "signed": 0.0000062597252604083556
              },
              "Rg": {
                "initial": 0.058903575535220534,
                "last": 0.05036638811882339,
                "maximum": 0.058903575535220534,
                "minimum": 0.05036638811882339,
                "negative": 0,
                "positive": 0.04942824825978106,
                "signed": 0.04942824825978106
              },
              "Rgeom": {
                "initial": 0.2771349835904538,
                "last": 0.1951726807297454,
                "maximum": 0.2771349835904538,
                "minimum": 0.1951726807297454,
                "negative": 0,
                "positive": 0.2215227071108108,
                "signed": 0.2215227071108108
              },
              "Rgeom_covariance": {
                "initial": 0.0018501169467063756,
                "last": 0.0069538385432523575,
                "maximum": 0.0069538385432523575,
                "minimum": 0.0011658676565504855,
                "negative": 0,
                "positive": 0.0028462614959150014,
                "signed": 0.0028462614959150014
              },
              "Rgeom_weighted": {
                "initial": 0.2752848666437474,
                "last": 0.18821884218649304,
                "maximum": 0.2752848666437474,
                "minimum": 0.18821884218649304,
                "negative": 0,
                "positive": 0.21867644561489583,
                "signed": 0.21867644561489583
              },
              "U": {
                "initial": 1.0067257154335256,
                "last": 1.0067226382478744,
                "maximum": 1.0067257154335256,
                "minimum": 1.0067226382478744,
                "negative": 0,
                "positive": 0.9060518032885335,
                "signed": 0.9060518032885335
              },
              "Uprime": {
                "initial": -0.0000031989601412810772,
                "last": -0.000003854789821731317,
                "maximum": -0.0000031989601412810772,
                "minimum": -0.000003854789821731317,
                "negative": -0.0000030774850397238415,
                "positive": 0,
                "signed": -0.0000030774850397238415
              },
              "Vp_nu": {
                "initial": 1.3317364719682349e-9,
                "last": -5.746198038808226e-7,
                "maximum": 1.3317364719682349e-9,
                "minimum": -5.746198038808226e-7,
                "negative": -2.660360260962398e-7,
                "positive": 3.3293411799205875e-11,
                "signed": -2.660027326844406e-7
              },
              "Vs_over_Z": {
                "initial": 0.24957084583508696,
                "last": 0.17187252029816327,
                "maximum": 0.24957084583508696,
                "minimum": 0.17187252029816327,
                "negative": 0,
                "positive": 0.19844816526396802,
                "signed": 0.19844816526396802
              },
              "Z": {
                "initial": 1.0212337156569697,
                "last": 1.2306003072179261,
                "maximum": 1.2306003072179261,
                "minimum": 1.0212337156569697,
                "negative": 0,
                "positive": 0.982454092322851,
                "signed": 0.982454092322851
              },
              "Zprime": {
                "initial": 0.003245060597178467,
                "last": 0.46201232385403224,
                "maximum": 0.46201232385403224,
                "minimum": 0.003245060597178467,
                "negative": 0,
                "positive": 0.20936658912508543,
                "signed": 0.20936658912508543
              },
              "de": {
                "initial": 0.000002491624192277709,
                "last": 0.0000033605498977678645,
                "maximum": 0.0000033605498977678645,
                "minimum": 0.000002489116441186252,
                "negative": 0,
                "positive": 0.0000024840941907120404,
                "signed": 0.0000024840941907120404
              },
              "geom_direct": {
                "initial": 0.27709985771877665,
                "last": 0.1533549932871402,
                "maximum": 0.27709985771877665,
                "minimum": 0.1533549932871402,
                "negative": 0,
                "positive": 0.2072280958193007,
                "signed": 0.2072280958193007
              },
              "geom_identity_error": {
                "initial": 5.551115123125783e-17,
                "last": 0,
                "maximum": 5.551115123125783e-17,
                "minimum": -8.326672684688674e-17,
                "negative": -2.220446049250313e-17,
                "positive": 2.775557561562891e-18,
                "signed": -1.9428902930940238e-17
              },
              "geom_net": {
                "initial": 0.2770998577187766,
                "last": 0.1533549932871402,
                "maximum": 0.2770998577187766,
                "minimum": 0.1533549932871402,
                "negative": 0,
                "positive": 0.20722809581930074,
                "signed": 0.20722809581930074
              },
              "geom_viscous": {
                "initial": -1.1229931438325866e-7,
                "last": 0.000006589714182963414,
                "maximum": 0.000006589714182963414,
                "minimum": -1.1229931438325866e-7,
                "negative": -2.8074828595814667e-9,
                "positive": 0.000002747000206764807,
                "signed": 0.0000027441927239052253
              },
              "native_omitted_N_H2_relative": {
                "initial": 7.272284070641966e-13,
                "last": 8.761969665985812e-13,
                "maximum": 8.761969665985812e-13,
                "minimum": 7.272284070641966e-13,
                "negative": 0,
                "positive": 7.416909519786922e-13,
                "signed": 7.416909519786922e-13
              },
              "p": {
                "initial": 0.0015906480947111704,
                "last": 0.18772076727233009,
                "maximum": 0.18772076727233009,
                "minimum": 0.0015906480947111704,
                "negative": 0,
                "positive": 0.09322366750436088,
                "signed": 0.09322366750436088
              },
              "p0": {
                "initial": 6.992196031058433e-7,
                "last": 6.95220186449665e-7,
                "maximum": 6.992196031058433e-7,
                "minimum": 6.612831258622008e-7,
                "negative": 0,
                "positive": 6.063058969669298e-7,
                "signed": 6.063058969669298e-7
              },
              "p_plus_x": {
                "initial": -0.003394697664930252,
                "last": 0.20387427681988726,
                "maximum": 0.20387427681988726,
                "minimum": -0.003394697664930252,
                "negative": -0.0000848674416232563,
                "positive": 0.0990500408181661,
                "signed": 0.09896517337654284
              },
              "pb": {
                "initial": 0.000003497119077959814,
                "last": 0.000003561855316150398,
                "maximum": 0.000003561855316150398,
                "minimum": 0.0000033161800806226923,
                "negative": 0,
                "positive": 0.0000030521371088161373,
                "signed": 0.0000030521371088161373
              },
              "physical_viscous_stock": {
                "initial": 0.000010829431457265571,
                "last": 0.000014742815420180873,
                "maximum": 0.000014742815420180873,
                "minimum": 0.000010825495216875901,
                "negative": 0,
                "positive": 0.000010853101025844209,
                "signed": 0.000010853101025844209
              },
              "physical_viscous_stock_prime": {
                "initial": -3.334346156114575e-7,
                "last": 0.000009540690417361059,
                "maximum": 0.000009540690417361059,
                "minimum": -3.334346156114575e-7,
                "negative": -8.335865390286439e-9,
                "positive": 0.00000392236053103407,
                "signed": 0.000003914024665643783
              },
              "pprime": {
                "initial": 0.24956901622506528,
                "last": 0.13663355443323352,
                "maximum": 0.24956901622506528,
                "minimum": 0.13663355443323352,
                "negative": 0,
                "positive": 0.18609303858921153,
                "signed": 0.18609303858921153
              },
              "pressure_in_negative_stretch": {
                "initial": 6.684411362075575e-7,
                "last": -5.564577913232972e-9,
                "maximum": 0.000001196976075962906,
                "minimum": -9.046772420315288e-9,
                "negative": -4.723080639967061e-9,
                "positive": 1.1451903554403674e-7,
                "signed": 1.0979595490406968e-7
              },
              "pressure_in_positive_stretch": {
                "initial": 3.077846689828616e-8,
                "last": 7.00784764362898e-7,
                "maximum": 7.00784764362898e-7,
                "minimum": -5.205843333266643e-7,
                "negative": -2.6029216666333215e-8,
                "positive": 5.225391587291934e-7,
                "signed": 4.965099420628602e-7
              },
              "pressure_jerk.p0_t": {
                "initial": -1.868527317012036e-7,
                "last": 1.1536035031111537e-7,
                "maximum": 1.1536035031111537e-7,
                "minimum": -1.868527317012036e-7,
                "negative": -3.8116145449285895e-8,
                "positive": 3.40388870057447e-8,
                "signed": -4.077258443541195e-9
              },
              "pressure_jerk.pw_t": {
                "initial": -3.500358975189703e-7,
                "last": 4.6474409023549367e-7,
                "maximum": 4.6474409023549367e-7,
                "minimum": -3.500358975189703e-7,
                "negative": -6.914712799120054e-8,
                "positive": 1.2742649889958176e-7,
                "signed": 5.827937090838123e-8
              },
              "pw": {
                "initial": 0.0000014207662322450175,
                "last": 0.0000014790810761750488,
                "maximum": 0.0000014790810761750488,
                "minimum": 0.0000013520067365454547,
                "negative": 0,
                "positive": 0.0000012481158701728287,
                "signed": 0.0000012481158701728287
              },
              "viscous_mean_return": {
                "initial": -6.817012390626885e-8,
                "last": 2.977867624250533e-7,
                "maximum": 2.977867624250533e-7,
                "minimum": -6.817012390626885e-8,
                "negative": -6.33874931159681e-9,
                "positive": 1.0090016497937487e-7,
                "signed": 9.456141566777806e-8
              },
              "x": {
                "initial": -0.004985345759641422,
                "last": 0.01615350954755717,
                "maximum": 0.01615350954755717,
                "minimum": -0.004985345759641422,
                "negative": -0.0004632449014611314,
                "positive": 0.006204750773643105,
                "signed": 0.005741505872181973
              },
              "xprime": {
                "initial": 0.027530841493711357,
                "last": 0.01672143885390666,
                "maximum": 0.027530841493711357,
                "minimum": 0.01672143885390666,
                "negative": 0,
                "positive": 0.021135057230089172,
                "signed": 0.021135057230089172
              },
              "z_e": {
                "initial": 0.000001364072216685451,
                "last": 0.0000013794627468828619,
                "maximum": 0.0000013794627468828619,
                "minimum": 0.0000012937709500236816,
                "negative": 0,
                "positive": 0.0000011888454665555915,
                "signed": 0.0000011888454665555915
              },
              "z_eprime": {
                "initial": -3.440176088338723e-7,
                "last": 3.082605024106037e-7,
                "maximum": 3.082605024106037e-7,
                "minimum": -3.440176088338723e-7,
                "negative": -7.044397477017384e-8,
                "positive": 8.57401055456833e-8,
                "signed": 1.5296130775509457e-8
              }
            },
            "nu": 0.000001566223329800544,
            "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
            "viscosity_jets": false
          },
          "events": {
            "P": [],
            "Pprime": [],
            "Zprime": [],
            "K": [
              [
                0.15,
                0.2,
                -0.0019342074277657298,
                0.0009075853820909638
              ]
            ],
            "Kprime": [],
            "Cp": [
              [
                0.15,
                0.2,
                -0.001945100533061542,
                0.000896621117475675
              ]
            ],
            "Cpprime": [],
            "Bprime": [
              [
                0.15,
                0.2,
                -0.0040370427006547124,
                0.0020042806972990564
              ]
            ]
          },
          "pressure_jerk_events": {
            "p0_t": [
              [
                0.4,
                0.45,
                -6.717905279326746e-9,
                1.2509980634255493e-8
              ]
            ],
            "pw_t": [
              [
                0.35000000000000003,
                0.4,
                -3.227169135024464e-8,
                1.6756970179699707e-8
              ]
            ]
          },
          "last": {
            "A": 1.96137386003496,
            "A_prime": 1.9136909817473695,
            "B": 2.9958483377929674,
            "B_prod": 1.2388731879110755,
            "Be": 2.1616326748786814,
            "Beprime": 0.0698068510060703,
            "Beprime_error": -4.163336342344337e-17,
            "Bprime": 0.07434290528240786,
            "Bprime_error": 1.3877787807814457e-17,
            "C0": 0.8342156629142863,
            "C0prime": 0.004536054276337562,
            "Cp": 0.03490321123654414,
            "Cpprime": 0.03726369354138465,
            "Cpprime_identity_error": -1.8041124150158794e-16,
            "Cpprime_terms": {
              "mean_drift": -0.026208230374369118,
              "positive_covariance": 0.015031644610925066,
              "pressure": 0.0000014790810761750488,
              "q2": 0.0484388586950829,
              "viscous_directional": -5.8471330192265687e-8
            },
            "Db": 3.7509586315588024,
            "Dbprime": 2.3648478004766256,
            "I": 1.7742495853232527,
            "Iprime": 1.4840992135255173,
            "J_e": 8.707090121283845e-7,
            "K": 0.03491795405196432,
            "Kprime": 0.03727323423180202,
            "Kprime_error": -1.8041124150158794e-16,
            "Kprime_terms": null,
            "P": 0.2310092338765142,
            "P_negative": -0.0000032135629377592754,
            "P_positive": 0.23101244743945196,
            "Pprime": 0.2548706019849656,
            "Qgeom": 0.041825656619535044,
            "Qmin": 0.017619543232656156,
            "RK_viscous": 0.000014842952843902024,
            "Rg": 0.05036638811882339,
            "Rg_covariance": 0.015031644610925066,
            "Rg_weighted": 0.03533474350789832,
            "Rgeom": 0.1951726807297454,
            "Rgeom_covariance": 0.0069538385432523575,
            "Rgeom_weighted": 0.18821884218649304,
            "U": 1.0067226382478744,
            "Uprime": -0.000003854789821731317,
            "Vp_nu": -5.746198038808226e-7,
            "Vs_over_Z": 0.17187252029816327,
            "Z": 1.2306003072179261,
            "Zprime": 0.46201232385403224,
            "centered_stretching_covariance": [
              [
                0.14298662207410728,
                -0.0006119220254310973,
                7.968707717072671e-8
              ],
              [
                -0.0006119220254310973,
                0.014568093264726429,
                -0.000012781496305819494
              ],
              [
                7.968707717072671e-8,
                -0.000012781496305819494,
                0.014317804959329572
              ]
            ],
            "centered_stretching_covariance_eigenvalues": [
              0.014317146359446224,
              0.014565836085347714,
              0.14298953785336938
            ],
            "centered_stretching_rank1_fraction": 0.8319511321839703,
            "de": 0.0000033605498977678645,
            "density": {
              "omega_grid_max": 1.700702378990523,
              "rho_grid_max": 2.3503883144991065,
              "rho_mass_above": {
                "1": 0.6759673618173933,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_above": {
                "1": 0.4481336805555556,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_quantiles": {
                "50": 0.9191897464945542,
                "90": 1.8107465820401285,
                "99": 2.1571369699315786,
                "99.9": 2.33182756360114
              },
              "scale_c": 1.2223826707221903,
              "scale_m": 1.5938350157486363,
              "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
            },
            "diag_grid": 192,
            "field_file": "state_000900.npz",
            "field_sha": "48ad52b30af524937005a4ac254f440be6c402fe300163594aaa7595bf821dd5",
            "geom_direct": 0.1533549932871402,
            "geom_identity_error": 0,
            "geom_net": 0.1533549932871402,
            "geom_viscous": 0.000006589714182963414,
            "k": 0.18771827097074456,
            "native_omitted_N_H2_relative": 8.761969665985812e-13,
            "p": 0.18772076727233009,
            "p0": 6.95220186449665e-7,
            "p_plus_x": 0.20387427681988726,
            "pb": 0.000003561855316150398,
            "pfield_zero_mass": 0,
            "physical_viscous_stock": 0.000014742815420180873,
            "physical_viscous_stock_prime": 0.000009540690417361059,
            "pprime": 0.13663355443323352,
            "pressure_in_negative_stretch": -5.564577913232972e-9,
            "pressure_in_positive_stretch": 7.00784764362898e-7,
            "pressure_jerk": {
              "p0_t": 1.1536035031111537e-7,
              "p0_t_error": null,
              "pw_t": 4.6474409023549367e-7,
              "pw_t_error": null
            },
            "pw": 0.0000014790810761750488,
            "t": 0.9,
            "viscous_mean_return": 2.977867624250533e-7,
            "vorticity_q2": 0.2548716069115314,
            "x": 0.01615350954755717,
            "xprime": 0.01672143885390666,
            "z_e": 0.0000013794627468828619,
            "z_eprime": 3.082605024106037e-7
          }
        }
      }
    },
    "verdict": {
      "scope": "Actual periodic finite Galerkin frozen full field model verdict. No continuum remainder or inference from a finite smooth viscosity limit.",
      "level": "nu0",
      "lanes": {
        "N80-primary": [
          {
            "t": 0.6,
            "actual_separation": 0.0000075042583267232206,
            "first_model_error": 1.409320926177071e-10,
            "second_model_error": 3.406224690074091e-15,
            "model_difference": 1.4093441566579754e-10,
            "actual_Pprime": 0.2548715544135496,
            "actual_Kprime": 0.04810816584491691,
            "actual_geometry": 0.2123933719349885
          },
          {
            "t": 0.65,
            "actual_separation": 0.000008131576181145661,
            "first_model_error": 1.7073250078678575e-10,
            "second_model_error": 4.1355288687335136e-15,
            "model_difference": 1.707356906115755e-10,
            "actual_Pprime": 0.25487140318383855,
            "actual_Kprime": 0.046613498186773086,
            "actual_geometry": 0.20304663558401373
          },
          {
            "t": 0.7000000000000001,
            "actual_separation": 0.0000087600654453098,
            "first_model_error": 2.0458888940214286e-10,
            "second_model_error": 5.13511705677702e-15,
            "model_difference": 2.0459318745528853e-10,
            "actual_Pprime": 0.2548712498898287,
            "actual_Kprime": 0.04499219529181235,
            "actual_geometry": 0.19340970248423023
          },
          {
            "t": 0.75,
            "actual_separation": 0.00000939010539110603,
            "first_model_error": 2.4284666580479124e-10,
            "second_model_error": 6.516919713070368e-15,
            "model_difference": 2.428523465220096e-10,
            "actual_Pprime": 0.25487109383070694,
            "actual_Kprime": 0.04324315564647088,
            "actual_geometry": 0.18355396259820575
          },
          {
            "t": 0.8,
            "actual_separation": 0.00001002213904122391,
            "first_model_error": 2.858659221874297e-10,
            "second_model_error": 8.214061896453552e-15,
            "model_difference": 2.858733291158045e-10,
            "actual_Pprime": 0.25487093430089947,
            "actual_Kprime": 0.04136895398046496,
            "actual_geometry": 0.17354892157902962
          },
          {
            "t": 0.85,
            "actual_separation": 0.00001065667263130362,
            "first_model_error": 3.340207230071305e-10,
            "second_model_error": 1.043399316332543e-14,
            "model_difference": 3.340302675126732e-10,
            "actual_Pprime": 0.25487077059037566,
            "actual_Kprime": 0.03937579078895651,
            "actual_geometry": 0.16346143146174344
          },
          {
            "t": 0.9,
            "actual_separation": 0.000011294273467792216,
            "first_model_error": 3.876985692847993e-10,
            "second_model_error": 1.3154428776730068e-14,
            "model_difference": 3.8771073665083916e-10,
            "actual_Pprime": 0.2548706019849657,
            "actual_Kprime": 0.037273234231801664,
            "actual_geometry": 0.15335499328714025
          }
        ],
        "N80-half": [
          {
            "t": 0.6,
            "actual_separation": 0.00000750425832746672,
            "first_model_error": 1.4093191742966784e-10,
            "second_model_error": 8.91581800474104e-15,
            "model_difference": 1.4093441566579506e-10,
            "actual_Pprime": 0.25487155441354586,
            "actual_Kprime": 0.048108165844913904,
            "actual_geometry": 0.2123933719349846
          },
          {
            "t": 0.65,
            "actual_separation": 0.00000813157618203871,
            "first_model_error": 1.7073226084912902e-10,
            "second_model_error": 8.929072408054045e-15,
            "model_difference": 1.7073569061157206e-10,
            "actual_Pprime": 0.2548714031838354,
            "actual_Kprime": 0.046613498186770394,
            "actual_geometry": 0.20304663558401023
          },
          {
            "t": 0.7000000000000001,
            "actual_separation": 0.000008760065446662105,
            "first_model_error": 2.0458859349447712e-10,
            "second_model_error": 1.20934316150222e-14,
            "model_difference": 2.0459318745528403e-10,
            "actual_Pprime": 0.25487124988982274,
            "actual_Kprime": 0.04499219529180907,
            "actual_geometry": 0.1934097024842254
          },
          {
            "t": 0.75,
            "actual_separation": 0.000009390105392788899,
            "first_model_error": 2.4284630367817595e-10,
            "second_model_error": 1.4169148152011393e-14,
            "model_difference": 2.42852346522105e-10,
            "actual_Pprime": 0.2548710938307003,
            "actual_Kprime": 0.04324315564646756,
            "actual_geometry": 0.1835539625982006
          },
          {
            "t": 0.8,
            "actual_separation": 0.000010022139043062659,
            "first_model_error": 2.8586550079575155e-10,
            "second_model_error": 1.503230583288124e-14,
            "model_difference": 2.8587332911579745e-10,
            "actual_Pprime": 0.2548709343008929,
            "actual_Kprime": 0.041368953980461996,
            "actual_geometry": 0.17354892157902482
          },
          {
            "t": 0.85,
            "actual_separation": 0.000010656672633288922,
            "first_model_error": 3.3402021501528054e-10,
            "second_model_error": 1.6849615013477164e-14,
            "model_difference": 3.340302675126655e-10,
            "actual_Pprime": 0.2548707705903692,
            "actual_Kprime": 0.03937579078895376,
            "actual_geometry": 0.16346143146173903
          },
          {
            "t": 0.9,
            "actual_separation": 0.00001129427347003837,
            "first_model_error": 3.876980147871932e-10,
            "second_model_error": 1.9223314002790733e-14,
            "model_difference": 3.8771073665082794e-10,
            "actual_Pprime": 0.2548706019849597,
            "actual_Kprime": 0.03727323423179944,
            "actual_geometry": 0.15335499328713634
          }
        ],
        "N96-spatial": [
          {
            "t": 0.6,
            "actual_separation": 0.000007504258326713918,
            "first_model_error": 1.4093210718341187e-10,
            "second_model_error": 4.150745220042317e-15,
            "model_difference": 1.4093441566579754e-10,
            "actual_Pprime": 0.2548715544135495,
            "actual_Kprime": 0.04810816584491607,
            "actual_geometry": 0.21239337193498845
          },
          {
            "t": 0.65,
            "actual_separation": 0.000008131576181151687,
            "first_model_error": 1.7073250858408346e-10,
            "second_model_error": 4.8114837554579124e-15,
            "model_difference": 1.7073569061157547e-10,
            "actual_Pprime": 0.25487140318383844,
            "actual_Kprime": 0.046613498186772906,
            "actual_geometry": 0.20304663558401373
          },
          {
            "t": 0.7000000000000001,
            "actual_separation": 0.000008760065445323376,
            "first_model_error": 2.0458889482475572e-10,
            "second_model_error": 5.748481502345773e-15,
            "model_difference": 2.0459318745528858e-10,
            "actual_Pprime": 0.2548712498898286,
            "actual_Kprime": 0.04499219529181301,
            "actual_geometry": 0.19340970248423026
          },
          {
            "t": 0.75,
            "actual_separation": 0.000009390105391125938,
            "first_model_error": 2.428466749158546e-10,
            "second_model_error": 7.045827261857655e-15,
            "model_difference": 2.428523465220096e-10,
            "actual_Pprime": 0.25487109383070683,
            "actual_Kprime": 0.04324315564647077,
            "actual_geometry": 0.1835539625982057
          },
          {
            "t": 0.8,
            "actual_separation": 0.000010022139041244486,
            "first_model_error": 2.858659306884786e-10,
            "second_model_error": 8.662926042974425e-15,
            "model_difference": 2.8587332911580453e-10,
            "actual_Pprime": 0.25487093430089935,
            "actual_Kprime": 0.041368953980464224,
            "actual_geometry": 0.17354892157902957
          },
          {
            "t": 0.85,
            "actual_separation": 0.000010656672631330458,
            "first_model_error": 3.340207265250889e-10,
            "second_model_error": 1.0812024222008459e-14,
            "model_difference": 3.340302675126732e-10,
            "actual_Pprime": 0.2548707705903756,
            "actual_Kprime": 0.039375790788956394,
            "actual_geometry": 0.1634614314617435
          },
          {
            "t": 0.9,
            "actual_separation": 0.000011294273467817363,
            "first_model_error": 3.876985751756419e-10,
            "second_model_error": 1.345979946742054e-14,
            "model_difference": 3.877107366508392e-10,
            "actual_Pprime": 0.2548706019849656,
            "actual_Kprime": 0.03727323423180202,
            "actual_geometry": 0.1533549932871402
          }
        ]
      }
    }
  },
  "quarter": {
    "matched": {
      "scope": "Independent finite periodic numerical high-resolution histories from same frozen original datum, not reset of earlier lanes; old N64 .60 prefix verified. Same RK tangent jets at ν=0 only, relative numerical H2 gates for v,a,b. No continuum regularity or exact reversal-time claim.",
      "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
      "nu": 3.91555832450136e-7,
      "jets": false,
      "controls": {
        "N80-half": {
          "uh": {
            "max": 1.5956696623675746e-12,
            "last": 1.5956696623675746e-12
          }
        },
        "N96-spatial": {
          "uh": {
            "max": 1.1286151206365273e-12,
            "last": 1.1286151206365273e-12
          }
        }
      },
      "old_N64_prefix": {
        "times": [
          0,
          0.05,
          0.1,
          0.15,
          0.2,
          0.25,
          0.3,
          0.35,
          0.4,
          0.45,
          0.5,
          0.55,
          0.6
        ],
        "relative": [
          0,
          9.470171352138938e-16,
          1.7607676008164644e-15,
          2.4453012994357774e-15,
          2.9480693566678203e-15,
          3.642525597270537e-15,
          7.443740031200387e-15,
          2.0307210032029272e-14,
          4.896046383272606e-14,
          1.0230010035738641e-13,
          2.1675266006233933e-13,
          5.890866403138411e-13,
          1.9295500407583973e-12
        ],
        "max": 1.9295500407583973e-12
      },
      "gate": {
        "temporal": true,
        "spatial": true,
        "old_N64_prefix": true
      },
      "lanes": {
        "N80-primary": {
          "summary": {
            "K": 26,
            "N": 80,
            "T": 0.9,
            "T0": 0,
            "dt": 0.001,
            "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
            "gates": {
              "U_relative_max": 7.641579909537935e-7,
              "energy_balance_residual": 3.8366772709665044e-14,
              "max_H2_edge": 4.4395351220398125e-23,
              "max_cfl": 0.018300619299744105,
              "periodic_small_Z_gate_sampled": null
            },
            "integrals": {
              "A": {
                "initial": 1.208745546890901,
                "last": 1.961388382163338,
                "maximum": 1.961388382163338,
                "minimum": 1.208745546890901,
                "negative": 0,
                "positive": 1.301757324607767,
                "signed": 1.301757324607767
              },
              "A_prime": {
                "initial": 0.002701815004166233,
                "last": 1.9137213579009151,
                "maximum": 1.9137213579009151,
                "minimum": 0.002701815004166233,
                "negative": 0,
                "positive": 0.7529815626196575,
                "signed": 0.7529815626196575
              },
              "B": {
                "initial": 2.969528938393466,
                "last": 2.9958479788146066,
                "maximum": 2.9958479788146066,
                "minimum": 2.9674897824026067,
                "negative": 0,
                "positive": 2.6778333051361,
                "signed": 2.6778333051361
              },
              "B_endpoint_error": 0.0000095555481436152,
              "B_prod": {
                "initial": 1.0281022430196007,
                "last": 1.2388797377018117,
                "maximum": 1.2388797377018117,
                "minimum": 1.0281022430196007,
                "negative": 0,
                "positive": 0.989062830393762,
                "signed": 0.989062830393762
              },
              "Be": {
                "initial": 2.1369641981183216,
                "last": 2.161632350226064,
                "maximum": 2.161632350226064,
                "minimum": 2.135027254249792,
                "negative": 0,
                "positive": 1.9281746088532032,
                "signed": 1.9281746088532032
              },
              "Beprime": {
                "initial": -0.021328579466068084,
                "last": 0.06980656277135888,
                "maximum": 0.06980656277135888,
                "minimum": -0.021328579466068084,
                "negative": -0.0019828076271667496,
                "positive": 0.026641928275975276,
                "signed": 0.024659120648808524
              },
              "Beprime_error": {
                "initial": 1.294103713078698e-15,
                "last": 2.0816681711721685e-16,
                "maximum": 1.8149544367407344e-15,
                "minimum": -1.7121720707891086e-15,
                "negative": -3.2122741966400517e-16,
                "positive": 3.0339229392661877e-16,
                "signed": -1.7835125737386468e-17
              },
              "Bprime": {
                "initial": -0.022569796766143613,
                "last": 0.0743425822138826,
                "maximum": 0.0743425822138826,
                "minimum": -0.022569796766143613,
                "negative": -0.0020903368817135094,
                "positive": 0.028399821754710532,
                "signed": 0.026309484872997023
              },
              "Bprime_error": {
                "initial": 1.8932772016810873e-14,
                "last": 2.192690473634684e-15,
                "maximum": 2.1643277448024634e-14,
                "minimum": -2.046626756957437e-14,
                "negative": -4.158045435742608e-15,
                "positive": 3.8003020869092906e-15,
                "signed": -3.577433488333162e-16
              },
              "Cp": {
                "initial": -0.010664334835051973,
                "last": 0.03490322781684719,
                "maximum": 0.03490322781684719,
                "minimum": -0.010664334835051973,
                "negative": -0.0009914125005217453,
                "positive": 0.01332092145488022,
                "signed": 0.012329508954358475
              },
              "Cpprime": {
                "initial": 0.05893896329313288,
                "last": 0.03726381195221135,
                "maximum": 0.05893896329313288,
                "minimum": 0.03726381195221135,
                "negative": 0,
                "positive": 0.045560439210419135,
                "signed": 0.045560439210419135
              },
              "Cpprime.mean_drift": {
                "initial": 0.00006785281554694951,
                "last": -0.02620828659094513,
                "maximum": 0.0005105788629853743,
                "minimum": -0.02620828659094513,
                "negative": -0.007802293431022664,
                "positive": 0.00006404806517323532,
                "signed": -0.007738245365849429
              },
              "Cpprime.positive_covariance": {
                "initial": 0.003953633677443509,
                "last": 0.015031674290165655,
                "maximum": 0.015031674290165655,
                "minimum": 0.0024891680535728497,
                "negative": 0,
                "positive": 0.006111325475956602,
                "signed": 0.006111325475956602
              },
              "Cpprime.pressure": {
                "initial": 0.000001420766232245018,
                "last": 0.0000014790929711255273,
                "maximum": 0.0000014790929711255273,
                "minimum": 0.0000013520099964231262,
                "negative": 0,
                "positive": 0.0000012481199160773754,
                "signed": 0.0000012481199160773754
              },
              "Cpprime.q2": {
                "initial": 0.054916015450003415,
                "last": 0.048438959777932486,
                "maximum": 0.054916015450003415,
                "minimum": 0.048438959777932486,
                "negative": 0,
                "positive": 0.04718609971445705,
                "signed": 0.04718609971445705
              },
              "Cpprime.viscous_directional": {
                "initial": 4.0583906573825406e-8,
                "last": -1.4617912522759545e-8,
                "maximum": 4.0583906573825406e-8,
                "minimum": -1.4617912522759545e-8,
                "negative": -1.6903491139138888e-9,
                "positive": 1.2956287910489616e-8,
                "signed": 1.1265938796575725e-8
              },
              "Cpprime_identity_error": {
                "initial": 1.8735013540549517e-16,
                "last": -2.636779683484747e-16,
                "maximum": 1.4085954624931674e-15,
                "minimum": -1.3461454173580023e-15,
                "negative": -2.75474087985117e-16,
                "positive": 3.1519925558498583e-16,
                "signed": 3.9725167599868837e-17
              },
              "Db": {
                "initial": 2.78248984993558,
                "last": 3.750971764954458,
                "maximum": 3.750971764954458,
                "minimum": 2.779030234317541,
                "negative": 0,
                "positive": 2.773706785062355,
                "signed": 2.773706785062355
              },
              "Dbprime": {
                "initial": -0.13704533785649745,
                "last": 2.3648658281474892,
                "maximum": 2.3648658281474892,
                "minimum": -0.13704533785649745,
                "negative": -0.0035108600037396316,
                "positive": 0.9720808798854601,
                "signed": 0.9685700198817205
              },
              "I": {
                "initial": 1.2341933079026735,
                "last": 1.7742530000592993,
                "maximum": 1.7742530000592993,
                "minimum": 1.2313482812513308,
                "negative": 0,
                "positive": 1.2508785346703262,
                "signed": 1.2508785346703262
              },
              "Iprime": {
                "initial": -0.09155137669087542,
                "last": 1.4841113738096043,
                "maximum": 1.4841113738096043,
                "minimum": -0.09155137669087542,
                "negative": -0.0034115524025308836,
                "positive": 0.5437235555814551,
                "signed": 0.5403120031789242
              },
              "J_e": {
                "initial": -3.532841691414167e-7,
                "last": 8.707389676149686e-7,
                "maximum": 8.707389676149686e-7,
                "minimum": -3.532841691414167e-7,
                "negative": -4.0442574208168025e-8,
                "positive": 3.176846609654267e-7,
                "signed": 2.772420867572587e-7
              },
              "K": {
                "initial": -0.010661627477187657,
                "last": 0.0349069135345336,
                "maximum": 0.0349069135345336,
                "minimum": -0.010661627477187657,
                "negative": -0.0009909377488218998,
                "positive": 0.013323159984150503,
                "signed": 0.012332222235328604
              },
              "K_endpoint_error": 0.000007123281298086759,
              "Kprime": {
                "initial": 0.05893887994776855,
                "last": 0.03726619714634845,
                "maximum": 0.05893887994776855,
                "minimum": 0.03726619714634845,
                "negative": 0,
                "positive": 0.04556141773042317,
                "signed": 0.04556141773042317
              },
              "P": {
                "initial": 0.001624423464064568,
                "last": 0.23101031139014025,
                "maximum": 0.23101031139014025,
                "minimum": 0.001624423464064568,
                "negative": 0,
                "positive": 0.10468564773896732,
                "signed": 0.10468564773896732
              },
              "P_negative": {
                "initial": -0.018683007687010082,
                "last": -0.0000031791597301351194,
                "maximum": -0.0000031791597301351194,
                "minimum": -0.018683007687010082,
                "negative": -0.0011763247625876257,
                "positive": 0,
                "signed": -0.0011763247625876257
              },
              "P_positive": {
                "initial": 0.02030743115107465,
                "last": 0.23101349054987036,
                "maximum": 0.23101349054987036,
                "minimum": 0.02030743115107465,
                "negative": 0,
                "positive": 0.10586197250155495,
                "signed": 0.10586197250155495
              },
              "Pprime": {
                "initial": 0.25487345899886366,
                "last": 0.2548731839485259,
                "maximum": 0.25487345899886366,
                "minimum": 0.2548731332670049,
                "negative": 0,
                "positive": 0.22938588823657768,
                "signed": 0.22938588823657768
              },
              "Qgeom": {
                "initial": 0.00003644137442524909,
                "last": 0.04182353797986001,
                "maximum": 0.04182353797986001,
                "minimum": 0.00003644137442524909,
                "negative": 0,
                "positive": 0.014297648950699128,
                "signed": 0.014297648950699128
              },
              "Qmin": {
                "initial": 0.0000012650806806041375,
                "last": 0.017619602080556664,
                "maximum": 0.017619602080556664,
                "minimum": 0.0000012650806806041375,
                "negative": 0,
                "positive": 0.00617774887493906,
                "signed": 0.00617774887493906
              },
              "RK_viscous": {
                "initial": -2.4266275392562163e-8,
                "last": 0.0000037107807555770284,
                "maximum": 0.0000037107807555770284,
                "minimum": -2.4266275392562163e-8,
                "negative": -6.066568848140541e-10,
                "positive": 0.0000015655624948266307,
                "signed": 0.0000015649558379418166
              },
              "Rg": {
                "initial": 0.0589035755352204,
                "last": 0.05036649077262557,
                "maximum": 0.0589035755352204,
                "minimum": 0.05036649077262557,
                "negative": 0,
                "positive": 0.04942830250748893,
                "signed": 0.04942830250748893
              },
              "Rgeom": {
                "initial": 0.27713498359045385,
                "last": 0.19517295809703902,
                "maximum": 0.27713498359045385,
                "minimum": 0.19517295809703902,
                "negative": 0,
                "positive": 0.2215228786391527,
                "signed": 0.2215228786391527
              },
              "Rgeom_covariance": {
                "initial": 0.0018501169467063764,
                "last": 0.0069538533176530404,
                "maximum": 0.0069538533176530404,
                "minimum": 0.0011658717932607825,
                "negative": 0,
                "positive": 0.0028462668264734366,
                "signed": 0.0028462668264734366
              },
              "Rgeom_weighted": {
                "initial": 0.27528486664374746,
                "last": 0.18821910477938597,
                "maximum": 0.27528486664374746,
                "minimum": 0.18821910477938597,
                "negative": 0,
                "positive": 0.21867661181267928,
                "signed": 0.21867661181267928
              },
              "U": {
                "initial": 1.0067257154335256,
                "last": 1.0067249461360257,
                "maximum": 1.0067257154335256,
                "minimum": 1.0067249461360257,
                "negative": 0,
                "positive": 0.9060528087394649,
                "signed": 0.9060528087394649
              },
              "Uprime": {
                "initial": -7.997400353210171e-7,
                "last": -9.63700341145568e-7,
                "maximum": -7.997400353210171e-7,
                "minimum": -9.63700341145568e-7,
                "negative": -7.693723562901378e-7,
                "positive": 0,
                "signed": -7.693723562901378e-7
              },
              "Vp_nu": {
                "initial": 3.329341179920585e-10,
                "last": -1.4365468159930258e-7,
                "maximum": 3.329341179920585e-10,
                "minimum": -1.4365468159930258e-7,
                "negative": -6.650891426499956e-8,
                "positive": 8.323352949801464e-12,
                "signed": -6.650059091204976e-8
              },
              "Vs_over_Z": {
                "initial": 0.2495708458350869,
                "last": 0.17187274667701732,
                "maximum": 0.2495708458350869,
                "minimum": 0.17187274667701732,
                "negative": 0,
                "positive": 0.19844830981800987,
                "signed": 0.19844830981800987
              },
              "Z": {
                "initial": 1.02123371565697,
                "last": 1.2306039921398928,
                "maximum": 1.2306039921398928,
                "minimum": 1.02123371565697,
                "negative": 0,
                "positive": 0.9824554923406441,
                "signed": 0.9824554923406441
              },
              "Zprime": {
                "initial": 0.00324790034539147,
                "last": 0.462019086794159,
                "maximum": 0.462019086794159,
                "minimum": 0.00324790034539147,
                "negative": 0,
                "positive": 0.20937027605658887,
                "signed": 0.20937027605658887
              },
              "de": {
                "initial": 6.229060480694052e-7,
                "last": 8.401402888615439e-7,
                "maximum": 8.401402888615439e-7,
                "minimum": 6.222792446223483e-7,
                "negative": 0,
                "positive": 6.210247059390172e-7,
                "signed": 6.210247059390172e-7
              },
              "geom_direct": {
                "initial": 0.2770998782101656,
                "last": 0.1533524470155012,
                "maximum": 0.2770998782101656,
                "minimum": 0.1533524470155012,
                "negative": 0,
                "positive": 0.20722710458305574,
                "signed": 0.20722710458305574
              },
              "geom_identity_error": {
                "initial": 5.551115123125783e-17,
                "last": -2.220446049250313e-16,
                "maximum": 5.551115123125783e-16,
                "minimum": -6.661338147750939e-16,
                "negative": -1.3739009929736318e-16,
                "positive": 1.3600232051658169e-16,
                "signed": -1.3877787807814731e-18
              },
              "geom_net": {
                "initial": 0.2770998782101655,
                "last": 0.1533524470155014,
                "maximum": 0.2770998782101655,
                "minimum": 0.1533524470155014,
                "negative": 0,
                "positive": 0.20722710458305574,
                "signed": 0.20722710458305574
              },
              "geom_viscous": {
                "initial": -2.8078079741263844e-8,
                "last": 0.000001647425497589145,
                "maximum": 0.000001647425497589145,
                "minimum": -2.8078079741263844e-8,
                "negative": -7.019519935315961e-10,
                "positive": 6.86747268383347e-7,
                "signed": 6.860453163898153e-7
              },
              "native_omitted_N_H2_relative": {
                "initial": 5.647052578707902e-13,
                "last": 1.5889206635536497e-11,
                "maximum": 1.5889206635536497e-11,
                "minimum": 5.647052578707902e-13,
                "negative": 0,
                "positive": 1.536272959340191e-12,
                "signed": 1.536272959340191e-12
              },
              "p": {
                "initial": 0.00159064809471117,
                "last": 0.18772108075843089,
                "maximum": 0.18772108075843089,
                "minimum": 0.00159064809471117,
                "negative": 0,
                "positive": 0.09322377165420198,
                "signed": 0.09322377165420198
              },
              "p0": {
                "initial": 6.992196031058438e-7,
                "last": 6.952246588114566e-7,
                "maximum": 6.992196031058438e-7,
                "minimum": 6.612849407895707e-7,
                "negative": 0,
                "positive": 6.063077886314851e-7,
                "signed": 6.063077886314851e-7
              },
              "p_plus_x": {
                "initial": -0.0033984984181670646,
                "last": 0.2038694852412205,
                "maximum": 0.2038694852412205,
                "minimum": -0.0033984984181670646,
                "negative": -0.00008496246045417662,
                "positive": 0.09904643880983963,
                "signed": 0.09896147634938544
              },
              "pb": {
                "initial": 0.0000034971190779598145,
                "last": 0.000003561880360047905,
                "maximum": 0.000003561880360047905,
                "minimum": 0.000003316188628420571,
                "negative": 0,
                "positive": 0.000003052146683830875,
                "signed": 0.000003052146683830875
              },
              "physical_viscous_stock": {
                "initial": 0.000002707357864316345,
                "last": 0.0000036857176864131337,
                "maximum": 0.0000036857176864131337,
                "minimum": 0.000002706374466274648,
                "negative": 0,
                "positive": 0.0000027132809701291663,
                "signed": 0.0000027132809701291663
              },
              "physical_viscous_stock_prime": {
                "initial": -8.334536432923254e-8,
                "last": 0.0000023851941370982303,
                "maximum": 0.0000023851941370982303,
                "minimum": -8.334536432923254e-8,
                "negative": -2.0836341082308138e-9,
                "positive": 9.806036381360937e-7,
                "signed": 9.78520004027863e-7
              },
              "pprime": {
                "initial": 0.24956901522626299,
                "last": 0.13663409408588117,
                "maximum": 0.24956901522626299,
                "minimum": 0.13663409408588117,
                "negative": 0,
                "positive": 0.18609335187532944,
                "signed": 0.18609335187532944
              },
              "pressure_in_negative_stretch": {
                "initial": 7.579053524068435e-7,
                "last": -6.98069160861107e-9,
                "maximum": 0.0000011998600885696536,
                "minimum": -3.657158210360942e-8,
                "negative": -7.536276399570405e-9,
                "positive": 1.1408332159295246e-7,
                "signed": 1.0654704519338203e-7
              },
              "pressure_in_positive_stretch": {
                "initial": -5.868574930099988e-8,
                "last": 7.022053504200675e-7,
                "maximum": 7.194071397967542e-7,
                "minimum": -5.234675928945118e-7,
                "negative": -2.7640523377250587e-8,
                "positive": 5.274012668153537e-7,
                "signed": 4.997607434381032e-7
              },
              "pressure_jerk.p0_t": {
                "initial": -1.8684717270947987e-7,
                "last": 1.1536742932688012e-7,
                "maximum": 1.1536742932688012e-7,
                "minimum": -1.8684717270947987e-7,
                "negative": -3.811422406709369e-8,
                "positive": 3.404144158723833e-8,
                "signed": -4.0727824798553625e-9
              },
              "pressure_jerk.pw_t": {
                "initial": -3.500272339141919e-7,
                "last": 4.647721378914147e-7,
                "maximum": 4.647721378914147e-7,
                "minimum": -3.500272339141919e-7,
                "negative": -6.91441020100603e-8,
                "positive": 1.2743538166588908e-7,
                "signed": 5.8291279655828794e-8
              },
              "pw": {
                "initial": 0.000001420766232245018,
                "last": 0.0000014790929711255273,
                "maximum": 0.0000014790929711255273,
                "minimum": 0.0000013520099964231262,
                "negative": 0,
                "positive": 0.0000012481199160773754,
                "signed": 0.0000012481199160773754
              },
              "viscous_mean_return": {
                "initial": -1.705552394794642e-8,
                "last": 7.44234335633399e-8,
                "maximum": 7.44234335633399e-8,
                "minimum": -1.705552394794642e-8,
                "negative": -1.5869739425379098e-9,
                "positive": 2.5212859346977938e-8,
                "signed": 2.362588540444003e-8
              },
              "x": {
                "initial": -0.0049891465128782345,
                "last": 0.016148404482789605,
                "maximum": 0.016148404482789605,
                "minimum": -0.0049891465128782345,
                "negative": -0.00046391245647257775,
                "positive": 0.006201617151656035,
                "signed": 0.0057377046951834565
              },
              "xprime": {
                "initial": 0.027530862983902584,
                "last": 0.01671835292962001,
                "maximum": 0.027530862983902584,
                "minimum": 0.01671835292962001,
                "negative": 0,
                "positive": 0.021133752707726255,
                "signed": 0.021133752707726255
              },
              "z_e": {
                "initial": 0.000001364072216685452,
                "last": 0.0000013794728247730935,
                "maximum": 0.0000013794728247730935,
                "minimum": 0.0000012937743316095435,
                "negative": 0,
                "positive": 0.0000011888492857631637,
                "signed": 0.0000011888492857631637
              },
              "z_eprime": {
                "initial": -3.4400791148458995e-7,
                "last": 3.0828049583396487e-7,
                "maximum": 3.0828049583396487e-7,
                "minimum": -3.4400791148458995e-7,
                "negative": -7.04403690977054e-8,
                "positive": 8.574658748429866e-8,
                "signed": 1.5306218386593263e-8
              }
            },
            "nu": 3.91555832450136e-7,
            "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
            "viscosity_jets": false
          },
          "events": {
            "P": [],
            "Pprime": [],
            "Zprime": [],
            "K": [
              [
                0.15,
                0.2,
                -0.0019423907029047162,
                0.0008993461800765162
              ]
            ],
            "Kprime": [],
            "Cp": [
              [
                0.15,
                0.2,
                -0.0019451139812095728,
                0.0008966051112794702
              ]
            ],
            "Cpprime": [],
            "Bprime": [
              [
                0.15,
                0.2,
                -0.004037422540684408,
                0.0020038826036701883
              ]
            ]
          },
          "pressure_jerk_events": {
            "p0_t": [
              [
                0.4,
                0.45,
                -6.71372868589344e-9,
                1.2514254873190094e-8
              ]
            ],
            "pw_t": [
              [
                0.35000000000000003,
                0.4,
                -3.226286299012926e-8,
                1.6766572957876985e-8
              ]
            ]
          },
          "last": {
            "A": 1.961388382163338,
            "A_prime": 1.9137213579009151,
            "B": 2.9958479788146066,
            "B_prod": 1.2388797377018117,
            "Be": 2.161632350226064,
            "Beprime": 0.06980656277135888,
            "Beprime_error": 2.0816681711721685e-16,
            "Bprime": 0.0743425822138826,
            "Bprime_error": 2.192690473634684e-15,
            "C0": 0.8342156285885419,
            "C0prime": 0.004536019442523714,
            "Cp": 0.03490322781684719,
            "Cpprime": 0.03726381195221135,
            "Cpprime_identity_error": -2.636779683484747e-16,
            "Cpprime_terms": {
              "mean_drift": -0.02620828659094513,
              "positive_covariance": 0.015031674290165655,
              "pressure": 0.0000014790929711255273,
              "q2": 0.048438959777932486,
              "viscous_directional": -1.4617912522759545e-8
            },
            "Db": 3.750971764954458,
            "Dbprime": 2.3648658281474892,
            "I": 1.7742530000592993,
            "Iprime": 1.4841113738096043,
            "J_e": 8.707389676149686e-7,
            "K": 0.0349069135345336,
            "Kprime": 0.03726619714634845,
            "Kprime_error": -2.636779683484747e-16,
            "Kprime_terms": null,
            "P": 0.23101031139014025,
            "P_negative": -0.0000031791597301351194,
            "P_positive": 0.23101349054987036,
            "Pprime": 0.2548731839485259,
            "Qgeom": 0.04182353797986001,
            "Qmin": 0.017619602080556664,
            "RK_viscous": 0.0000037107807555770284,
            "Rg": 0.05036649077262557,
            "Rg_covariance": 0.015031674290165655,
            "Rg_weighted": 0.03533481648245991,
            "Rgeom": 0.19517295809703902,
            "Rgeom_covariance": 0.0069538533176530404,
            "Rgeom_weighted": 0.18821910477938597,
            "U": 1.0067249461360257,
            "Uprime": -9.63700341145568e-7,
            "Vp_nu": -1.4365468159930258e-7,
            "Vs_over_Z": 0.17187274667701732,
            "Z": 1.2306039921398928,
            "Zprime": 0.462019086794159,
            "centered_stretching_covariance": [
              [
                0.14298677040598187,
                -0.0006119243414249111,
                7.968729436325466e-8
              ],
              [
                -0.0006119243414249111,
                0.014568136091117193,
                -0.000012781528979285901
              ],
              [
                7.968729436325466e-8,
                -0.000012781528979285901,
                0.014317840179918247
              ]
            ],
            "centered_stretching_covariance_eigenvalues": [
              0.01431718159676652,
              0.01456587887533156,
              0.14298968620491925
            ],
            "centered_stretching_rank1_fraction": 0.8319508995432824,
            "de": 8.401402888615439e-7,
            "density": {
              "omega_grid_max": 1.700705350548779,
              "rho_grid_max": 2.350389489924914,
              "rho_mass_above": {
                "1": 0.676428859513761,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_above": {
                "1": 0.44859375,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_quantiles": {
                "50": 0.9193281684130629,
                "90": 1.8105351422628575,
                "99": 2.1565026379886763,
                "99.9": 2.3276385493125975
              },
              "scale_c": 1.2223835287514742,
              "scale_m": 1.593842043980929,
              "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
            },
            "diag_grid": 160,
            "field_file": "state_000900.npz",
            "field_sha": "e5fa7afba85329ceb87e3986a349ee8373a37b5f9473606087ef2f5f0e412c9a",
            "geom_direct": 0.1533524470155012,
            "geom_identity_error": -2.220446049250313e-16,
            "geom_net": 0.1533524470155014,
            "geom_viscous": 0.000001647425497589145,
            "k": 0.18772045668028256,
            "native_omitted_N_H2_relative": 1.5889206635536497e-11,
            "p": 0.18772108075843089,
            "p0": 6.952246588114566e-7,
            "p_plus_x": 0.2038694852412205,
            "pb": 0.000003561880360047905,
            "pfield_zero_mass": 0,
            "physical_viscous_stock": 0.0000036857176864131337,
            "physical_viscous_stock_prime": 0.0000023851941370982303,
            "pprime": 0.13663409408588117,
            "pressure_in_negative_stretch": -6.98069160861107e-9,
            "pressure_in_positive_stretch": 7.022053504200675e-7,
            "pressure_jerk": {
              "p0_t": 1.1536742932688012e-7,
              "p0_t_error": null,
              "pw_t": 4.647721378914147e-7,
              "pw_t_error": null
            },
            "pw": 0.0000014790929711255273,
            "t": 0.9,
            "viscous_mean_return": 7.44234335633399e-8,
            "vorticity_q2": 0.2548727935212848,
            "x": 0.016148404482789605,
            "xprime": 0.01671835292962001,
            "z_e": 0.0000013794728247730935,
            "z_eprime": 3.0828049583396487e-7
          }
        },
        "N80-half": {
          "summary": {
            "K": 26,
            "N": 80,
            "T": 0.9,
            "T0": 0,
            "dt": 0.0005,
            "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
            "gates": {
              "U_relative_max": 7.641580167594508e-7,
              "energy_balance_residual": -1.0066780431473822e-14,
              "max_H2_edge": 4.439535530143302e-23,
              "max_cfl": 0.009150309649872035,
              "periodic_small_Z_gate_sampled": null
            },
            "integrals": {
              "A": {
                "initial": 1.208745546890901,
                "last": 1.9613883821633806,
                "maximum": 1.9613883821633806,
                "minimum": 1.208745546890901,
                "negative": 0,
                "positive": 1.3017573246077694,
                "signed": 1.3017573246077694
              },
              "A_prime": {
                "initial": 0.002701815004166233,
                "last": 1.913721357900919,
                "maximum": 1.913721357900919,
                "minimum": 0.002701815004166233,
                "negative": 0,
                "positive": 0.7529815626196678,
                "signed": 0.7529815626196678
              },
              "B": {
                "initial": 2.969528938393466,
                "last": 2.9958479788146324,
                "maximum": 2.9958479788146324,
                "minimum": 2.967489782402613,
                "negative": 0,
                "positive": 2.6778333051361134,
                "signed": 2.6778333051361134
              },
              "B_endpoint_error": 0.000009555548173733469,
              "B_prod": {
                "initial": 1.0281022430196007,
                "last": 1.2388797377017478,
                "maximum": 1.2388797377017478,
                "minimum": 1.0281022430196007,
                "negative": 0,
                "positive": 0.9890628303937166,
                "signed": 0.9890628303937166
              },
              "Be": {
                "initial": 2.1369641981183216,
                "last": 2.1616323502260864,
                "maximum": 2.1616323502260864,
                "minimum": 2.1350272542497977,
                "negative": 0,
                "positive": 1.9281746088532148,
                "signed": 1.9281746088532148
              },
              "Beprime": {
                "initial": -0.021328579466068084,
                "last": 0.06980656277134764,
                "maximum": 0.06980656277134764,
                "minimum": -0.021328579466068084,
                "negative": -0.001982807627166769,
                "positive": 0.026641928275971286,
                "signed": 0.024659120648804517
              },
              "Beprime_error": {
                "initial": 1.294103713078698e-15,
                "last": -1.1102230246251565e-16,
                "maximum": 1.7061005386231898e-15,
                "minimum": -1.6878859421254333e-15,
                "negative": -3.057450126409122e-16,
                "positive": 2.540936211437029e-16,
                "signed": -5.1651391497209386e-17
              },
              "Bprime": {
                "initial": -0.022569796766143613,
                "last": 0.07434258221387041,
                "maximum": 0.07434258221387041,
                "minimum": -0.022569796766143613,
                "negative": -0.0020903368817135346,
                "positive": 0.0283998217547062,
                "signed": 0.026309484872992662
              },
              "Bprime_error": {
                "initial": 1.8932772016810873e-14,
                "last": 1.762479051592436e-15,
                "maximum": 2.1518377357754304e-14,
                "minimum": -2.0559942637277118e-14,
                "negative": -4.123090757701675e-15,
                "positive": 3.7365509991671445e-15,
                "signed": -3.865397585345312e-16
              },
              "Cp": {
                "initial": -0.010664334835051973,
                "last": 0.03490322781684173,
                "maximum": 0.03490322781684173,
                "minimum": -0.010664334835051973,
                "negative": -0.0009914125005217533,
                "positive": 0.013320921454878239,
                "signed": 0.012329508954356486
              },
              "Cpprime": {
                "initial": 0.05893896329313288,
                "last": 0.03726381195220874,
                "maximum": 0.05893896329313288,
                "minimum": 0.03726381195220874,
                "negative": 0,
                "positive": 0.04556043921041626,
                "signed": 0.04556043921041626
              },
              "Cpprime.mean_drift": {
                "initial": 0.00006785281554694951,
                "last": -0.026208286590940603,
                "maximum": 0.0005105788629853797,
                "minimum": -0.026208286590940603,
                "negative": -0.0078022934310213714,
                "positive": 0.00006404806517323665,
                "signed": -0.007738245365848135
              },
              "Cpprime.positive_covariance": {
                "initial": 0.003953633677443509,
                "last": 0.015031674290164799,
                "maximum": 0.015031674290164799,
                "minimum": 0.002489168053572804,
                "negative": 0,
                "positive": 0.006111325475956281,
                "signed": 0.006111325475956281
              },
              "Cpprime.pressure": {
                "initial": 0.000001420766232245018,
                "last": 0.0000014790929711254606,
                "maximum": 0.0000014790929711254606,
                "minimum": 0.0000013520099964230876,
                "negative": 0,
                "positive": 0.0000012481199160773405,
                "signed": 0.0000012481199160773405
              },
              "Cpprime.q2": {
                "initial": 0.054916015450003415,
                "last": 0.04843895977792636,
                "maximum": 0.054916015450003415,
                "minimum": 0.04843895977792636,
                "negative": 0,
                "positive": 0.04718609971445319,
                "signed": 0.04718609971445319
              },
              "Cpprime.viscous_directional": {
                "initial": 4.0583906573825406e-8,
                "last": -1.461791252269436e-8,
                "maximum": 4.0583906573825406e-8,
                "minimum": -1.461791252269436e-8,
                "negative": -1.6903491139011116e-9,
                "positive": 1.2956287910503368e-8,
                "signed": 1.1265938796602256e-8
              },
              "Cpprime_identity_error": {
                "initial": 1.8735013540549517e-16,
                "last": -4.163336342344337e-16,
                "maximum": 1.2836953722228372e-15,
                "minimum": -1.4432899320127035e-15,
                "negative": -2.6367796834847473e-16,
                "positive": 3.0548480411951567e-16,
                "signed": 4.180683577104098e-17
              },
              "Db": {
                "initial": 2.78248984993558,
                "last": 3.750971764954521,
                "maximum": 3.750971764954521,
                "minimum": 2.7790302343175437,
                "negative": 0,
                "positive": 2.7737067850623887,
                "signed": 2.7737067850623887
              },
              "Dbprime": {
                "initial": -0.13704533785649745,
                "last": 2.364865828147399,
                "maximum": 2.364865828147399,
                "minimum": -0.13704533785649745,
                "negative": -0.0035108600037392947,
                "positive": 0.9720808798854508,
                "signed": 0.9685700198817113
              },
              "I": {
                "initial": 1.2341933079026735,
                "last": 1.7742530000595018,
                "maximum": 1.7742530000595018,
                "minimum": 1.231348281251353,
                "negative": 0,
                "positive": 1.2508785346704567,
                "signed": 1.2508785346704567
              },
              "Iprime": {
                "initial": -0.09155137669087542,
                "last": 1.4841113738092755,
                "maximum": 1.4841113738092755,
                "minimum": -0.09155137669087542,
                "negative": -0.0034115524025311286,
                "positive": 0.5437235555813367,
                "signed": 0.5403120031788056
              },
              "J_e": {
                "initial": -3.532841691414167e-7,
                "last": 8.707389676172211e-7,
                "maximum": 8.707389676172211e-7,
                "minimum": -3.532841691414167e-7,
                "negative": -4.044257420818878e-8,
                "positive": 3.176846609655107e-7,
                "signed": 2.772420867573219e-7
              },
              "K": {
                "initial": -0.010661627477187657,
                "last": 0.03490691353452814,
                "maximum": 0.03490691353452814,
                "minimum": -0.010661627477187657,
                "negative": -0.000990937748821908,
                "positive": 0.013323159984148524,
                "signed": 0.012332222235326616
              },
              "K_endpoint_error": 0.000007123281295519368,
              "Kprime": {
                "initial": 0.05893887994776855,
                "last": 0.03726619714634584,
                "maximum": 0.05893887994776855,
                "minimum": 0.03726619714634584,
                "negative": 0,
                "positive": 0.04556141773042028,
                "signed": 0.04556141773042028
              },
              "P": {
                "initial": 0.001624423464064568,
                "last": 0.23101031139013053,
                "maximum": 0.23101031139013053,
                "minimum": 0.001624423464064568,
                "negative": 0,
                "positive": 0.10468564773896322,
                "signed": 0.10468564773896322
              },
              "P_negative": {
                "initial": -0.018683007687010082,
                "last": -0.000003179159730084471,
                "maximum": -0.000003179159730084471,
                "minimum": -0.018683007687010082,
                "negative": -0.0011763247625875919,
                "positive": 0,
                "signed": -0.0011763247625875919
              },
              "P_positive": {
                "initial": 0.02030743115107465,
                "last": 0.23101349054986067,
                "maximum": 0.23101349054986067,
                "minimum": 0.02030743115107465,
                "negative": 0,
                "positive": 0.10586197250155081,
                "signed": 0.10586197250155081
              },
              "Pprime": {
                "initial": 0.25487345899886366,
                "last": 0.2548731839485127,
                "maximum": 0.25487345899886366,
                "minimum": 0.254873133266992,
                "negative": 0,
                "positive": 0.22938588823656705,
                "signed": 0.22938588823656705
              },
              "Qgeom": {
                "initial": 0.00003644137442524909,
                "last": 0.041823537979857564,
                "maximum": 0.041823537979857564,
                "minimum": 0.00003644137442524909,
                "negative": 0,
                "positive": 0.014297648950698403,
                "signed": 0.014297648950698403
              },
              "Qmin": {
                "initial": 0.0000012650806806041375,
                "last": 0.01761960208055609,
                "maximum": 0.01761960208055609,
                "minimum": 0.0000012650806806041375,
                "negative": 0,
                "positive": 0.0061777488749388786,
                "signed": 0.0061777488749388786
              },
              "RK_viscous": {
                "initial": -2.4266275392562163e-8,
                "last": 0.000003710780755578763,
                "maximum": 0.000003710780755578763,
                "minimum": -2.4266275392562163e-8,
                "negative": -6.066568848140541e-10,
                "positive": 0.0000015655624948267065,
                "signed": 0.0000015649558379418924
              },
              "Rg": {
                "initial": 0.0589035755352204,
                "last": 0.05036649077262089,
                "maximum": 0.0589035755352204,
                "minimum": 0.05036649077262089,
                "negative": 0,
                "positive": 0.04942830250748541,
                "signed": 0.04942830250748541
              },
              "Rgeom": {
                "initial": 0.27713498359045385,
                "last": 0.19517295809703222,
                "maximum": 0.27713498359045385,
                "minimum": 0.19517295809703222,
                "negative": 0,
                "positive": 0.22152287863914627,
                "signed": 0.22152287863914627
              },
              "Rgeom_covariance": {
                "initial": 0.0018501169467063764,
                "last": 0.006953853317652573,
                "maximum": 0.006953853317652573,
                "minimum": 0.001165871793260758,
                "negative": 0,
                "positive": 0.0028462668264732658,
                "signed": 0.0028462668264732658
              },
              "Rgeom_weighted": {
                "initial": 0.27528486664374746,
                "last": 0.18821910477937964,
                "maximum": 0.27528486664374746,
                "minimum": 0.18821910477937964,
                "negative": 0,
                "positive": 0.21867661181267303,
                "signed": 0.21867661181267303
              },
              "U": {
                "initial": 1.0067257154335256,
                "last": 1.0067249461359997,
                "maximum": 1.0067257154335256,
                "minimum": 1.0067249461359997,
                "negative": 0,
                "positive": 0.9060528087394443,
                "signed": 0.9060528087394443
              },
              "Uprime": {
                "initial": -7.997400353210171e-7,
                "last": -9.63700341031881e-7,
                "maximum": -7.997400353210171e-7,
                "minimum": -9.63700341031881e-7,
                "negative": -7.693723562785916e-7,
                "positive": 0,
                "signed": -7.693723562785916e-7
              },
              "Vp_nu": {
                "initial": 3.329341179920585e-10,
                "last": -1.436546815993024e-7,
                "maximum": 3.329341179920585e-10,
                "minimum": -1.436546815993024e-7,
                "negative": -6.650891426500243e-8,
                "positive": 8.323352949801464e-12,
                "signed": -6.650059091205263e-8
              },
              "Vs_over_Z": {
                "initial": 0.2495708458350869,
                "last": 0.17187274667701302,
                "maximum": 0.2495708458350869,
                "minimum": 0.17187274667701302,
                "negative": 0,
                "positive": 0.19844830981800526,
                "signed": 0.19844830981800526
              },
              "Z": {
                "initial": 1.02123371565697,
                "last": 1.230603992139861,
                "maximum": 1.230603992139861,
                "minimum": 1.02123371565697,
                "negative": 0,
                "positive": 0.9824554923406218,
                "signed": 0.9824554923406218
              },
              "Zprime": {
                "initial": 0.00324790034539147,
                "last": 0.46201908679413983,
                "maximum": 0.46201908679413983,
                "minimum": 0.00324790034539147,
                "negative": 0,
                "positive": 0.2093702760565807,
                "signed": 0.2093702760565807
              },
              "de": {
                "initial": 6.229060480694052e-7,
                "last": 8.401402888615651e-7,
                "maximum": 8.401402888615651e-7,
                "minimum": 6.222792446223506e-7,
                "negative": 0,
                "positive": 6.210247059390312e-7,
                "signed": 6.210247059390312e-7
              },
              "geom_direct": {
                "initial": 0.2770998782101656,
                "last": 0.15335244701549686,
                "maximum": 0.2770998782101656,
                "minimum": 0.15335244701549686,
                "negative": 0,
                "positive": 0.20722710458305008,
                "signed": 0.20722710458305008
              },
              "geom_identity_error": {
                "initial": 5.551115123125783e-17,
                "last": -1.6653345369377348e-16,
                "maximum": 6.38378239159465e-16,
                "minimum": -4.996003610813204e-16,
                "negative": -1.179611963664229e-16,
                "positive": 1.40165656858926e-16,
                "signed": 2.2204460492503098e-17
              },
              "geom_net": {
                "initial": 0.2770998782101655,
                "last": 0.15335244701549702,
                "maximum": 0.2770998782101655,
                "minimum": 0.15335244701549702,
                "negative": 0,
                "positive": 0.20722710458305005,
                "signed": 0.20722710458305005
              },
              "geom_viscous": {
                "initial": -2.8078079741263844e-8,
                "last": 0.00000164742549758992,
                "maximum": 0.00000164742549758992,
                "minimum": -2.8078079741263844e-8,
                "negative": -7.019519935315961e-10,
                "positive": 6.867472683833703e-7,
                "signed": 6.860453163898387e-7
              },
              "native_omitted_N_H2_relative": {
                "initial": 5.647052578707902e-13,
                "last": 1.5889578179755958e-11,
                "maximum": 1.5889578179755958e-11,
                "minimum": 5.647052578707902e-13,
                "negative": 0,
                "positive": 1.5371262746066528e-12,
                "signed": 1.5371262746066528e-12
              },
              "p": {
                "initial": 0.00159064809471117,
                "last": 0.18772108075842783,
                "maximum": 0.18772108075842783,
                "minimum": 0.00159064809471117,
                "negative": 0,
                "positive": 0.09322377165420072,
                "signed": 0.09322377165420072
              },
              "p0": {
                "initial": 6.992196031058438e-7,
                "last": 6.952246588114725e-7,
                "maximum": 6.992196031058438e-7,
                "minimum": 6.612849407895727e-7,
                "negative": 0,
                "positive": 6.063077886314891e-7,
                "signed": 6.063077886314891e-7
              },
              "p_plus_x": {
                "initial": -0.0033984984181670646,
                "last": 0.20386948524121473,
                "maximum": 0.20386948524121473,
                "minimum": -0.0033984984181670646,
                "negative": -0.00008496246045417662,
                "positive": 0.09904643880983738,
                "signed": 0.09896147634938321
              },
              "pb": {
                "initial": 0.0000034971190779598145,
                "last": 0.0000035618803600479006,
                "maximum": 0.0000035618803600479006,
                "minimum": 0.000003316188628420553,
                "negative": 0,
                "positive": 0.0000030521466838308606,
                "signed": 0.0000030521466838308606
              },
              "physical_viscous_stock": {
                "initial": 0.000002707357864316345,
                "last": 0.0000036857176864133035,
                "maximum": 0.0000036857176864133035,
                "minimum": 0.000002706374466274656,
                "negative": 0,
                "positive": 0.000002713280970129246,
                "signed": 0.000002713280970129246
              },
              "physical_viscous_stock_prime": {
                "initial": -8.334536432923254e-8,
                "last": 0.0000023851941370981633,
                "maximum": 0.0000023851941370981633,
                "minimum": -8.334536432923254e-8,
                "negative": -2.0836341082308138e-9,
                "positive": 9.806036381360939e-7,
                "signed": 9.785200040278631e-7
              },
              "pprime": {
                "initial": 0.24956901522626299,
                "last": 0.13663409408587807,
                "maximum": 0.24956901522626299,
                "minimum": 0.13663409408587807,
                "negative": 0,
                "positive": 0.18609335187532522,
                "signed": 0.18609335187532522
              },
              "pressure_in_negative_stretch": {
                "initial": 7.579053524068435e-7,
                "last": -6.980691608610999e-9,
                "maximum": 0.000001199860088569652,
                "minimum": -3.6571582103611926e-8,
                "negative": -7.536276399570135e-9,
                "positive": 1.140833215929522e-7,
                "signed": 1.0654704519338208e-7
              },
              "pressure_in_positive_stretch": {
                "initial": -5.868574930099988e-8,
                "last": 7.022053504200832e-7,
                "maximum": 7.194071397967601e-7,
                "minimum": -5.234675928945058e-7,
                "negative": -2.7640523377250286e-8,
                "positive": 5.274012668153573e-7,
                "signed": 4.997607434381069e-7
              },
              "pressure_jerk.p0_t": {
                "initial": -1.8684717270947987e-7,
                "last": 1.1536742932848815e-7,
                "maximum": 1.1536742932848815e-7,
                "minimum": -1.8684717270947987e-7,
                "negative": -3.811422406707536e-8,
                "positive": 3.404144158724816e-8,
                "signed": -4.072782479827197e-9
              },
              "pressure_jerk.pw_t": {
                "initial": -3.500272339141919e-7,
                "last": 4.647721378928561e-7,
                "maximum": 4.647721378928561e-7,
                "minimum": -3.500272339141919e-7,
                "negative": -6.914410200998895e-8,
                "positive": 1.2743538166591336e-7,
                "signed": 5.829127965592439e-8
              },
              "pw": {
                "initial": 0.000001420766232245018,
                "last": 0.0000014790929711254606,
                "maximum": 0.0000014790929711254606,
                "minimum": 0.0000013520099964230876,
                "negative": 0,
                "positive": 0.0000012481199160773405,
                "signed": 0.0000012481199160773405
              },
              "viscous_mean_return": {
                "initial": -1.705552394794642e-8,
                "last": 7.442343356332981e-8,
                "maximum": 7.442343356332981e-8,
                "minimum": -1.705552394794642e-8,
                "negative": -1.5869739425379274e-9,
                "positive": 2.521285934697472e-8,
                "signed": 2.3625885404436794e-8
              },
              "x": {
                "initial": -0.0049891465128782345,
                "last": 0.016148404482786913,
                "maximum": 0.016148404482786913,
                "minimum": -0.0049891465128782345,
                "negative": -0.00046391245647258117,
                "positive": 0.006201617151655063,
                "signed": 0.005737704695182482
              },
              "xprime": {
                "initial": 0.027530862983902584,
                "last": 0.016718352929618797,
                "maximum": 0.027530862983902584,
                "minimum": 0.016718352929618797,
                "negative": 0,
                "positive": 0.02113375270772484,
                "signed": 0.02113375270772484
              },
              "z_e": {
                "initial": 0.000001364072216685452,
                "last": 0.0000013794728247730715,
                "maximum": 0.0000013794728247730715,
                "minimum": 0.000001293774331609524,
                "negative": 0,
                "positive": 0.0000011888492857631476,
                "signed": 0.0000011888492857631476
              },
              "z_eprime": {
                "initial": -3.4400791148458995e-7,
                "last": 3.0828049583624244e-7,
                "maximum": 3.0828049583624244e-7,
                "minimum": -3.4400791148458995e-7,
                "negative": -7.044036909766253e-8,
                "positive": 8.574658748432972e-8,
                "signed": 1.5306218386667217e-8
              }
            },
            "nu": 3.91555832450136e-7,
            "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
            "viscosity_jets": false
          },
          "events": {
            "P": [],
            "Pprime": [],
            "Zprime": [],
            "K": [
              [
                0.15,
                0.2,
                -0.0019423907029048509,
                0.0008993461800762408
              ]
            ],
            "Kprime": [],
            "Cp": [
              [
                0.15,
                0.2,
                -0.0019451139812097077,
                0.0008966051112791948
              ]
            ],
            "Cpprime": [],
            "Bprime": [
              [
                0.15,
                0.2,
                -0.004037422540684851,
                0.002003882603669595
              ]
            ]
          },
          "pressure_jerk_events": {
            "p0_t": [
              [
                0.4,
                0.45,
                -6.713728686152205e-9,
                1.2514254873059638e-8
              ]
            ],
            "pw_t": [
              [
                0.35000000000000003,
                0.4,
                -3.2262862988687864e-8,
                1.6766572957488383e-8
              ]
            ]
          },
          "last": {
            "A": 1.9613883821633806,
            "A_prime": 1.913721357900919,
            "B": 2.9958479788146324,
            "B_prod": 1.2388797377017478,
            "Be": 2.1616323502260864,
            "Beprime": 0.06980656277134764,
            "Beprime_error": -1.1102230246251565e-16,
            "Bprime": 0.07434258221387041,
            "Bprime_error": 1.762479051592436e-15,
            "C0": 0.8342156285885463,
            "C0prime": 0.004536019442522771,
            "Cp": 0.03490322781684173,
            "Cpprime": 0.03726381195220874,
            "Cpprime_identity_error": -4.163336342344337e-16,
            "Cpprime_terms": {
              "mean_drift": -0.026208286590940603,
              "positive_covariance": 0.015031674290164799,
              "pressure": 0.0000014790929711254606,
              "q2": 0.04843895977792636,
              "viscous_directional": -1.461791252269436e-8
            },
            "Db": 3.750971764954521,
            "Dbprime": 2.364865828147399,
            "I": 1.7742530000595018,
            "Iprime": 1.4841113738092755,
            "J_e": 8.707389676172211e-7,
            "K": 0.03490691353452814,
            "Kprime": 0.03726619714634584,
            "Kprime_error": -4.163336342344337e-16,
            "Kprime_terms": null,
            "P": 0.23101031139013053,
            "P_negative": -0.000003179159730084471,
            "P_positive": 0.23101349054986067,
            "Pprime": 0.2548731839485127,
            "Qgeom": 0.041823537979857564,
            "Qmin": 0.01761960208055609,
            "RK_viscous": 0.000003710780755578763,
            "Rg": 0.05036649077262089,
            "Rg_covariance": 0.015031674290164799,
            "Rg_weighted": 0.035334816482456094,
            "Rgeom": 0.19517295809703222,
            "Rgeom_covariance": 0.006953853317652573,
            "Rgeom_weighted": 0.18821910477937964,
            "U": 1.0067249461359997,
            "Uprime": -9.63700341031881e-7,
            "Vp_nu": -1.436546815993024e-7,
            "Vs_over_Z": 0.17187274667701302,
            "Z": 1.230603992139861,
            "Zprime": 0.46201908679413983,
            "centered_stretching_covariance": [
              [
                0.1429867704059785,
                -0.0006119243414248439,
                7.96872943647002e-8
              ],
              [
                -0.0006119243414248439,
                0.014568136091117123,
                -0.00001278152897928566
              ],
              [
                7.96872943647002e-8,
                -0.00001278152897928566,
                0.014317840179917376
              ]
            ],
            "centered_stretching_covariance_eigenvalues": [
              0.01431718159676565,
              0.014565878875331492,
              0.14298968620491587
            ],
            "centered_stretching_rank1_fraction": 0.8319508995432835,
            "de": 8.401402888615651e-7,
            "density": {
              "omega_grid_max": 1.700705350548752,
              "rho_grid_max": 2.3503894899248996,
              "rho_mass_above": {
                "1": 0.676428859513755,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_above": {
                "1": 0.44859375,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_quantiles": {
                "50": 0.9193281684128094,
                "90": 1.8105351422628515,
                "99": 2.1565026379886607,
                "99.9": 2.3276385493125846
              },
              "scale_c": 1.2223835287514742,
              "scale_m": 1.5938420439810048,
              "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
            },
            "diag_grid": 160,
            "field_file": "state_001800.npz",
            "field_sha": "63755c8fc419840ab0f5938a621732a5af0a0857d292f908e77f1ad770d39776",
            "geom_direct": 0.15335244701549686,
            "geom_identity_error": -1.6653345369377348e-16,
            "geom_net": 0.15335244701549702,
            "geom_viscous": 0.00000164742549758992,
            "k": 0.1877204566802795,
            "native_omitted_N_H2_relative": 1.5889578179755958e-11,
            "p": 0.18772108075842783,
            "p0": 6.952246588114725e-7,
            "p_plus_x": 0.20386948524121473,
            "pb": 0.0000035618803600479006,
            "pfield_zero_mass": 0,
            "physical_viscous_stock": 0.0000036857176864133035,
            "physical_viscous_stock_prime": 0.0000023851941370981633,
            "pprime": 0.13663409408587807,
            "pressure_in_negative_stretch": -6.980691608610999e-9,
            "pressure_in_positive_stretch": 7.022053504200832e-7,
            "pressure_jerk": {
              "p0_t": 1.1536742932848815e-7,
              "p0_t_error": null,
              "pw_t": 4.647721378928561e-7,
              "pw_t_error": null
            },
            "pw": 0.0000014790929711254606,
            "t": 0.9,
            "viscous_mean_return": 7.442343356332981e-8,
            "vorticity_q2": 0.2548727935212715,
            "x": 0.016148404482786913,
            "xprime": 0.016718352929618797,
            "z_e": 0.0000013794728247730715,
            "z_eprime": 3.0828049583624244e-7
          }
        },
        "N96-spatial": {
          "summary": {
            "K": 31,
            "N": 96,
            "T": 0.9,
            "T0": 0,
            "dt": 0.001,
            "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
            "gates": {
              "U_relative_max": 7.641579909537937e-7,
              "energy_balance_residual": 3.8366772709665044e-14,
              "max_H2_edge": 1.0344517965835341e-26,
              "max_cfl": 0.021960742015653463,
              "periodic_small_Z_gate_sampled": null
            },
            "integrals": {
              "A": {
                "initial": 1.208745546890901,
                "last": 1.961388382163338,
                "maximum": 1.961388382163338,
                "minimum": 1.208745546890901,
                "negative": 0,
                "positive": 1.301757324607767,
                "signed": 1.301757324607767
              },
              "A_prime": {
                "initial": 0.0027018150041661555,
                "last": 1.9137213579009142,
                "maximum": 1.9137213579009142,
                "minimum": 0.0027018150041661555,
                "negative": 0,
                "positive": 0.7529815626196571,
                "signed": 0.7529815626196571
              },
              "B": {
                "initial": 2.9695289383934655,
                "last": 2.9958479788146057,
                "maximum": 2.9958479788146057,
                "minimum": 2.967489782402606,
                "negative": 0,
                "positive": 2.6778333051361005,
                "signed": 2.6778333051361005
              },
              "B_endpoint_error": 0.00000955554814280335,
              "B_prod": {
                "initial": 1.0281022430196005,
                "last": 1.238879737701812,
                "maximum": 1.238879737701812,
                "minimum": 1.0281022430196005,
                "negative": 0,
                "positive": 0.9890628303937617,
                "signed": 0.9890628303937617
              },
              "Be": {
                "initial": 2.1369641981183225,
                "last": 2.1616323502260637,
                "maximum": 2.1616323502260637,
                "minimum": 2.1350272542497915,
                "negative": 0,
                "positive": 1.9281746088532035,
                "signed": 1.9281746088532035
              },
              "Beprime": {
                "initial": -0.02132857946606938,
                "last": 0.06980656277135913,
                "maximum": 0.06980656277135913,
                "minimum": -0.02132857946606938,
                "negative": -0.0019828076271667487,
                "positive": 0.026641928275975293,
                "signed": 0.02465912064880854
              },
              "Beprime_error": {
                "initial": 3.469446951953614e-18,
                "last": 1.3877787807814457e-16,
                "maximum": 1.5265566588595902e-16,
                "minimum": -1.457167719820518e-16,
                "negative": -1.5699247457590102e-17,
                "positive": 3.543172699682628e-17,
                "signed": 1.9732479539236184e-17
              },
              "Bprime": {
                "initial": -0.022569796766162577,
                "last": 0.07434258221388107,
                "maximum": 0.07434258221388107,
                "minimum": -0.022569796766162577,
                "negative": -0.002090336881713447,
                "positive": 0.028399821754710838,
                "signed": 0.02630948487299739
              },
              "Bprime_error": {
                "initial": -3.469446951953614e-17,
                "last": 2.220446049250313e-16,
                "maximum": 2.498001805406602e-16,
                "minimum": -1.3877787807814457e-16,
                "negative": -2.1033522146218786e-17,
                "positive": 5.793976409762537e-17,
                "signed": 3.6906241951406575e-17
              },
              "Cp": {
                "initial": -0.010664334835051976,
                "last": 0.03490322781684735,
                "maximum": 0.03490322781684735,
                "minimum": -0.010664334835051976,
                "negative": -0.0009914125005217487,
                "positive": 0.013320921454880215,
                "signed": 0.012329508954358465
              },
              "Cpprime": {
                "initial": 0.05893896329313275,
                "last": 0.037263811952211776,
                "maximum": 0.05893896329313275,
                "minimum": 0.037263811952211776,
                "negative": 0,
                "positive": 0.04556043921041908,
                "signed": 0.04556043921041908
              },
              "Cpprime.mean_drift": {
                "initial": 0.00006785281554694955,
                "last": -0.026208286590945238,
                "maximum": 0.0005105788629853794,
                "minimum": -0.026208286590945238,
                "negative": -0.00780229343102266,
                "positive": 0.00006404806517323577,
                "signed": -0.007738245365849425
              },
              "Cpprime.positive_covariance": {
                "initial": 0.003953633677443509,
                "last": 0.015031674290165645,
                "maximum": 0.015031674290165645,
                "minimum": 0.002489168053572841,
                "negative": 0,
                "positive": 0.0061113254759566004,
                "signed": 0.0061113254759566004
              },
              "Cpprime.pressure": {
                "initial": 0.0000014207662322450175,
                "last": 0.0000014790929711258,
                "maximum": 0.0000014790929711258,
                "minimum": 0.0000013520099964231776,
                "negative": 0,
                "positive": 0.000001248119916077456,
                "signed": 0.000001248119916077456
              },
              "Cpprime.q2": {
                "initial": 0.05491601545000355,
                "last": 0.04843895977793262,
                "maximum": 0.05491601545000355,
                "minimum": 0.04843895977793262,
                "negative": 0,
                "positive": 0.04718609971445707,
                "signed": 0.04718609971445707
              },
              "Cpprime.viscous_directional": {
                "initial": 4.058390657382537e-8,
                "last": -1.4617912522760142e-8,
                "maximum": 4.058390657382537e-8,
                "minimum": -1.4617912522760142e-8,
                "negative": -1.6903491139139172e-9,
                "positive": 1.295628791048966e-8,
                "signed": 1.1265938796575744e-8
              },
              "Cpprime_identity_error": {
                "initial": -7.632783294297951e-17,
                "last": 1.457167719820518e-16,
                "maximum": 2.0816681711721685e-16,
                "minimum": -2.42861286636753e-16,
                "negative": -7.233796894823285e-17,
                "positive": 2.5500435096859063e-17,
                "signed": -4.683753385137379e-17
              },
              "Db": {
                "initial": 2.7824898499355886,
                "last": 3.7509717649544565,
                "maximum": 3.7509717649544565,
                "minimum": 2.7790302343175437,
                "negative": 0,
                "positive": 2.7737067850623554,
                "signed": 2.7737067850623554
              },
              "Dbprime": {
                "initial": -0.13704533785573864,
                "last": 2.364865828147561,
                "maximum": 2.364865828147561,
                "minimum": -0.13704533785573864,
                "negative": -0.0035108600037886935,
                "positive": 0.9720808798854822,
                "signed": 0.9685700198816936
              },
              "I": {
                "initial": 1.2341933079029006,
                "last": 1.7742530000593104,
                "maximum": 1.7742530000593104,
                "minimum": 1.2313482812514949,
                "negative": 0,
                "positive": 1.2508785346703302,
                "signed": 1.2508785346703302
              },
              "Iprime": {
                "initial": -0.09155137665922355,
                "last": 1.4841113738130176,
                "maximum": 1.4841113738130176,
                "minimum": -0.09155137665922355,
                "negative": -0.003411552403742721,
                "positive": 0.5437235555818928,
                "signed": 0.5403120031781501
              },
              "J_e": {
                "initial": -3.5328416914152537e-7,
                "last": 8.707389676182942e-7,
                "maximum": 8.707389676182942e-7,
                "minimum": -3.5328416914152537e-7,
                "negative": -4.0442574208211455e-8,
                "positive": 3.1768466096570717e-7,
                "signed": 2.772420867574957e-7
              },
              "K": {
                "initial": -0.01066162747718766,
                "last": 0.03490691353453376,
                "maximum": 0.03490691353453376,
                "minimum": -0.01066162747718766,
                "negative": -0.0009909377488219033,
                "positive": 0.013323159984150498,
                "signed": 0.012332222235328595
              },
              "K_endpoint_error": 0.000007123281298315742,
              "Kprime": {
                "initial": 0.058938879947768426,
                "last": 0.03726619714634887,
                "maximum": 0.058938879947768426,
                "minimum": 0.03726619714634887,
                "negative": 0,
                "positive": 0.045561417730423104,
                "signed": 0.045561417730423104
              },
              "P": {
                "initial": 0.001624423464064568,
                "last": 0.2310103113901402,
                "maximum": 0.2310103113901402,
                "minimum": 0.001624423464064568,
                "negative": 0,
                "positive": 0.10468564773896728,
                "signed": 0.10468564773896728
              },
              "P_negative": {
                "initial": -0.01868266329889625,
                "last": -0.0000032137072681669777,
                "maximum": -0.0000032137072681669777,
                "minimum": -0.01868266329889625,
                "negative": -0.0011763641913631333,
                "positive": 0,
                "signed": -0.0011763641913631333
              },
              "P_positive": {
                "initial": 0.02030708676296081,
                "last": 0.23101352509740838,
                "maximum": 0.23101352509740838,
                "minimum": 0.02030708676296081,
                "negative": 0,
                "positive": 0.10586201193033043,
                "signed": 0.10586201193033043
              },
              "Pprime": {
                "initial": 0.25487345899886354,
                "last": 0.25487318394852587,
                "maximum": 0.25487345899886354,
                "minimum": 0.2548731332670048,
                "negative": 0,
                "positive": 0.22938588823657763,
                "signed": 0.22938588823657763
              },
              "Qgeom": {
                "initial": 0.000036441374425249085,
                "last": 0.04182353797986,
                "maximum": 0.04182353797986,
                "minimum": 0.000036441374425249085,
                "negative": 0,
                "positive": 0.014297648950699121,
                "signed": 0.014297648950699121
              },
              "Qmin": {
                "initial": 0.0000012650806806041382,
                "last": 0.01761960208055665,
                "maximum": 0.01761960208055665,
                "minimum": 0.0000012650806806041382,
                "negative": 0,
                "positive": 0.006177748874939058,
                "signed": 0.006177748874939058
              },
              "RK_viscous": {
                "initial": -2.426627538607728e-8,
                "last": 0.000003710780755580498,
                "maximum": 0.000003710780755580498,
                "minimum": -2.426627538607728e-8,
                "negative": -6.06656884651932e-10,
                "positive": 0.0000015655624948263895,
                "signed": 0.0000015649558379417374
              },
              "Rg": {
                "initial": 0.058903575535220534,
                "last": 0.050366490772625665,
                "maximum": 0.058903575535220534,
                "minimum": 0.050366490772625665,
                "negative": 0,
                "positive": 0.04942830250748896,
                "signed": 0.04942830250748896
              },
              "Rgeom": {
                "initial": 0.2771349835904538,
                "last": 0.19517295809703902,
                "maximum": 0.2771349835904538,
                "minimum": 0.19517295809703902,
                "negative": 0,
                "positive": 0.22152287863915265,
                "signed": 0.22152287863915265
              },
              "Rgeom_covariance": {
                "initial": 0.0018501169467063756,
                "last": 0.006953853317653037,
                "maximum": 0.006953853317653037,
                "minimum": 0.0011658717932607789,
                "negative": 0,
                "positive": 0.0028462668264734358,
                "signed": 0.0028462668264734358
              },
              "Rgeom_weighted": {
                "initial": 0.2752848666437474,
                "last": 0.188219104779386,
                "maximum": 0.2752848666437474,
                "minimum": 0.188219104779386,
                "negative": 0,
                "positive": 0.21867661181267925,
                "signed": 0.21867661181267925
              },
              "U": {
                "initial": 1.0067257154335256,
                "last": 1.0067249461360257,
                "maximum": 1.0067257154335256,
                "minimum": 1.0067249461360257,
                "negative": 0,
                "positive": 0.9060528087394649,
                "signed": 0.9060528087394649
              },
              "Uprime": {
                "initial": -7.99740035321747e-7,
                "last": -9.63700341124515e-7,
                "maximum": -7.99740035321747e-7,
                "minimum": -9.63700341124515e-7,
                "negative": -7.693723563031675e-7,
                "positive": 0,
                "signed": -7.693723563031675e-7
              },
              "Vp_nu": {
                "initial": 3.329341179920587e-10,
                "last": -1.4365468159930252e-7,
                "maximum": 3.329341179920587e-10,
                "minimum": -1.4365468159930252e-7,
                "negative": -6.650891426499955e-8,
                "positive": 8.323352949801469e-12,
                "signed": -6.650059091204974e-8
              },
              "Vs_over_Z": {
                "initial": 0.24957084583508696,
                "last": 0.1718727466770173,
                "maximum": 0.24957084583508696,
                "minimum": 0.1718727466770173,
                "negative": 0,
                "positive": 0.19844830981800987,
                "signed": 0.19844830981800987
              },
              "Z": {
                "initial": 1.0212337156569697,
                "last": 1.230603992139893,
                "maximum": 1.230603992139893,
                "minimum": 1.0212337156569697,
                "negative": 0,
                "positive": 0.9824554923406439,
                "signed": 0.9824554923406439
              },
              "Zprime": {
                "initial": 0.0032479003453914634,
                "last": 0.4620190867941588,
                "maximum": 0.4620190867941588,
                "minimum": 0.0032479003453914634,
                "negative": 0,
                "positive": 0.20937027605658876,
                "signed": 0.20937027605658876
              },
              "de": {
                "initial": 6.229060480694273e-7,
                "last": 8.401402888615448e-7,
                "maximum": 8.401402888615448e-7,
                "minimum": 6.22279244622364e-7,
                "negative": 0,
                "positive": 6.210247059390176e-7,
                "signed": 6.210247059390176e-7
              },
              "geom_direct": {
                "initial": 0.27709987821016546,
                "last": 0.15335244701550138,
                "maximum": 0.27709987821016546,
                "minimum": 0.15335244701550138,
                "negative": 0,
                "positive": 0.20722710458305568,
                "signed": 0.20722710458305568
              },
              "geom_identity_error": {
                "initial": 0,
                "last": -2.7755575615628914e-17,
                "maximum": 5.551115123125783e-17,
                "minimum": -1.1102230246251565e-16,
                "negative": -2.7061686225238193e-17,
                "positive": 2.7755575615628923e-18,
                "signed": -2.42861286636753e-17
              },
              "geom_net": {
                "initial": 0.27709987821016546,
                "last": 0.1533524470155014,
                "maximum": 0.27709987821016546,
                "minimum": 0.1533524470155014,
                "negative": 0,
                "positive": 0.20722710458305574,
                "signed": 0.20722710458305574
              },
              "geom_viscous": {
                "initial": -2.8078079738229656e-8,
                "last": 0.0000016474254975907508,
                "maximum": 0.0000016474254975907508,
                "minimum": -2.8078079738229656e-8,
                "negative": -7.019519934557414e-10,
                "positive": 6.867472683832332e-7,
                "signed": 6.860453163897775e-7
              },
              "native_omitted_N_H2_relative": {
                "initial": 7.272284070641966e-13,
                "last": 8.435829821693711e-13,
                "maximum": 8.856911318566861e-13,
                "minimum": 7.272284070641966e-13,
                "negative": 0,
                "positive": 7.434644144085024e-13,
                "signed": 7.434644144085024e-13
              },
              "p": {
                "initial": 0.0015906480947111704,
                "last": 0.1877210807584308,
                "maximum": 0.1877210807584308,
                "minimum": 0.0015906480947111704,
                "negative": 0,
                "positive": 0.09322377165420197,
                "signed": 0.09322377165420197
              },
              "p0": {
                "initial": 6.992196031058433e-7,
                "last": 6.952246588118968e-7,
                "maximum": 6.992196031058433e-7,
                "minimum": 6.612849407896046e-7,
                "negative": 0,
                "positive": 6.063077886315867e-7,
                "signed": 6.063077886315867e-7
              },
              "p_plus_x": {
                "initial": -0.003398498418167064,
                "last": 0.20386948524122048,
                "maximum": 0.20386948524122048,
                "minimum": -0.003398498418167064,
                "negative": -0.00008496246045417661,
                "positive": 0.0990464388098396,
                "signed": 0.0989614763493854
              },
              "pb": {
                "initial": 0.000003497119077959814,
                "last": 0.000003561880360049496,
                "maximum": 0.000003561880360049496,
                "minimum": 0.000003316188628420725,
                "negative": 0,
                "positive": 0.000003052146683831258,
                "signed": 0.000003052146683831258
              },
              "physical_viscous_stock": {
                "initial": 0.000002707357864316393,
                "last": 0.000003685717686413135,
                "maximum": 0.000003685717686413135,
                "minimum": 0.000002706374466274681,
                "negative": 0,
                "positive": 0.000002713280970129167,
                "signed": 0.000002713280970129167
              },
              "physical_viscous_stock_prime": {
                "initial": -8.334536432274755e-8,
                "last": 0.0000023851941370989253,
                "maximum": 0.0000023851941370989253,
                "minimum": -8.334536432274755e-8,
                "negative": -2.083634108068689e-9,
                "positive": 9.806036381357695e-7,
                "signed": 9.78520004027701e-7
              },
              "pprime": {
                "initial": 0.24956901522626293,
                "last": 0.13663409408588117,
                "maximum": 0.24956901522626293,
                "minimum": 0.13663409408588117,
                "negative": 0,
                "positive": 0.18609335187532944,
                "signed": 0.18609335187532944
              },
              "pressure_in_negative_stretch": {
                "initial": 6.684411362075575e-7,
                "last": -5.565158470116617e-9,
                "maximum": 0.000001196976197479246,
                "minimum": -9.046789221213732e-9,
                "negative": -4.722835653145781e-9,
                "positive": 1.1452167187360769e-7,
                "signed": 1.097988362204619e-7
              },
              "pressure_in_positive_stretch": {
                "initial": 3.077846689828616e-8,
                "last": 7.007898172820135e-7,
                "maximum": 7.007898172820135e-7,
                "minimum": -5.205837018040989e-7,
                "negative": -2.6029185090204943e-8,
                "positive": 5.225381375013297e-7,
                "signed": 4.965089524111248e-7
              },
              "pressure_jerk.p0_t": {
                "initial": -1.8684717270944774e-7,
                "last": 1.1536742932926774e-7,
                "maximum": 1.1536742932926774e-7,
                "minimum": -1.8684717270944774e-7,
                "negative": -3.811422406705347e-8,
                "positive": 3.4041441587432124e-8,
                "signed": -4.072782479621342e-9
              },
              "pressure_jerk.pw_t": {
                "initial": -3.500272339144937e-7,
                "last": 4.6477213789295216e-7,
                "maximum": 4.6477213789295216e-7,
                "minimum": -3.500272339144937e-7,
                "negative": -6.91441020101934e-8,
                "positive": 1.2743538166593077e-7,
                "signed": 5.8291279655737354e-8
              },
              "pw": {
                "initial": 0.0000014207662322450175,
                "last": 0.0000014790929711258,
                "maximum": 0.0000014790929711258,
                "minimum": 0.0000013520099964231776,
                "negative": 0,
                "positive": 0.000001248119916077456,
                "signed": 0.000001248119916077456
              },
              "viscous_mean_return": {
                "initial": -1.705552394794686e-8,
                "last": 7.442343356334029e-8,
                "maximum": 7.442343356334029e-8,
                "minimum": -1.705552394794686e-8,
                "negative": -1.5869739425379249e-9,
                "positive": 2.5212859346977918e-8,
                "signed": 2.3625885404439994e-8
              },
              "x": {
                "initial": -0.0049891465128782345,
                "last": 0.01614840448278968,
                "maximum": 0.01614840448278968,
                "minimum": -0.0049891465128782345,
                "negative": -0.0004639124564725794,
                "positive": 0.006201617151656032,
                "signed": 0.005737704695183453
              },
              "xprime": {
                "initial": 0.02753086298390251,
                "last": 0.016718352929620203,
                "maximum": 0.02753086298390251,
                "minimum": 0.016718352929620203,
                "negative": 0,
                "positive": 0.02113375270772623,
                "signed": 0.02113375270772623
              },
              "z_e": {
                "initial": 0.000001364072216685451,
                "last": 0.0000013794728247736602,
                "maximum": 0.0000013794728247736602,
                "minimum": 0.0000012937743316096015,
                "negative": 0,
                "positive": 0.0000011888492857633028,
                "signed": 0.0000011888492857633028
              },
              "z_eprime": {
                "initial": -3.4400791148469863e-7,
                "last": 3.0828049583705956e-7,
                "maximum": 3.0828049583705956e-7,
                "minimum": -3.4400791148469863e-7,
                "negative": -7.044036909773254e-8,
                "positive": 8.574658748451597e-8,
                "signed": 1.5306218386783432e-8
              }
            },
            "nu": 3.91555832450136e-7,
            "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
            "viscosity_jets": false
          },
          "events": {
            "P": [],
            "Pprime": [],
            "Zprime": [],
            "K": [
              [
                0.15,
                0.2,
                -0.0019423907029047418,
                0.0008993461800765372
              ]
            ],
            "Kprime": [],
            "Cp": [
              [
                0.15,
                0.2,
                -0.0019451139812095984,
                0.0008966051112794912
              ]
            ],
            "Cpprime": [],
            "Bprime": [
              [
                0.15,
                0.2,
                -0.004037422540706011,
                0.002003882603664456
              ]
            ]
          },
          "pressure_jerk_events": {
            "p0_t": [
              [
                0.4,
                0.45,
                -6.713728685730476e-9,
                1.2514254873751123e-8
              ]
            ],
            "pw_t": [
              [
                0.35000000000000003,
                0.4,
                -3.226286299037228e-8,
                1.6766572957662203e-8
              ]
            ]
          },
          "last": {
            "A": 1.961388382163338,
            "A_prime": 1.9137213579009142,
            "B": 2.9958479788146057,
            "B_prod": 1.238879737701812,
            "Be": 2.1616323502260637,
            "Beprime": 0.06980656277135913,
            "Beprime_error": 1.3877787807814457e-16,
            "Bprime": 0.07434258221388107,
            "Bprime_error": 2.220446049250313e-16,
            "C0": 0.8342156285885417,
            "C0prime": 0.004536019442521938,
            "Cp": 0.03490322781684735,
            "Cpprime": 0.037263811952211776,
            "Cpprime_identity_error": 1.457167719820518e-16,
            "Cpprime_terms": {
              "mean_drift": -0.026208286590945238,
              "positive_covariance": 0.015031674290165645,
              "pressure": 0.0000014790929711258,
              "q2": 0.04843895977793262,
              "viscous_directional": -1.4617912522760142e-8
            },
            "Db": 3.7509717649544565,
            "Dbprime": 2.364865828147561,
            "I": 1.7742530000593104,
            "Iprime": 1.4841113738130176,
            "J_e": 8.707389676182942e-7,
            "K": 0.03490691353453376,
            "Kprime": 0.03726619714634887,
            "Kprime_error": 1.457167719820518e-16,
            "Kprime_terms": null,
            "P": 0.2310103113901402,
            "P_negative": -0.0000032137072681669777,
            "P_positive": 0.23101352509740838,
            "Pprime": 0.25487318394852587,
            "Qgeom": 0.04182353797986,
            "Qmin": 0.01761960208055665,
            "RK_viscous": 0.000003710780755580498,
            "Rg": 0.050366490772625665,
            "Rg_covariance": 0.015031674290165645,
            "Rg_weighted": 0.03533481648246002,
            "Rgeom": 0.19517295809703902,
            "Rgeom_covariance": 0.006953853317653037,
            "Rgeom_weighted": 0.188219104779386,
            "U": 1.0067249461360257,
            "Uprime": -9.63700341124515e-7,
            "Vp_nu": -1.4365468159930252e-7,
            "Vs_over_Z": 0.1718727466770173,
            "Z": 1.230603992139893,
            "Zprime": 0.4620190867941588,
            "centered_stretching_covariance": [
              [
                0.1429867704059819,
                -0.0006119243414249075,
                7.968729436404322e-8
              ],
              [
                -0.0006119243414249075,
                0.014568136091117175,
                -0.000012781528979285878
              ],
              [
                7.968729436404322e-8,
                -0.000012781528979285878,
                0.014317840179918231
              ]
            ],
            "centered_stretching_covariance_eigenvalues": [
              0.014317181596766504,
              0.014565878875331544,
              0.14298968620491925
            ],
            "centered_stretching_rank1_fraction": 0.8319508995432825,
            "de": 8.401402888615448e-7,
            "density": {
              "omega_grid_max": 1.7007053505488032,
              "rho_grid_max": 2.3503894899249804,
              "rho_mass_above": {
                "1": 0.6759671791209143,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_above": {
                "1": 0.4481336805555556,
                "4": 0,
                "16": 0,
                "64": 0
              },
              "rho_volume_quantiles": {
                "50": 0.9191895216757662,
                "90": 1.8107450143654695,
                "99": 2.1571361640791005,
                "99.9": 2.3318288273150793
              },
              "scale_c": 1.2223835287514744,
              "scale_m": 1.5938420439809289,
              "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
            },
            "diag_grid": 192,
            "field_file": "state_000900.npz",
            "field_sha": "760823692a902ce43943056bc7fa08431f4c04a7d5c80835399394f377e0bccc",
            "geom_direct": 0.15335244701550138,
            "geom_identity_error": -2.7755575615628914e-17,
            "geom_net": 0.1533524470155014,
            "geom_viscous": 0.0000016474254975907508,
            "k": 0.18772045668028248,
            "native_omitted_N_H2_relative": 8.435829821693711e-13,
            "p": 0.1877210807584308,
            "p0": 6.952246588118968e-7,
            "p_plus_x": 0.20386948524122048,
            "pb": 0.000003561880360049496,
            "pfield_zero_mass": 0,
            "physical_viscous_stock": 0.000003685717686413135,
            "physical_viscous_stock_prime": 0.0000023851941370989253,
            "pprime": 0.13663409408588117,
            "pressure_in_negative_stretch": -5.565158470116617e-9,
            "pressure_in_positive_stretch": 7.007898172820135e-7,
            "pressure_jerk": {
              "p0_t": 1.1536742932926774e-7,
              "p0_t_error": null,
              "pw_t": 4.6477213789295216e-7,
              "pw_t_error": null
            },
            "pw": 0.0000014790929711258,
            "t": 0.9,
            "viscous_mean_return": 7.442343356334029e-8,
            "vorticity_q2": 0.2548727935212848,
            "x": 0.01614840448278968,
            "xprime": 0.016718352929620203,
            "z_e": 0.0000013794728247736602,
            "z_eprime": 3.0828049583705956e-7
          }
        }
      }
    },
    "verdict": {
      "scope": "Actual periodic finite Galerkin frozen full field model verdict. No continuum remainder or inference from a finite smooth viscosity limit.",
      "level": "quarter",
      "lanes": {
        "N80-primary": [
          {
            "t": 0.6,
            "actual_separation": 0.000001876087723799349,
            "first_model_error": 8.808493041703394e-12,
            "second_model_error": 5.37772159303961e-15,
            "model_difference": 8.8084034721252e-12,
            "actual_Pprime": 0.2548731332670049,
            "actual_Kprime": 0.04810384007842868,
            "actual_geometry": 0.212391916866162
          },
          {
            "t": 0.65,
            "actual_separation": 0.0000020329219614864053,
            "first_model_error": 1.067109596443829e-11,
            "second_model_error": 5.644820665274564e-15,
            "model_difference": 1.0670981166728131e-11,
            "actual_Pprime": 0.2548731343443342,
            "actual_Kprime": 0.04660875229715458,
            "actual_geometry": 0.203045018398286
          },
          {
            "t": 0.7000000000000001,
            "actual_separation": 0.000002190049678743723,
            "first_model_error": 1.2787164606854351e-11,
            "second_model_error": 6.02090252099313e-15,
            "model_difference": 1.2787076073312593e-11,
            "actual_Pprime": 0.2548731387049538,
            "actual_Kprime": 0.04498701715501477,
            "actual_geometry": 0.19340791525305048
          },
          {
            "t": 0.75,
            "actual_separation": 0.0000023475657466944394,
            "first_model_error": 1.5178373862300547e-11,
            "second_model_error": 6.36521739756718e-15,
            "model_difference": 1.517827278590132e-11,
            "actual_Pprime": 0.25487314610075307,
            "actual_Kprime": 0.04323753260355874,
            "actual_geometry": 0.18355199735232594
          },
          {
            "t": 0.8,
            "actual_separation": 0.0000025055809771087346,
            "first_model_error": 1.7867205485242996e-11,
            "second_model_error": 6.802675397568147e-15,
            "model_difference": 1.7867082701258957e-11,
            "actual_Pprime": 0.25487315627885754,
            "actual_Kprime": 0.041362872969711,
            "actual_geometry": 0.17354677039400898
          },
          {
            "t": 0.85,
            "actual_separation": 0.0000026642219875443284,
            "first_model_error": 2.087701842644164e-11,
            "second_model_error": 6.8344125612492355e-15,
            "model_difference": 2.0876892079726885e-11,
            "actual_Pprime": 0.25487316898193857,
            "actual_Kprime": 0.039369238477793354,
            "actual_geometry": 0.16345908653663122
          },
          {
            "t": 0.9,
            "actual_separation": 0.0000028236306652486407,
            "first_model_error": 2.4232030430832384e-11,
            "second_model_error": 7.292129572510292e-15,
            "model_difference": 2.4231919257140796e-11,
            "actual_Pprime": 0.2548731839485259,
            "actual_Kprime": 0.03726619714634845,
            "actual_geometry": 0.1533524470155014
          }
        ],
        "N80-half": [
          {
            "t": 0.6,
            "actual_separation": 0.0000018760877268742535,
            "first_model_error": 8.807801011686334e-12,
            "second_model_error": 1.993750456519756e-14,
            "model_difference": 8.808403472125042e-12,
            "actual_Pprime": 0.254873133266992,
            "actual_Kprime": 0.048103840078424734,
            "actual_geometry": 0.21239191686615524
          },
          {
            "t": 0.65,
            "actual_separation": 0.0000020329219650381038,
            "first_model_error": 1.0670261950860337e-11,
            "second_model_error": 2.116793621400243e-14,
            "model_difference": 1.0670981166727917e-11,
            "actual_Pprime": 0.25487313434432,
            "actual_Kprime": 0.04660875229715054,
            "actual_geometry": 0.203045018398279
          },
          {
            "t": 0.7000000000000001,
            "actual_separation": 0.0000021900496827350355,
            "first_model_error": 1.2786211039371528e-11,
            "second_model_error": 2.2313347418020592e-14,
            "model_difference": 1.2787076073312307e-11,
            "actual_Pprime": 0.25487313870493966,
            "actual_Kprime": 0.04498701715501083,
            "actual_geometry": 0.19340791525304366
          },
          {
            "t": 0.75,
            "actual_separation": 0.000002347565751113182,
            "first_model_error": 1.5177301683649825e-11,
            "second_model_error": 2.2928665774622872e-14,
            "model_difference": 1.5178272785901085e-11,
            "actual_Pprime": 0.25487314610073974,
            "actual_Kprime": 0.04323753260355536,
            "actual_geometry": 0.18355199735232008
          },
          {
            "t": 0.8,
            "actual_separation": 0.000002505580981957942,
            "first_model_error": 1.7866011884093165e-11,
            "second_model_error": 2.3842116322347025e-14,
            "model_difference": 1.7867082701258486e-11,
            "actual_Pprime": 0.25487315627884455,
            "actual_Kprime": 0.04136287296970775,
            "actual_geometry": 0.17354677039400382
          },
          {
            "t": 0.85,
            "actual_separation": 0.000002664221992807402,
            "first_model_error": 2.0875718519663563e-11,
            "second_model_error": 2.500350403216127e-14,
            "model_difference": 2.0876892079726293e-11,
            "actual_Pprime": 0.25487316898192547,
            "actual_Kprime": 0.03936923847779038,
            "actual_geometry": 0.16345908653662639
          },
          {
            "t": 0.9,
            "actual_separation": 0.0000028236306710454462,
            "first_model_error": 2.4230614024656773e-11,
            "second_model_error": 2.623591757866939e-14,
            "model_difference": 2.4231919257140066e-11,
            "actual_Pprime": 0.2548731839485127,
            "actual_Kprime": 0.03726619714634584,
            "actual_geometry": 0.15335244701549702
          }
        ],
        "N96-spatial": [
          {
            "t": 0.6,
            "actual_separation": 0.0000018760877237861454,
            "first_model_error": 8.80850618382017e-12,
            "second_model_error": 5.8799936710850644e-15,
            "model_difference": 8.8084034721252e-12,
            "actual_Pprime": 0.2548731332670048,
            "actual_Kprime": 0.048103840078427745,
            "actual_geometry": 0.21239191686616196
          },
          {
            "t": 0.65,
            "actual_separation": 0.000002032921961478956,
            "first_model_error": 1.067110825795553e-11,
            "second_model_error": 6.178650685830082e-15,
            "model_difference": 1.067098116672813e-11,
            "actual_Pprime": 0.2548731343443342,
            "actual_Kprime": 0.046608752297154055,
            "actual_geometry": 0.20304501839828612
          },
          {
            "t": 0.7000000000000001,
            "actual_separation": 0.0000021900496787354328,
            "first_model_error": 1.278718030480227e-11,
            "second_model_error": 6.5594991904736135e-15,
            "model_difference": 1.2787076073312597e-11,
            "actual_Pprime": 0.2548731387049537,
            "actual_Kprime": 0.0449870171550156,
            "actual_geometry": 0.19340791525305043
          },
          {
            "t": 0.75,
            "actual_separation": 0.000002347565746702592,
            "first_model_error": 1.5178383572880574e-11,
            "second_model_error": 6.906584355752259e-15,
            "model_difference": 1.517827278590132e-11,
            "actual_Pprime": 0.25487314610075296,
            "actual_Kprime": 0.043237532603558816,
            "actual_geometry": 0.18355199735232597
          },
          {
            "t": 0.8,
            "actual_separation": 0.0000025055809771165777,
            "first_model_error": 1.7867212948734243e-11,
            "second_model_error": 7.34578195234399e-15,
            "model_difference": 1.786708270125896e-11,
            "actual_Pprime": 0.25487315627885754,
            "actual_Kprime": 0.04136287296971028,
            "actual_geometry": 0.17354677039400906
          },
          {
            "t": 0.85,
            "actual_separation": 0.000002664221987554227,
            "first_model_error": 2.0877021266637434e-11,
            "second_model_error": 7.420792583336166e-15,
            "model_difference": 2.0876892079726888e-11,
            "actual_Pprime": 0.2548731689819385,
            "actual_Kprime": 0.03936923847779339,
            "actual_geometry": 0.16345908653663124
          },
          {
            "t": 0.9,
            "actual_separation": 0.000002823630665256355,
            "first_model_error": 2.4232032830615393e-11,
            "second_model_error": 7.87963164837227e-15,
            "model_difference": 2.42319192571408e-11,
            "actual_Pprime": 0.25487318394852587,
            "actual_Kprime": 0.03726619714634887,
            "actual_geometry": 0.1533524470155014
          }
        ]
      }
    }
  }
}
```
