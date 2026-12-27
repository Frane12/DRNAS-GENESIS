# Frozen chi_threshold_00 Euler failed representative: independent non-FFT shifted and arithmetic intervals

Run52188401992 all4 jobs success, exact input manifest36f1eeaf... and actual independent codef1df2e3ca5510536d7354e7003109ebc9ae257e8. No FFT, no trig/log library; exact rational coefficient closed triad U,Z,A,P, Machin π interval, exact rational Taylor root intervals, IEEE754 outward basic arithmetic, atanh log with remainder, conservative sum roundoff. Same original N26,42,58,74 and independent half-grid shift all axes. Full signed raw 7+5 primitives and ν ladder in artifacts; Euler viscous terms exact zero. Arithmetic intervals cover discrete quadrature subject to stated IEEE model, independent review of implementation still required.

Observed at N74: Qsp unshifted arithmetic [0.5526534648897123,0.5526534651499885], shifted [0.552653465303364,0.5526534655632293]; shift difference4.13446e−10, unshifted rounding width2.60276e−10. QKsp difference3.0319e−10, width4.28954e−10. At N26 shift Qsp discrepancy1.56973e−6 and N42 1.06666e−6, N58 7.85033e−8; not monotone leaf behavior. Directional leaf shift difference5.67999e−10 at74. The **unscaled** gradient cross integration-by-parts mismatch still .00283019 unshifted and +.00283097 shifted, opposite signs (approximate alias), much larger than arithmetic widths ~6.38e−8 and ~3.65e−7; never call cancellation a proof. Actual Euler viscosity contributions exactly zero, no division by ν. Arithmetic width and quadrature error independently recorded.
 
Our independent conservative rational complex strip radii η=(1/1024,1/2048,1/512) give truly huge continuum Qsp enclosure at N74 [-5.486588463e7,+5.486536462e7], QKsp [-3.385058780e8,+3.385008835e8]. Thus **ABSTAIN/NOT CERTIFIED**, despite observed shifted agreement. CORE sharper sufficient polynomial N1041 Euler,1345 all terms; current direct interval N74 not enough. Original ABS1e−10 + REL1e−7 unchanged; no threshold relaxation, no physical counterexample or evolution. Arithmetic width alone does not certify continuum; no extra dissipation.

```json
{
  "artifacts": [
    {
      "id": 18008255052,
      "name": "NEMESIS-nonFFT-shifted-Euler-74",
      "digest": "sha256:26d0cb68b62d21358775188f8ba7d8be9ccfc7e0cd08fffcdb4d3c07a57d1cf9"
    },
    {
      "id": 18008015702,
      "name": "NEMESIS-nonFFT-shifted-Euler-26",
      "digest": "sha256:b4ebb92d17c71e77a4379ce87854a8cccf5eb43704aa458e728d5717d67b794d"
    },
    {
      "id": 18007661249,
      "name": "NEMESIS-nonFFT-shifted-Euler-58",
      "digest": "sha256:f1e8132470bd5b2dce0f6b3bc84bef52cda24d6d746b158bce4d0bd142df888a"
    },
    {
      "id": 18006874148,
      "name": "NEMESIS-nonFFT-shifted-Euler-42",
      "digest": "sha256:9281ad349e9cac4e4310e8f771559ff9dea2730ed94b8b5cd53b71c052d738a1"
    }
  ],
  "stats": [
    {
      "N": 26,
      "Qsp": {
        "direct": [
          0.552654218968029,
          0.5526542190017361
        ],
        "shift": [
          0.5526526492339326,
          0.5526526492688201
        ],
        "difference": -0.0000015697335061792828,
        "center_diff": 4.85968261410008e-7,
        "directional_diff": -0.0000020557017676031686,
        "width": 3.370703716143453e-11,
        "cont": [
          -341987009.2965489,
          341985497.04747593
        ]
      },
      "QKsp": {
        "direct": [
          0.14229186923865586,
          0.14229186929391852
        ],
        "shift": [
          0.14229267815517185,
          0.14229267821222064
        ],
        "difference": 8.0891740905642e-7,
        "center_diff": 0.0000028646191766457108,
        "directional_diff": -0.0000020557017676031686,
        "width": 5.52626555627711e-11,
        "cont": [
          -2733721543.4850125,
          2733707038.730448
        ]
      },
      "cross": {
        "direct": [
          105.12501475995903,
          105.12501476743215
        ],
        "alt": [
          106.43177808612622,
          106.43177812675772
        ],
        "shift": [
          105.20645323063421,
          105.20645323836273
        ],
        "shift_alt": [
          103.88454917244138,
          103.88454921842023
        ],
        "unshifted_diff": 1.306763342746379,
        "shift_diff": -1.321904039067661
      }
    },
    {
      "N": 42,
      "Qsp": {
        "direct": [
          0.5526539989067077,
          0.5526539989936194
        ],
        "shift": [
          0.5526529322466265,
          0.5526529323342232
        ],
        "difference": -0.000001066659738757636,
        "center_diff": -2.177332069086546e-7,
        "directional_diff": -8.489265318212258e-7,
        "width": 8.691170005903359e-11,
        "cont": [
          -144323278.46979463,
          144322348.99763748
        ]
      },
      "QKsp": {
        "direct": [
          0.1422928029793912,
          0.14229280312233034
        ],
        "shift": [
          0.14229180800541738,
          0.14229180814947562
        ],
        "difference": -9.949734142700173e-7,
        "center_diff": -1.4604688247654707e-7,
        "directional_diff": -8.489265318212258e-7,
        "width": 1.4293913275231773e-10,
        "cont": [
          -1048710285.2252054,
          1048701366.2095348
        ]
      },
      "cross": {
        "direct": [
          105.16562434060934,
          105.16562436086475
        ],
        "alt": [
          105.45181354952553,
          105.45181366251929
        ],
        "shift": [
          105.17149595106355,
          105.1714959719117
        ],
        "shift_alt": [
          104.8853456963991,
          104.88534581330289
        ],
        "unshifted_diff": 0.28618925528535044,
        "shift_diff": -0.28615020663663415
      }
    },
    {
      "N": 58,
      "Qsp": {
        "direct": [
          0.5526535043911448,
          0.5526535045535446
        ],
        "shift": [
          0.5526534258877717,
          0.5526534260502971
        ],
        "difference": -7.85033102967958e-8,
        "center_diff": -1.3344159888184493e-8,
        "directional_diff": -6.515915032534458e-8,
        "width": 1.6239976030618664e-10,
        "cont": [
          -82542431.3438087,
          82541763.08857563
        ]
      },
      "QKsp": {
        "direct": [
          0.14229234393104795,
          0.14229234419857212
        ],
        "shift": [
          0.142292266120323,
          0.14229226638808076
        ],
        "difference": -7.781060815115204e-8,
        "center_diff": -1.2651457825807455e-8,
        "directional_diff": -6.515915032534458e-8,
        "width": 2.6752416948383484e-10,
        "cont": [
          -550479291.4830134,
          550472876.1518486
        ]
      },
      "cross": {
        "direct": [
          105.16912878440446,
          105.16912882442435
        ],
        "alt": [
          105.17723400346743,
          105.17723422246117
        ],
        "shift": [
          105.167921141296,
          105.16792118098061
        ],
        "shift_alt": [
          105.15979353985047,
          105.15979376353957
        ],
        "unshifted_diff": 0.008105308549886558,
        "shift_diff": -0.008127509443283998
      }
    },
    {
      "N": 74,
      "Qsp": {
        "direct": [
          0.5526534648897123,
          0.5526534651499885
        ],
        "shift": [
          0.552653465303364,
          0.5526534655632293
        ],
        "difference": 4.134461661919886e-10,
        "center_diff": -1.545524819235311e-10,
        "directional_diff": 5.679987175044587e-10,
        "width": 2.6027613397872074e-10,
        "cont": [
          -54865884.63431957,
          54865364.615482755
        ]
      },
      "QKsp": {
        "direct": [
          0.14229230479930344,
          0.14229230522825778
        ],
        "shift": [
          0.1422923051026146,
          0.14229230553132705
        ],
        "difference": 3.0319022292779607e-10,
        "center_diff": -2.648085084544505e-10,
        "directional_diff": 5.679987175044587e-10,
        "width": 4.289543442670407e-10,
        "cont": [
          -338505878.0211536,
          338500883.490606
        ]
      },
      "cross": {
        "direct": [
          105.1685881302467,
          105.16858819402412
        ],
        "alt": [
          105.16575779312262,
          105.16575815767484
        ],
        "shift": [
          105.16846158597595,
          105.16846165035555
        ],
        "shift_alt": [
          105.1712923977145,
          105.17129277102491
        ],
        "unshifted_diff": -0.0028301867366877786,
        "shift_diff": 0.0028309662039447403
      }
    }
  ],
  "rows": [
    {
      "lane": "audit (58)",
      "rows": [
        {
          "N": 58,
          "shift": 0,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.432838672194849,
                    0.432838672329892
                  ],
                  "physical_directional": [
                    0.11981483219629648,
                    0.11981483222365186
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.5526535043911448,
                  0.5526535045535446
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.02247751173475165,
                    0.022477511974920098
                  ],
                  "physical_directional": [
                    0.11981483219629648,
                    0.11981483222365186
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.14229234393104795,
                  0.14229234419857212
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.3997063660067,
              -1491.399706181231
            ],
            "Fisher_Hessian": [
              -289.5352116865884,
              -289.53521159573944
            ],
            "density_gradient_cross": [
              105.16912878440446,
              105.16912882442435
            ],
            "density_log_gradient": [
              159.9734986396207,
              159.9734987098846
            ],
            "density_square": [
              -154.98672401358016,
              -154.98672395823039
            ]
          },
          "cross_alt": [
            105.17723400346743,
            105.17723422246117
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -54825865.1179344,
                    54825196.62307167
                  ],
                  "physical_directional": [
                    -27716566.2258742,
                    27716566.465503864
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -82542431.3438087,
                  82541763.08857563
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -522762725.25713843,
                    522756309.68634397
                  ],
                  "physical_directional": [
                    -27716566.2258742,
                    27716566.465503864
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -550479291.4830134,
                  550472876.1518486
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 17398.28059319465,
            "C0": 1815.2150859797828,
            "V0": 30024.07723720538,
            "Vb": 300240.7723720538,
            "F0": 63923.191448080535,
            "Fb": 639231.9144808054,
            "mix": 127846.38289616107,
            "strain0": 63923.191448080535,
            "strainb": 639231.9144808054,
            "Fisher_strain": 54711137443.72219,
            "H0": 392255.25359213416,
            "Hb": 3922552.5359213417,
            "Fisher_Hessian": 103617182426221940,
            "density_gradient_cross": 1738316690.9034336,
            "density_gradient_cross_alt": 482860547133.64825,
            "density_log_gradient": 240734917390.56714,
            "density_square": 130388501.76556392,
            "directional_1/100": 28522991.49457359,
            "directional_1/10000": 27724573.35531497,
            "directional_1/1000000": 27716646.410061095,
            "directional_1/100000000": 27716567.14633217,
            "directional_0": 27716566.345689025
          }
        },
        {
          "N": 58,
          "shift": 1,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.4328386588505624,
                    0.43283865898585877
                  ],
                  "physical_directional": [
                    0.11981476703721004,
                    0.11981476706443762
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.5526534258877717,
                  0.5526534260502971
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.022477499083113136,
                    0.02247749932364296
                  ],
                  "physical_directional": [
                    0.11981476703721004,
                    0.11981476706443762
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.142292266120323,
                  0.14229226638808076
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.3999032067643,
              -1491.3999030218806
            ],
            "Fisher_Hessian": [
              -289.51935488224,
              -289.5193547909887
            ],
            "density_gradient_cross": [
              105.167921141296,
              105.16792118098061
            ],
            "density_log_gradient": [
              159.98172563207743,
              159.9817257009062
            ],
            "density_square": [
              -154.9861791283921,
              -154.98617907255112
            ]
          },
          "cross_alt": [
            105.15979353985047,
            105.15979376353957
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -54825865.11769054,
                    54825196.62282778
                  ],
                  "physical_directional": [
                    -27716566.225874264,
                    27716566.4655038
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -82542431.3435649,
                  82541763.08833168
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -522762725.25678176,
                    522756309.68598723
                  ],
                  "physical_directional": [
                    -27716566.225874264,
                    27716566.4655038
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -550479291.4826568,
                  550472876.1514918
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 17398.28059319465,
            "C0": 1815.2150859797828,
            "V0": 30024.07723720538,
            "Vb": 300240.7723720538,
            "F0": 63923.191448080535,
            "Fb": 639231.9144808054,
            "mix": 127846.38289616107,
            "strain0": 63923.191448080535,
            "strainb": 639231.9144808054,
            "Fisher_strain": 54711137443.72219,
            "H0": 392255.25359213416,
            "Hb": 3922552.5359213417,
            "Fisher_Hessian": 103617182426221940,
            "density_gradient_cross": 1738316690.9034336,
            "density_gradient_cross_alt": 482860547133.64825,
            "density_log_gradient": 240734917390.56714,
            "density_square": 130388501.76556392,
            "directional_1/100": 28522991.49457359,
            "directional_1/10000": 27724573.35531497,
            "directional_1/1000000": 27716646.410061095,
            "directional_1/100000000": 27716567.14633217,
            "directional_0": 27716566.345689025
          }
        }
      ],
      "strip": [
        "2026-12-27T23:32:06.1718621Z STRIP_AXIS 0 1/1024 0.056640625",
        "2026-12-27T23:32:06.1773122Z STRIP_AXIS 1 1/2048 0.0283203125",
        "2026-12-27T23:32:06.1826981Z STRIP_AXIS 2 1/512 0.11328125"
      ]
    },
    {
      "lane": "audit (26)",
      "rows": [
        {
          "N": 26,
          "shift": 0,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.4328384107370065,
                    0.4328384107648566
                  ],
                  "physical_directional": [
                    0.11981580823102327,
                    0.11981580823687876
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.552654218968029,
                  0.5526542190017361
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.02247606100763277,
                    0.02247606105703959
                  ],
                  "physical_directional": [
                    0.11981580823102327,
                    0.11981580823687876
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.14229186923865586,
                  0.14229186929391852
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.3916421197396,
              -1491.391642083403
            ],
            "Fisher_Hessian": [
              -290.089624173321,
              -290.0896241563544
            ],
            "density_gradient_cross": [
              105.12501475995903,
              105.12501476743215
            ],
            "density_log_gradient": [
              159.5395636863055,
              159.53956369920715
            ],
            "density_square": [
              -155.03865294884116,
              -155.03865293853343
            ]
          },
          "cross_alt": [
            106.43177808612622,
            106.43177812675772
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -279322543.66475075,
                    279321031.17604613
                  ],
                  "physical_directional": [
                    -62664465.631797746,
                    62664465.87142937
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -341987009.2965489,
                  341985497.04747593
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -2671057077.8532114,
                    2671042572.859015
                  ],
                  "physical_directional": [
                    -62664465.631797746,
                    62664465.87142937
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -2733721543.4850125,
                  2733707038.730448
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 39335.70073079696,
            "C0": 4104.012022126784,
            "V0": 67881.41705147843,
            "Vb": 678814.1705147843,
            "F0": 144523.24868018157,
            "Fb": 1445232.4868018157,
            "mix": 289046.49736036314,
            "strain0": 144523.24868018157,
            "strainb": 1445232.4868018157,
            "Fisher_strain": 123696204029.65288,
            "H0": 886842.275408835,
            "Hb": 8868422.754088352,
            "Fisher_Hessian": 234267366067775070,
            "density_gradient_cross": 3930131105.953743,
            "density_gradient_cross_alt": 1091692629268.1327,
            "density_log_gradient": 544274195716.8124,
            "density_square": 294793070.3827833,
            "directional_1/100": 64487713.30640058,
            "directional_1/10000": 62682568.8090664,
            "directional_1/1000000": 62664646.76924626,
            "directional_1/100000000": 62664467.561788574,
            "directional_0": 62664465.75161354
          }
        },
        {
          "N": 26,
          "shift": 1,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.4328388967047268,
                    0.4328388967336591
                  ],
                  "physical_directional": [
                    0.1198137525292066,
                    0.11981375253516023
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.5526526492339326,
                  0.5526526492688201
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.022478925625965426,
                    0.022478925677060228
                  ],
                  "physical_directional": [
                    0.1198137525292066,
                    0.11981375253516023
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.14229267815517185,
                  0.14229267821222064
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.4082702636224,
              -1491.4082702266223
            ],
            "Fisher_Hessian": [
              -288.93539780355616,
              -288.93539778503356
            ],
            "density_gradient_cross": [
              105.20645323063421,
              105.20645323836273
            ],
            "density_log_gradient": [
              160.42824976413303,
              160.42824977754643
            ],
            "density_square": [
              -154.93365439931168,
              -154.9336543869154
            ]
          },
          "cross_alt": [
            103.88454917244138,
            103.88454921842023
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -279322543.0261522,
                    279321030.5374486
                  ],
                  "physical_directional": [
                    -62664465.6317998,
                    62664465.87142731
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -341987008.6579524,
                  341985496.4088763
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -2671057076.338862,
                    2671042571.3446712
                  ],
                  "physical_directional": [
                    -62664465.6317998,
                    62664465.87142731
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -2733721541.970665,
                  2733707037.216102
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 39335.70073079696,
            "C0": 4104.012022126784,
            "V0": 67881.41705147843,
            "Vb": 678814.1705147843,
            "F0": 144523.24868018157,
            "Fb": 1445232.4868018157,
            "mix": 289046.49736036314,
            "strain0": 144523.24868018157,
            "strainb": 1445232.4868018157,
            "Fisher_strain": 123696204029.65288,
            "H0": 886842.275408835,
            "Hb": 8868422.754088352,
            "Fisher_Hessian": 234267366067775070,
            "density_gradient_cross": 3930131105.953743,
            "density_gradient_cross_alt": 1091692629268.1327,
            "density_log_gradient": 544274195716.8124,
            "density_square": 294793070.3827833,
            "directional_1/100": 64487713.30640058,
            "directional_1/10000": 62682568.8090664,
            "directional_1/1000000": 62664646.76924626,
            "directional_1/100000000": 62664467.561788574,
            "directional_0": 62664465.75161354
          }
        }
      ],
      "strip": [
        "2026-12-27T23:31:02.3283021Z STRIP_AXIS 0 1/1024 0.025390625",
        "2026-12-27T23:31:02.3330747Z STRIP_AXIS 1 1/2048 0.0126953125",
        "2026-12-27T23:31:02.3377567Z STRIP_AXIS 2 1/512 0.05078125"
      ]
    },
    {
      "lane": "audit (74)",
      "rows": [
        {
          "N": 74,
          "shift": 0,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.4328386655596858,
                    0.4328386657765179
                  ],
                  "physical_directional": [
                    0.11981479933002721,
                    0.1198147993734698
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.5526534648897123,
                  0.5526534651499885
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.0224775054692764,
                    0.02247750585478781
                  ],
                  "physical_directional": [
                    0.11981479933002721,
                    0.1198147993734698
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.14229230479930344,
                  0.14229230522825778
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.3998049936095,
              -1491.3998046936279
            ],
            "Fisher_Hessian": [
              -289.52440837316436,
              -289.52440822013597
            ],
            "density_gradient_cross": [
              105.1685881302467,
              105.16858819402412
            ],
            "density_log_gradient": [
              159.97866571854885,
              159.97866583208003
            ],
            "density_square": [
              -154.9863164808628,
              -154.98631638979757
            ]
          },
          "cross_alt": [
            105.16575779312262,
            105.16575815767484
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -33287455.829496056,
                    33286935.57102964
                  ],
                  "physical_directional": [
                    -21578428.80482347,
                    21578429.044453066
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -54865884.63431957,
                  54865364.615482755
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -316927449.21632975,
                    316922454.4461525
                  ],
                  "physical_directional": [
                    -21578428.80482347,
                    21578429.044453066
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -338505878.0211536,
                  338500883.490606
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 13545.261838450375,
            "C0": 1413.2180652520303,
            "V0": 23374.93468761519,
            "Vb": 233749.34687615192,
            "F0": 49766.85140000871,
            "Fb": 497668.5140000871,
            "mix": 99533.70280001742,
            "strain0": 49766.85140000871,
            "strainb": 497668.5140000871,
            "Fisher_strain": 42594818869.851845,
            "H0": 305387.5335903243,
            "Hb": 3053875.3359032427,
            "Fisher_Hessian": 80670195609500750,
            "density_gradient_cross": 1353353262.8134294,
            "density_gradient_cross_alt": 375927187666.3957,
            "density_log_gradient": 187422229523.35318,
            "density_square": 101512997.07065292,
            "directional_1/100": 22206262.62998818,
            "directional_1/10000": 21584662.6966323,
            "directional_1/1000000": 21578491.257901695,
            "directional_1/100000000": 21578429.547970448,
            "directional_0": 21578428.92463826
          }
        },
        {
          "N": 74,
          "shift": 1,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.4328386654053214,
                    0.43283866562177736
                  ],
                  "physical_directional": [
                    0.11981479989804329,
                    0.11981479994145115
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.552653465303364,
                  0.5526534655632293
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.022477505204571476,
                    0.022477505589875716
                  ],
                  "physical_directional": [
                    0.11981479989804329,
                    0.11981479994145115
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.1422923051026146,
                  0.14229230553132705
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.3998046963698,
              -1491.3998043961453
            ],
            "Fisher_Hessian": [
              -289.5301924391934,
              -289.53019228445186
            ],
            "density_gradient_cross": [
              105.16846158597595,
              105.16846165035555
            ],
            "density_log_gradient": [
              159.9765488444764,
              159.97654895893731
            ],
            "density_square": [
              -154.98658747555197,
              -154.98658738326836
            ]
          },
          "cross_alt": [
            105.1712923977145,
            105.17129277102491
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -33287455.82954448,
                    33286935.571078062
                  ],
                  "physical_directional": [
                    -21578428.80482347,
                    21578429.044453066
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -54865884.634368,
                  54865364.61553118
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -316927449.21639216,
                    316922454.4462149
                  ],
                  "physical_directional": [
                    -21578428.80482347,
                    21578429.044453066
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -338505878.02121603,
                  338500883.4906684
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 13545.261838450375,
            "C0": 1413.2180652520303,
            "V0": 23374.93468761519,
            "Vb": 233749.34687615192,
            "F0": 49766.85140000871,
            "Fb": 497668.5140000871,
            "mix": 99533.70280001742,
            "strain0": 49766.85140000871,
            "strainb": 497668.5140000871,
            "Fisher_strain": 42594818869.851845,
            "H0": 305387.5335903243,
            "Hb": 3053875.3359032427,
            "Fisher_Hessian": 80670195609500750,
            "density_gradient_cross": 1353353262.8134294,
            "density_gradient_cross_alt": 375927187666.3957,
            "density_log_gradient": 187422229523.35318,
            "density_square": 101512997.07065292,
            "directional_1/100": 22206262.62998818,
            "directional_1/10000": 21584662.6966323,
            "directional_1/1000000": 21578491.257901695,
            "directional_1/100000000": 21578429.547970448,
            "directional_0": 21578428.92463826
          }
        }
      ],
      "strip": [
        "2026-12-27T23:31:44.9335142Z STRIP_AXIS 0 1/1024 0.072265625",
        "2026-12-27T23:31:44.9389073Z STRIP_AXIS 1 1/2048 0.0361328125",
        "2026-12-27T23:31:44.9442485Z STRIP_AXIS 2 1/512 0.14453125"
      ]
    },
    {
      "lane": "audit (42)",
      "rows": [
        {
          "N": 42,
          "shift": 0,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.43283877449472324,
                    0.43283877456684333
                  ],
                  "physical_directional": [
                    0.11981522441198521,
                    0.11981522442677539
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.5526539989067077,
                  0.5526539989936194
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.022477578567406172,
                    0.022477578695554782
                  ],
                  "physical_directional": [
                    0.11981522441198521,
                    0.11981522442677539
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.1422928029793912,
                  0.14229280312233034
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.3982310419542,
              -1491.3982309450917
            ],
            "Fisher_Hessian": [
              -289.6823469850549,
              -289.68234693775383
            ],
            "density_gradient_cross": [
              105.16562434060934,
              105.16562436086475
            ],
            "density_log_gradient": [
              159.88053317895537,
              159.88053321588248
            ],
            "density_square": [
              -155.006047888326,
              -155.00604785894706
            ]
          },
          "cross_alt": [
            105.45181354952553,
            105.45181366251929
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -105790303.2990214,
                    105789373.5872338
                  ],
                  "physical_directional": [
                    -38532975.17077305,
                    38532975.4104035
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -144323278.46979463,
                  144322348.99763748
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -1010177310.0544316,
                    1010168390.7991304
                  ],
                  "physical_directional": [
                    -38532975.17077305,
                    38532975.4104035
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -1048710285.2252054,
                  1048701366.2095348
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 24187.933725784027,
            "C0": 2523.5999917654126,
            "V0": 41740.961006849306,
            "Vb": 417409.61006849306,
            "F0": 88868.98978333615,
            "Fb": 888689.8978333615,
            "mix": 177737.9795666723,
            "strain0": 88868.98978333615,
            "strainb": 888689.8978333615,
            "Fisher_strain": 76062083897.39864,
            "H0": 545330.4398734121,
            "Hb": 5453304.398734121,
            "Fisher_Hessian": 144053545122545580,
            "density_gradient_cross": 2416685475.060749,
            "density_gradient_cross_alt": 671294692159.1038,
            "density_log_gradient": 334680630945.2474,
            "density_square": 181271882.7696603,
            "directional_1/100": 39654107.96804115,
            "directional_1/10000": 38544107.03688533,
            "directional_1/1000000": 38533086.60009318,
            "directional_1/100000000": 38532976.40368251,
            "directional_0": 38532975.29058825
          }
        },
        {
          "N": 42,
          "shift": 1,
          "Euler": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.432838556761109,
                    0.43283855683404376
                  ],
                  "physical_directional": [
                    0.11981437548551824,
                    0.11981437550017875
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.5526529322466265,
                  0.5526529323342232
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    0.022477432519899306,
                    0.022477432649296695
                  ],
                  "physical_directional": [
                    0.11981437548551824,
                    0.11981437550017875
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  0.14229180800541738,
                  0.14229180814947562
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "unscaled_Fisher": {
            "weighted_vorticity_Hessian": [
              -1491.4013779399675,
              -1491.4013778426897
            ],
            "Fisher_Hessian": [
              -289.3725002297536,
              -289.3725001812526
            ],
            "density_gradient_cross": [
              105.17149595106355,
              105.1714959719117
            ],
            "density_log_gradient": [
              160.07457846909057,
              160.0745785045112
            ],
            "density_square": [
              -154.96684823580213,
              -154.96684820684703
            ]
          },
          "cross_alt": [
            104.8853456963991,
            104.88534581330289
          ],
          "Euler_continuum": {
            "nu": "0",
            "terms": {
              "Qsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -105790303.2738528,
                    105789373.56206477
                  ],
                  "physical_directional": [
                    -38532975.1707739,
                    38532975.41040265
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -144323278.4446269,
                  144322348.9724676
                ]
              },
              "QKsp": {
                "raw_terms": {
                  "centered_stretching_variance": [
                    -1010177310.0130336,
                    1010168390.7577322
                  ],
                  "physical_directional": [
                    -38532975.1707739,
                    38532975.41040265
                  ],
                  "mixed_div_FJ": [
                    0,
                    0
                  ],
                  "mixed_gradient_q": [
                    0,
                    0
                  ],
                  "weighted_strain": [
                    0,
                    0
                  ],
                  "Fisher_strain": [
                    0,
                    0
                  ],
                  "Fisher_viscous_total": [
                    0,
                    0
                  ]
                },
                "raw_total": [
                  -1048710285.1838083,
                  1048701366.1681356
                ]
              }
            },
            "V_components": {
              "weighted_vorticity_Hessian": [
                0,
                0
              ],
              "Fisher_Hessian": [
                0,
                0
              ],
              "density_gradient_cross": [
                0,
                0
              ],
              "density_log_gradient": [
                0,
                0
              ],
              "density_square": [
                0,
                0
              ]
            }
          },
          "errors": {
            "B": 24187.933725784027,
            "C0": 2523.5999917654126,
            "V0": 41740.961006849306,
            "Vb": 417409.61006849306,
            "F0": 88868.98978333615,
            "Fb": 888689.8978333615,
            "mix": 177737.9795666723,
            "strain0": 88868.98978333615,
            "strainb": 888689.8978333615,
            "Fisher_strain": 76062083897.39864,
            "H0": 545330.4398734121,
            "Hb": 5453304.398734121,
            "Fisher_Hessian": 144053545122545580,
            "density_gradient_cross": 2416685475.060749,
            "density_gradient_cross_alt": 671294692159.1038,
            "density_log_gradient": 334680630945.2474,
            "density_square": 181271882.7696603,
            "directional_1/100": 39654107.96804115,
            "directional_1/10000": 38544107.03688533,
            "directional_1/1000000": 38533086.60009318,
            "directional_1/100000000": 38532976.40368251,
            "directional_0": 38532975.29058825
          }
        }
      ],
      "strip": [
        "2026-12-27T23:30:57.0979133Z STRIP_AXIS 0 1/1024 0.041015625",
        "2026-12-27T23:30:57.1010574Z STRIP_AXIS 1 1/2048 0.0205078125",
        "2026-12-27T23:30:57.1041467Z STRIP_AXIS 2 1/512 0.08203125"
      ]
    }
  ]
}
```
