# Independent C12 spatial Qsp/QKsp direct full-field audit

Run52180596005 all4 jobs success, 20 actual full snapshots no new PDE. Source9364dcf894dd8e49b7cede4ee06d863586ffb2a2, admission73a5537d. Direct seven spatial contractions, all five Fisher-Hessian signed viscosity contractions (including integrated Laplacian equivalence), independently compare to scalar temporal recovery. Maximum relative error 7.645242420590669e-14. Original F untouched. All terms signed. At t=.60 direct Qsp=2476560.449006287 and QKsp=270561.502659311. Dominant raw source centered variance .496548559906, directional .011936784574, mixed q .000480723245, strain +.000404325341, Fisher strain+.00003357258, full Fisher viscous −9.36166e−7. Mixed FJ changes sign in samples between .30 and .45, not universal or certified root. Qsp decreases from3433614.091058615, QKsp from309111.327421324. H-G and H-V pairings negative at all 5 sampled points; at .60 H-G−.000601252221, H-V−.00000289357, G-V−.0327524716, Gram eigs positive; no uniform coercivity from finite data. Geometry directional term grows while main centered variance falls. Physical PS net persists positive; original F separately positive.

Sampled signed scalar harmonic response rate 0.00686→770.85932, L sampled .08631758 at .60. Sparse trapezoids fine5=156.58365411446448, coarse3=170.0737787219551; discrepancy -13.490124607490628, no converged/certified cumulative integral. Actual source only, no true continuum record, no new reserve debit. No conclusion that harmonic cost outruns net source, no global proof.

```json
{
  "maxDirectRelativeError": 7.645242420590669e-14,
  "artifacts": [
    {
      "id": 18004503029,
      "name": "C12-direct-Qsp-Gram-N48-half",
      "digest": "sha256:39b40c009d64b9a788df8d41caf603f550d46fe00589b5d73f4ab59a05616e9d"
    },
    {
      "id": 18003513085,
      "name": "C12-direct-Qsp-Gram-N48-quarter",
      "digest": "sha256:273d6bf9ce80fc77948b73e6aa92c460272dccf8c9f6d0d4ccca46e9c71e7d67"
    },
    {
      "id": 18003208949,
      "name": "C12-direct-Qsp-Gram-N64-spatial",
      "digest": "sha256:0af0dfb83d80d2aa062a82d43ffe33703b6b2336a6a77612f194904caece7d45"
    },
    {
      "id": 18003088511,
      "name": "C12-direct-Qsp-Gram-N48-primary",
      "digest": "sha256:dc942270a9579fe93a5e47ac9ba19d9e4f803e6a740db12e5f22396649a23594"
    }
  ],
  "lanes": [
    {
      "lane": "audit (N48-half, 96, 18000594479, e50e89d3f2c221e26da1c9a9098fcb9e77ad6408d19ea0a166ca9f41b6d64be6)",
      "rows": [
        {
          "t": 0,
          "field_sha": "03e91c8d6c0b120f278060a96a897d7a90253127f2d2814040b277b8b60a29c2",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5884963265588297,
                "physical_directional": 0.000006171415246533254,
                "mixed_div_FJ": -1.3727281436720171e-12,
                "mixed_gradient_q": 0.0000018290849764669683,
                "weighted_strain": 0.000001378986689651294,
                "Fisher_strain": 1.0174208864941557e-7,
                "Fisher_viscous_total": -5.531512227085057e-7
              },
              "direct": 3433614.0910586147,
              "independent_scalar_recovery": 3433614.091058638,
              "relative_error": 6.780920554239811e-15
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05297026627416036,
                "physical_directional": 0.000006171415246533254,
                "mixed_div_FJ": -1.3727281436711302e-12,
                "mixed_gradient_q": 0.00000285779687913183,
                "weighted_strain": 0.000001378986689651294,
                "Fisher_strain": 1.0174208864941557e-7,
                "Fisher_viscous_total": -5.531512227085057e-7
              },
              "direct": 309111.32742132375,
              "independent_scalar_recovery": 309111.3274213474,
              "relative_error": 7.645242420590669e-14
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.77456554332389e-7,
            "Fisher_Hessian": -3.0320554620427604e-7,
            "density_gradient_cross": 1.96825587374819e-7,
            "density_log_gradient": 2.988391380867506e-7,
            "density_square": -2.6815384763341035e-7
          },
          "gram_H_G_V": [
            [
              0.000099994713223953,
              -0.00008990241088483688,
              -1.500063302161611e-8
            ],
            [
              -0.00008990241088483688,
              0.013847341340380157,
              -0.00003161744387819488
            ],
            [
              -1.500063302161611e-8,
              -0.00003161744387819488,
              56.27960440064727
            ]
          ],
          "Gram_eigenvalues": [
            0.00009940681083923102,
            0.013847929224998072,
            56.279604400665036
          ],
          "record": {
            "product": 1.0001014332539193,
            "product_log_rate": 0.0003996789866403352,
            "scalar_signed_per_s": 17.149426705584958,
            "alpha_harmonic_response_per_s": 17.149426705584958,
            "clock_rate": 0.0004000405733015681,
            "Mprod_sampled": 1.00010143325392,
            "L_sampled": 0,
            "harmonic_weight": 1,
            "harmonic_signed_physical_rate": 0.006860466491095429
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0,
            "N": 48,
            "L": 96,
            "field_sha": "03e91c8d6c0b120f278060a96a897d7a90253127f2d2814040b277b8b60a29c2",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999999999999997,
            "Z": 1.0001014332539198,
            "A": 1.0006042828775081,
            "p": 0.0005999603396955693,
            "c": 1.0001014332539202,
            "chi": 1.999096125029897,
            "Y": 3.0755698363473023,
            "xi": 0.4997739290875547,
            "Kc": 1.0004013246615013,
            "De": 1.3897131823009645,
            "cutoffs": {
              "K": 1.0000202858277376,
              "D": 1.0000000000000002,
              "B": 1.000025357348971,
              "M_sampled": 1.0001014332539202,
              "Mprime_diagnostic": 0.00079980067809909,
              "K_log_prime": 0.00015994391198838044,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024998677970304006,
              "Eprime": -2.000494289800602e-8,
              "full_C": -6.000253208747921e-12,
              "full_D": 0.000099994713223953,
              "full_JAA": -4.9567113209696096e-21,
              "C_minus_4pE": -5.99988615612237e-8,
              "normalized_physical_derivative": -6.997509553288974e-8,
              "Eh": 0.000024998677970304006,
              "Ehprime": -2.000494289800602e-8,
              "Dh": 0.000099994713223953,
              "Hnorm2": 0.000099994713223953,
              "edge": 0,
              "C_h": -6.000253208747921e-12,
              "C_low_donor": 0,
              "C_high_donor": -6.000253208747921e-12,
              "JAA": -4.9567113209696096e-21,
              "Pex": 0,
              "Mmotion": 0
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479346109e-12,
              "derivative_Reynolds": -4.000568729206719e-12,
              "identity_error": 1.950918399403387e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479346109e-12,
              "derivative_Reynolds": -4.000568729206719e-12,
              "identity_error": 1.950918399403387e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 0,
              "LH": 0,
              "HH": -6.000253208828155e-12
            },
            "joint_geometry": {
              "QG_norm2": 0.013847341340380157,
              "QV_norm2": 56.27960440064727,
              "signed_cross": -0.00006323488775638976,
              "QW_norm2": 56.29338850709989,
              "pressure_G": -0.00008990241088483688,
              "pressure_transport": -1.500063302161611e-8,
              "actual_signed_Nh": -0.000139914768129835,
              "negative_square": -28.146834168318072,
              "positive_square": 28.146694253549946,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 312.420091841391,
              "eh_s": -2186.49995159802,
              "pressure_R_after_damp": -1654.2208147491865,
              "scalar_reaction": 17.149426705584958,
              "normalization_reaction": 780.4148231059035,
              "activation_return": 250114855.03908733,
              "Sp": 159.89865841767207,
              "Sp_s": 250362857.6676124,
              "Ib_s": 1561383.1691330138,
              "PS_net_s": 251924240.8367454,
              "PS_net_physical": 100779.91773289395,
              "original_shifted_F_physical": 2316.310704842803,
              "signed_terms": {
                "spatial_Q_recovered": 1716030.8052587684,
                "spatial_YQK_recovered": 95026.36264078126,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 0,
                "moving_output": 0,
                "negative_completed_square": -175784677.13460532,
                "positive_completed_square": 175783803.32861367,
                "negative_edge": 0,
                "normalization_reaction": -780.4148231059035,
                "scalar_reaction": -17.149426705584958,
                "activation": 250114855.03908733
              },
              "Qsp_recovered": 3433614.091058638,
              "QKsp_recovered": 309111.3274213474
            },
            "identity_errors": {
              "E_p": 6.673693182077827e-21,
              "E_h": 6.673693182077827e-21,
              "donor": 0,
              "Reynolds_legs": 8.023409603694285e-23,
              "transport_merge": 2.5368967642511316e-19,
              "projection_pair": 1.3552527156068805e-20,
              "one_square": 2.920840652675949e-15,
              "PS_total_ledger": 0
            }
          }
        },
        {
          "t": 0.15,
          "field_sha": "9b7994d53c8e05edde1b7d9aafb7dd6176e8428981daa6b643cce091b4ba7b5a",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5819106035941747,
                "physical_directional": 0.001057249023967542,
                "mixed_div_FJ": -7.408013604179425e-11,
                "mixed_gradient_q": 0.00011651858185224465,
                "weighted_strain": 0.00008858586430816278,
                "Fisher_strain": 0.000006589167882028077,
                "Fisher_viscous_total": -5.72926926842628e-7
              },
              "direct": 3361454.8729540077,
              "independent_scalar_recovery": 3361454.872954014,
              "relative_error": 1.9394156008940522e-15
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.052276103926851815,
                "physical_directional": 0.001057249023967542,
                "mixed_div_FJ": -7.408013604180862e-11,
                "mixed_gradient_q": 0.00018206456789069997,
                "weighted_strain": 0.00008858586430816278,
                "Fisher_strain": 0.000006589167882028077,
                "Fisher_viscous_total": -5.72926926842628e-7
              },
              "direct": 309009.18882017425,
              "independent_scalar_recovery": 309009.18882018013,
              "relative_error": 1.9025239264588098e-14
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.934987668508381e-7,
            "Fisher_Hessian": -3.0500526221149054e-7,
            "density_gradient_cross": 1.952229843137416e-7,
            "density_log_gradient": 2.999068408415157e-7,
            "density_square": -2.695527229355566e-7
          },
          "gram_H_G_V": [
            [
              0.00009998263775924597,
              -0.00023733212460113427,
              -9.37584304647928e-7
            ],
            [
              -0.00023733212460113427,
              0.15238210226316812,
              -0.005113164435021504
            ],
            [
              -9.37584304647928e-7,
              -0.005113164435021504,
              56.269520643441666
            ]
          ],
          "Gram_eigenvalues": [
            0.0000996127544441812,
            0.1523820062558153,
            56.269521109332324
          ],
          "record": {
            "product": 1.00578538693263,
            "product_log_rate": 0.07494443388865528,
            "scalar_signed_per_s": 96936.50713404155,
            "alpha_harmonic_response_per_s": 96936.50713404155,
            "clock_rate": 0.00040236253514272405,
            "Mprod_sampled": 1.0057853869326305,
            "L_sampled": 0.005667287739940474,
            "harmonic_weight": 0.9943646494133496,
            "harmonic_signed_physical_rate": 38.783819692482446
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.15,
            "N": 48,
            "L": 96,
            "field_sha": "9b7994d53c8e05edde1b7d9aafb7dd6176e8428981daa6b643cce091b4ba7b5a",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999398778217943,
            "Z": 1.005845860576707,
            "A": 1.0180727570401586,
            "p": 0.0378758293789282,
            "c": 1.00590633785681,
            "chi": 187.26096453555587,
            "Y": 21.460669920951663,
            "xi": 0.9946598587565743,
            "Kc": 1.006212802379295,
            "De": 1.3987508996707219,
            "cutoffs": {
              "K": 1.0011664477386972,
              "D": 1.0000360750420585,
              "B": 1.0014883784891113,
              "M_sampled": 1.0058458605767073,
              "Mprime_diagnostic": 0.07578726329059307,
              "K_log_prime": 0.015069359284759606,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.00002499564951074676,
              "Eprime": -2.0371553608681752e-8,
              "full_C": -3.750337218595701e-10,
              "full_D": 0.00009998263775924597,
              "full_JAA": -1.916258204648398e-11,
              "C_minus_4pE": -0.0000037872988580599975,
              "normalized_physical_derivative": -0.000003752878940830829,
              "Eh": 0.00002499564951074676,
              "Ehprime": -2.0371553608681752e-8,
              "Dh": 0.00009998263775924597,
              "Hnorm2": 0.00009998263775924597,
              "edge": 0,
              "C_h": -3.750337218595701e-10,
              "C_low_donor": 0,
              "C_high_donor": -3.750337218595701e-10,
              "JAA": -1.916258204648398e-11,
              "Pex": 5.483906537478563e-178,
              "Mmotion": -4.995769452741178e-174
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.24915207906731e-10,
              "derivative_Reynolds": -2.501185139530165e-10,
              "identity_error": 1.7743024139262444e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -3.4674284044265496e-178,
              "strain": -1.24915207906731e-10,
              "derivative_Reynolds": -2.501185139530165e-10,
              "identity_error": 1.7743024139262444e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 2.3390528886351108e-265,
              "LH": -2.2176811708813632e-119,
              "HH": -3.7503372185939673e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.15238210226316812,
              "QV_norm2": 56.269520643441666,
              "signed_cross": -0.010226328870043008,
              "QW_norm2": 56.41167641683479,
              "pressure_G": -0.00023733212460113427,
              "pressure_transport": -9.37584304647928e-7,
              "actual_signed_Nh": -0.00028826102778540516,
              "negative_square": -28.206126469445174,
              "positive_square": 28.205838208417394,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 308.80580940281277,
              "eh_s": -116588.85374043418,
              "pressure_R_after_damp": -118865.5627358813,
              "scalar_reaction": 96936.5071340416,
              "normalization_reaction": 115344.09256986568,
              "activation_return": 32483.717094426964,
              "Sp": 377.8003884187379,
              "Sp_s": 1496268.6311533502,
              "Ib_s": 2983143.4094403004,
              "PS_net_s": 4479412.04059365,
              "PS_net_physical": 1802.3475846021038,
              "original_shifted_F_physical": 1555.5648107927793,
              "signed_terms": {
                "spatial_Q_recovered": 3343504.229149038,
                "spatial_YQK_recovered": 1319226.1642201084,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 1.6748199898292501e-167,
                "moving_output": -1.5257398146461325e-163,
                "negative_completed_square": -344573228.0360795,
                "positive_completed_square": 344569706.5659136,
                "negative_edge": 0,
                "normalization_reaction": -115344.09256986568,
                "scalar_reaction": -96936.5071340416,
                "activation": 32483.717094426964
              },
              "Qsp_recovered": 3361454.872954014,
              "QKsp_recovered": 309009.18882018013
            },
            "identity_errors": {
              "E_p": 5.806807900122254e-21,
              "E_h": 5.806807900122254e-21,
              "donor": 0,
              "Reynolds_legs": 1.7334603711814386e-22,
              "transport_merge": 9.97169537155125e-19,
              "projection_pair": 8.673617379884035e-19,
              "one_square": 5.281745093371759e-15,
              "PS_total_ledger": 2.390985582710167e-14
            }
          }
        },
        {
          "t": 0.3,
          "field_sha": "182d5debc99f2611f2582fea39c96f1db172d0d1ac223264425dd5b4fb1d3a00",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.563203558923667,
                "physical_directional": 0.0038767803278917465,
                "mixed_div_FJ": -6.786011966035573e-11,
                "mixed_gradient_q": 0.0002333446128577079,
                "weighted_strain": 0.00018160414472598687,
                "Fisher_strain": 0.000013831324084575884,
                "Fisher_viscous_total": -6.348429876801981e-7
              },
              "direct": 3157682.1712724655,
              "independent_scalar_recovery": 3157682.1712724664,
              "relative_error": 2.9493866833348175e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.050253236003219265,
                "physical_directional": 0.0038767803278917465,
                "mixed_div_FJ": -6.786011966044053e-11,
                "mixed_gradient_q": 0.00036468998739828994,
                "weighted_strain": 0.00018160414472598687,
                "Fisher_strain": 0.000013831324084575884,
                "Fisher_viscous_total": -6.348429876801981e-7
              },
              "direct": 304298.67668901547,
              "independent_scalar_recovery": 304298.6766890161,
              "relative_error": 2.1041309709752446e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -5.440216410408934e-7,
            "Fisher_Hessian": -3.111350808447362e-7,
            "density_gradient_cross": 1.9089360078853227e-7,
            "density_log_gradient": 3.035009875140716e-7,
            "density_square": -2.7408085409717236e-7
          },
          "gram_H_G_V": [
            [
              0.00009997042254414763,
              -0.0003765981058613708,
              -0.0000017743287017963096
            ],
            [
              -0.0003765981058613708,
              0.45119176109245623,
              -0.014801070306436844
            ],
            [
              -0.0000017743287017963096,
              -0.014801070306436844,
              56.25951636244274
            ]
          ],
          "Gram_eigenvalues": [
            0.00009965601284183957,
            0.45118815007219554,
            56.259520287872704
          ],
          "record": {
            "product": 1.0227123012618817,
            "product_log_rate": 0.14696753613232372,
            "scalar_signed_per_s": 453431.36087927804,
            "alpha_harmonic_response_per_s": 453431.36087927804,
            "clock_rate": 0.00040918387680177813,
            "Mprod_sampled": 1.0227123012618822,
            "L_sampled": 0.022356788868835804,
            "harmonic_weight": 0.9781321069980158,
            "harmonic_signed_physical_rate": 181.4795031716591
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.3,
            "N": 48,
            "L": 96,
            "field_sha": "182d5debc99f2611f2582fea39c96f1db172d0d1ac223264425dd5b4fb1d3a00",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998790735825469,
            "Z": 1.0228359891536922,
            "A": 1.0706721174214997,
            "p": 0.07389771363090657,
            "c": 1.0229596920044453,
            "chi": 360.17235371304605,
            "Y": 39.008300739689616,
            "xi": 0.9972235514755896,
            "Kc": 1.023274074140726,
            "De": 1.4253147507348394,
            "cutoffs": {
              "K": 1.0045260418683006,
              "D": 1.0000725628703429,
              "B": 1.005721560501748,
              "M_sampled": 1.0228359891536924,
              "Mprime_diagnostic": 0.15074221318876052,
              "K_log_prime": 0.029475344001825082,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024992568227349092,
              "Eprime": -2.070378668686537e-8,
              "full_C": -7.097314807185338e-10,
              "full_D": 0.00009997042254414763,
              "full_JAA": -7.325672893731056e-11,
              "C_minus_4pE": -0.000007388284330542868,
              "normalized_physical_derivative": -0.000007070089345809902,
              "Eh": 0.000024992568227349092,
              "Ehprime": -2.070378668686537e-8,
              "Dh": 0.00009997042254414763,
              "Hnorm2": 0.00009997042254414763,
              "edge": 0,
              "C_h": -7.097314807185338e-10,
              "C_low_donor": 0,
              "C_high_donor": -7.097314807185338e-10,
              "JAA": -7.325672893731056e-11,
              "Pex": 4.28415373086854e-73,
              "Mmotion": -3.450244279257241e-70
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -2.3630212158169794e-10,
              "derivative_Reynolds": -4.734293591370849e-10,
              "identity_error": 2.4908476195503046e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.417201657052891e-73,
              "strain": -2.3630212158169794e-10,
              "derivative_Reynolds": -4.734293591370849e-10,
              "identity_error": 2.4908476195503046e-22
            },
            "alternative_Reynolds_legs": {
              "LL": -5.897635785737346e-103,
              "LH": -3.888846585419725e-38,
              "HH": -7.097314807184948e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.45119176109245623,
              "QV_norm2": 56.25951636244274,
              "signed_cross": -0.02960214061287369,
              "QW_norm2": 56.68110598292232,
              "pressure_G": -0.0003765981058613708,
              "pressure_transport": -0.0000017743287017963096,
              "actual_signed_Nh": -0.00042835764583524095,
              "negative_square": -28.340981349106993,
              "positive_square": 28.34055299146116,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 298.57701878458886,
              "eh_s": -215981.42505853449,
              "pressure_R_after_damp": -219767.6535172175,
              "scalar_reaction": 453431.36087927816,
              "normalization_reaction": 214778.96923803166,
              "activation_return": 10104.722135920827,
              "Sp": 491.9037982038765,
              "Sp_s": 2202879.8551985207,
              "Ib_s": 2650384.355222174,
              "PS_net_s": 4853264.210420694,
              "PS_net_physical": 1985.8774647632604,
              "original_shifted_F_physical": 1619.7916440016224,
              "signed_terms": {
                "spatial_Q_recovered": 3148915.02926748,
                "spatial_YQK_recovered": 2367443.4734137882,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 1.2473391437385275e-62,
                "moving_output": -1.0045448915543452e-59,
                "negative_completed_square": -330061128.79649556,
                "positive_completed_square": 330056140.11221635,
                "negative_edge": 0,
                "normalization_reaction": -214778.96923803166,
                "scalar_reaction": -453431.36087927816,
                "activation": 10104.722135920827
              },
              "Qsp_recovered": 3157682.1712724664,
              "QKsp_recovered": 304298.6766890161
            },
            "identity_errors": {
              "E_p": 8.883919778819517e-21,
              "E_h": 8.883919778819517e-21,
              "donor": 0,
              "Reynolds_legs": 3.898088636656143e-23,
              "transport_merge": 2.4775713707188285e-20,
              "projection_pair": 2.168404344971009e-19,
              "one_square": 1.086695837482221e-15,
              "PS_total_ledger": 3.837922413602737e-15
            }
          }
        },
        {
          "t": 0.45,
          "field_sha": "069c0c4db1a7039885cacc486ca93f13a27627459fd2b8cba60e54bb394c3584",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5339677674984549,
                "physical_directional": 0.0077830304538335626,
                "mixed_div_FJ": 9.359359313721562e-11,
                "mixed_gradient_q": 0.00035422481655955065,
                "weighted_strain": 0.00028552626330884844,
                "Fisher_strain": 0.0000225778852799105,
                "Fisher_viscous_total": -7.499813576707202e-7
              },
              "direct": 2849891.382562844,
              "independent_scalar_recovery": 2849891.382562847,
              "relative_error": 9.803769157454273e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.04695532969515876,
                "physical_directional": 0.0077830304538335626,
                "mixed_div_FJ": 9.35935931366838e-11,
                "mixed_gradient_q": 0.0005538119514627703,
                "weighted_strain": 0.00028552626330884844,
                "Fisher_strain": 0.0000225778852799105,
                "Fisher_viscous_total": -7.499813576707202e-7
              },
              "direct": 292125.7289874098,
              "independent_scalar_recovery": 292125.72898741224,
              "relative_error": 8.368731391239335e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -6.38844814313748e-7,
            "Fisher_Hessian": -3.242316009378312e-7,
            "density_gradient_cross": 1.8510322558869153e-7,
            "density_log_gradient": 3.110262110317069e-7,
            "density_square": -2.830343790395395e-7
          },
          "gram_H_G_V": [
            [
              0.00009995809040389529,
              -0.0005000419737509951,
              -0.0000024475905334499832
            ],
            [
              -0.0005000419737509951,
              0.9236303284341146,
              -0.0254845936682685
            ],
            [
              -0.0000024475905334499832,
              -0.0254845936682685,
              56.24955925365266
            ]
          ],
          "Gram_eigenvalues": [
            0.00009968733998384797,
            0.9236188603056024,
            56.249570992531595
          ],
          "record": {
            "product": 1.0508743449157407,
            "product_log_rate": 0.21427780402652635,
            "scalar_signed_per_s": 1093675.2493430418,
            "alpha_harmonic_response_per_s": 1093675.2493430418,
            "clock_rate": 0.0004205037016541897,
            "Mprod_sampled": 1.050874344915741,
            "L_sampled": 0.049521098992918976,
            "harmonic_weight": 0.9528155279198889,
            "harmonic_signed_physical_rate": 438.19461199742955
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.45,
            "N": 48,
            "L": 96,
            "field_sha": "069c0c4db1a7039885cacc486ca93f13a27627459fd2b8cba60e54bb394c3584",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998169126894998,
            "Z": 1.051066781905996,
            "A": 1.1618402947129034,
            "p": 0.10757023216562427,
            "c": 1.0512592541354742,
            "chi": 510.5741207118846,
            "Y": 54.84185704017811,
            "xi": 0.9980414205118627,
            "Kc": 1.0514927724265533,
            "De": 1.4693295748968558,
            "cutoffs": {
              "K": 1.0100109033946774,
              "D": 1.000109868478916,
              "B": 1.0126219526736537,
              "M_sampled": 1.0510667819059962,
              "Mprime_diagnostic": 0.22566225938452195,
              "K_log_prime": 0.04293966154563611,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024989441655276337,
              "Eprime": -2.09705919921572e-8,
              "full_C": -9.7903621338027e-10,
              "full_D": 0.00009995809040389529,
              "full_JAA": -1.5575506042735584e-10,
              "C_minus_4pE": -0.000010753459198402971,
              "normalized_physical_derivative": -0.00000973973660088281,
              "Eh": 0.000024989441655276337,
              "Ehprime": -2.09705919921572e-8,
              "Dh": 0.00009995809040389529,
              "Hnorm2": 0.00009995809040389529,
              "edge": 0,
              "C_h": -9.7903621338027e-10,
              "C_low_donor": 0,
              "C_high_donor": -9.7903621338027e-10,
              "JAA": -1.5575506042735584e-10,
              "Pex": 4.2728660368227375e-53,
              "Mmotion": -2.9598402685336165e-50
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.262215275915744e-10,
              "derivative_Reynolds": -6.528146857888281e-10,
              "identity_error": 1.3234889800848443e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.3254524700622003e-53,
              "strain": -3.262215275915744e-10,
              "derivative_Reynolds": -6.528146857888281e-10,
              "identity_error": 1.3234889800848443e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 7.035327523333741e-71,
              "LH": -2.0317248432596596e-22,
              "HH": -9.790362133798766e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.9236303284341146,
              "QV_norm2": 56.24955925365266,
              "signed_cross": -0.050969187336537,
              "QW_norm2": 57.12222039475024,
              "pressure_G": -0.0005000419737509951,
              "pressure_transport": -0.0000024475905334499832,
              "actual_signed_Nh": -0.0005524686094863927,
              "negative_square": -28.5616626659846,
              "positive_square": 28.56111019737512,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 282.7004000363826,
              "eh_s": -289525.8877201423,
              "pressure_R_after_damp": -294329.33418134757,
              "scalar_reaction": 1093675.2493430418,
              "normalization_reaction": 288395.76225570694,
              "activation_return": 5330.325311278217,
              "Sp": 640.5995508862536,
              "Sp_s": 2498356.716717866,
              "Ib_s": 2161146.59248048,
              "PS_net_s": 4659503.309198346,
              "PS_net_physical": 1959.3383893878508,
              "original_shifted_F_physical": 1538.5549887548045,
              "signed_terms": {
                "spatial_Q_recovered": 2844309.6437575403,
                "spatial_YQK_recovered": 3197867.9236539183,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 1.1472759502881397e-42,
                "moving_output": -7.947250223899033e-40,
                "negative_completed_square": -306755310.31899905,
                "positive_completed_square": 306749376.7470735,
                "negative_edge": 0,
                "normalization_reaction": -288395.76225570694,
                "scalar_reaction": -1093675.2493430418,
                "activation": 5330.325311278217
              },
              "Qsp_recovered": 2849891.382562847,
              "QKsp_recovered": 292125.72898741224
            },
            "identity_errors": {
              "E_p": 2.2046017685763294e-20,
              "E_h": 2.2046017685763294e-20,
              "donor": 0,
              "Reynolds_legs": 1.9045833604033462e-22,
              "transport_merge": 6.920259179067634e-19,
              "projection_pair": 1.0842021724855044e-19,
              "one_square": 5.5099154405713335e-15,
              "PS_total_ledger": 1.3191811625775202e-14
            }
          }
        },
        {
          "t": 0.6,
          "field_sha": "7a01b5c4947f3f779c836f69a1045b98251abef64c8dd5725fcdc3a0b44cbd11",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.4965485599060206,
                "physical_directional": 0.011936784573988259,
                "mixed_div_FJ": 4.684288555700979e-10,
                "mixed_gradient_q": 0.0004807232452802405,
                "weighted_strain": 0.0004043253407964526,
                "Fisher_strain": 0.00003357258342329892,
                "Fisher_viscous_total": -9.361663650724506e-7
              },
              "direct": 2476560.449006292,
              "independent_scalar_recovery": 2476560.449006291,
              "relative_error": 3.7605485260380673e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.04252601477120695,
                "physical_directional": 0.011936784573988259,
                "mixed_div_FJ": 4.68428855569886e-10,
                "mixed_gradient_q": 0.0007519586593783421,
                "weighted_strain": 0.0004043253407964526,
                "Fisher_strain": 0.00003357258342329892,
                "Fisher_viscous_total": -9.361663650724506e-7
              },
              "direct": 270561.502659312,
              "independent_scalar_recovery": 270561.5026593098,
              "relative_error": 8.175187870304483e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -7.93678794091064e-7,
            "Fisher_Hessian": -3.4912849513285907e-7,
            "density_gradient_cross": 1.804055645791359e-7,
            "density_log_gradient": 3.250041680502403e-7,
            "density_square": -2.9876880847790376e-7
          },
          "gram_H_G_V": [
            [
              0.0000999456794299876,
              -0.000601252221474036,
              -0.00000289357024993395
            ],
            [
              -0.000601252221474036,
              1.5633786320899925,
              -0.03275247161184794
            ],
            [
              -0.00000289357024993395,
              -0.03275247161184794,
              56.23959588491377
            ]
          ],
          "Gram_eigenvalues": [
            0.00009971442773215196,
            1.5633592437690143,
            56.23961550448644
          ],
          "record": {
            "product": 1.0902630621099196,
            "product_log_rate": 0.27515694580929956,
            "scalar_signed_per_s": 1919224.7599939874,
            "alpha_harmonic_response_per_s": 1919224.7599939874,
            "clock_rate": 0.00043632098431527135,
            "Mprod_sampled": 1.0902630621099196,
            "L_sampled": 0.08631758039823705,
            "harmonic_weight": 0.9205411180341999,
            "harmonic_signed_physical_rate": 770.8593246698928
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.6,
            "N": 48,
            "L": 96,
            "field_sha": "7a01b5c4947f3f779c836f69a1045b98251abef64c8dd5725fcdc3a0b44cbd11",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9997527208651809,
            "Z": 1.090532728099416,
            "A": 1.2972872382332445,
            "p": 0.13803455147203916,
            "c": 1.0908024607881783,
            "chi": 631.6296412516343,
            "Y": 68.12273510407543,
            "xi": 0.9984167937432157,
            "Kc": 1.090564441245595,
            "De": 1.5303721416869493,
            "cutoffs": {
              "K": 1.0174843563728644,
              "D": 1.0001483968377287,
              "B": 1.0220293753905672,
              "M_sampled": 1.090532728099416,
              "Mprime_diagnostic": 0.3005434770822708,
              "K_log_prime": 0.05511865335872294,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.00002498628161129597,
              "Eprime": -2.1146461654974954e-8,
              "full_C": -1.1574280999736566e-9,
              "full_D": 0.0000999456794299876,
              "full_JAA": -2.558274817312638e-10,
              "C_minus_4pE": -0.000013797038128777171,
              "normalized_physical_derivative": -0.000011604458270946467,
              "Eh": 0.00002498628161129597,
              "Ehprime": -2.1146461654974954e-8,
              "Dh": 0.0000999456794299876,
              "Hnorm2": 0.0000999456794299876,
              "edge": 0,
              "C_h": -1.1574280999736566e-9,
              "C_low_donor": 0,
              "C_high_donor": -1.1574280999736566e-9,
              "JAA": -2.558274817312638e-10,
              "Pex": 2.2535928428001543e-45,
              "Mmotion": -3.248513549299087e-43
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.8738010974165597e-10,
              "derivative_Reynolds": -7.700479902322613e-10,
              "identity_error": 2.6076868810734197e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.0315937303220198e-45,
              "strain": -3.8738010974165597e-10,
              "derivative_Reynolds": -7.700479902322613e-10,
              "identity_error": 2.6076868810734197e-22
            },
            "alternative_Reynolds_legs": {
              "LL": -2.368302720898204e-58,
              "LH": -8.234146856903476e-17,
              "HH": -1.157428017632723e-9
            },
            "joint_geometry": {
              "QG_norm2": 1.5633786320899925,
              "QV_norm2": 56.23959588491377,
              "signed_cross": -0.06550494322369588,
              "QW_norm2": 57.73746957378006,
              "pressure_G": -0.000601252221474036,
              "pressure_transport": -0.00000289357024993395,
              "actual_signed_Nh": -0.0006541186314389638,
              "negative_square": -28.869388905521475,
              "positive_square": 28.86873478689003,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 262.55895226158884,
              "eh_s": -332451.8728212675,
              "pressure_R_after_damp": -337708.4617644435,
              "scalar_reaction": 1919224.759993988,
              "normalization_reaction": 331417.0590115471,
              "activation_return": 3212.357212549044,
              "Sp": 797.0790140505269,
              "Sp_s": 2295959.779221579,
              "Ib_s": 1603400.67598553,
              "PS_net_s": 3899360.455207109,
              "PS_net_physical": 1701.3727920160104,
              "original_shifted_F_physical": 1315.205239812744,
              "signed_terms": {
                "spatial_Q_recovered": 2472639.54300812,
                "spatial_YQK_recovered": 3680441.776744872,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 5.418841297911971e-35,
                "moving_output": -7.811162266514847e-33,
                "negative_completed_square": -277669743.84306604,
                "positive_completed_square": 277663452.4403131,
                "negative_edge": 0,
                "normalization_reaction": -331417.0590115471,
                "scalar_reaction": -1919224.759993988,
                "activation": 3212.357212549044
              },
              "Qsp_recovered": 2476560.449006291,
              "QKsp_recovered": 270561.5026593098
            },
            "identity_errors": {
              "E_p": 3.533715576826534e-21,
              "E_h": 3.533715576826534e-21,
              "donor": 0,
              "Reynolds_legs": 5.3497906116867065e-22,
              "transport_merge": 1.9142944607947188e-19,
              "projection_pair": 6.505213034913027e-19,
              "one_square": 6.080422623733206e-15,
              "PS_total_ledger": 1.0150692626608057e-14
            }
          }
        }
      ]
    },
    {
      "lane": "audit (N64-spatial, 128, 18000749710, b8f63559ca00cf9e974cb0099d389941ecbf0190815b03d18fd9e96e8ed...",
      "rows": [
        {
          "t": 0,
          "field_sha": "eb82f1973b60e2e1259680877da6eeb07da4775348cfac3eb8dac07a2f0ec87d",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5884963265588324,
                "physical_directional": 0.000006171415246533065,
                "mixed_div_FJ": -1.372728142223257e-12,
                "mixed_gradient_q": 0.0000018290849764669588,
                "weighted_strain": 0.000001378986689651286,
                "Fisher_strain": 1.0174208865154395e-7,
                "Fisher_viscous_total": -5.531512215961401e-7
              },
              "direct": 3433614.091058638,
              "independent_scalar_recovery": 3433614.0910586375,
              "relative_error": 1.3561841108479622e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05297026627416333,
                "physical_directional": 0.000006171415246533065,
                "mixed_div_FJ": -1.372728142222486e-12,
                "mixed_gradient_q": 0.0000028577968791318205,
                "weighted_strain": 0.000001378986689651286,
                "Fisher_strain": 1.0174208865154395e-7,
                "Fisher_viscous_total": -5.531512215961401e-7
              },
              "direct": 309111.3274213476,
              "independent_scalar_recovery": 309111.32742134726,
              "relative_error": 1.1298387813680783e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.774565543323871e-7,
            "Fisher_Hessian": -3.0320554482770525e-7,
            "density_gradient_cross": 1.9682558686836092e-7,
            "density_log_gradient": 2.9883913831865045e-7,
            "density_square": -2.681538476230592e-7
          },
          "gram_H_G_V": [
            [
              0.00009999471322395307,
              -0.00008990241088483902,
              -1.5000633022015437e-8
            ],
            [
              -0.00008990241088483902,
              0.01384734134038131,
              -0.0000316174438780648
            ],
            [
              -1.5000633022015437e-8,
              -0.0000316174438780648,
              56.279604400647315
            ]
          ],
          "Gram_eigenvalues": [
            0.0000994068108392311,
            0.013847929224999226,
            56.27960440066508
          ],
          "record": {
            "product": 1.0001014332539195,
            "product_log_rate": 0.00039967898664033523,
            "scalar_signed_per_s": 17.14942670558495,
            "alpha_harmonic_response_per_s": 17.14942670558495,
            "clock_rate": 0.00040004057330156816,
            "Mprod_sampled": 1.00010143325392,
            "L_sampled": 0,
            "harmonic_weight": 1,
            "harmonic_signed_physical_rate": 0.006860466491095427
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0,
            "N": 64,
            "L": 128,
            "field_sha": "eb82f1973b60e2e1259680877da6eeb07da4775348cfac3eb8dac07a2f0ec87d",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999999999999997,
            "Z": 1.00010143325392,
            "A": 1.0006042828775081,
            "p": 0.0005999603396955693,
            "c": 1.0001014332539204,
            "chi": 1.999096125029897,
            "Y": 3.075569836347302,
            "xi": 0.4997739290875547,
            "Kc": 1.000401324661501,
            "De": 1.3897131823009647,
            "cutoffs": {
              "K": 1.0000202858277376,
              "D": 1.0000000000000002,
              "B": 1.0000253573489712,
              "M_sampled": 1.0001014332539202,
              "Mprime_diagnostic": 0.0007998006780990923,
              "K_log_prime": 0.00015994391198838085,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024998677970304023,
              "Eprime": -2.0004942897995767e-8,
              "full_C": -6.000253208693782e-12,
              "full_D": 0.00009999471322395307,
              "full_JAA": 2.0709576460624037e-21,
              "C_minus_4pE": -5.999886156122367e-8,
              "normalized_physical_derivative": -6.99750955328796e-8,
              "Eh": 0.000024998677970304023,
              "Ehprime": -2.0004942897995767e-8,
              "Dh": 0.00009999471322395307,
              "Hnorm2": 0.00009999471322395307,
              "edge": 0,
              "C_h": -6.000253208693782e-12,
              "C_low_donor": 0,
              "C_high_donor": -6.000253208693782e-12,
              "JAA": 2.0709576460624037e-21,
              "Pex": 0,
              "Mmotion": 0
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479335034e-12,
              "derivative_Reynolds": -4.000568729483398e-12,
              "identity_error": 1.246498175219191e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479335034e-12,
              "derivative_Reynolds": -4.000568729483398e-12,
              "identity_error": 1.246498175219191e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 0,
              "LH": 0,
              "HH": -6.000253208727143e-12
            },
            "joint_geometry": {
              "QG_norm2": 0.01384734134038131,
              "QV_norm2": 56.279604400647315,
              "signed_cross": -0.0000632348877561296,
              "QW_norm2": 56.293388507099934,
              "pressure_G": -0.00008990241088483902,
              "pressure_transport": -1.5000633022015437e-8,
              "actual_signed_Nh": -0.00013991476812983758,
              "negative_square": -28.146834168318094,
              "positive_square": 28.146694253549967,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 312.420091841391,
              "eh_s": -2186.4999515976992,
              "pressure_R_after_damp": -1654.220814749202,
              "scalar_reaction": 17.149426705584943,
              "normalization_reaction": 780.4148231059035,
              "activation_return": 250114855.03908727,
              "Sp": 159.89865841767207,
              "Sp_s": 250362857.66761234,
              "Ib_s": 1561383.1691330136,
              "PS_net_s": 251924240.83674535,
              "PS_net_physical": 100779.91773289394,
              "original_shifted_F_physical": 2316.310704842803,
              "signed_terms": {
                "spatial_Q_recovered": 1716030.8052587681,
                "spatial_YQK_recovered": 95026.36264078123,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 0,
                "moving_output": 0,
                "negative_completed_square": -175784677.13460535,
                "positive_completed_square": 175783803.3286137,
                "negative_edge": 0,
                "normalization_reaction": -780.4148231059035,
                "scalar_reaction": -17.149426705584943,
                "activation": 250114855.03908727
              },
              "Qsp_recovered": 3433614.0910586375,
              "QKsp_recovered": 309111.32742134726
            },
            "identity_errors": {
              "E_p": 3.5436417441771706e-21,
              "E_h": 3.5436417441771706e-21,
              "donor": 0,
              "Reynolds_legs": 3.336025872774896e-23,
              "transport_merge": 2.8098332791691286e-19,
              "projection_pair": 2.574980159653073e-19,
              "one_square": 2.923415632835602e-15,
              "PS_total_ledger": 0
            }
          }
        },
        {
          "t": 0.15,
          "field_sha": "68f1ef9f62a9d01875a4278a6d9d21076e421822a172cb83b7d30a7fc176c5d8",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5819106035941749,
                "physical_directional": 0.0010572490239674605,
                "mixed_div_FJ": -7.408013603579225e-11,
                "mixed_gradient_q": 0.00011651858185224398,
                "weighted_strain": 0.00008858586430816198,
                "Fisher_strain": 0.00000658916788203614,
                "Fisher_viscous_total": -5.729269265576193e-7
              },
              "direct": 3361454.87295401,
              "independent_scalar_recovery": 3361454.8729540114,
              "relative_error": 4.155890573344401e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05227610392685216,
                "physical_directional": 0.0010572490239674605,
                "mixed_div_FJ": -7.408013603578349e-11,
                "mixed_gradient_q": 0.00018206456789069902,
                "weighted_strain": 0.00008858586430816198,
                "Fisher_strain": 0.00000658916788203614,
                "Fisher_viscous_total": -5.729269265576193e-7
              },
              "direct": 309009.1888201775,
              "independent_scalar_recovery": 309009.1888201799,
              "relative_error": 7.723116929189234e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.93498766850838e-7,
            "Fisher_Hessian": -3.0500526186012873e-7,
            "density_gradient_cross": 1.9522298418619001e-7,
            "density_log_gradient": 2.9990684090012515e-7,
            "density_square": -2.695527229329677e-7
          },
          "gram_H_G_V": [
            [
              0.00009998263775924599,
              -0.0002373321246011319,
              -9.37584304648614e-7
            ],
            [
              -0.0002373321246011319,
              0.15238210226316165,
              -0.005113164435018492
            ],
            [
              -9.37584304648614e-7,
              -0.005113164435018492,
              56.26952064344166
            ]
          ],
          "Gram_eigenvalues": [
            0.0000996127544441812,
            0.15238200625580872,
            56.26952110933232
          ],
          "record": {
            "product": 1.0057853869326272,
            "product_log_rate": 0.07494443388865485,
            "scalar_signed_per_s": 96936.5071340409,
            "alpha_harmonic_response_per_s": 96936.5071340409,
            "clock_rate": 0.00040236253514272394,
            "Mprod_sampled": 1.0057853869326276,
            "L_sampled": 0.005667287739937603,
            "harmonic_weight": 0.9943646494133525,
            "harmonic_signed_physical_rate": 38.78381969248229
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.15,
            "N": 64,
            "L": 128,
            "field_sha": "68f1ef9f62a9d01875a4278a6d9d21076e421822a172cb83b7d30a7fc176c5d8",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999398778217929,
            "Z": 1.0058458605767056,
            "A": 1.0180727570401573,
            "p": 0.037875829378927986,
            "c": 1.0059063378568098,
            "chi": 187.26096453555485,
            "Y": 21.460669920951688,
            "xi": 0.9946598587565743,
            "Kc": 1.0062128023792953,
            "De": 1.3987508996707216,
            "cutoffs": {
              "K": 1.0011664477386968,
              "D": 1.0000360750420594,
              "B": 1.0014883784891115,
              "M_sampled": 1.0058458605767058,
              "Mprime_diagnostic": 0.07578726329059252,
              "K_log_prime": 0.015069359284759517,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.00002499564951074676,
              "Eprime": -2.0371553608679175e-8,
              "full_C": -3.750337218595648e-10,
              "full_D": 0.00009998263775924599,
              "full_JAA": -1.9162582006331162e-11,
              "C_minus_4pE": -0.0000037872988580599763,
              "normalized_physical_derivative": -0.0000037528789408308118,
              "Eh": 0.00002499564951074676,
              "Ehprime": -2.0371553608679175e-8,
              "Dh": 0.00009998263775924599,
              "Hnorm2": 0.00009998263775924599,
              "edge": 0,
              "C_h": -3.750337218595648e-10,
              "C_low_donor": 0,
              "C_high_donor": -3.750337218595648e-10,
              "JAA": -1.9162582006331162e-11,
              "Pex": 2.891903838123461e-179,
              "Mmotion": -1.059882045333695e-175
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.2491520790672855e-10,
              "derivative_Reynolds": -2.5011851395302655e-10,
              "identity_error": 1.9030323967548093e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": 2.0002334880353938e-179,
              "strain": -1.2491520790672855e-10,
              "derivative_Reynolds": -2.5011851395302655e-10,
              "identity_error": 1.9030323967548093e-22
            },
            "alternative_Reynolds_legs": {
              "LL": -1.3584738676943113e-266,
              "LH": -2.2176811709614412e-119,
              "HH": -3.750337218595148e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.15238210226316165,
              "QV_norm2": 56.26952064344166,
              "signed_cross": -0.010226328870036983,
              "QW_norm2": 56.41167641683479,
              "pressure_G": -0.0002373321246011319,
              "pressure_transport": -9.37584304648614e-7,
              "actual_signed_Nh": -0.00028826102778540353,
              "negative_square": -28.206126469445177,
              "positive_square": 28.205838208417394,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 308.8058094028133,
              "eh_s": -116588.85374043365,
              "pressure_R_after_damp": -118865.56273588087,
              "scalar_reaction": 96936.50713404089,
              "normalization_reaction": 115344.09256986524,
              "activation_return": 32483.71709442735,
              "Sp": 377.8003884187385,
              "Sp_s": 1496268.6311533526,
              "Ib_s": 2983143.4094402986,
              "PS_net_s": 4479412.040593651,
              "PS_net_physical": 1802.3475846021038,
              "original_shifted_F_physical": 1555.564810792778,
              "signed_terms": {
                "spatial_Q_recovered": 3343504.229149035,
                "spatial_YQK_recovered": 1319226.1642201087,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 8.832058540115204e-169,
                "moving_output": -3.236947282478967e-165,
                "negative_completed_square": -344573228.0360803,
                "positive_completed_square": 344569706.56591433,
                "negative_edge": 0,
                "normalization_reaction": -115344.09256986524,
                "scalar_reaction": -96936.50713404089,
                "activation": 32483.71709442735
              },
              "Qsp_recovered": 3361454.8729540114,
              "QKsp_recovered": 309009.1888201799
            },
            "identity_errors": {
              "E_p": 3.2127694991559595e-21,
              "E_h": 3.2127694991559595e-21,
              "donor": 0,
              "Reynolds_legs": 4.999272827117361e-23,
              "transport_merge": 2.9804971831510693e-19,
              "projection_pair": 5.421010862427522e-20,
              "one_square": 1.72740511131253e-15,
              "PS_total_ledger": 1.0187677700243459e-14
            }
          }
        },
        {
          "t": 0.3,
          "field_sha": "b1fa5d90508f43de500992442136399e1d4d033e17ad41484ebb6a0ce9507be2",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5632035589236656,
                "physical_directional": 0.00387678032789164,
                "mixed_div_FJ": -6.786011966501453e-11,
                "mixed_gradient_q": 0.00023334461285770655,
                "weighted_strain": 0.00018160414472598516,
                "Fisher_strain": 0.000013831324084571733,
                "Fisher_viscous_total": -6.348429875950748e-7
              },
              "direct": 3157682.171272458,
              "independent_scalar_recovery": 3157682.171272458,
              "relative_error": 0
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05025323600321902,
                "physical_directional": 0.00387678032789164,
                "mixed_div_FJ": -6.786011966514172e-11,
                "mixed_gradient_q": 0.0003646899873982878,
                "weighted_strain": 0.00018160414472598516,
                "Fisher_strain": 0.000013831324084571733,
                "Fisher_viscous_total": -6.348429875950748e-7
              },
              "direct": 304298.676689014,
              "independent_scalar_recovery": 304298.67668901506,
              "relative_error": 3.443123407050412e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -5.440216410408935e-7,
            "Fisher_Hessian": -3.1113508073933537e-7,
            "density_gradient_cross": 1.9089360075000323e-7,
            "density_log_gradient": 3.035009875315575e-7,
            "density_square": -2.7408085409640665e-7
          },
          "gram_H_G_V": [
            [
              0.00009997042254414703,
              -0.0003765981058613624,
              -0.0000017743287017959994
            ],
            [
              -0.0003765981058613624,
              0.45119176109242853,
              -0.01480107030643573
            ],
            [
              -0.0000017743287017959994,
              -0.01480107030643573,
              56.259516362442156
            ]
          ],
          "Gram_eigenvalues": [
            0.00009965601284183897,
            0.4511881500721675,
            56.25952028787212
          ],
          "record": {
            "product": 1.0227123012618728,
            "product_log_rate": 0.14696753613232266,
            "scalar_signed_per_s": 453431.3608792734,
            "alpha_harmonic_response_per_s": 453431.3608792734,
            "clock_rate": 0.00040918387680177797,
            "Mprod_sampled": 1.0227123012618733,
            "L_sampled": 0.022356788868827117,
            "harmonic_weight": 0.9781321069980241,
            "harmonic_signed_physical_rate": 181.4795031716587
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.3,
            "N": 64,
            "L": 128,
            "field_sha": "b1fa5d90508f43de500992442136399e1d4d033e17ad41484ebb6a0ce9507be2",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998790735825428,
            "Z": 1.0228359891536876,
            "A": 1.0706721174214948,
            "p": 0.07389771363090604,
            "c": 1.0229596920044448,
            "chi": 360.1723537130436,
            "Y": 39.00830073968958,
            "xi": 0.9972235514755896,
            "Kc": 1.0232740741407265,
            "De": 1.4253147507348392,
            "cutoffs": {
              "K": 1.0045260418682997,
              "D": 1.0000725628703453,
              "B": 1.0057215605017489,
              "M_sampled": 1.0228359891536878,
              "Mprime_diagnostic": 0.1507422131887588,
              "K_log_prime": 0.02947534400182488,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.00002499256822734895,
              "Eprime": -2.070378668684742e-8,
              "full_C": -7.097314807187365e-10,
              "full_D": 0.00009997042254414703,
              "full_JAA": -7.325672890998099e-11,
              "C_minus_4pE": -0.000007388284330542773,
              "normalized_physical_derivative": -0.000007070089345809832,
              "Eh": 0.00002499256822734895,
              "Ehprime": -2.070378668684742e-8,
              "Dh": 0.00009997042254414703,
              "Hnorm2": 0.00009997042254414703,
              "edge": 0,
              "C_h": -7.097314807187365e-10,
              "C_low_donor": 0,
              "C_high_donor": -7.097314807187365e-10,
              "JAA": -7.325672890998099e-11,
              "Pex": 2.7635739376302223e-75,
              "Mmotion": -1.380153866568263e-72
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -2.363021215817534e-10,
              "derivative_Reynolds": -4.734293591368255e-10,
              "identity_error": 1.5757790669135177e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -5.527147875260445e-76,
              "strain": -2.363021215817534e-10,
              "derivative_Reynolds": -4.734293591368255e-10,
              "identity_error": 1.5757790669135177e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 1.8581296803881911e-103,
              "LH": -3.8888465854585077e-38,
              "HH": -7.097314807186593e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.45119176109242853,
              "QV_norm2": 56.259516362442156,
              "signed_cross": -0.02960214061287146,
              "QW_norm2": 56.68110598292171,
              "pressure_G": -0.0003765981058613624,
              "pressure_transport": -0.0000017743287017959994,
              "actual_signed_Nh": -0.0004283576458352319,
              "negative_square": -28.34098134910668,
              "positive_square": 28.340552991460854,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 298.57701878458863,
              "eh_s": -215981.42505853233,
              "pressure_R_after_damp": -219767.65351721577,
              "scalar_reaction": 453431.3608792733,
              "normalization_reaction": 214778.96923803003,
              "activation_return": 10104.72213592094,
              "Sp": 491.90379820387597,
              "Sp_s": 2202879.8551985137,
              "Ib_s": 2650384.3552221693,
              "PS_net_s": 4853264.210420683,
              "PS_net_physical": 1985.877464763255,
              "original_shifted_F_physical": 1619.7916440016184,
              "signed_terms": {
                "spatial_Q_recovered": 3148915.0292674717,
                "spatial_YQK_recovered": 2367443.473413778,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 8.046195737992267e-65,
                "moving_output": -4.018343062128342e-62,
                "negative_completed_square": -330061128.79649377,
                "positive_completed_square": 330056140.1122146,
                "negative_edge": 0,
                "normalization_reaction": -214778.96923803003,
                "scalar_reaction": -453431.3608792733,
                "activation": 10104.72213592094
              },
              "Qsp_recovered": 3157682.171272458,
              "QKsp_recovered": 304298.67668901506
            },
            "identity_errors": {
              "E_p": 9.161852464637335e-21,
              "E_h": 9.161852464637335e-21,
              "donor": 0,
              "Reynolds_legs": 7.713459212056983e-23,
              "transport_merge": 8.41738991333961e-19,
              "projection_pair": 5.421010862427522e-19,
              "one_square": 8.183070106942969e-15,
              "PS_total_ledger": 8.251533189245834e-15
            }
          }
        },
        {
          "t": 0.45,
          "field_sha": "d21f7ae93bc71359b00fd9ae595eebffa2e614df7eb8b55f7ed5b6588b28365d",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5339677674984539,
                "physical_directional": 0.007783030453832214,
                "mixed_div_FJ": 9.359359313360348e-11,
                "mixed_gradient_q": 0.00035422481655954756,
                "weighted_strain": 0.00028552626330884595,
                "Fisher_strain": 0.000022577885279907867,
                "Fisher_viscous_total": -7.499813571276537e-7
              },
              "direct": 2849891.3825628343,
              "independent_scalar_recovery": 2849891.382562836,
              "relative_error": 6.53584610496954e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.046955329695159614,
                "physical_directional": 0.007783030453832214,
                "mixed_div_FJ": 9.359359313390262e-11,
                "mixed_gradient_q": 0.000553811951462766,
                "weighted_strain": 0.00028552626330884595,
                "Fisher_strain": 0.000022577885279907867,
                "Fisher_viscous_total": -7.499813571276537e-7
              },
              "direct": 292125.72898741,
              "independent_scalar_recovery": 292125.72898741096,
              "relative_error": 3.1880881490435697e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -6.388448143137505e-7,
            "Fisher_Hessian": -3.242316002712252e-7,
            "density_gradient_cross": 1.8510322535193675e-7,
            "density_log_gradient": 3.1102621114025417e-7,
            "density_square": -2.83034379034869e-7
          },
          "gram_H_G_V": [
            [
              0.00009995809040389477,
              -0.0005000419737510012,
              -0.0000024475905334513635
            ],
            [
              -0.0005000419737510012,
              0.9236303284341412,
              -0.02548459366826584
            ],
            [
              -0.0000024475905334513635,
              -0.02548459366826584,
              56.24955925365215
            ]
          ],
          "Gram_eigenvalues": [
            0.00009968733998384747,
            0.9236188603056289,
            56.24957099253108
          ],
          "record": {
            "product": 1.0508743449157298,
            "product_log_rate": 0.21427780402652497,
            "scalar_signed_per_s": 1093675.249343033,
            "alpha_harmonic_response_per_s": 1093675.249343033,
            "clock_rate": 0.0004205037016541896,
            "Mprod_sampled": 1.0508743449157303,
            "L_sampled": 0.04952109899290884,
            "harmonic_weight": 0.952815527919898,
            "harmonic_signed_physical_rate": 438.19461199743006
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.45,
            "N": 64,
            "L": 128,
            "field_sha": "d21f7ae93bc71359b00fd9ae595eebffa2e614df7eb8b55f7ed5b6588b28365d",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998169126894947,
            "Z": 1.0510667819059905,
            "A": 1.1618402947128963,
            "p": 0.10757023216562357,
            "c": 1.051259254135474,
            "chi": 510.5741207118814,
            "Y": 54.84185704017813,
            "xi": 0.9980414205118627,
            "Kc": 1.0514927724265526,
            "De": 1.469329574896855,
            "cutoffs": {
              "K": 1.0100109033946763,
              "D": 1.0001098684789191,
              "B": 1.0126219526736548,
              "M_sampled": 1.0510667819059907,
              "Mprime_diagnostic": 0.22566225938451936,
              "K_log_prime": 0.04293966154563585,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024989441655276215,
              "Eprime": -2.0970591992131453e-8,
              "full_C": -9.790362133801634e-10,
              "full_D": 0.00009995809040389477,
              "full_JAA": -1.5575506041847776e-10,
              "C_minus_4pE": -0.000010753459198402849,
              "normalized_physical_derivative": -0.000009739736600882734,
              "Eh": 0.000024989441655276215,
              "Ehprime": -2.0970591992131453e-8,
              "Dh": 0.00009995809040389477,
              "Hnorm2": 0.00009995809040389477,
              "edge": 0,
              "C_h": -9.790362133801634e-10,
              "C_low_donor": 0,
              "C_high_donor": -9.790362133801634e-10,
              "JAA": -1.5575506041847776e-10,
              "Pex": 4.2210563277365456e-54,
              "Mmotion": -6.588862416291809e-53
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.262215275915334e-10,
              "derivative_Reynolds": -6.528146857886203e-10,
              "identity_error": 9.719372197498075e-24
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.9754339698042408e-54,
              "strain": -3.262215275915334e-10,
              "derivative_Reynolds": -6.528146857886203e-10,
              "identity_error": 9.719372197498075e-24
            },
            "alternative_Reynolds_legs": {
              "LL": 6.281341208783879e-73,
              "LH": -2.0317248432648153e-22,
              "HH": -9.790362133800153e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.9236303284341412,
              "QV_norm2": 56.24955925365215,
              "signed_cross": -0.05096918733653168,
              "QW_norm2": 57.12222039474976,
              "pressure_G": -0.0005000419737510012,
              "pressure_transport": -0.0000024475905334513635,
              "actual_signed_Nh": -0.0005524686094863999,
              "negative_square": -28.56166266598436,
              "positive_square": 28.56111019737488,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 282.70040003638275,
              "eh_s": -289525.88772014,
              "pressure_R_after_damp": -294329.33418134606,
              "scalar_reaction": 1093675.249343033,
              "normalization_reaction": 288395.7622557053,
              "activation_return": 5330.325311278275,
              "Sp": 640.599550886254,
              "Sp_s": 2498356.7167178583,
              "Ib_s": 2161146.592480476,
              "PS_net_s": 4659503.309198335,
              "PS_net_physical": 1959.3383893878456,
              "original_shifted_F_physical": 1538.5549887548007,
              "signed_terms": {
                "spatial_Q_recovered": 2844309.6437575296,
                "spatial_YQK_recovered": 3197867.9236539053,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 1.133364904935034e-43,
                "moving_output": -1.7691271677663027e-42,
                "negative_completed_square": -306755310.3189982,
                "positive_completed_square": 306749376.74707264,
                "negative_edge": 0,
                "normalization_reaction": -288395.7622557053,
                "scalar_reaction": -1093675.249343033,
                "activation": 5330.325311278275
              },
              "Qsp_recovered": 2849891.382562836,
              "QKsp_recovered": 292125.72898741096
            },
            "identity_errors": {
              "E_p": 3.497319629874201e-21,
              "E_h": 3.497319629874201e-21,
              "donor": 0,
              "Reynolds_legs": 5.500751073477634e-23,
              "transport_merge": 9.550296480292236e-19,
              "projection_pair": 9.75781955236954e-19,
              "one_square": 5.517071174909738e-15,
              "PS_total_ledger": 1.2792059758327506e-14
            }
          }
        },
        {
          "t": 0.6,
          "field_sha": "ec42fddcaacec74c15a0766282c07eee67d98396d5dba44079044b5bef701517",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.49654855990601976,
                "physical_directional": 0.011936784573987213,
                "mixed_div_FJ": 4.684288555784313e-10,
                "mixed_gradient_q": 0.00048072324528023716,
                "weighted_strain": 0.0004043253407964496,
                "Fisher_strain": 0.000033572583423302084,
                "Fisher_viscous_total": -9.361663648142131e-7
              },
              "direct": 2476560.449006287,
              "independent_scalar_recovery": 2476560.4490062855,
              "relative_error": 5.640822789057113e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.042526014771206995,
                "physical_directional": 0.011936784573987213,
                "mixed_div_FJ": 4.684288555780932e-10,
                "mixed_gradient_q": 0.0007519586593783375,
                "weighted_strain": 0.0004043253407964496,
                "Fisher_strain": 0.000033572583423302084,
                "Fisher_viscous_total": -9.361663648142131e-7
              },
              "direct": 270561.50265930855,
              "independent_scalar_recovery": 270561.50265930867,
              "relative_error": 4.3027304580550437e-16
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -7.93678794091066e-7,
            "Fisher_Hessian": -3.491284948200034e-7,
            "density_gradient_cross": 1.804055644736893e-7,
            "density_log_gradient": 3.25004168099062e-7,
            "density_square": -2.9876880847589496e-7
          },
          "gram_H_G_V": [
            [
              0.00009994567942998732,
              -0.0006012522214740412,
              -0.0000028935702499344735
            ],
            [
              -0.0006012522214740412,
              1.5633786320899896,
              -0.03275247161184043
            ],
            [
              -0.0000028935702499344735,
              -0.03275247161184043,
              56.2395958849134
            ]
          ],
          "Gram_eigenvalues": [
            0.00009971442773215167,
            1.563359243769011,
            56.23961550448607
          ],
          "record": {
            "product": 1.090263062109908,
            "product_log_rate": 0.2751569458092976,
            "scalar_signed_per_s": 1919224.7599939709,
            "alpha_harmonic_response_per_s": 1919224.7599939709,
            "clock_rate": 0.00043632098431527097,
            "Mprod_sampled": 1.090263062109908,
            "L_sampled": 0.08631758039822644,
            "harmonic_weight": 0.920541118034209,
            "harmonic_signed_physical_rate": 770.859324669893
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.6,
            "N": 64,
            "L": 128,
            "field_sha": "ec42fddcaacec74c15a0766282c07eee67d98396d5dba44079044b5bef701517",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.999752720865176,
            "Z": 1.0905327280994097,
            "A": 1.2972872382332354,
            "p": 0.13803455147203822,
            "c": 1.0908024607881774,
            "chi": 631.6296412516305,
            "Y": 68.12273510407537,
            "xi": 0.9984167937432157,
            "Kc": 1.0905644412455946,
            "De": 1.530372141686948,
            "cutoffs": {
              "K": 1.0174843563728633,
              "D": 1.0001483968377318,
              "B": 1.0220293753905683,
              "M_sampled": 1.0905327280994097,
              "Mprime_diagnostic": 0.30054347708226725,
              "K_log_prime": 0.055118653358722604,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024986281611295895,
              "Eprime": -2.1146461654977654e-8,
              "full_C": -1.1574280999736948e-9,
              "full_D": 0.00009994567942998732,
              "full_JAA": -2.558274817272631e-10,
              "C_minus_4pE": -0.000013797038128777035,
              "normalized_physical_derivative": -0.00001160445827094644,
              "Eh": 0.000024986281611295895,
              "Ehprime": -2.1146461654977654e-8,
              "Dh": 0.00009994567942998732,
              "Hnorm2": 0.00009994567942998732,
              "edge": 0,
              "C_h": -1.1574280999736948e-9,
              "C_low_donor": 0,
              "C_high_donor": -1.1574280999736948e-9,
              "JAA": -2.558274817272631e-10,
              "Pex": 1.5395124730131047e-48,
              "Mmotion": -3.237926947650536e-46
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.873801097416294e-10,
              "derivative_Reynolds": -7.700479902321055e-10,
              "identity_error": 4.011825970882184e-23
            },
            "first_gradient_high": {
              "mixed_low_pressure": -9.301221191120841e-49,
              "strain": -3.873801097416294e-10,
              "derivative_Reynolds": -7.700479902321055e-10,
              "identity_error": 4.011825970882184e-23
            },
            "alternative_Reynolds_legs": {
              "LL": 3.8510854169691313e-60,
              "LH": -8.23414685690963e-17,
              "HH": -1.1574280176322001e-9
            },
            "joint_geometry": {
              "QG_norm2": 1.5633786320899896,
              "QV_norm2": 56.2395958849134,
              "signed_cross": -0.06550494322368086,
              "QW_norm2": 57.73746957377971,
              "pressure_G": -0.0006012522214740412,
              "pressure_transport": -0.0000028935702499344735,
              "actual_signed_Nh": -0.0006541186314389693,
              "negative_square": -28.869388905521305,
              "positive_square": 28.868734786889856,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 262.5589522615898,
              "eh_s": -332451.87282126676,
              "pressure_R_after_damp": -337708.4617644428,
              "scalar_reaction": 1919224.7599939709,
              "normalization_reaction": 331417.0590115463,
              "activation_return": 3212.357212549091,
              "Sp": 797.079014050527,
              "Sp_s": 2295959.77922157,
              "Ib_s": 1603400.6759855335,
              "PS_net_s": 3899360.455207104,
              "PS_net_physical": 1701.3727920160065,
              "original_shifted_F_physical": 1315.205239812742,
              "signed_terms": {
                "spatial_Q_recovered": 2472639.543008114,
                "spatial_YQK_recovered": 3680441.7767448537,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 3.701810552898465e-38,
                "moving_output": -7.785706419687475e-36,
                "negative_completed_square": -277669743.84306645,
                "positive_completed_square": 277663452.44031346,
                "negative_edge": 0,
                "normalization_reaction": -331417.0590115463,
                "scalar_reaction": -1919224.7599939709,
                "activation": 3212.357212549091
              },
              "Qsp_recovered": 2476560.4490062855,
              "QKsp_recovered": 270561.50265930867
            },
            "identity_errors": {
              "E_p": 8.139457227521792e-22,
              "E_h": 8.139457227521792e-22,
              "donor": 0,
              "Reynolds_legs": 2.6056189295420372e-23,
              "transport_merge": 2.3674570875757694e-19,
              "projection_pair": 3.2526065174565133e-19,
              "one_square": 9.627606871454031e-15,
              "PS_total_ledger": 2.5555861436401495e-14
            }
          }
        }
      ]
    },
    {
      "lane": "audit (N48-primary, 96, 17999794745, bc6ffabfc955045f4508fe0fb6a70477fb7ac7831ea820618f015fd24c82...",
      "rows": [
        {
          "t": 0,
          "field_sha": "348ceab5e7c3ca3048e471fdf311497a5f4c2fff50feba05a0c0acd3ed4ab83d",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5884963265588297,
                "physical_directional": 0.000006171415246533254,
                "mixed_div_FJ": -1.3727281436720171e-12,
                "mixed_gradient_q": 0.0000018290849764669683,
                "weighted_strain": 0.000001378986689651294,
                "Fisher_strain": 1.0174208864941557e-7,
                "Fisher_viscous_total": -5.531512227085057e-7
              },
              "direct": 3433614.0910586147,
              "independent_scalar_recovery": 3433614.091058638,
              "relative_error": 6.780920554239811e-15
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05297026627416036,
                "physical_directional": 0.000006171415246533254,
                "mixed_div_FJ": -1.3727281436711302e-12,
                "mixed_gradient_q": 0.00000285779687913183,
                "weighted_strain": 0.000001378986689651294,
                "Fisher_strain": 1.0174208864941557e-7,
                "Fisher_viscous_total": -5.531512227085057e-7
              },
              "direct": 309111.32742132375,
              "independent_scalar_recovery": 309111.3274213474,
              "relative_error": 7.645242420590669e-14
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.77456554332389e-7,
            "Fisher_Hessian": -3.0320554620427604e-7,
            "density_gradient_cross": 1.96825587374819e-7,
            "density_log_gradient": 2.988391380867506e-7,
            "density_square": -2.6815384763341035e-7
          },
          "gram_H_G_V": [
            [
              0.000099994713223953,
              -0.00008990241088483688,
              -1.500063302161611e-8
            ],
            [
              -0.00008990241088483688,
              0.013847341340380157,
              -0.00003161744387819488
            ],
            [
              -1.500063302161611e-8,
              -0.00003161744387819488,
              56.27960440064727
            ]
          ],
          "Gram_eigenvalues": [
            0.00009940681083923102,
            0.013847929224998072,
            56.279604400665036
          ],
          "record": {
            "product": 1.0001014332539193,
            "product_log_rate": 0.0003996789866403352,
            "scalar_signed_per_s": 17.149426705584958,
            "alpha_harmonic_response_per_s": 17.149426705584958,
            "clock_rate": 0.0004000405733015681,
            "Mprod_sampled": 1.00010143325392,
            "L_sampled": 0,
            "harmonic_weight": 1,
            "harmonic_signed_physical_rate": 0.006860466491095429
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0,
            "N": 48,
            "L": 96,
            "field_sha": "348ceab5e7c3ca3048e471fdf311497a5f4c2fff50feba05a0c0acd3ed4ab83d",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999999999999997,
            "Z": 1.0001014332539198,
            "A": 1.0006042828775081,
            "p": 0.0005999603396955693,
            "c": 1.0001014332539202,
            "chi": 1.999096125029897,
            "Y": 3.0755698363473023,
            "xi": 0.4997739290875547,
            "Kc": 1.0004013246615013,
            "De": 1.3897131823009645,
            "cutoffs": {
              "K": 1.0000202858277376,
              "D": 1.0000000000000002,
              "B": 1.000025357348971,
              "M_sampled": 1.0001014332539202,
              "Mprime_diagnostic": 0.00079980067809909,
              "K_log_prime": 0.00015994391198838044,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024998677970304006,
              "Eprime": -2.000494289800602e-8,
              "full_C": -6.000253208747921e-12,
              "full_D": 0.000099994713223953,
              "full_JAA": -4.9567113209696096e-21,
              "C_minus_4pE": -5.99988615612237e-8,
              "normalized_physical_derivative": -6.997509553288974e-8,
              "Eh": 0.000024998677970304006,
              "Ehprime": -2.000494289800602e-8,
              "Dh": 0.000099994713223953,
              "Hnorm2": 0.000099994713223953,
              "edge": 0,
              "C_h": -6.000253208747921e-12,
              "C_low_donor": 0,
              "C_high_donor": -6.000253208747921e-12,
              "JAA": -4.9567113209696096e-21,
              "Pex": 0,
              "Mmotion": 0
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479346109e-12,
              "derivative_Reynolds": -4.000568729206719e-12,
              "identity_error": 1.950918399403387e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479346109e-12,
              "derivative_Reynolds": -4.000568729206719e-12,
              "identity_error": 1.950918399403387e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 0,
              "LH": 0,
              "HH": -6.000253208828155e-12
            },
            "joint_geometry": {
              "QG_norm2": 0.013847341340380157,
              "QV_norm2": 56.27960440064727,
              "signed_cross": -0.00006323488775638976,
              "QW_norm2": 56.29338850709989,
              "pressure_G": -0.00008990241088483688,
              "pressure_transport": -1.500063302161611e-8,
              "actual_signed_Nh": -0.000139914768129835,
              "negative_square": -28.146834168318072,
              "positive_square": 28.146694253549946,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 312.420091841391,
              "eh_s": -2186.49995159802,
              "pressure_R_after_damp": -1654.2208147491865,
              "scalar_reaction": 17.149426705584958,
              "normalization_reaction": 780.4148231059035,
              "activation_return": 250114855.03908733,
              "Sp": 159.89865841767207,
              "Sp_s": 250362857.6676124,
              "Ib_s": 1561383.1691330138,
              "PS_net_s": 251924240.8367454,
              "PS_net_physical": 100779.91773289395,
              "original_shifted_F_physical": 2316.310704842803,
              "signed_terms": {
                "spatial_Q_recovered": 1716030.8052587684,
                "spatial_YQK_recovered": 95026.36264078126,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 0,
                "moving_output": 0,
                "negative_completed_square": -175784677.13460532,
                "positive_completed_square": 175783803.32861367,
                "negative_edge": 0,
                "normalization_reaction": -780.4148231059035,
                "scalar_reaction": -17.149426705584958,
                "activation": 250114855.03908733
              },
              "Qsp_recovered": 3433614.091058638,
              "QKsp_recovered": 309111.3274213474
            },
            "identity_errors": {
              "E_p": 6.673693182077827e-21,
              "E_h": 6.673693182077827e-21,
              "donor": 0,
              "Reynolds_legs": 8.023409603694285e-23,
              "transport_merge": 2.5368967642511316e-19,
              "projection_pair": 1.3552527156068805e-20,
              "one_square": 2.920840652675949e-15,
              "PS_total_ledger": 0
            }
          }
        },
        {
          "t": 0.15,
          "field_sha": "de673638531aaa8a321a70b59d0b9c8ceb9f9b1e00f85947e6206cbbf3fe9c32",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5819106035941738,
                "physical_directional": 0.001057249023967542,
                "mixed_div_FJ": -7.408013604175281e-11,
                "mixed_gradient_q": 0.00011651858185224392,
                "weighted_strain": 0.00008858586430816222,
                "Fisher_strain": 0.000006589167882028009,
                "Fisher_viscous_total": -5.729269268426276e-7
              },
              "direct": 3361454.872954004,
              "independent_scalar_recovery": 3361454.8729540086,
              "relative_error": 1.3852968577814682e-15
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05227610392685191,
                "physical_directional": 0.001057249023967542,
                "mixed_div_FJ": -7.408013604176839e-11,
                "mixed_gradient_q": 0.0001820645678906988,
                "weighted_strain": 0.00008858586430816222,
                "Fisher_strain": 0.000006589167882028009,
                "Fisher_viscous_total": -5.729269268426276e-7
              },
              "direct": 309009.1888201749,
              "independent_scalar_recovery": 309009.18882017926,
              "relative_error": 1.4127652919248626e-14
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.934987668508378e-7,
            "Fisher_Hessian": -3.0500526221149044e-7,
            "density_gradient_cross": 1.9522298431374153e-7,
            "density_log_gradient": 2.9990684084151555e-7,
            "density_square": -2.6955272293555647e-7
          },
          "gram_H_G_V": [
            [
              0.00009998263775924592,
              -0.00023733212460113397,
              -9.37584304649581e-7
            ],
            [
              -0.00023733212460113397,
              0.15238210226316765,
              -0.005113164435020823
            ],
            [
              -9.37584304649581e-7,
              -0.005113164435020823,
              56.26952064344161
            ]
          ],
          "Gram_eigenvalues": [
            0.00009961275444418114,
            0.15238200625581477,
            56.269521109332274
          ],
          "record": {
            "product": 1.0057853869326272,
            "product_log_rate": 0.07494443388865481,
            "scalar_signed_per_s": 96936.50713404056,
            "alpha_harmonic_response_per_s": 96936.50713404056,
            "clock_rate": 0.00040236253514272405,
            "Mprod_sampled": 1.0057853869326276,
            "L_sampled": 0.005667287739937603,
            "harmonic_weight": 0.9943646494133525,
            "harmonic_signed_physical_rate": 38.78381969248216
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.15,
            "N": 48,
            "L": 96,
            "field_sha": "de673638531aaa8a321a70b59d0b9c8ceb9f9b1e00f85947e6206cbbf3fe9c32",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999398778217928,
            "Z": 1.0058458605767058,
            "A": 1.018072757040157,
            "p": 0.037875829378927965,
            "c": 1.00590633785681,
            "chi": 187.2609645355547,
            "Y": 21.460669920951638,
            "xi": 0.9946598587565743,
            "Kc": 1.0062128023792947,
            "De": 1.398750899670722,
            "cutoffs": {
              "K": 1.001166447738697,
              "D": 1.0000360750420594,
              "B": 1.0014883784891115,
              "M_sampled": 1.0058458605767058,
              "Mprime_diagnostic": 0.07578726329059246,
              "K_log_prime": 0.015069359284759502,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024995649510746745,
              "Eprime": -2.0371553608685875e-8,
              "full_C": -3.7503372185944853e-10,
              "full_D": 0.00009998263775924592,
              "full_JAA": -1.916258201589668e-11,
              "C_minus_4pE": -0.0000037872988580599712,
              "normalized_physical_derivative": -0.000003752878940830811,
              "Eh": 0.000024995649510746745,
              "Ehprime": -2.0371553608685875e-8,
              "Dh": 0.00009998263775924592,
              "Hnorm2": 0.00009998263775924592,
              "edge": 0,
              "C_h": -3.7503372185944853e-10,
              "C_low_donor": 0,
              "C_high_donor": -3.7503372185944853e-10,
              "JAA": -1.916258201589668e-11,
              "Pex": 3.080127505217126e-177,
              "Mmotion": -4.093322403583103e-174
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.2491520790680846e-10,
              "derivative_Reynolds": -2.501185139528832e-10,
              "identity_error": 2.4313940130230557e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.107206442319565e-177,
              "strain": -1.2491520790680846e-10,
              "derivative_Reynolds": -2.501185139528832e-10,
              "identity_error": 2.4313940130230557e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 1.9424755287197773e-267,
              "LH": -2.2176811709608595e-119,
              "HH": -3.750337218594943e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.15238210226316765,
              "QV_norm2": 56.26952064344161,
              "signed_cross": -0.010226328870041646,
              "QW_norm2": 56.41167641683473,
              "pressure_G": -0.00023733212460113397,
              "pressure_transport": -9.37584304649581e-7,
              "actual_signed_Nh": -0.0002882610277854065,
              "negative_square": -28.206126469445152,
              "positive_square": 28.205838208417365,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 308.805809402813,
              "eh_s": -116588.85374043367,
              "pressure_R_after_damp": -118865.5627358807,
              "scalar_reaction": 96936.50713404058,
              "normalization_reaction": 115344.09256986504,
              "activation_return": 32483.717094427335,
              "Sp": 377.800388418738,
              "Sp_s": 1496268.6311533456,
              "Ib_s": 2983143.4094402976,
              "PS_net_s": 4479412.040593643,
              "PS_net_physical": 1802.3475846021008,
              "original_shifted_F_physical": 1555.5648107927766,
              "signed_terms": {
                "spatial_Q_recovered": 3343504.2291490324,
                "spatial_YQK_recovered": 1319226.164220103,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 9.406905609540967e-167,
                "moving_output": -1.2501267371141265e-163,
                "negative_completed_square": -344573228.03607976,
                "positive_completed_square": 344569706.56591374,
                "negative_edge": 0,
                "normalization_reaction": -115344.09256986504,
                "scalar_reaction": -96936.50713404058,
                "activation": 32483.717094427335
              },
              "Qsp_recovered": 3361454.8729540086,
              "QKsp_recovered": 309009.18882017926
            },
            "identity_errors": {
              "E_p": 1.004859008129418e-20,
              "E_h": 1.004859008129418e-20,
              "donor": 0,
              "Reynolds_legs": 4.5753427631839343e-23,
              "transport_merge": 9.59794208357529e-19,
              "projection_pair": 9.215718466126788e-19,
              "one_square": 1.822327011513636e-15,
              "PS_total_ledger": 2.9107650572124518e-15
            }
          }
        },
        {
          "t": 0.3,
          "field_sha": "edccf5a6041b25ee871e0a604dedf9e3507818159505493b0e72204393867e7c",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5632035589236651,
                "physical_directional": 0.0038767803278917353,
                "mixed_div_FJ": -6.78601196610093e-11,
                "mixed_gradient_q": 0.00023334461285770626,
                "weighted_strain": 0.00018160414472598551,
                "Fisher_strain": 0.000013831324084575753,
                "Fisher_viscous_total": -6.348429876801975e-7
              },
              "direct": 3157682.1712724566,
              "independent_scalar_recovery": 3157682.1712724585,
              "relative_error": 5.89877336666965e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05025323600321894,
                "physical_directional": 0.0038767803278917353,
                "mixed_div_FJ": -6.786011966103129e-11,
                "mixed_gradient_q": 0.0003646899873982873,
                "weighted_strain": 0.00018160414472598551,
                "Fisher_strain": 0.000013831324084575753,
                "Fisher_viscous_total": -6.348429876801975e-7
              },
              "direct": 304298.6766890137,
              "independent_scalar_recovery": 304298.67668901413,
              "relative_error": 1.3389924360751644e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -5.440216410408931e-7,
            "Fisher_Hessian": -3.1113508084473607e-7,
            "density_gradient_cross": 1.9089360078853227e-7,
            "density_log_gradient": 3.035009875140715e-7,
            "density_square": -2.740808540971722e-7
          },
          "gram_H_G_V": [
            [
              0.00009997042254414698,
              -0.00037659810586136797,
              -0.0000017743287017961546
            ],
            [
              -0.00037659810586136797,
              0.45119176109244885,
              -0.014801070306434967
            ],
            [
              -0.0000017743287017961546,
              -0.014801070306434967,
              56.25951636244211
            ]
          ],
          "Gram_eigenvalues": [
            0.00009965601284183892,
            0.4511881500721881,
            56.25952028787208
          ],
          "record": {
            "product": 1.0227123012618728,
            "product_log_rate": 0.14696753613232258,
            "scalar_signed_per_s": 453431.36087927106,
            "alpha_harmonic_response_per_s": 453431.36087927106,
            "clock_rate": 0.00040918387680177797,
            "Mprod_sampled": 1.022712301261873,
            "L_sampled": 0.022356788868826902,
            "harmonic_weight": 0.9781321069980243,
            "harmonic_signed_physical_rate": 181.4795031716578
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.3,
            "N": 48,
            "L": 96,
            "field_sha": "edccf5a6041b25ee871e0a604dedf9e3507818159505493b0e72204393867e7c",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998790735825428,
            "Z": 1.0228359891536876,
            "A": 1.0706721174214944,
            "p": 0.073897713630906,
            "c": 1.0229596920044448,
            "chi": 360.17235371304344,
            "Y": 39.00830073968944,
            "xi": 0.9972235514755896,
            "Kc": 1.023274074140726,
            "De": 1.4253147507348396,
            "cutoffs": {
              "K": 1.0045260418682997,
              "D": 1.0000725628703453,
              "B": 1.0057215605017489,
              "M_sampled": 1.0228359891536876,
              "Mprime_diagnostic": 0.15074221318875874,
              "K_log_prime": 0.029475344001824867,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024992568227348933,
              "Eprime": -2.070378668684426e-8,
              "full_C": -7.097314807185848e-10,
              "full_D": 0.00009997042254414698,
              "full_JAA": -7.325672890631543e-11,
              "C_minus_4pE": -0.000007388284330542764,
              "normalized_physical_derivative": -0.000007070089345809821,
              "Eh": 0.000024992568227348933,
              "Ehprime": -2.070378668684426e-8,
              "Dh": 0.00009997042254414698,
              "Hnorm2": 0.00009997042254414698,
              "edge": 0,
              "C_h": -7.097314807185848e-10,
              "C_low_donor": 0,
              "C_high_donor": -7.097314807185848e-10,
              "JAA": -7.325672890631543e-11,
              "Pex": 8.633814399517945e-73,
              "Mmotion": -4.0561655928371596e-70
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -2.3630212158176655e-10,
              "derivative_Reynolds": -4.73429359136983e-10,
              "identity_error": 1.6471233947462164e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -3.6928128798345994e-73,
              "strain": -2.3630212158176655e-10,
              "derivative_Reynolds": -4.73429359136983e-10,
              "identity_error": 1.6471233947462164e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 2.4683456152535848e-102,
              "LH": -3.8888465854581104e-38,
              "HH": -7.097314807184992e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.45119176109244885,
              "QV_norm2": 56.25951636244211,
              "signed_cross": -0.029602140612869934,
              "QW_norm2": 56.68110598292168,
              "pressure_G": -0.00037659810586136797,
              "pressure_transport": -0.0000017743287017961546,
              "actual_signed_Nh": -0.00042835764583523764,
              "negative_square": -28.34098134910667,
              "positive_square": 28.34055299146084,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 298.57701878458846,
              "eh_s": -215981.42505853204,
              "pressure_R_after_damp": -219767.65351721563,
              "scalar_reaction": 453431.3608792712,
              "normalization_reaction": 214778.9692380298,
              "activation_return": 10104.722135920923,
              "Sp": 491.90379820387454,
              "Sp_s": 2202879.8551984983,
              "Ib_s": 2650384.355222171,
              "PS_net_s": 4853264.21042067,
              "PS_net_physical": 1985.8774647632497,
              "original_shifted_F_physical": 1619.7916440016154,
              "signed_terms": {
                "spatial_Q_recovered": 3148915.029267472,
                "spatial_YQK_recovered": 2367443.473413762,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 2.5137507514486066e-62,
                "moving_output": -1.1809599830595943e-59,
                "negative_completed_square": -330061128.7964936,
                "positive_completed_square": 330056140.1122145,
                "negative_edge": 0,
                "normalization_reaction": -214778.9692380298,
                "scalar_reaction": -453431.3608792712,
                "activation": 10104.722135920923
              },
              "Qsp_recovered": 3157682.1712724585,
              "QKsp_recovered": 304298.67668901413
            },
            "identity_errors": {
              "E_p": 1.2159555004529507e-20,
              "E_h": 1.2159555004529507e-20,
              "donor": 0,
              "Reynolds_legs": 8.561319339923836e-23,
              "transport_merge": 3.0726120161649745e-19,
              "projection_pair": 5.421010862427522e-20,
              "one_square": 4.636102699656641e-15,
              "PS_total_ledger": 2.0724781033454452e-14
            }
          }
        },
        {
          "t": 0.45,
          "field_sha": "dbc800b737bba22342e9ed4f174f37a86fde58d96b95edf387bba9a10bfaf7cb",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5339677674984525,
                "physical_directional": 0.007783030453833556,
                "mixed_div_FJ": 9.35935931393678e-11,
                "mixed_gradient_q": 0.00035422481655954805,
                "weighted_strain": 0.0002855262633088465,
                "Fisher_strain": 0.000022577885279910283,
                "Fisher_viscous_total": -7.499813576707195e-7
              },
              "direct": 2849891.382562835,
              "independent_scalar_recovery": 2849891.3825628385,
              "relative_error": 1.307169220993907e-15
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.046955329695158546,
                "physical_directional": 0.007783030453833556,
                "mixed_div_FJ": 9.359359313955731e-11,
                "mixed_gradient_q": 0.0005538119514627662,
                "weighted_strain": 0.0002855262633088465,
                "Fisher_strain": 0.000022577885279910283,
                "Fisher_viscous_total": -7.499813576707195e-7
              },
              "direct": 292125.7289874089,
              "independent_scalar_recovery": 292125.72898741165,
              "relative_error": 9.365008937815464e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -6.388448143137472e-7,
            "Fisher_Hessian": -3.2423160093783077e-7,
            "density_gradient_cross": 1.8510322558869116e-7,
            "density_log_gradient": 3.1102621103170626e-7,
            "density_square": -2.830343790395389e-7
          },
          "gram_H_G_V": [
            [
              0.00009995809040389475,
              -0.0005000419737509939,
              -0.0000024475905334512
            ],
            [
              -0.0005000419737509939,
              0.9236303284341093,
              -0.025484593668265304
            ],
            [
              -0.0000024475905334512,
              -0.025484593668265304,
              56.249559253652095
            ]
          ],
          "Gram_eigenvalues": [
            0.00009968733998384743,
            0.9236188603055976,
            56.24957099253103
          ],
          "record": {
            "product": 1.0508743449157296,
            "product_log_rate": 0.21427780402652485,
            "scalar_signed_per_s": 1093675.2493430348,
            "alpha_harmonic_response_per_s": 1093675.2493430348,
            "clock_rate": 0.0004205037016541894,
            "Mprod_sampled": 1.05087434491573,
            "L_sampled": 0.04952109899290862,
            "harmonic_weight": 0.9528155279198982,
            "harmonic_signed_physical_rate": 438.19461199743074
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.45,
            "N": 48,
            "L": 96,
            "field_sha": "dbc800b737bba22342e9ed4f174f37a86fde58d96b95edf387bba9a10bfaf7cb",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998169126894948,
            "Z": 1.0510667819059902,
            "A": 1.161840294712896,
            "p": 0.10757023216562352,
            "c": 1.0512592541354735,
            "chi": 510.57412071188133,
            "Y": 54.841857040178205,
            "xi": 0.9980414205118627,
            "Kc": 1.051492772426553,
            "De": 1.4693295748968553,
            "cutoffs": {
              "K": 1.0100109033946763,
              "D": 1.000109868478919,
              "B": 1.0126219526736548,
              "M_sampled": 1.0510667819059907,
              "Mprime_diagnostic": 0.22566225938451923,
              "K_log_prime": 0.042939661545635846,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.0000249894416552762,
              "Eprime": -2.0970591992144536e-8,
              "full_C": -9.790362133803447e-10,
              "full_D": 0.00009995809040389475,
              "full_JAA": -1.5575506045011594e-10,
              "C_minus_4pE": -0.000010753459198402837,
              "normalized_physical_derivative": -0.000009739736600882743,
              "Eh": 0.0000249894416552762,
              "Ehprime": -2.0970591992144536e-8,
              "Dh": 0.00009995809040389475,
              "Hnorm2": 0.00009995809040389475,
              "edge": 0,
              "C_h": -9.790362133803447e-10,
              "C_low_donor": 0,
              "C_high_donor": -9.790362133803447e-10,
              "JAA": -1.5575506045011594e-10,
              "Pex": 7.714359948833812e-53,
              "Mmotion": -3.1271196939667085e-50
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.262215275915499e-10,
              "derivative_Reynolds": -6.528146857885614e-10,
              "identity_error": 2.3347172789309206e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.9822878052263573e-53,
              "strain": -3.262215275915499e-10,
              "derivative_Reynolds": -6.528146857885614e-10,
              "identity_error": 2.3347172789309206e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 7.219454950023635e-71,
              "LH": -2.031724843264731e-22,
              "HH": -9.790362133800757e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.9236303284341093,
              "QV_norm2": 56.249559253652095,
              "signed_cross": -0.05096918733653061,
              "QW_norm2": 57.12222039474969,
              "pressure_G": -0.0005000419737509939,
              "pressure_transport": -0.0000024475905334512,
              "actual_signed_Nh": -0.0005524686094863924,
              "negative_square": -28.561662665984322,
              "positive_square": 28.561110197374845,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 282.7004000363828,
              "eh_s": -289525.88772014034,
              "pressure_R_after_damp": -294329.334181346,
              "scalar_reaction": 1093675.2493430348,
              "normalization_reaction": 288395.7622557053,
              "activation_return": 5330.325311278289,
              "Sp": 640.599550886255,
              "Sp_s": 2498356.7167178686,
              "Ib_s": 2161146.5924804765,
              "PS_net_s": 4659503.309198345,
              "PS_net_physical": 1959.3383893878492,
              "original_shifted_F_physical": 1538.5549887548018,
              "signed_terms": {
                "spatial_Q_recovered": 2844309.643757532,
                "spatial_YQK_recovered": 3197867.923653918,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 2.071326263189913e-42,
                "moving_output": -8.396399951794867e-40,
                "negative_completed_square": -306755310.3189981,
                "positive_completed_square": 306749376.7470726,
                "negative_edge": 0,
                "normalization_reaction": -288395.7622557053,
                "scalar_reaction": -1093675.2493430348,
                "activation": 5330.325311278289
              },
              "Qsp_recovered": 2849891.3825628385,
              "QKsp_recovered": 292125.72898741165
            },
            "identity_errors": {
              "E_p": 9.419932815753879e-21,
              "E_h": 9.419932815753879e-21,
              "donor": 0,
              "Reynolds_legs": 6.596765385110396e-23,
              "transport_merge": 3.38389662428093e-19,
              "projection_pair": 5.421010862427522e-19,
              "one_square": 9.062303858720089e-15,
              "PS_total_ledger": 2.6183747317826205e-14
            }
          }
        },
        {
          "t": 0.6,
          "field_sha": "0f218e1f851706c4b0d34f74b228b4e1f2ff42f3a2320edc5f64eeba29c8f30f",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.49654855990601887,
                "physical_directional": 0.011936784573988243,
                "mixed_div_FJ": 4.684288555742483e-10,
                "mixed_gradient_q": 0.0004807232452802368,
                "weighted_strain": 0.0004043253407964497,
                "Fisher_strain": 0.00003357258342329853,
                "Fisher_viscous_total": -9.361663650724487e-7
              },
              "direct": 2476560.4490062874,
              "independent_scalar_recovery": 2476560.4490062864,
              "relative_error": 3.760548526038074e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.042526014771206766,
                "physical_directional": 0.011936784573988243,
                "mixed_div_FJ": 4.684288555742954e-10,
                "mixed_gradient_q": 0.0007519586593783364,
                "weighted_strain": 0.0004043253407964497,
                "Fisher_strain": 0.00003357258342329853,
                "Fisher_viscous_total": -9.361663650724487e-7
              },
              "direct": 270561.50265931134,
              "independent_scalar_recovery": 270561.502659309,
              "relative_error": 8.605460916110003e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -7.936787940910624e-7,
            "Fisher_Hessian": -3.49128495132858e-7,
            "density_gradient_cross": 1.8040556457913497e-7,
            "density_log_gradient": 3.250041680502391e-7,
            "density_square": -2.987688084779025e-7
          },
          "gram_H_G_V": [
            [
              0.00009994567942998723,
              -0.0006012522214740355,
              -0.0000028935702499339467
            ],
            [
              -0.0006012522214740355,
              1.5633786320899814,
              -0.032752471611843095
            ],
            [
              -0.0000028935702499339467,
              -0.032752471611843095,
              56.23959588491334
            ]
          ],
          "Gram_eigenvalues": [
            0.00009971442773215158,
            1.5633592437690031,
            56.23961550448601
          ],
          "record": {
            "product": 1.0902630621099079,
            "product_log_rate": 0.2751569458092975,
            "scalar_signed_per_s": 1919224.7599939732,
            "alpha_harmonic_response_per_s": 1919224.7599939732,
            "clock_rate": 0.00043632098431527097,
            "Mprod_sampled": 1.090263062109908,
            "L_sampled": 0.08631758039822644,
            "harmonic_weight": 0.920541118034209,
            "harmonic_signed_physical_rate": 770.859324669894
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.6,
            "N": 48,
            "L": 96,
            "field_sha": "0f218e1f851706c4b0d34f74b228b4e1f2ff42f3a2320edc5f64eeba29c8f30f",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9997527208651759,
            "Z": 1.0905327280994097,
            "A": 1.297287238233235,
            "p": 0.13803455147203816,
            "c": 1.0908024607881774,
            "chi": 631.6296412516302,
            "Y": 68.12273510407546,
            "xi": 0.9984167937432157,
            "Kc": 1.0905644412455942,
            "De": 1.530372141686949,
            "cutoffs": {
              "K": 1.0174843563728633,
              "D": 1.0001483968377318,
              "B": 1.0220293753905683,
              "M_sampled": 1.0905327280994097,
              "Mprime_diagnostic": 0.3005434770822669,
              "K_log_prime": 0.055118653358722534,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024986281611295875,
              "Eprime": -2.1146461654978518e-8,
              "full_C": -1.1574280999736212e-9,
              "full_D": 0.00009994567942998723,
              "full_JAA": -2.558274817047548e-10,
              "C_minus_4pE": -0.000013797038128777019,
              "normalized_physical_derivative": -0.000011604458270946418,
              "Eh": 0.000024986281611295875,
              "Ehprime": -2.1146461654978518e-8,
              "Dh": 0.00009994567942998723,
              "Hnorm2": 0.00009994567942998723,
              "edge": 0,
              "C_h": -1.1574280999736212e-9,
              "C_low_donor": 0,
              "C_high_donor": -1.1574280999736212e-9,
              "JAA": -2.558274817047548e-10,
              "Pex": 1.521722551102731e-45,
              "Mmotion": -3.358025908516556e-43
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.8738010974168735e-10,
              "derivative_Reynolds": -7.700479902320692e-10,
              "identity_error": 1.3524403015242002e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -6.701377421622805e-46,
              "strain": -3.8738010974168735e-10,
              "derivative_Reynolds": -7.700479902320692e-10,
              "identity_error": 1.3524403015242002e-22
            },
            "alternative_Reynolds_legs": {
              "LL": -2.2451590895573827e-58,
              "LH": -8.234146856910619e-17,
              "HH": -1.157428017632188e-9
            },
            "joint_geometry": {
              "QG_norm2": 1.5633786320899814,
              "QV_norm2": 56.23959588491334,
              "signed_cross": -0.06550494322368619,
              "QW_norm2": 57.73746957377965,
              "pressure_G": -0.0006012522214740355,
              "pressure_transport": -0.0000028935702499339467,
              "actual_signed_Nh": -0.0006541186314389632,
              "negative_square": -28.869388905521266,
              "positive_square": 28.868734786889824,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 262.55895226158964,
              "eh_s": -332451.87282126653,
              "pressure_R_after_damp": -337708.4617644424,
              "scalar_reaction": 1919224.7599939734,
              "normalization_reaction": 331417.05901154596,
              "activation_return": 3212.3572125490987,
              "Sp": 797.0790140505281,
              "Sp_s": 2295959.779221578,
              "Ib_s": 1603400.6759855342,
              "PS_net_s": 3899360.4552071122,
              "PS_net_physical": 1701.3727920160104,
              "original_shifted_F_physical": 1315.205239812744,
              "signed_terms": {
                "spatial_Q_recovered": 2472639.543008115,
                "spatial_YQK_recovered": 3680441.776744863,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 3.659034075398305e-35,
                "moving_output": -8.074488490972576e-33,
                "negative_completed_square": -277669743.8430661,
                "positive_completed_square": 277663452.44031316,
                "negative_edge": 0,
                "normalization_reaction": -331417.05901154596,
                "scalar_reaction": -1919224.7599939734,
                "activation": 3212.3572125490987
              },
              "Qsp_recovered": 2476560.4490062864,
              "QKsp_recovered": 270561.502659309
            },
            "identity_errors": {
              "E_p": 1.3234889800848443e-22,
              "E_h": 1.3234889800848443e-22,
              "donor": 0,
              "Reynolds_legs": 3.5361971186641933e-23,
              "transport_merge": 1.0630263488041469e-19,
              "projection_pair": 4.336808689942018e-19,
              "one_square": 2.5283594662361963e-15,
              "PS_total_ledger": 1.027011253986226e-14
            }
          }
        }
      ]
    },
    {
      "lane": "audit (N48-quarter, 96, 18002662028, e8102d38b7a4e2243628dee3df4431a4045400c1942d71bd4d0ab0e3c43a...",
      "rows": [
        {
          "t": 0,
          "field_sha": "1477f4f1d00e1a3382515e5234d6d44775d07ff54c86125e1b1000320adea7ec",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5884963265588297,
                "physical_directional": 0.000006171415246533254,
                "mixed_div_FJ": -1.3727281436720171e-12,
                "mixed_gradient_q": 0.0000018290849764669683,
                "weighted_strain": 0.000001378986689651294,
                "Fisher_strain": 1.0174208864941557e-7,
                "Fisher_viscous_total": -5.531512227085057e-7
              },
              "direct": 3433614.0910586147,
              "independent_scalar_recovery": 3433614.091058638,
              "relative_error": 6.780920554239811e-15
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05297026627416036,
                "physical_directional": 0.000006171415246533254,
                "mixed_div_FJ": -1.3727281436711302e-12,
                "mixed_gradient_q": 0.00000285779687913183,
                "weighted_strain": 0.000001378986689651294,
                "Fisher_strain": 1.0174208864941557e-7,
                "Fisher_viscous_total": -5.531512227085057e-7
              },
              "direct": 309111.32742132375,
              "independent_scalar_recovery": 309111.3274213474,
              "relative_error": 7.645242420590669e-14
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.77456554332389e-7,
            "Fisher_Hessian": -3.0320554620427604e-7,
            "density_gradient_cross": 1.96825587374819e-7,
            "density_log_gradient": 2.988391380867506e-7,
            "density_square": -2.6815384763341035e-7
          },
          "gram_H_G_V": [
            [
              0.000099994713223953,
              -0.00008990241088483688,
              -1.500063302161611e-8
            ],
            [
              -0.00008990241088483688,
              0.013847341340380157,
              -0.00003161744387819488
            ],
            [
              -1.500063302161611e-8,
              -0.00003161744387819488,
              56.27960440064727
            ]
          ],
          "Gram_eigenvalues": [
            0.00009940681083923102,
            0.013847929224998072,
            56.279604400665036
          ],
          "record": {
            "product": 1.0001014332539193,
            "product_log_rate": 0.0003996789866403352,
            "scalar_signed_per_s": 17.149426705584958,
            "alpha_harmonic_response_per_s": 17.149426705584958,
            "clock_rate": 0.0004000405733015681,
            "Mprod_sampled": 1.00010143325392,
            "L_sampled": 0,
            "harmonic_weight": 1,
            "harmonic_signed_physical_rate": 0.006860466491095429
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0,
            "N": 48,
            "L": 96,
            "field_sha": "1477f4f1d00e1a3382515e5234d6d44775d07ff54c86125e1b1000320adea7ec",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999999999999997,
            "Z": 1.0001014332539198,
            "A": 1.0006042828775081,
            "p": 0.0005999603396955693,
            "c": 1.0001014332539202,
            "chi": 1.999096125029897,
            "Y": 3.0755698363473023,
            "xi": 0.4997739290875547,
            "Kc": 1.0004013246615013,
            "De": 1.3897131823009645,
            "cutoffs": {
              "K": 1.0000202858277376,
              "D": 1.0000000000000002,
              "B": 1.000025357348971,
              "M_sampled": 1.0001014332539202,
              "Mprime_diagnostic": 0.00079980067809909,
              "K_log_prime": 0.00015994391198838044,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024998677970304006,
              "Eprime": -2.000494289800602e-8,
              "full_C": -6.000253208747921e-12,
              "full_D": 0.000099994713223953,
              "full_JAA": -4.9567113209696096e-21,
              "C_minus_4pE": -5.99988615612237e-8,
              "normalized_physical_derivative": -6.997509553288974e-8,
              "Eh": 0.000024998677970304006,
              "Ehprime": -2.000494289800602e-8,
              "Dh": 0.000099994713223953,
              "Hnorm2": 0.000099994713223953,
              "edge": 0,
              "C_h": -6.000253208747921e-12,
              "C_low_donor": 0,
              "C_high_donor": -6.000253208747921e-12,
              "JAA": -4.9567113209696096e-21,
              "Pex": 0,
              "Mmotion": 0
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479346109e-12,
              "derivative_Reynolds": -4.000568729206719e-12,
              "identity_error": 1.950918399403387e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": 0,
              "strain": -1.999684479346109e-12,
              "derivative_Reynolds": -4.000568729206719e-12,
              "identity_error": 1.950918399403387e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 0,
              "LH": 0,
              "HH": -6.000253208828155e-12
            },
            "joint_geometry": {
              "QG_norm2": 0.013847341340380157,
              "QV_norm2": 56.27960440064727,
              "signed_cross": -0.00006323488775638976,
              "QW_norm2": 56.29338850709989,
              "pressure_G": -0.00008990241088483688,
              "pressure_transport": -1.500063302161611e-8,
              "actual_signed_Nh": -0.000139914768129835,
              "negative_square": -28.146834168318072,
              "positive_square": 28.146694253549946,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 312.420091841391,
              "eh_s": -2186.49995159802,
              "pressure_R_after_damp": -1654.2208147491865,
              "scalar_reaction": 17.149426705584958,
              "normalization_reaction": 780.4148231059035,
              "activation_return": 250114855.03908733,
              "Sp": 159.89865841767207,
              "Sp_s": 250362857.6676124,
              "Ib_s": 1561383.1691330138,
              "PS_net_s": 251924240.8367454,
              "PS_net_physical": 100779.91773289395,
              "original_shifted_F_physical": 2316.310704842803,
              "signed_terms": {
                "spatial_Q_recovered": 1716030.8052587684,
                "spatial_YQK_recovered": 95026.36264078126,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 0,
                "moving_output": 0,
                "negative_completed_square": -175784677.13460532,
                "positive_completed_square": 175783803.32861367,
                "negative_edge": 0,
                "normalization_reaction": -780.4148231059035,
                "scalar_reaction": -17.149426705584958,
                "activation": 250114855.03908733
              },
              "Qsp_recovered": 3433614.091058638,
              "QKsp_recovered": 309111.3274213474
            },
            "identity_errors": {
              "E_p": 6.673693182077827e-21,
              "E_h": 6.673693182077827e-21,
              "donor": 0,
              "Reynolds_legs": 8.023409603694285e-23,
              "transport_merge": 2.5368967642511316e-19,
              "projection_pair": 1.3552527156068805e-20,
              "one_square": 2.920840652675949e-15,
              "PS_total_ledger": 0
            }
          }
        },
        {
          "t": 0.15,
          "field_sha": "adea41e671b9bdffdebaf5a665c4d70f721b3c07a3a0216fbf48ca5d76390f3a",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5819106035941729,
                "physical_directional": 0.0010572490239675386,
                "mixed_div_FJ": -7.40801360417274e-11,
                "mixed_gradient_q": 0.00011651858185224452,
                "weighted_strain": 0.0000885858643081627,
                "Fisher_strain": 0.000006589167882028047,
                "Fisher_viscous_total": -5.729269268426281e-7
              },
              "direct": 3361454.8729539975,
              "independent_scalar_recovery": 3361454.872954007,
              "relative_error": 2.770593715562938e-15
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05227610392685157,
                "physical_directional": 0.0010572490239675386,
                "mixed_div_FJ": -7.408013604174218e-11,
                "mixed_gradient_q": 0.0001820645678906998,
                "weighted_strain": 0.0000885858643081627,
                "Fisher_strain": 0.000006589167882028047,
                "Fisher_viscous_total": -5.729269268426281e-7
              },
              "direct": 309009.1888201729,
              "independent_scalar_recovery": 309009.1888201803,
              "relative_error": 2.3922825609927593e-14
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -4.934987668508381e-7,
            "Fisher_Hessian": -3.0500526221149065e-7,
            "density_gradient_cross": 1.952229843137416e-7,
            "density_log_gradient": 2.999068408415157e-7,
            "density_square": -2.695527229355566e-7
          },
          "gram_H_G_V": [
            [
              0.00009998263775924597,
              -0.00023733212460113373,
              -9.375843046481195e-7
            ],
            [
              -0.00023733212460113373,
              0.15238210226316776,
              -0.0051131644350215
            ],
            [
              -9.375843046481195e-7,
              -0.0051131644350215,
              56.269520643441666
            ]
          ],
          "Gram_eigenvalues": [
            0.0000996127544441812,
            0.1523820062558149,
            56.269521109332324
          ],
          "record": {
            "product": 1.0057853869326239,
            "product_log_rate": 0.07494443388865514,
            "scalar_signed_per_s": 96936.5071340415,
            "alpha_harmonic_response_per_s": 96936.5071340415,
            "clock_rate": 0.00040236253514272394,
            "Mprod_sampled": 1.0057853869326245,
            "L_sampled": 0.005667287739934513,
            "harmonic_weight": 0.9943646494133556,
            "harmonic_signed_physical_rate": 38.78381969248265
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.15,
            "N": 48,
            "L": 96,
            "field_sha": "adea41e671b9bdffdebaf5a665c4d70f721b3c07a3a0216fbf48ca5d76390f3a",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9999398778217913,
            "Z": 1.005845860576704,
            "A": 1.0180727570401555,
            "p": 0.03787582937892813,
            "c": 1.0059063378568098,
            "chi": 187.2609645355556,
            "Y": 21.46066992095169,
            "xi": 0.9946598587565743,
            "Kc": 1.0062128023792951,
            "De": 1.3987508996707214,
            "cutoffs": {
              "K": 1.0011664477386966,
              "D": 1.0000360750420603,
              "B": 1.001488378489112,
              "M_sampled": 1.0058458605767044,
              "Mprime_diagnostic": 0.07578726329059271,
              "K_log_prime": 0.015069359284759587,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.00002499564951074676,
              "Eprime": -2.0371553608673328e-8,
              "full_C": -3.750337218596446e-10,
              "full_D": 0.00009998263775924597,
              "full_JAA": -1.9162581994485567e-11,
              "C_minus_4pE": -0.0000037872988580599907,
              "normalized_physical_derivative": -0.000003752878940830828,
              "Eh": 0.00002499564951074676,
              "Ehprime": -2.0371553608673328e-8,
              "Dh": 0.00009998263775924597,
              "Hnorm2": 0.00009998263775924597,
              "edge": 0,
              "C_h": -3.750337218596446e-10,
              "C_low_donor": 0,
              "C_high_donor": -3.750337218596446e-10,
              "JAA": -1.9162581994485567e-11,
              "Pex": 1.773129780451402e-177,
              "Mmotion": -7.4449247463956145e-174
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -1.2491520790672512e-10,
              "derivative_Reynolds": -2.501185139530989e-10,
              "identity_error": 1.7944649413572244e-22
            },
            "first_gradient_high": {
              "mixed_low_pressure": -4.684170167429606e-178,
              "strain": -1.2491520790672512e-10,
              "derivative_Reynolds": -2.501185139530989e-10,
              "identity_error": 1.7944649413572244e-22
            },
            "alternative_Reynolds_legs": {
              "LL": 5.876567385191774e-265,
              "LH": -2.2176811711335795e-119,
              "HH": -3.750337218597001e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.15238210226316776,
              "QV_norm2": 56.269520643441666,
              "signed_cross": -0.010226328870043,
              "QW_norm2": 56.41167641683479,
              "pressure_G": -0.00023733212460113373,
              "pressure_transport": -9.375843046481195e-7,
              "actual_signed_Nh": -0.00028826102778540483,
              "negative_square": -28.206126469445174,
              "positive_square": 28.205838208417394,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 308.8058094028138,
              "eh_s": -116588.85374043413,
              "pressure_R_after_damp": -118865.56273588153,
              "scalar_reaction": 96936.50713404146,
              "normalization_reaction": 115344.09256986588,
              "activation_return": 32483.717094427073,
              "Sp": 377.80038841873903,
              "Sp_s": 1496268.6311533535,
              "Ib_s": 2983143.4094402916,
              "PS_net_s": 4479412.040593645,
              "PS_net_physical": 1802.347584602101,
              "original_shifted_F_physical": 1555.5648107927757,
              "signed_terms": {
                "spatial_Q_recovered": 3343504.2291490305,
                "spatial_YQK_recovered": 1319226.1642201107,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 5.415251300447928e-167,
                "moving_output": -2.2737274428041114e-163,
                "negative_completed_square": -344573228.03608084,
                "positive_completed_square": 344569706.56591487,
                "negative_edge": 0,
                "normalization_reaction": -115344.09256986588,
                "scalar_reaction": -96936.50713404146,
                "activation": 32483.717094427073
              },
              "Qsp_recovered": 3361454.872954007,
              "QKsp_recovered": 309009.1888201803
            },
            "identity_errors": {
              "E_p": 2.716461131624143e-21,
              "E_h": 2.716461131624143e-21,
              "donor": 0,
              "Reynolds_legs": 5.552449861762198e-23,
              "transport_merge": 9.918755812347857e-19,
              "projection_pair": 7.318364664277155e-19,
              "one_square": 5.2814198327200135e-15,
              "PS_total_ledger": 1.0811413069646128e-14
            }
          }
        },
        {
          "t": 0.3,
          "field_sha": "f72ce8c8e556660628d940fc941bfe199f0c57ac0c4e69160388574ee0e568b2",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5632035589236652,
                "physical_directional": 0.003876780327891708,
                "mixed_div_FJ": -6.786011966138616e-11,
                "mixed_gradient_q": 0.00023334461285770696,
                "weighted_strain": 0.00018160414472598614,
                "Fisher_strain": 0.000013831324084575755,
                "Fisher_viscous_total": -6.348429876801978e-7
              },
              "direct": 3157682.171272457,
              "independent_scalar_recovery": 3157682.1712724594,
              "relative_error": 7.37346670833706e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.05025323600321897,
                "physical_directional": 0.003876780327891708,
                "mixed_div_FJ": -6.786011966141129e-11,
                "mixed_gradient_q": 0.00036468998739828837,
                "weighted_strain": 0.00018160414472598614,
                "Fisher_strain": 0.000013831324084575755,
                "Fisher_viscous_total": -6.348429876801978e-7
              },
              "direct": 304298.6766890138,
              "independent_scalar_recovery": 304298.67668901494,
              "relative_error": 3.825692674500459e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -5.440216410408932e-7,
            "Fisher_Hessian": -3.111350808447362e-7,
            "density_gradient_cross": 1.9089360078853232e-7,
            "density_log_gradient": 3.035009875140717e-7,
            "density_square": -2.7408085409717236e-7
          },
          "gram_H_G_V": [
            [
              0.00009997042254414733,
              -0.0003765981058613671,
              -0.0000017743287017968229
            ],
            [
              -0.0003765981058613671,
              0.45119176109244874,
              -0.014801070306436724
            ],
            [
              -0.0000017743287017968229,
              -0.014801070306436724,
              56.259516362442554
            ]
          ],
          "Gram_eigenvalues": [
            0.00009965601284183927,
            0.451188150072188,
            56.259520287872505
          ],
          "record": {
            "product": 1.0227123012618742,
            "product_log_rate": 0.146967536132323,
            "scalar_signed_per_s": 453431.3608792725,
            "alpha_harmonic_response_per_s": 453431.3608792725,
            "clock_rate": 0.00040918387680177797,
            "Mprod_sampled": 1.0227123012618744,
            "L_sampled": 0.022356788868828203,
            "harmonic_weight": 0.978132106998023,
            "harmonic_signed_physical_rate": 181.47950317165814
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.3,
            "N": 48,
            "L": 96,
            "field_sha": "f72ce8c8e556660628d940fc941bfe199f0c57ac0c4e69160388574ee0e568b2",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998790735825434,
            "Z": 1.0228359891536882,
            "A": 1.0706721174214953,
            "p": 0.0738977136309062,
            "c": 1.0229596920044448,
            "chi": 360.17235371304446,
            "Y": 39.0083007396894,
            "xi": 0.9972235514755896,
            "Kc": 1.0232740741407262,
            "De": 1.4253147507348394,
            "cutoffs": {
              "K": 1.0045260418683,
              "D": 1.0000725628703448,
              "B": 1.0057215605017489,
              "M_sampled": 1.0228359891536885,
              "Mprime_diagnostic": 0.1507422131887593,
              "K_log_prime": 0.02947534400182496,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024992568227349018,
              "Eprime": -2.0703786686838916e-8,
              "full_C": -7.097314807185535e-10,
              "full_D": 0.00009997042254414733,
              "full_JAA": -7.325672889259036e-11,
              "C_minus_4pE": -0.000007388284330542811,
              "normalized_physical_derivative": -0.000007070089345809857,
              "Eh": 0.000024992568227349018,
              "Ehprime": -2.0703786686838916e-8,
              "Dh": 0.00009997042254414733,
              "Hnorm2": 0.00009997042254414733,
              "edge": 0,
              "C_h": -7.097314807185535e-10,
              "C_low_donor": 0,
              "C_high_donor": -7.097314807185535e-10,
              "JAA": -7.325672889259036e-11,
              "Pex": 4.641166541774252e-73,
              "Mmotion": -3.552130745398343e-70
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -2.363021215817087e-10,
              "derivative_Reynolds": -4.734293591367712e-10,
              "identity_error": 7.351567694065033e-23
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.7291784482342583e-73,
              "strain": -2.363021215817087e-10,
              "derivative_Reynolds": -4.734293591367712e-10,
              "identity_error": 7.351567694065033e-23
            },
            "alternative_Reynolds_legs": {
              "LL": -1.1372665991496081e-102,
              "LH": -3.888846585458026e-38,
              "HH": -7.097314807186319e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.45119176109244874,
              "QV_norm2": 56.259516362442554,
              "signed_cross": -0.02960214061287345,
              "QW_norm2": 56.68110598292213,
              "pressure_G": -0.0003765981058613671,
              "pressure_transport": -0.0000017743287017968229,
              "actual_signed_Nh": -0.0004283576458352376,
              "negative_square": -28.340981349106897,
              "positive_square": 28.340552991461067,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 298.5770187845892,
              "eh_s": -215981.425058533,
              "pressure_R_after_damp": -219767.6535172168,
              "scalar_reaction": 453431.3608792725,
              "normalization_reaction": 214778.96923803096,
              "activation_return": 10104.722135920867,
              "Sp": 491.90379820387494,
              "Sp_s": 2202879.8551985025,
              "Ib_s": 2650384.3552221684,
              "PS_net_s": 4853264.210420671,
              "PS_net_physical": 1985.8774647632501,
              "original_shifted_F_physical": 1619.7916440016152,
              "signed_terms": {
                "spatial_Q_recovered": 3148915.029267473,
                "spatial_YQK_recovered": 2367443.4734137664,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 1.3512840723834115e-62,
                "moving_output": -1.0342093213154227e-59,
                "negative_completed_square": -330061128.796496,
                "positive_completed_square": 330056140.1122169,
                "negative_edge": 0,
                "normalization_reaction": -214778.96923803096,
                "scalar_reaction": -453431.3608792725,
                "activation": 10104.722135920867
              },
              "Qsp_recovered": 3157682.1712724594,
              "QKsp_recovered": 304298.67668901494
            },
            "identity_errors": {
              "E_p": 1.7546155153474823e-20,
              "E_h": 1.7546155153474823e-20,
              "donor": 0,
              "Reynolds_legs": 7.84787606159685e-23,
              "transport_merge": 4.393983413881683e-19,
              "projection_pair": 8.131516293641283e-19,
              "one_square": 4.636048489548017e-15,
              "PS_total_ledger": 2.0916677154134576e-14
            }
          }
        },
        {
          "t": 0.45,
          "field_sha": "09d472cb42b4e01749cd5048f92e28b6f020b3d404099c204e1c4326e28a042d",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.5339677674984524,
                "physical_directional": 0.007783030453833489,
                "mixed_div_FJ": 9.359359313662927e-11,
                "mixed_gradient_q": 0.0003542248165595489,
                "weighted_strain": 0.0002855262633088473,
                "Fisher_strain": 0.000022577885279910255,
                "Fisher_viscous_total": -7.499813576707193e-7
              },
              "direct": 2849891.382562833,
              "independent_scalar_recovery": 2849891.3825628352,
              "relative_error": 8.169807631211927e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.04695532969515871,
                "physical_directional": 0.007783030453833489,
                "mixed_div_FJ": 9.359359313687377e-11,
                "mixed_gradient_q": 0.0005538119514627675,
                "weighted_strain": 0.0002855262633088473,
                "Fisher_strain": 0.000022577885279910255,
                "Fisher_viscous_total": -7.499813576707193e-7
              },
              "direct": 292125.7289874094,
              "independent_scalar_recovery": 292125.7289874105,
              "relative_error": 3.785854676989245e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -6.38844814313747e-7,
            "Fisher_Hessian": -3.24231600937831e-7,
            "density_gradient_cross": 1.8510322558869143e-7,
            "density_log_gradient": 3.110262110317067e-7,
            "density_square": -2.830343790395394e-7
          },
          "gram_H_G_V": [
            [
              0.00009995809040389502,
              -0.0005000419737509891,
              -0.0000024475905334499947
            ],
            [
              -0.0005000419737509891,
              0.9236303284340953,
              -0.02548459366826828
            ],
            [
              -0.0000024475905334499947,
              -0.02548459366826828,
              56.24955925365256
            ]
          ],
          "Gram_eigenvalues": [
            0.0000996873399838477,
            0.9236188603055835,
            56.249570992531496
          ],
          "record": {
            "product": 1.05087434491573,
            "product_log_rate": 0.2142778040265254,
            "scalar_signed_per_s": 1093675.2493430264,
            "alpha_harmonic_response_per_s": 1093675.2493430264,
            "clock_rate": 0.0004205037016541896,
            "Mprod_sampled": 1.05087434491573,
            "L_sampled": 0.04952109899290862,
            "harmonic_weight": 0.9528155279198982,
            "harmonic_signed_physical_rate": 438.19461199742756
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.45,
            "N": 48,
            "L": 96,
            "field_sha": "09d472cb42b4e01749cd5048f92e28b6f020b3d404099c204e1c4326e28a042d",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9998169126894948,
            "Z": 1.0510667819059907,
            "A": 1.161840294712897,
            "p": 0.1075702321656238,
            "c": 1.051259254135474,
            "chi": 510.5741207118825,
            "Y": 54.84185704017775,
            "xi": 0.9980414205118627,
            "Kc": 1.051492772426553,
            "De": 1.4693295748968562,
            "cutoffs": {
              "K": 1.0100109033946765,
              "D": 1.000109868478919,
              "B": 1.0126219526736548,
              "M_sampled": 1.0510667819059907,
              "Mprime_diagnostic": 0.22566225938451967,
              "K_log_prime": 0.042939661545635895,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.00002498944165527627,
              "Eprime": -2.097059199215656e-8,
              "full_C": -9.790362133801055e-10,
              "full_D": 0.00009995809040389502,
              "full_JAA": -1.5575506045239038e-10,
              "C_minus_4pE": -0.000010753459198402895,
              "normalized_physical_derivative": -0.000009739736600882787,
              "Eh": 0.00002498944165527627,
              "Ehprime": -2.097059199215656e-8,
              "Dh": 0.00009995809040389502,
              "Hnorm2": 0.00009995809040389502,
              "edge": 0,
              "C_h": -9.790362133801055e-10,
              "C_low_donor": 0,
              "C_high_donor": -9.790362133801055e-10,
              "JAA": -1.5575506045239038e-10,
              "Pex": 4.502460082918982e-53,
              "Mmotion": -2.740258162316776e-50
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.2622152759159497e-10,
              "derivative_Reynolds": -6.528146857885144e-10,
              "identity_error": 3.9291079096268815e-24
            },
            "first_gradient_high": {
              "mixed_low_pressure": -1.8722488166861507e-53,
              "strain": -3.2622152759159497e-10,
              "derivative_Reynolds": -6.528146857885144e-10,
              "identity_error": 3.9291079096268815e-24
            },
            "alternative_Reynolds_legs": {
              "LL": -1.8774553944631417e-70,
              "LH": -2.0317248432650236e-22,
              "HH": -9.79036213380263e-10
            },
            "joint_geometry": {
              "QG_norm2": 0.9236303284340953,
              "QV_norm2": 56.24955925365256,
              "signed_cross": -0.05096918733653656,
              "QW_norm2": 57.12222039475013,
              "pressure_G": -0.0005000419737509891,
              "pressure_transport": -0.0000024475905334499947,
              "actual_signed_Nh": -0.0005524686094863866,
              "negative_square": -28.561662665984542,
              "positive_square": 28.561110197375065,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 282.7004000363833,
              "eh_s": -289525.88772014185,
              "pressure_R_after_damp": -294329.33418134705,
              "scalar_reaction": 1093675.2493430264,
              "normalization_reaction": 288395.7622557065,
              "activation_return": 5330.325311278214,
              "Sp": 640.59955088625,
              "Sp_s": 2498356.7167178364,
              "Ib_s": 2161146.592480473,
              "PS_net_s": 4659503.30919831,
              "PS_net_physical": 1959.3383893878352,
              "original_shifted_F_physical": 1538.5549887547947,
              "signed_terms": {
                "spatial_Q_recovered": 2844309.6437575286,
                "spatial_YQK_recovered": 3197867.9236538787,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 1.208922565264036e-42,
                "moving_output": -7.357666400289375e-40,
                "negative_completed_square": -306755310.3190001,
                "positive_completed_square": 306749376.74707454,
                "negative_edge": 0,
                "normalization_reaction": -288395.7622557065,
                "scalar_reaction": -1093675.2493430264,
                "activation": 5330.325311278214
              },
              "Qsp_recovered": 2849891.3825628352,
              "QKsp_recovered": 292125.7289874105
            },
            "identity_errors": {
              "E_p": 2.163242737948678e-20,
              "E_h": 2.163242737948678e-20,
              "donor": 0,
              "Reynolds_legs": 3.6065074707312007e-22,
              "transport_merge": 2.6893296075324036e-19,
              "projection_pair": 0,
              "one_square": 9.056449166988667e-15,
              "PS_total_ledger": 1.3391687559499172e-14
            }
          }
        },
        {
          "t": 0.6,
          "field_sha": "2ba0da101da2e1ed4fc40132bf6ae59dcb794ff9603ca158ef403728d042acb1",
          "Q": {
            "Qsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.496548559906019,
                "physical_directional": 0.011936784573988142,
                "mixed_div_FJ": 4.684288555650101e-10,
                "mixed_gradient_q": 0.00048072324528023814,
                "weighted_strain": 0.000404325340796451,
                "Fisher_strain": 0.000033572583423298506,
                "Fisher_viscous_total": -9.361663650724486e-7
              },
              "direct": 2476560.4490062874,
              "independent_scalar_recovery": 2476560.4490062855,
              "relative_error": 7.521097052076148e-16
            },
            "QKsp": {
              "raw_terms": {
                "centered_stretching_variance": 0.042526014771206794,
                "physical_directional": 0.011936784573988142,
                "mixed_div_FJ": 4.684288555650337e-10,
                "mixed_gradient_q": 0.0007519586593783383,
                "weighted_strain": 0.000404325340796451,
                "Fisher_strain": 0.000033572583423298506,
                "Fisher_viscous_total": -9.361663650724486e-7
              },
              "direct": 270561.502659311,
              "independent_scalar_recovery": 270561.5026593094,
              "relative_error": 5.8086861183742595e-15
            }
          },
          "V_components": {
            "weighted_vorticity_Hessian": -7.936787940910624e-7,
            "Fisher_Hessian": -3.4912849513285844e-7,
            "density_gradient_cross": 1.804055645791356e-7,
            "density_log_gradient": 3.2500416805023995e-7,
            "density_square": -2.987688084779034e-7
          },
          "gram_H_G_V": [
            [
              0.00009994567942998817,
              -0.0006012522214740339,
              -0.0000028935702499345947
            ],
            [
              -0.0006012522214740339,
              1.5633786320899694,
              -0.03275247161184799
            ],
            [
              -0.0000028935702499345947,
              -0.03275247161184799,
              56.239595884914195
            ]
          ],
          "Gram_eigenvalues": [
            0.00009971442773215253,
            1.5633592437689925,
            56.23961550448686
          ],
          "record": {
            "product": 1.090263062109909,
            "product_log_rate": 0.275156945809298,
            "scalar_signed_per_s": 1919224.7599939695,
            "alpha_harmonic_response_per_s": 1919224.7599939695,
            "clock_rate": 0.0004363209843152711,
            "Mprod_sampled": 1.0902630621099092,
            "L_sampled": 0.08631758039822747,
            "harmonic_weight": 0.920541118034208,
            "harmonic_signed_physical_rate": 770.859324669892
          },
          "scope": "Direct same full-field spatial contractions, no derivative residual used in direct terms; Gram of projected modes; sampled record only. No universal continuum inference.",
          "base": {
            "t": 0.6,
            "N": 48,
            "L": 96,
            "field_sha": "2ba0da101da2e1ed4fc40132bf6ae59dcb794ff9603ca158ef403728d042acb1",
            "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
            "U": 0.9997527208651762,
            "Z": 1.0905327280994104,
            "A": 1.2972872382332368,
            "p": 0.1380345514720384,
            "c": 1.0908024607881777,
            "chi": 631.6296412516313,
            "Y": 68.12273510407526,
            "xi": 0.9984167937432157,
            "Kc": 1.0905644412455948,
            "De": 1.5303721416869482,
            "cutoffs": {
              "K": 1.0174843563728633,
              "D": 1.0001483968377316,
              "B": 1.0220293753905683,
              "M_sampled": 1.0905327280994106,
              "Mprime_diagnostic": 0.3005434770822678,
              "K_log_prime": 0.05511865335872268,
              "actual_sampled_growing_record": true
            },
            "pressure_stock": {
              "Ep": 0.000024986281611296112,
              "Eprime": -2.1146461654970345e-8,
              "full_C": -1.1574280999735919e-9,
              "full_D": 0.00009994567942998817,
              "full_JAA": -2.5582748174459673e-10,
              "C_minus_4pE": -0.000013797038128777174,
              "normalized_physical_derivative": -0.00001160445827094654,
              "Eh": 0.000024986281611296112,
              "Ehprime": -2.1146461654970345e-8,
              "Dh": 0.00009994567942998817,
              "Hnorm2": 0.00009994567942998817,
              "edge": 0,
              "C_h": -1.1574280999735919e-9,
              "C_low_donor": 0,
              "C_high_donor": -1.1574280999735919e-9,
              "JAA": -2.5582748174459673e-10,
              "Pex": 7.92285069239205e-46,
              "Mmotion": -2.9415792501438306e-43
            },
            "first_gradient_full": {
              "mixed_low_pressure": 0,
              "strain": -3.8738010974162557e-10,
              "derivative_Reynolds": -7.700479902320339e-10,
              "identity_error": 6.762201507621001e-23
            },
            "first_gradient_high": {
              "mixed_low_pressure": -4.4383574407162986e-46,
              "strain": -3.8738010974162557e-10,
              "derivative_Reynolds": -7.700479902320339e-10,
              "identity_error": 6.762201507621001e-23
            },
            "alternative_Reynolds_legs": {
              "LL": -2.907774571370796e-58,
              "LH": -8.234146856909862e-17,
              "HH": -1.1574280176320808e-9
            },
            "joint_geometry": {
              "QG_norm2": 1.5633786320899694,
              "QV_norm2": 56.239595884914195,
              "signed_cross": -0.06550494322369597,
              "QW_norm2": 57.73746957378047,
              "pressure_G": -0.0006012522214740339,
              "pressure_transport": -0.0000028935702499345947,
              "actual_signed_Nh": -0.0006541186314389626,
              "negative_square": -28.869388905521678,
              "positive_square": 28.868734786890236,
              "negative_edge": 0
            },
            "normalization": {
              "eh": 262.55895226159186,
              "eh_s": -332451.8728212696,
              "pressure_R_after_damp": -337708.4617644457,
              "scalar_reaction": 1919224.7599939697,
              "normalization_reaction": 331417.0590115493,
              "activation_return": 3212.3572125490805,
              "Sp": 797.0790140505275,
              "Sp_s": 2295959.779221574,
              "Ib_s": 1603400.6759855305,
              "PS_net_s": 3899360.4552071043,
              "PS_net_physical": 1701.3727920160072,
              "original_shifted_F_physical": 1315.205239812742,
              "signed_terms": {
                "spatial_Q_recovered": 2472639.543008114,
                "spatial_YQK_recovered": 3680441.776744858,
                "low_pressure": 0,
                "low_donor": 0,
                "exchange": 1.9050766275854727e-35,
                "moving_output": -7.073128215101432e-33,
                "negative_completed_square": -277669743.84306973,
                "positive_completed_square": 277663452.4403168,
                "negative_edge": 0,
                "normalization_reaction": -331417.0590115493,
                "scalar_reaction": -1919224.7599939697,
                "activation": 3212.3572125490805
              },
              "Qsp_recovered": 2476560.4490062855,
              "QKsp_recovered": 270561.5026593094
            },
            "identity_errors": {
              "E_p": 8.18247061937455e-21,
              "E_h": 8.18247061937455e-21,
              "donor": 0,
              "Reynolds_legs": 4.239300639334267e-23,
              "transport_merge": 6.14945919706622e-19,
              "projection_pair": 6.505213034913027e-19,
              "one_square": 2.528901567322439e-15,
              "PS_total_ledger": 9.792432886845431e-15
            }
          }
        }
      ]
    }
  ]
}
```
