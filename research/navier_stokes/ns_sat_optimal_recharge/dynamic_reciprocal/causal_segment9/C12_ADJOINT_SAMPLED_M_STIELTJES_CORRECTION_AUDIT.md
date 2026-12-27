# Actual sampled M² stage-record Stieltjes correction, four matched fields

Run52190297370 all4 artifact-only success, code4417550e...; no physical replay. Original nonconvergent boolean-stage M′ residual .001859 preserved. Actual monotone sampled record increments correct the discrete drift: primary .0009683311455 vs original .0006455138541; quarter .0009681603498 vs true Z² .0009681486021. Relative energy residual stage-Stieltjes primary9.42236e−7, half2.45717e−7, quarter6.23255e−8 (decays roughly second order); N64 agrees primary9.42236e−7. Step-only alternative coarser residuals retained. All actual stage Z′ positive .36291→.37538 but this is not a continuum record proof. True Z² actual energy residual quarter1.3256e−10 unchanged. **Dlambda_corrected remains NULL**, because stage modal forcing not stored; do not infer corrected force-completion bound from scalar logs. Signed donor/dual unchanged, no extra physical dissipation or general cumulative upper bound. This repairs bookkeeping of a sampled discrete path, not a proof of true M′.

```json
{
  "artifacts": [
    {
      "id": 18007708709,
      "name": "C12-adjoint-sampled-record-stieltjes-N48-primary",
      "digest": "sha256:2f6fa526e84211dcc22a57c63e05bae46f435c73c39e15af38c5a9e091bb3c0a"
    },
    {
      "id": 18007534240,
      "name": "C12-adjoint-sampled-record-stieltjes-N64-spatial",
      "digest": "sha256:efe49588e98c73e55c9f90c678f91b43f703278baefbf90b86af6d6315e3228e"
    },
    {
      "id": 18007118497,
      "name": "C12-adjoint-sampled-record-stieltjes-N48-half",
      "digest": "sha256:6910da8f89ce564fa0b52f9379eadfb0f7cb17352ac863b96a4748193440349f"
    },
    {
      "id": 18006934539,
      "name": "C12-adjoint-sampled-record-stieltjes-N48-quarter",
      "digest": "sha256:2c46d647119f78670a7b3d9fec21c666c8aaa8adefeb380a6cb684fd7ffd2183"
    }
  ],
  "lanes": [
    {
      "lane": "audit (N64-spatial, 18008310647, 9dde9f2c14c5c525b4d376aab0e814e5488dc5f304daa82dbde200e2ff77e796)",
      "scope": "Artifact-only actual discrete Stieltjes sampled M² increments, not continuous record derivative; original flawed stage-boolean Mprime retained; Dlambda correction unavailable without stored modal f. Z² actual signed derivative unchanged.",
      "N": 64,
      "dt": 0.001,
      "sampled_M_drift_original": 0.0006455138541288472,
      "sampled_M_drift_stieltjes": 0.0009683311454776999,
      "sampled_M_drift_step": 0.0009688175877178195,
      "sampled_M_energy_relative_original": 0.0018586156982152893,
      "sampled_M_energy_relative_stieltjes": 9.422364441976356e-7,
      "sampled_M_energy_relative_step": 0.000003744327016002901,
      "Z_energy_relative": 3.2437417714368634e-8,
      "min_actual_stage_Zprime": 0.3629109401965338,
      "max_actual_stage_Zprime": 0.37538040944480633,
      "Dlambda_corrected": null,
      "source_direct": -1.0690732902567596e-7,
      "boundary": -1.044394046074324e-7,
      "actual_qPhi": -2.46792441822712e-9,
      "adjoint_dual_relative": 1.5375684045670912e-13,
      "sampled_M_drift_minus_Z": 1.836870655852604e-7
    },
    {
      "lane": "audit (N48-primary, 18004379925, 98ab2dd00cbbd63760d722ddfc08c46e60c4e702cd679d509cafdc616cc04c21)",
      "scope": "Artifact-only actual discrete Stieltjes sampled M² increments, not continuous record derivative; original flawed stage-boolean Mprime retained; Dlambda correction unavailable without stored modal f. Z² actual signed derivative unchanged.",
      "N": 48,
      "dt": 0.001,
      "sampled_M_drift_original": 0.0006455138541275942,
      "sampled_M_drift_stieltjes": 0.0009683311454758209,
      "sampled_M_drift_step": 0.0009688175877159487,
      "sampled_M_energy_relative_original": 0.0018586156982153793,
      "sampled_M_energy_relative_stieltjes": 9.42236443559689e-7,
      "sampled_M_energy_relative_step": 0.0000037443270153696733,
      "Z_energy_relative": 3.243741851383991e-8,
      "min_actual_stage_Zprime": 0.3629109401965335,
      "max_actual_stage_Zprime": 0.3753804094448061,
      "Dlambda_corrected": null,
      "source_direct": -1.0690732902554123e-7,
      "boundary": -1.0443940460730433e-7,
      "actual_qPhi": -2.4679244182245686e-9,
      "adjoint_dual_relative": 1.1537952923175e-13,
      "sampled_M_drift_minus_Z": 1.8368706559371718e-7
    },
    {
      "lane": "audit (N48-quarter, 18004904559, a1b137a41e95667befcf2da219bc0e2f00120ebe12c377e041f5901bfd4b9fda)",
      "scope": "Artifact-only actual discrete Stieltjes sampled M² increments, not continuous record derivative; original flawed stage-boolean Mprime retained; Dlambda correction unavailable without stored modal f. Z² actual signed derivative unchanged.",
      "N": 48,
      "dt": 0.00025,
      "sampled_M_drift_original": 0.0006454375465705719,
      "sampled_M_drift_stieltjes": 0.0009681603498034193,
      "sampled_M_drift_step": 0.0009681925369467038,
      "sampled_M_energy_relative_original": 0.0018589498435059913,
      "sampled_M_energy_relative_stieltjes": 6.232552386906901e-8,
      "sampled_M_energy_relative_step": 2.4773625995297083e-7,
      "Z_energy_relative": 1.3255867788177713e-10,
      "min_actual_stage_Zprime": 0.36291094019653497,
      "max_actual_stage_Zprime": 0.37538040947555407,
      "Dlambda_corrected": null,
      "source_direct": -1.0690737718662315e-7,
      "boundary": -1.0443945174580419e-7,
      "actual_qPhi": -2.467925440820879e-9,
      "adjoint_dual_relative": 1.7950669744455327e-14,
      "sampled_M_drift_minus_Z": 1.1747678536552786e-8
    },
    {
      "lane": "audit (N48-half, 18005535826, 63dcec05c881c6c2870396e078945215bb6130655f3bd39f77a6feed82055ea7)",
      "scope": "Artifact-only actual discrete Stieltjes sampled M² increments, not continuous record derivative; original flawed stage-boolean Mprime retained; Dlambda correction unavailable without stored modal f. Z² actual signed derivative unchanged.",
      "N": 48,
      "dt": 0.0005,
      "sampled_M_drift_original": 0.0006454528531641133,
      "sampled_M_drift_stieltjes": 0.0009681950568590721,
      "sampled_M_drift_step": 0.000968321414091412,
      "sampled_M_energy_relative_original": 0.0018588785010566601,
      "sampled_M_energy_relative_stieltjes": 2.457169740229514e-7,
      "sampled_M_energy_relative_step": 9.735842986604338e-7,
      "Z_energy_relative": 2.0897475973523973e-9,
      "min_actual_stage_Zprime": 0.36291094019653825,
      "max_actual_stage_Zprime": 0.375380409472142,
      "Dlambda_corrected": null,
      "source_direct": -1.0690736779393563e-7,
      "boundary": -1.0443944256177967e-7,
      "actual_qPhi": -2.467925232160458e-9,
      "adjoint_dual_relative": 4.209122930574611e-14,
      "sampled_M_drift_minus_Z": 4.663920233447406e-8
    }
  ]
}
```
