# NS68 — impossibility insight and autonomous research
Base: integration/research-campaign-0413 at c55348e5cbb0c09cd65ceb5b7b2b857097a0ff2c.
This is a research intake branch, not a promoted release.

Local direct module pilot: three affine contradictions independently audited with the existing exact STRUCTURE verifier; each deletion-minimal conflict checked by an exact NEMESIS feasible witness after deleting each core row. Three feasible controls checked. A failed search returns UNKNOWN, never mathematical impossibility. Feasibility is limited to the supplied rational affine premises. Neither a numerical upper bound greater than one nor failure of a sufficient condition proves singularity.

Run the conflict diagnosis using original GENESIS modules:
```sh
PYTHONPATH=runtime/core/physics/genesis_bundle/DRNAS_GENESIS_0_13 python3 research/ns68/insight.py
PYTHONPATH=runtime/core/physics/genesis_bundle/DRNAS_GENESIS_0_13 python3 research/ns68/insight.py input.json
```

Autonomous campaigns for the existing research_campaign dispatcher:
```sh
python3 drnas.py --file research/ns68/campaign_capacity.json --seconds 120
python3 drnas.py --file research/ns68/campaign_ns_j7.json --seconds 600
```
The campaigns adapt their rational sample choices, replay selected verified results and test held-back controls. The NS campaign varies viscosity and starts with two different methods for the original j=7 case at viscosity 1. A certificate at another viscosity is NOT a solution for the original datum. No monotonicity conclusion from finite samples.

Local NS68 screening: six exact residual majorants for j=7, old seven-group baseline retained. No new global regularity certificate. NS64–67 source intake and full dispatcher/NHC/CI regression still required. Campaign tasks are provided but not executed through the full remote runtime yet. Do not write research-only results into proof memory.
