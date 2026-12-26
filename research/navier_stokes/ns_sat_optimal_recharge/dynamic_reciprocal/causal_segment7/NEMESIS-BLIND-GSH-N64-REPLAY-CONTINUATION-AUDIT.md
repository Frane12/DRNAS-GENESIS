# Blind GSH N64 true early temporal replay and actual continuation audit
Run 51932506077, all 12 SUCCESS. Same immutable forecast hash 0762e9a... and previous native SHA verified. No fit. All four N64 primary replay dt=.001 maintained until explicit late CFL event, half replay .0005 maintained throughout. Independent time control through all early event brackets .14–.15 and .24–.25. For the late seed01 abstained pressure crossing .43–.44, both replays were already .0005 since .399; agreement is not an independent time-step check within that late bracket.
| field | primary CFL time | replay accepted | actual continuation accepted | shared replay/half scaled max |
|---|---:|---:|---:|---:|
| blind-GSH-04 | 0.4360000000000002 0.0005 | 0.5494999999999992 | 0.5494999999999991 | 3.211875210240578e-12 |
| blind-GSH-01 | 0.3990000000000002 0.0005 | 0.5079999999999993 | 0.5119999999999999 | 5.858424856342026e-12 |
| blind-GSH-03 | 0.37200000000000016 0.0005 | 0.45200000000000023 | 0.4580000000000001 | 1.5903112160486899e-12 |
| blind-GSH-02 | 0.3950000000000002 0.0005 | 0.5310000000000001 | 0.5324999999999999 | 5.835776306639673e-12 |
All accepted stops spectral prethreshold, none reaches .6. Native N48→N64 continuations preserve earlier own exact field/pair/loss/event history, native handoff reconstruction parity max <=3.82e−13. Compare to independent N64 replay as different spatial histories only, maximum scaled late viscous difference .004899, not pure temporal error.
Unchanged outcomes among six forecast targets:
- 02 pressure hit [.14,.15] N64 root .1441059004291 vs half .1441059004290;
- 02 self timing miss [.24,.25] .2408821805053 vs half .2408821805056;
- 02 viscosity elapsed-window miss, no sampled crossing by .5325 on continued history;
- 03 self unresolved, no crossing by .458 (<.6 upper window);
- 04 pressure elapsed-window miss, no sampled crossing by .5495;
- 04 self hit [.14,.15] root .1467028146530 both independent early replays.
New event on original abstention 01 pressure: bracket [.43,.44], interpolation .435873072512 in N64 replay and half (late shared timestep), .435918377146 in actual native continuation. Abstention event is not a forecast hit.
All six forecasts: 2 hits, 3 misses (1 wrong observed time +2 elapsed predicted windows no sampled crossing), 1 unresolved. 6 abstentions (1 observed crossing and5 no event on sampled accepted prefixes). No certified absence between samples or beyond stops, no regularity statement from panel. Energy error ≤3.40e−13 in N64 new trajectory portions, direct gradient identity ≤1.51e−14, maximum material gradient reconstruction discrepancy ~.02914 on late seed01 (finite Galerkin tail effect). Full logs include actual CFL change times and sampled dt min/max; shortened fractional event/obs steps not individually logged, no false per-RK-step claim. 
3/4 D3 untouched.
