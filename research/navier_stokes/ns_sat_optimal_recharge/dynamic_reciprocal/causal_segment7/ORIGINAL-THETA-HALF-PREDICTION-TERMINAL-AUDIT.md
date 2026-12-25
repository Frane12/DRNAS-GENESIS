# Original axial Θ=1/2 / K′ predictor, terminal audit
Original 51843417373 workflow overall failure only because original half job failed native pair/hash assertion BEFORE integration (zero TRACE). Successful primary and spatial job artifacts, plus repaired audited temporal half 51843681681. All three reached wall_budget, not physical termination or underresolved continuation. Existing dense own-parent continuation 51854136574 is separate and remains active; no new run.

| lane | accepted t / n | dt near terminal | Θ | K′ | H | H′ | S′ | b′ | tail |
|--|--|--:|--:|--:|--:|--:|--:|--:|--:|
| primary | 0.71256250 / N256 | 0.0000625 | 0.5107248176 | -0.02364223457 | 3.168439197 | 1.706633041 | 116.0226412 | 0.9956249267 | 0.000003481738292 |
| independent spatial | 0.69425000 / N256 | 0.0000625 | 0.4854038766 | 0.03175668538 | 3.138483605 | 1.570913976 | 111.2634759 | 1.020220064 | 4.418799587e-7 |
| repaired temporal | 0.69143750 / N224 | 0.0000625 | 0.4815122593 | 0.04013627819 | 3.134090499 | 1.553223711 | 110.5279639 | 1.023742815 | 0.00001478505420 |

Primary reached frozen forecast event: both K′ and Θ−1/2 cross on [.704,.705]. K′ signs+.002444138895→−.000585495955; Θ−1/2 signs−.001115309532→+.000266983623. Frozen point .70427 practical interval [.693,.714] retained: linear interpolation K′ .70480674372184, Θ .70480685455748, difference from point ≈.000537; numerical only. Primary refined N224→N256 at accepted prethreshold .7085625 (old tail4.00472e−5,new2.30644e−6), then accepted through .7125625. H,H′,S′,b′ positive; K′ sign change is not their physical turnover. 
Independent N256 stops before event .69425; repaired N224 temporal stops .6914375, also before event. Primary and independent spatial CFL adapt to dt6.25e−5 at .66825, audited half same dt. Thus no independent dt/2 crossing or spatial confirmation yet. Five common samples .67,.675,.68,.685,.69 max spread Θ2.177e−6,K′4.581e−6,Db3.727e−6,H2.959e−8,H′4.565e−7,S′1.519e−4,rawPressure9.976e−5. No physical inference from failure or wall cap.

Native terminal artifacts: [primary 17875354603](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51843417373/artifacts/17875354603), [spatial 17876147510](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51843417373/artifacts/17876147510), [audited temporal 17876461453](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51843681681/artifacts/17876461453). Full checkpoint and pair hashes in JSON actual logs. Existing other native trajectories remain unchanged. No proof, no ¾D₃ debit.
