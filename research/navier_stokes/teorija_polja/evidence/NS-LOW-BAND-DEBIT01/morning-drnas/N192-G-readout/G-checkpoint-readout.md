# N192 exact dynamics readout of the existing checkpoints (23 Dec 2026)

No new time integration. Original N192 half native checkpoint t=1.658964409028586 step4020 from artifact17698789090 SHA256 e1b7feaa3c54b18929023504ea2ecbeef4f3b36dfe40ea4c325136f246725dd0; primary terminal anchor t=2.0 from artifact17692823841 SHA256 bd41141fd74f775b7411712388ad4c48e3a7b6a4faeb6182332c1fdc0e44eceb. Both overall ZIP and payload manifests already verified in 914de2e66a944cbb847943f892119cb23ee8d435. Code uses same fourier.py pinned in e70639022f88791f945bbf866567e0fb2515bb7d; run with its staged directory on PYTHONPATH. JSONL contains complete numeric output. No numerical regularity certificate.

## Reused identities from full NS
Use D=nu<|grad omega|²>, H=P-D, R=P/D, G=P_+^4/(Z²D³), normalized periodic volume.
With S=sym grad u, B=S omega, P=<omega·B>, Q_pressure=-<omega·Hess(p) omega>,
X=sum_j<partial_j omega·S partial_j omega>, Y=sum_j<partial_j omega·(partial_j S) omega>, I=sum_jk<S_jk partial_j omega·partial_k omega>, W=sum_j<tr(S (partial_j S)^2)>, L=<|Delta omega|²>,
the previously derived full balances give
P'= <|B|²> + Q_pressure -2nu X-4nu Y,
D'=2nu(X+Y-I)-2nu²L.
For P>0:
R'=(P'-R D')/D,
(log G)'=4 P'/P-2H/Z-3 D'/D.
All terms evaluated jointly. The cubic integrands are exactly integrated in mathematical quadrature on N=192>3K=189; pressure quartic is on pad254>4K=252, FP not interval arithmetic. Independent projected tangent on original Galerkin mesh; full RHS tangent need not equal projected P'.
Also H/Z²=G(R-1)/R⁴ for P>0, so positive growth is determined by the product, not G alone. This is the existing optimization identity in R variables, not a new closed global lemma. In the actual sampled primary trajectory G peaks at t=.8 (43.00659966), falls to 11.41513860 at t=2; (R-1)/R⁴ changes .0027663033 -> .0175011712, 6.3269x, raising H/Z² .11896930 -> .19977829.

## Full-checkpoint results
|quantity|half native t=1.6589644|primary t=2|
|---|---:|---:|
|P' full|1.7365414293|2.3744742058|
|D' full|.6002321063|.8719799161|
|P' pressure contribution|-6.4175598162|-7.5090710609|
|R' full|-1.5839833886|-1.0284201219|
|(log G)' full|-.8606380358|-.8345248159|
|(log G)' projected|-.8652789794|-.8422161535|
|P' projected minus full|-.0015935366|-.0039812035|
|D' projected minus full|-2.22e-16|1.11e-16|
|X+2Y+4W|-2.84e-14|-5.68e-14|

At t=2 the separately verified B-stock pressure work is +.95301688246, even as the pressure contribution to P' is negative. At the half native checkpoint we independently evaluated the P' term; B-stock pressure positivity has been observed at the neighboring 1.60/1.68 signed anchors, exact native B-stock readout is pending via continuation. These projections are different contractions of one physical pressure Hessian, not an inconsistency and not evidence for a universal sign. The joint G derivatives at each checkpoint are negative while H remains positive. Correct physics-first implication: the geometry/pressure contribution to stretching efficiency can already be damped during ongoing absolute vortex growth.

No new dissipative reserve spent and no universal cumulative estimate follows from two snapshots. The same-path continuation computes more signed anchors to test the mechanism.
