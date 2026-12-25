# Native original full-h matched viscous square and low-amplitude gate

Actual endpoint velocities/gradients from six accepted native fields, same hashes as the convex audit. Original h=|u|u (not capped). K=.25I+3nnᵀ, P=(DhU+DhV)/2, C=DhU−DhV, S=sym(KP), B_i=GU_i−GV_i, m_i=(GU_i+GV_i)/2, l_i=K C m_i, z_i=B_i+.5 S^-1 l_i. Q_i=2 z_iᵀ S z_i, Gamma_i=δ(D²h[∂u,∂u])·Kd, L_i=.5 l_iᵀ S^-1 l_i. Hess_i=Q_i+Gamma_i−L_i, verified against direct 2δ(Dh ∂u)·Kδ∂u+Gamma_i. All six S leading principal minors positive. For r=|u|>0, Dh=rI+uuᵀ/r; D²h[a,a]=2(u·a/r)a+u(|a|²−(u·a/r)²)/r. Fixed displacement, no moving boundary or weighted spatial integration. No integration run.

|t|N|Gamma|L|Gamma−L|Q|signed −ν total|
|---|---|---|---|---|---|---|
|0.5615000000000001|192|162.64336404642557|6.696813901408601|155.94655014501697|795.8662738619639|-0.9518128240069808|
|0.586|192|159.87005412373676|6.593650348045597|153.27640377569114|781.2273268748103|-0.9345037306505013|
|0.5915|192|159.1450638694119|6.565624295340235|152.57943957407167|777.5032485232729|-0.9300826880973442|
|0.6000000000000001|192|157.95641456389845|6.519099754442282|151.43731480945618|771.4532136150851|-0.9228905284245416|
|0.7262500000000022|192|18.909594266044582|3.5313974331933147|15.378196832851268|48.060009561543055|-0.0013569669816982744|
|0.7534999999999992|256|17.765728221468855|3.6156479165755515|14.1500803048933|48.17197574883801|-0.0013330921081012048|

## Illustrative outer low-amplitude gate only
Freeze cν=1,R0=2π,δ=.5, set M=Z conditional (sample-record, not true continuous record). Z,A2 are actual matched full global diagnostics, A2=D/ν where trace-only. a=A2/M², Rν=min(R0,(Z+a)/(ZA2)^.75); r=pair distance; Wcrit=(r/Rν)^δ min(r²A2,Z)√(ZA2)/(Z+a); T=(Rν/r)^δ(1+a/Z). Display speed sum |U|+|V| as explicit W diagnostic and maximum admissible w=|d|²/T for surviving |d|²>wT. No unique original w/profile/cutoff frozen, do not claim matched master R_rem.

|t|r/Rν|speed sum / Wcrit|d²/T|
|---|---|---|---|
|0.5615000000000001|9.124405935584715|0.06586558732909355|4.023621933245208|
|0.586|9.465833841238316|0.06239551253790365|4.011926059412794|
|0.5915|9.545918584256569|0.0616173119758356|4.007851539047338|
|0.6000000000000001|9.672170941333038|0.06041690514057679|4.000511990911443|
|0.7262500000000022|30.36185732925933|0.034070386843374885|79.21173203322536|
|0.7534999999999992|33.90648599492636|0.02994387841643128|83.27715501002645|
All sampled pairs are outer and low-amplitude by this explicit choice. Mixed residual happens to dissipate; no uniform bound or spatial mask integration. ¾D₃ untouched. Identity max defect 3.410605131648481e-13 floating calculation. 
