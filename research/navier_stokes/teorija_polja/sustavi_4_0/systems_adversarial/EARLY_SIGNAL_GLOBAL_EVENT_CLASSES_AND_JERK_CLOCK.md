# DRNAS — global event classes, early signal and the signed jerk clock
30 December 2026. **Exact mathematical identities/conditional continuation criteria, actual archive observations and a separate invariant-class experiment. GLOBAL REGULARITY OPEN.** Follow-up to 9827fc78. No new reserve, no use of protected 3/4 D3.

## 1. Common denominator of the two different events
Let a smooth unforced incompressible NS history (periodic or R³ with finite energy/appropriate decay) have E=||u||²/2, Z=||∇u||²/2, Y=Z', E'=-2νZ. On Z>0 define H=Y/(2Z²) and the undivided signal F₂=ZY'−2Y². Then H'=F₂/(2Z³). On Y>0, β=ZY'/Y² and H'=(Y²/(2Z³))(β−2).
- Early slowing: F₂ crosses from positive to negative (β=2). At such an event s inside growth with Y_s>0, Y'_s=2Y_s²/Z_s>0.
- Raw growth-rate reversal: Y' crosses from positive to negative (β=0), with Y still positive. This is NOT a maximum of enstrophy.
- Enstrophy reversal: Y crosses negative (β quotient may be undefined). Use undivided F₂ and Y throughout.

**Exact event order:** for any complete positive-Y component (a,b) with Y(a)=Y(b)=0 and Y>0 inside, H is positive inside and zero at entry; there exists a positive H' earlier in that component. A first loss of positive Y' after such a positive H' has Y'=0 while Y>0, hence H'<0. By continuity F₂ has a zero/downward transition in between (allow tangencies, plateaus, multiple returns). In particular a genuine completed growth component must contain the early signal before a subsequent raw acceleration reversal. No claim of unique crossings or a uniform positive time lead. For a component already in progress at the initial time, the earlier F₂ crossing may be in its past. A fresh crossing after every arbitrary initial state is NOT a theorem.

**Energy-limited deadline:** starting from any actual state s with Y_s>0, if Y' stays nonnegative on a smooth interval, Z(s+h)≥Z_s+Y_s h. Then ordinary kinetic energy implies 2νZ_s h+νY_s h²≤E_s. Define
h_max=(E_s/ν)/(Z_s+sqrt(Z_s²+Y_s E_s/ν)).
Before this time either acceleration must become negative or the smooth interval cannot persist. In particular any smooth history continuing beyond s+h_max has a curvature reversal in that interval. This is an upper deadline, not a proof of survival to it. No assumption of universal pressure sign. A singular candidate may terminate before the deadline.

## 2. NEW exact common signed time clock: why different leads occur
Let s be an actual early event F₂=0 with Y_s>0. Define
J_s(t) = (Z_s/(2Y_s²)) ∫_s^t (−Y''(r)) dr
       = 1−Y'(t)/Y'(s).
It begins at 0 and reaches 1 at the raw acceleration zero. It is the same normalized signed obligation for every configuration, but its rate is not the same. Keep negative contributions/returns and unfinished episodes; no positive part moved through integral. The physical denominator is the actual initial acceleration at the signal. If the time-average signed rate of this normalized jerk has a positive lower bound a, it gives an upper lead 1/a; an upper bound b gives lower lead 1/b. To predict an actual first crossing from an early snapshot requires prospective control of the full signed jerk or a verified future tube; the identity alone is not a forecast.

From the full Leray NS operator with v=u_t,j=u_tt,k3=u_ttt, L=−Δ and N(u) quadratic, 
Y=<Lu,v>, Y'=<Lv,v>+<Lu,j>, Y''=3<Lv,j>+<Lu,k3>,
j=DN(u)[v]−νLv, k3=DN(u)[j]+2N(v,v)−νLj.
The projection retains the full pressure response. No division at Y=0, no imposed monotonicity. On each actual archive, Y'=stretch2+pressure_iso+pressure_aniso+visc_omega+visc_strain−Ddot+R_center+R_mac. The signed change of each channel between s and c gives exactly its share of the total acceleration lost; this is the integral of its derivative, not causal inference from timing or plotting separate maxima.

Ordinary energy also gives an actual sufficient continuation rule: d log Z/dt=2HZ, and ∫_a^T Z≤E(a)/(2ν). If H has an upper bound on a finite tail, Z stays bounded; standard H¹ continuation for smooth NS yields no finite singularity there. So all tails on which H′≤0 wherever H>0 are safe; no need to prove a raw Y' reversal first. This condition is NOT established for arbitrary data. Let complete Z doublings define disjoint record intervals and M_j=sup H_+ on each. Each costs at least ν log2/M_j in ordinary kinetic energy; hence ∑1/M_j≤E(0)/(ν log2). In an infinite-record finite-time scenario the positive normalized peaks must grow fast enough to make this reciprocal series summable. Any proved bound M_j=O(j) or O(j log j) for all late intervals would eliminate such a scenario. Do not infer this bound from finite recurrence measurements. No extra energy/D3 budget.

## 3. Actual archive-class timeline (no repeated histories counted as independent configurations)
All six original public CSVs downloaded and SHA256-checked; plus original scene 6 public ZIP 1798654265967 (SHA256 016041913ac6183536484d943d64e68501174004ad27b2c6fc72817dd4d15385). Scan the actual Y>0 episodes, no future-data selection of event locations. Interpolated first F₂ down and later Y' down within same growth; no F₂ up before turn in these seven traces.
| scene | N | ν | early s | raw c | c−s | Δlog Z over lead | ∫Zdt over lead | quality OR between events |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|4|48|.01|1.818462|2.387050|.568588|.111413|.266602|32|
|4|96|.01|1.813581|2.367707|.554126|.112675|.261678|32|
|5|96|.02|.486341|.531617|.045276|.013055|.139458|32|
|5|128|.02|.485231|.530663|.045432|.013190|.140120|32|
|5|160|.004|.555762|1.125136|.569374|.476713|2.751624|0|
|2|64|.004|.641151|.669144|.027992|.004304|.083047|34|
|6|96|.004|1.155880|3.926524|2.770644|1.168550|3.647246|0|
The earlier scene 6 N192 lead 2.7688448 is recorded in 9827fc78. Thus four scene types, five scene/viscosity/perturbation groups, with two matched mesh comparisons. Old flags (32,34) remain; no continuum PASS. The two clean-event histories are on single grids except the independently audited shear ladder. Each old scene 4/5/2 trace has one sampled positive-Y episode and later crosses Y≤0; scene6 stays Y>0 at t=4. Not every initial configuration can be inferred from these.

Signed acceleration changes c minus s, normalized by positive Y'(s). Positive numbers counteract braking; negative numbers drive it. Sum ≈−1 by the jerk clock. Use N96 for scene4 and N128 for high-ν scene5:
| physical group | Δstretch / Y'_s | Δpressure / Y'_s | Δ(viscω+viscS−Ddot)/Y'_s | ΔR / Y'_s | average normalized jerk rate 1/lead |
|---|---:|---:|---:|---:|---:|
|4, ν=.01|+.609|−.110|−1.433|−.066|1.805|
|5, ν=.02|−.066|−.102|−.823|−.009|22.011|
|5, ν=.004|+1.258|−.129|−2.035|−.095|1.756|
|2, ν=.004|+.622|−.488|−.763|−.371|35.724|
|6, ν=.004|+.495|+.051|−1.533|−.013|.361|
Physical interpretation limited to observed integrated signed changes: in scenes4 and6 and low-ν scene5, stretching still increases after the early signal; the coupled viscous contribution grows more negative. High-ν scene5 has both declining stretch and increasing viscous opposition, much shorter lead. Scene2 has a large discretization contribution; no clean physical conclusion from that case. In scene6 pressure change is POSITIVE while total acceleration is lost. No common universal lead in physical time or log Z; geometry, viscosity, actual signed jerk rate and initial normalized scale matter. Under NS scaling β is invariant and event times scale λ^-2 (periodic copy scaling at integer λ); Δlog Z invariant. Equal β thresholds do not force equal durations.

Archive CSV sources (public release asset and downloaded SHA256):
- zadom/DRNAS-1797926141601-48x3.csv 008aee2a798812d5bacaf3cb19aedca4fc6b93ab01065eef616c02add8092f22
- zadom/DRNAS-1797926289648-96x3.csv c93e847c32d0047a147e128e12d8e89eba967c5ce96fda4a6197b21f08aec65d
- zadotsona/DRNAS-1798009467946-96x3.csv ba249188aa736d29bebe48006b751b9eea21eeed399d9a1021c384d628d45e33
- zadotsona/DRNAS-1798010177689-128x3.csv 316762daf38c2b3b4158f1ee9878ccd359ae580c89c993a625dd6e6c27b598c5
- zadotsona/DRNAS-1798010715193-160x3.csv b4f669876284298118fab68713eeb33ed759703a783f1bd812f9a4f6472d4553
- zadt/DRNAS-1798051733318-64x3.csv 844a6b16691f38bb4674ee240d5db78cf6b0382b4078fb7477c47de4db5248da

## 4. Exact globally regular periodic invariant class, with 27 actual evolution tests
Not arbitrary scalar histories: use exact unforced 3D periodic NS subfamily
u(t,x,y,z)=(A e^(−νt)sin y,0,w(t,x,y)),
w_t+A e^(−νt)sin y w_x=νΔ_xy w, p=constant.
This is globally smooth for all smooth periodic w0 by bounded smooth linear advection-diffusion, without any assumed global 3D theorem. In Fourier w=Re∑_(k>0,m) a_km(t)e^(i(kx+my)), for real initial amplitudes,
a'_km=−ν(k²+m²)a_km−(Ak/2)e^(−νt)(a_k,m−1−a_k,m+1).
Z=A²e^(−2νt)/4+(1/4)∑(k²+m²)a². Derive Y,Y' analytically from actual ODE derivatives, not noisy finite differences. Reproducible scan: early_signal_2d3c_class_scan.py (2cbe9cac). 3 explicit starts plus 24 deterministic random finite Fourier starts seed 20261230, 48 transverse modes each side, DOP853 2e−10 tolerance, T=25, output dt=.025. 27 cases: 4 have no sampled material growth episode; 23 have growth, one with two separated episodes (24 material episodes total, cutoff peak Y≥1e−5). All 24 have early F₂ down followed by raw acceleration zero; leads range .00477 to 1.576. This is a finite numerical test of an exactly invariant PDE class, not universal finite-dimensional reduction. Selected cases refined M=64,80 and output grid .005,.0025 with solver tolerance 1e−12:
| case | behavior | s | c |
|---|---|---:|---:|
|0|positive initial Y, one growth|.639461307|2.215414194|
|11|no sampled Y>0 through t=8|—|—|
|21|late activation after t≈6.3575|6.876272626|6.881008999|
|26|first growth episode|.426481872|.436369578|
|26|second growth episode|1.444097715|1.470972591|
These refined events agree with M64/.005 to 7e−6 or better. Case26 has actual separated positive-Y components (sampled endings .7575 and 1.935), so one early turn does NOT stop subsequent growth. Pressure identically zero for all these solutions: varying lead and repeated growth are physically possible without pressure feedback. This is not a general claim that pressure is unnecessary for arbitrary 3D flow.

**Exact counter to mandatory fresh signal from arbitrary t=0:** Case0 explicit A=2, ν=.004, w0=cos x−.5cos(x+y). Exact finite initial Fourier calculation gives Z0=1.375, Y0=.238, Y'_0=1.240112, F₂(0)=1.591866, positive. Global existence in this invariant class and finite ordinary energy ensure some later Y'<0 while Y still positive (energy deadline). At the first such transition F₂=−2Y²<0; continuity gives a neighborhood with F₂<0 and Y>0. Reinitialize from an actual smooth state just before that raw transition. It then has raw acceleration reversal but no fresh F₂ downward crossing before that event; it entered with the warning already active. This uses actual admissible NS data, not a fabricated scalar. No universal finite positive lead or mandatory fresh crossing after arbitrary data. Pure heat shear w=0 also has no growing episode at all.

## 5. General class registry for this signal
At every actual positive-Y component distinguish:
A: fresh activation from Y=0, then H rise. If completed with raw reversal, early threshold is mandatory.
B: inherited slowing, H′≤0 on entry; signal may precede the chosen initial time.
C: no growth (Y≤0) over the interval; the β clock is inapplicable, not a failure.
D: repeated components or returns; require same-history signed jerk bookkeeping across all episodes.
E: open prefix or hypothetical finite termination before raw reversal. No extrapolation/automatic classification as regular.
These are functional event labels on any smooth prefix, not claims all formal combinations have realizations. Only bounded H or another actually proved sufficient condition closes continuation; neither observing F₂ down nor a finite count of normalizations suffices. Target the actual normalized jerk rate and cumulative renewal of H from full fields, not common ordering of every individual physical term. Preserve all prior signed pressure, Gram and Γ open variables; this is an alternative diagnostic and exact conditional energy criterion, no double accounting, no protected D3.
