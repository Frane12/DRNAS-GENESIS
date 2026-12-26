# COUPLED G–R DYNAMICS — N192, 23 Dec 2026

Only the existing N192 trajectory, with no new integration. Original primary artifact 17692823841 (ZIP SHA256 2199fd2365652ff542028c9a403e8428450c5b7083205e335fb511e8b7c6fcd2); half-step artifact 17698789090 (ZIP SHA256 7778fd30f1cee48b671ff8c8880cb80760a9d5b309d38c170dff04825f07b5fe). All 14 payload hashes checked again in both. The native half-step state is step 4020, t=1.658964409028586, SHA256 e1b7feaa3c54b18929023504ea2ecbeef4f3b36dfe40ea4c325136f246725dd0. The primary terminal anchor t=2.0 SHA256 bd41141fd74f775b7411712388ad4c48e3a7b6a4faeb6182332c1fdc0e44eceb. Continuation run 51420943390 already uses that same native half-step state. No new workflow.

## Exact coupled balance and trace coercivity
For smooth unforced NS on R³ (decaying fields), or periodic fields, let brackets denote corresponding integral (normalized volume for the numerical test).
E=〈|u|²〉/2, Z=〈|ω|²〉/2, P=〈ω·Sω〉, D=ν〈|∇ω|²〉, H=P-D, R=P/D, G=P_+^4/(Z²D³).
For P>0, Q=H/Z²=G w(R), w=(R−1)/R⁴.
For R>1: (log Q)'=(log G)' + (4−3R)R'/(R(R−1)).
Q'=(P'−D')/Z²−2ZQ², exact also without dividing by Q.
Jplus'=ZG² w(R)_+²; maximum w on R>1 is 27/256 at R=4/3. Thus Jplus≤(27/256)²∫G²Z. This sufficient target is stronger than the original weighted integral; it is not equivalent.

Poisson: Δp=|ω|²/2−|S|². Define A=〈|ω|²|S|²〉, V=〈|ω|⁴〉, Qdev=−〈ω·(Hess p−(Δp/3)I)ω〉.
Qpressure=A/3−V/6+Qdev. In particular no generic pressure sign.
Let T=ω⊗ω−|ω|² I/3 and δ=〈|T−(P/Z)S|²〉. Since tr S=0, 〈|S|²〉=Z, 〈T:S〉=P and 〈|T|²〉=2V/3:
δ=2V/3−P²/Z ≥ 0, and −V/6=−P²/(4Z)−δ/4 exactly.
Let C=〈|−Δu−(Z/E)u|²〉 = D/ν−2Z²/E ≥0.
Define F=E G². Use E'=-2νZ and the previous exact P',D' (fa24bdc):
P'=〈|B|²〉+A/3−V/6+Qdev+Pvisc, Pvisc=−2νX−4νY;
D'=2ν(X+Y−I)−2ν²L (notation as in fa24bdc).
Then for P>0 the exact identity is

F' + ν(12R−6) G²Z + 2ν E G²(3R−2) C/Z + 2 E G² δ/P
= (8 E G²/P)(〈|B|²〉+A/3+Qdev+Pvisc) − 6 E G² D'/D.

Proof: F'=-2νG²Z+8EG²P'/P−4EG²H/Z−6EG²D'/D. Split -V/6 as above; combine -2EG²P/Z−4EG²H/Z=−2EG²(3R−2)D/Z. Substitute D=ν(C+2Z²/E). On R≥1, the three left debits are nonnegative and the first coefficient is ≥6ν. This identifies a joint geometric/pressure/energy coercive component, with exact spectral and tensor mismatch squares, within the original signed budget. **Not a bound on the unsigned or signed remaining source.** For R<1 the sign of the first and spectral coefficients changes at their respective thresholds; no coercivity claim there. Do not separately spend the same pressure trace, drift, or energy-loss term in another reserve. F is one storage functional, to be integrated across the entire trajectory with signed inactive portions and endpoint changes accounted for once. No monotonicity assumed. The estimates here do not close a uniform integral of G²Z or Jplus, and do not establish regularity. Retain the original G–R weighted target and existing record coercivity, not substitute a new open lemma.

## Existing trajectory: delayed change of Q
26 eligible primary samples t=0..2; G maximum 43.00659966 at t=.8; Q maximum sampled .20010266547 at t=1.92 then .19977829434 at t=2 while H still rises.
At the half native state: logG'=-.8606380358; log w'=+1.0928050436; Q'=+.04493822349.
At primary t=2: logG'=-.8345248159; log w'=+.7753761214; Q'=−.01181662530.
These two full instantaneous derivatives are evaluated on closely agreeing but different time-step discretizations, not asserted to bracket a rigorous continuum zero. Sampled Q peaks later than G. G²Z trapezoid 2394.36115318; Jplus trapezoid .08683316320. After t=.8, respective doses 1497.14577201 and .07896434690 (~91% of Jplus). Half-step prefix to 1.60: ∫G²Z≈2219.93866489, Jplus≈.04854628358. All integrals are sampled approximations; no missing intermediate states invented.

## Independent pressure trace readout
All field products constructed from the same velocity; original K=63, padded 254>4K for quartic spatial quadratures in the bandlimited polynomial, FP64 not interval certificates. Independently reconstructed pressure total matches prior from fa24bdc numerically to 1.8e−15.
|t| V | A | Qiso | Qdev | Qpressure |
|---:|---:|---:|---:|---:|---:|
|1.658964409|143.45096072|37.21586337|−11.50320566|+5.08564585|−6.41755982|
|2.0|242.33237448|60.73822583|−20.14265380|+12.63358274|−7.50907106|

The quartic amplitude term is −23.90849 and −40.38873 respectively; the strain part of the trace returns +12.40529 and +20.24608; deviatoric part returns 44.21% and 62.72% of negative isotropic action. So the pressure trace contributes substantial self-limitation while anisotropic redistribution compensates part of it. Stronger absolute pressure braking does not imply a proven duration bound or net shutdown. The mismatch squares are quantified in exact-budget-check.json. The residual is not uniformly bounded by this identity; the coupled cumulative excess, including inactive/recharge periods, remains the open obligation.

## Reproduction
Code coupled_gr.py: extract original artifacts, verify SHA256SUMS, run with NumPy and SciPy:
python coupled_gr.py primary/lane
python coupled_gr.py half/lane latest-step.npz
No solver run. The two JSONL outputs and sampled CSVs are archived alongside the report. The joint exact-budget check uses the previous full instantaneous P',D' from fa24bdc, the independently evaluated V,A and the stored checkpoint E. No promotion to a general proof.
