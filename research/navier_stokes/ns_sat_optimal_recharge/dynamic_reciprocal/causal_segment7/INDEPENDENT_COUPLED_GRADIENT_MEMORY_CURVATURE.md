# Independent exact coupled gradient memory and its curvature

26 Dec 2026. **DOKAZANO** algebraic identities on smooth nonzero NS prefixes; exact full periodic Fourier witness. **NUMERIC** saved extreme tangent first derivatives. **OPEN** fixed-history cumulative closure. This is the existing j=J_E/A account, not new dissipation; preserve full j and reserve ¾D3.

Notation as in 522dd7e and independent 4659dcab. L_op=−Δ, N=−𝓟(u·∇u), U=||u||²,Z=||L_op^.5u||²,A=||L_opu||²,B=||L_op^1.5u||², c=Z/U, m=A/Z, Δ=m−c,V=B/A−m, γ=c/m. a=A′/A, μ=Z′/Z, d/ds=(1/Z)d/dt. ν>0. All expressions for nonzero smooth R³ fields or nonzero-mean-free periodic fields; trivial zero separately.

## Correct full coupled gradient square
```
X=L_op^.5u, Y=L_op^.5(L_op−c)u,
J=||Y||²=B−2cA+c²Z=AV+ZΔ²,
j=J/A, k=j−c, K=2νk/Z=2νJ/(AZ)−2ν/U.
<Y,X>=A−cZ=ZΔ≥0.
```
This orthogonal decomposition is exact because <L_op^.5(L_op−m)u,X>=A−mZ=0, not because Y and X are orthogonal. Neither k nor K is automatically nonnegative: K≥−2ν/U only, and the explicit witness below has K<0 and J>0.

The projected full field law gives, with F=L_op^.5(L_op−c)N,
```
X_t=L_op^.5 N−νL_op X,
Y_t=F−νL_op Y−c′ X,
F_t=L_op^.5[(L_op−c)N_t−c′N],
N_t=−𝓟[(u_t·∇)u+(u·∇)u_t],
J′=2<Y,F>−2ν||L_op^.5Y||²−2c′ ZΔ,
J″=2<Y_t,F>+2<Y,F_t>−4ν<L_op^.5Y,L_op^.5Y_t>
    −2c″ ZΔ−2c′(<Y_t,X>+<Y,X_t>).
```
Equivalent exact J″=2||Y_t||²+2<Y,F_t−ν L_op Y_t−c″ X−c′ X_t>. N and N_t retain full Leray pressure. No sign asserted for individual non-viscous terms or J″; c′=c(μ+2νc), c″=c[(μ+2νc)²+μ′+2νc′]. Lower derivative observables only follow for smooth prefix with necessary norms, not from H¹ alone.

## Clock differentiation and exact cancellation

By d/ds=(1/Z)d/dt, K=2νk/Z satisfies
```
K_s=2ν(k′−μk)/Z²,
K_ss=2ν[k″−3μk′+(2μ²−μ′)k]/Z³.
```
Use dU/ds=−2ν to obtain the independent joint-square forms:
```
K_s=2ν[J′−(a+μ)J]/(A Z²)−4ν²/U²,
K_ss=2ν[J″−(2a+3μ)J′+((a+2μ)(a+μ)−(a′+μ′))J]/(A Z³)−16ν³/U³.
```
No double debit: the energy term is exact normalization and J remains wholly in the protected equation (log(UQ))_s+2νj/Z=W_J.

Let a=A′/A, μ=Z′/Z, Q=A/Z^(5/3), f=a−5μ/3, p=P/Z, g=GA/A, n=g−νc(3−γ), f_J=2n−5μ/3. Then W=f/Z, W_J=f_J/Z=W+K and
```
W_ss + K_ss = [f_J″−3μ f_J′+(2μ²−μ′)f_J]/Z³.
```
In W_ss raw B″ appears with coefficient −2ν/(AZ³), since a=2g−2νB/A; in K_ss the term +2ν/(AZ³) B″ from k″ exactly cancels it. Equivalently a+2νk=2n before differentiation. The protected derivative needs g″, μ″ and lower c,γ derivatives; GA″,P″ are true full nonlinear derivatives (via N_t,N_tt), a′ contains B′. Absence of the raw B″ term is algebraic; it neither claims their local evaluation from H¹ nor proves a uniform C4/higher-norm bound.

## Exact adversarial periodic test

Use actual invariant family u=(0,e^(−νt)sin x,w(x,y,t)), w0=sin y−sin x cos y+(5/4)cos 2x sin y, ν=7849800/1219392661, from independent 07ed379a. Its pressure is constant exactly. Full recurrence through third temporal order retains support |j|≤5, l=±1 (10,14,18,22 scalar coefficient positions); shear analytic; no generated mode cut. Independent code 09bfc6f691de934f9991f81eaeca551cb0b4d363 reconstructs P,GA via nonlinear coefficient jets separately from moment laws, and J,J′,J″ directly from the spectral Y norm including c′,c″. 22 exact equality checks pass, including all moment laws to third order, three J forms, and both clock-curvature identities.

| quantity | exact rational | decimal preview |
|---|---|---|
| J | 388033/22050 | 17.597868480725623 |
| J first derivative | 138293042294429/35850144233400 | 3.857530987716012 |
| J second derivative | 5987861697814740600408683/58287203698665908103200 | 102.73029615163702 |
| W | 460811777024/202922790894993 | 0.00227087245839457 |
| W first derivative | 179554039942625562343331889152/3033420884426494976670498626943 | 0.05919193108495145 |
| W second derivative | -9412397105025547267953842111310928940105728/205183410608994122734161503575234102864532133 | -0.04587309021274724 |
| K | -460811777024/202922790894993 | -0.00227087245839457 |
| K first derivative | -6058188634202594682077184/4575295451623672664661385561 | -0.0013241087265856626 |
| K second derivative | 499454050224239878418006726305020205072384/205183410608994122734161503575234102864532133 | 0.002434183391054065 |
| WJ | 0 | 0 |
| WJ first derivative | 699352433777487020195676160/12085342169029860464822703693 | 0.05786782235836579 |
| WJ second derivative | -11836577762020328538560206354589520232448/272487929095609724746562421746658835145461 | -0.04343890682169318 |
| n | 1135320430/3658177983 | 0.31035133754452976 |
| n first derivative | 1315857069551421909115/2239299203321195347026 | 0.5876200320170798 |
| n second derivative | -319587487665155812011040311487558/342688419296283060204811998311343 | -0.9325891091430362 |

Derivatives of J,n are t derivatives; W,K,WJ derivatives are s derivatives. Here J′>0 and J″>0, but K<0, K_s<0, K_ss>0. Raw joint production can rise while its normalized contribution declines. Positive K_ss may coexist with WJ_ss<0. Both AV and ZΔ² rise at t=0 (previous independent adjoint-free computation). This refutes inference of sign from raw channel growth alone. WJ(0)=0,WJ_s>0 gives actual upward source crossing after slight change of positive ν; see prior proof. Strict signs transfer after volume normalization through the proven pressure perturbation/localization; displayed decimals and rationals are for the periodic witness only.

## Actual saved extreme first derivatives

Native c7ca5e7, research/DRNAS_EXTREME_HRATIO_D_SIGNED_HISTORY_2026-12-26.json, result.native_Dprime. ν=1e−8, stored full tangent P′,GA′,B′ (no B″). Independent floating evaluations of K,K_s using k′ and J′ forms:
```json
[
  {
    "t": 0.08635000000000002,
    "J": 382507959.7487792,
    "Jp": 45733044859.57045,
    "k": 400.0267414342423,
    "K": 1.727008290279047e-9,
    "Ks": 1.1988485025950108e-11,
    "Ks2": 1.1988485025950103e-11,
    "err": 4.8467614016778965e-27
  },
  {
    "t": 0.08665000000000002,
    "J": 396475999.61432904,
    "Jp": 47397063326.2401,
    "k": 406.6944475106716,
    "K": 1.7437173281721388e-9,
    "Ks": 1.1974219951368244e-11,
    "Ks2": 1.1974219951368242e-11,
    "err": 1.6155871338926322e-27
  },
  {
    "t": 0.08675000000000002,
    "J": 401244046.20934194,
    "Jp": 47964987995.572845,
    "k": 408.9391282103518,
    "K": 1.749308235708898e-9,
    "Ks": 1.1969408220985505e-11,
    "Ks2": 1.1969408220985504e-11,
    "err": 1.6155871338926322e-27
  },
  {
    "t": 0.08685000000000002,
    "J": 406069222.4095632,
    "Jp": 48539668578.595375,
    "k": 411.1949510639818,
    "K": 1.754909777993989e-9,
    "Ks": 1.1964568183022403e-11,
    "Ks2": 1.1964568183022404e-11,
    "err": 1.6155871338926322e-27
  }
]
```
At these four anchors K>0,K_s>0, both forms coincide within 4.85e−27 in floating arithmetic. K_s slightly decreases across sampled anchors; this is not a certified K_ss sign or true intersample curvature. No B″ stored, hence no actual native K_ss claimed.

## Scope of closure

Full J_E/A is still on the left side in the W_J law. K is a signed normalization correction, not a separately usable square. Even if J′ is large, the terms with a,μ and changing center c in K_s compete with it. Joint cancellation of B″ does not supply the signed uniform upper primitive of W_J; that is the open cumulative control. No forced reversal, no double spending, no global regularity claim.
