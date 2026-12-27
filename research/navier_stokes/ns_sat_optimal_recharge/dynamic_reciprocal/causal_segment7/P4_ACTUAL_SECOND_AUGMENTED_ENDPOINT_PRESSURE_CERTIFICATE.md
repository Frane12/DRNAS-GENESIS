# Actual P4 cumulative alpha and matched pressure endpoint through t=.02

**DOKAZANO, finite actual periodic continuum prefix only:** fixed threshold b_thr=1, epsilon=1, kappa=1/5, on original P4 solution, no resets.
```
[.01,.02]: ∫I_b ds + Δ[ξ(X+H/5)] ∈ [-397480862,-374192094]/10^6 < 0
[0,.02]:   ∫I_b ds + Δ[ξ(X+H/5)] ∈ [-748816323,-731517423]/10^6 < 0
∫ I_b on [.01,.02] ∈ [5852824,5880972]/10^6
∫ I_b on [0,.02] ∈ [11824824,11845174]/10^6
∫ I_b on [0,.01] independently by endpoint ∈ [5964202,5972001]/10^6
```
Result run52142041357 artifact17989436624 SHA76f02a84d5ae43b25a36612cfa643e29101ed6a0b189e4c82b1c1c332aab0189. Exact Fraction enclosures directly verified by independent artifact inspector run52142397407 commit07c51a0d48c4c804882a2d3df2ae3325408c729a (all inequalities checked by rational integer arithmetic).
Code p4_second_augmented_endpoint_interval.py, workflow ns-p4-second-augmented-endpoint-interval.yml. Previous endpoint archive c8ab67164de602ff368f238494634f6f8883fd90; exact second center replay archive9226625b39e1ea011bafece65765184bacd96f1a, actual full polynomial coefficients and original row ownership preserved. No claim instantaneous sign, pressure jerk sign or global regularity.

## Exact active threshold primitive (avoids higher time derivative)

Use same full history, U,Z,Y,c,chi as in original alpha, s=log(U0/U), d0=U²/(2ν²Z³), T_alpha=Y′−4Y²/Z, chi=UY/(ν Z²). Exact derivative under full NS:
chi_s=d0 T_alpha−chi. With ξ=(chi−1)_+/chi and zero off positive active region:
I_b,s=ξ d0 T_alpha=G1(chi)_s+(chi−1)_+,
G1(x)=x−1−log x for x>1, G1=0 elsewhere.
G1 is locally C¹ at threshold1, no loss of arbitrary crossings.
On each actual complete original microcell, old signed Q2213 artifact17982097646 SHA119fa263db567aa7fb8faf576a14a55322095d26ed0c2e3d383aaea964fed8f2 gives fast0 margin=Z′/Z−2νc=2νc(chi−1)>0. Verified all first200 cells with continuous true moment enclosures, minimum lower bound ≈0.11082209216592, exact rational in output. Cross-check original signed row dependency hashes for second100. Thus throughout this prefix (not generally), ∫(chi−1)_+ ds=log(U_b Z_b/(U_a Z_a)). No H4/time derivative required. Log uses exact rational atanh series shifted by powers2 and geometric remainder. Independent first-endpoint primitive agrees with previous fully propagated derivative integral; its new interval narrower. Total [0,.02] endpoint identity intersected with sum of previous first source and new second source.

## Actual second endpoint pressure and storage

Original full exact retained heat-tail polynomial reconstructed (all original residual and mathematical metadata verified, newly derived moments separated). At local τ=.01, use the exact full Taylor center polynomial with actual historical poly_radii already including the discrepancy between polynomial and true retained exponential tail. Do not equate polynomial to true heat-tail center or reset error. Original carried E0≈3.7423054e-8, E1≈1.62472458e-7, E2≈4.901660854e-5, E3≈.0019225979805 (exact in artifact).
To avoid coarse 8E3 in gradient sup error, split Fourier modes at max norm R: lower modes ≤sqrt((2R+1)^3−1) E1. Higher modes ≤sqrt(24/R+2/(3R³)) E3 from count24n²+2 and integral sum n^-2,n^-4. Min over fixed finite candidates including 8E3; selected R=96 gives true sup gradient and curl error ≤.001396928336529. No H4 assumption. All density, stretching, Fisher, pressure weighted L² errors as proven in previous actual endpoint certificate. Exact full pressure via raw projection complement, no mode omitted. 128³ grid, analytic strip h=7/32 gives pressure quadrature error ≤5934509/10^14, actual weighted pressure error ≤519757161/3125000000000. Actual matched z at .02 ≈[12395.057409,12468.171646], augmented endpoint S≈[2479.871944,2497.012532]; raw exact intervals in artifact.

The endpoint telescope rigorously gives total negative signed augmented source on both same-history intervals, despite positive original I_b source. No requirement of local monotonicity, no cumulative claim through arbitrary reactivations. No extra JE/A or 3/4 D3 debit. R3 global regularity remains open.
