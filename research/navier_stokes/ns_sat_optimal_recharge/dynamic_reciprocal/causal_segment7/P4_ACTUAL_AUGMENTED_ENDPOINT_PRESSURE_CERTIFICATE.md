# Actual same-history periodic cumulative alpha/pressure certificate on [0,1/100]

**DOKAZANO, finite actual periodic continuum prefix only:** fixed threshold b_thr=1, epsilon=1, kappa=1/5, on original P4 solution (not just numerical center), 
```
-357587141/1000000 <= integral I_b,s ds + [xi (X+H/5)]_0^(.01) <= -351073675/1000000 < 0.
```
No instantaneous monotonicity, no pressure jerk sign, no universal R3 result. The original source itself is positive; its actual augmented cumulative signed source is negative through the endpoint telescope.

Exact source dependency run52132288287 artifact17985266531 SHA adcd7024766448d02d0847d93cf65c6a3cefb0823e9b69565864f7d37ede0396: integral Ib in [5840353138005/10^12,6095823925762/10^12], with full actual error. Original native state artifact17981846686 SHA ecf92a4d76c8001ada8381ade8a1662e4e78b1a2ef88606baf49ca6ad46d6c82; all five original coefficient hashes exactly reconstructed. Result run52139538675 artifact17987663649 SHA dbbb85aabdb514f1904e1ab86c78689517eb5d0c4cbe9d865dad9860fe291a61. Script p4_augmented_endpoint_interval.py, workflow ns-p4-augmented-endpoint-interval.yml. Raw exact Fraction result in artifact. Displayed rational intervals rounded outward by exact integer division.

## Endpoint law and definitions

Mean-normalized torus, U=||u||², Z=||omega||², A=||grad omega||², Y=P-nu A, k=Y/Z, c=Z/U, chi=k/(nu c), xi=1-1/chi on both verified active endpoints. Set rho=|omega|²/Z, b=log(1+rho), B=∫rho b, j=omega·(grad u)omega/Z, d=|grad omega|²/Z. K=∫b j+nu∫b d+nu I/2-kB where I=∫|grad rho|²/(1+rho). Matched pressure F=−∫b omega·H_p omega/Z, z=F/(2nu² c² B), X=K/(nu c B), H=z_+ + X²/2. Full pressure from exact raw convection via grad p=raw−Leray(raw), verified modewise. 
```
t=0: S=xi(X+H/5) in [3240375128,3240513092]/10^6,
X in [-27254413,-27253879]/10^6; z in [16371381853,16372071704]/10^6.
t=.01: S in [2877085597,2883205630]/10^6,
X in [-27690742,-27597123]/10^6; z in [14454833866,14482987213]/10^6.
```

## Verified spatial quadrature, not a sampled approximation

Finite full exact center Fourier coefficients from original rational Taylor degree4. 128³ equally spaced periodic nodes with mean normalization. Radix2 inverse transforms use explicit binary64 arithmetic only (no FFT black-box), roots bounded by exact Machin identity for pi and real sine/cosine Taylor remainders. Each exact intermediate butterfly is a partial unit-weight Fourier sum bounded by M=1∨l1 coefficient norm. Input error<=2eps M; roots complex error<=2eps; stage error inequality E_next<=2E+64eps(M+E), eps=2^-52. Input conversion verified by Fraction equality inequalities; np.nextafter outward for every scalar interval operation, finite arrays checked, reduction error <=2 N³ eps max(1,sup abs operands). The log uses 80 nonnegative atanh terms and exact geometric tail. This encloses the grid sums.

For continuum center integrals shift one coordinate at a time by imaginary |y|<=h=1/4; others real. Conjugate Fourier symmetry gives ||Im omega||<=Σ|omega_k|sinh(|k_j|h), rigorously <=sqrt(Z/2) for each coordinate/end. Hence Re(1+rho)>=1/2, principal log analytic on each strip, denominator inverse<=2. Full complex field/gradient/Hessian bounds use Σ|field_k|cosh(|k_j|h), rigorously via rational exp upper sums. If M_f is the resulting analytic bound of an integrand, one-coordinate periodic trapezoid alias error <=2 M_f/(exp(Nh)-1), telescope all three coordinates <=6 M_f/(exp(Nh)-1), with exact lower finite exponential sum. No cross-axis shift assumption. Both endpoints exact quadrature errors for B,Jb,Db,I,F archived; max pressure quadrature error <=10077/10^13.

## True continuum error propagation

At t=0 exact initial state. At .01 actual carried homogeneous radii from prior Ib artifact E0=16611261/10^15, E1=64966043/10^15, E2=E3=21/781250, E4=51/400000; E3 and E4 independently anchored by GENESIS from t=0. No recenter reset. The endpoint norm comparisons retain each actual error. Mean-zero torus ||grad e||∞, ||curl e||∞ <=8 E3. Pressure Hessian difference from exact projected Poisson multiplier norm 1:
||Hp(u)-Hp(v)||₂ <= (||grad u||∞+||grad v||∞) E1. Compare b and rho by log Lipschitz ≤1; use L² product estimates for the weighted pressure tensor before contraction, and exact denominator intervals. Other density, weighted stretching, gradient/Fisher storage errors explicitly bounded in script, no C4 or new physical square used. Actual weighted pressure error <=3148011361/50000000000000. 
Full finite interval telescope rigorously negative; this is not a bound for unbounded history, no claim of general self-braking. Reserve full JE/A and 3/4 D3 untouched.
