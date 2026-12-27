# Independent full-pressure D′ for genuine whole-space double-repair Gaussian D=DB=0

26 Dec 2026. **Exact local true R³ NS derivative, not simulation or a global regularity result.** User-requested higher-order attack on a profile intentionally tuned to satisfy both dilation moment ratios D=DB=0. Here D=(log(A/Z³))′, DB=(log(B/Z⁵))′; not earlier D=C_N−νV. Ratios relative to their initial values can be used inside log. Same physical ν>0 and fixed smooth finite-energy datum. Full J_E/A and physical ¾D3 preserved.

## 1. Actual field and exact polynomial interval method

Let σ in bracket [105545049/536870912, 211090099/1073741824] be a SHAPE parameter (not physical time). Real potential polynomial
  a_x=−64 yz+192 z,
  a_y=192 xz,
  a_z=(128+σ)xy−64 z²+192 x.
This matches supplied ten basis coefficients [128+σ,0,−64,192,0,64,192,192,0,0] including their listed signs and component assignments. Set u=β curl(e^(-|x|²/2)a). Exactly solenoidal by curl, nonzero real Schwartz finite energy. All three spatial coordinates present; no nonzero finite-energy field on R³ invariant in a fixed spatial direction. Not a periodic 2D3C ansatz; pressure fully active.

Unitary Gaussian derivative polynomial operator G_i=∂_i−x_i; compute curl exactly rational and independently check divergence. Write L=−Δ, N=−𝓟(u·∇u), G_j=<N,L^j u>, U=||u||²,Z=||∇u||²,A=||Lu||²,B=||∇Lu||²,C4=||L²u||², P=G_1,GA=G_2,GB=G_3. In this note lower-case normalized coefficients (U0,Z0,A0,...) denote these values divided by β²π^(3/2), and P0,G0,GB0 divided by β³(2π/3)^(3/2). They are actual Gaussian integrals, not independent moment degrees of freedom. C4 evaluated exactly at this Schwartz field, not a future higher-norm assumption.

Quadratic moments are polynomials in σ of degree ≤2, cubic moments ≤3. Pressure gradient terms below involve degree ≤4 pairings. Therefore exact rational evaluations at σ=0,1,2,3,4 reconstruct each polynomial via Newton forward-difference basis; independent σ=5 evaluation checks the reconstruction. Exact interval evaluation of polynomials on the target bracket avoids repeated expensive spatial convolution and no rational dependency is replaced by floating approximations. Moment integrals use ∫monomial e^(−b r²)=(π/b)^(3/2) products of (2a−1)!!/(2b)^a for even component powers, zero otherwise.

Define s=β(2/3)^(3/2)/ν, calibrate
  s=(B0/A0−3A0/Z0)/(G0/A0−3P0/Z0)>0.
Then D=0 exactly pointwise for any σ in bracket. Normalize U′,Z′,A′,B′ by νβ²π^(3/2); actual moment laws become
  U_d=−2Z0, Z_d=2(sP0−A0), A_d=2(sG0−B0), B_d=2(sGB0−C40).
DB/ν=B_d/B0−5Z_d/Z0. At the two exact rational endpoints:
  DB(e_left)/ν∈[−0.000000000098423,−0.000000000098422],
  DB(e_right)/ν∈[+0.000000000221708,+0.000000000221709].
These are exact rational outward enclosures. s>0 throughout, so IVT gives an actual σ in closed interval with D=DB=0. Root uniqueness not assumed. For every fixed ν>0, β choose by s above (thus fixed initial datum following choice). Actual unforced strong local solution from that datum exists by Schwartz smoothness.

## 2. Full pressure in second temporal log derivative

As independently derived earlier at 95e118a43eb597e39fcd6421d5b3ab1b5d642457, exact
  D′ = 2G_A′/A−6P′/Z−2νB′/A+6νA′/Z−(A′/A)^2+3(Z′/Z)^2.
To actually compute G_j′, not discard hidden pressure, let C=u·∇u, K_j=−(Du)ᵀ L^j u+(u·∇)L^j u−L^j C. Integration by parts in differentiated signed moment G_j=−<C,L^j u> gives
  G_j′=<u_t,K_j>=−<𝓟 C,K_j>−ν<Lu,K_j>.
K_j not assumed solenoidal. All pressure is in the actual Leray projection here.

At β=1, C,K_j polynomial times e^(−r²). Fourier transform gives 2^(-3/2)e^(−|k|²/4) times complex Hermite polynomial, computed by replacing monomial x^e with i^|e|∏(∂_i−k_i/2)^e_i applied to 1. Unlike earlier odd Gaussian example, keep both real-even and imaginary-odd parts here. For real original fields, real pairing sums the two real polynomial contractions (mixed imaginary terms integrate out). Define J_j by the normalized standard-Gaussian expectation of projected polynomial pairing
  E[C_F·K_F − (k·C_F)(k·K_F)/|k|²] (summed separately on real and imaginary parts).
Then <𝓟 C(β=1),K_j(β=1)>=(2π)^(3/2) J_j/8. Explicit whole-space pressure subtraction includes the nonlocal denominator exactly: E[k^(2a)/|k|²]=∏(2a_i−1)!!/(2|a|+1), from angular/radial independence; odd monomial integral zero. V_j=<Lu(β=1),K_j(β=1)>/(2π/3)^(3/2). Restore amplitudes:

  G_j′/(ν²β²π^(3/2)) = −s V_j − (27/32)√2 s² J_j.

Independent checks for each interpolation point verify local cubic Euler homogeneity <u,K_j>=3G_j, direct cubic derivative in direction Lu matches V_j, local unprojected integrals equal Fourier raw by Plancherel, projector pairing symmetric and nonnegative self-pair. This is exact full pressure once, no local/periodic pressure approximation.

## 3. Verified root interval and D′ sign

112 exact independent checks passed by verify_3D_gaussian_DB_root_full_pressure_Dprime.js (51f9b194ee489fea9e550c82ee6f7533e2b2acc3). The following are outward intervals over ENTIRE rational root bracket, not evaluated at one numerical root:

  s ∈ [2.578626726336,2.578626726737].
  U0 ∈ [100383.483862364605,100383.483862515014].
  Z0 ∈ [392333.677380640723,392333.677381317563].
  A0 ∈ [1958155.225593523981,1958155.225597246595].
  B0 ∈ [11849928.966357905880,11849928.966382102864].
  P0 ∈ [1443981.780848361595,1443981.780881987446].
  G0 ∈ [14846091.208787173330,14846091.209209050592].
  Z_d ∈ [3530669.573684054290,3530669.575019347221] strictly positive.
  A_d ∈ [52865197.212466391782,52865197.226559626806] strictly positive.
  V_1∈[19383084.911528194634,19383084.912102942357].
  V_2∈[217618778.450835697516,217618778.458907031790].
  J_1∈[−5537187075.691667669930,−5537187075.664404621476].
  J_2∈[−130051097408.887060314817,−130051097408.309634545490].

D′/ν² is an exact rational-function interval plus √2 times another. With all pressure terms included:
  rational part ∈ [−30.799023729445,−30.799022544881],
  √2 coefficient ∈ [270135.708163171708,270135.708549402441].
Use exact rational sqrt2 bracket [1414213562373095048/10¹⁸,1414213562373095049/10¹⁸], with squares verified to straddle 2. Final result:

  **D′/ν² ∈ [381998.783141888389,381998.783689285693] > 0**

All sign assertions use exact interval comparisons, not float sign. At actual root D(0)=DB(0)=0 but D′(0)>0, hence D(t)>0 for short positive genuine NS evolution; this is a failure of a forced local D≤0 criterion after both moment repairs, not proof of persistent positive growth.

Other original signed components independently checked at root bracket:
  (AV)′/(νβ²π^(3/2))∈[93442096.288668330064,93442096.599236155384],
  (ZΔ²)′/(νβ²π^(3/2))∈[24619988.890801179767,24619988.949948706671],
  S_o/(β³(2π/3)^(3/2))∈[579669.422048934758,579669.423441238998],
  n/ν∈[10.885775434022,10.885775437696],
  (n−νJ_E/A)/ν∈[9.590375964583,9.590375968313].
Here m=A/Z,c=Z/U,Δ=m−c,V=B/A−m, ell=(UB−ZA)/(UA−Z²), S_o=GA−ell P, J_E/A=V+Δ²/m, n=GA/A−νc(3−c/m). Actual derivatives of AV=B−A²/Z and ZΔ² computed from full true moment laws, not presumed monotone. These are simultaneous strict signs on a local real finite-energy field at the tuned moment boundary; no imposed sign at later times.

## 4. Proof boundaries

DOKAZANO: actual R³ solenoidal Gaussian field, exact two-moment calibration and IVT root, strict positive D′ with true full Poisson/Leray contribution. All selected moment/response initial signs exact. Aν or β calibration is fixed per chosen initial datum, not a time control or forcing. 
OTVORENO: uniform cumulative upper primitive along one fixed arbitrary-data history on the full still-unpaid record sector. Local positive production after repeated moment repair is not a finite-time singularity or a counterexample to global regularity. No prediction of mandatory eventual preokret, no universal monotonicity. Full J_E/A and physical ¾D3 unchanged.
