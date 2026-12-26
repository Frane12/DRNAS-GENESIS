# CORE finite true regeneration, certified counter-order of response, signed modal memory

Independent continuation of eec5b81. Smooth unforced NS, no infinite fixed-data claim. W=(log Q)'/Z, protected W_J=W+2ν(j−c)/Z, S_o=orthogonal source (not nonnegative j). Full J_E/A and ¾D3 protected.

## 1. Rigorous actual continuum finite-time periodic 2D3C order counterexample

Exact periodic full 3D 2D3C velocity (0,a sin x,Re(i e^{iy}Σ C_j e^{ijx})), a=e^(−νt), C'_j=−a diff C_j/2−νλ_j C_j, λ_j=1+j² (true incompressible shear passive scalar, constant pressure in this family). Initial ε=h=−1/2,ν=1/20, C0=−1,C±1=±ε/2,C±2=−h/2. Full history from t=0, no restart.

Validated linear spectral evolution: J=24 explicit Fourier modes, 12th-order local time polynomial centers, dyadic 2^-96 arithmetic with outward rounding, h=1/20. a polynomial from true alternating exp enclosure at each time; all coefficient roundings/residual terms bounded. Compute full infinite-mode residual of center in weighted ℓ¹ norm Σ2^|j||r_j|, includes omitted j=±(J+1) and all temporal coefficients through 2p. Duhamel stability of recurrence: diagonal heat contractive in weighted ℓ¹, shift term norm ≤2a≤2; per-step exp(2h)≤10/9. E_next≤(10/9)(E+h sup residual)+endpoint rounding, same historic error (no reset). Weighted norm error ≤2.98e−17 by t=2.8. For endpoint and interval moment signs, each exact C_j in center ±E/2^|j|. Evaluate actual N,C',N' recurrence, all moments/P,GA and derivatives; handle infinite remaining tails beyond J+3. There |C_j|≤E2^−|j|, |N_j|≤(5/4)E2^−|j|, |C'_j|,|N'_j|≤10λ_j E2^−|j| (ν=.05,a≤1, adjacent indices also omitted). For k≤3 tail geometric ratio of λ_j^4/4^j <1/2 for j≥28. Conservative symmetric both tails 400 E² λ_{J+4}^4/4^(J+4) bounds all omitted moment/source/derivative sums. Full pressure-projected passive scalar derivative identities used. This is a true continuum periodic solution with validated finite Fourier center and rigorous infinite tail, not DNS convergence only.

Certified endpoint signs (selected outward decimals):
 t=1.2: S_o≈−.7940121357,W_s≈−.0615942241,(W_J)_s≈−.0664948217,D≈−.091197436.
 t=1.3: S_o≈−.9271240214,W_s≈+.00774901775,(W_J)_s≈−.0279241971.
 t=1.4: S_o≈−1.0452448324,W_s≈+.0786174290,(W_J)_s≈+.0133837345,D≈−.1369069551,n>.0869,Z'>.0543.
 t=1.6: D<0 (covered entire [1.2,1.6]).
 t=2: D≈+.0117974886,S_o≈−1.029337583.
 t=2.4: S_o≈−.3608746027.
 t=2.8: S_o≈+.1987202605.
 D here old log(A/Z³) derivative, sign of old H=A/Z³ evolution.

Full interval occupancy (640 exact outward boxes, polynomial interval plus cumulative error):
 S_o<−.3196 throughout [1.2,2.4];
 (W_J)_s<−.01006 throughout [1.2,1.3];
 W_s>.00404 throughout [1.3,1.4];
 D<−.07739 throughout [1.2,1.6].
 Therefore actual local negative→positive W_s crossing in (1.2,1.3), then protected (W_J)_s crossing in (1.3,1.4), while S_o negative through 2.4. Old H derivative crosses negative→positive between1.6,2, still S_o<0; S_o crosses between2.4,2.8. These are local subsequent crossings, not necessarily first ever events of trajectory. Order opposite to observed S_o→WJs→Ws→old H in other experiment; no universal ordering. Same-fluid exact finite history, not unrelated initial slopes.

Finite-energy R³ genuine realization: compact slow-envelope solenoidal localization of exact periodic amplitude family at fixed ν (dd457dde), using thin transition then large L, yields uniform normalized moments and actual temporal derivative convergence on the fixed finite regular interval. Preserve all strict interval margins and endpoint signs; no requirement that localization inherit precise periodic decimal values. Small genuine 3D pressure perturbation of fixed localized datum can preserve margins by finite-interval smooth stability; pressure source nonzero from prior sin z perturbation in flat core. This is rigorous existence of finite actual counter-order and regeneration, not an infinite history.

## 2. Certified same-history two protected positive-regeneration windows with increasing mean active frequency
Separate initial ε=h=0,ν=.05, same exact validation method. Selected endpoint intervals:
 t=.6: W_J≈.3050123,(W_J)_s≈+.370623,W_s≈+.308174,Z'≈.144944,n≈.273959,m≈1.174821.
 t=1.6: W_J≈.392717,(W_J)_s≈−.0426971,W_s≈−.111504,Z'≈.258922,n≈.418313,m≈2.179700.
 t=2.4: W_J≈.369010,(W_J)_s≈+.00992634,W_s≈−.0411484,Z'≈.0899825,n≈.312743,m≈3.382598.
 t=2.6: (W_J)_s≈+.0300146,Z'≈.0258805,n≈.280753,m≈3.700482.
 Thus there are (by strict continuity) at least two separated protected positive-regeneration intervals with actual nonlinear positive net source and Z'>0 at each witness and higher mean active λ at the later window. W itself still declines in second protected interval, so do not equate W and W_J. W_J does not need to cross zero; positive variation regenerates after falling. The second W_J level is smaller than the previous peak, not a rising-amplitude hierarchy. Same-history finite R³ localization as above. No arbitrary many nonlinear episodes proved.

## 3. Exact signed causal phase memory in this actual family
Each interface transfer F_{j+1/2}=a C_j C_{j+1}/2. Exact modal energy .5(C_j²)'=F_{j+1/2}−F_{j−1/2}−νλ_j C_j². Full derivative:
 F' = −ν(1+λ_j+λ_{j+1}) F
      +(a²/4)[C_{j+1}²−C_j²+C_j C_{j+2}−C_{j−1}C_{j+1}].
 Integrate exact Duhamel exponential kernel for each signed F from original t=0. Reactivation source includes energy imbalance and second-neighbor phase products with both signs, not compulsory brake. Weighted source Σλ_j^k(.5 C_j²)'_nl=Σ(λ_j^k−λ_{j+1}^k)F. In this fixed shear, |F|≤a(C_j²+C_{j+1}²)/4; weighted transfer ≤C_k a M_{k−1/2}≤C_k a M_k, ∫a finite, hence each fixed finite moment globally bounded by Gronwall in this special family. This links real signed phase rebuilding and eventual dissipative response in actual history. No proof this shape-specific control extends to general nonlinear 3D.

## 4. Limits of mixing and purely viscous multiple-W construction
In inviscid 2D3C shear with arbitrary phase w0(x,y−tU(x)), spatial derivatives after material shift polynomial in t degree≤their order, Z polynomial degree≤2,A≤4. Finite additive mixtures with arbitrary shifts and rescalings still have those degrees. W=(3A'Z−5AZ')/(3AZ²): numerator deg≤5, denominator≤8; sign of W_s numerator polynomial degree≤12 unless identically zero. Thus at most 12 distinct sign zeros (≤7 positive intervals), not arbitrary many from mere inviscid phase offsets. Small ν continuity on fixed intervals can preserve robust signs, not establish arbitrary new episodes at degeneracies.

Arbitrary finite W negative→positive returns are possible in exact periodic pure heat shear u=(0,Σ a_i sin(k_i x),0), but not ascending nonlinear feed. Enstrophy weights b_i exp(−2νλ_i t), λ_i=k_i². Choose finite descending widely separated λ_i, and intercepts log b_i recursively so adjacent log-weight lines meet at prescribed increasing, sufficiently spaced t_i: b_i/b_{i+1}=exp(2ν(λ_i−λ_{i+1})t_i). Nonadjacent lines separated arbitrarily by increasing gaps (integral slopes). In each near-pure dominance window, W=2ν m/Z(2/3−v)>0, W_s>0. Just after each adjacent switch, when high fraction p=.1, ratio R=λ_high/λ_low large gives v=(R−1)²p(1−p)/(pR+1−p)²→9>2/3, hence W<0. Later pure lower mode W>0 again. Strict inequalities robust against tiny other weights, ensured by finite gaps. Thus same initial shear can give any prescribed finite number of W returns. Localization yields actual compact R³ finite-energy smooth finite history, no reset; small pressure perturbation preserves strict signs. However pure heat has P=GA=0,n<0, and m'=-2ν variance≤0, so no increasing active nonlinear fine scales; W is normalization-sensitive. This is not arbitrary W_J positive regeneration with actual positive nonlinear record feed. Full user target of unbounded cumulative W_J positive variation or infinitely many increasingly fine actual regeneration episodes of a single admissible datum remains open.

No conclusions about eventual singularity, no physical dissipation spent twice.
