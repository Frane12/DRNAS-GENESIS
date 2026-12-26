# CORE: actual coupled shell bypass, all-sign resolvent contrasts, and limits of refill pricing

Definitions: true smooth unforced NS, U=||u||²,Z=||∇u||²,A=||Lu||²,B=||∇Lu||²,P=<N,Lu>,GA=<N,L²u>. At growing records M=Z, c=Z/U,m=A/Z, K=UA/Z². For w(x)=x/(1+x), x=λ/c,y=m/c, signed normalized T_w=<N,w(L/c)u>/U, centered residual R_w=<N,(x−y)²/(1+x)u>. Exact identity T_w=[P/M−R_w/U]/(1+y)². The unweighted nonlinear contrast tested below is GA/A−2P/Z. All physical j=J_E/A and 3/4 D3 untouched.

## 1. Exact signed edge algebra and genuine bypass
For real self-adjoint Fourier multipliers W_i with sum I, u_i=W_i u, define J_ij=−<u_i,(u·∇)u_j>/U. Divergence free implies J_ij=−J_ji, J_ii=0. Thus nonlinear source of linear-mask energy <u,W_i u>/U is 2 Σ_j J_ij. Do not silently substitute ||W_i u||² for this stock for smooth masks. For a union of bands all internal edges cancel; a direct donor-to-receiver edge can bypass intermediate bands without charging their net budget. Moving-boundary derivative is separate from nonlinear edges. Pressure is absent only in these complete solenoidal Fourier contractions; it still determines the full solution.

Exact periodic 2D3C witness: nonzero positive-representative Fourier coefficients
  k=(1,0,0): i a e3;
  p=(0,3,0): i b e1;
  q=k+p: i d e3;
and conjugates at negatives. Real field u=(−2b sin3y,0,w(x,y)), with w initially −2a sin x−2d sin(x+3y). Under full NS, advector amplitude b(t)=b exp(−9νt); w satisfies exact passive advection-diffusion, pressure zero. For all t, passive Fourier support is (±1,3j,0), j∈Z, and advector at ±p. Thus no energy at any λ=|k|² in (2,8), EVER. Leray full convolution gives N_q=i abd/d e3=i ab e3, N_k=−i bd e3, i.e. the signed modal energy contractions T_k=−2abd and T_q=2abd; T_p=0. Other generated modes are retained; they have zero initial energy and hence zero instantaneous cubic contraction. P=9T_q=18abd, GA=99T_q=198abd.

For a=b=d=1 and ν=1/100, U=6,Z=40,A=364,P=18, Z'=2(P−νA)=28.72>0, T_w=2(w(10/c)−w(1/c))/U>0. There is real upward transfer from low λ=1 to λ=10 bypassing whole empty band. Initial cubic transfer remains strictly positive on a short actual interval by smoothness; if middle mask moves relative to c or M/U, choose compact relative bounds inside the gap, and by continuity it remains gap supported for a nonzero interval. No middle refill, depletion, or moving boundary stock can account for the bypass edge. This exact pressure-zero special solution is not a universal model.

## 2. Bypass with positive active record, positive moving flow, negative protected instantaneous deficit
Choose a=5,b=d=1,ν=1/100. Exact moments:
  U=54,Z=88,A=412,B=3508,P=90,GA=990,c=44/27,m=103/22,γ=c/m=968/2781.
  g=Z'/Z=2147/1100>0
  j=B/A−2c+c²/m=437197/75087
  n=GA/A−νc(3−γ)=354365/150174
  n−νj=GA/A−ν(B/A+c)=640039/278100
  (n−νj)−g=534811/1529550>0
  GA/A−2P/Z=405/1133>0
  T_w=990/11147>0.
Thus even with full physical j retained, instantaneous record deficit g−(n−νj) is strictly NEGATIVE while positive moving transfer bypasses the empty middle. This is a true NS finite history counterexample to a universal pointwise margin per positive crossing, not to the desired global signed cumulative inequality (which permits a finite data-dependent C). All strict signs persist for a short interval on same history.

## 3. Weighted and unweighted contrasts have all sign combinations
For a single upward edge from low L to high H, with modal contraction T>0, the weighted residual has sign
  sign R_w = sign[(c+L)(c+H)−(c+m)^2],
because f(x)=(x−y)^2/(1+x)=x−(1+2y)+(1+y)^2/(1+x), and f(H/c)−f(L/c)=(H−L)/c·[1−(c+m)^2/((c+L)(c+H))].
Unweighted GA/A−2P/Z has sign sign[L+H−2m]. Their thresholds differ strictly by geometric vs arithmetic means. At a=5,b=d=1, (c+1)(c+10)−(c+m)^2=−13435/1452<0, so unweighted positive, weighted negative.

For all four combinations on true active record, add a second independent passive pair at k2=(2,0,0),q2=(2,3,0) with i Aamp e3,i Damp e3. Under shear both x-frequency sectors evolve independently (the full PDE retains all generated modes). Set b=1,ν=1/10000. Modal contractions T1=2ad,T2=4 Aamp Damp from λ=1→10 and λ=4→13. Hence P=9(T1+T2), GA=9(11T1+17T2). Exact rational checks in the accompanying Python file verify positive g and positive T_w for every row, and:
  sign(unweighted,weighted) | (a,d,Aamp,Damp)
  (+,+) | (2,−1,8,3)
  (−,+) | (4,−1,2,3)
  (−,−) | (1,1,5,5)
  (+,−) | (5,2,5,2).
No implication of either sign/order holds even in a true positive-record, positive-moving-flow regime.

## 4. Genuine pressure and actual finite-energy R³ with exact initial spectral gap
First perturb periodic coefficients by small nonzero iσ e2 at k and iσ e1 at (0,0,1), plus conjugates. All polarizations remain solenoidal, field is genuinely 3D, q-pressure is nonzero due to the two factors q·u_k and q·u_p, with no cancelling pair there at initial time. Polynomial Leray contractions and moment ratios continuous; strict signs above persist for sufficiently small |σ|. The one-pair perturbation retains the initial λ gap (2,8). No symmetry transfer claim after t0.

To localize EXACTLY in Fourier gap, choose nonzero even nonnegative smooth compactly supported bump φ in unit ball, replace each positive wave k_j by i a_j ε^(-3) φ((ξ−k_j)/ε) P_ξ d_j, and add conjugate packet at −k_j. Small ε makes packets disjoint and avoids ξ=0. This real divergence-free Schwartz datum has EXACT spectral gap (2,8) in the one-pair case for all sufficiently small ε (shrink gap endpoints slightly if needed). Full R³ Leray pressure is nonzero by same cross-packet convolution; at center q, nonzero limiting scaled coefficient retains nonzero sign. Moments multiplied by ε³ converge to discrete moments times common C2=∫φ²>0. Cubic contractions multiplied by ε³ converge to torus contractions times C3=(2π)^(-3/2)∫∫φ(x)φ(y)φ(x+y) dxdy>0 (take bump positive near zero). This follows by rescaling within each contributing triple convolution; only exact center triads survive for small ε; symbol and projector converge uniformly on those packets. Smooth bounded multiplier w and residual converge as well (c,m ratios). Overall amplitude factor C2/C3 matches normalized nonlinear-to-quadratic rates from the periodic witness, fixing ν unchanged. Thus every strict sign and active record condition has an actual finite-energy pressure-bearing R³ realization. No torus equality or exact decimal claimed on R³.

Local smooth existence from Schwartz datum gives a genuine same-fluid history. Pick fixed middle W_m≥0 supported strictly inside gap, or relative moving W_m(t) whose support remains gap-contained for short interval. W_m(t)u0=0. Then linear-mask middle stock <=C||u(t)−u0||²/U=O(t²), and each incident edge J_mj=O(t) by smoothness and ||W_m(t)u||=O(t); integrating even absolute action of each yields O(t²). Meanwhile direct bypass edges / positive moving T_w are strict initially and persist, integrated action ≥constant·t. This proves no uniform nonzero LINEAR price of intermediate refill for each crossing (even with true pressure and exact initial empty shell). A positive cost may emerge later; arbitrary many episodes or growing-scale infinite fixed-data path not established.

## 5. Cumulative conclusion and limitation
A lower bound on ∫ T_w+ from moving cutoff does not by itself give a divergent positive deficit D=L−Irem. The exact donor-receiver edges allow nonadjacent bypass, with zero intermediate refill in a special whole history and O(t²) vs O(t) in true R³ local paths. Centered weighted residual and unweighted orthogonal contrast have independent signs even on growing records. The protected deficit can initially decrease during actual positive moving flow. These eliminate proposed local sign/refill mechanisms, not the global signed inequality D≥Φ(F+)−C. Data-dependent constants can absorb all finite local costs; no same-data infinite singular history exhibited. Need actual cumulative restrictions on bypass and/or direct transfer between all moving high bands; existing weighted action lower costs are summable on geometric records (previous dossier). No extra j or D3 debit.

Independent root rational replay (no floating-point sign use): unweighted contrasts in row order 2636/5005,−34/693,−964521/2139115,135/791; weighted residuals 88688377843499843/3418643084254200,88848764243247/43519514298176,−483144472620098402/10932132728278125,−187391186613/7442000104. Root independently verified positive T_w and positive Z′ on all four.
