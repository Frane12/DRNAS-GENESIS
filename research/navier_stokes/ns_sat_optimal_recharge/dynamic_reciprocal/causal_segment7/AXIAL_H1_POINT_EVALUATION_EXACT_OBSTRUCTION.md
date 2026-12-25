# Explicit divergence-free reflection-symmetric H1 point-evaluation obstruction

This is a norm counterexample, not an actual perturbation history of one NS solution and not an event or regularity counterexample. It makes the missing historical pointwise control precise even when the exact original axial reflection symmetry is enforced.

On normalized 2π-periodic torus let K_N be all integer k with N≤|k_j|≤2N−1 for each j=1,2,3 (8N³ modes), and fix an axial point x0=(a,0,0). Define a real solenoidal trigonometric polynomial
e_N(x)=N^(−3) Σ_{k∈K_N} (I−kkᵀ/|k|²)e₁ exp(i k·(x−x0)).
Opposite Fourier modes conjugate; Leray projection imposes divergence zero exactly. For transverse coordinate reflections R=diag(1,−1,1), diag(1,1,−1) the set K_N is invariant, R x0=x0 and P_(Rk)e1=R P_k e1, so e_N(Rx)=R e_N(x). Consequently this field satisfies same separate axial reflection constraints, not just joint inversion. Mean zero.
At x0, transverse components cancel by reflection, while
(e_N)_1(x0)=N^(−3)Σ_{K_N}(k₂²+k₃²)/|k|²≥N^(−3)·8N³·(2N²)/(12N²)=4/3.
Parseval exactly yields ||e_N||₂²≤N^(−6)·8N³=8/N³ and ||∇e_N||₂²≤N^(−6)·8N³·12N²=96/N, hence both norm errors tend to zero while axial velocity evaluation remains at least4/3. Multiplying by any fixed small positive constant just scales both. This construction is smooth for each N, preserves symmetry, and demonstrates that mere H1 carry cannot imply endpoint velocity error ≤1e−5 even on the invariant axis. It does not show that the same-history actual error e_N can arise from any prescribed solver residual. The latter is exactly the missing smoothing or validated adjoint/history estimate.

Thus a bound claimed solely from E,X, with modulus tending to zero as E,X→0 and no stronger history/smoothing controls, is impossible. Neither native N192/N224 agreement nor a certified H1 solution tube ending before t=.58825 supplies the pointwise observable conditions.
