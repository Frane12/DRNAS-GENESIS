# SIGNED-SHELL05 — signed low-frequency source and angular initial-spectrum bound
13.12.2026. Parent SHELL-CLOCK04 da50331cca85baaa7a0f9dbf60f8d6ef88223492. Unforced incompressible NS on R³, ν>0, smooth real solenoidal solution. No claim of bibliographic novelty.

## SS5.1 Exact leading low-frequency source
Fourier convention (2π)^−3 forward. U=||u||₂², P_n=I−nnᵀ, normalized angular mean E. S(s)=∫u⊗u dx, Q(t)=∫₀ᵗ S(s)ds. For real symmetric Q, E|P_n Qn|²=tr(Q²)/3−[(tr Q)²+2tr(Q²)]/15=||dev Q||_F²/5, by the second and fourth sphere moments. For Gaussian curl data u0=A sum_j curl(e_j exp(−|x−c_j|²/(2σ_j²))), set b=A(2π)^−3/2 sum σ_j³ e_j. Duhamel and dominated convergence (∫₀ᵗ U ds finite) imply uhat(t,ρn)/ρ → i[n×b−(2π)^−3 P_n Q(t)n] for fixed t as ρ→0. The angular cross term vanishes by skew/symmetric trace orthogonality and n·(n×b)=0. Hence
lim_{R→0} U_{≤R}(t)/R^5 = (2π)^3(4π/5)[(2/3)|b|²+||dev Q(t)||_F²/(5(2π)^6)].
This is an exact limit of the full PDE, not a finite-frequency approximation. The isotropic part is projected out; higher modes can still be active. Q,b units L⁵/t, limit L¹⁰/t².
For finite ρ, Q_ρ=∫₀ᵗ exp(−νρ²(t−s)) S(s)ds. Angular RMS of nonlinear Duhamel term divided by ρ is at most (2π)^−3[||dev Q_ρ||_F/√5+√(2/15)∫₀ᵗ exp(−νρ²(t−s))∫min(2,ρ|x|)|u|² dx ds], using |exp(−iρn·x)−1|≤min(2,ρ|x|) and Minkowski. Take min with SHELL04. Certification of Q_ρ and spatial remainder is open. No future isotropization assumed. Rank-one Q=diag(q,0,0), q≥0, saturates √(2/15)tr Q; no strict universal improvement from trace alone via this estimate.

## SS5.2 Verified rational improvement independent of future cancellation
Same datum as PRODUCT01: σ=(1,1,3/2), c=((0,0,0),(1,0,0),(0,1,1)), A=1/5, ν=2/25. Let a_j=σ_j³ exp[−(σ_j²/2+νt)ρ²]. The angular mean of |n×sum a_j e_j exp(−iρn·c_j)|² has diagonal (2/3)sum a_j² and cross terms −2a_i a_j E[n_i n_j cos(ρn·(c_i−c_j))]. Pairs 1,2 and 1,3 vanish by parity. For pair 2,3, average the signs of both coordinates; the cos term becomes minus the product of their sines times cos of the remaining phase. Therefore |E[n_2 n_3 cos(ρn·d)]|≤ρ²|d_2d_3| E[n_2² n_3²]=ρ²/15. On shell [x,y], slab [a,a+h], use a_j(a,x) and y². Thus Cinit ≤ |A|(2π)^−3/2 sqrt(min(sum a_j²,(2/3)sum a_j²+2 y² a_2a_3/15)). All other SHELL04 bounds unchanged, including full nonlinear Minkowski bound.
Reproduce by using the Python block in ../SHELL-CLOCK04/FINDING.md and replacing its Cinit line with:
```python
        a1=expup((F(1,2)+nu*a)*x*x)
        a3=F(3,2)**3*expup((F(9,8)+nu*a)*x*x)
        rad=F(2,3)*(2*a1*a1+a3*a3)+F(2,15)*R[j+1]**2*a1*a3
        Cinit=up(K0*sqrtup(min(2*a1*a1+a3*a3,rad)))
```
Replace final asserts:
```python
assert bestrow==36
assert bestT==F(19932092241852001228600503556443,1220459478425600000000000000000)
assert bestT<F(16331630,10**6)
```
80 quarter-unit slabs, 30 shells width 1/20. Restart t=9, U≤97756737783909/250000000000000; T≤16.331630 vs SHELL04 18.387203. Two local exact rational replays byte-identical. Global existence for this datum follows from PRODUCT01 small-product criterion; arbitrary large data remain conditional on survival. Not a measured entry time, DNS, or certified Picard prefix to 2.4.

## SS5.3 Initial signed-source check
Integrating all nine ordered Gaussian pairs in physical space yields S(0) approximately [[.3217273984,-.09033392136,-.03517287794],[-.09033392136,.2784163998,-.04872487332],[-.03517287794,-.04872487332,.2227331199]]. Reproduction: in PRODUCT01 moments66.py use S[a,b]=sum(integrate(u[i][a]*u[j][b],i,j) for i,j in product(range(3),repeat=2)), substitute A=1/5. Symbolic trace(S)−U0=0 and angular deviator identity defect 0. Ratio ||dev S||/sqrt(5) to sqrt(2/15)U=0.251126213320083 (decimal evaluation of exact symbolic expression, not an interval certificate). This is the instantaneous source limit at t=0, ρ→0, NOT a bound at later times and NOT used in SS5.2.

## Provenance / changelog
Main read and rechecked da50331cca85baaa7a0f9dbf60f8d6ef88223492; 25 open PRs listed, including EXIT64–68, FIELD and PACKET, no overwrite. Local PRODUCT01 FINDING and moments66.py, JOINT02 FINDING, SHELL04 script/source read. Local replay SHA256 fe0e947323b5320cd2dd7b80a612585a28f2cb316b91e14592cfee6ceef00bad (script), b82f9802d8726569bccd2272f6529aaff7522be3d7e603ed272a7cf7351ef59a (JSON), a3fdf07cbf833d50fae9b59ca42895305a32c288e6d65724d2d3cae45e0c0f6f (SymPy tensor script). No new DNS, Core dispatch, FT31-I/J audit or early 2.4 certificate; connector cannot list all active workflows/dispatch. Separate name and same analytical quadrature grid selected without additional guidance. Universal regularity remains OPEN. Next: certify Q_ρ and spatial phase remainder along full R³ trajectory; periodic case requires separate discrete formulation.
