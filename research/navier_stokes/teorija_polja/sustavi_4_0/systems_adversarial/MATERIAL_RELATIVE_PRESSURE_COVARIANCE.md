# DRNAS — relative material pressure covariance
30 December 2026. **Exact reduction of the existing local energy diagnostic. Global regularity OPEN.** No new reserve, no use of 3/4 D3. Builds on MATERIAL_ADJOINT_PRESSURE_AND_SHRINKING_CORE.md at 61437ecb. This follow-on removes bulk acceleration, not internal pressure.

## 1. Finite mass detector without losing the signed price
Use the same finite-energy smooth unforced R^3 history, ν=1, fixed target x_*, T, and fixed a<T. For each cut b<T let ψ_b be the actual backward advection-diffusion evolution of the terminal heated-Coulomb weight Φ(b)=erf(r/(2√(T−b)))/r, as in the preceding note. Let χ_L be a smooth radial cutoff equal to one for r≤L and zero for r≥2L, 0≤χ_L≤1. Let w(t) be the same backward evolution of χ_L Φ(b), L held constant on each history [a,b]. Then 0≤ψ_b−w≤1/L by the maximum principle. Its mass m=∫w is conserved, and for T−b≤L²,
c L²≤m≤8π L², ||w||_2²≤||χ_L Φ(b)||_2²≤8π L.
(The mass lower bound follows from the annulus L/2≤r≤L; the harmless upper bound integrates 1/r over B_2L.) Let U=||u(a)||_2². Ordinary kinetic energy gives ||u(t)||²≤U, ∫_a^b||∇u||²≤U/2.
For an actual adjoint weight f write
E_f=½∫f|u|², D_f=∫f|∇u|², P_f=−∫_a^b∫f u·∇p,
P_f=E_f(b)−E_f(a)+∫_a^b D_f.
Subtract the two balances, NOT the absolute pressure integrands:
|P_ψ−P_w|≤3U/(2L), independently of b once a is fixed.
Thus the discarded material pressure is already paid in the SIGNED ledger; no separate pressure norm need be bounded.

## 2. Centered energy and exact relative acceleration
Define M(t)=∫w u, c(t)=M/m, B=|M|²/(2m), W=E_w−B=½∫w|u−c|². The same adjoint momentum identity gives M'=−∫w∇p. Consequently
W' + D_w = q,  q=−∫w(u−c)·∇p,
P_w = ∫_a^b q + B(b)−B(a).
By Cauchy–Schwarz, B≤U||w||²_2/(2m)≤C U/L. The mean is not presumed small or stationary: its entire signed work is an endpoint difference. Thus
**P_ψ = ∫_a^b q + O(U/L)**.
With probability density w/m and independent draws X,Y from that density at time t,
q(t)=−(m/2) E[(u(X)−u(Y))·(∇p(X)−∇p(Y))].
This is an exact covariance over two locations in the SAME fluid. The independent draws implement the double integral, not independently evolving physical fields or phase assumptions. Uniform pressure acceleration and uniform velocity offsets cancel in the increments. For a finite time-dependent uniformly accelerating frame, local covariance still removes any spatially constant pressure gradient, but the unforced finite-energy global model is not invariant under arbitrary accelerating frame forcings. A Galilean regression uses a constant boost and a translated detector with the PDE and pressure transformed consistently.

The full centered tensor is K=∫w (u−c)⊗(u−c). Its exact derivative is
K' = −2∫ w Σ_k ∂_k u⊗∂_k u
     −∫w[(u−c)⊗∇p + ∇p⊗(u−c)].
Trace/2 recovers W, D_w, q. Hence pressure covariance is responsible for replenishing relative kinetic energy against the actual positive-semidefinite diffusion matrix; it can also rotate or redistribute the tensor even if the trace falls. Off-diagonal or time-dependent projection terms must not be added as independent energy reservoirs. An equivalent exact PDE for pair increments is
(∂t+u(x)·∇_x+u(y)·∇_y−Δ_x−Δ_y) [|u(x)−u(y)|²/2]
 = −|∇u(x)|²−|∇u(y)|²−[u(x)−u(y)]·[∇p(x)−∇p(y)].
Testing against w(x)w(y)/(2m) gives precisely W'+D_w=q. This retains both spatial locations and the full nonlocal pressure.

## 3. Necessary price in a shrinking terminal detector
Under the actual transport-confinement gate in the preceding note, any singular endpoint forces P_ψ→+∞, hence the centered covariance integral also diverges for fixed L. The **logarithmic** rate uses the stronger local spatial Type-I bound and suitable weak solution hypotheses of Pineau–Vicol v2, Proposition 9.5 (not merely temporal speed):
https://arxiv.org/html/2607.09619v2#S9 .
Then P_ψ≥c log((T−a)/(T−b))−C. Set s_b=log((T−a)/(T−b)) and choose in advance L_b=L_0(1+s_b)^(-γ), 0<γ<1. Within each [a,b], L_b is fixed; no moving-boundary term is ignored. For late b, T−b≤L_b² and U/L_b=O((1+s_b)^γ)=o(s_b). Therefore
∫_a^b q_b(t)dt ≥ c s_b−o(s_b)−C
while the terminal support radius 2L_b tends to zero.
Since m_b≈L_b², the integrated normalized negative relative pressure-velocity covariance is at least order s_b/L_b², i.e. s_b^(1+2γ) under these hypotheses. This is a lower requirement on genuine relative pressure acceleration feeding the detector, not a new independent cost, nor does the detector's earlier material support necessarily stay in its terminal ball. A varying L_b compares a family of terminal tests on the same history and is not one single moving weight. For unrestricted Type II the confinement and logarithmic rate cannot be assumed.

## 4. Independent full-equation regression (periodic, single terminal slice)
Use the exact decaying Taylor–Green field embedded in three periodic dimensions:
u=(A sin x cos y,−A cos x sin y,0), A=e^(−2t), p=A²(cos 2x+cos 2y)/4.
Its full nonlinearity is a gradient, −Δu=2u. Evaluate at b=.11 with terminal detector f=e^[1.3(cos(x−.42)+cos(y−.91))], independent of z, normalized spatial volume convention. Use w_t=−u·∇w−Δw at that terminal slice; analytically differentiate all storage/momentum integrals. The transformed solution is v(t,x)=u(t,x−V t)+V with V=(7,−3,0) and detector center translated by Vb. The derivatives at matched points include −V·∇w and −V·∇u. Both fields solve the exact unforced periodic PDE, not a frozen addition to u. 
At N=32 uniform nodes per x,y:
| quantity | unboosted | boosted |
| --- | ---: | ---: |
| raw pressure rate −∫wu·∇p | −0.00536357122553436 | +0.25924867262810136 |
| relative pressure q | +0.00853345768413786 | +0.00853345768414121 |
| q by explicit double pair sum | +0.00853345768413778 | +0.00853345768413780 |
| D_w | 1.3840905046919272 | 1.3840905046919272 |
| W' | −1.375557047007791 | −1.3755570470078067 |

N=64 and 128 confirm the same signs and magnitudes. Across six grid/frame combinations maximum absolute scalar centered balance error 1.45e−12, tensor balance error 2.75e−12, momentum error 1.37e−13. Direct double sum uses N=32 (1,048,576 ordered pairs). These are numerical quadratures of an exact known smooth periodic solution, not a certified continuum simulation. Reproduce with the formulas above: w_x=−β sin(x−x0)w; Δw=w[−β(cos(x−x0)+cos(y−y0))+β²(sin²(x−x0)+sin²(y−y0))]; compute M', E', K' by product differentiation with explicit u_t, then compare against their pressure/diffusion identities. 
The raw pressure rate actually changes SIGN under the boost, but the true relative covariance does not. Even positive relative pressure work in this field is smaller than the weighted viscous loss. No universal negative instantaneous q can be imposed, and the test does not bound its cumulative future work.

## 5. Registry and next audit
Add q, its positive and negative signed parts, B endpoints, W, D_w, tensor balance and density mass to the existing adjoint NEMESIS record (not as a second price), with a fixed terminal cut and matched detector transformations. Keep the pressure-free traveling shear from the preceding note and this nonzero-pressure Taylor–Green control. In a finite-energy R^3 estimate the ordinary initial U pays the discarded tail and the mean; the periodic boosted example tests invariance, not the finite-energy R^3 endpoint bound. A constant Galilean boost on R^3 need not belong to L².
Target: find the upper signed relative-covariance bound from full pressure and actual history, or identify its precise unresolved donor/receiver geometry. There is still no exclusion of all Type-II histories or proof of global regularity.